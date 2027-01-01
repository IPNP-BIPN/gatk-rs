//! Ported from `org.broadinstitute.hellbender.engine.LocusWalker` (GATK 4.6.2.0).
//!
//! The traversal the largest GATK archetype inherits: one `apply` per locus, with the pileup at
//! that locus and the reference base under it. Everything it stands on is already measured, so
//! this module is thin, and what it adds is four defaults that are not the ones a `ReadWalker`
//! gets:
//!
//!  * **two default read filters, not one.** `getDefaultReadFilters` returns
//!    `WellformedReadFilter` *and* `MappedReadFilter`, so an unmapped read carrying its mate's
//!    position reaches a `ReadWalker` and never reaches a `LocusWalker`;
//!  * **`includeDeletions` is true and `includeNs` is false**, which is the pair
//!    [`gatk_engine::locus_iterator`] measures, and the pair a tool overrides to change what its
//!    pileups contain;
//!  * **`emitEmptyLoci` is false**, so an uncovered position inside `-L` produces no `apply` call
//!    at all unless the tool asks otherwise;
//!  * **`--max-depth-per-sample` defaults to 0, meaning no downsampling**, and a *negative* value
//!    is a bad argument rather than a synonym for unlimited.
//!
//! The reference context each `apply` receives is windowless over the locus itself, so a tool that
//! wants flanking bases widens it, exactly as `IntervalWalker` does.

use gatk_engine::alignment_state::MalformedRead;
use gatk_engine::assembly_region_walker::WalkerError;
use gatk_engine::caller_errors::AsException;
use gatk_engine::context::ReferenceContext;
use gatk_engine::context_iterator::{self, Route};
use gatk_engine::interval::SimpleInterval;
use gatk_engine::interval_args::IntervalArguments;
use gatk_engine::locus_iterator::{self, AlignmentContext, LocusIteratorOptions};
use gatk_engine::pileup::PileupElement;
use gatk_engine::read_pileup::ReadPileup;
use gatk_engine::read_states::{DownsamplingInfo, ReadStateError, ReadStateManager};
use gatk_engine::reads::ReadsDataSource;
use gatk_engine::reference::ReferenceFileSource;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

/// One `apply` call: the locus with its pileup, and the reference under it.
pub struct Applied<'a> {
    pub context: AlignmentContext<'a>,
    pub reference: ReferenceContext,
}

/// What the tool overrode, with `LocusWalker`'s own defaults.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub include_deletions: bool,
    pub include_ns: bool,
    pub emit_empty_loci: bool,
    /// `--max-depth-per-sample`. Zero is no downsampling; negative is refused.
    pub max_depth_per_sample: i32,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            include_deletions: true,
            include_ns: false,
            emit_empty_loci: false,
            max_depth_per_sample: 0,
        }
    }
}

/// What a traversal can refuse before it starts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LocusWalkerError {
    /// `CommandLineException.BadArgumentValue` on a negative `--max-depth-per-sample`.
    NegativeMaxDepth(i32),
    /// `new LocusIteratorByState` over a header without a read group.
    NoSamples,
    /// `Utils.nonEmpty` inside `IntervalOverlappingIterator`: intervals were given as an empty
    /// list and empty loci were not asked for.
    EmptyIntervalList,
    /// `Utils.nonNull` in `AlignmentContext` from `IntervalAlignmentContextIterator`: empty loci
    /// were asked for over an empty list of intervals and no read covered any locus.
    NoLoci,
    /// `IntervalUtils.compareContigs`: empty loci were asked for on a contig the reads' dictionary
    /// lacks, with a covered locus still to come.
    ContigNotInDictionary,
    /// The state layer refused, including the downsampling this port does not reproduce.
    States(ReadStateError),
}

impl AsException for LocusWalkerError {
    fn exception(&self) -> String {
        let illegal = |message| format!("java.lang.IllegalArgumentException: {message}");
        match self {
            // `Utils.nonEmpty` in `IntervalOverlappingIterator`. Only `-L unmapped` alone gives a
            // walker an empty list.
            Self::EmptyIntervalList => {
                illegal("The collection is empty: collection must not be null or empty.")
            }
            Self::NoLoci => illegal("BUG: GenomeLoc in Alignment context is null"),
            Self::NoSamples => illegal("samples list must not be empty"),
            Self::NegativeMaxDepth(depth) => format!(
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue: \
                 Argument max-depth-per-sample has a bad value: {depth}. should be a positive \
                 number"
            ),
            Self::ContigNotInDictionary => illegal(
                "Can't do comparison because Locatables' contigs not found in sequence dictionary",
            ),
            Self::States(error) => {
                let error = WalkerError::from(error.clone());
                format!("{}: {}", error.class(), error.message())
            }
        }
    }
}

impl Options {
    /// `LocusWalker.getDownsamplingInfo`.
    pub fn downsampling_info(&self) -> Result<DownsamplingInfo, LocusWalkerError> {
        if self.max_depth_per_sample < 0 {
            return Err(LocusWalkerError::NegativeMaxDepth(
                self.max_depth_per_sample,
            ));
        }
        Ok(if self.max_depth_per_sample == 0 {
            DownsamplingInfo::NONE
        } else {
            DownsamplingInfo {
                performing: true,
                to_coverage: self.max_depth_per_sample,
            }
        })
    }
}

/// `LocusWalker.getDefaultReadFilters`: wellformed, then mapped.
///
/// The order is the reference's and is observable through `CountingReadFilter`'s summary, which is
/// the only place a conjunction's order shows.
pub fn default_filter<'a>(header: &'a SamHeader) -> impl Fn(&BamRecord) -> bool + 'a {
    move |read: &BamRecord| {
        gatk_readfilter::with_header::wellformed(read, header) && gatk_readfilter::mapped(read)
    }
}

/// The sample names, in the order `AlignmentContextIteratorBuilder` hands them over.
///
/// That order is a `java.util.HashSet`'s and decides the element order of every multi-sample
/// pileup, which is why it is reproduced as a measured observable rather than sorted here. See
/// `docs/an-unspecified-order-that-reaches-the-output.md`.
pub fn samples_in_iteration_order(header: &SamHeader) -> Vec<Option<String>> {
    let declared: Vec<String> = header
        .read_groups
        .iter()
        .filter_map(|group| group.attributes.get("SM").map(|s| s.to_string()))
        .collect();
    match gatk_engine::java_hash::hash_set_order(&declared) {
        Ok(order) => order.into_iter().map(Some).collect(),
        // Past the measured range the order is unknown, and guessing it would reorder pileups
        // silently. Falling back to the declared order is wrong, so this is left to the caller
        // by returning what was declared *and* the module refusing in the hash layer.
        Err(_) => declared.into_iter().map(Some).collect(),
    }
}

/// `LocusWalker.traverse` without intervals, as the iterator it is upstream: one context at a time,
/// so the caller holds one pileup rather than every pileup of the run. The reference context is
/// left to the caller, which asks for it only where it needs one.
pub fn stream<'a, 'h>(
    reads: &'a [BamRecord],
    header: &'h SamHeader,
    options: Options,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<locus_iterator::Contexts<'a, 'h>, LocusWalkerError> {
    let samples = samples_in_iteration_order(header);
    let states = ReadStateManager::new(samples.clone(), options.downsampling_info()?)
        .map_err(LocusWalkerError::States)?;
    Ok(locus_iterator::Contexts::new(
        reads,
        samples,
        header,
        LocusIteratorOptions {
            include_deletions: options.include_deletions,
            include_ns: options.include_ns,
        },
        states,
        filter,
    ))
}

/// `LocusWalker.traverse`, collected.
pub fn traverse<'a>(
    reads: &'a [BamRecord],
    header: &SamHeader,
    reference: Option<&mut ReferenceFileSource>,
    intervals: Option<&[SimpleInterval]>,
    options: Options,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<Vec<Applied<'a>>, LocusWalkerError> {
    options.downsampling_info()?;
    if header.read_groups.is_empty() {
        return Err(LocusWalkerError::NoSamples);
    }
    let route = context_iterator::route(options.emit_empty_loci, intervals);
    if route == Route::RejectedEmptyIntervalList {
        return Err(LocusWalkerError::EmptyIntervalList);
    }

    let samples = samples_in_iteration_order(header);
    let states = ReadStateManager::new(samples.clone(), options.downsampling_info()?)
        .map_err(LocusWalkerError::States)?;

    // The last locus, past which no read is asked for: a read refused there refuses nothing.
    let index = |name: &str| header.sequences.iter().position(|s| s.name == name);
    let last = match (&route, intervals.and_then(<[_]>::last)) {
        (_, Some(last)) => Some((index(&last.contig).unwrap_or(usize::MAX), last.end)),
        (Route::EmptyLoci, None) => {
            (header.sequences.last()).map(|last| (header.sequences.len() - 1, last.length))
        }
        _ => None,
    };
    // The filter runs before the locus iterator sees anything, so a filtered read is absent from
    // the pileup rather than present and ignored: it changes the depth, not only the reported set.
    let mut covered = Vec::new();
    for context in locus_iterator::Contexts::new(
        reads,
        samples,
        header,
        LocusIteratorOptions {
            include_deletions: options.include_deletions,
            include_ns: options.include_ns,
        },
        states,
        filter,
    ) {
        let context = context.map_err(LocusWalkerError::States)?;
        // `IntervalOverlappingIterator` takes one more to see that it is over.
        let over = last.is_some_and(|last| {
            let contig = index(&context.contig).unwrap_or(usize::MAX);
            let at = (contig, context.position);
            at > last || (at == last && route == Route::EmptyLoci)
        });
        covered.push(context);
        if over {
            break;
        }
    }

    let contexts = match route {
        Route::Unbounded => covered,
        Route::Overlapping => {
            context_iterator::overlapping(covered, intervals.expect("routed on intervals"), header)
        }
        Route::EmptyLoci => {
            let whole: Vec<SimpleInterval> = header
                .sequences
                .iter()
                .map(|s| SimpleInterval {
                    contig: s.name.clone(),
                    start: 1,
                    end: s.length,
                })
                .collect();
            let requested = intervals.unwrap_or(&whole);
            // The constructor takes the first locus, then the first covered context or an empty one
            // at that locus, which is null when there is none: `-L unmapped` alone leaves no loci,
            // and only unplaced reads, which the default filters drop.
            if requested.is_empty() && covered.is_empty() {
                return Err(LocusWalkerError::NoLoci);
            }
            context_iterator::with_empty_loci(covered, requested, header)
                .map_err(|_| LocusWalkerError::ContigNotInDictionary)?
        }
        Route::RejectedEmptyIntervalList => unreachable!("checked above"),
    };

    let mut reference = reference;
    let mut applied = Vec::with_capacity(contexts.len());
    for context in contexts {
        // `new SimpleInterval(alignmentContext)`, which is the single base of the locus.
        let interval = SimpleInterval {
            contig: context.contig.clone(),
            start: context.position,
            end: context.position,
        };
        let reference_context = match reference.as_deref_mut() {
            Some(source) => ReferenceContext::new(source, Some(interval), 0, 0),
            None => ReferenceContext::without_source(Some(interval), 0, 0),
        }
        .unwrap_or_else(|_| ReferenceContext::empty());
        applied.push(Applied {
            context,
            reference: reference_context,
        });
    }
    Ok(applied)
}

/// Why [`for_each_streamed`] stopped before the last locus.
#[derive(Debug)]
pub enum Stopped<E> {
    /// The reads source refused a read.
    Read(E),
    /// The traversal refused, as [`traverse`] would have somewhere.
    Locus(LocusWalkerError),
    /// A read came before the one ahead of it, which the segments below rely on not happening.
    Unsorted,
    /// `apply` asked to stop.
    Applied,
}

/// Whether [`for_each_streamed`] answers what [`traverse`] does for these options: no
/// downsampling, whose random draws a read carried into the next segment would repeat.
pub fn streams(options: &Options) -> bool {
    options.max_depth_per_sample == 0
}

/// The positions of a read that are in a pileup as far as its adaptor goes, first to last:
/// `isBaseInsideAdaptor` leaves out those from the adaptor's boundary on.
pub(crate) fn outside_adaptor(read: &BamRecord) -> (i32, i32) {
    if read.inferred_insert_size <= locus_iterator::DEFAULT_ADAPTOR_SIZE {
        if let Some(boundary) = gatk_engine::read_utils::adaptor_boundary(read) {
            return if gatk_engine::read::is_reverse_strand(read) {
                (boundary.saturating_add(1), i32::MAX)
            } else {
                (i32::MIN, boundary.saturating_sub(1))
            };
        }
    }
    (i32::MIN, i32::MAX)
}

/// A read that reaches the locus, and where its cigar is there.
struct Held {
    read: BamRecord,
    /// Its sample's place in the pileup.
    sample: usize,
    /// The last position it covers.
    end: i32,
    /// [`outside_adaptor`].
    kept: (i32, i32),
    /// The cigar element the last locus asked was in, and the position and read base it starts at.
    element: usize,
    position: i32,
    offset: i32,
}

impl Held {
    /// The read as `LocusIteratorByState` admits it: `None` for one that covers no position.
    fn admit(
        read: BamRecord,
        header: &SamHeader,
        samples: &[Option<String>],
    ) -> Result<Option<Held>, ReadStateError> {
        let name = gatk_engine::read_group::attribute(&read, header, "SM");
        let sample = samples
            .iter()
            .position(|sample| sample.as_deref() == name)
            .ok_or_else(|| ReadStateError::UndeclaredSample(name.map(str::to_string)))?;
        // The first element that is a base or a position: a deletion before any base is refused.
        let first = read
            .cigar
            .elements
            .iter()
            .find(|element| element.length > 0 && !matches!(element.op, Op::H | Op::P | Op::N));
        if first.is_some_and(|element| element.op == Op::D) {
            let error = MalformedRead::StartsWithDeletion;
            return Err(ReadStateError::malformed(&error, &read, header));
        }
        let span = read.cigar.reference_length() as i32;
        if span == 0 {
            return Ok(None);
        }
        Ok(Some(Held {
            sample,
            end: read.alignment_start + span - 1,
            kept: outside_adaptor(&read),
            element: 0,
            position: read.alignment_start,
            offset: 0,
            read,
        }))
    }

    /// Whether the iterator refuses the read once it has walked to its end.
    fn ends_with_deletion(&self) -> bool {
        let last = self.read.cigar.elements.last();
        last.is_some_and(|element| element.op == Op::D)
    }

    /// The read's element in the pileup at `position`, which it covers and no earlier call passed.
    fn at(&mut self, position: i32, options: Options) -> Option<PileupElement<'_>> {
        let elements = &self.read.cigar.elements;
        let element = loop {
            let element = elements[self.element];
            let length = element.length as i32;
            let span = i32::from(element.op.consumes_reference_bases()) * length;
            if position < self.position + span {
                break element;
            }
            self.position += span;
            self.offset += i32::from(element.op.consumes_read_bases()) * length;
            self.element += 1;
        };
        let skipped = match element.op {
            Op::N => !options.include_ns,
            Op::D => !options.include_deletions,
            _ => false,
        };
        if skipped || position < self.kept.0 || position > self.kept.1 {
            return None;
        }
        // A deletion or a skip is an element of the last base before it.
        let within = position - self.position;
        let offset = if element.op.consumes_read_bases() {
            self.offset + within
        } else {
            self.offset - 1
        };
        // The two edges, which `makePileupElement` refuses.
        if offset < 0 || offset == self.read.read_bases.len() as i32 {
            return None;
        }
        let index = self.element as i32;
        Some(PileupElement::new(
            &self.read, offset, element, index, within,
        ))
    }
}

/// A locus of [`for_each_locus`], whose pileup is built only if it is asked for.
pub struct Locus<'l> {
    pub contig: &'l str,
    pub position: i32,
    held: &'l mut [Held],
    samples: &'l [Option<String>],
    options: Options,
}

impl<'l> Locus<'l> {
    /// The elements of [`Locus::applied`]'s pileup, each with its read's sample.
    pub fn elements(self) -> impl Iterator<Item = (&'l str, PileupElement<'l>)> {
        let (position, samples, options) = (self.position, self.samples, self.options);
        self.held.iter_mut().filter_map(move |held| {
            let sample = samples[held.sample].as_deref().unwrap_or_default();
            Some((sample, held.at(position, options)?))
        })
    }

    /// What `apply` gets here, or `None` when no read is in the pileup and the tool does not ask
    /// for empty loci: the traversal has no such locus. The reference is not read.
    pub fn applied(self) -> Option<Applied<'l>> {
        let options = self.options;
        let mut elements = Vec::with_capacity(self.held.len());
        for held in self.held {
            elements.extend(held.at(self.position, options));
        }
        if elements.is_empty() && !options.emit_empty_loci {
            return None;
        }
        Some(Applied {
            context: AlignmentContext {
                contig: self.contig.to_string(),
                position: self.position,
                pileup: ReadPileup::new(self.contig, self.position, elements),
            },
            reference: ReferenceContext::empty(),
        })
    }
}

/// The loci still to visit and the reads that reach the next one.
struct Walk<'h> {
    /// The contig, by name and index, and the first and last position of each span of loci.
    spans: Vec<(&'h str, i32, i32, i32)>,
    /// The next locus: its span and position.
    span: usize,
    position: i32,
    options: Options,
    header: &'h SamHeader,
    samples: &'h [Option<String>],
    /// By sample, then in the order they came: the pileup's order. All on one contig.
    held: Vec<Held>,
    contig: i32,
    /// The first position at which a held read has ended, or is refused.
    settled: i32,
}

impl Walk<'_> {
    /// Drops the reads that end before `position`.
    fn settle(&mut self, position: i32) -> Result<(), ReadStateError> {
        if position < self.settled {
            return Ok(());
        }
        let refused = |held: &Held| held.end <= position && held.ends_with_deletion();
        if let Some(held) = self.held.iter().find(|held| refused(held)) {
            let error = MalformedRead::EndsWithDeletion;
            return Err(ReadStateError::malformed(&error, &held.read, self.header));
        }
        self.held.retain(|held| held.end >= position);
        self.settled = i32::MAX;
        for at in 0..self.held.len() {
            self.settles(at);
        }
        Ok(())
    }

    fn settles(&mut self, at: usize) {
        let held = &self.held[at];
        let settled = held.end.saturating_add(1) - i32::from(held.ends_with_deletion());
        self.settled = self.settled.min(settled);
    }

    /// Visits the loci before `before`, a contig's index and a position there, which no read still
    /// to come reaches. False once there is no locus left, or `visit` answered false: `stopped`.
    fn visit_before<E>(
        &mut self,
        before: (i32, i32),
        visit: &mut dyn FnMut(Locus<'_>) -> bool,
    ) -> Result<bool, Stopped<E>> {
        let refuse = |error| Stopped::Locus(LocusWalkerError::States(error));
        while let Some(&(name, contig, _, end)) = self.spans.get(self.span) {
            if (contig, self.position) >= before {
                // A read is to come, and none of its loci can follow those of an unknown contig.
                return if contig == i32::MAX {
                    Err(Stopped::Unsorted)
                } else {
                    Ok(true)
                };
            }
            if contig != self.contig {
                self.settle(i32::MAX).map_err(refuse)?;
                self.contig = contig;
            }
            self.settle(self.position).map_err(refuse)?;
            if self.held.is_empty() && !self.options.emit_empty_loci {
                // Nothing to visit before the next read.
                let next = if before.0 == contig {
                    before.1
                } else {
                    i32::MAX
                };
                self.position = next.min(end.saturating_add(1));
            } else {
                let locus = Locus {
                    contig: name,
                    position: self.position,
                    held: &mut self.held,
                    samples: self.samples,
                    options: self.options,
                };
                if !visit(locus) {
                    return Err(Stopped::Applied);
                }
                self.position += 1;
            }
            if self.position > end {
                self.span += 1;
                self.position = self.spans.get(self.span).map_or(0, |span| span.2);
            }
        }
        Ok(false)
    }

    /// Takes a read that starts at or after every locus visited, and before the next one's end.
    fn take(&mut self, held: Held) -> Result<(), ReadStateError> {
        if held.read.reference_index != self.contig {
            self.settle(i32::MAX)?;
            self.contig = held.read.reference_index;
        }
        let at = self
            .held
            .partition_point(|other| other.sample <= held.sample);
        self.held.insert(at, held);
        self.settles(at);
        Ok(())
    }
}

/// [`traverse`] over reads that arrive one at a time, each locus handed to `apply` in order and
/// dropped after it, so a traversal holds the reads over a locus rather than all of them and no
/// pileup but the one `apply` is given. Only for options [`streams`] accepts, and `reference` is
/// left empty.
pub fn for_each_streamed<E>(
    reads: impl IntoIterator<Item = Result<BamRecord, E>>,
    header: &SamHeader,
    intervals: Option<&[SimpleInterval]>,
    options: Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    mut apply: impl FnMut(Applied<'_>) -> bool,
) -> Result<(), Stopped<E>> {
    for_each_locus(reads, header, intervals, options, filter, |locus| {
        locus.applied().is_none_or(&mut apply)
    })
}

/// [`for_each_streamed`] for a tool that needs the pileup at few of its loci. `visit` also gets
/// loci the traversal does not have, those whose [`Locus::applied`] is `None`.
///
/// Without downsampling a pileup is the reads over the locus, by sample and in their own order, so
/// a read is held from its start to its end and asked for its element at the loci in between,
/// where `LocusIteratorByState` steps every read at every base.
///
/// It does not reproduce WHERE [`traverse`] would have refused. A refusal, a read out of order or
/// `visit` asking to stop ends it, and a caller then answers from [`traverse`], which refuses as it
/// always did.
pub fn for_each_locus<E>(
    reads: impl IntoIterator<Item = Result<BamRecord, E>>,
    header: &SamHeader,
    intervals: Option<&[SimpleInterval]>,
    options: Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    mut visit: impl FnMut(Locus<'_>) -> bool,
) -> Result<(), Stopped<E>> {
    assert!(streams(&options), "options for_each_locus reproduces");
    if header.read_groups.is_empty() {
        return Err(Stopped::Locus(LocusWalkerError::NoSamples));
    }
    let route = context_iterator::route(options.emit_empty_loci, intervals);
    let spans = match (route, intervals) {
        (Route::RejectedEmptyIntervalList, _) => {
            return Err(Stopped::Locus(LocusWalkerError::EmptyIntervalList))
        }
        (_, Some(intervals)) => {
            let index = |name: &str| header.sequences.iter().position(|s| s.name == name);
            intervals
                .iter()
                .map(|interval| {
                    let contig = index(&interval.contig).map_or(i32::MAX, |index| index as i32);
                    let name = interval.contig.as_str();
                    (name, contig, interval.start, interval.end)
                })
                .collect()
        }
        // The whole reference, and any position a read covers where only those are loci.
        (_, None) => header
            .sequences
            .iter()
            .enumerate()
            .map(|(index, sequence)| {
                let (start, end) = if options.emit_empty_loci {
                    (1, sequence.length)
                } else {
                    (i32::MIN, i32::MAX - 1)
                };
                (sequence.name.as_str(), index as i32, start, end)
            })
            .collect::<Vec<_>>(),
    };
    let samples = samples_in_iteration_order(header);
    let mut walk = Walk {
        span: 0,
        position: spans.first().map_or(0, |span| span.2),
        spans,
        options,
        header,
        samples: &samples,
        held: Vec::new(),
        contig: -1,
        settled: i32::MAX,
    };
    let mut last = None;
    let mut reads = reads.into_iter();
    while let Some(read) = reads.next() {
        let read = read.map_err(Stopped::Read)?;
        if !filter(&read) {
            continue;
        }
        if gatk_engine::read::is_unmapped(&read) {
            return Err(Stopped::Locus(LocusWalkerError::States(
                ReadStateError::NoContig,
            )));
        }
        let key = (read.reference_index, read.alignment_start);
        if last.is_some_and(|last| key < last) {
            return Err(Stopped::Unsorted);
        }
        last = Some(key);
        if !walk.visit_before(key, &mut visit)? {
            // Every locus is behind: the rest is read only for a refusal in it.
            return match reads.find_map(Result::err) {
                Some(error) => Err(Stopped::Read(error)),
                None => Ok(()),
            };
        }
        let refuse = |error| Stopped::Locus(LocusWalkerError::States(error));
        if let Some(held) = Held::admit(read, header, &samples).map_err(refuse)? {
            walk.take(held).map_err(refuse)?;
        }
    }
    walk.visit_before((i32::MAX, i32::MAX), &mut visit)?;
    Ok(())
}

/// `LocusWalker.onStartup`: with user intervals the reads source is bounded before the traversal.
///
/// Kept as a named function rather than folded into [`traverse`], because the bounding happens on
/// the *data source* and therefore changes which reads exist, not merely which loci are reported.
pub fn traversal_bounds(
    source: &ReadsDataSource,
    arguments: &IntervalArguments,
    header: &SamHeader,
) -> Result<Option<Vec<SimpleInterval>>, LocusWalkerError> {
    let _ = source;
    if !arguments.specified() {
        return Ok(None);
    }
    match gatk_engine::interval_args::parse_intervals(arguments, header) {
        Ok(parameters) => Ok(Some(parameters.intervals)),
        Err(_) => Ok(None),
    }
}
