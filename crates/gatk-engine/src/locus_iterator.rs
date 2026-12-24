//! Ported from `org.broadinstitute.hellbender.utils.locusiterator.LocusIteratorByState`
//! (GATK 4.6.2.0).
//!
//! One pileup per covered locus, assembled from the per-read state machines that
//! [`crate::read_states::ReadStateManager`] keeps in step. This is what a `LocusWalker` iterates,
//! so which elements land in which pileup is every locus-based tool's output.
//!
//! Four decisions sit in the twenty lines that build each pileup:
//!
//!  * **the two exclusions are not symmetric.** A read whose current operator is `N` is skipped
//!    *before* the adaptor test; a read whose operator is `D` is skipped *inside* it. So a read
//!    sitting in an adaptor with a deletion is excluded once, by the adaptor, and a read with an
//!    `N` is excluded whatever the adaptor says. Reordering the two tests changes nothing on
//!    ordinary data and changes the pileup on exactly the reads that carry both;
//!  * **the adaptor test is per base, not per read.** `isBaseInsideAdaptor` compares this locus
//!    against the adaptor boundary, so the same read contributes to some loci and not others;
//!  * **the pileup is monolithic and in sample order.** The elements of every sample are
//!    concatenated in the declaration order of the samples, and the reference explains it kept it
//!    that way for the HaplotypeCaller's benefit;
//!  * **an empty locus produces no context at all.** The iterator loops until it has at least one
//!    element, so a position covered only by `N`s or only by adaptor bases is skipped in silence.
//!    Emitting empty loci is a different class's job, and not this one's.

use crate::alignment_state::{AlignmentStateMachine, MalformedRead};
use crate::pileup::PileupElement;
use crate::read_pileup::ReadPileup;
use crate::read_states::{ReadStateError, ReadStateManager};
use crate::read_utils;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

/// `ReadUtils.DEFAULT_ADAPTOR_SIZE`.
pub const DEFAULT_ADAPTOR_SIZE: i32 = 100;

/// `ReadUtils.isBaseInsideAdaptor`.
///
/// Two guards before the comparison, and both matter: a read whose adaptor boundary cannot be
/// computed is never inside one, and so is a read whose fragment is longer than 100 bases, which
/// is a *length* test rather than a position test.
pub fn is_base_inside_adaptor(read: &BamRecord, position: i32) -> bool {
    let Some(boundary) = read_utils::adaptor_boundary(read) else {
        return false;
    };
    if read.inferred_insert_size > DEFAULT_ADAPTOR_SIZE {
        return false;
    }
    if crate::read::is_reverse_strand(read) {
        position <= boundary
    } else {
        position >= boundary
    }
}

/// [`is_base_inside_adaptor`]'s two guards and boundary, once per read: the boundary and the
/// strand, or `None` when no base of the read is inside an adaptor.
pub fn adaptor_of(read: &BamRecord) -> Option<(i32, bool)> {
    let boundary = read_utils::adaptor_boundary(read)?;
    if read.inferred_insert_size > DEFAULT_ADAPTOR_SIZE {
        return None;
    }
    Some((boundary, crate::read::is_reverse_strand(read)))
}

/// The elements [`Contexts`] piles up of one read at the loci from `first` to `last`, deletions in
/// and `N`s out, each with its locus.
///
/// With reads in the order of their starts and no downsampler, a pileup is one element of each read
/// over the locus, in that order. So what a tool only adds up over its pileups is the same, to the
/// last bit, added up one read after the other: no pileup is made, and no state advanced per read
/// and locus.
pub fn elements_of<'a>(
    read: &'a BamRecord,
    window: (i32, i32),
    mut each: impl FnMut(i32, PileupElement<'a>),
) -> Result<(), MalformedRead> {
    pieces_of(read, window, |piece| match piece {
        Piece::Run(run) => (0..run.bases.len()).for_each(|at| {
            let (locus, element) = run.element(at);
            each(locus, element);
        }),
        Piece::One(locus, element) => each(locus, element),
    })
}

/// The bases strictly inside one aligned element of a read's cigar, or some of them.
///
/// None of them is before, after or next to an insertion, a deletion or a clip. What a tool makes of
/// each hangs on the base, its quality and the reference, so it can go over the three side by side.
pub struct Run<'a> {
    /// The locus of the first.
    pub locus: i32,
    pub bases: &'a [u8],
    pub quals: &'a [u8],
    pub first: PileupElement<'a>,
}

impl<'a> Run<'a> {
    /// The element of its base `at`, with its locus.
    pub fn element(&self, at: usize) -> (i32, PileupElement<'a>) {
        let (at, first) = (at as i32, &self.first);
        let element = PileupElement::new(
            first.read,
            first.offset + at,
            first.current_cigar_element,
            first.current_cigar_offset,
            first.offset_in_current_cigar + at,
        );
        (self.locus + at, element)
    }
}

/// Some of a read's elements: many alike, or one with its locus.
pub enum Piece<'a> {
    Run(Run<'a>),
    One(i32, PileupElement<'a>),
}

/// [`elements_of`], those of a [`Run`] handed over together.
pub fn pieces_of<'a>(
    read: &'a BamRecord,
    (first, last): (i32, i32),
    mut each: impl FnMut(Piece<'a>),
) -> Result<(), MalformedRead> {
    if read.alignment_start > last {
        return Ok(());
    }
    let (from, to) = match adaptor_of(read) {
        Some((boundary, true)) => (first.max(boundary.saturating_add(1)), last),
        Some((boundary, false)) => (first, last.min(boundary.saturating_sub(1))),
        None => (first, last),
    };
    // The locus the next cigar element starts at, and the offset of the read's base before it.
    let (mut locus, mut offset) = (read.alignment_start, -1);
    for (index, &element) in read.cigar.elements.iter().enumerate() {
        let length = element.length as i32;
        let on_read = element.op.consumes_read_bases();
        let on_genome = element.op.consumes_reference_bases();
        if element.op == Op::D && length > 0 && offset < 0 {
            return Err(MalformedRead::StartsWithDeletion);
        }
        if on_genome && element.op != Op::N {
            // Past the bases of a read shorter than its cigar there is no element.
            let held = if on_read {
                length.min(read.read_bases.len() as i32 - offset - 1)
            } else {
                length
            };
            let end = held.min(to.saturating_sub(locus).saturating_add(1));
            let start = from.saturating_sub(locus).max(0);
            let element = |at| {
                // A deletion stays at the base before it.
                let base = if on_read { offset + 1 + at } else { offset };
                PileupElement::new(read, base, element, index as i32, at)
            };
            let (mut at, past) = (start, end.min(length - 1));
            while at < end {
                let inside = (offset + 1 + at) as usize..(offset + 1 + past) as usize;
                match read.base_qualities.get(inside.clone()) {
                    Some(quals) if on_read && 0 < at && at < past => {
                        each(Piece::Run(Run {
                            locus: locus + at,
                            bases: &read.read_bases[inside],
                            quals,
                            first: element(at),
                        }));
                        at = past;
                    }
                    // Also of a read without its qualities, for whoever asks for one.
                    _ => {
                        each(Piece::One(locus + at, element(at)));
                        at += 1;
                    }
                }
            }
        }
        if on_read {
            offset += length;
        }
        if on_genome {
            locus += length;
        }
    }
    // The state machine finds this as it steps off the read's last locus.
    let deletion_last = (read.cigar.elements.last()).is_some_and(|element| element.op == Op::D);
    if deletion_last && locus - 1 <= last {
        return Err(MalformedRead::EndsWithDeletion);
    }
    Ok(())
}

/// `AlignmentContext`: a locus and its pileup.
pub struct AlignmentContext<'a> {
    pub contig: String,
    pub position: i32,
    pub pileup: ReadPileup<'a>,
}

/// What the iterator was configured with.
#[derive(Debug, Clone, Copy)]
pub struct LocusIteratorOptions {
    /// `includeReadsWithDeletionAtLoci`. `LocusWalker.includeDeletions()` defaults to true.
    pub include_deletions: bool,
    /// `includeReadsWithNsAtLoci`. `LocusWalker.includeNs()` defaults to false.
    pub include_ns: bool,
}

impl Default for LocusIteratorOptions {
    fn default() -> Self {
        LocusIteratorOptions {
            include_deletions: true,
            include_ns: false,
        }
    }
}

/// `LocusIteratorByState.lazyLoadNextAlignmentContext`, run to exhaustion.
///
/// Returns every context the iterator would yield, in order. The reference is lazy because the
/// HaplotypeCaller cares; the order and the contents are the same either way, and collecting them
/// is what makes the suite comparable line by line.
pub fn contexts<'a>(
    reads: impl IntoIterator<Item = &'a BamRecord>,
    samples: Vec<Option<String>>,
    header: &SamHeader,
    options: LocusIteratorOptions,
    states: ReadStateManager<'a>,
) -> Result<Vec<AlignmentContext<'a>>, ReadStateError> {
    contexts_filtered(reads, samples, header, options, states, &|_| true)
}

/// The same, with the walker's read filter applied first.
///
/// The filter runs before the iterator sees anything, so a filtered read is *absent* from the
/// pileup rather than present and ignored: it changes the depth, not only the reported set.
pub fn contexts_filtered<'a>(
    reads: impl IntoIterator<Item = &'a BamRecord>,
    samples: Vec<Option<String>>,
    header: &SamHeader,
    options: LocusIteratorOptions,
    states: ReadStateManager<'a>,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<Vec<AlignmentContext<'a>>, ReadStateError> {
    Contexts::new(reads, samples, header, options, states, filter).collect()
}

/// `LocusIteratorByState` as the iterator it is upstream: one context at a time, so a traversal
/// holds one pileup rather than every pileup of a contig. The first error ends the iteration.
pub struct Contexts<'a, 'h> {
    pending: std::collections::VecDeque<&'a BamRecord>,
    states: ReadStateManager<'a>,
    header: &'h SamHeader,
    options: LocusIteratorOptions,
    // The two streams the downsamplers draw from, and they are ONE EACH for the whole traversal.
    // `Utils.getRandomGenerator()` and `Utils.getRandomDataGenerator()` are static, seeded once at
    // class initialisation, and never reset between loci or samples: a generator built per locus
    // would restart the sequence and produce a different pileup at every depth.
    random: crate::java_random::JavaRandom,
    leveling: crate::well19937c::Well19937c,
    failed: bool,
    /// The last contig a context was made on, its name shared with every pileup there.
    contig: Option<(i32, std::sync::Arc<str>)>,
    /// A pileup's element list handed back by [`Self::recycle`], filled again for the next locus.
    spare: Vec<PileupElement<'a>>,
    /// The contig name of a context handed back, given to the next context on that contig.
    spare_contig: String,
}

impl<'a, 'h> Contexts<'a, 'h> {
    pub fn new(
        reads: impl IntoIterator<Item = &'a BamRecord>,
        samples: Vec<Option<String>>,
        header: &'h SamHeader,
        options: LocusIteratorOptions,
        states: ReadStateManager<'a>,
        filter: &dyn Fn(&BamRecord) -> bool,
    ) -> Contexts<'a, 'h> {
        let _ = samples;
        Contexts {
            pending: reads.into_iter().filter(|read| filter(read)).collect(),
            states,
            header,
            options,
            random: crate::java_random::JavaRandom::gatk(),
            leveling: crate::well19937c::Well19937c::gatk(),
            failed: false,
            contig: None,
            spare: Vec::new(),
            spare_contig: String::new(),
        }
    }

    /// Hands a context's element list back to be filled for a later locus: a caller that drops each
    /// context before taking the next saves an allocation per locus.
    pub fn recycle(&mut self, context: AlignmentContext<'a>) {
        let mut elements = context.pileup.elements;
        elements.clear();
        self.spare = elements;
        self.spare_contig = context.contig;
    }

    fn step(&mut self) -> Result<Option<AlignmentContext<'a>>, ReadStateError> {
        let (states, options, header) = (&mut self.states, self.options, self.header);
        // `readStates.hasNext()`: states in the system, or reads still to come.
        while !states.is_empty() || !self.pending.is_empty() {
            states.collect_pending_reads(
                &mut self.pending,
                header,
                &mut self.random,
                &mut self.leveling,
            )?;

            // `getLocation()`, which is null when nothing is in the system. The per-state loop
            // below is then empty, so the null never reaches a dereference.
            let location = states
                .first()
                .map(|state| (state.read.reference_index, state.machine.genome_position()));

            let capacity = states.by_sample.iter().map(|s| s.states.len()).sum();
            let mut elements = std::mem::take(&mut self.spare);
            elements.clear();
            elements.reserve(capacity);
            for per_sample in &states.by_sample {
                for state in &per_sample.states {
                    let op = state.machine.cigar_operator();
                    // First exclusion: an N is dropped before the adaptor is ever consulted.
                    if !options.include_ns && op == Some(Op::N) {
                        continue;
                    }
                    let position = location.map(|(_, p)| p).unwrap_or(0);
                    let inside = state.adaptor.is_some_and(|(boundary, reverse)| {
                        if reverse {
                            position <= boundary
                        } else {
                            position >= boundary
                        }
                    });
                    if inside {
                        continue;
                    }
                    // Second exclusion: a D is dropped only for a read the adaptor test let
                    // through.
                    if !options.include_deletions && op == Some(Op::D) {
                        continue;
                    }
                    if let Some(element) = PileupElement::from_state(state.read, &state.machine) {
                        elements.push(element);
                    }
                }
            }

            // Critical, and the reference says so: the states advance only after the current
            // offsets and location have been read.
            states.update_read_states(header)?;

            if elements.is_empty() {
                self.spare = elements;
            } else {
                let (reference_index, position) = location.expect("elements imply a location");
                let contig = match &self.contig {
                    Some((index, name)) if *index == reference_index => name.clone(),
                    _ => {
                        let name: std::sync::Arc<str> = header
                            .sequences
                            .get(reference_index as usize)
                            .map_or("", |s| s.name.as_str())
                            .into();
                        self.contig = Some((reference_index, name.clone()));
                        name
                    }
                };
                let pileup = ReadPileup::shared(contig.clone(), position, elements);
                let name = if *self.spare_contig == *contig {
                    std::mem::take(&mut self.spare_contig)
                } else {
                    contig.to_string()
                };
                return Ok(Some(AlignmentContext {
                    contig: name,
                    position,
                    pileup,
                }));
            }
        }
        Ok(None)
    }
}

impl<'a> Iterator for Contexts<'a, '_> {
    type Item = Result<AlignmentContext<'a>, ReadStateError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        let step = self.step();
        self.failed = step.is_err();
        step.transpose()
    }
}

/// `AlignmentStateMachine.getLocation`, for a caller that wants the position without the context.
pub fn location_of(machine: &AlignmentStateMachine) -> i32 {
    machine.genome_position()
}
