//! `AssemblyRegionWalker`, ported from `org.broadinstitute.hellbender.engine.AssemblyRegionWalker`
//! (GATK 4.6.2.0).
//!
//! The last of the five walker archetypes, and the one `HaplotypeCaller` and `Mutect2` are built
//! on. Everything under it is already ported: [`crate::activity_profile`] decides where a region
//! starts and stops, [`crate::assembly_region`] is what a region is, [`crate::locus_shards`] turns
//! a coverage gap into a locus, and [`crate::assembly_region_iterator`] is the traversal. This is
//! the layer above them, and it is thin. What it adds is worth naming because three of the four
//! things are invisible from any tool's own output.
//!
//! # One shard per contig, not one per interval
//!
//! `makeReadShards` groups the traversal intervals by contig and builds **one**
//! `MultiIntervalLocalReadShard` per group. Two `-L` arguments on the same contig therefore share
//! a shard, share an activity profile, and can end up in the same assembly region if the padding
//! joins them; two on different contigs cannot, whatever their distance in the file.
//!
//! # `apply` gets the padded span, not the active one
//!
//! The `ReferenceContext` and `FeatureContext` handed to `apply` are built over
//! `region.getPaddedSpan()`. A tool therefore reads reference bases and features outside the
//! territory it is allowed to call variants in, which is the whole point of the padding: assembling
//! over more sequence improves the calls inside the primary span.
//!
//! # `--force-active` changes the flag and not one boundary
//!
//! `forceActive` is applied in the traversal loop, **after** the iterator has produced the region:
//! `if (assemblyRegionArgs.forceActive) { assemblyRegion.setIsActive(true); }`. The regions were
//! already cut by the real activity, so the argument marks every one of them active without moving
//! a single edge. A port that folded it into the evaluator instead would return one enormous active
//! region, which is a different traversal with the same name.
//!
//! # The default filters are a `LocusWalker`'s, not a `ReadWalker`'s
//!
//! `WellformedReadFilter` **and** `ReadFilterLibrary.MappedReadFilter`. An unmapped read parked at
//! its mate's coordinate reaches a `ReadWalker` and never reaches this traversal.

use crate::assembly_region::RegionError;
use crate::assembly_region_iterator::{
    assembly_regions, group_intervals_by_contig, ActivityAnswer, AssemblyRegionArgs, ReadShard,
    RegionCutter, RegionFiller, TraversedRegion,
};
use crate::caller_errors::parts;
use crate::interval::SimpleInterval;
use crate::java_random::JavaRandom;
use crate::locus_iterator::AlignmentContext;
use crate::locus_iterator::{self, LocusIteratorOptions};
use crate::locus_shards::for_each_interval_context;
use crate::read_states::{DownsamplingInfo, ReadStateError, ReadStateManager};
use crate::read_utils;
use crate::variant_source::Located;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use std::rc::Rc;

/// `getDefaultReadFilters()`, in the order the base class declares them.
///
/// Kept as names rather than as functions because what is being ported here is the *list*: which
/// filters a tool inherits before the user touches anything. Applying them is the `gatk-readfilter`
/// crate's job in the tools that use it.
pub const DEFAULT_READ_FILTERS: [&str; 2] = ["WellformedReadFilter", "MappedReadFilter"];

/// `createDownsampler()`: a `PositionalDownsampler` **only** when the argument is above zero.
///
/// Zero is not "downsample to zero" and not an error: it is the absence of a downsampler. A
/// negative value never reaches here, because `validate()` refuses it first.
pub fn needs_downsampler(args: &AssemblyRegionArgs) -> bool {
    args.max_reads_per_alignment_start > 0
}

/// `makeReadShards`: group the traversal intervals by contig, one shard per group.
///
/// `None` is the shard constructor's `Utils.validateArg(intervalPadding >= 0, ...)`, which cannot
/// fire through the command line because `validate()` has already refused a negative padding.
pub fn make_read_shards(
    intervals: &[SimpleInterval],
    padding: i32,
    header: &SamHeader,
) -> Option<Vec<ReadShard>> {
    group_intervals_by_contig(intervals)
        .iter()
        .map(|group| ReadShard::new(group, padding, header))
        .collect()
}

/// What the traversal refuses, from either of the two layers that can refuse.
///
/// Keeping them apart matters for one case in particular: disabling the default read filters lets
/// a read with no read group through, and the refusal comes from the **sample partition** inside
/// `LocusIteratorByState` rather than from anything in the walker. The reference reports it as an
/// `IllegalStateException` reading "Offered read with sample name null to SamplePartitioner but
/// this sample wasn't provided as one of possible samples at construction", which names the layer.
#[derive(Debug, Clone, PartialEq)]
pub enum WalkerError {
    Region(RegionError),
    ReadState(ReadStateError),
    /// The reads source failing under a shard's query: a read that does not decode, or that the
    /// tool's transformers refuse, met when the traversal reaches it.
    Reads(String),
    /// A windowed walk with [`WalkerReads::strict_order`] met a read starting before the one
    /// before it: a window cannot give the pileups the whole shard does, so the caller walks the
    /// shard whole instead.
    Unsorted,
}

impl From<RegionError> for WalkerError {
    fn from(error: RegionError) -> WalkerError {
        WalkerError::Region(error)
    }
}

impl From<ReadStateError> for WalkerError {
    fn from(error: ReadStateError) -> WalkerError {
        WalkerError::ReadState(error)
    }
}

/// The class of [`ReadStateError::Malformed`].
pub const MALFORMED_READ: &str =
    "org.broadinstitute.hellbender.exceptions.UserException$MalformedRead";

impl WalkerError {
    /// The Java class the reference throws, as the dump prints it.
    pub fn class(&self) -> &'static str {
        match self {
            WalkerError::ReadState(ReadStateError::UndeclaredSample(_)) => {
                "java.lang.IllegalStateException"
            }
            WalkerError::ReadState(ReadStateError::Malformed(_)) => MALFORMED_READ,
            WalkerError::ReadState(ReadStateError::NoContig) => "java.lang.NullPointerException",
            WalkerError::ReadState(other) => parts(other).0,
            WalkerError::Region(error) => error.class(),
            WalkerError::Reads(_) => "UserException",
            _ => "java.lang.IllegalStateException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            WalkerError::ReadState(ReadStateError::UndeclaredSample(sample)) => format!(
                "Offered read with sample name {} to SamplePartitioner but this sample wasn't \
                 provided as one of possible samples at construction",
                sample.clone().unwrap_or_else(|| "null".to_string())
            ),
            WalkerError::Region(error) => error.message(),
            WalkerError::ReadState(ReadStateError::Malformed(message)) => message.clone(),
            WalkerError::ReadState(ReadStateError::NoContig) => {
                "Cannot invoke \"String.equals(Object)\" because the return value of \
                 \"org.broadinstitute.hellbender.utils.read.GATKRead.getContig()\" is null"
                    .to_string()
            }
            WalkerError::ReadState(other) => parts(other).1,
            WalkerError::Reads(message) => message.clone(),
            WalkerError::Unsorted => "reads out of coordinate order under a window".to_string(),
        }
    }
}

/// One locus as the traversal sees it: where it is and how deep it is.
///
/// The evaluator upstream receives the whole pileup, the reference context and the feature context.
/// A conformance probe needs the depth and nothing else, and passing the depth rather than the
/// pileup is what keeps this module free of the pileup's borrows.
pub struct LocusDepth {
    pub contig: String,
    pub position: i32,
    pub depth: usize,
}

impl Located for LocusDepth {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.position
    }
    fn stop(&self) -> i32 {
        self.position
    }
}

/// `AssemblyRegionWalker.traverse()`: every region every shard produces, in order.
///
/// `reads` must already have been through the read filters, as the shard's iterator applies them
/// before the traversal sees anything. `is_active` is the tool's `AssemblyRegionEvaluator`, given
/// the locus and its depth.
///
/// The shard loop is the reference's and its order matters: the shards come out of
/// `groupIntervalsByContig` in interval order, so the regions of chr1 all precede the regions of
/// chr2 even when the reads are interleaved.
pub fn traverse(
    reads: &[BamRecord],
    intervals: &[SimpleInterval],
    samples: &[Option<String>],
    args: &AssemblyRegionArgs,
    header: &SamHeader,
    is_active: &dyn Fn(&LocusDepth) -> f64,
) -> Result<Vec<TraversedRegion>, WalkerError> {
    let shards = make_read_shards(intervals, args.assembly_region_padding, header)
        .expect("a padding validate() has already accepted");

    let mut out = Vec::new();
    for shard in &shards {
        // The shard's iterator queries the reads over its **padded** intervals.
        let shard_reads: Vec<BamRecord> = reads
            .iter()
            .filter(|record| {
                let contig = contig_of(record, header);
                shard.padded_intervals.iter().any(|interval| {
                    interval.overlaps(&contig, read_utils::start(record), read_utils::end(record))
                })
            })
            .cloned()
            .collect();

        let states = ReadStateManager::new(samples.to_vec(), DownsamplingInfo::NONE)?;
        // `new LocusIteratorByState(reads, NONE, samples, header, true)`: the five-argument
        // constructor, deletions included and reads with an N at the locus left out.
        let contexts = locus_iterator::contexts(
            &shard_reads,
            samples.to_vec(),
            header,
            REGION_LOCUS_OPTIONS,
            states,
        )?;

        let loci: Vec<LocusDepth> = contexts
            .iter()
            .map(|context| LocusDepth {
                contig: context.contig.clone(),
                position: context.position,
                depth: context.pileup.size(),
            })
            .collect();

        let regions = assembly_regions(
            &loci,
            &shard_reads,
            shard,
            args,
            header,
            &|locus, context| match context {
                Some(context) => is_active(context),
                // A manufactured empty context. The evaluator is still called on it, with a pileup
                // of depth zero at that locus, and it is free to call the locus active: this is
                // where a port that skipped the empty contexts would silently stop asking.
                None => is_active(&LocusDepth {
                    contig: locus.interval.contig.clone(),
                    position: locus.interval.start,
                    depth: 0,
                }),
            },
        )?;
        out.extend(regions);
    }
    Ok(out)
}

/// What `AssemblyRegionIterator` builds its `LocusIteratorByState` with.
const REGION_LOCUS_OPTIONS: LocusIteratorOptions = LocusIteratorOptions {
    include_deletions: true,
    include_ns: false,
};

impl Located for AlignmentContext<'_> {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.position
    }
    fn stop(&self) -> i32 {
        self.position
    }
}

/// A shard's reads, one at a time, in the order the traversal reads them.
pub type ReadStream<'r> = Box<dyn Iterator<Item = Result<BamRecord, String>> + 'r>;

/// Where a [`RegionWalk`] reads a shard from: `query` answers the reads overlapping the shard's
/// padded intervals ([`overlaps_shard`]), through the tool's transformers and filters, in file
/// order. It is asked once of each shard, in their order.
pub struct WalkerReads<'r> {
    pub query: Box<dyn Fn(&ReadShard) -> ReadStream<'r> + 'r>,
    /// `Some(width)` when every stream is coordinate sorted: the loci are then walked `width` at a
    /// time and only the reads overlapping the window are held. `None` holds a whole shard.
    pub window: Option<i32>,
    /// With a window, check that the stream is coordinate sorted and end the walk with
    /// [`WalkerError::Unsorted`] where it is not, rather than trust it.
    pub strict_order: bool,
}

/// How wide [`WalkerReads::window`] walks: the reads held are the depth times this plus a read,
/// for each window in hand.
pub const WINDOW: i32 = 10_000;

impl<'r> WalkerReads<'r> {
    /// Every filtered read of the file, in hand: each shard picks out its own.
    pub fn held(reads: &'r [BamRecord], header: &'r SamHeader) -> WalkerReads<'r> {
        WalkerReads {
            query: Box::new(move |shard: &ReadShard| {
                let shard = shard.clone();
                Box::new(
                    reads
                        .iter()
                        .filter(move |read| overlaps_shard(read, &shard, header))
                        .cloned()
                        .map(Ok),
                )
            }),
            window: None,
            strict_order: false,
        }
    }
}

/// The shard's iterator: a read is in it when it overlaps one of the **padded** intervals.
pub fn overlaps_shard(record: &BamRecord, shard: &ReadShard, header: &SamHeader) -> bool {
    let contig = contig_of(record, header);
    let (start, end) = (read_utils::start(record), read_utils::end(record));
    let intervals = &shard.padded_intervals;
    // Sorted and merged, so the ends agreeing is one contig: on it only the last interval starting at or before the read's
    // end can overlap it, and a shard is one contig's.
    if intervals.first().map(|i| &i.contig) == intervals.last().map(|i| &i.contig) {
        let after = intervals.partition_point(|interval| interval.start <= end);
        return after > 0 && intervals[after - 1].overlaps(&contig, start, end);
    }
    intervals
        .iter()
        .any(|interval| interval.overlaps(&contig, start, end))
}

/// `createDownsampler()`, as the tool builds it, run a batch at a time: a batch ends where the
/// downsampler starts over, so running it batch by batch draws what running it over the whole
/// shard draws.
#[derive(Clone, Copy)]
pub struct Downsampler<'d> {
    /// Whether `next` starts a new batch after `previous`, in a batch that began with `first`.
    pub new_batch: &'d dyn Fn(&BamRecord, &BamRecord, &BamRecord) -> bool,
    /// The downsampler over one batch, drawing from the generator it is handed: the places in the
    /// batch of the reads it keeps, in the order it hands them out.
    pub run: &'d dyn Fn(&[BamRecord], &mut JavaRandom) -> Vec<usize>,
}

/// The reads a downsampler kept of a batch, moved out of it.
fn kept_reads(batch: Vec<BamRecord>, kept: &[usize]) -> std::collections::VecDeque<BamRecord> {
    if kept.iter().copied().eq(0..batch.len()) {
        return batch.into();
    }
    let mut batch: Vec<Option<BamRecord>> = batch.into_iter().map(Some).collect();
    kept.iter()
        .map(|&place| batch[place].take().expect("a read is kept once"))
        .collect()
}

/// A stretch of a shard, its loci and the reads its contexts are made of, for any thread to walk.
pub struct Window {
    loci: Vec<SimpleInterval>,
    /// The first and last position whose contexts are this window's.
    bounds: (i32, i32),
    reads: Vec<BamRecord>,
    /// How many of the reads, the first ones, the window before holds too.
    carried: usize,
    /// The start of the read handed out two before the next one, when the window was: every draw
    /// still to come is made after the regions followed by a covered locus before it are called.
    drawn_from: Option<i32>,
}

/// A [`Window`] walked: for each run of loci, how many, whether a read covers them, and what the
/// tool answered of each.
pub struct WalkedWindow<A> {
    window: Window,
    answers: Vec<(u32, bool, A)>,
    failure: Option<WalkerError>,
}

/// One more locus answered, counted with those before it while nothing changes.
fn push_answer<A: PartialEq>(answers: &mut Vec<(u32, bool, A)>, covered: bool, answer: A) {
    match answers.last_mut() {
        Some((loci, same, before)) if *same == covered && *before == answer => *loci += 1,
        _ => answers.push((1, covered, answer)),
    }
}

impl Window {
    /// The loci to walk.
    pub fn loci(&self) -> &[SimpleInterval] {
        &self.loci
    }

    /// The reads in the order a pileup holds them, one of the samples after the other: at each
    /// locus it has what [`locus_iterator::elements_of`] gives of each.
    ///
    /// `None` if they are not in the order of their starts, or one is unmapped, of none of the samples
    /// or lacks its bases or qualities, or the window has no locus: only [`Self::walk`] tells what
    /// becomes of these.
    pub fn reads_as_piled_up(
        &self,
        samples: &[Option<String>],
        header: &SamHeader,
    ) -> Option<Vec<&BamRecord>> {
        let start = |read: &BamRecord| (read.reference_index, read.alignment_start);
        if self.loci.is_empty() || !self.reads.is_sorted_by_key(start) {
            return None;
        }
        let mut by_sample = vec![Vec::new(); samples.len()];
        for read in &self.reads {
            if crate::read::is_unmapped(read)
                || read.read_bases.is_empty()
                || read.base_qualities.len() != read.read_bases.len()
            {
                return None;
            }
            let sample = crate::read_group::attribute(read, header, "SM");
            let index = samples.iter().position(|s| s.as_deref() == sample)?;
            by_sample[index].push(read);
        }
        Some(by_sample.concat())
    }

    /// The window as [`Self::walk`] leaves it, for a tool that worked out itself, of each locus in
    /// turn, whether a read covers it and what it makes of it.
    pub fn answered<A: PartialEq>(
        self,
        loci: impl IntoIterator<Item = (bool, A)>,
    ) -> WalkedWindow<A> {
        let mut answers = Vec::new();
        for (covered, answer) in loci {
            push_answer(&mut answers, covered, answer);
        }
        WalkedWindow {
            window: self,
            answers,
            failure: None,
        }
    }

    /// `is_active` asked of each locus in turn, with its `AlignmentContext`, `None` where no read
    /// covers it.
    ///
    /// Each window is over a fresh `LocusIteratorByState` fed the reads overlapping it and nothing
    /// else, whose contexts before the window are dropped. A sorted stream makes that the same
    /// pileups: every read is taken in at its own start, so the states at a locus are the reads
    /// overlapping it in stream order, whatever came before.
    ///
    /// The window without a locus, a shard's last, has the reads from its last locus on: upstream
    /// pulls their contexts too, and is refused what they refuse. All of them are before the
    /// window here, and the first draw goes through them.
    pub fn walk<A: PartialEq>(
        self,
        samples: &[Option<String>],
        header: &SamHeader,
        is_active: &mut dyn FnMut(&SimpleInterval, Option<&AlignmentContext<'_>>) -> A,
    ) -> WalkedWindow<A> {
        let (first, last) = self.bounds;
        let mut answers: Vec<(u32, bool, A)> = Vec::new();
        let mut failure = None;
        if !self.reads.is_empty() || !self.loci.is_empty() {
            match ReadStateManager::new(samples.to_vec(), DownsamplingInfo::NONE) {
                Err(error) => failure = Some(error),
                Ok(states) => {
                    // Drawn one locus at a time: a contig's pileups held together are gigabytes.
                    let mut contexts = locus_iterator::Contexts::new(
                        &self.reads,
                        samples.to_vec(),
                        header,
                        REGION_LOCUS_OPTIONS,
                        states,
                        &|_| true,
                    );
                    let Ok(()) = for_each_interval_context(
                        |mut spent| loop {
                            if let Some(spent) = spent.take() {
                                contexts.recycle(spent);
                            }
                            match contexts.next()? {
                                Ok(context) if context.position < first => spent = Some(context),
                                Ok(context) => {
                                    return (context.position <= last).then_some(context)
                                }
                                Err(error) => {
                                    failure = Some(error);
                                    return None;
                                }
                            }
                        },
                        &self.loci,
                        header,
                        |locus, context| {
                            // shortcut: the next covered locus is looked for among the interval
                            // loci only, so a context in a gap between intervals or in the padding
                            // after the last one is missed; that matters only for a region readied
                            // in an interval's uncovered tail with a deep start in the gap or
                            // padding after it. Walk those contexts if a run ever disagrees.
                            let answer = is_active(&locus.interval, context);
                            push_answer(&mut answers, context.is_some(), answer);
                            Ok::<(), std::convert::Infallible>(())
                        },
                    );
                }
            }
        }
        WalkedWindow {
            window: self,
            answers,
            failure: failure.map(WalkerError::from),
        }
    }
}

/// The shard's stream through the downsampler, a batch at a time, which can stop before a batch
/// whose downsampling draws from the generator.
struct Gated<'r> {
    input: ReadStream<'r>,
    /// What was read of the input ahead of the batch being made.
    ahead: std::collections::VecDeque<Result<BamRecord, String>>,
    out: std::collections::VecDeque<BamRecord>,
    /// A batch that draws, stopped before until [`RegionWalk::draw`].
    held_back: Option<Vec<BamRecord>>,
    /// The starts of the last two reads handed out.
    last: [Option<i32>; 2],
    /// Whether the tool has a downsampler at all: [`needs_downsampler`].
    downsamples: bool,
}

enum Pulled {
    Read(BamRecord),
    /// Past the bound, or out of reads.
    Beyond,
    /// The batch starting there would draw.
    Draws(i32),
    Failed(String),
}

impl Gated<'_> {
    /// What the input gives `at` items from here, which stays to be taken.
    fn peek(&mut self, at: usize) -> Option<&Result<BamRecord, String>> {
        while self.ahead.len() <= at {
            let next = self.input.next()?;
            self.ahead.push_back(next);
        }
        self.ahead.get(at)
    }

    fn take(&mut self) -> Result<BamRecord, String> {
        self.ahead.pop_front().expect("just peeked")
    }

    fn pull(
        &mut self,
        bound: i32,
        downsampler: Downsampler<'_>,
        random: &mut JavaRandom,
        stop_at_draws: bool,
    ) -> Pulled {
        loop {
            if let Some(read) = self.out.front() {
                if read_utils::start(read) > bound {
                    return Pulled::Beyond;
                }
                let read = self.out.pop_front().expect("just looked");
                self.last = [self.last[1], Some(read_utils::start(&read))];
                return Pulled::Read(read);
            }
            if let Some(batch) = &self.held_back {
                return Pulled::Draws(read_utils::start(&batch[0]));
            }
            match self.peek(0) {
                None => return Pulled::Beyond,
                Some(Ok(read)) if read_utils::start(read) > bound => return Pulled::Beyond,
                Some(Ok(_)) => {}
                Some(Err(_)) => {
                    return Pulled::Failed(self.take().expect_err("just peeked"));
                }
            }
            let mut batch = vec![self.take().expect("just peeked")];
            while let Some(Ok(next)) = self.peek(0) {
                let previous = batch.last().expect("a batch starts with a read");
                if (downsampler.new_batch)(&batch[0], previous, next) {
                    break;
                }
                batch.push(self.take().expect("just peeked"));
            }
            // The downsampler hands out nothing of a batch before it takes in a read of the next one,
            // and the read filter ahead of it gives that read once it has the one after.
            let refused = |next: Option<&Result<_, _>>| matches!(next, Some(Err(_)));
            if self.downsamples && (refused(self.peek(0)) || refused(self.peek(1))) {
                continue;
            }
            if stop_at_draws {
                // Whether a batch draws is its reads' doing, not the generator's.
                let mut trial = JavaRandom::new(0);
                let kept = (downsampler.run)(&batch, &mut trial);
                if trial != JavaRandom::new(0) {
                    self.held_back = Some(batch);
                } else {
                    self.out = kept_reads(batch, &kept);
                }
            } else {
                let kept = (downsampler.run)(&batch, random);
                self.out = kept_reads(batch, &kept);
            }
        }
    }
}

/// What [`RegionWalk::step`] gives.
pub enum Step {
    /// The next window, to be walked and taken back in its turn.
    Window(Window),
    /// The downsampler draws next: every window is to be taken back and every region handed out
    /// called, then [`RegionWalk::draw`].
    Draws,
    Done,
}

/// The shards' traversal, a window at a time: the windows are walked on any thread and taken back
/// in order, and the regions handed out come in the reference's order with the generator's draws.
///
/// The reference pulls reads lazily. `PushToPullIterator` downsamples a start's reads when it hands
/// out the last read before them, htsjdk's `PeekableIterator` under `LocusIteratorByState` holds one
/// more, and `LocusIteratorByState` takes in a start's reads when it reaches that locus, so a start's
/// draws come once the locus iterator has taken in the read two before its first kept read.
/// `IntervalAlignmentContextIterator` holds the context after the locus it hands out, and
/// `AssemblyRegionIterator` readies the next region before the walker calls the one it hands out.
/// So the regions readied before a start's draws are those whose next covered locus comes before
/// that read's start. All of them but the last are called before the draws; the last, and every
/// region after it, after them. Once the loci run out, every draw left is made.
///
/// A region is filled with the reads its own loci were walked over, and only if the tool reads it.
pub struct RegionWalk<'a, 'r> {
    reads: &'a WalkerReads<'r>,
    shards: std::vec::IntoIter<ReadShard>,
    args: &'a AssemblyRegionArgs,
    header: &'a SamHeader,
    downsampler: Downsampler<'a>,
    stop_at_draws: bool,
    /// The activity alone is walked for, as `ActivityProfileStateIterator` does: nothing pulls a
    /// context after the one at a shard's last locus, or the first past it where that has none.
    pub activity_alone: bool,
    /// The shards begun and not yet out of regions: the last is the one being read.
    open: std::collections::VecDeque<ShardWalk<'a, 'r>>,
}

struct ShardWalk<'a, 'r> {
    /// The loci left, by window: a window's intervals and its first and last position.
    windows: std::collections::VecDeque<(Vec<SimpleInterval>, (i32, i32))>,
    stream: Gated<'r>,
    /// The next window's reads so far, `carried` of them from the window before.
    gathered: Vec<BamRecord>,
    carried: usize,
    /// Under [`WalkerReads::strict_order`], the last place the stream reached and whether a read
    /// came in before it.
    order: Rc<std::cell::Cell<((i32, i32), bool)>>,
    /// Every read is in a window.
    read: bool,
    /// Where the window past the last locus looks for a first context.
    past: i32,
    /// What the stream was refused, while a window of the loci before it is out.
    failed: Option<String>,
    /// The windows handed out and not taken back.
    out: usize,
    /// `None` once the last window is back.
    cutter: Option<RegionCutter<'a>>,
    /// For each region ready, the first covered locus after the one it was readied at.
    covered_after: std::collections::VecDeque<Option<i32>>,
    /// [`Window::drawn_from`] of the last window taken back.
    drawn_from: Option<i32>,
    regions: RegionFiller<'a, std::iter::Empty<BamRecord>>,
}

impl<'a, 'r> RegionWalk<'a, 'r> {
    /// `stop_at_draws` for a tool whose regions draw from the generator too.
    pub fn new(
        reads: &'a WalkerReads<'r>,
        shards: Vec<ReadShard>,
        args: &'a AssemblyRegionArgs,
        header: &'a SamHeader,
        downsampler: Downsampler<'a>,
        stop_at_draws: bool,
    ) -> Self {
        RegionWalk {
            reads,
            shards: shards.into_iter(),
            args,
            header,
            downsampler,
            stop_at_draws,
            activity_alone: false,
            open: Default::default(),
        }
    }

    /// The next window, whatever has not been taken back yet.
    pub fn step(&mut self, random: &mut JavaRandom) -> Result<Step, WalkerError> {
        loop {
            if let Some(shard) = self.open.back_mut() {
                match shard.step(self.downsampler, random, self.stop_at_draws)? {
                    Step::Done => {}
                    step => return Ok(step),
                }
            }
            let Some(shard) = self.shards.next() else {
                return Ok(Step::Done);
            };
            let mut walk = ShardWalk::new(self.reads, &shard, self.args, self.header);
            if let (true, Some(last)) = (self.activity_alone, shard.intervals.last()) {
                walk.past = last.end;
            }
            self.open.push_back(walk);
        }
    }

    /// The draws [`Step::Draws`] stopped before.
    pub fn draw(&mut self, random: &mut JavaRandom) {
        let shard = self.open.back_mut().expect("a shard is being read");
        let batch = shard.stream.held_back.take().expect("a batch that draws");
        let kept = (self.downsampler.run)(&batch, random);
        shard.stream.out = kept_reads(batch, &kept);
    }

    /// The first window still out, walked: the regions it readies are cut. `answer` turns what
    /// the tool made of each locus into its activity.
    pub fn take_back<A: Clone>(
        &mut self,
        walked: WalkedWindow<A>,
        answer: &mut dyn FnMut(i32, A) -> ActivityAnswer,
    ) -> Result<(), WalkerError> {
        (self.open.iter_mut())
            .find(|shard| shard.out > 0)
            .expect("a window is out")
            .take_back(walked, answer)
    }

    /// Whether a region can be called now, whatever is still to be drawn.
    pub fn is_releasable(&mut self) -> bool {
        while let Some(shard) = self.open.front() {
            if shard.cutter.is_some() || !shard.regions.ready().is_empty() {
                return shard.is_releasable();
            }
            self.open.pop_front();
        }
        false
    }

    /// The next region, with its reads to [fill](TraversedRegion::fill) it with if `needs_reads`
    /// says so of its activity.
    pub fn next_region(
        &mut self,
        needs_reads: &dyn Fn(bool) -> bool,
    ) -> Option<Result<TraversedRegion, WalkerError>> {
        if !self.is_releasable() {
            return None;
        }
        let shard = self.open.front_mut().expect("it has a region");
        shard.covered_after.pop_front();
        let region = if needs_reads(self.args.force_active || shard.regions.ready()[0].is_active())
        {
            shard.regions.next_shared()
        } else {
            shard.regions.next_unfilled()
        };
        Some(region?.map_err(WalkerError::from))
    }
}

impl<'a, 'r> ShardWalk<'a, 'r> {
    fn new(
        reads: &WalkerReads<'r>,
        shard: &ReadShard,
        args: &'a AssemblyRegionArgs,
        header: &'a SamHeader,
    ) -> Self {
        // A whole shard is one window with no bounds.
        let windows = match reads.window {
            None => [(shard.intervals.clone(), (i32::MIN, i32::MAX))].into(),
            Some(width) => shard
                .intervals
                .iter()
                .flat_map(|interval| {
                    (interval.start..=interval.end)
                        .step_by(width.max(1) as usize)
                        .map(move |start| {
                            let end = start.saturating_add(width.max(1) - 1).min(interval.end);
                            (
                                vec![SimpleInterval {
                                    contig: interval.contig.clone(),
                                    start,
                                    end,
                                }],
                                (start, end),
                            )
                        })
                })
                .collect(),
        };
        let order = Rc::new(std::cell::Cell::new(((i32::MIN, i32::MIN), false)));
        let mut input = (reads.query)(shard);
        if reads.strict_order && reads.window.is_some() {
            let order = order.clone();
            input = Box::new(input.inspect(move |read| {
                if let Ok(read) = read {
                    let (last, unsorted) = order.get();
                    let here = (read.reference_index, read.alignment_start);
                    order.set((here.max(last), unsorted || here < last));
                }
            }));
        }
        ShardWalk {
            windows,
            stream: Gated {
                input,
                ahead: Default::default(),
                out: Default::default(),
                held_back: None,
                last: [None, None],
                downsamples: needs_downsampler(args),
            },
            gathered: Vec::new(),
            carried: 0,
            order,
            read: false,
            past: i32::MAX,
            failed: None,
            out: 0,
            cutter: Some(RegionCutter::new(shard, args, header)),
            covered_after: Default::default(),
            drawn_from: None,
            regions: RegionFiller::new(std::iter::empty(), Vec::new(), args.force_active, header),
        }
    }

    fn step(
        &mut self,
        downsampler: Downsampler<'_>,
        random: &mut JavaRandom,
        stop_at_draws: bool,
    ) -> Result<Step, WalkerError> {
        if self.read {
            return Ok(Step::Done);
        }
        if let Some(error) = self.failed.take() {
            return Err(WalkerError::Reads(error));
        }
        // Past the last locus, the reads left are the padding's, and those over that locus.
        let (mut loci, (mut first, mut last)) = match self.windows.front_mut() {
            Some((loci, bounds)) => (std::mem::take(loci), *bounds),
            None => (Vec::new(), (i32::MAX, i32::MAX)),
        };
        let draws = loop {
            match (self.stream).pull(last, downsampler, random, stop_at_draws) {
                Pulled::Read(read) => self.gathered.push(read),
                Pulled::Beyond => break None,
                Pulled::Failed(error) => {
                    self.failed = Some(error);
                    break None;
                }
                Pulled::Draws(start) => break Some(start),
            }
        };
        if self.order.get().1 {
            return Err(WalkerError::Unsorted);
        }
        if let Some(error) = self.failed.take() {
            // `PeekableIterator` holds the last read handed out and meets the refused one as it gives
            // the read before it: the loci before that one are walked first.
            // shortcut: where that read is in the window before, that one was walked to its end.
            let Some(from) = self.stream.last[0] else {
                return Err(WalkerError::Reads(error));
            };
            self.failed = Some(error);
            loci.retain(|interval| interval.start < from);
            for interval in &mut loci {
                interval.end = interval.end.min(from - 1);
            }
            let taken_in = match from > first {
                true => (self.gathered.iter())
                    .take_while(|read| read_utils::start(read) < from)
                    .count(),
                false => 0,
            };
            self.gathered.truncate(taken_in);
            last = from - 1;
        }
        match draws {
            // A batch that draws ends the window before its start: its reads are needed only
            // from there, and the rest of the window is walked once it has been drawn.
            Some(start) if start > first => {
                let rest = (loci.iter().filter(|interval| interval.end >= start))
                    .map(|interval| SimpleInterval {
                        start: interval.start.max(start),
                        ..interval.clone()
                    })
                    .collect();
                loci.retain(|interval| interval.start < start);
                for interval in &mut loci {
                    interval.end = interval.end.min(start - 1);
                }
                self.windows[0] = (rest, (start, last));
                last = start - 1;
            }
            Some(_) => {
                if let Some(window) = self.windows.front_mut() {
                    window.0 = loci;
                }
                if self.out == 0 {
                    self.drawn_from = self.stream.last[0];
                }
                return Ok(Step::Draws);
            }
            None if self.failed.is_some() => {}
            None => self.read = self.windows.pop_front().is_none(),
        }
        if self.read {
            first = self.past;
        }
        let next = (self.windows.front().map(|window| window.1 .0))
            .or(loci.last().map(|interval| interval.end))
            .unwrap_or(i32::MAX);
        let shared: Vec<BamRecord> = (self.gathered.iter())
            // An unmapped read is before every place, and waits for the reads ahead of it to end.
            .filter(|read| read_utils::end(read) >= next || crate::read::is_unmapped(read))
            .cloned()
            .collect();
        self.out += 1;
        Ok(Step::Window(Window {
            loci,
            bounds: (first, last),
            carried: std::mem::replace(&mut self.carried, shared.len()),
            reads: std::mem::replace(&mut self.gathered, shared),
            drawn_from: self.stream.last[0],
        }))
    }

    fn take_back<A: Clone>(
        &mut self,
        walked: WalkedWindow<A>,
        answer: &mut dyn FnMut(i32, A) -> ActivityAnswer,
    ) -> Result<(), WalkerError> {
        self.out -= 1;
        self.drawn_from = walked.window.drawn_from;
        let cutter = self.cutter.as_mut().expect("a window was out");
        let mut positions =
            (walked.window.loci.iter()).flat_map(|interval| interval.start..=interval.end);
        for (loci, covered, seen) in walked.answers {
            for position in positions.by_ref().take(loci as usize) {
                if covered {
                    for after in self.covered_after.iter_mut().rev() {
                        if after.is_some() {
                            break;
                        }
                        *after = Some(position);
                    }
                }
                cutter.add(position, || answer(position, seen.clone()))?;
                if cutter.ready_len() > 0 {
                    self.covered_after.push_back(None);
                    self.regions.add_regions(cutter.take_ready(1));
                }
            }
        }
        if let Some(error) = walked.failure {
            return Err(error);
        }
        let reads = walked.window.reads.into_iter().skip(walked.window.carried);
        (self.regions).add_reads(reads.filter(|read| !crate::read::is_unmapped(read)));
        if self.read && self.out == 0 {
            let cutter = self.cutter.take().expect("just used");
            self.regions.add_regions(cutter.finish()?);
        }
        Ok(())
    }

    /// While loci are still walked, the first region waits for the one after it. Asked once a
    /// region, so no more than those two are looked at.
    fn is_releasable(&self) -> bool {
        if self.cutter.is_none() {
            return !self.regions.ready().is_empty();
        }
        let covered = |at| self.covered_after.get(at).copied().flatten();
        (self.drawn_from).is_some_and(|from| {
            [0, 1]
                .map(covered)
                .iter()
                .all(|locus| locus.is_some_and(|locus| locus < from))
        })
    }
}

fn contig_of(record: &BamRecord, header: &SamHeader) -> String {
    usize::try_from(record.reference_index)
        .ok()
        .and_then(|index| header.sequences.get(index))
        .map(|sequence| sequence.name.clone())
        .unwrap_or_else(|| "null".to_string())
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::text_parse::parse_cigar;

    #[test]
    fn a_refusal_of_a_pileup_keeps_its_class() {
        let class = |error| WalkerError::ReadState(error).class();
        assert_eq!(
            class(ReadStateError::NoContig),
            "java.lang.NullPointerException"
        );
        assert_eq!(
            class(ReadStateError::DownsamplingUnsupported),
            crate::java_exception::PORT_LIMITATION
        );
    }

    fn header() -> SamHeader {
        let mut header = SamHeader::default();
        (header.sequences).push(htsjdk_bam::header::SequenceRecord::new("chr1", 100));
        for (id, sample) in [("a", "one"), ("b", "two"), ("c", "other")] {
            let mut group = htsjdk_bam::header::ReadGroup::new(id);
            group.attributes.set("SM", sample);
            header.read_groups.push(group);
        }
        header
    }

    fn read(name: &str, start: i32, cigar: &str) -> BamRecord {
        let cigar = parse_cigar(cigar).unwrap();
        let length = cigar.read_length() as usize;
        let mut read = BamRecord {
            read_name: name.to_string(),
            reference_index: 0,
            alignment_start: start,
            cigar,
            read_bases: vec![b'A'; length],
            base_qualities: vec![30; length],
            ..BamRecord::default()
        };
        let group = htsjdk_bam::tag::TagValue::Str(name[..1].to_string());
        read.tags.insert(htsjdk_bam::tag::Tag::new(b"RG"), group);
        read
    }

    fn window(reads: &[BamRecord], loci: &[(i32, i32)]) -> Window {
        Window {
            loci: (loci.iter())
                .map(|(start, end)| SimpleInterval::new("chr1", *start, *end).unwrap())
                .collect(),
            bounds: (1, 100),
            reads: reads.to_vec(),
            carried: 0,
            drawn_from: None,
        }
    }

    /// The reads are taken without a walk only where the walk would refuse none of them.
    #[test]
    fn a_window_s_reads_are_piled_up_by_sample_or_left_to_the_walk() {
        let samples = [Some("one".to_string()), Some("two".to_string())];
        let good = [
            read("b1", 3, "5M"),
            read("a1", 3, "5M"),
            read("b2", 4, "5M"),
        ];
        let piled = |reads: &[BamRecord], loci: &[(i32, i32)]| {
            let window = window(reads, loci);
            let reads = window.reads_as_piled_up(&samples, &header())?;
            Some((reads.iter()).fold(String::new(), |names, read| names + &read.read_name))
        };
        assert_eq!(piled(&good, &[(1, 9)]).as_deref(), Some("a1b1b2"));
        assert_eq!(piled(&good, &[]), None);
        assert_eq!(piled(&[], &[(1, 9)]).as_deref(), Some(""));
        let with = |change: &dyn Fn(&mut BamRecord)| {
            let mut reads = good.clone();
            change(&mut reads[1]);
            piled(&reads, &[(1, 9)])
        };
        assert_eq!(with(&|read| read.alignment_start = 5), None);
        assert_eq!(with(&|read| read.flags = 4), None);
        assert_eq!(with(&|read| read.base_qualities.truncate(4)), None);
        assert_eq!(
            with(&|read| {
                read.read_bases.clear();
                read.base_qualities.clear();
            }),
            None
        );
        let stranger = [read("c1", 3, "5M")];
        assert_eq!(piled(&stranger, &[(1, 9)]), None);
    }

    /// A shard's last window has no locus, and its reads are taken in all the same.
    #[test]
    fn a_read_is_refused_in_a_window_without_a_locus() {
        let samples = [Some("one".to_string())];
        let walked = |reads: &[BamRecord]| {
            let walked = window(reads, &[]).walk(&samples, &header(), &mut |_, _| ());
            walked.failure.map(|error| error.class())
        };
        assert_eq!(walked(&[]), None);
        assert_eq!(walked(&[read("a1", 3, "5M")]), None);
        assert_eq!(walked(&[read("a1", 3, "2D5M")]), Some(MALFORMED_READ));
    }
}
