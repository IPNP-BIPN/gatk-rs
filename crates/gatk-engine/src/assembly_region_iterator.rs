//! The assembly-region traversal, ported from `engine.AssemblyRegionIterator`,
//! `engine.MultiIntervalLocalReadShard` and `engine.spark.AssemblyRegionArgumentCollection`
//! (GATK 4.6.2.0).
//!
//! This is where [`crate::activity_profile`], [`crate::assembly_region`] and
//! [`crate::locus_shards`] meet: loci go in, assembly regions come out, and every region carries
//! the reads that overlap its padded span. `HaplotypeCaller` and `Mutect2` are this loop plus an
//! assembler.
//!
//! # A shard has two interval lists and they are not the same list
//!
//! `MultiIntervalLocalReadShard` builds both of them through `IntervalUtils.getIntervalsWithFlanks`,
//! the padded one with the padding and the unpadded one with **zero**. Passing zero is not a no-op:
//! the function sorts and merges with `IntervalMergingRule.ALL` whatever the padding is, so
//! `getIntervals()` is already sorted and already has its adjacent intervals joined. The reads are
//! queried over the padded list and the loci are walked over the unpadded one, so a read can be in
//! the shard without any of its bases being a locus.
//!
//! # The ordering that the comment insists on
//!
//! Inside the loop, the profile is popped **before** the current pileup is added, and the
//! `forceConversion` flag is `pileup.getStart() != profile.getEnd() + 1`. The upstream comment says
//! "Ordering matters here", and it does: adding first would make the profile contiguous with the
//! new pileup and the force would never fire, so a region would never be closed at a gap in the
//! loci. The gap is exactly what [`crate::locus_shards`] manufactures empty contexts to avoid
//! *inside* an interval; between two intervals the gap is real and this is what notices it.
//!
//! # A region is not ready when it is popped
//!
//! A region popped from the profile goes into a queue and only comes out once the locus iterator
//! has advanced **past the end of its padded span**, because until then the reads that belong in it
//! have not been read. That is the whole reason the read cache exists.
//!
//! # Why an eager port is faithful here
//!
//! Upstream the reads are pulled lazily and cached as the locus iterator consumes them; here the
//! contexts and the reads are both already in hand. The two agree because a region is only filled
//! after the locus iterator has passed the end of its padded span, so every read that could belong
//! to it has necessarily been consumed by then. The reference makes that explicit at the end of the
//! traversal, where it drains the underlying iterator by hand "to guarantee that the reads in the
//! final padded region end up in our read cache". A port that filled regions early would differ;
//! one that fills them at the same points cannot.

use crate::activity_profile::ActivityProfile;
use crate::assembly_region::{AssemblyRegion, RegionError};
use crate::interval::SimpleInterval;
use crate::interval_args::with_flanks;
use crate::locus_shards::{for_each_interval_context, is_after, EmittedLocus, Span};
use crate::read_utils;
use crate::variant_source::Located;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use std::sync::Arc;

/// `AssemblyRegionArgumentCollection.DEFAULT_MIN_ASSEMBLY_REGION_SIZE`.
pub const DEFAULT_MIN_ASSEMBLY_REGION_SIZE: i32 = 50;
/// `DEFAULT_MAX_ASSEMBLY_REGION_SIZE`.
pub const DEFAULT_MAX_ASSEMBLY_REGION_SIZE: i32 = 300;
/// `DEFAULT_ASSEMBLY_REGION_PADDING`.
pub const DEFAULT_ASSEMBLY_REGION_PADDING: i32 = 100;
/// `DEFAULT_MAX_READS_PER_ALIGNMENT`.
pub const DEFAULT_MAX_READS_PER_ALIGNMENT: i32 = 50;
/// `DEFAULT_ACTIVE_PROB_THRESHOLD`.
pub const DEFAULT_ACTIVE_PROB_THRESHOLD: f64 = 0.002;
/// `DEFAULT_MAX_PROB_PROPAGATION_DISTANCE`.
pub const DEFAULT_MAX_PROB_PROPAGATION_DISTANCE: i32 = 50;

/// `AssemblyRegionArgumentCollection`, with the defaults the base class declares.
///
/// A tool may override any of the `defaultX()` methods, so these are the *base* defaults and not
/// necessarily `HaplotypeCaller`'s. Keeping them as constants rather than inlining them is what
/// makes an override visible as a difference.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyRegionArgs {
    pub min_assembly_region_size: i32,
    pub max_assembly_region_size: i32,
    pub active_prob_threshold: f64,
    pub max_prob_propagation_distance: i32,
    pub force_active: bool,
    pub assembly_region_padding: i32,
    pub max_reads_per_alignment_start: i32,
    pub indel_padding_for_genotyping: i32,
    pub snp_padding_for_genotyping: i32,
    pub str_padding_for_genotyping: i32,
    pub max_extension_into_region_padding: i32,
}

impl Default for AssemblyRegionArgs {
    fn default() -> Self {
        AssemblyRegionArgs {
            min_assembly_region_size: DEFAULT_MIN_ASSEMBLY_REGION_SIZE,
            max_assembly_region_size: DEFAULT_MAX_ASSEMBLY_REGION_SIZE,
            active_prob_threshold: DEFAULT_ACTIVE_PROB_THRESHOLD,
            max_prob_propagation_distance: DEFAULT_MAX_PROB_PROPAGATION_DISTANCE,
            force_active: false,
            assembly_region_padding: DEFAULT_ASSEMBLY_REGION_PADDING,
            max_reads_per_alignment_start: DEFAULT_MAX_READS_PER_ALIGNMENT,
            indel_padding_for_genotyping: 75,
            snp_padding_for_genotyping: 20,
            str_padding_for_genotyping: 75,
            max_extension_into_region_padding: 25,
        }
    }
}

/// What `AssemblyRegionArgumentCollection.validate` refuses, in the order it checks.
///
/// Every one of these is a `CommandLineException.BadArgumentValue`, but Barclay renders its two
/// constructors differently and the golden is what said so: the one-argument form prefixes
/// `Illegal argument value: `, while the two-argument form names the argument and its value. The
/// last two refusals use the second form, and they are the only two that do.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ArgsError {
    SizeNotPositive,
    MinAboveMax,
    NegativePadding,
    NegativeMaxReads,
    NegativeSnpPadding(i32),
    NegativeIndelPadding(i32),
}

impl ArgsError {
    /// The class the reference throws, as the dump prints it.
    pub fn class(&self) -> &'static str {
        "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue"
    }

    /// The message, verbatim. The `< 0` runs into the value without a space because upstream
    /// concatenates `"" + snpPaddingForGenotyping + "< 0"`.
    pub fn message(&self) -> String {
        match self {
            ArgsError::SizeNotPositive => {
                "Illegal argument value: min/max assembly region size must be > 0".to_string()
            }
            ArgsError::MinAboveMax => {
                "Illegal argument value: minAssemblyRegionSize must be <= maxAssemblyRegionSize"
                    .to_string()
            }
            ArgsError::NegativePadding => {
                "Illegal argument value: assemblyRegionPadding must be >= 0".to_string()
            }
            ArgsError::NegativeMaxReads => {
                "Illegal argument value: maxReadsPerAlignmentStart must be >= 0".to_string()
            }
            ArgsError::NegativeSnpPadding(value) => {
                format!("Argument paddingAroundSNPs has a bad value: {value}< 0")
            }
            ArgsError::NegativeIndelPadding(value) => {
                format!("Argument paddingAroundIndels has a bad value: {value}< 0")
            }
        }
    }
}

impl AssemblyRegionArgs {
    /// `AssemblyRegionArgumentCollection.validate()`.
    ///
    /// The order is the reference's and is observable: a collection with both a non-positive size
    /// and a negative padding reports the size, because that check comes first.
    pub fn validate(&self) -> Result<(), ArgsError> {
        if self.min_assembly_region_size <= 0 || self.max_assembly_region_size <= 0 {
            return Err(ArgsError::SizeNotPositive);
        }
        if self.min_assembly_region_size > self.max_assembly_region_size {
            return Err(ArgsError::MinAboveMax);
        }
        if self.assembly_region_padding < 0 {
            return Err(ArgsError::NegativePadding);
        }
        if self.max_reads_per_alignment_start < 0 {
            return Err(ArgsError::NegativeMaxReads);
        }
        if self.snp_padding_for_genotyping < 0 {
            return Err(ArgsError::NegativeSnpPadding(
                self.snp_padding_for_genotyping,
            ));
        }
        if self.indel_padding_for_genotyping < 0 {
            return Err(ArgsError::NegativeIndelPadding(
                self.indel_padding_for_genotyping,
            ));
        }
        Ok(())
    }
}

/// `IntervalUtils.groupIntervalsByContig`: one list per contig, over an **already sorted** input.
///
/// It groups on a change of contig rather than on the contig itself, so an unsorted list produces
/// two groups for the same contig instead of an error. The walker only ever hands it sorted
/// intervals, which is why nothing upstream notices.
pub fn group_intervals_by_contig(sorted: &[SimpleInterval]) -> Vec<Vec<SimpleInterval>> {
    let mut groups: Vec<Vec<SimpleInterval>> = Vec::new();
    let mut current: Vec<SimpleInterval> = Vec::new();
    let mut contig: Option<String> = None;

    for interval in sorted {
        if let Some(previous) = &contig {
            if previous != &interval.contig {
                groups.push(std::mem::take(&mut current));
            }
        }
        contig = Some(interval.contig.clone());
        current.push(interval.clone());
    }
    if !current.is_empty() {
        groups.push(current);
    }
    groups
}

/// `MultiIntervalLocalReadShard`: the two interval lists a shard carries.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadShard {
    /// `getIntervals()`, which is the input **sorted and merged** even though the padding is zero.
    pub intervals: Vec<SimpleInterval>,
    /// `getPaddedIntervals()`, padded then sorted and merged.
    pub padded_intervals: Vec<SimpleInterval>,
}

impl ReadShard {
    /// `new MultiIntervalLocalReadShard(intervals, intervalPadding, readsSource)`.
    ///
    /// `None` is the `Utils.validateArg(intervalPadding >= 0, ...)`.
    pub fn new(
        intervals: &[SimpleInterval],
        interval_padding: i32,
        header: &SamHeader,
    ) -> Option<ReadShard> {
        if interval_padding < 0 {
            return None;
        }
        Some(ReadShard {
            intervals: with_flanks(intervals.to_vec(), 0, header),
            padded_intervals: with_flanks(intervals.to_vec(), interval_padding, header),
        })
    }
}

/// One assembly region the traversal produced, with the reads it was filled with.
#[derive(Debug, Clone, PartialEq)]
pub struct TraversedRegion {
    pub region: AssemblyRegion,
    /// The activity the profile recorded, for the record: a region is active or not, and the
    /// per-locus probabilities that decided it are gone by the time it is emitted.
    pub is_active: bool,
    /// The reads it is still to be filled with, shared with the regions around it.
    shared: Vec<Arc<BamRecord>>,
}

thread_local! {
    /// Reads that nothing needs any more, whose allocations the copies of the next region take.
    static ROOM: std::cell::RefCell<Vec<BamRecord>> = const { std::cell::RefCell::new(Vec::new()) };
}
/// The most reads kept for that by a thread, some 200 KiB.
const MOST_ROOM: usize = 256;

/// Drops a region, and keeps the allocations of its reads for the next [`TraversedRegion::fill`] on
/// this thread.
pub fn drop_for_the_next(mut region: AssemblyRegion) {
    ROOM.with_borrow_mut(|room| {
        let free = MOST_ROOM - room.len();
        room.extend(region.take_reads().into_iter().take(free));
    });
}

/// A copy of `read` in the allocations of another.
fn copy_into(room: BamRecord, read: &BamRecord) -> BamRecord {
    let (mut read_name, mut cigar) = (room.read_name, room.cigar);
    let (mut read_bases, mut base_qualities) = (room.read_bases, room.base_qualities);
    read_name.clone_from(&read.read_name);
    cigar.elements.clone_from(&read.cigar.elements);
    read_bases.clone_from(&read.read_bases);
    base_qualities.clone_from(&read.base_qualities);
    BamRecord {
        read_name,
        flags: read.flags,
        reference_index: read.reference_index,
        alignment_start: read.alignment_start,
        mapping_quality: read.mapping_quality,
        cigar,
        mate_reference_index: read.mate_reference_index,
        mate_alignment_start: read.mate_alignment_start,
        inferred_insert_size: read.inferred_insert_size,
        read_bases,
        base_qualities,
        tags: read.tags.clone(),
    }
}

impl TraversedRegion {
    /// The region's own copies of its reads added to it, on any thread; nothing the second time.
    pub fn fill(&mut self, header: &SamHeader) -> Result<(), RegionError> {
        let shared = std::mem::take(&mut self.shared);
        let reads = ROOM.with_borrow_mut(|room| {
            let own = |read| {
                Arc::try_unwrap(read).unwrap_or_else(|read| match room.pop() {
                    Some(room) => copy_into(room, &read),
                    None => BamRecord::clone(&read),
                })
            };
            shared.into_iter().map(own).collect()
        });
        self.region.add_all(reads, header)
    }
}

/// `AssemblyRegionIterator`, run to exhaustion.
///
/// `contexts` is what `LocusIteratorByState` produced over the shard's reads, in order;
/// `is_active` is the tool's `AssemblyRegionEvaluator`, which upstream receives the pileup, the
/// reference context and the feature context and returns an `ActivityProfileState`. Here it
/// receives the index of the locus in the emitted sequence and the pileup size, which is all any
/// probe evaluator needs and all the conformance dump gives it.
///
/// `reads` must be the shard's reads in coordinate order, which is what the read cache guarantees.
pub fn assembly_regions<T: Located>(
    contexts: &[T],
    reads: &[BamRecord],
    shard: &ReadShard,
    args: &AssemblyRegionArgs,
    header: &SamHeader,
    is_active: &dyn Fn(&EmittedLocus, Option<&T>) -> f64,
) -> Result<Vec<TraversedRegion>, RegionError> {
    assembly_regions_with_states(
        contexts,
        reads,
        shard,
        args,
        header,
        &mut |locus, context| (is_active(locus, context), None),
    )
}

/// What an evaluator answers for one locus: the active probability, and the average count of
/// high-quality soft clips when the state is `HIGH_QUALITY_SOFT_CLIPS`.
pub type ActivityAnswer = (f64, Option<f64>);

/// The same traversal for an evaluator that answers a whole `ActivityProfileState`: the
/// probability, and the average high-quality soft-clip count when the state's type is
/// `HIGH_QUALITY_SOFT_CLIPS`, which the profile spreads before banding.
pub fn assembly_regions_with_states<T: Located>(
    contexts: &[T],
    reads: &[BamRecord],
    shard: &ReadShard,
    args: &AssemblyRegionArgs,
    header: &SamHeader,
    is_active: &mut dyn FnMut(&EmittedLocus, Option<&T>) -> ActivityAnswer,
) -> Result<Vec<TraversedRegion>, RegionError> {
    assembly_regions_streaming(
        contexts.iter(),
        reads,
        shard,
        args,
        header,
        &mut |locus, context| is_active(locus, context.copied()),
    )
}

/// The same traversal over contexts drawn one at a time, as `AssemblyRegionIterator` draws them:
/// a pileup is gone once its locus has been evaluated.
pub fn assembly_regions_streaming<C: Located>(
    contexts: impl Iterator<Item = C>,
    reads: &[BamRecord],
    shard: &ReadShard,
    args: &AssemblyRegionArgs,
    header: &SamHeader,
    is_active: &mut dyn FnMut(&EmittedLocus, Option<&C>) -> ActivityAnswer,
) -> Result<Vec<TraversedRegion>, RegionError> {
    let ready = unfilled_regions(contexts, shard, args, header, is_active)?;
    RegionFiller::new(reads.iter().cloned(), ready, args.force_active, header).collect()
}

/// The regions the activity profile cuts, in the order they were emitted, before any read is
/// added: every locus is evaluated by the time this returns.
pub fn unfilled_regions<C: Located>(
    mut contexts: impl Iterator<Item = C>,
    shard: &ReadShard,
    args: &AssemblyRegionArgs,
    header: &SamHeader,
    is_active: &mut dyn FnMut(&EmittedLocus, Option<&C>) -> ActivityAnswer,
) -> Result<Vec<CutRegion>, RegionError> {
    let mut cutter = RegionCutter::new(shard, args, header);
    for_each_interval_context(
        |_| contexts.next(),
        &shard.intervals,
        header,
        |locus: &EmittedLocus, context: Option<&C>| {
            cutter.add(locus.interval.start, || is_active(locus, context))
        },
    )?;
    cutter.finish()
}

/// A region cut and not filled yet, by its contig's place in the header: a contig has hundreds of
/// thousands of them, which an [`AssemblyRegion`] each and its two contig names made six times
/// larger.
#[derive(Debug, Clone, Copy)]
pub struct CutRegion {
    contig: u32,
    active: (i32, i32),
    padded: (i32, i32),
    is_active: bool,
}

impl CutRegion {
    pub fn is_active(&self) -> bool {
        self.is_active
    }

    pub fn padded_span(&self, header: &SamHeader) -> SimpleInterval {
        self.interval(self.padded, header)
    }

    fn interval(&self, (start, end): (i32, i32), header: &SamHeader) -> SimpleInterval {
        SimpleInterval {
            contig: header.sequences[self.contig as usize].name.clone(),
            start,
            end,
        }
    }

    fn region(&self, header: &SamHeader) -> Result<AssemblyRegion, RegionError> {
        AssemblyRegion::new(
            self.interval(self.active, header),
            self.padded_span(header),
            self.is_active,
        )
    }
}

/// [`unfilled_regions`]' state, fed one locus at a time, so a traversal that walks a shard's loci
/// a window at a time keeps one profile across the windows.
pub struct RegionCutter<'a> {
    args: &'a AssemblyRegionArgs,
    header: &'a SamHeader,
    profile: ActivityProfile,
    /// The shard's contig in the header, 0 for one the header lacks: cutting it is refused.
    contig: u32,
    pending: std::collections::VecDeque<AssemblyRegion>,
    ready: Vec<CutRegion>,
}

impl<'a> RegionCutter<'a> {
    pub fn new(shard: &ReadShard, args: &'a AssemblyRegionArgs, header: &'a SamHeader) -> Self {
        let contig = shard
            .intervals
            .first()
            .map(|interval| interval.contig.clone())
            .unwrap_or_default();
        let place = header
            .sequences
            .iter()
            .position(|sequence| sequence.name == contig);
        let contig_length = place.map_or(i32::MAX, |place| header.sequences[place].length);
        RegionCutter {
            args,
            header,
            contig: place.unwrap_or(0) as u32,
            profile: ActivityProfile::band_pass(
                args.max_prob_propagation_distance,
                args.active_prob_threshold,
                // `BandPassActivityProfile.MAX_FILTER_SIZE` and `DEFAULT_SIGMA`, hard-coded at the
                // call site rather than taken from the arguments.
                crate::activity_profile::MAX_FILTER_SIZE,
                crate::activity_profile::DEFAULT_SIGMA,
                true,
                &contig,
                contig_length,
            ),
            pending: Default::default(),
            ready: Vec::new(),
        }
    }

    fn push_popped(&mut self, force: bool) -> Result<(), RegionError> {
        let args = self.args;
        for popped in self.profile.pop_ready_regions(
            args.assembly_region_padding,
            args.min_assembly_region_size as usize,
            args.max_assembly_region_size as usize,
            force,
        ) {
            let region = AssemblyRegion::with_padding(
                popped.span.clone(),
                popped.is_active,
                args.assembly_region_padding,
                self.header,
            )?;
            self.pending.push_back(region);
        }
        Ok(())
    }

    /// One locus of the shard, by its position: `is_active` is asked only once the profile has been
    /// popped.
    pub fn add(
        &mut self,
        position: i32,
        is_active: impl FnOnce() -> ActivityAnswer,
    ) -> Result<(), RegionError> {
        // Ordering matters: the profile is popped before the pileup is added, and the force flag
        // is "this locus does not continue the profile".
        if !self.profile.is_empty() {
            let force = position != self.profile.end() + 1;
            self.push_popped(force)?;
        }

        let (prob, hq_soft_clips) = is_active();
        self.profile.add_state(position, prob, hq_soft_clips);

        // A pending region becomes ready only once the loci have advanced past the end of its
        // padded span, which is what guarantees its reads have been read.
        if let Some(region) =
            (self.pending).pop_front_if(|front| position > front.padded_span().end)
        {
            self.ready.push(self.cut(&region));
        }
        Ok(())
    }

    fn cut(&self, region: &AssemblyRegion) -> CutRegion {
        let (active, padded) = (region.span(), region.padded_span());
        CutRegion {
            contig: self.contig,
            active: (active.start, active.end),
            padded: (padded.start, padded.end),
            is_active: region.is_active(),
        }
    }

    /// How many regions are ready and not yet taken.
    pub fn ready_len(&self) -> usize {
        self.ready.len()
    }

    /// The first `count` ready regions, taken out.
    pub fn take_ready(&mut self, count: usize) -> Vec<CutRegion> {
        self.ready.drain(..count).collect()
    }

    /// Out of loci: close the profile with forceConversion, then drain the queue.
    pub fn finish(mut self) -> Result<Vec<CutRegion>, RegionError> {
        if !self.profile.is_empty() {
            self.push_popped(true)?;
        }
        let rest: Vec<CutRegion> = self.pending.iter().map(|region| self.cut(region)).collect();
        self.ready.extend(rest);
        Ok(self.ready)
    }
}

/// Fill each region in turn, in the order they were emitted, one region per `next`: only a region
/// handed out holds copies of its reads.
///
/// `reads` is the shard's reads in the order the read cache hands them over, pulled only as far as
/// the region being filled needs: a read is gone once it is behind the region and not in it.
pub struct RegionFiller<'h, I: Iterator<Item = BamRecord>> {
    reads: I,
    /// The reads drawn and not yet behind the regions.
    drawn: std::collections::VecDeque<Arc<BamRecord>>,
    ready: std::collections::VecDeque<CutRegion>,
    force_active: bool,
    header: &'h SamHeader,
    previous_region_reads: Vec<Arc<BamRecord>>,
}

impl<'h, I: Iterator<Item = BamRecord>> RegionFiller<'h, I> {
    pub fn new(
        reads: I,
        ready: Vec<CutRegion>,
        force_active: bool,
        header: &'h SamHeader,
    ) -> RegionFiller<'h, I> {
        RegionFiller {
            reads,
            drawn: Default::default(),
            ready: ready.into(),
            force_active,
            header,
            previous_region_reads: Vec::new(),
        }
    }

    /// More regions, after those not handed out yet.
    pub fn add_regions(&mut self, regions: Vec<CutRegion>) {
        self.ready.extend(regions);
    }

    /// More reads, after those given so far.
    pub fn add_reads(&mut self, reads: impl Iterator<Item = BamRecord>) {
        self.drawn.extend(reads.map(Arc::new));
    }

    /// The regions not handed out yet.
    pub fn ready(&self) -> &std::collections::VecDeque<CutRegion> {
        &self.ready
    }

    /// The next region without its reads, for a caller that will not look at them. The reads that
    /// end before the region after it are dropped, so a stretch nobody reads holds none.
    pub fn next_unfilled(&mut self) -> Option<Result<TraversedRegion, RegionError>> {
        let cut = self.ready.pop_front()?;
        let next = self.ready.front().map_or(i32::MIN, |next| next.padded.0);
        // A region that starts before the one ahead of it finds only what overlaps them both, as
        // `previousRegionReads` leaves it.
        let (from, to) = (next.max(cut.padded.0), cut.padded.1);
        self.previous_region_reads
            .retain(|read| read_utils::end(read) >= from && read_utils::start(read) <= to);
        while let Some(read) = self
            .drawn
            .pop_front_if(|read| read_utils::start(read) <= to)
        {
            if read_utils::end(&read) >= from {
                self.previous_region_reads.push(read);
            }
        }
        Some(cut.region(self.header).map(|mut region| {
            region.set_is_active(cut.is_active || self.force_active);
            TraversedRegion {
                is_active: region.is_active(),
                region,
                shared: Vec::new(),
            }
        }))
    }

    /// The next region, whose reads are the regions around it's too until it is
    /// [filled](TraversedRegion::fill).
    pub fn next_shared(&mut self) -> Option<Result<TraversedRegion, RegionError>> {
        let region = self.ready.pop_front()?.region(self.header);
        Some(region.map(|region| self.share(region)))
    }

    fn share(&mut self, mut region: AssemblyRegion) -> TraversedRegion {
        let header = self.header;
        let padded = region.padded_span().clone();
        let inside = |read: &BamRecord, span: &SimpleInterval| {
            span.overlaps(
                contig_of(read, header),
                read_utils::start(read),
                read_utils::end(read),
            )
        };
        let mut shared = std::mem::take(&mut self.previous_region_reads);
        shared.retain(|read| inside(read, &padded));
        loop {
            if self.drawn.is_empty() {
                self.drawn.extend(self.reads.next().map(Arc::new));
            }
            let Some(read) = self.drawn.front() else {
                break;
            };
            // `IntervalUtils.isAfter(read, paddedSpan, dict)` on the read, whose end matters: a
            // read is left in the cache only when its **start** is past the region's end.
            let read_interval = Span {
                contig: contig_of(read, header),
                start: read_utils::start(read),
                end: read_utils::end(read),
            };
            if is_after(&read_interval, &padded, header) == Some(true) {
                break;
            }
            let read = self.drawn.pop_front().expect("just looked");
            if inside(&read, &padded) {
                shared.push(read);
            }
        }

        // `previousRegionReads`, of which the next region takes only those that overlap its padded
        // span, in this order: those are the only ones kept.
        self.previous_region_reads = match self.ready.front() {
            Some(next) => {
                let next = next.padded_span(header);
                let kept = shared.iter().filter(|read| inside(read, &next));
                kept.cloned().collect()
            }
            // The next region is not known yet: one handed out later may need any of them.
            None => shared.clone(),
        };
        region.set_is_active(self.force_active || region.is_active());
        TraversedRegion {
            is_active: region.is_active(),
            region,
            shared,
        }
    }
}

impl<I: Iterator<Item = BamRecord>> Iterator for RegionFiller<'_, I> {
    type Item = Result<TraversedRegion, RegionError>;

    fn next(&mut self) -> Option<Self::Item> {
        let header = self.header;
        Some(self.next_shared()?.and_then(|mut region| {
            region.fill(header)?;
            Ok(region)
        }))
    }
}

fn contig_of<'h>(record: &BamRecord, header: &'h SamHeader) -> &'h str {
    usize::try_from(record.reference_index)
        .ok()
        .and_then(|index| header.sequences.get(index))
        .map_or("null", |sequence| sequence.name.as_str())
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::header::SequenceRecord;
    use htsjdk_bam::tag::{Tag, TagValue};

    fn read(name: &str, cigar: &str, bases: &[u8]) -> BamRecord {
        let mut read = BamRecord {
            read_name: name.to_string(),
            flags: 0x10,
            reference_index: 0,
            alignment_start: 40 + bases.len() as i32,
            mapping_quality: bases.len() as u8,
            cigar: htsjdk_bam::text_parse::parse_cigar(cigar).unwrap(),
            mate_reference_index: 0,
            mate_alignment_start: 7,
            inferred_insert_size: -(bases.len() as i32),
            read_bases: bases.to_vec(),
            base_qualities: bases.iter().map(|base| base % 41).collect(),
            tags: Default::default(),
        };
        let group = TagValue::Str(format!("group of {name}"));
        read.tags.insert(Tag::new(b"RG"), group);
        read
    }

    #[test]
    fn a_copy_in_the_place_of_another_read_is_the_read() {
        let mut header = SamHeader::default();
        header.sequences.push(SequenceRecord::new("1", 1000));
        let span = SimpleInterval::new("1", 1, 200).unwrap();
        let short = Arc::new(read("a", "4M", b"ACGT"));
        let long = Arc::new(read("another", "3S4M2D2M", b"TTTGGCAAC"));
        // Each is copied in the place of the other, after the first round.
        for shared in [vec![short.clone(), long.clone()], vec![long.clone(), long]]
            .into_iter()
            .cycle()
            .take(6)
        {
            let mut traversed = TraversedRegion {
                region: AssemblyRegion::new(span.clone(), span.clone(), true).unwrap(),
                is_active: true,
                shared: shared.clone(),
            };
            traversed.fill(&header).unwrap();
            let expected: Vec<BamRecord> = shared.iter().map(|read| (**read).clone()).collect();
            assert_eq!(traversed.region.reads(), expected);
            drop_for_the_next(traversed.region);
        }
    }
}
