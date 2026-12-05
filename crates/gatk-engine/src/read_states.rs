//! Ported from `org.broadinstitute.hellbender.utils.locusiterator.ReadStateManager`,
//! `.PerSampleReadStateManager`, `.SamplePartitioner` and `.LIBSDownsamplingInfo`
//! (GATK 4.7.0.0; all four files are unchanged since 4.6.2.0).
//!
//! Between the per-read state machines and the pileup sits a bookkeeping layer that decides which
//! reads enter, under which sample, and when they leave. Four of its behaviours change what a
//! locus contains:
//!
//!  * **the sample map is a `LinkedHashMap`**, and the reference says so in capitals: the
//!    iteration order is the order the samples were given at construction, not sorted and not the
//!    header's. Every per-sample pileup a walker sees inherits that order;
//!  * **a read whose first step returns null is dropped, silently.** `addReadsToSample` builds a
//!    state machine per read and keeps it only if `stepForwardOnGenome()` is non-null, with a
//!    `todo` upstream saying this should have been an assertion. A read that is all insertions and
//!    soft clips therefore never reaches any pileup;
//!  * **the boundary is a genome position, not a read start.** `collectPendingReads` takes the
//!    left-most position among the states already in the system, which for a read part-way through
//!    a deletion is *not* where that read started, and admits only reads whose start equals it
//!    exactly on the same contig;
//!  * **a read with no read group has the null sample**, and a read whose sample was not declared
//!    at construction is a hard error rather than a new bucket.
//!
//! # Downsampling
//!
//! With [`DownsamplingInfo::performing`] set, both of the reference's downsamplers run, each on its
//! own shared stream passed in by the caller: the per-sample `ReservoirDownsampler` that decides
//! which reads enter draws from a [`JavaRandom`] (`Utils.getRandomGenerator()`), and the
//! `LevelingDownsampler` that thins a sample over its target draws from a [`Well19937c`]
//! (`Utils.getRandomDataGenerator()`). The default is off (`--max-depth-per-sample 0` gives
//! `NO_DOWNSAMPLING`), and then neither draws.
//!
//! # Reading this file without reading Rust
//!
//! - `ReadState<'a>` and the managers carry a lifetime `'a`: they hold `&'a BamRecord`, borrowed
//!   reads that the caller owns and that the compiler proves outlive the managers.
//! - `Result<T, ReadStateError>` is "a `T` or one of the refusals below"; `Err` is where the
//!   reference throws, and `?` returns a callee's error from the enclosing function at once.
//! - `std::mem::take(&mut v)` moves the contents out of `v` and leaves it empty, so the loop owns
//!   each state and can keep or drop it: the reference's `Iterator.remove`.
//! - `&mut std::collections::VecDeque<_>` is a writable borrowed queue, the reference's
//!   `PeekableIterator`: `front()` is `peek()` and `pop_front()` is `next()`.

use crate::alignment_state::{AlignmentStateMachine, MalformedRead};
use crate::downsampling::{LevelingDownsampler, ReservoirDownsampler, SlotSource};
use crate::java_random::JavaRandom;
use crate::well19937c::Well19937c;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

/// `LIBSDownsamplingInfo`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DownsamplingInfo {
    /// `isPerformDownsampling`.
    pub performing: bool,
    /// `getToCoverage`: the per-sample target, read only when `performing` is set.
    pub to_coverage: i32,
}

impl DownsamplingInfo {
    /// `LocusIteratorByState.NO_DOWNSAMPLING`, which is `(false, -1)` and not `(false, 0)`.
    pub const NONE: DownsamplingInfo = DownsamplingInfo {
        performing: false,
        to_coverage: -1,
    };
}

/// What the bookkeeping layer can refuse.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ReadStateError {
    /// A read whose sample was not among those declared at construction.
    UndeclaredSample(Option<String>),
    /// A cigar `AlignmentStateMachine` refuses.
    Malformed(MalformedRead),
    /// Downsampling refused. No code constructs it: [`ReadStateManager::new`] accepts every
    /// [`DownsamplingInfo`] and downsampling runs (see the module doc).
    DownsamplingUnsupported,
    /// The leveling downsampler's permutation refused, which is a bug rather than a bad input.
    DownsamplingFailed,
}

/// One read, and where its state machine currently sits. The reference keeps only the
/// `AlignmentStateMachine`, which answers `getRead()`; here the read is held beside it.
///
/// The machine borrows the read, so the reads outlive the manager; that is the reference's shape
/// too, where the `GATKRead` is held by the `AlignmentStateMachine`.
pub struct ReadState<'a> {
    pub read: &'a BamRecord,
    pub machine: AlignmentStateMachine<'a>,
    /// What `isBaseInsideAdaptor` reads of the read at every locus, which depends on the read
    /// only: its adaptor boundary when that counts (`None` when it cannot be computed or the
    /// fragment is longer than the adaptor size), and its strand.
    pub adaptor: Option<(i32, bool)>,
}

/// `PerSampleReadStateManager`, with the leveling downsampler it levels a deep sample with.
#[derive(Default)]
pub struct PerSampleReadStateManager<'a> {
    /// `readStatesByAlignmentStart`, in insertion order.
    pub states: Vec<ReadState<'a>>,
    /// `downsamplingTarget`, which is `-1` when the run is not downsampling.
    target: i32,
}

impl<'a> PerSampleReadStateManager<'a> {
    /// `isEmpty`.
    pub fn is_empty(&self) -> bool {
        self.states.is_empty()
    }

    /// `size`.
    pub fn size(&self) -> usize {
        self.states.len()
    }

    /// `addStatesAtNextAlignmentStart`: append, and report how many were added.
    ///
    /// With downsampling off this is exactly the count appended. With it on, and only once the
    /// sample is over its target, the states are GROUPED BY GENOME OFFSET and the groups go through
    /// the leveling downsampler; what it discarded comes off the count, because the caller's total
    /// is what decides when a locus is exhausted.
    ///
    /// The grouping is the reference's `groupByAlignmentStart`, which compares each state's offset
    /// against the previous one's rather than sorting: a list that is not in offset order therefore
    /// produces one group per run of equal offsets and not one per distinct offset.
    pub fn add_states(
        &mut self,
        states: Vec<ReadState<'a>>,
        rng: &mut Well19937c,
    ) -> Result<usize, ReadStateError> {
        if states.is_empty() {
            return Ok(0);
        }
        let mut added = states.len();
        self.states.extend(states);
        // `isDownsampling() && readStatesByAlignmentStart.size() > downsamplingTarget`: the
        // reference tests for a leveling downsampler, which exists exactly when the target is not
        // -1. The reference keeps one downsampler per sample and resets it after each use; a fresh
        // one per use starts from the same empty state.
        if self.target >= 0 && self.states.len() > self.target as usize {
            let mut downsampler: LevelingDownsampler<ReadState<'a>> =
                LevelingDownsampler::new(i64::from(self.target));
            for group in self.group_by_alignment_start() {
                downsampler.submit(group);
            }
            downsampler
                .signal_end_of_input(rng)
                .map_err(|_| ReadStateError::DownsamplingFailed)?;
            added -= downsampler.discarded();
            // `flattenByAlignmentStart`: the surviving groups, concatenated in order.
            self.states = downsampler
                .consume_finalized_items()
                .into_iter()
                .flatten()
                .collect();
        }
        Ok(added)
    }

    /// `groupByAlignmentStart`, which takes the states out of the manager: the levelled groups are
    /// what goes back in.
    fn group_by_alignment_start(&mut self) -> Vec<Vec<ReadState<'a>>> {
        let mut grouped: Vec<Vec<ReadState<'a>>> = Vec::new();
        let mut last: Option<i32> = None;
        for state in std::mem::take(&mut self.states) {
            let offset = state.machine.genome_offset();
            // The reference's `last == null || ... != last.getGenomeOffset()`, with `None` for
            // the null before the first group.
            if last != Some(offset) {
                grouped.push(Vec::new());
                last = Some(offset);
            }
            grouped
                .last_mut()
                .expect("a group was just pushed")
                .push(state);
        }
        grouped
    }

    /// `updateReadStates`: step every machine one reference base, and drop the ones that ran out.
    ///
    /// Returns how many were removed. A malformed cigar surfaces here rather than at construction,
    /// because the first step happened before the state was ever added.
    pub fn update_read_states(&mut self) -> Result<usize, ReadStateError> {
        // Compacted in place, in order: the same survivors as a fresh `Vec`, without one per base.
        let mut kept = 0;
        for index in 0..self.states.len() {
            match self.states[index].machine.step_forward_on_genome() {
                Ok(None) => {}
                Ok(Some(_)) => {
                    // Nothing has been dropped yet at almost every base: no swap to make.
                    if kept != index {
                        self.states.swap(kept, index);
                    }
                    kept += 1;
                }
                Err(error) => return Err(ReadStateError::Malformed(error)),
            }
        }
        let removed = self.states.len() - kept;
        self.states.truncate(kept);
        Ok(removed)
    }

    /// `getFirst`: the earliest-added state, or `None` when empty.
    pub fn first(&self) -> Option<&ReadState<'a>> {
        self.states.first()
    }
}

/// `ReadStateManager`: one `PerSampleReadStateManager` per declared sample, in that order.
pub struct ReadStateManager<'a> {
    /// The declared samples, in the order given. `None` is the bucket for reads with no read group,
    /// which the reference keys under a null sample name.
    pub samples: Vec<Option<String>>,
    /// Parallel to `samples`, because the reference's `LinkedHashMap` iterates in that order and a
    /// hash map here would not.
    pub by_sample: Vec<PerSampleReadStateManager<'a>>,
    /// `totalReadStates`: the states across every sample, kept as a running count.
    total_read_states: usize,
    /// `LIBSDownsamplingInfo`, kept because both downsamplers are built from it.
    info: DownsamplingInfo,
}

impl<'a> ReadStateManager<'a> {
    /// The constructor: an empty per-sample manager for each declared sample, in order. It never
    /// refuses; the `Result` is the signature only.
    pub fn new(
        samples: Vec<Option<String>>,
        info: DownsamplingInfo,
    ) -> Result<Self, ReadStateError> {
        // `LIBSDownsamplingInfo` decides both downsamplers: the per-sample manager levels its
        // states down to the coverage, and the partitioner draws which reads enter at all.
        let target = if info.performing {
            info.to_coverage
        } else {
            -1
        };
        let by_sample = samples
            .iter()
            .map(|_| PerSampleReadStateManager {
                states: Vec::new(),
                target,
            })
            .collect();
        Ok(ReadStateManager {
            samples,
            by_sample,
            total_read_states: 0,
            info,
        })
    }

    /// `size()`.
    pub fn size(&self) -> usize {
        self.total_read_states
    }

    /// `isEmpty`: no states in the system, whatever reads are still to come.
    pub fn is_empty(&self) -> bool {
        self.total_read_states == 0
    }

    /// `getFirst`: the first state of the first non-empty sample, in sample order. `find_map`
    /// returns the first `Some` the closure produces.
    pub fn first(&self) -> Option<&ReadState<'a>> {
        self.by_sample.iter().find_map(|manager| manager.first())
    }

    /// `updateReadStates`, across every sample.
    pub fn update_read_states(&mut self) -> Result<(), ReadStateError> {
        for manager in &mut self.by_sample {
            self.total_read_states -= manager.update_read_states()?;
        }
        Ok(())
    }

    /// `collectPendingReads`: admit every read starting exactly at the current left-most position.
    ///
    /// `pending` is the peekable source, consumed from the front. Returns how many reads were
    /// admitted, so a caller can tell a no-op from a full one.
    ///
    /// The boundary is `getFirst().getGenomePosition()` when the system is non-empty, which is
    /// where the left-most read *currently is* rather than where it started. When the system is
    /// empty it is the next read's own start.
    pub fn collect_pending_reads(
        &mut self,
        pending: &mut std::collections::VecDeque<&'a BamRecord>,
        header: &SamHeader,
        random: &mut JavaRandom,
        leveling: &mut Well19937c,
    ) -> Result<usize, ReadStateError> {
        // `if (!iterator.hasNext()) return;`
        let Some(next) = pending.front() else {
            return Ok(0);
        };
        let (contig_index, alignment_start) = if self.is_empty() {
            (next.reference_index, next.alignment_start)
        } else {
            let first = self.first().expect("non-empty");
            (first.read.reference_index, first.machine.genome_position())
        };
        // Nothing starts here, the case at almost every base: the loop below would admit nothing
        // and draw nothing, so skip building its downsamplers and buckets.
        if next.alignment_start != alignment_start || next.reference_index != contig_index {
            return Ok(0);
        }

        // `SamplePartitioner`: one downsampler per sample, and WHICH one is the whole of the
        // difference. Off, it is a `PassThroughDownsampler` and every read bucketed is handed back
        // in submission order. On, it is a `ReservoirDownsampler(toCoverage, true)`, whose draw is
        // taken from the shared `Utils.getRandomGenerator()` for every read past the target and
        // whose "expect few overflows" flag is what the second argument sets. That flag only
        // picks the reservoir's list type (`expectFewOverflows ? new LinkedList<>() :
        // new ArrayList<>(targetSampleSize)`), so it has no counterpart here, and
        // `set_non_random_replacement_mode(false)` spells out the reference's default.
        //
        // `bool::then(..)` is `performing ? new ... : null` as an `Option`. The `.max(1)` keeps
        // the cast to `usize` positive; the reference throws on a target of zero or less, and the
        // callers here set `performing` only with a positive coverage.
        let mut reservoirs: Vec<Option<ReservoirDownsampler<'a, BamRecord>>> = self
            .samples
            .iter()
            .map(|_| {
                self.info.performing.then(|| {
                    let mut downsampler =
                        ReservoirDownsampler::new(self.info.to_coverage.max(1) as usize);
                    downsampler.set_non_random_replacement_mode(false);
                    downsampler
                })
            })
            .collect();
        let mut buckets: Vec<Vec<&'a BamRecord>> =
            self.samples.iter().map(|_| Vec::new()).collect();
        // `while (iterator.hasNext() && readStartsAtCurrentPosition(iterator.peek(), ...))`.
        while let Some(read) = pending.front() {
            if read.alignment_start != alignment_start || read.reference_index != contig_index {
                break;
            }
            let read = pending.pop_front().expect("peeked");
            let sample = sample_of(read, header);
            // `readsBySample.get(sampleName)` then `Utils.validate(downsampler != null, ...)`:
            // an undeclared sample is a refusal, not a new bucket.
            let index = self
                .samples
                .iter()
                .position(|s| s.as_deref() == sample)
                .ok_or_else(|| ReadStateError::UndeclaredSample(sample.map(str::to_string)))?;
            match &mut reservoirs[index] {
                Some(downsampler) => {
                    let mut slots = SlotSource::Random(random);
                    downsampler.submit(read, &read.read_name, &mut slots);
                }
                None => buckets[index].push(read),
            }
        }
        // `doneSubmittingReads` then `getReadsForSample`, in sample order.
        for (index, reservoir) in reservoirs.iter_mut().enumerate() {
            if let Some(downsampler) = reservoir {
                downsampler.signal_end_of_input();
                buckets[index] = downsampler.consume_finalized_items();
            }
        }

        // `addReadsToSample` for each sample in declaration order. `buckets.into_iter()` hands
        // each bucket over by value, so its reads move into the new states.
        let mut admitted = 0;
        for (index, reads) in buckets.into_iter().enumerate() {
            if reads.is_empty() {
                continue;
            }
            let mut states = Vec::with_capacity(reads.len());
            for read in reads {
                let mut machine = AlignmentStateMachine::new(read);
                match machine.step_forward_on_genome() {
                    // Dropped in silence: a read that is all insertions and soft clips never
                    // reaches any pileup, and upstream calls that a todo rather than an error.
                    Ok(None) => continue,
                    Ok(Some(_)) => states.push(ReadState {
                        read,
                        machine,
                        adaptor: crate::locus_iterator::adaptor_of(read),
                    }),
                    Err(error) => return Err(ReadStateError::Malformed(error)),
                }
            }
            admitted += self.by_sample[index].add_states(states, leveling)?;
        }
        self.total_read_states += admitted;
        Ok(admitted)
    }
}

/// `SamplePartitioner.submitRead`'s sample lookup.
///
/// Two nulls collapse into one bucket here, as upstream: a read with no read group at all, and a
/// read whose read group declares no `SM`. The reference reaches the second through
/// `ReadUtils.getSampleName` only when `getReadGroup()` is non-null, and both end at the same key.
pub fn sample_of<'h>(read: &BamRecord, header: &'h SamHeader) -> Option<&'h str> {
    let has_group = read.tags.contains(htsjdk_bam::tag::Tag::new(b"RG"));
    if !has_group {
        return None;
    }
    crate::read_group::attribute(read, header, "SM")
}
