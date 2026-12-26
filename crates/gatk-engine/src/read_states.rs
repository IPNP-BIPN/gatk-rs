//! Ported from `org.broadinstitute.hellbender.utils.locusiterator.ReadStateManager`,
//! `.PerSampleReadStateManager`, `.SamplePartitioner` and `.LIBSDownsamplingInfo`
//! (GATK 4.6.2.0).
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
//! # What this refuses
//!
//! Downsampling is not ported. `ReservoirDownsampler` and `LevelingDownsampler` draw from
//! `Utils.getRandomGenerator`, so reproducing them means reproducing Java's `Random` and the exact
//! sequence of draws; until that exists, [`DownsamplingInfo::performing`] is refused rather than
//! approximated. The default is off (`--max-depth-per-sample 0` gives `NO_DOWNSAMPLING`), which is
//! the path every suite here exercises.

use crate::alignment_state::{AlignmentStateMachine, MalformedRead};
use crate::downsampling::{LevelingDownsampler, ReservoirDownsampler, SlotSource};
use crate::java_random::JavaRandom;
use crate::well19937c::Well19937c;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

/// `LIBSDownsamplingInfo`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DownsamplingInfo {
    pub performing: bool,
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
    /// A cigar `AlignmentStateMachine` refuses, in the words of its `UserException.MalformedRead`.
    Malformed(String),
    /// An unmapped read, which has no contig, come to when no read is being walked.
    NoContig,
    /// Downsampling, which this port does not reproduce. See the module doc.
    DownsamplingUnsupported,
    /// The leveling downsampler's permutation refused, which is a bug rather than a bad input.
    DownsamplingFailed,
}

impl ReadStateError {
    /// What the reference says of `read`, which `AlignmentStateMachine` refuses.
    pub fn malformed(error: &MalformedRead, read: &BamRecord, header: &SamHeader) -> Self {
        let edge = match error {
            MalformedRead::StartsWithDeletion => "starts",
            MalformedRead::EndsWithDeletion => "ends",
        };
        ReadStateError::Malformed(format!(
            "Read {} is malformed: read {edge} with deletion. Cigar: {}. Although the SAM spec \
             technically permits such reads, this is often indicative of malformed files.",
            crate::assembly_region::render_read(read, header),
            read.cigar.to_text()
        ))
    }
}

/// One read, and where its state machine currently sits.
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
    pub fn is_empty(&self) -> bool {
        self.states.is_empty()
    }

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
        states: impl IntoIterator<Item = ReadState<'a>>,
        rng: &mut Well19937c,
    ) -> Result<usize, ReadStateError> {
        let before = self.states.len();
        self.states.extend(states);
        let mut added = self.states.len() - before;
        if added == 0 {
            return Ok(0);
        }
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
    pub fn update_read_states(&mut self, header: &SamHeader) -> Result<usize, ReadStateError> {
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
                Err(error) => {
                    let read = self.states[index].read;
                    return Err(ReadStateError::malformed(&error, read, header));
                }
            }
        }
        let removed = self.states.len() - kept;
        self.states.truncate(kept);
        Ok(removed)
    }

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
    total_read_states: usize,
    /// `LIBSDownsamplingInfo`, kept because both downsamplers are built from it.
    info: DownsamplingInfo,
}

impl<'a> ReadStateManager<'a> {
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

    pub fn size(&self) -> usize {
        self.total_read_states
    }

    pub fn is_empty(&self) -> bool {
        self.total_read_states == 0
    }

    /// `getFirst`: the first state of the first non-empty sample, in sample order.
    pub fn first(&self) -> Option<&ReadState<'a>> {
        self.by_sample.iter().find_map(|manager| manager.first())
    }

    /// `updateReadStates`, across every sample.
    pub fn update_read_states(&mut self, header: &SamHeader) -> Result<(), ReadStateError> {
        for manager in &mut self.by_sample {
            self.total_read_states -= manager.update_read_states(header)?;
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
        let Some(next) = pending.front() else {
            return Ok(0);
        };
        // Its start is 0 upstream, which only the empty system asks for: until then it keeps the reads
        // behind it waiting, and then its contig is asked for.
        if self.is_empty() && crate::read::is_unmapped(next) {
            return Err(ReadStateError::NoContig);
        }
        let (contig_index, alignment_start) = if self.is_empty() {
            (next.reference_index, next.alignment_start)
        } else {
            let first = self.first().expect("non-empty");
            (first.read.reference_index, first.machine.genome_position())
        };
        // Nothing starts here, the case at almost every base: the loop below would admit nothing
        // and draw nothing, so skip building its downsamplers and buckets.
        let at = (contig_index, alignment_start);
        if !starts_at(next, at) {
            return Ok(0);
        }

        if !self.info.performing {
            return self.admit(pending, header, at, leveling);
        }

        // `SamplePartitioner`: one downsampler per sample, and WHICH one is the whole of the
        // difference. Off, it is a `PassThroughDownsampler` and every read bucketed is handed back
        // in submission order. On, it is a `ReservoirDownsampler(toCoverage, true)`, whose draw is
        // taken from the shared `Utils.getRandomGenerator()` for every read past the target and
        // whose "expect few overflows" flag is what the second argument sets.
        let mut reservoirs: Vec<ReservoirDownsampler<'a, BamRecord>> = self
            .samples
            .iter()
            .map(|_| {
                let mut downsampler =
                    ReservoirDownsampler::new(self.info.to_coverage.max(1) as usize);
                downsampler.set_non_random_replacement_mode(false);
                downsampler
            })
            .collect();
        while let Some(read) = pending.pop_front_if(|read| starts_at(read, at)) {
            let index = self.sample_index(read, header)?;
            let mut slots = SlotSource::Random(random);
            reservoirs[index].submit(read, &read.read_name, &mut slots);
        }
        // `doneSubmittingReads` then `getReadsForSample`, in sample order.
        let mut admitted = 0;
        for (index, mut reservoir) in reservoirs.into_iter().enumerate() {
            reservoir.signal_end_of_input();
            let mut states = Vec::new();
            for read in reservoir.consume_finalized_items() {
                states.extend(state_of(read, header)?);
            }
            admitted += self.by_sample[index].add_states(states, leveling)?;
        }
        self.total_read_states += admitted;
        Ok(admitted)
    }

    /// [`collect_pending_reads`](Self::collect_pending_reads) of the reads that start `at` a contig
    /// and a position with no downsampler, which hands each sample's back as they came.
    fn admit(
        &mut self,
        pending: &mut std::collections::VecDeque<&'a BamRecord>,
        header: &SamHeader,
        at: (i32, i32),
        leveling: &mut Well19937c,
    ) -> Result<usize, ReadStateError> {
        let mut admitted = 0;
        // The partitioner has seen every read before the first state is made: a sample it does not
        // know is refused first, then the first malformed read in the samples' order.
        let mut malformed: Option<(usize, ReadStateError)> = None;
        while let Some(read) = pending.pop_front_if(|read| starts_at(read, at)) {
            let index = self.sample_index(read, header)?;
            match state_of(read, header) {
                Ok(state) => admitted += self.by_sample[index].add_states(state, leveling)?,
                Err(error) => {
                    if malformed.as_ref().is_none_or(|(before, _)| index < *before) {
                        malformed = Some((index, error));
                    }
                }
            }
        }
        if let Some((_, error)) = malformed {
            return Err(error);
        }
        self.total_read_states += admitted;
        Ok(admitted)
    }

    fn sample_index(&self, read: &BamRecord, header: &SamHeader) -> Result<usize, ReadStateError> {
        let sample = sample_of(read, header);
        (self.samples.iter())
            .position(|declared| declared.as_deref() == sample)
            .ok_or_else(|| ReadStateError::UndeclaredSample(sample.map(str::to_string)))
    }
}

/// `readStartsAtCurrentPosition`.
fn starts_at(read: &BamRecord, at: (i32, i32)) -> bool {
    (read.reference_index, read.alignment_start) == at && !crate::read::is_unmapped(read)
}

/// The read's state at its first base on the genome. A read without one, all insertions and soft
/// clips, is dropped in silence and never reaches any pileup, which upstream calls a todo rather
/// than an error.
fn state_of<'a>(
    read: &'a BamRecord,
    header: &SamHeader,
) -> Result<Option<ReadState<'a>>, ReadStateError> {
    let mut machine = AlignmentStateMachine::new(read);
    let first = (machine.step_forward_on_genome())
        .map_err(|error| ReadStateError::malformed(&error, read, header))?;
    Ok(first.is_some().then(|| ReadState {
        read,
        machine,
        adaptor: crate::locus_iterator::adaptor_of(read),
    }))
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
