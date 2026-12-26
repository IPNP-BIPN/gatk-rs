//! A region's records folded on any thread, and put in their place afterwards.
//!
//! HaplotypeCaller calls a region, hands its records to `GVCFWriter.add` one by one, and goes on to
//! the next region, so the reference's combiner sees every record of the file in order, on one
//! thread. The regions are called on several threads here. A region's records are folded on the
//! thread that made them, as if the file began there ([`BlockCombiner::fold`]), and the thread that
//! writes only joins the ends ([`BlockCombiner::append`]).
//!
//! That can be done because a combiner remembers little of the records before.
//! `GVCFBlockCombiner`:
//!
//! ```java
//! private int nextAvailableStart = -1;
//! private String contigOfNextAvailableStart = null;
//! private String sampleName = null;
//!
//! GVCFBlock currentBlock = null;
//! ```
//!
//! - `currentBlock`, the open block, matters until a record does not go on in it. A region's first
//!   block may be the rest of the one open before it, so it is kept as a block and not written.
//! - `nextAvailableStart`, the end of the last variant, matters until a record is past it or is a
//!   variant itself. A deletion called in one region can reach into the next and cover reference
//!   records there, which are then dropped. They were folded as if nothing covered them, so a
//!   region keeps its records up to its first call: when they are covered they are submitted again,
//!   one after the other, and the lines from the first call on still hold.
//! - `sampleName` is the same for all of a file's records.
//!
//! All else hangs on the region's own records, so its lines are final when they are folded.
//!
//! A record the combiner or the encoder refuses is never folded: the region's records are handed
//! back, submitted in their turn, and refused there, after everything before them is written.
//!
//! `tests/gvcf_blocks_sites.rs` folds three thousand drawn regions, with gaps, overlaps, deletions
//! that reach into the next one and refusals, and holds their lines to those of `submit`.

use crate::genotyping_engine::EngineError;
use crate::reference_confidence_model::RefRecord;

use super::{calculate_gq_from_pls, BlockCombiner, HomRefBlock, Ready, RecordLines};

/// A region's records folded on any thread, as if none had come before: [`BlockCombiner::fold`]
/// makes it and [`BlockCombiner::append`] puts it in its place.
pub struct Folded {
    /// The records before the first call, for when a deletion of the region before covers some.
    lead: Vec<RefRecord>,
    /// The first block they make, which the one open before may go on in.
    first: Option<HomRefBlock>,
    /// What there is once that one is over.
    rest: Option<Rest>,
    /// `sampleName`, for when these are the file's first records.
    sample_name: Option<String>,
}

/// What a region leaves after its first block: its lines, and what a combiner that had only seen
/// this region would hold.
struct Rest {
    /// Of everything that is over in the region but its first block.
    lines: String,
    /// Where the line of the first call starts.
    first_call: Option<usize>,
    /// The block still open at the region's end.
    open: Option<HomRefBlock>,
    next_available_start: i64,
    contig_of_next_available_start: Option<String>,
}

impl HomRefBlock {
    /// Whether this block, open where `next` starts, would have gone on with the records `next` was
    /// made of without it; `None` when that takes the records to tell.
    ///
    /// The tests are `submit`'s for each record: contiguous with the open block, its GQ in the band,
    /// the same ploidy and number of PLs (`genotypeCanBeMergedInCurrentBlock`). `next` was made by
    /// passing them all among its own records, so they are asked once, of the two blocks.
    fn goes_on_in(&self, next: &HomRefBlock) -> Option<bool> {
        if !self.is_contiguous(&next.starting) {
            return Some(false);
        }
        let (Some(pls), Some(next_pls)) = (&self.min_pls, &next.min_pls) else {
            return None;
        };
        // A first record that overlaps this block is refused, and a block with posteriors takes its
        // GQ from them: both are left to the records.
        let known =
            next.starting.start == self.end + 1 && self.min_pps.is_none() && next.min_pps.is_none();
        // No two bands overlap, so `next`'s GQs are all in this one's or all out of it.
        let band = |block: &HomRefBlock| (block.min_gq_bound, block.max_gq_bound);
        known.then(|| {
            band(self) == band(next) && self.ploidy == next.ploidy && pls.len() == next_pls.len()
        })
    }

    /// Goes on with the records of `next`, as [`Self::goes_on_in`] says it does.
    ///
    /// `HomRefBlock.add` keeps the smallest of each PL, every depth and the last end. The smallest of
    /// two blocks' smallest PLs are those of all their records, and the depths' order does not matter
    /// to their median, so joining the blocks is adding the records.
    fn join(&mut self, next: HomRefBlock) -> Result<(), EngineError> {
        let min = self.min_pls.as_mut().expect("both have PLs");
        for (slot, pl) in min.iter_mut().zip(next.min_pls.iter().flatten()) {
            *slot = (*slot).min(*pl);
        }
        self.min_gq = calculate_gq_from_pls(min)?;
        self.dps.extend(next.dps);
        self.end = next.end;
        Ok(())
    }
}

impl BlockCombiner {
    /// A region's records folded apart from those before it, on any thread, with the lines of all
    /// that is over in it but its first block, which one open before may go on in. The records come
    /// back when they have to be submitted in their turn: one is refused, the first is a block's and
    /// not a site, or they are reblocked.
    ///
    /// Only the settings of `self` are read, none of what it holds: a worker is given a combiner of
    /// its own that no record is ever submitted to.
    pub fn fold<E>(
        &self,
        mut records: Vec<RefRecord>,
        lines: &RecordLines<'_, E>,
    ) -> Result<Folded, Vec<RefRecord>> {
        if self.reblocking.is_some() {
            return Err(records);
        }
        // A combiner of this region alone, with the same bands.
        let bands = self.partitions.clone();
        let mut apart = BlockCombiner::new(bands, self.floor_blocks, None);
        let (mut first, mut over, mut text) = (None, false, String::new());
        // `first` is the region's first block once something else follows it, `over` says that it
        // has, and `text` holds the lines after it. The first call: which record, and where its line
        // starts.
        let mut call = None;
        for (at, record) in records.iter().enumerate() {
            let is_first = apart.sample_name.is_none();
            if apart.submit_from_model(record).is_err() {
                return Err(records);
            }
            // Its record may have no GQ or PLs to tell whether a block before goes on in it.
            if is_first && apart.current_block.is_some() && matches!(record, RefRecord::Call(_)) {
                return Err(records);
            }
            // Only a call sets the marker, and it is the last thing queued: the block it closed is
            // before it.
            let is_call = call.is_none() && apart.next_available_start != -1;
            let ready = std::mem::take(&mut apart.to_output);
            let last = ready.len().wrapping_sub(1);
            for (index, one) in ready.into_iter().enumerate() {
                if is_call && index == last {
                    call = Some((at, text.len()));
                }
                match one {
                    // The first thing that is over, when it is a block, may go on from the region
                    // before. When it is a call, the region starts with it and has no first block.
                    Ready::Block(block) if !over => first = Some(block),
                    one => {
                        if apart.write_line(one, lines, &mut text).is_err() {
                            return Err(records);
                        }
                    }
                }
                over = true;
            }
        }
        // One block, still open, is all there is: it is the first and the last.
        if !over {
            first = apart.current_block.take();
        }
        // No deletion reaches past the first call to matter: that call sets the marker anew.
        records.truncate(call.map_or(usize::MAX, |(at, _)| at));
        Ok(Folded {
            lead: records,
            first,
            rest: over.then_some(Rest {
                lines: text,
                first_call: call.map(|(_, line)| line),
                open: apart.current_block,
                next_available_start: apart.next_available_start,
                contig_of_next_available_start: apart.contig_of_next_available_start,
            }),
            sample_name: apart.sample_name,
        })
    }

    /// Submits the records `folded` was made of; the lines that go after what is ready are handed
    /// back.
    ///
    /// Called for one region after the other, in the file's order. What it leaves in the combiner is
    /// what submitting the records one by one would leave.
    pub fn append(&mut self, folded: Folded) -> Result<String, EngineError> {
        let (mut rest, mut lines) = (folded.rest, String::new());
        if self.sample_name.is_none() {
            self.sample_name = folded.sample_name;
        }
        if let Some(first) = folded.first {
            // The last variant ends at or after the first record: `addHomRefSite` may drop some.
            let covered = self.next_available_start >= first.starting.start
                && self.contig_of_next_available_start.as_ref() == Some(&first.starting.contig);
            // `None` is "submit the records to know".
            let goes_on = match &self.current_block {
                _ if covered => None,
                Some(open) => open.goes_on_in(&first),
                None => Some(false),
            };
            match goes_on {
                Some(true) => {
                    let open = self.current_block.as_mut();
                    open.expect("it goes on").join(first)?;
                }
                Some(false) => {
                    self.emit_current_block();
                    self.current_block = Some(first);
                }
                None => {
                    for record in &folded.lead {
                        self.submit_from_model(record)?;
                    }
                    // What is left of the rest starts at the first call. `?` leaves the closure
                    // with `None` when there was no call: the records just submitted were all.
                    rest = rest.and_then(|mut rest| {
                        rest.lines.drain(..rest.first_call?);
                        Some(rest)
                    });
                }
            }
            // "otherwise, reset to non-relevant", as the first record past the variant does.
            if goes_on.is_some() {
                self.next_available_start = -1;
                self.contig_of_next_available_start = None;
            }
        }
        // The rest begins with what ended the first block, so nothing goes on in what is open.
        if let Some(rest) = rest {
            self.emit_current_block();
            lines = rest.lines;
            self.current_block = rest.open;
            self.next_available_start = rest.next_available_start;
            self.contig_of_next_available_start = rest.contig_of_next_available_start;
        }
        Ok(lines)
    }
}
