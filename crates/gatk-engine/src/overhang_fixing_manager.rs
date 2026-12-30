//! `OverhangFixingManager`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.rnaseq.OverhangFixingManager` (GATK 4.6.2.0).
//!
//! The second piece of `SplitNCigarReads`, and the one that decides what the output reads look
//! like. The tool splits a read at every `N` and hands the resulting family here; this class holds
//! the families in a priority queue, remembers where the splices were, and soft-clips the overhang a
//! read leaves on the far side of a splice when the bases there disagree with the reference.
//!
//! # Three ways a span is refused before a single base is compared
//!
//! ```java
//! if ( spanToTest < 1 || spanToTest > maxBasesInOverhang || spanToTest > readLength / 2 ) {
//!     return false;
//! }
//! ```
//!
//! The last one is integer division against a **strict** comparison, so on a ten-base read a span of
//! five is still tested and six is refused, while on a nine-base read five is already refused. The
//! same span, two different answers, one base of read length apart.
//!
//! And there are two ways to say yes: more than `maxMismatchesInOverhang` mismatches returns early,
//! and a span where at least `(span+1)/2` bases mismatch returns true at the end even when the
//! tolerance was never exceeded. One mismatch out of two is a mismatch by the second rule while the
//! tolerance is one.
//!
//! # The queue is Java's, heap and all
//!
//! `waitingReadGroups` is a `PriorityQueue`, whose poll order for **equal** elements is decided by
//! the shape of its binary heap rather than by anything in the comparator. The class's own comment
//! says it does not guarantee coordinate order, so a port that used a stable sort would produce a
//! different, equally valid file, and no golden could hold. The queue is therefore the shared
//! [`priority_queue`], whose tie rules are recorded in
//! `docs/jdk-derived-code-rewritten-from-behaviour.md`, so the two poll the same reads in the same
//! order.
//!
//! # The mate key is deliberately asymmetric
//!
//! `makeKey(name, !isFirstOfPair, oldStart)` stores, `makeKey(name, isFirstOfPair, mateStart)` looks
//! up. A read stores the key its **mate** will search for, and the position in it is the read's
//! **old** start, so a mate already pointing at the clipped read's new position misses.

use std::collections::HashMap;
use std::fmt::Write;

use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

use crate::clipping::{self, ClipError};
use crate::interval::SimpleInterval;
use crate::java_exception::throw;
use crate::priority_queue;
use crate::read;
use crate::read_utils;
use crate::sa_tag;

/// The arguments `SplitNCigarReads` hands the manager.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OverhangArguments {
    /// `--max-reads-in-memory`, 150000 in the tool.
    pub max_records_in_memory: usize,
    /// `--max-mismatches-in-overhang`.
    pub max_mismatches_in_overhang: i32,
    /// `--max-bases-in-overhang`.
    pub max_bases_in_overhang: i32,
    /// `--do-not-fix-overhangs`.
    pub do_not_fix_overhangs: bool,
    /// `--process-secondary-alignments`.
    pub process_secondary_reads: bool,
    /// The reads' contigs that the dictionary of the manager's `GenomeLocParser` does not name.
    pub unknown_contigs: Vec<String>,
}

impl Default for OverhangArguments {
    fn default() -> Self {
        OverhangArguments {
            max_records_in_memory: 150_000,
            max_mismatches_in_overhang: 1,
            max_bases_in_overhang: 40,
            do_not_fix_overhangs: false,
            process_secondary_reads: false,
            unknown_contigs: Vec::new(),
        }
    }
}

/// The reference source a splice asks for its bases: contig, 1-based inclusive start and stop.
///
/// A callback rather than a reader, because the manager's only need of a reference is this one
/// query and the tool already holds an open one.
pub type ReferenceQuery<'a> = &'a mut dyn FnMut(&str, i32, i32) -> Result<Vec<u8>, String>;

/// `MAX_SPLICES_TO_KEEP`.
pub const MAX_SPLICES_TO_KEEP: usize = 1000;

/// What the manager refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OverhangError {
    /// `activateWriting` called twice.
    AlreadyWriting,
    /// An empty family, which `Utils.nonEmpty` refuses.
    EmptyReadGroup,
    /// The reference could not be read for a splice.
    Reference(String),
    /// A clip that the clipper itself refused.
    Clip(ClipError),
    /// A tag on a read of a family that could not be parsed.
    SaTag(sa_tag::SaTagError),
}

impl OverhangError {
    /// The message the reference carries, for the two it words itself.
    pub fn message(&self) -> String {
        match self {
            OverhangError::AlreadyWriting => {
                "Cannot activate writing for OverhangClippingManager multiple times".to_string()
            }
            OverhangError::EmptyReadGroup => {
                "readGroup added to manager is empty, which is not allowed".to_string()
            }
            OverhangError::Reference(text) => text.clone(),
            OverhangError::Clip(error) => error.message(),
            OverhangError::SaTag(error) => error.message(),
        }
    }
}

/// `OverhangFixingManager.Splice`: a location and the reference bases under it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Splice {
    pub loc: SimpleInterval,
    pub reference: Vec<u8>,
}

/// `setRead`'s location: only when the read is mapped **and** its soft start is strictly before its
/// soft end, so a read consuming no reference is left without one. It may begin before the contig
/// does: `createGenomeLoc` does not ask for a place on the reference.
fn unclipped(record: &BamRecord, header: &SamHeader, unknown: &[String]) -> Option<(i32, i32)> {
    let (start, end) = (read_utils::soft_start(record), read_utils::soft_end(record));
    if read::is_unmapped(record) || start >= end {
        return None;
    }
    let contig = contig_of(record, header)?;
    if unknown.iter().any(|name| name == contig) {
        throw(
            "org.broadinstitute.hellbender.exceptions.UserException$MalformedGenomeLoc",
            format!(
                "Badly formed genome unclippedLoc: Contig {contig} given as location, but this \
                 contig isn't present in the Fasta sequence dictionary"
            ),
        )
    }
    Some((start, end))
}

/// A family of pieces: its `OverhangFixingManager.SplitRead`s.
#[derive(Default)]
struct Family {
    reads: Vec<BamRecord>,
    /// `unclippedLoc` of each read.
    spans: Vec<Span>,
    /// The cigar and the start its first read arrived with, once it has been given others.
    old: Option<(Cigar, i32)>,
}

/// Where a read is with its soft clips.
#[derive(Clone, Copy)]
struct Span {
    /// The start and end on the read's own contig. None when the read is unmapped or consumes no
    /// reference bases.
    ends: Option<(i32, i32)>,
    /// Its place in the list of [`Waiting::bins`] that holds it.
    at: u32,
}

impl Family {
    /// `new SplitRead(read)` for each read.
    fn new(reads: Vec<BamRecord>, header: &SamHeader, unknown: &[String]) -> Family {
        let span = |read| Span {
            ends: unclipped(read, header, unknown),
            at: 0,
        };
        Family {
            spans: reads.iter().map(span).collect(),
            reads,
            old: None,
        }
    }

    /// `fixSplit` of one read, and `setRead` with what the clipper leaves of it. Answers whether
    /// it was clipped.
    fn fix_split(
        &mut self,
        member: usize,
        splice: &Splice,
        arguments: &OverhangArguments,
        header: &SamHeader,
    ) -> Result<bool, OverhangError> {
        let read = &mut self.reads[member];
        let Some((first, last)) = overhang(read, self.spans[member].ends, splice, arguments) else {
            return Ok(false);
        };
        if member == 0 && self.old.is_none() {
            self.old = Some((read.cigar.clone(), read.alignment_start));
        }
        *read = clipping::soft_clip_by_read_coordinates(
            std::mem::take(read),
            Some(header),
            first,
            last,
        )
        .map_err(OverhangError::Clip)?;
        self.spans[member].ends = unclipped(read, header, &arguments.unknown_contigs);
        Ok(true)
    }
}

/// The contig, a read with none after all others, then the start and the strand: what
/// [`read_utils::compare_read_coordinate`] looks at first, as one number.
fn place_of(record: &BamRecord) -> u64 {
    let (contig, start) = match record.reference_index {
        read::NO_ALIGNMENT_REFERENCE_INDEX => (i32::MAX, 0),
        contig => (contig, record.alignment_start),
    };
    let start = (start as u32) ^ (1 << 31);
    (contig as u64) << 33 | u64::from(start) << 1 | u64::from(read::is_reverse_strand(record))
}

/// `waitingReadGroups`, and where each read's unclipped span begins, so that a new splice is tried
/// on the reads around it and not on the whole queue.
struct Waiting {
    /// The families by their slot, in the order `SplitReadComparator` makes of their first reads.
    queue: Vec<u32>,
    families: Vec<Family>,
    /// The [`place_of`] the first read of each family, beside them so that the queue finds it at
    /// once.
    places: Vec<u64>,
    /// The slots no family is in.
    free: Vec<u32>,
    /// `waitingReads`.
    reads: usize,
    /// The start, slot and place in its family of each read with a span, by [`bin_of`] the start.
    bins: Vec<Vec<(i32, u32, u32)>>,
    /// No span held is longer than this.
    longest: i32,
}

/// The lists of [`Waiting::bins`], which starts far from each other share.
const BINS: i32 = 1 << 14;

/// The 256 bases a start is in, which name its list of [`Waiting::bins`].
fn bin_of(start: i32) -> i32 {
    start >> 8
}

impl Waiting {
    fn new() -> Self {
        Waiting {
            queue: Vec::new(),
            families: Vec::new(),
            places: Vec::new(),
            free: Vec::new(),
            reads: 0,
            bins: vec![Vec::new(); BINS as usize],
            longest: 0,
        }
    }

    /// The first read of the next family.
    fn peek(&self) -> Option<&BamRecord> {
        let next = *self.queue.first()?;
        self.families[next as usize].reads.first()
    }

    fn index(&mut self, slot: u32, member: usize) {
        let span = &mut self.families[slot as usize].spans[member];
        if let Some((start, end)) = span.ends {
            self.longest = self.longest.max(end - start);
            let bin = &mut self.bins[(bin_of(start) & (BINS - 1)) as usize];
            span.at = bin.len() as u32;
            bin.push((start, slot, member as u32));
        }
    }

    fn forget(&mut self, slot: u32, member: usize) {
        let span = self.families[slot as usize].spans[member];
        if let Some((start, _)) = span.ends {
            let bin = &mut self.bins[(bin_of(start) & (BINS - 1)) as usize];
            bin.swap_remove(span.at as usize);
            // The last of the list has taken its place.
            if let Some(&(_, slot, member)) = bin.get(span.at as usize) {
                self.families[slot as usize].spans[member as usize].at = span.at;
            }
        }
    }

    fn push(&mut self, family: Family) {
        let slot = self.free.pop().unwrap_or(self.families.len() as u32);
        if slot as usize == self.families.len() {
            self.families.push(Family::default());
            self.places.push(0);
        }
        self.reads += family.reads.len();
        self.places[slot as usize] = place_of(&family.reads[0]);
        let members = family.reads.len();
        self.families[slot as usize] = family;
        for member in 0..members {
            self.index(slot, member);
        }
        let (families, places) = (&self.families, &self.places);
        priority_queue::push(&mut self.queue, slot, |a, b| {
            compare(families, places, *a, *b)
        });
    }

    fn pop(&mut self) -> Option<Family> {
        let (families, places) = (&self.families, &self.places);
        let slot = priority_queue::pop(&mut self.queue, |a, b| compare(families, places, *a, *b))?;
        for member in 0..self.families[slot as usize].reads.len() {
            self.forget(slot, member);
        }
        self.free.push(slot);
        let family = std::mem::take(&mut self.families[slot as usize]);
        self.reads -= family.reads.len();
        if self.reads == 0 {
            self.longest = 0;
        }
        Some(family)
    }

    /// The reads one of whose ends may overhang the splice, by slot and place in the family: those
    /// that cross its last base, and those that cross its first.
    fn around(&self, contig: i32, start: i32, end: i32) -> Vec<(u32, usize)> {
        let mut around = Vec::new();
        let mut reach = |first: i32, last: i32| {
            let (from, to) = (bin_of(first), bin_of(last));
            for bin in from..=to.min(from.saturating_add(BINS - 1)) {
                for &(at, slot, member) in &self.bins[(bin & (BINS - 1)) as usize] {
                    let read = &self.families[slot as usize].reads[member as usize];
                    if (first..=last).contains(&at) && read.reference_index == contig {
                        around.push((slot, member as usize));
                    }
                }
            }
        };
        if end - start <= self.longest {
            // The two stretches meet, and a read in both is tried once.
            reach(start.saturating_sub(self.longest), end);
        } else {
            reach(start.saturating_sub(self.longest), start);
            reach(end.saturating_sub(self.longest), end);
        }
        around
    }
}

/// `SplitReadComparator`: the first read of each family, through `ReadCoordinateComparator`.
fn compare(families: &[Family], places: &[u64], first: u32, second: u32) -> std::cmp::Ordering {
    let (first, second) = (first as usize, second as usize);
    places[first].cmp(&places[second]).then_with(|| {
        read_utils::compare_read_coordinate(&families[first].reads[0], &families[second].reads[0])
    })
}

/// `OverhangFixingManager`.
///
/// The writer is a `Vec` here rather than a trait object: the caller empties it as it fills, and a
/// collected list is what a suite can compare.
pub struct OverhangFixingManager {
    header: SamHeader,
    arguments: OverhangArguments,
    /// The `TreeSet`: one contig's splices at a time, by start and then by end.
    splices: Vec<Splice>,
    /// The furthest end among each splice and those before it.
    reach: Vec<i32>,
    waiting: Waiting,
    output_to_file: bool,
    mate_changed_reads: HashMap<String, (i32, String)>,
    /// What the reference hands to `writer.addRead`, in the order it hands it over.
    pub written: Vec<BamRecord>,
}

impl OverhangFixingManager {
    pub fn new(header: &SamHeader, arguments: OverhangArguments) -> OverhangFixingManager {
        OverhangFixingManager {
            header: header.clone(),
            arguments,
            splices: Vec::new(),
            reach: Vec::new(),
            waiting: Waiting::new(),
            output_to_file: false,
            mate_changed_reads: HashMap::new(),
            written: Vec::new(),
        }
    }

    /// `getNReadsInQueue`.
    pub fn reads_in_queue(&self) -> usize {
        self.waiting.reads
    }

    /// `getSplicesForTesting`, which the suite compares against.
    pub fn splices(&self) -> &[Splice] {
        &self.splices
    }

    /// `addSplicePosition`.
    ///
    /// Returns `None` for a splice already held **and** for a manager with overhang fixing turned
    /// off, which is the reference's own conflation: the two are told apart by whether anything is
    /// held afterwards.
    ///
    /// `reference` is asked for the bases only once the splice is known to be new, and the waiting
    /// reads are run against it there and then.
    pub fn add_splice_position(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        reference: ReferenceQuery<'_>,
    ) -> Result<Option<Splice>, OverhangError> {
        if self.arguments.do_not_fix_overhangs {
            return Ok(None);
        }

        // The contig is compared against the FIRST splice of the sorted set, not the last one
        // added, which is the same thing only because the set holds one contig at a time.
        let same_contig = self
            .splices
            .first()
            .is_none_or(|first| first.loc.contig == contig);
        let place = self
            .splices
            .binary_search_by_key(&(start, end), |held| (held.loc.start, held.loc.end));
        if same_contig && place.is_ok() {
            return Ok(None);
        }
        let Some(loc) = SimpleInterval::new(contig, start, end) else {
            return Ok(None);
        };

        let bases = reference(contig, start, end).map_err(OverhangError::Reference)?;
        let splice = Splice {
            loc,
            reference: bases,
        };
        if !same_contig {
            self.splices.clear();
            self.reach.clear();
        }

        let index = self
            .header
            .sequences
            .iter()
            .position(|sequence| sequence.name == contig)
            .map_or(-1, |index| index as i32);
        let waiting = &mut self.waiting;
        for (slot, member) in waiting.around(index, start, end) {
            // Out of its list for as long as its start may move.
            waiting.forget(slot, member);
            let family = &mut waiting.families[slot as usize];
            if family.fix_split(member, &splice, &self.arguments, &self.header)? && member == 0 {
                waiting.places[slot as usize] = place_of(&family.reads[0]);
            }
            waiting.index(slot, member);
        }

        let place = match place {
            Err(place) if same_contig => place,
            _ => 0,
        };
        self.splices.insert(place, splice.clone());
        if self.splices.len() > MAX_SPLICES_TO_KEEP {
            self.clean_splices();
        }
        self.reach.clear();
        let mut furthest = i32::MIN;
        self.reach.extend(self.splices.iter().map(|held| {
            furthest = furthest.max(held.loc.end);
            furthest
        }));
        Ok(Some(splice))
    }

    /// `cleanSplices`: the lowest half of the set, dropped.
    fn clean_splices(&mut self) {
        let target = self.splices.len() / 2;
        self.splices.drain(0..target);
    }

    /// `addReadGroup`.
    pub fn add_read_group(&mut self, group: Vec<BamRecord>) -> Result<(), OverhangError> {
        if group.is_empty() {
            return Err(OverhangError::EmptyReadGroup);
        }

        // The flush decision is taken from the queue BEFORE the new family joins it.
        let too_many_reads = self.waiting.reads >= self.arguments.max_records_in_memory;
        let first_new = &group[0];
        let encountered_new_contig = self.waiting.peek().is_some_and(|top| {
            !read::is_unmapped(top)
                && !read::is_unmapped(first_new)
                && contig_of(top, &self.header) != contig_of(first_new, &self.header)
        });

        if too_many_reads || encountered_new_contig {
            // A new contig empties the queue; pressure alone empties half of it.
            let target = if encountered_new_contig {
                0
            } else {
                self.arguments.max_records_in_memory / 2
            };
            self.write_reads(target)?;
        }

        let mut family = Family::new(group, &self.header, &self.arguments.unknown_contigs);
        for member in 0..family.reads.len() {
            let on_contig = self.splices.first().is_some_and(|first| {
                contig_of(&family.reads[member], &self.header) == Some(first.loc.contig.as_str())
            });
            if let (true, Some((start, _))) = (on_contig, family.spans[member].ends) {
                // Those that end before the read, and those that start after it, are passed over.
                let first = self.reach.partition_point(|reach| *reach < start);
                for splice in &self.splices[first..] {
                    // Asked each time: a clip through an insertion moves the end outwards.
                    let ends = family.spans[member].ends;
                    if ends.is_none_or(|(_, end)| splice.loc.start > end) {
                        break;
                    }
                    family.fix_split(member, splice, &self.arguments, &self.header)?;
                }
            }
        }
        self.waiting.push(family);
        Ok(())
    }

    /// `flush`.
    pub fn flush(&mut self) -> Result<(), OverhangError> {
        self.write_reads(0)
    }

    /// `writeReads(targetQueueSize)`.
    ///
    /// Before writing is active this records nothing but the mate repairs, and only for a family
    /// whose **first** read is not secondary and has actually been clipped.
    fn write_reads(&mut self, target: usize) -> Result<(), OverhangError> {
        while self.waiting.reads > target {
            let Some(mut family) = self.waiting.pop() else {
                break;
            };

            if self.output_to_file {
                repair_supplementary_tags(&mut family.reads, &self.header)?;
                self.written.append(&mut family.reads);
            } else if let Some((cigar, start)) = &family.old {
                // `hasBeenOverhangClipped`: either the cigar or the start changed.
                let first = &family.reads[0];
                if !read::is_secondary_alignment(first)
                    && (*cigar != first.cigar || *start != first.alignment_start)
                {
                    self.set_mate_changed(first, *start);
                }
            }
        }
        Ok(())
    }

    /// `SplitRead.setMateChanged`: the key a read stores is the one its **mate** will look up.
    fn set_mate_changed(&mut self, read: &BamRecord, old_start: i32) {
        if read::is_unmapped(read) {
            return;
        }
        let key = make_key(&read.read_name, !read::is_first_of_pair(read), old_start);
        let now = (read.alignment_start, read.cigar.to_text());
        self.mate_changed_reads.insert(key, now);
    }

    /// `activateWriting`: flushes what is waiting, forgets the splices, and refuses a second call.
    pub fn activate_writing(&mut self) -> Result<(), OverhangError> {
        if self.output_to_file {
            return Err(OverhangError::AlreadyWriting);
        }
        self.flush()?;
        self.splices.clear();
        self.reach.clear();
        self.output_to_file = true;
        Ok(())
    }

    /// `setPredictedMateInformation`: move a mate to where its partner was clipped to.
    ///
    /// Returns whether the read was edited. Before writing is active this is always false, which is
    /// what makes the first pass a recording pass.
    pub fn set_predicted_mate_information(&self, record: &mut BamRecord) -> bool {
        if !self.output_to_file {
            return false;
        }
        if record.read_bases.is_empty() || !read::is_paired(record) {
            return false;
        }
        let key = make_key(
            &record.read_name,
            read::is_first_of_pair(record),
            record.mate_alignment_start,
        );
        let Some((start, cigar)) = self.mate_changed_reads.get(&key) else {
            return false;
        };
        record.mate_alignment_start = *start;
        if record.tags.contains(Tag::new(b"MC")) {
            record
                .tags
                .insert(Tag::new(b"MC"), TagValue::Str(cigar.clone()));
        }
        true
    }
}

/// `SplitNCigarReads.repairSupplementaryTags`.
///
/// It lives here because it is what the manager calls on the way out, and it is the only place the
/// three tags are cleared: NM, MD and NH break when a read is split, and nothing recomputes them.
pub fn repair_supplementary_tags(
    family: &mut [BamRecord],
    header: &SamHeader,
) -> Result<(), OverhangError> {
    for record in family.iter_mut() {
        for name in [b"NM", b"MD", b"NH"] {
            record.tags.remove(Tag::new(name));
        }
    }
    match family {
        [primary, pieces @ ..] if !pieces.is_empty() => {
            sa_tag::set_reads_as_supplemental(primary, pieces, header).map_err(OverhangError::SaTag)
        }
        _ => Ok(()),
    }
}

/// `fixSplit`: the bases of the overhang the read leaves across this splice, if they disagree with
/// the reference's.
///
/// The caller has seen that the two are on one contig.
fn overhang(
    record: &BamRecord,
    unclipped: Option<(i32, i32)>,
    splice: &Splice,
    arguments: &OverhangArguments,
) -> Option<(i32, i32)> {
    let read_loc = unclipped?;
    let splice_loc = (splice.loc.start, splice.loc.end);
    let left = is_left_overhang(read_loc, splice_loc);
    if !left && !is_right_overhang(read_loc, splice_loc) {
        return None;
    }
    if !arguments.process_secondary_reads && read::is_secondary_alignment(record) {
        return None;
    }

    // The bases the cigar consumes that are not clipping, which is what stops a soft-clipped read
    // from being clipped again on the strength of bases it no longer aligns.
    let read_bases_length: i32 = record
        .cigar
        .elements
        .iter()
        .filter(|element| element.op.consumes_read_bases() && !is_clipping(element.op))
        .map(|element| element.length as i32)
        .sum();

    if left {
        let overhang = splice.loc.end - record.alignment_start + 1;
        overhanging_bases_mismatch(
            &record.read_bases,
            record.alignment_start - read_loc.0,
            read_bases_length,
            &splice.reference,
            splice.reference.len() as i32 - overhang,
            overhang,
            arguments,
        )
        .then_some((0, splice.loc.end - read_loc.0))
    } else {
        let overhang = read_loc.1 - splice.loc.start + 1;
        let length = record.read_bases.len() as i32;
        overhanging_bases_mismatch(
            &record.read_bases,
            length - overhang,
            read_bases_length,
            &splice.reference,
            0,
            read_utils::end(record) - splice.loc.start + 1,
            arguments,
        )
        .then_some((length - overhang, length - 1))
    }
}

/// `isLeftOverhang`: starts inside the splice, past its start, and runs beyond its end.
pub fn is_left_overhang(read_loc: (i32, i32), splice_loc: (i32, i32)) -> bool {
    read_loc.0 <= splice_loc.1 && read_loc.0 > splice_loc.0 && read_loc.1 > splice_loc.1
}

/// `isRightOverhang`: ends inside the splice, before its end, and starts before its start.
pub fn is_right_overhang(read_loc: (i32, i32), splice_loc: (i32, i32)) -> bool {
    read_loc.1 >= splice_loc.0 && read_loc.1 < splice_loc.1 && read_loc.0 < splice_loc.0
}

/// `overhangingBasesMismatch`.
///
/// Three refusals before anything is compared, then two ways to say yes: the tolerance, and the
/// half rule at the end. The `spanToTest > readLength / 2` gate is integer division against a
/// strict comparison, so a span of five is tested on a ten-base read and refused on a nine-base one.
pub fn overhanging_bases_mismatch(
    read_bases: &[u8],
    read_start_index: i32,
    read_length: i32,
    reference: &[u8],
    reference_start_index: i32,
    span_to_test: i32,
    arguments: &OverhangArguments,
) -> bool {
    if span_to_test < 1
        || span_to_test > arguments.max_bases_in_overhang
        || span_to_test > read_length / 2
    {
        return false;
    }

    let mut mismatches = 0;
    for i in 0..span_to_test {
        let read_index = read_start_index + i;
        let reference_index = reference_start_index + i;
        // Java would throw ArrayIndexOutOfBounds here; a port that indexed out of range would
        // panic, so an out-of-range span is treated as no mismatch at that base. Nothing in the
        // reference reaches it: the caller's arithmetic keeps both indices inside their arrays.
        let (Some(&base), Some(&expected)) = (
            usize::try_from(read_index)
                .ok()
                .and_then(|i| read_bases.get(i)),
            usize::try_from(reference_index)
                .ok()
                .and_then(|i| reference.get(i)),
        ) else {
            continue;
        };
        if base != expected {
            mismatches += 1;
            if mismatches > arguments.max_mismatches_in_overhang {
                return true;
            }
        }
    }

    mismatches >= (span_to_test + 1) / 2
}

/// `makeKey(name, firstOfPair, mateStart)`, whose `@` is forbidden in read names by the SAM spec.
pub fn make_key(name: &str, first_of_pair: bool, mate_start: i32) -> String {
    let mut key = String::with_capacity(name.len() + 14);
    key.push_str(name);
    key.push_str(if first_of_pair { "@1@" } else { "@0@" });
    // A `String` never refuses a write.
    let _ = write!(key, "{mate_start}");
    key
}

/// `CigarOperator.isClipping`.
fn is_clipping(op: htsjdk_bam::cigar::Op) -> bool {
    use htsjdk_bam::cigar::Op;
    matches!(op, Op::S | Op::H)
}

fn contig_of<'a>(record: &BamRecord, header: &'a SamHeader) -> Option<&'a str> {
    usize::try_from(record.reference_index)
        .ok()
        .and_then(|index| header.sequences.get(index))
        .map(|sequence| sequence.name.as_str())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arguments() -> OverhangArguments {
        OverhangArguments::default()
    }

    /// `setRead` asks for no location of a read that is unmapped, whatever its cigar, nor of a mapped
    /// one that takes no reference, whose contig the reference may then lack.
    #[test]
    fn an_unmapped_read_or_one_without_reference_has_no_location() {
        let mut header = SamHeader::default();
        (header.sequences).push(htsjdk_bam::header::SequenceRecord::new("chr1", 1000));
        let read = |flags, cigar| BamRecord {
            flags,
            reference_index: 0,
            alignment_start: 100,
            cigar: htsjdk_bam::text_parse::parse_cigar(cigar).unwrap(),
            read_bases: vec![b'A'; 50],
            ..BamRecord::default()
        };
        let lacking = ["chr1".to_string()];
        assert_eq!(unclipped(&read(0, "10S40M"), &header, &[]), Some((90, 139)));
        assert_eq!(unclipped(&read(4, "10S40M"), &header, &lacking), None);
        assert_eq!(unclipped(&read(0, "50I"), &header, &lacking), None);
    }

    #[test]
    fn the_span_gate_is_strict_and_halves_downwards() {
        let read = b"ACGTACGTAC";
        let two_off = b"TTGTACGTAC";
        // Six of ten is refused, five of ten is tested, five of nine is refused.
        assert!(!overhanging_bases_mismatch(
            read,
            0,
            10,
            two_off,
            0,
            6,
            &arguments()
        ));
        assert!(overhanging_bases_mismatch(
            read,
            0,
            10,
            two_off,
            0,
            5,
            &arguments()
        ));
        assert!(!overhanging_bases_mismatch(
            read,
            0,
            9,
            two_off,
            0,
            5,
            &arguments()
        ));
    }

    #[test]
    fn one_mismatch_of_two_is_a_mismatch_although_the_tolerance_is_one() {
        let read = b"ACGTACGTAC";
        let one_off = b"TCGTACGTAC";
        // The tolerance is never exceeded; the half rule is what returns true.
        assert!(overhanging_bases_mismatch(
            read,
            0,
            10,
            one_off,
            0,
            2,
            &arguments()
        ));
        assert!(!overhanging_bases_mismatch(
            read,
            0,
            10,
            one_off,
            0,
            4,
            &arguments()
        ));
    }

    /// Families come and go, some at starts that share a list, and what is found around a splice is
    /// what a scan of the queue finds.
    #[test]
    fn a_splice_finds_the_reads_around_it() {
        use htsjdk_bam::cigar::{CigarElement, Op};
        let mut header = SamHeader::default();
        for name in ["1", "2"] {
            let sequence = htsjdk_bam::header::SequenceRecord::new(name, 1 << 25);
            header.sequences.push(sequence);
        }
        let mut seed = 1u32;
        let mut below = |limit: u32| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) % limit
        };
        let mut waiting = Waiting::new();
        let mut found = 0;
        for _ in 0..4000 {
            let mut read = || {
                let length = 1 + below(80);
                BamRecord {
                    flags: 0,
                    reference_index: below(2) as i32,
                    alignment_start: 1 + ((below(3) << 22) + below(900)) as i32,
                    cigar: Cigar::new(vec![CigarElement { length, op: Op::M }]),
                    ..BamRecord::default()
                }
            };
            waiting.push(Family::new(vec![read(), read()], &header, &[]));
            if below(4) > 0 && waiting.reads > 60 {
                waiting.pop();
            }

            let contig = below(2) as i32;
            let start = 1 + ((below(3) << 22) + below(900)) as i32;
            let end = start + below(200) as i32;
            let mut around = waiting.around(contig, start, end);
            around.sort_unstable();
            let mut expected = Vec::new();
            for &slot in &waiting.queue {
                let family = &waiting.families[slot as usize];
                for (member, span) in family.spans.iter().enumerate() {
                    let near = |edge: i32| {
                        let ends = span.ends;
                        ends.is_some_and(|(at, _)| at <= edge && at >= edge - waiting.longest)
                    };
                    if family.reads[member].reference_index == contig && (near(start) || near(end))
                    {
                        expected.push((slot, member));
                    }
                }
            }
            expected.sort_unstable();
            assert_eq!(around, expected);
            found += around.len();
        }
        assert!(found > 1000, "{found}");
    }

    #[test]
    fn the_overhang_predicates_are_mixed_strict_and_non_strict() {
        let splice = (50, 60);
        let starts_at_splice_start = (50, 70);
        let starts_one_later = (51, 70);
        let spans_the_splice = (40, 70);
        let ends_inside = (40, 55);

        assert!(!is_left_overhang(starts_at_splice_start, splice));
        assert!(is_left_overhang(starts_one_later, splice));
        assert!(!is_left_overhang(spans_the_splice, splice));
        assert!(!is_right_overhang(spans_the_splice, splice));
        assert!(is_right_overhang(ends_inside, splice));
    }

    #[test]
    fn the_mate_key_carries_the_other_end_of_the_pair() {
        assert_eq!(make_key("read1", true, 100), "read1@1@100");
        assert_eq!(make_key("read1", false, 100), "read1@0@100");
    }
}
