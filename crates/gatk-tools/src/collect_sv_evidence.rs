//! `CollectSVEvidence`: what one BAM contributes to structural-variant calling.
//!
//! One traversal writes four evidence files, and each has its own rule for which reads it will
//! look at: discordant pairs, split-read positions, per-site allele depths and per-interval read
//! counts.
//!
//! Each writer is a collector fed one read at a time, so a traversal holds the pending split
//! positions, one locus of discordant pairs and the per-site and per-interval counts, never the
//! reads. The functions over a slice of reads are those collectors run over the slice.
//!
//! # How the collectors stand to the reference
//!
//! The reference writes as it goes: split positions and pair batches once the traversal is past
//! them, site depths from a queue it refills from the VCF, depth intervals from an iterator over
//! the interval file. [`SplitCollector`] keeps that shape, and so does [`PairCollector`] with the
//! caller's per-start sort. The two depth counters instead keep every site's or interval's count
//! and write them all at the end, in file order; for a coordinate-sorted BAM, VCF and interval
//! file that is the same output.
//!
//! One case is not the same. The reference's depth counter holds ONE current interval and counts
//! a read only there, moving on through the file as the reads pass each interval's end;
//! [`DepthCounter`] counts a read in every interval holding its start. The two agree for sorted
//! intervals that do not overlap, and part ways for overlapping or unsorted ones.
//!
//! # Reading this file without reading Rust
//!
//! - `Option<T>` is a value or nothing (`Some(x)` or `None`), Java's nullable reference;
//!   `let Some(x) = y else { return; }` unwraps it or leaves.
//! - `x?` inside a function that returns an `Option` or a `Result` returns early with the nothing
//!   or the error, as an exception would leave the method.
//! - `&mut dyn FnMut(SplitRead)` is a callback taking one record: the writer's `write`.
//! - `BTreeMap` is a sorted map, Java's `TreeMap`; `first_entry` is its smallest key.
//! - `list.partition_point(test)` is a binary search: the first index where `test` turns false.
//! - A `trait` with `const`s is an interface whose implementors also fix constants: here each
//!   evidence kind's class name and tabix layout.
//! - `W: Write` makes a type generic over its output: a file in the tool, a `Vec<u8>` in tests.
//! - `value.to_be_bytes()` is `DataOutputStream.writeInt`'s four bytes, big-endian.

use crate::block_compressed_interval_stream::{IntervalStreamWriter, SvFeaturesHeader};
use crate::feature_output_stream::{BlockCompressedFeatures, BlockError};
use htsjdk_bam::header::SequenceRecord;
use htsjdk_tribble::tabix::{TabixFormat, ZERO_BASED};
use std::collections::HashMap;
use std::io::Write;

/// One read, reduced to what the four writers read off it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Read {
    /// `getName()`.
    pub name: String,
    /// The contig's index in the sequence dictionary, `getSequenceIndex(read.getContig())`.
    /// Only its order is read, against [`Read::mate_contig_index`]: the runner stores the index
    /// plus one, so a contig the dictionary lacks, -1 in the reference, is 0 and still first.
    pub contig_index: usize,
    /// `getContig()`.
    pub contig: String,
    /// `getStart()`, one-based.
    pub start: i32,
    /// `getMappingQuality()`.
    pub mapping_quality: i32,
    /// Cigar as (operator, length), the operator being one of `M`, `S`, `D`, `I`, `N`, `H`.
    pub cigar: Vec<(char, i32)>,
    // The flags below are the `GATKRead` accessors of the same names (`isPaired()`,
    // `isProperlyPaired()`, `mateIsUnmapped()` and so on). The mate's fields are `None` where the
    // read has no mate position to report.
    /// `isPaired()`, flag 0x1.
    pub paired: bool,
    /// `isProperlyPaired()`, 0x2: the discordant writer passes over a read that has it.
    pub properly_paired: bool,
    /// The 0x8 flag. GATK's `mateIsUnmapped()` also says unmapped for a mate with no contig or
    /// no start; the outer test reads it only on a paired read, as the reference must.
    pub mate_unmapped: bool,
    /// The mate's contig as an index ordered as [`Read::contig_index`] is, `None` with no
    /// mate contig at all.
    pub mate_contig_index: Option<usize>,
    /// `getMateContig()`, the name the record carries.
    pub mate_contig: Option<String>,
    /// `getMateStart()`, one-based.
    pub mate_start: Option<i32>,
    /// `isReverseStrand()`, 0x10.
    pub reverse_strand: bool,
    /// `mateIsReverseStrand()`, 0x20.
    pub mate_reverse_strand: bool,
    /// `isSupplementaryAlignment()`, 0x800.
    pub supplementary: bool,
    /// `isSecondaryAlignment()`, 0x100.
    pub secondary: bool,
    /// `isDuplicate()`, 0x400, which the `NOT_DUPLICATE` filter reads.
    pub duplicate: bool,
    /// The 0x4 flag. GATK's `isUnmapped()` also says unmapped for a read with no contig or no
    /// start; this field is the flag alone.
    pub unmapped: bool,
    /// The bases and their qualities, for the site-depth counter.
    pub bases: Vec<u8>,
    /// One quality per base.
    pub base_qualities: Vec<i32>,
    /// `ReadUtils.getAdaptorBoundary`, kept only where `isBaseInsideAdaptor` can be true: the
    /// boundary computes and the fragment length is at most `DEFAULT_ADAPTOR_SIZE`.
    pub adaptor_boundary: Option<i32>,
}

/// The one question the site-depth walk asks of a read beyond its fields.
impl Read {
    /// `ReadUtils.isBaseInsideAdaptor`, which the site-depth walk asks of every site it reaches.
    pub fn is_inside_adaptor(&self, position: i32) -> bool {
        match self.adaptor_boundary {
            // No boundary, or a fragment too long for the read to reach its adaptor.
            None => false,
            // A reverse read's adaptor lies before its alignment: the boundary and below.
            // A forward read's lies after it: the boundary and above.
            Some(boundary) if self.reverse_strand => position <= boundary,
            Some(boundary) => position >= boundary,
        }
    }
}

/// The two default read filters this tool adds on top of the walker's own:
/// `ReadFilterLibrary.MAPPED` and `ReadFilterLibrary.NOT_DUPLICATE`.
///
/// The walker applies its filters before `apply` sees a read, so every collector asks this first.
pub fn passes_default_filters(read: &Read) -> bool {
    !read.unmapped && !read.duplicate
}

/// The outer test in `apply`: a read whose MATE is unmapped, a supplementary alignment and a
/// secondary alignment are all skipped by both the split and the discordant writer, and by neither
/// of the two depth counters.
///
/// ```java
/// if ( !(read.isPaired() && read.mateIsUnmapped()) &&
///         !read.isSupplementaryAlignment() &&
///         !read.isSecondaryAlignment() ) {
/// ```
pub fn contributes_to_pair_evidence(read: &Read) -> bool {
    // `&&` short-circuits in both languages, so an unpaired read is never asked about its mate.
    !(read.paired && read.mate_unmapped) && !read.supplementary && !read.secondary
}

/// `isSoftClipped`: EXACTLY one end. A read clipped at both ends is not a split read at all.
///
/// ```java
/// return (firstOperator == CigarOperator.SOFT_CLIP && lastOperator != CigarOperator.SOFT_CLIP) ||
///         (firstOperator != CigarOperator.SOFT_CLIP && lastOperator == CigarOperator.SOFT_CLIP);
/// ```
///
/// which is "exactly one of the two" and is written here as `!=` on the two tests.
pub fn is_soft_clipped(read: &Read) -> bool {
    // An empty cigar has no first element. The reference's `getFirstCigarElement()` gives null
    // there, and `.getOperator()` on it throws. The walker's `WellformedReadFilter` keeps that
    // case from both: a mapped read's cigar must cover its bases, and it must have some.
    let Some((first, _)) = read.cigar.first() else {
        return false;
    };
    let Some((last, _)) = read.cigar.last() else {
        return false;
    };
    (*first == 'S') != (*last == 'S')
}

/// Which side of the split a position marks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Side {
    /// `POSITION.LEFT`: the clip is on the left, the position is the read's start.
    Left,
    /// `POSITION.RIGHT`: the clip is on the right, the position is past the alignment's end.
    Right,
    /// Neither end is a match, so the read gives no position.
    Middle,
}

/// The `POSITION` enum's three values.
///
/// The derived order is `Left < Right < Middle`, where the reference's ordinals are `LEFT 0,
/// MIDDLE 1, RIGHT 2`. Only the pending split positions are ordered, and `Middle` is never
/// pending, so the two orders agree on every pair compared.
impl Side {
    /// The text the codec writes, its `DIRECTION_LEFT` and `DIRECTION_RIGHT`; `middle` is never
    /// written, as no such record is made.
    pub fn name(self) -> &'static str {
        match self {
            Side::Left => "left",
            Side::Right => "right",
            Side::Middle => "middle",
        }
    }
}

/// `CigarOperator.consumesReferenceBases()`.
///
/// The cigar's operators are characters here; `I`, `S`, `H` and `P` consume none.
fn consumes_reference(operator: char) -> bool {
    matches!(operator, 'M' | 'D' | 'N' | '=' | 'X')
}

/// `getSplitPosition`.
///
/// The FIRST element being a match wins, whatever the last one is, and the position it gives is the
/// start plus every reference-consuming length: a deletion inside the alignment moves it out by its
/// own length. Only when the first is not a match is the last one asked.
///
/// ```java
/// if (read.getCigar().getFirstCigarElement().getOperator() == CigarOperator.M) {
/// ```
///
/// Only `M`: a cigar written with `=` or `X` is neither side.
pub fn split_position(read: &Read) -> (i32, Side) {
    match read.cigar.first() {
        // `POSITION.RIGHT`: the clip is at the end, so the split is just past the alignment.
        Some(('M', _)) => {
            // `filter(consumesReferenceBases).mapToInt(getLength).sum()`: the alignment's
            // reference length, so `start + length` is the base after its last one.
            let match_length: i32 = read
                .cigar
                .iter()
                .filter(|(operator, _)| consumes_reference(*operator))
                .map(|(_, length)| *length)
                .sum();
            (read.start + match_length, Side::Right)
        }
        // Not a leading match: the last element decides, and `LEFT` is the read's own start.
        _ => match read.cigar.last() {
            Some(('M', _)) => (read.start, Side::Left),
            // `new SplitPos(-1, POSITION.MIDDLE)`, which `countSplitRead` returns on at once.
            _ => (-1, Side::Middle),
        },
    }
}

/// One split-read record: a position, a side and how many reads were clipped there.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SplitRead {
    /// The read's contig.
    pub contig: String,
    /// The codec writes it zero-based.
    pub position: i32,
    /// Which side of the clip the position marks.
    pub side: Side,
    /// How many reads gave this position and side.
    pub count: i32,
}

/// Every split-read record one BAM produces, in output order.
///
/// Identical (position, side) pairs are counted together; the SAME position reached from the two
/// sides stays two records, because the side is part of what is compared.
pub fn split_reads(reads: &[Read]) -> Vec<SplitRead> {
    // The collector's two calls are `apply`'s per read and `onTraversalSuccess`'s final flush.
    let mut collector = SplitCollector::default();
    let mut out = Vec::new();
    for read in reads {
        collector.apply(read, &mut |split| out.push(split));
    }
    collector.finish(&mut |split| out.push(split));
    out
}

/// [`split_reads`] a read at a time: the positions still pending on the current contig.
///
/// The buffer is a priority queue over position then side. A read starting at `s` can only add a
/// position at `s` or past it, so a position before `s` is final and is written; a new contig
/// writes all of them.
#[derive(Debug, Default)]
pub struct SplitCollector {
    /// `currentChrom`: the contig of the last read that gave a position, `None` before any.
    contig: Option<String>,
    /// The reference's `PriorityQueue<SplitPos>` with its repeats folded into a count: each key
    /// once, with how many reads gave it. `flushSplitCounts` counts the equal heads as it polls
    /// them, so the record it writes is the same.
    pending: std::collections::BTreeMap<(i32, Side), i32>,
}

/// `countSplitRead` and `flushSplitCounts`, fed by the traversal.
impl SplitCollector {
    /// One read: its split position joins the pending ones, and those the traversal has passed
    /// are written through `emit` first.
    pub fn apply(&mut self, read: &Read, emit: &mut dyn FnMut(SplitRead)) {
        // `apply`'s outer test, after the walker's filters.
        if !passes_default_filters(read) || !contributes_to_pair_evidence(read) {
            return;
        }
        // `srWriter != null && isSoftClipped(read)`.
        if !is_soft_clipped(read) {
            return;
        }
        let (position, side) = split_position(read);
        // Before any flush: a read that gives no position does not move `currentChrom`.
        if side == Side::Middle {
            return;
        }
        // The first read sets the contig with nothing to flush; a new contig flushes everything,
        // `flushSplitCounts(splitPos -> true, ..)`, before the contig changes.
        if self.contig.as_deref() != Some(read.contig.as_str()) {
            self.finish(emit);
            self.contig = Some(read.contig.clone());
        } else {
            // The reference flushes `sp.pos < readStart - 1`, this `pos < readStart`, one base
            // further. Either way only positions no later read can reach are written: this read
            // and every later one on the contig give positions at `readStart` or past it. The
            // queue writes in key order, so the file is the same.
            while let Some(entry) = self.pending.first_entry() {
                if entry.key().0 >= read.start {
                    break;
                }
                let ((position, side), count) = entry.remove_entry();
                emit(self.record(position, side, count));
            }
        }
        // `splitCounts.add(splitPosition)`, as one more on its key.
        *self.pending.entry((position, side)).or_default() += 1;
    }

    /// Writes every pending position.
    pub fn finish(&mut self, emit: &mut dyn FnMut(SplitRead)) {
        // `mem::take` empties the map and hands its contents over, smallest key first.
        for ((position, side), count) in std::mem::take(&mut self.pending) {
            emit(self.record(position, side, count));
        }
    }

    /// `new SplitReadEvidence(sampleName, currentChrom, pos.pos, countAtPos, ..)`. The contig is
    /// the collector's, as the reference's is `currentChrom` and not the record's own.
    fn record(&self, position: i32, side: Side, count: i32) -> SplitRead {
        SplitRead {
            // Never empty here: a position is pending only once a read has set the contig.
            contig: self.contig.clone().unwrap_or_default(),
            // The codec writes zero-based positions.
            position: position - 1,
            side,
            count,
        }
    }
}

/// One discordant-pair record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DiscordantPair {
    /// The read's contig.
    pub contig: String,
    /// Zero-based, as the codec writes it.
    pub position: i32,
    /// `!isReverseStrand`. The codec prints `+` for true, so the two negations cancel and the
    /// output shows the read's own strand.
    pub strand: bool,
    /// The mate's contig.
    pub mate_contig: String,
    /// The mate's start, zero-based.
    pub mate_position: i32,
    /// `!isMateReverseStrand`, as for `strand`.
    pub mate_strand: bool,
}

/// `getReportableDiscordantReadPair`: a pair is written ONCE, by whichever of its two reads has the
/// smaller contig index, or the smaller start, and at an EQUAL start by the first of the two SEEN.
///
/// The last case is tracked by NAME within the locus, so two different pairs at one position are
/// still two records: the name set only ever suppresses a read's own mate.
///
/// ```java
/// final boolean seenBefore = observedDiscordantNamesAtThisLocus.remove(read.getName());
/// ```
///
/// Records are returned in traversal order. The Java's per-start sort is [`pair_order`], which
/// the caller applies to each start's batch.
pub fn discordant_pairs(reads: &[Read]) -> Vec<DiscordantPair> {
    // `filter_map` keeps the `Some` answers: a read that reports nothing adds no record.
    let mut collector = PairCollector::default();
    reads
        .iter()
        .filter_map(|read| collector.apply(read))
        .collect()
}

/// [`discordant_pairs`] a read at a time: the locus it is on and the names seen there.
#[derive(Debug)]
pub struct PairCollector {
    /// `observedDiscordantNames`. A list rather than a set: a locus holds a handful of names,
    /// and only membership is asked, so its order never reaches the output.
    seen_at_locus: Vec<String>,
    /// `currentDiscordantPosition`: the START alone, with no contig, as in the reference.
    current_position: i32,
}

/// The reference's field initialisers.
impl Default for PairCollector {
    fn default() -> Self {
        PairCollector {
            seen_at_locus: Vec::new(),
            // `currentDiscordantPosition = -1`, a start no mapped read has, so the first read
            // always opens a locus.
            current_position: -1,
        }
    }
}

/// `reportDiscordantReadPair` with `getReportableDiscordantReadPair`.
impl PairCollector {
    /// The record this read reports, if any. Sorting a start's records and writing them is the
    /// caller's, which `flushDiscordantReadPairs` does in the reference.
    pub fn apply(&mut self, read: &Read) -> Option<DiscordantPair> {
        // `apply`'s outer test, after the walker's filters.
        if !passes_default_filters(read) || !contributes_to_pair_evidence(read) {
            return None;
        }
        // An UNPAIRED read reports properly_paired as false, and the writer then asks it for a
        // mate it does not have: see `crashes_on_an_unpaired_read`.
        if read.properly_paired {
            return None;
        }
        // A new start opens a new locus and forgets the names. A read on the next contig at the
        // same start keeps them, as the reference compares the start alone.
        if read.start != self.current_position {
            self.current_position = read.start;
            self.seen_at_locus.clear();
        }
        // No mate contig. In the reference such a read never gets here: `mateIsUnmapped()` is
        // true for a mate with no contig, and the outer test passed the read by. Here only the
        // 0x8 flag was tested, so a read without it arrives, and reports nothing; the split
        // writer, behind the same outer test, does count it.
        let mate_index = read.mate_contig_index?;
        let mate_start = read.mate_start.unwrap_or(0);
        // The read whose own coordinate is the smaller reports the pair: by contig index, then
        // by start.
        let reportable = if read.contig_index < mate_index {
            true
        } else if read.contig_index == mate_index {
            if read.start < mate_start {
                true
            } else if read.start == mate_start {
                // Both reads at one start: `remove` answers whether the name was there, so the
                // first of the two adds it and reports, the second removes it and does not.
                match self
                    .seen_at_locus
                    .iter()
                    .position(|name| *name == read.name)
                {
                    // Seen before at this locus: removed and dropped.
                    Some(at) => {
                        self.seen_at_locus.remove(at);
                        false
                    }
                    None => {
                        self.seen_at_locus.push(read.name.clone());
                        true
                    }
                }
            } else {
                false
            }
        } else {
            false
        };
        // `new DiscordantRead(read)`, then `writeDiscordantPair`'s evidence. The positions are
        // kept zero-based, as the text codec prints them; the BCI encoding adds the one back.
        reportable.then(|| DiscordantPair {
            contig: read.contig.clone(),
            position: read.start - 1,
            strand: !read.reverse_strand,
            mate_contig: read.mate_contig.clone().unwrap_or_default(),
            mate_position: mate_start - 1,
            mate_strand: !read.mate_reverse_strand,
        })
    }
}

/// `DiscordantReadComparator`, which sorts the pairs gathered at one start before they are
/// written: contig by its dictionary index, start, the read's strand with `+` first, the mate's
/// contig by its dictionary index, the mate's start, the mate's strand with `+` first. A contig the
/// dictionary lacks is index -1, `None` here, and sorts first. Equal records are all kept.
pub fn pair_order(
    a: &DiscordantPair,
    b: &DiscordantPair,
    index: &dyn Fn(&str) -> Option<usize>,
) -> std::cmp::Ordering {
    // `then_with` is `thenComparing`: the next key is asked only on a tie. The strands are
    // compared as `b` against `a`: the reference sorts `isReadReverseStrand`, false first, and
    // `strand` is its negation, so `+` (true) must come first.
    index(&a.contig)
        .cmp(&index(&b.contig))
        .then_with(|| a.position.cmp(&b.position))
        .then_with(|| b.strand.cmp(&a.strand))
        .then_with(|| index(&a.mate_contig).cmp(&index(&b.mate_contig)))
        .then_with(|| a.mate_position.cmp(&b.mate_position))
        .then_with(|| b.mate_strand.cmp(&a.mate_strand))
}

/// Asking an unpaired read for its mate is what the discordant writer does, and it throws.
pub const UNPAIRED_MATE_MESSAGE: &str = "Cannot get mate information for an unpaired read";

/// True when the discordant writer would ask this read for a mate it does not have.
///
/// The outer test lets an unpaired read through (its `isPaired()` is false), and so does
/// `!isProperlyPaired()`, false too on an unpaired read. It then reaches `getMateContig()`, whose
/// `mateIsUnmapped()` refuses it with [`UNPAIRED_MATE_MESSAGE`].
pub fn crashes_on_an_unpaired_read(read: &Read) -> bool {
    passes_default_filters(read) && contributes_to_pair_evidence(read) && !read.paired
}

/// One candidate site-depth locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Site {
    /// The VCF record's contig.
    pub contig: String,
    /// Its one-based position.
    pub position: i32,
    /// The reference allele's bases.
    pub reference: String,
    /// The alternate alleles' bases, in record order.
    pub alternates: Vec<String>,
}

/// The one test `BAFSiteIterator` makes of a record's alleles.
impl Site {
    /// `isSNP`, which here also requires the site to be biallelic.
    ///
    /// Lengths alone decide it, as they do in htsjdk: a symbolic allele is always longer than one
    /// character, and `*`, one character and not symbolic, types as a SNP there too.
    pub fn is_biallelic_snp(&self) -> bool {
        // `isBiallelic()` is two alleles, the reference and one alternate.
        self.reference.len() == 1 && self.alternates.len() == 1 && self.alternates[0].len() == 1
    }
}

/// `BAFSiteIterator`: biallelic SNPs at NEW loci only, so a repeated position, a triallelic site
/// and an indel are all walked past.
pub fn baf_sites(sites: &[Site]) -> Vec<Site> {
    let mut out: Vec<Site> = Vec::new();
    for site in sites {
        if !site.is_biallelic_snp() {
            continue;
        }
        // `last` is the last site RETURNED, as in the reference: a skipped record never moves
        // it. A site behind it on the same contig is skipped as a repeat would be.
        let new_locus = match out.last() {
            None => true,
            Some(last) => last.contig != site.contig || last.position < site.position,
        };
        if new_locus {
            out.push(site.clone());
        }
    }
    out
}

/// `MIN_SITE_DEPTH_MAPQ`, `MIN_SITE_DEPTH_BASEQ` and `MIN_DEPTH_EVIDENCE_MAPQ`, whose three
/// different defaults are what let one read be counted for depth and not for site depth.
///
/// `public int minMapQ = 30;`
pub const DEFAULT_SITE_DEPTH_MIN_MAPQ: i32 = 30;
/// `public int minQ = 20;`
pub const DEFAULT_SITE_DEPTH_MIN_BASEQ: i32 = 20;
/// `public int minDepthEvidenceMapQ = 0;`
pub const DEFAULT_DEPTH_EVIDENCE_MIN_MAPQ: i32 = 0;

/// One site-depth record: the four base counts, in `A`, `C`, `G`, `T` order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteDepth {
    /// The site's contig.
    pub contig: String,
    /// Zero-based, as the codec writes it.
    pub position: i32,
    /// Reads carrying `A`, `C`, `G`, `T` at the site.
    pub counts: [i32; 4],
}

/// The column a base is counted in, either case; any other base counts nowhere.
///
/// `Nucleotide.decode(call).isStandard()` then `observe(call.ordinal())`: the enum's first four
/// values are `A`, `C`, `G`, `T`, and its decode table maps both cases.
fn base_index(base: u8) -> Option<usize> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// The site depths one BAM produces over the given loci.
///
/// The mapping-quality floor removes a whole READ; the base-quality floor removes a single BASE.
/// A locus no read covers is still written, with four zeros.
pub fn site_depths(
    reads: &[Read],
    sites: &[Site],
    min_mapping_quality: i32,
    min_base_quality: i32,
) -> Vec<SiteDepth> {
    let mut counter = SiteCounter::new(sites, min_mapping_quality, min_base_quality);
    for read in reads {
        counter.apply(read);
    }
    counter.finish()
}

/// [`site_depths`] a read at a time: each read adds to the sites inside its span, found through a
/// per-contig index, and the counts are written once every read was seen.
#[derive(Debug)]
pub struct SiteCounter {
    /// The `BAFSiteIterator`'s sites, in VCF order, which is the order they are written in.
    sites: Vec<Site>,
    /// One `A C G T` tally per site, `SiteDepth.observe`'s counters.
    counts: Vec<[i32; 4]>,
    /// Per contig, (position, index into `sites`) sorted by position: where a read's span lands.
    by_contig: std::collections::HashMap<String, Vec<(i32, usize)>>,
    /// `--site-depth-min-mapq`.
    min_mapping_quality: i32,
    /// `--site-depth-min-baseq`.
    min_base_quality: i32,
}

/// `SiteDepthCounter`, holding every site's tally until the end rather than a queue of them.
impl SiteCounter {
    /// The counter over the VCF's records, which [`baf_sites`] narrows to the sites the reference
    /// iterator returns.
    pub fn new(sites: &[Site], min_mapping_quality: i32, min_base_quality: i32) -> Self {
        let sites = baf_sites(sites);
        let mut by_contig: std::collections::HashMap<String, Vec<(i32, usize)>> =
            std::collections::HashMap::new();
        for (index, site) in sites.iter().enumerate() {
            by_contig
                .entry(site.contig.clone())
                .or_default()
                .push((site.position, index));
        }
        // Sorted so a read's sites are one binary search and a run. An unstable sort is safe:
        // each key carries its site's index, so no two are equal.
        for list in by_contig.values_mut() {
            list.sort_unstable();
        }
        SiteCounter {
            counts: vec![[0; 4]; sites.len()],
            sites,
            by_contig,
            min_mapping_quality,
            min_base_quality,
        }
    }

    /// `SiteDepthCounter.apply` and `walkReadMatches` for one read: its aligned bases at the
    /// sites it covers, each a vote for its base.
    pub fn apply(&mut self, read: &Read) {
        // `read.getMappingQuality() < minMapQ` drops the whole read; it is asked of every read,
        // outside the pair test, so a supplementary or secondary alignment counts here.
        if !passes_default_filters(read) || read.mapping_quality < self.min_mapping_quality {
            return;
        }
        // No site on the read's contig: nothing to count.
        let Some(list) = self.by_contig.get(&read.contig) else {
            return;
        };
        // One past the read's last reference base: `getEnd() + 1`, the cigar's reference length
        // added to the start.
        let end = read.start
            + read
                .cigar
                .iter()
                .filter(|(operator, _)| consumes_reference(*operator))
                .map(|(_, length)| *length)
                .sum::<i32>();
        // The sites from the read's start up to its end: those `compareLocus` finds inside the
        // read's span, and the only ones `walkReadMatches` can reach.
        let first = list.partition_point(|(position, _)| *position < read.start);
        for &(position, index) in list[first..].iter().take_while(|(p, _)| *p < end) {
            // Only the aligned matches are walked, so the offset is into the leading match.
            let Some(offset) = reference_offset(read, position) else {
                continue;
            };
            // The reference's comment: "don't count base calls that aren't really part of the
            // template".
            if read.is_inside_adaptor(position) {
                continue;
            }
            // `quals[callIdx] < minQ`: a low base drops that base alone. A missing quality would
            // read as 0, but the walker's `WellformedReadFilter` (as many qualities as bases)
            // keeps such a read from here, as from the reference.
            if read.base_qualities.get(offset).copied().unwrap_or(0) < self.min_base_quality {
                continue;
            }
            // A standard call votes for its base; `N` and the IUPAC codes vote for none.
            if let Some(base) = read.bases.get(offset).copied().and_then(base_index) {
                self.counts[index][base] += 1;
            }
        }
    }

    /// A locus no read covers is still written, with four zeros.
    ///
    /// `close` writes the queue and then every site left in the VCF; holding them all, this
    /// writes every site in VCF order, which is the same list.
    pub fn finish(self) -> Vec<SiteDepth> {
        self.sites
            .into_iter()
            .zip(self.counts)
            .map(|(site, counts)| SiteDepth {
                contig: site.contig,
                position: site.position - 1,
                counts,
            })
            .collect()
    }
}

/// Where a reference position falls in a read's bases, walking its cigar. `None` when the position
/// is outside the read or falls in a deletion.
///
/// `walkReadMatches`' cigar walk: `opStart` is `reference` here and `readIdx` is `query`.
pub fn reference_offset(read: &Read, position: i32) -> Option<usize> {
    let mut reference = read.start;
    let mut query = 0usize;
    for (operator, length) in &read.cigar {
        match operator {
            // `isAlignment()`: a site inside the element is at `readIdx + sitePos - opStart`.
            'M' | '=' | 'X' => {
                if position >= reference && position < reference + length {
                    return Some(query + (position - reference) as usize);
                }
                reference += length;
                query += *length as usize;
            }
            // A site under a deletion or a skip has no base: no element counts it.
            'D' | 'N' => {
                if position >= reference && position < reference + length {
                    return None;
                }
                reference += length;
            }
            // `consumesReadBases()` without the reference: the read index moves on alone.
            'I' | 'S' => query += *length as usize,
            // `H` and `P` consume neither.
            _ => {}
        }
    }
    None
}

/// One depth-evidence interval and the reads that started inside it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DepthEvidence {
    /// The interval's contig.
    pub contig: String,
    /// The interval file's own coordinates, written back unchanged.
    pub start: i32,
    /// The interval's end, as written in the interval file.
    pub end: i32,
    /// Reads whose start falls in the interval.
    pub count: i32,
}

/// The read counts one BAM produces over the given intervals.
///
/// A read is counted for the interval its START falls in, and an interval no read reaches is still
/// written with a count of zero.
pub fn depth_evidence(
    reads: &[Read],
    intervals: &[(String, i32, i32)],
    min_mapping_quality: i32,
) -> Vec<DepthEvidence> {
    let mut counter = DepthCounter::new(intervals, min_mapping_quality);
    for read in reads {
        counter.apply(read);
    }
    counter.finish()
}

/// [`depth_evidence`] a read at a time. Per contig the intervals are sorted by start beside the
/// running maximum of their ends, so the intervals holding a read's start are found by walking
/// back from the last one starting before it while that maximum still reaches it; every one of
/// them counts the read, overlapping or not.
///
/// The reference's `DepthEvidenceCollector` is not that. It holds one current interval, read in
/// file order: a read before it is ignored, a read inside it counts there and only there, and a
/// read past it writes it and moves on to the next interval in the file. For intervals sorted in
/// the dictionary's order that do not overlap the two count the same; a read in two overlapping
/// intervals counts once there and twice here, and an interval listed out of order can miss its
/// reads there.
#[derive(Debug)]
pub struct DepthCounter {
    /// The intervals in file order, BED's zero-based start and its end, as they are written.
    intervals: Vec<(String, i32, i32)>,
    /// One read count per interval, `getCounts()[0]` of each `DepthEvidence`.
    counts: Vec<i32>,
    /// Per contig: (start, end, running maximum end, interval index), sorted by start.
    by_contig: std::collections::HashMap<String, Vec<(i32, i32, i32, usize)>>,
    /// `--depth-evidence-min-mapq`, 0 by default, so by default every mapped read counts.
    min_mapping_quality: i32,
}

/// The counts kept for every interval at once, written by [`DepthCounter::finish`].
impl DepthCounter {
    /// The index over `intervals`: grouped by contig, sorted, and each entry's running maximum
    /// end filled in.
    pub fn new(intervals: &[(String, i32, i32)], min_mapping_quality: i32) -> Self {
        let mut by_contig: std::collections::HashMap<String, Vec<(i32, i32, i32, usize)>> =
            std::collections::HashMap::new();
        for (index, (contig, start, end)) in intervals.iter().enumerate() {
            by_contig
                .entry(contig.clone())
                .or_default()
                .push((*start, *end, *end, index));
        }
        for list in by_contig.values_mut() {
            // By start, then end; the index in the last place keeps equal intervals distinct.
            list.sort_unstable();
            // `reach` is the largest end among this entry and every one before it: once it falls
            // below a read's start, no earlier interval can hold that start either.
            let mut reach = i32::MIN;
            for entry in list.iter_mut() {
                reach = reach.max(entry.1);
                entry.2 = reach;
            }
        }
        DepthCounter {
            counts: vec![0; intervals.len()],
            intervals: intervals.to_vec(),
            by_contig,
            min_mapping_quality,
        }
    }

    /// One read, counted by its START alone: where it ends does not matter.
    pub fn apply(&mut self, read: &Read) {
        // `read.getMappingQuality() < minMapQ`, asked of every read the walker passes.
        if !passes_default_filters(read) || read.mapping_quality < self.min_mapping_quality {
            return;
        }
        // No interval on the read's contig: nothing to count.
        let Some(list) = self.by_contig.get(&read.contig) else {
            return;
        };
        // The BED start is exclusive of the first base, so the interval covers start + 1 through
        // end.
        let before = list.partition_point(|entry| entry.0 < read.start);
        // Back from the last interval whose zero-based start is below the read's start, that is
        // whose first base is at or before it.
        for &(_, end, reach, index) in list[..before].iter().rev() {
            // Nothing from here back reaches the read.
            if reach < read.start {
                break;
            }
            // This one does: the read starts inside it.
            if end >= read.start {
                self.counts[index] += 1;
            }
        }
    }

    /// An interval no read reaches is still written with a count of zero.
    ///
    /// The reference writes each interval as the reads pass it and, in `close`, the current one
    /// and every one left with a zero count: every interval, in file order, as here.
    pub fn finish(self) -> Vec<DepthEvidence> {
        self.intervals
            .into_iter()
            .zip(self.counts)
            .map(|((contig, start, end), count)| DepthEvidence {
                contig,
                start,
                end,
                count,
            })
            .collect()
    }
}

/// The message when no output file was asked for at all.
pub const NO_OUTPUT_MESSAGE: &str = "You must supply at least one output file: PE, SR, SD, or RD";

/// Each writer refuses a file name it could not read back, with its own wording and its own three
/// extensions.
///
/// `kind` is the file's two-letter suffix, `pe`, `sr`, `sd` or `rd`, as the extensions spell it.
pub fn bad_name_message(kind: &str, filename: &str) -> String {
    // The wording, and the extension list less its outer quotes, which the format adds.
    let (what, extensions) = match kind {
        "pe" => (
            "discordant pair evidence",
            ".pe.txt\", \".pe.txt.gz\", or \".pe.bci",
        ),
        "sr" => (
            "split read evidence",
            ".sr.txt\", \".sr.txt.gz\", or \".sr.bci",
        ),
        "sd" => (
            "site depth evidence",
            ".sd.txt\", \".sd.txt.gz\", or \".sd.bci",
        ),
        "rd" => ("depth evidence", ".rd.txt\", \".rd.txt.gz\", or \".rd.bci"),
        // The runner passes only the four kinds above.
        other => panic!("an unknown writer {other}"),
    };
    // The two spaces after the file name are the reference's, `".  The file "`.
    format!(
        "Attempting to write {what} to a file that can't be read as {what}: {filename}.  The \
         file name should end with \"{extensions}\"."
    )
}

/// How a writer lays out the file its name selects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Encoding {
    /// Tab-separated text, block compressed when the name says so: `FeatureOutputStream`
    /// compresses and indexes a name with a block-compressed extension.
    Text { block_compressed: bool },
    /// The binary container, `.bci`.
    Bci,
}

/// `FileExtensions.BLOCK_COMPRESSED`, which `IOUtil.hasBlockCompressedExtension` tests.
const BLOCK_COMPRESSED: [&str; 4] = [".gz", ".gzip", ".bgz", ".bgzf"];

/// Which of the `kind` writer's two codecs claims `filename`, or `None` where neither does and the
/// writer refuses it with [`bad_name_message`].
///
/// The writer asks the binary codec first: it lower-cases the name and tests `.<kind>.bci`. The
/// text codec lower-cases it, strips ONE block-compressed extension, and tests `.<kind>.txt`, so
/// `x.PE.TXT.BGZ` is block-compressed discordant pair evidence and `x.pe.bci.gz` is neither
/// codec's.
pub fn encoding(kind: &str, filename: &str) -> Option<Encoding> {
    // `path.toLowerCase()`, done once for both codecs.
    let lower = filename.to_lowercase();
    // The BCI codec's `canDecode`, which each of the four writers asks first.
    if lower.ends_with(&format!(".{kind}.bci")) {
        return Some(Encoding::Bci);
    }
    // `IOUtil.hasBlockCompressedExtension(toDecode)`.
    let block_compressed = BLOCK_COMPRESSED
        .iter()
        .any(|extension| lower.ends_with(extension));
    // `toDecode.substring(0, toDecode.lastIndexOf('.'))`: one extension off, the last.
    let stripped = if block_compressed {
        &lower[..lower.rfind('.').unwrap_or(lower.len())]
    } else {
        &lower[..]
    };
    // `toDecode.endsWith(FORMAT_SUFFIX)`; `then_some` gives the encoding on true, `None` on
    // false.
    stripped
        .ends_with(&format!(".{kind}.txt"))
        .then_some(Encoding::Text { block_compressed })
}

/// One evidence record as its two codecs see it: the text codec's line and tabix span, the BCI
/// codec's binary record. Starts and ends here are the feature's own one-based `getStart()` and
/// `getEnd()`; the text codecs print the start less one.
pub trait Evidence {
    /// The feature class's `getSimpleName()`, the BCI header's class name.
    const CLASS: &'static str;
    /// The text codec's `getTabixFormat()`.
    const TABIX: TabixFormat;
    /// `getContig()`, which both the tabix index and the BCI block index file the record under.
    fn contig(&self) -> &str;
    /// `getStart()`, one-based.
    fn start(&self) -> i32;
    /// `getEnd()`, one-based and closed: the start again for the three point records.
    fn end(&self) -> i32;
    /// The text codec's `encode`, without the newline.
    fn line(&self, sample: &str) -> String;
    /// The BCI codec's `encode`, given the dictionary index of each contig it names.
    fn bci(
        &self,
        out: &mut Vec<u8>,
        contig: &dyn Fn(&str) -> Result<i32, String>,
    ) -> Result<(), String>;
    /// The line the text codec's `makeSink` writes first, if any.
    fn header(_sample: &str) -> Option<String> {
        None
    }
}

/// `getTabixFormat()` of the pair, split-read and site-depth codecs: one position, column 2.
///
/// The arguments are the tabix header's fields: the zero-based flag, then the sequence, start and
/// end columns counted from 1, the comment character and the lines to skip.
const POINT_TABIX: TabixFormat = TabixFormat::new(ZERO_BASED, 1, 2, 2, b'#', 0);
/// `DepthEvidenceCodec.getTabixFormat()`: start and end, after a header line.
const DEPTH_TABIX: TabixFormat = TabixFormat::new(ZERO_BASED, 1, 2, 3, b'#', 1);

/// `DataOutputStream.writeInt`: the four bytes of `value`, most significant first.
fn int(out: &mut Vec<u8>, value: i32) {
    out.extend(value.to_be_bytes());
}

/// `DiscordantPairEvidenceCodec` and `DiscordantPairEvidenceBCICodec`.
impl Evidence for DiscordantPair {
    const CLASS: &'static str = "DiscordantPairEvidence";
    const TABIX: TabixFormat = POINT_TABIX;
    fn contig(&self) -> &str {
        &self.contig
    }
    // The feature is the read's own position; the mate's is data, not a span.
    fn start(&self) -> i32 {
        self.position + 1
    }
    fn end(&self) -> i32 {
        self.position + 1
    }
    // `encode`: contig, start - 1, strand, mate contig, mate start - 1, mate strand, sample;
    // the positions are already zero-based.
    fn line(&self, sample: &str) -> String {
        // `getStartStrand() ? STRAND_PLUS : STRAND_MINUS`.
        let strand = |plus| if plus { "+" } else { "-" };
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{sample}",
            self.contig,
            self.position,
            strand(self.strand),
            self.mate_contig,
            self.mate_position,
            strand(self.mate_strand)
        )
    }
    fn bci(
        &self,
        out: &mut Vec<u8>,
        contig: &dyn Fn(&str) -> Result<i32, String>,
    ) -> Result<(), String> {
        // `writer.getSampleIndex(sample)`: the one sample is index 0.
        int(out, 0);
        // `getContigIndex`, whose refusal of a contig the dictionary lacks is the `Err`.
        int(out, contig(&self.contig)?);
        int(out, self.position + 1);
        // `writeBoolean`: one byte, 1 for true.
        out.push(self.strand as u8);
        int(out, contig(&self.mate_contig)?);
        int(out, self.mate_position + 1);
        out.push(self.mate_strand as u8);
        Ok(())
    }
}

/// `SplitReadEvidenceCodec` and `SplitReadEvidenceBCICodec`.
impl Evidence for SplitRead {
    const CLASS: &'static str = "SplitReadEvidence";
    const TABIX: TabixFormat = POINT_TABIX;
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.position + 1
    }
    fn end(&self) -> i32 {
        self.position + 1
    }
    // `encode`: contig, start - 1, `right` or `left`, count, sample.
    fn line(&self, sample: &str) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{sample}",
            self.contig,
            self.position,
            self.side.name(),
            self.count
        )
    }
    fn bci(
        &self,
        out: &mut Vec<u8>,
        contig: &dyn Fn(&str) -> Result<i32, String>,
    ) -> Result<(), String> {
        // Sample index, contig index, one-based start, count, then the strand byte.
        int(out, 0);
        int(out, contig(&self.contig)?);
        int(out, self.position + 1);
        int(out, self.count);
        // `getStrand()` is true for "right".
        out.push((self.side == Side::Right) as u8);
        Ok(())
    }
}

/// `SiteDepthCodec` and `SiteDepthBCICodec`.
impl Evidence for SiteDepth {
    const CLASS: &'static str = "SiteDepth";
    const TABIX: TabixFormat = POINT_TABIX;
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.position + 1
    }
    fn end(&self) -> i32 {
        self.position + 1
    }
    // The SAMPLE sits between the position and the four counts.
    fn line(&self, sample: &str) -> String {
        let [a, c, g, t] = self.counts;
        format!(
            "{}\t{}\t{sample}\t{a}\t{c}\t{g}\t{t}",
            self.contig, self.position
        )
    }
    fn bci(
        &self,
        out: &mut Vec<u8>,
        contig: &dyn Fn(&str) -> Result<i32, String>,
    ) -> Result<(), String> {
        // Here the contig and start come first and the sample index third, the BCI codec's own
        // order for this record; then `getDepth(0)` to `getDepth(3)`.
        int(out, contig(&self.contig)?);
        int(out, self.position + 1);
        int(out, 0);
        for count in self.counts {
            int(out, count);
        }
        Ok(())
    }
}

/// `DepthEvidenceCodec` and `DepthEvidenceBCICodec`.
impl Evidence for DepthEvidence {
    const CLASS: &'static str = "DepthEvidence";
    const TABIX: TabixFormat = DEPTH_TABIX;
    fn contig(&self) -> &str {
        &self.contig
    }
    // The BED start is zero-based: the feature's first base is one past it.
    fn start(&self) -> i32 {
        self.start + 1
    }
    // The BED end is already the last base, one-based.
    fn end(&self) -> i32 {
        self.end
    }
    // `encode`: contig, start - 1, end, then one count per sample. The sample is in the header,
    // not on each line.
    fn line(&self, _sample: &str) -> String {
        format!(
            "{}\t{}\t{}\t{}",
            self.contig, self.start, self.end, self.count
        )
    }
    fn bci(
        &self,
        out: &mut Vec<u8>,
        contig: &dyn Fn(&str) -> Result<i32, String>,
    ) -> Result<(), String> {
        // Contig index, start, end, then `counts.length` (one sample) and the count.
        int(out, contig(&self.contig)?);
        int(out, self.start + 1);
        int(out, self.end);
        int(out, 1);
        int(out, self.count);
        Ok(())
    }
    /// The one evidence file of the four whose text has a header: a column line naming the sample.
    fn header(sample: &str) -> Option<String> {
        Some(format!("#Chr\tStart\tEnd\t{sample}"))
    }
}

/// Why an evidence writer stopped.
#[derive(Debug)]
pub enum SinkError {
    /// The block-compressed text's deflater or index.
    Block(BlockError),
    /// The BCI writer's `UserException`, e.g. a contig the dictionary lacks.
    User(String),
}

/// So `?` can pass a plain write's error up; every such error comes from the output stream.
impl From<std::io::Error> for SinkError {
    fn from(error: std::io::Error) -> Self {
        SinkError::Block(BlockError::Deflate(error))
    }
}

/// The three streams a writer's name can select.
enum SinkKind<W: Write> {
    /// Plain text, one `encode` line at a time.
    Text(W),
    /// `FeatureOutputStream` over a block-compressed name: BGZF text and a tabix index.
    BlockCompressed(BlockCompressedFeatures<W>),
    /// The BCI codec's `Writer`.
    Bci {
        /// The block-compressed interval stream.
        writer: IntervalStreamWriter<W>,
        /// `getContigIndex`'s table: each dictionary name to its index.
        contigs: HashMap<String, i32>,
        /// One record's bytes, reused from record to record.
        record: Vec<u8>,
    },
}

/// One of the four writers `onTraversalStart` builds, with the codec its name selected, fed one
/// record at a time. A `.bci` and a block-compressed name both write at `level`.
pub struct EvidenceSink<W: Write> {
    /// Which stream the name selected.
    kind: SinkKind<W>,
    /// The `--sample-name`, which every text line but a depth record's carries.
    sample: String,
}

impl<W: Write> EvidenceSink<W> {
    /// `makeSink` for `E`, over the tool's dictionary and the one sample.
    pub fn new<E: Evidence>(
        out: W,
        encoding: Encoding,
        sample: &str,
        dictionary: &[SequenceRecord],
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> std::io::Result<Self> {
        let kind = match encoding {
            // The text codec's `makeSink`, a `FeatureOutputStream` over an uncompressed name.
            Encoding::Text {
                block_compressed: false,
            } => {
                let mut out = out;
                // `writeHeader`, for the depth codec alone.
                if let Some(header) = E::header(sample) {
                    writeln!(out, "{header}")?;
                }
                SinkKind::Text(out)
            }
            Encoding::Text {
                block_compressed: true,
            } => {
                let mut out =
                    BlockCompressedFeatures::new(out, E::TABIX, dictionary, level, deflater);
                if let Some(header) = E::header(sample) {
                    out.write_header(&header)?;
                }
                SinkKind::BlockCompressed(out)
            }
            // `new SVFeaturesHeader(className, BCI_VERSION, dict, sampleNames)`, then the
            // `Writer`, which writes that header before any record.
            Encoding::Bci => {
                let samples = [sample.to_string()];
                let header = SvFeaturesHeader {
                    class_name: E::CLASS,
                    version: "1.0",
                    samples: &samples,
                    dictionary,
                };
                SinkKind::Bci {
                    writer: IntervalStreamWriter::new(out, &header, level, deflater)?,
                    contigs: dictionary
                        .iter()
                        .enumerate()
                        .map(|(index, sequence)| (sequence.name.clone(), index as i32))
                        .collect(),
                    record: Vec::new(),
                }
            }
        };
        Ok(Self {
            kind,
            sample: sample.to_string(),
        })
    }

    /// `FeatureSink.write` for one record, through whichever codec the name selected.
    pub fn write<E: Evidence>(&mut self, evidence: &E) -> Result<(), SinkError> {
        match &mut self.kind {
            // The line and a newline.
            SinkKind::Text(out) => writeln!(out, "{}", evidence.line(&self.sample))?,
            // The line, filed in the tabix index under the record's contig and span.
            SinkKind::BlockCompressed(out) => out
                .write(
                    evidence.contig(),
                    evidence.start(),
                    evidence.end(),
                    &evidence.line(&self.sample),
                )
                .map_err(SinkError::Block)?,
            SinkKind::Bci {
                writer,
                contigs,
                record,
            } => {
                // `getContigIndex`: a name the dictionary lacks is the `UserException` below.
                let index = |name: &str| {
                    contigs.get(name).copied().ok_or_else(|| {
                        format!(
                            "can't find contig name {name}.  Please check your dictionaries for \
                             completeness and consistency."
                        )
                    })
                };
                // The record's bytes first, so a refused contig writes nothing; then the stream
                // files them under the record's contig and span.
                record.clear();
                evidence.bci(record, &index).map_err(SinkError::User)?;
                writer.write(
                    index(evidence.contig()).map_err(SinkError::User)?,
                    evidence.start(),
                    evidence.end(),
                    record,
                )?;
            }
        }
        Ok(())
    }

    /// `close`: the stream, and the `.tbi` bytes of a block-compressed one.
    pub fn finish(
        self,
        index_level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> Result<(W, Option<Vec<u8>>), SinkError> {
        match self.kind {
            // Text has no index; flushing is all its close does.
            SinkKind::Text(mut out) => {
                out.flush()?;
                Ok((out, None))
            }
            // The BGZF stream closed and its `.tbi` built, at `index_level`.
            SinkKind::BlockCompressed(out) => {
                let (out, index) = out
                    .finish(index_level, deflater)
                    .map_err(SinkError::Block)?;
                Ok((out, Some(index)))
            }
            // The BCI stream carries its own index inside it; there is no side file.
            SinkKind::Bci { writer, .. } => Ok((writer.finish()?, None)),
        }
    }
}

/// The message when the interval file holds nothing.
pub fn empty_intervals_message(filename: &str) -> String {
    format!("{filename} contains no intervals.")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mapped, properly paired read with its mate at its own start: it passes every filter,
    /// and reports no discordant pair, so each test changes only what it is about.
    fn read(contig: &str, start: i32, cigar: &[(char, i32)]) -> Read {
        Read {
            name: format!("{contig}:{start}"),
            contig_index: 0,
            contig: contig.to_string(),
            start,
            mapping_quality: 60,
            cigar: cigar.to_vec(),
            paired: true,
            properly_paired: true,
            mate_unmapped: false,
            mate_contig_index: Some(0),
            mate_contig: Some(contig.to_string()),
            mate_start: Some(start),
            reverse_strand: false,
            mate_reverse_strand: false,
            supplementary: false,
            secondary: false,
            duplicate: false,
            unmapped: false,
            bases: vec![b'A'; 20],
            base_qualities: vec![30; 20],
            adaptor_boundary: None,
        }
    }

    #[test]
    fn a_read_counts_in_every_interval_holding_its_start() {
        // BED intervals: bases 1-100, 51-60 and 101-200. The read at 55 starts in the first two,
        // the read at 150 in the third. This pins the port's rule; the reference, with one
        // current interval, would count the read at 55 in the first interval only.
        let intervals = [
            ("c".to_string(), 0, 100),
            ("c".to_string(), 50, 60),
            ("c".to_string(), 100, 200),
        ];
        let reads = [read("c", 55, &[('M', 10)]), read("c", 150, &[('M', 10)])];
        let counts: Vec<i32> = depth_evidence(&reads, &intervals, 0)
            .iter()
            .map(|depth| depth.count)
            .collect();
        assert_eq!(counts, [1, 1, 1]);
    }

    #[test]
    fn split_positions_are_written_contig_by_contig_in_traversal_order() {
        // A left clip gives the start, 10, written as 9; a right clip gives the base past the
        // match, 30 + 15 = 45, written as 44. `chr10` after `chr2` is the traversal's order, not
        // the names': the contig change flushes `chr2` first.
        let reads = [
            read("chr2", 10, &[('S', 5), ('M', 15)]),
            read("chr2", 30, &[('M', 15), ('S', 5)]),
            read("chr10", 5, &[('S', 5), ('M', 15)]),
        ];
        let written: Vec<(String, i32)> = split_reads(&reads)
            .into_iter()
            .map(|split| (split.contig, split.position))
            .collect();
        assert_eq!(
            written,
            [
                ("chr2".to_string(), 9),
                ("chr2".to_string(), 44),
                ("chr10".to_string(), 4)
            ]
        );
    }

    #[test]
    fn a_base_inside_the_adaptor_is_not_a_site_depth() {
        // Two identical forward reads over the site at 15; the first has its adaptor boundary at
        // 14, so 15 is inside the adaptor and only the second read's `A` counts.
        let site = Site {
            contig: "c".to_string(),
            position: 15,
            reference: "A".to_string(),
            alternates: vec!["C".to_string()],
        };
        let mut inside = read("c", 10, &[('M', 20)]);
        inside.adaptor_boundary = Some(14);
        let outside = read("c", 10, &[('M', 20)]);
        let depths = site_depths(&[inside, outside], &[site], 0, 0);
        assert_eq!(depths[0].counts, [1, 0, 0, 0]);
    }

    #[test]
    fn each_evidence_encodes_one_based_records_for_the_bci_codec() {
        // A two-contig dictionary; any other name is refused as `getContigIndex` refuses it.
        let index = |name: &str| match name {
            "a" => Ok(0),
            "b" => Ok(1),
            other => Err(other.to_string()),
        };
        let mut out = Vec::new();
        let pair = DiscordantPair {
            contig: "a".into(),
            position: 9,
            strand: true,
            mate_contig: "b".into(),
            mate_position: 19,
            mate_strand: false,
        };
        pair.bci(&mut out, &index).unwrap();
        // Sample 0, contig 0, start 10, `+` as 1, mate contig 1, mate start 20, `-` as 0.
        assert_eq!(
            out,
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 0, 0, 0, 1, 0, 0, 0, 20, 0]
        );
        out.clear();
        let split = SplitRead {
            contig: "b".into(),
            position: 4,
            side: Side::Right,
            count: 3,
        };
        split.bci(&mut out, &index).unwrap();
        // Sample 0, contig 1, start 5, count 3, `right` as 1.
        assert_eq!(out, [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 0, 3, 1]);
        out.clear();
        let site = SiteDepth {
            contig: "a".into(),
            position: 0,
            counts: [1, 2, 3, 4],
        };
        site.bci(&mut out, &index).unwrap();
        let ints: Vec<i32> = out
            .chunks(4)
            .map(|word| i32::from_be_bytes(word.try_into().unwrap()))
            .collect();
        // Contig 0, start 1, sample 0, then the four counts.
        assert_eq!(ints, [0, 1, 0, 1, 2, 3, 4]);
        out.clear();
        let depth = DepthEvidence {
            contig: "b".into(),
            start: 100,
            end: 200,
            count: 7,
        };
        depth.bci(&mut out, &index).unwrap();
        let ints: Vec<i32> = out
            .chunks(4)
            .map(|word| i32::from_be_bytes(word.try_into().unwrap()))
            .collect();
        // Contig 1, the BED start made one-based, the end as it is, one sample, its count.
        assert_eq!(ints, [1, 101, 200, 1, 7]);
        assert_eq!((depth.start(), depth.end(), site.start()), (101, 200, 1));
        // A contig outside the dictionary is refused rather than written.
        assert!(SplitRead {
            contig: "z".into(),
            ..split
        }
        .bci(&mut out, &index)
        .is_err());
    }

    #[test]
    fn a_block_compressed_depth_sink_writes_its_header_unindexed() {
        // `writeHeader` puts the line into the BGZF text ahead of the record without indexing
        // it; the `.tbi` is still produced, for the record.
        let dictionary = [SequenceRecord::new("b", 1000)];
        let mut sink = EvidenceSink::new::<DepthEvidence>(
            Vec::new(),
            Encoding::Text {
                block_compressed: true,
            },
            "s",
            &dictionary,
            4,
            htsjdk_bgzf::Deflater::Jdk,
        )
        .unwrap();
        let depth = DepthEvidence {
            contig: "b".into(),
            start: 100,
            end: 200,
            count: 7,
        };
        sink.write(&depth).unwrap();
        let (data, index) = sink.finish(5, htsjdk_bgzf::Deflater::Jdk).unwrap();
        assert_eq!(
            htsjdk_bgzf::read::decompress_all(&data).unwrap(),
            b"#Chr\tStart\tEnd\ts\nb\t100\t200\t7\n"
        );
        assert!(index.is_some());
    }
}
