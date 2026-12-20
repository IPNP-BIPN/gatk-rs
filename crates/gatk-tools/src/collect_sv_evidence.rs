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
//! The reference is `org.broadinstitute.hellbender.tools.walkers.sv.CollectSVEvidence` (GATK
//! 4.7.0.0; `CollectSVEvidence.java` is unchanged since 4.6.2.0), with the encoders of
//! `DiscordantPairEvidenceCodec` and `SplitReadEvidenceCodec` for the zero-based positions.
//!
//! # Reading this file without reading Rust
//!
//! - `&[Read]` is a borrowed, read-only view of a list; the caller keeps ownership.
//! - `Option<T>` is "a value or nothing", Java's nullable reference with the check enforced;
//!   `let Some(x) = y else { .. };` unwraps it or takes the early exit.
//! - `match` must cover every case; `Some(('M', _))` matches a first cigar element whose operator
//!   is `M`, whatever its length.
//! - `(i32, Side)` is a tuple, two values returned together without a holder class.
//! - `.iter().filter(..).map(..).sum()` is a Java stream ending in `sum()`.
//! - `x.then_some(v)` is `x ? Optional.of(v) : Optional.empty()`.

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
    pub paired: bool,
    pub properly_paired: bool,
    pub mate_unmapped: bool,
    pub mate_contig_index: Option<usize>,
    pub mate_contig: Option<String>,
    pub mate_start: Option<i32>,
    pub reverse_strand: bool,
    pub mate_reverse_strand: bool,
    pub supplementary: bool,
    pub secondary: bool,
    pub duplicate: bool,
    pub unmapped: bool,
    /// The bases and their qualities, for the site-depth counter.
    pub bases: Vec<u8>,
    /// One quality per base.
    pub base_qualities: Vec<i32>,
    /// `ReadUtils.getAdaptorBoundary`, kept only where `isBaseInsideAdaptor` can be true: the
    /// boundary computes and the fragment length is at most `DEFAULT_ADAPTOR_SIZE`.
    pub adaptor_boundary: Option<i32>,
}

impl Read {
    /// `ReadUtils.isBaseInsideAdaptor`, which the site-depth walk asks of every site it reaches.
    pub fn is_inside_adaptor(&self, position: i32) -> bool {
        match self.adaptor_boundary {
            None => false,
            Some(boundary) if self.reverse_strand => position <= boundary,
            Some(boundary) => position >= boundary,
        }
    }
}

/// The two default read filters this tool adds on top of the walker's own:
/// `ReadFilterLibrary.MAPPED` and `ReadFilterLibrary.NOT_DUPLICATE`.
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

impl Side {
    /// The text the codec writes.
    pub fn name(self) -> &'static str {
        match self {
            Side::Left => "left",
            Side::Right => "right",
            Side::Middle => "middle",
        }
    }
}

/// `CigarOperator.consumesReferenceBases()`.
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
        Some(('M', _)) => {
            let match_length: i32 = read
                .cigar
                .iter()
                .filter(|(operator, _)| consumes_reference(*operator))
                .map(|(_, length)| *length)
                .sum();
            (read.start + match_length, Side::Right)
        }
        _ => match read.cigar.last() {
            Some(('M', _)) => (read.start, Side::Left),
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
    contig: Option<String>,
    pending: std::collections::BTreeMap<(i32, Side), i32>,
}

impl SplitCollector {
    pub fn apply(&mut self, read: &Read, emit: &mut dyn FnMut(SplitRead)) {
        if !passes_default_filters(read) || !contributes_to_pair_evidence(read) {
            return;
        }
        if !is_soft_clipped(read) {
            return;
        }
        let (position, side) = split_position(read);
        if side == Side::Middle {
            return;
        }
        if self.contig.as_deref() != Some(read.contig.as_str()) {
            self.finish(emit);
            self.contig = Some(read.contig.clone());
        } else {
            while let Some(entry) = self.pending.first_entry() {
                if entry.key().0 >= read.start {
                    break;
                }
                let ((position, side), count) = entry.remove_entry();
                emit(self.record(position, side, count));
            }
        }
        *self.pending.entry((position, side)).or_default() += 1;
    }

    /// Writes every pending position.
    pub fn finish(&mut self, emit: &mut dyn FnMut(SplitRead)) {
        for ((position, side), count) in std::mem::take(&mut self.pending) {
            emit(self.record(position, side, count));
        }
    }

    fn record(&self, position: i32, side: Side, count: i32) -> SplitRead {
        SplitRead {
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
/// Records are returned in traversal order, without the Java's per-start sort; see the module
/// note.
pub fn discordant_pairs(reads: &[Read]) -> Vec<DiscordantPair> {
    let mut collector = PairCollector::default();
    reads
        .iter()
        .filter_map(|read| collector.apply(read))
        .collect()
}

/// [`discordant_pairs`] a read at a time: the locus it is on and the names seen there.
#[derive(Debug)]
pub struct PairCollector {
    seen_at_locus: Vec<String>,
    current_position: i32,
}

impl Default for PairCollector {
    fn default() -> Self {
        PairCollector {
            seen_at_locus: Vec::new(),
            current_position: -1,
        }
    }
}

impl PairCollector {
    pub fn apply(&mut self, read: &Read) -> Option<DiscordantPair> {
        if !passes_default_filters(read) || !contributes_to_pair_evidence(read) {
            return None;
        }
        // An UNPAIRED read reports properly_paired as false, and the writer then asks it for a
        // mate it does not have: see `crashes_on_an_unpaired_read`.
        if read.properly_paired {
            return None;
        }
        if read.start != self.current_position {
            self.current_position = read.start;
            self.seen_at_locus.clear();
        }
        let mate_index = read.mate_contig_index?;
        let mate_start = read.mate_start.unwrap_or(0);
        let reportable = if read.contig_index < mate_index {
            true
        } else if read.contig_index == mate_index {
            if read.start < mate_start {
                true
            } else if read.start == mate_start {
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

impl Site {
    /// `isSNP`, which here also requires the site to be biallelic.
    pub fn is_biallelic_snp(&self) -> bool {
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
    sites: Vec<Site>,
    counts: Vec<[i32; 4]>,
    by_contig: std::collections::HashMap<String, Vec<(i32, usize)>>,
    min_mapping_quality: i32,
    min_base_quality: i32,
}

impl SiteCounter {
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

    pub fn apply(&mut self, read: &Read) {
        if !passes_default_filters(read) || read.mapping_quality < self.min_mapping_quality {
            return;
        }
        let Some(list) = self.by_contig.get(&read.contig) else {
            return;
        };
        let end = read.start
            + read
                .cigar
                .iter()
                .filter(|(operator, _)| consumes_reference(*operator))
                .map(|(_, length)| *length)
                .sum::<i32>();
        let first = list.partition_point(|(position, _)| *position < read.start);
        for &(position, index) in list[first..].iter().take_while(|(p, _)| *p < end) {
            // Only the aligned matches are walked, so the offset is into the leading match.
            let Some(offset) = reference_offset(read, position) else {
                continue;
            };
            if read.is_inside_adaptor(position) {
                continue;
            }
            if read.base_qualities.get(offset).copied().unwrap_or(0) < self.min_base_quality {
                continue;
            }
            if let Some(base) = read.bases.get(offset).copied().and_then(base_index) {
                self.counts[index][base] += 1;
            }
        }
    }

    /// A locus no read covers is still written, with four zeros.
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
pub fn reference_offset(read: &Read, position: i32) -> Option<usize> {
    let mut reference = read.start;
    let mut query = 0usize;
    for (operator, length) in &read.cigar {
        match operator {
            'M' | '=' | 'X' => {
                if position >= reference && position < reference + length {
                    return Some(query + (position - reference) as usize);
                }
                reference += length;
                query += *length as usize;
            }
            'D' | 'N' => {
                if position >= reference && position < reference + length {
                    return None;
                }
                reference += length;
            }
            'I' | 'S' => query += *length as usize,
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
#[derive(Debug)]
pub struct DepthCounter {
    intervals: Vec<(String, i32, i32)>,
    counts: Vec<i32>,
    /// Per contig: (start, end, running maximum end, interval index), sorted by start.
    by_contig: std::collections::HashMap<String, Vec<(i32, i32, i32, usize)>>,
    min_mapping_quality: i32,
}

impl DepthCounter {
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
            list.sort_unstable();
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

    pub fn apply(&mut self, read: &Read) {
        if !passes_default_filters(read) || read.mapping_quality < self.min_mapping_quality {
            return;
        }
        let Some(list) = self.by_contig.get(&read.contig) else {
            return;
        };
        // The BED start is exclusive of the first base, so the interval covers start + 1 through
        // end.
        let before = list.partition_point(|entry| entry.0 < read.start);
        for &(_, end, reach, index) in list[..before].iter().rev() {
            if reach < read.start {
                break;
            }
            if end >= read.start {
                self.counts[index] += 1;
            }
        }
    }

    /// An interval no read reaches is still written with a count of zero.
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
pub fn bad_name_message(kind: &str, filename: &str) -> String {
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
        other => panic!("an unknown writer {other}"),
    };
    format!(
        "Attempting to write {what} to a file that can't be read as {what}: {filename}.  The \
         file name should end with \"{extensions}\"."
    )
}

/// How a writer lays out the file its name selects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Encoding {
    /// Tab-separated text, block compressed when the name says so.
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
    let lower = filename.to_lowercase();
    if lower.ends_with(&format!(".{kind}.bci")) {
        return Some(Encoding::Bci);
    }
    let block_compressed = BLOCK_COMPRESSED
        .iter()
        .any(|extension| lower.ends_with(extension));
    let stripped = if block_compressed {
        &lower[..lower.rfind('.').unwrap_or(lower.len())]
    } else {
        &lower[..]
    };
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
    fn contig(&self) -> &str;
    fn start(&self) -> i32;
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
const POINT_TABIX: TabixFormat = TabixFormat::new(ZERO_BASED, 1, 2, 2, b'#', 0);
/// `DepthEvidenceCodec.getTabixFormat()`: start and end, after a header line.
const DEPTH_TABIX: TabixFormat = TabixFormat::new(ZERO_BASED, 1, 2, 3, b'#', 1);

fn int(out: &mut Vec<u8>, value: i32) {
    out.extend(value.to_be_bytes());
}

impl Evidence for DiscordantPair {
    const CLASS: &'static str = "DiscordantPairEvidence";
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
    fn line(&self, sample: &str) -> String {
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
        int(out, 0);
        int(out, contig(&self.contig)?);
        int(out, self.position + 1);
        out.push(self.strand as u8);
        int(out, contig(&self.mate_contig)?);
        int(out, self.mate_position + 1);
        out.push(self.mate_strand as u8);
        Ok(())
    }
}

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
        int(out, 0);
        int(out, contig(&self.contig)?);
        int(out, self.position + 1);
        int(out, self.count);
        // `getStrand()` is true for "right".
        out.push((self.side == Side::Right) as u8);
        Ok(())
    }
}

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
        int(out, contig(&self.contig)?);
        int(out, self.position + 1);
        int(out, 0);
        for count in self.counts {
            int(out, count);
        }
        Ok(())
    }
}

impl Evidence for DepthEvidence {
    const CLASS: &'static str = "DepthEvidence";
    const TABIX: TabixFormat = DEPTH_TABIX;
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.start + 1
    }
    fn end(&self) -> i32 {
        self.end
    }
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

impl From<std::io::Error> for SinkError {
    fn from(error: std::io::Error) -> Self {
        SinkError::Block(BlockError::Deflate(error))
    }
}

enum SinkKind<W: Write> {
    Text(W),
    BlockCompressed(BlockCompressedFeatures<W>),
    Bci {
        writer: IntervalStreamWriter<W>,
        contigs: HashMap<String, i32>,
        record: Vec<u8>,
    },
}

/// One of the four writers `onTraversalStart` builds, with the codec its name selected, fed one
/// record at a time. A `.bci` and a block-compressed name both write at `level`.
pub struct EvidenceSink<W: Write> {
    kind: SinkKind<W>,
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
            Encoding::Text {
                block_compressed: false,
            } => {
                let mut out = out;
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

    pub fn write<E: Evidence>(&mut self, evidence: &E) -> Result<(), SinkError> {
        match &mut self.kind {
            SinkKind::Text(out) => writeln!(out, "{}", evidence.line(&self.sample))?,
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
                let index = |name: &str| {
                    contigs.get(name).copied().ok_or_else(|| {
                        format!(
                            "can't find contig name {name}.  Please check your dictionaries for \
                             completeness and consistency."
                        )
                    })
                };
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
            SinkKind::Text(mut out) => {
                out.flush()?;
                Ok((out, None))
            }
            SinkKind::BlockCompressed(out) => {
                let (out, index) = out
                    .finish(index_level, deflater)
                    .map_err(SinkError::Block)?;
                Ok((out, Some(index)))
            }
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
        assert_eq!(ints, [1, 101, 200, 1, 7]);
        assert_eq!((depth.start(), depth.end(), site.start()), (101, 200, 1));
        assert!(SplitRead {
            contig: "z".into(),
            ..split
        }
        .bci(&mut out, &index)
        .is_err());
    }

    #[test]
    fn a_block_compressed_depth_sink_writes_its_header_unindexed() {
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
