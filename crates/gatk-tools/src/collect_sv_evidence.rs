//! `CollectSVEvidence`: what one BAM contributes to structural-variant calling.
//!
//! One traversal writes four evidence files, and each has its own rule for which reads it looks at:
//! split-read positions, discordant pairs, per-site allele depths and per-interval read counts. The
//! four collectors here are fed one read at a time, in that order, and hand each record over as
//! soon as no later read can change it. What a run holds is one locus of pairs, the split positions
//! the last read can still reach, the sites under it and one interval, whatever the file's size.
//!
//! No collector filters: the tool's default filters are the walker's, and `--disable-read-filter`
//! turns them off, after which an unmapped read is refused by whichever collector asks it for a
//! contig first.
//!
//! What a damaged or unusual input gives was read off GATK 4.7.0.0 run on small files, which
//! `crates/gatk-cli/tests/evidence_files_against_gatk.rs` replays.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

use gatk_engine::java_format::format_decimals;
use gatk_engine::locus_iterator::is_base_inside_adaptor;
use gatk_engine::read::{is_paired, is_proper_pair, is_unmapped, mate_is_unmapped};
use gatk_engine::read_utils;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SequenceRecord;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::variant::VariantContext;

use crate::main_entry::Thrown;
use crate::remove_nearby_indels::{variant_type, VariantType};
use crate::site_depth_to_baf::nucleotide_ordinal;
use crate::sv_evidence_text::{Detail, Kind, Record};

/// `MIN_SITE_DEPTH_MAPQ`, `MIN_SITE_DEPTH_BASEQ` and `MIN_DEPTH_EVIDENCE_MAPQ`, whose three
/// different defaults are what let one read be counted for depth and not for site depth.
pub const DEFAULT_SITE_DEPTH_MIN_MAPQ: i32 = 30;
pub const DEFAULT_SITE_DEPTH_MIN_BASEQ: i32 = 20;
pub const DEFAULT_DEPTH_EVIDENCE_MIN_MAPQ: i32 = 0;

/// The message when no output file was asked for at all.
pub const NO_OUTPUT_MESSAGE: &str = "You must supply at least one output file: PE, SR, SD, or RD";

/// Asking an unpaired read for its mate is what the discordant writer does, and it throws.
pub const UNPAIRED_MATE_MESSAGE: &str = "Cannot get mate information for an unpaired read";

/// Each writer refuses a file name it could not read back, with its own wording and its own three
/// extensions.
pub fn bad_name_message(kind: Kind, filename: &str) -> String {
    let (what, extension) = match kind {
        Kind::Pair => ("discordant pair", "pe"),
        Kind::Split => ("split read", "sr"),
        Kind::Site => ("site depth", "sd"),
        Kind::Depth => ("depth", "rd"),
        Kind::Baf => unreachable!("the tool writes none"),
    };
    format!(
        "Attempting to write {what} evidence to a file that can't be read as {what} evidence: \
         {filename}.  The file name should end with \".{extension}.txt\", \".{extension}.txt.gz\", \
         or \".{extension}.bci\"."
    )
}

/// The message when the interval file holds nothing.
pub fn empty_intervals_message(filename: &str) -> String {
    format!("{filename} contains no intervals.")
}

/// What a collector hands a finished record to.
pub type Out<'a> = dyn FnMut(Record) -> Result<(), Thrown> + 'a;

fn illegal(message: impl Into<String>) -> Thrown {
    Thrown::non_user("java.lang.IllegalArgumentException", message)
}

/// The reads' contigs beside the tool's dictionary, which is what every place is compared by.
pub struct Contigs {
    /// Of each contig of the reads' header, its name and its index in the dictionary.
    reads: Vec<(String, i32)>,
    dictionary: HashMap<String, i32>,
}

impl Contigs {
    pub fn new(reads: &[SequenceRecord], dictionary: &[SequenceRecord]) -> Self {
        let dictionary: HashMap<String, i32> = (dictionary.iter().zip(0..))
            .map(|(record, index)| (record.name.clone(), index))
            .collect();
        let index = |name: &String| dictionary.get(name).copied().unwrap_or(-1);
        let reads = (reads.iter())
            .map(|record| (record.name.clone(), index(&record.name)))
            .collect();
        Contigs { reads, dictionary }
    }

    /// `SAMSequenceDictionary.getSequenceIndex`: -1 for a contig it lacks.
    fn index(&self, contig: &str) -> i32 {
        self.dictionary.get(contig).copied().unwrap_or(-1)
    }

    /// `GATKRead.getContig()`, `None` for its `null`, and that contig's index.
    fn of(&self, read: &BamRecord) -> (Option<&str>, i32) {
        if is_unmapped(read) {
            return (None, -1);
        }
        let (name, index) = self.named(read.reference_index);
        (Some(name), index)
    }

    fn named(&self, reference: i32) -> (&str, i32) {
        let (name, index) = &self.reads[reference as usize];
        (name, *index)
    }
}

/// The test `apply` makes before the split reads and the pairs, and the two depths do not: the
/// read's mate mapped, and the read itself no supplementary and no secondary alignment.
fn contributes_to_pair_evidence(read: &BamRecord) -> bool {
    !(is_paired(read) && mate_is_unmapped(read)) && read.flags & 0x900 == 0
}

/// `getSplitPosition` of a read `isSoftClipped` takes, which is one clipped at EXACTLY one end: the
/// position, and whether the clip is on its right.
///
/// The FIRST element being a match wins, whatever the last one is, and the position it gives is the
/// start plus every reference-consuming length: a deletion inside the alignment moves it out by its
/// own length. Only when the first is not a match is the last one asked.
pub fn split_position(read: &BamRecord) -> Result<Option<(i32, bool)>, Thrown> {
    let elements = &read.cigar.elements;
    let (Some(first), Some(last)) = (elements.first(), elements.last()) else {
        return Err(Thrown::non_user(
            "java.lang.NullPointerException",
            "Cannot invoke \"htsjdk.samtools.CigarElement.getOperator()\" because the return \
             value of \"htsjdk.samtools.Cigar.getFirstCigarElement()\" is null",
        ));
    };
    if (first.op == Op::S) == (last.op == Op::S) {
        return Ok(None);
    }
    let start = read_utils::start(read);
    Ok(if first.op == Op::M {
        Some((start + read.cigar.reference_length() as i32, true))
    } else {
        (last.op == Op::M).then_some((start, false))
    })
}

/// `countSplitRead`: how many reads were clipped at each position, and on which side.
///
/// A read starting at `s` can only add a position at `s` or past it, so what lies before `s` is
/// final; a new contig ends all of them.
pub struct Splits {
    sample: String,
    contig: Option<String>,
    pending: BTreeMap<(i32, bool), i32>,
}

impl Splits {
    pub fn new(sample: &str) -> Self {
        Splits {
            sample: sample.to_string(),
            contig: None,
            pending: BTreeMap::new(),
        }
    }

    pub fn apply(
        &mut self,
        read: &BamRecord,
        contigs: &Contigs,
        out: &mut Out,
    ) -> Result<(), Thrown> {
        if !contributes_to_pair_evidence(read) {
            return Ok(());
        }
        let Some(split) = split_position(read)? else {
            return Ok(());
        };
        let (contig, _) = contigs.of(read);
        if self.contig.as_deref() == contig && contig.is_some() {
            self.flush(read_utils::start(read) - 1, out)?;
        } else {
            // What an unmapped read left is not on a contig yet, and goes to the next one.
            if self.contig.is_some() {
                self.finish(out)?;
            }
            self.contig = contig.map(str::to_string);
        }
        *self.pending.entry(split).or_default() += 1;
        Ok(())
    }

    /// Writes every position left.
    pub fn finish(&mut self, out: &mut Out) -> Result<(), Thrown> {
        self.flush(i32::MAX, out)
    }

    fn flush(&mut self, before: i32, out: &mut Out) -> Result<(), Thrown> {
        while let Some(entry) = self.pending.first_entry() {
            if entry.key().0 >= before {
                break;
            }
            let ((start, right), count) = entry.remove_entry();
            let contig =
                (self.contig.clone()).ok_or_else(|| illegal("Null object is not allowed here."))?;
            out(Record {
                contig,
                start,
                end: start,
                sample: self.sample.clone(),
                detail: Detail::Split { right, count },
            })?;
        }
        Ok(())
    }
}

/// A pair as `DiscordantReadComparator` orders it, and the reads' header's indices of its contigs.
struct Pair {
    /// Contig, start, reverse strand, then the mate's three; `false` sorts first.
    order: (i32, i32, bool, i32, i32, bool),
    /// `None` for an unmapped read.
    contig: Option<i32>,
    mate: i32,
}

/// `reportDiscordantReadPair`: the pairs that start at one locus, written in order when a read
/// starts elsewhere, whatever its contig.
pub struct Pairs {
    sample: String,
    start: i32,
    seen: HashSet<String>,
    held: Vec<Pair>,
}

impl Pairs {
    pub fn new(sample: &str) -> Self {
        Pairs {
            sample: sample.to_string(),
            start: -1,
            seen: HashSet::new(),
            held: Vec::new(),
        }
    }

    /// `getReportableDiscordantReadPair`: a pair is written ONCE, by whichever of its two reads has
    /// the smaller contig index, or the smaller start, and at an EQUAL start by the first of the two
    /// SEEN. That last case goes by NAME, so two different pairs at one position are two records.
    pub fn apply(
        &mut self,
        read: &BamRecord,
        contigs: &Contigs,
        out: &mut Out,
    ) -> Result<(), Thrown> {
        // An UNPAIRED read is not properly paired either, and is then asked for its mate.
        if !contributes_to_pair_evidence(read) || is_proper_pair(read) {
            return Ok(());
        }
        let start = read_utils::start(read);
        if start != self.start {
            self.finish(contigs, out)?;
            self.start = start;
            self.seen.clear();
        }
        if !is_paired(read) {
            return Err(Thrown::non_user(
                "java.lang.IllegalStateException",
                UNPAIRED_MATE_MESSAGE,
            ));
        }
        let (contig, index) = contigs.of(read);
        let (_, mate_index) = contigs.named(read.mate_reference_index);
        let mate_start = read.mate_alignment_start;
        let reported = match (index, start).cmp(&(mate_index, mate_start)) {
            Ordering::Less => true,
            Ordering::Greater => false,
            Ordering::Equal => {
                !self.seen.remove(&read.read_name) && self.seen.insert(read.read_name.clone())
            }
        };
        if reported {
            let (reverse, mate_reverse) = (read.flags & 0x10 != 0, read.flags & 0x20 != 0);
            self.held.push(Pair {
                order: (index, start, reverse, mate_index, mate_start, mate_reverse),
                contig: contig.map(|_| read.reference_index),
                mate: read.mate_reference_index,
            });
        }
        Ok(())
    }

    /// Writes the locus it is on.
    pub fn finish(&mut self, contigs: &Contigs, out: &mut Out) -> Result<(), Thrown> {
        self.held.sort_by_key(|pair| pair.order);
        for pair in self.held.drain(..) {
            let Some(contig) = pair.contig else {
                return Err(illegal("Null object is not allowed here."));
            };
            let (_, start, reverse, _, mate_start, mate_reverse) = pair.order;
            out(Record {
                contig: contigs.named(contig).0.to_string(),
                start,
                end: start,
                sample: self.sample.clone(),
                detail: Detail::Pair {
                    strand: !reverse,
                    mate_contig: contigs.named(pair.mate).0.to_string(),
                    mate_start,
                    mate_strand: !mate_reverse,
                },
            })?;
        }
        Ok(())
    }
}

/// `BAFSiteIterator`: biallelic SNPs at NEW loci only, so a repeated position, a triallelic site
/// and an indel are all walked past.
pub struct BafSites<I> {
    records: I,
    last: Option<(String, i64)>,
}

impl<I> BafSites<I> {
    pub fn new(records: I) -> Self {
        BafSites {
            records,
            last: None,
        }
    }
}

impl<I: Iterator<Item = Result<VariantContext, Thrown>>> Iterator for BafSites<I> {
    type Item = Result<VariantContext, Thrown>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let site = match self.records.next()? {
                Ok(site) => site,
                refused => return Some(refused),
            };
            let new = (self.last.as_ref())
                .is_none_or(|(contig, start)| *contig != site.contig || *start < site.start);
            if new && site.alleles.len() == 2 && variant_type(&site) == VariantType::Snp {
                self.last = Some((site.contig.clone(), site.start));
                return Some(Ok(site));
            }
        }
    }
}

/// `SiteDepthCounter`: the bases read at each site, the sites taken from their file as the reads
/// reach them. A site no read covers is written too, with four zeros.
///
/// The mapping-quality floor removes a whole READ; the base-quality floor removes a single BASE.
pub struct Sites<I> {
    sample: String,
    sites: BafSites<I>,
    /// The sites from the last read's start to one past its end, each with its contig's index.
    queue: VecDeque<(i32, Record)>,
    min_mapping_quality: i32,
    min_base_quality: i32,
}

/// `LocusComparator.compareLocus`: a site before, inside or after `from..=to` of a contig.
fn compare(site: &(i32, Record), contig: i32, from: i32, to: i32) -> Ordering {
    let start = site.1.start;
    site.0.cmp(&contig).then(if start < from {
        Ordering::Less
    } else if start > to {
        Ordering::Greater
    } else {
        Ordering::Equal
    })
}

/// `new SimpleInterval(contig, start, end)`, for what it refuses.
fn check_interval(contig: Option<&str>, start: i32, end: i32) -> Result<(), Thrown> {
    if contig.is_some() && start > 0 && end >= start {
        return Ok(());
    }
    let contig = contig.unwrap_or("null");
    Err(illegal(format!(
        "Invalid interval. Contig:{contig} start:{start} end:{end}"
    )))
}

impl<I: Iterator<Item = Result<VariantContext, Thrown>>> Sites<I> {
    pub fn new(
        sample: &str,
        sites: I,
        contigs: &Contigs,
        min_mapping_quality: i32,
        min_base_quality: i32,
    ) -> Result<Self, Thrown> {
        let mut counter = Sites {
            sample: sample.to_string(),
            sites: BafSites::new(sites),
            queue: VecDeque::new(),
            min_mapping_quality,
            min_base_quality,
        };
        counter.read_next(contigs)?;
        Ok(counter)
    }

    /// `readNextLocus`: whether there was one.
    fn read_next(&mut self, contigs: &Contigs) -> Result<bool, Thrown> {
        let Some(site) = self.sites.next().transpose()? else {
            return Ok(false);
        };
        let index = contigs.index(&site.contig);
        let start = site.start as i32;
        let record = Record {
            contig: site.contig,
            start,
            end: start,
            sample: self.sample.clone(),
            detail: Detail::Site([0; 4]),
        };
        if let Some(message) = record.unconstructible() {
            return Err(illegal(message));
        }
        self.queue.push_back((index, record));
        Ok(true)
    }

    pub fn apply(
        &mut self,
        read: &BamRecord,
        contigs: &Contigs,
        out: &mut Out,
    ) -> Result<(), Thrown> {
        if i32::from(read.mapping_quality) < self.min_mapping_quality || self.queue.is_empty() {
            return Ok(());
        }
        let (contig, index) = contigs.of(read);
        let (start, end) = (read_utils::start(read), read_utils::end(read));
        check_interval(contig, start, end)?;
        while let Some(site) = self.queue.front() {
            if compare(site, index, start, end) != Ordering::Less {
                break;
            }
            out(self.queue.pop_front().expect("the front").1)?;
            if self.queue.is_empty() && !self.read_next(contigs)? {
                return Ok(());
            }
        }
        // One site past the read, if there is one.
        while self
            .queue
            .back()
            .is_some_and(|site| compare(site, index, start, end) != Ordering::Greater)
            && self.read_next(contigs)?
        {}
        self.count(read, contig, index)
    }

    /// `walkReadMatches`.
    fn count(&mut self, read: &BamRecord, contig: Option<&str>, index: i32) -> Result<(), Thrown> {
        let mut reference = read.alignment_start;
        let mut query = 0;
        for element in &read.cigar.elements {
            let length = element.length as i32;
            if matches!(element.op, Op::M | Op::Eq | Op::X) {
                let end = reference + length - 1;
                check_interval(contig, reference, end)?;
                for site in &mut self.queue {
                    match compare(site, index, reference, end) {
                        Ordering::Less => continue,
                        Ordering::Greater => break,
                        Ordering::Equal => {}
                    }
                    let record = &mut site.1;
                    if is_base_inside_adaptor(read, record.start) {
                        continue;
                    }
                    let call = (query + record.start - reference) as usize;
                    let missing = |held: &[u8]| {
                        let held = held.len();
                        let message = format!("Index {call} out of bounds for length {held}");
                        Thrown::non_user("java.lang.ArrayIndexOutOfBoundsException", message)
                    };
                    let (bases, qualities) = (&read.read_bases, &read.base_qualities);
                    let quality = qualities.get(call).ok_or_else(|| missing(qualities))?;
                    if i32::from(*quality as i8) < self.min_base_quality {
                        continue;
                    }
                    let base = bases.get(call).ok_or_else(|| missing(bases))?;
                    let Detail::Site(counts) = &mut record.detail else {
                        unreachable!("a site");
                    };
                    // Above three for a base that is none of the four.
                    if let Some(count) = counts.get_mut(nucleotide_ordinal(*base)) {
                        *count += 1;
                    }
                }
            }
            if element.op.consumes_read_bases() {
                query += length;
            }
            if element.op.consumes_reference_bases() {
                reference += length;
            }
        }
        Ok(())
    }

    /// Writes the sites left, those still in the file with no count.
    pub fn finish(&mut self, contigs: &Contigs, out: &mut Out) -> Result<(), Thrown> {
        loop {
            for (_, site) in self.queue.drain(..) {
                out(site)?;
            }
            if !self.read_next(contigs)? {
                return Ok(());
            }
        }
    }
}

/// `DepthEvidenceCollector`: how many reads start in each interval.
///
/// ONE interval is counted at a time and left for good once a read starts past it. Intervals that
/// overlap or go backwards therefore do not get every read that starts in them: that read is
/// counted by the interval it finds, and only by that one.
pub struct Depths<I> {
    sample: String,
    intervals: I,
    /// With its contig's index; `None` once the last one was left.
    current: Option<(i32, Record)>,
    min_mapping_quality: i32,
    /// `CountCounter`: how many of the intervals written have each count.
    written: BTreeMap<i32, i64>,
    /// How many intervals were counted, and their lengths. The tool leaves out the ones no read
    /// came as far as, which it only writes.
    reached: i64,
    length: i64,
}

fn counts_of(record: &mut Record) -> &mut i32 {
    match &mut record.detail {
        Detail::Depth(counts) => &mut counts[0],
        _ => unreachable!("depth evidence"),
    }
}

impl<I: Iterator<Item = Result<(String, i32, i32), Thrown>>> Depths<I> {
    /// `None` where there is no interval at all.
    pub fn new(
        intervals: I,
        contigs: &Contigs,
        min_mapping_quality: i32,
    ) -> Result<Option<Self>, Thrown> {
        let mut collector = Depths {
            sample: String::new(),
            intervals,
            current: None,
            min_mapping_quality,
            written: BTreeMap::new(),
            reached: 0,
            length: 0,
        };
        collector.advance(contigs)?;
        Ok(collector.current.is_some().then_some(collector))
    }

    fn next(&mut self) -> Result<Option<Record>, Thrown> {
        let next = self.intervals.next().transpose()?;
        Ok(next.map(|(contig, start, end)| Record {
            contig,
            start,
            end,
            sample: self.sample.clone(),
            detail: Detail::Depth(vec![0]),
        }))
    }

    fn advance(&mut self, contigs: &Contigs) -> Result<(), Thrown> {
        self.current = self.next()?.map(|next| (contigs.index(&next.contig), next));
        if let Some((_, interval)) = &self.current {
            self.reached += 1;
            self.length += i64::from(interval.end - interval.start + 1);
        }
        Ok(())
    }

    fn write(&mut self, mut record: Record, out: &mut Out) -> Result<(), Thrown> {
        let count = *counts_of(&mut record);
        out(record)?;
        *self.written.entry(count).or_default() += 1;
        Ok(())
    }

    pub fn apply(
        &mut self,
        read: &BamRecord,
        contigs: &Contigs,
        out: &mut Out,
    ) -> Result<(), Thrown> {
        if i32::from(read.mapping_quality) < self.min_mapping_quality {
            return Ok(());
        }
        let (_, contig) = contigs.of(read);
        let start = read_utils::start(read);
        while let Some((index, interval)) = &mut self.current {
            if (contig, start) < (*index, interval.start) {
                return Ok(());
            }
            if contig == *index && start <= interval.end {
                *counts_of(interval) += 1;
                return Ok(());
            }
            let (_, left) = self.current.take().expect("the interval");
            self.write(left, out)?;
            self.advance(contigs)?;
        }
        Ok(())
    }

    /// Writes the interval it is on and those left in the file, with no count.
    pub fn finish(&mut self, out: &mut Out) -> Result<(), Thrown> {
        let mut left = self.current.take().map(|(_, interval)| interval);
        while let Some(interval) = left {
            self.write(interval, out)?;
            left = self.next()?;
        }
        Ok(())
    }

    /// `reportSummaryStats`, the text of `--depth-summary-file`: the quartiles and the mean of the
    /// counts written, then the intervals reached and the bases in them.
    pub fn summary(&self, sample: &str) -> String {
        let intervals: i64 = self.written.values().sum();
        let total: i64 = (self.written.iter())
            .map(|(count, times)| i64::from(*count) * times)
            .sum();
        // The least count that a quarter, a half and three quarters of the intervals do not pass.
        let quartile = |quarter: i64| {
            let wanted = (quarter * intervals + 3) / 4;
            let mut seen = 0;
            let found = self.written.iter().find(|(_, times)| {
                seen += **times;
                seen >= wanted
            });
            found.map_or(0, |(count, _)| *count)
        };
        let mean = format_decimals(total as f64 / intervals as f64, 2);
        format!(
            "rd_q25\t{sample}\t{}\nrd_q50\t{sample}\t{}\nrd_q75\t{sample}\t{}\n\
             rd_mean\t{sample}\t{mean}\nrd_num_intervals\t{sample}\t{}\n\
             rd_intervals_size\t{sample}\t{}\n",
            quartile(1),
            quartile(2),
            quartile(3),
            self.reached,
            self.length
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::cigar::{Cigar, CigarElement};

    fn read(contig: i32, start: i32, cigar: &[(Op, u32)]) -> BamRecord {
        let elements = cigar
            .iter()
            .map(|&(op, length)| CigarElement { op, length });
        BamRecord {
            read_name: format!("{contig}:{start}"),
            flags: 0x3,
            reference_index: contig,
            alignment_start: start,
            mapping_quality: 60,
            cigar: Cigar::new(elements.collect()),
            mate_reference_index: contig,
            mate_alignment_start: start,
            read_bases: vec![b'A'; 20],
            base_qualities: vec![30; 20],
            ..BamRecord::default()
        }
    }

    fn contigs(names: &[&str]) -> Contigs {
        let sequences: Vec<SequenceRecord> = (names.iter())
            .map(|name| SequenceRecord::new(name, 1000))
            .collect();
        Contigs::new(&sequences, &sequences)
    }

    fn depths(reads: &[BamRecord], intervals: &[(i32, i32)]) -> (Vec<i32>, String) {
        let contigs = contigs(&["c"]);
        let intervals = (intervals.iter()).map(|&(start, end)| Ok(("c".to_string(), start, end)));
        let mut depths = Depths::new(intervals, &contigs, 0).unwrap().unwrap();
        let mut counts = Vec::new();
        let mut out = |mut record: Record| {
            counts.push(*counts_of(&mut record));
            Ok(())
        };
        for read in reads {
            depths.apply(read, &contigs, &mut out).unwrap();
        }
        depths.finish(&mut out).unwrap();
        (counts, depths.summary("s"))
    }

    /// GATK 4.7.0.0 has one current interval: a read past it moves on to the next, and never looks
    /// back at one that holds it too. An earlier version of this test had every interval that holds
    /// a read count it, which was the port's own behaviour.
    #[test]
    fn a_read_counts_in_the_first_interval_it_finds() {
        let at = |start| read(0, start, &[(Op::M, 10)]);
        let (counts, summary) = depths(&[at(55), at(150)], &[(1, 100), (51, 60), (101, 200)]);
        assert_eq!(counts, [1, 0, 1]);
        assert_eq!(
            summary,
            "rd_q25\ts\t0\nrd_q50\ts\t1\nrd_q75\ts\t1\nrd_mean\ts\t0.67\n\
             rd_num_intervals\ts\t3\nrd_intervals_size\ts\t210\n"
        );
        // Two intervals no read came as far as: written, and not among those reached.
        let (counts, summary) = depths(&[at(5)], &[(1, 10), (11, 20), (21, 30)]);
        assert_eq!(counts, [1, 0, 0]);
        assert!(summary.ends_with("rd_num_intervals\ts\t1\nrd_intervals_size\ts\t10\n"));
    }

    #[test]
    fn split_positions_are_written_contig_by_contig_in_traversal_order() {
        let contigs = contigs(&["chr2", "chr10"]);
        let mut splits = Splits::new("s");
        let mut written = Vec::new();
        let mut out = |record: Record| {
            written.push((record.contig, record.start));
            Ok(())
        };
        for read in [
            read(0, 10, &[(Op::S, 5), (Op::M, 15)]),
            read(0, 30, &[(Op::M, 15), (Op::S, 5)]),
            read(1, 5, &[(Op::S, 5), (Op::M, 15)]),
        ] {
            splits.apply(&read, &contigs, &mut out).unwrap();
        }
        splits.finish(&mut out).unwrap();
        let expected = [("chr2", 10), ("chr2", 45), ("chr10", 5)];
        assert_eq!(
            written,
            expected.map(|(contig, start)| (contig.to_string(), start))
        );
    }

    #[test]
    fn a_base_inside_the_adaptor_is_not_a_site_depth() {
        let contigs = contigs(&["c"]);
        let vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   c\t15\t.\tA\tC\t.\t.\t.\n";
        let sites = htsjdk_vcf::reader::read_vcf(vcf).ok().unwrap().records;
        let sites = sites.into_iter().map(Ok);
        let mut sites = Sites::new("s", sites, &contigs, 0, 0).unwrap();
        let mut written = Vec::new();
        let mut out = |record: Record| {
            written.push(record.detail);
            Ok(())
        };
        // A fragment of five bases read from its start by both reads: base 15 is adaptor.
        let mut inside = read(0, 10, &[(Op::M, 20)]);
        inside.inferred_insert_size = 5;
        inside.flags |= 0x20;
        assert!(is_base_inside_adaptor(&inside, 15));
        for read in [inside, read(0, 10, &[(Op::M, 20)])] {
            sites.apply(&read, &contigs, &mut out).unwrap();
        }
        sites.finish(&contigs, &mut out).unwrap();
        assert_eq!(written, [Detail::Site([1, 0, 0, 0])]);
    }
}
