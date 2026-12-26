//! `DepthOfCoverage`: how deep the reads lie over a reference.
//!
//! The tool writes a family of files rather than one, and which of them appear is decided by four
//! `omit` arguments rather than by the data. The partition is the SAMPLE unless `--partition-type`
//! says otherwise, so by default read groups collapse
//! into one column each.
//!
//! Reading the BAM and the intervals is not ported. Which bases are counted, how they are counted
//! and which files a set of arguments produces are.

use gatk_engine::interval::SimpleInterval;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

/// One read, reduced to what the counter reads off it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Read {
    pub name: String,
    /// The read group's SAMPLE, which is what the counter partitions by.
    pub sample: String,
    pub contig: String,
    pub start: i32,
    pub bases: Vec<u8>,
    pub base_qualities: Vec<i32>,
}

impl Read {
    /// The last reference position the read covers, for an all-`M` read. The runner counts off the
    /// engine's pileup instead, which reads the cigar.
    pub fn end(&self) -> i32 {
        self.start + self.bases.len() as i32 - 1
    }

    /// The base and its quality at one reference position, if the read covers it.
    pub fn at(&self, position: i32) -> Option<(u8, i32)> {
        if position < self.start || position > self.end() {
            return None;
        }
        let offset = (position - self.start) as usize;
        Some((self.bases[offset], self.base_qualities[offset]))
    }
}

/// `MIN_BASE_QUALITY` and `MAX_BASE_QUALITY`, and the byte range the argument itself enforces.
pub const DEFAULT_MIN_BASE_QUALITY: i32 = 0;
pub const DEFAULT_MAX_BASE_QUALITY: i32 = 127;
pub const BASE_QUALITY_MIN: i32 = 0;
pub const BASE_QUALITY_MAX: i32 = 127;

/// A base counts when its quality is within BOTH bounds: the ceiling is a filter no other coverage
/// tool has.
pub fn base_counts(quality: i32, minimum: i32, maximum: i32) -> bool {
    quality >= minimum && quality <= maximum
}

/// The columns `--print-base-counts` breaks a depth into, in the order it writes them:
/// `BaseUtils.BASES_EXTENDED`, whose `D` is written only under `--include-deletions`.
pub const BASE_COUNT_ORDER: &[u8] = b"ACGTND";

/// One locus of the per-base table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Locus {
    pub contig: String,
    pub position: i32,
    /// One entry per sample, in the order the samples are listed.
    pub depths: Vec<i32>,
    /// One `A: C: G: T: N: D:` breakdown per sample.
    pub base_counts: Vec<[i32; 6]>,
}

impl Locus {
    pub fn total_depth(&self) -> i32 {
        self.depths.iter().sum()
    }

    /// `Average_Depth_sample`, which divides by the number of SAMPLES rather than by the number
    /// that carried anything.
    pub fn average_depth(&self) -> f64 {
        if self.depths.is_empty() {
            return 0.0;
        }
        self.total_depth() as f64 / self.depths.len() as f64
    }
}

/// The per-locus table over an interval.
///
/// EVERY base of the interval is a row, including those no read reaches, so the table's length is
/// the interval's and not the reads'.
pub fn per_locus(
    reads: &[Read],
    samples: &[String],
    contig: &str,
    start: i32,
    end: i32,
    minimum_base_quality: i32,
    maximum_base_quality: i32,
) -> Vec<Locus> {
    (start..=end)
        .map(|position| {
            let mut depths = vec![0; samples.len()];
            let mut counts = vec![[0; 6]; samples.len()];
            for read in reads {
                if read.contig != contig {
                    continue;
                }
                let Some(index) = samples.iter().position(|sample| *sample == read.sample) else {
                    continue;
                };
                let Some((base, quality)) = read.at(position) else {
                    continue;
                };
                if !base_counts(quality, minimum_base_quality, maximum_base_quality) {
                    continue;
                }
                depths[index] += 1;
                counts[index][base_index(base)] += 1;
            }
            Locus {
                contig: contig.to_string(),
                position,
                depths,
                base_counts: counts,
            }
        })
        .collect()
}

/// Where `CoverageUtils.updateCounts` counts a read base: anything that is not one of the four
/// bases is counted as N.
fn base_index(base: u8) -> usize {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

/// `DoCOutputType.Partition`, in its declaration order, which is the order an `EnumSet` of them
/// iterates in and so the order of the partitions' columns.
pub const PARTITIONS: [&str; 8] = [
    "readgroup",
    "sample",
    "library",
    "platform",
    "center",
    "sample_by_platform",
    "sample_by_center",
    "sample_by_platform_by_center",
];

/// `CoverageUtils.getTypeID`: the column a read group counts into under one partition. A field
/// the group lacks is Java's `null`: the word, inside a concatenation, and `None` on its own.
pub fn type_id(
    partition: &str,
    id: &str,
    field: &dyn Fn(&str) -> Option<String>,
) -> Option<String> {
    let get = |key: &str| field(key).unwrap_or_else(|| "null".to_string());
    Some(match partition {
        "readgroup" => format!("{}_rg_{id}", get("SM")),
        "library" => return field("LB"),
        "platform" => return field("PL"),
        "center" => return field("CN"),
        "sample_by_platform" => format!("{}_pl_{}", get("SM"), get("PL")),
        "sample_by_center" => format!("{}_cn_{}", get("SM"), get("CN")),
        "sample_by_platform_by_center" => {
            format!("{}_pl_{}_cn_{}", get("SM"), get("PL"), get("CN"))
        }
        _ => return field("SM"),
    })
}

/// `makeGlobalIdentifierMap` for one partition: the distinct ids, sorted by `String::compareTo`.
///
/// A `null` id is first in its `HashSet`, so with any other id beside it the sort hands it to
/// `compareTo` as the argument and throws; alone it is never compared, and its column is named
/// `null`.
pub fn sorted_ids(mut ids: Vec<Option<String>>) -> Result<Vec<String>, &'static str> {
    ids.sort();
    ids.dedup();
    if ids.len() > 1 && ids[0].is_none() {
        return Err("Cannot read field \"value\" because \"anotherString\" is null");
    }
    Ok(ids
        .into_iter()
        .map(|id| id.unwrap_or_else(|| "null".to_string()))
        .collect())
}

/// One pileup element as the counter reads it: the columns its read group counts into, one per
/// partition, its base, quality and whether it is a deletion.
pub struct Element<'c> {
    pub columns: &'c [usize],
    pub base: u8,
    pub quality: i32,
    pub deletion: bool,
}

/// `CoverageUtils.getBaseCountsByPartition` over one locus's pileup, into `width` columns.
///
/// A deletion is in the pileup only under `--include-deletions`, and then it counts whatever its
/// quality, into `D` and into the depth.
pub fn count_pileup<'c>(
    contig: &str,
    position: i32,
    width: usize,
    elements: impl IntoIterator<Item = Element<'c>>,
    minimum_base_quality: i32,
    maximum_base_quality: i32,
) -> Locus {
    let mut depths = vec![0; width];
    let mut counts = vec![[0; 6]; width];
    for element in elements {
        if !element.deletion
            && !base_counts(element.quality, minimum_base_quality, maximum_base_quality)
        {
            continue;
        }
        let at = if element.deletion {
            5
        } else {
            base_index(element.base)
        };
        for column in element.columns {
            depths[*column] += 1;
            counts[*column][at] += 1;
        }
    }
    Locus {
        contig: contig.to_string(),
        position,
        depths,
        base_counts: counts,
    }
}

/// What [`count_pileup`] counts at each locus, added a read at a time instead of a pileup at a
/// time: a depth is a sum over the reads, so their order in the pileup does not reach it.
///
/// It holds the counts from the last position [`Window::forget_before`] named to the end of the
/// furthest read.
pub struct Window {
    start: i32,
    /// Per column, then per position from `start`; a column is as long as its reads reach.
    depths: Vec<Vec<i32>>,
    /// The same, broken down by base, under `--print-base-counts`.
    base_counts: Option<Vec<Vec<[i32; 6]>>>,
    /// `--min-base-quality` and `--max-base-quality`.
    qualities: std::ops::RangeInclusive<u8>,
    /// Whether a deletion is in the pileup, where it counts whatever the quality.
    deletions: bool,
}

/// The loci of a traversal's intervals, visited as the reads that could cover them go by.
pub struct Loci<'a> {
    intervals: &'a [SimpleInterval],
    /// Each interval's contig in the reads' header, `usize::MAX` for one it lacks.
    contigs: Vec<usize>,
    /// The next locus: its interval and position.
    pub next: (usize, i32),
}

impl<'a> Loci<'a> {
    /// `None` when the intervals are not in the order of the reads' header.
    pub fn new(intervals: &'a [SimpleInterval], header: &SamHeader) -> Option<Loci<'a>> {
        let index = |name: &str| header.sequences.iter().position(|s| s.name == name);
        let contigs: Vec<usize> = intervals
            .iter()
            .map(|interval| index(&interval.contig).unwrap_or(usize::MAX))
            .collect();
        let known = contigs.iter().filter(|contig| **contig != usize::MAX);
        known.is_sorted().then(|| Loci {
            intervals,
            contigs,
            next: (0, intervals.first().map_or(0, |interval| interval.start)),
        })
    }

    /// Visits the loci before the contig and start of the next read, each with its interval, its
    /// contig and its position. False when a read is to come and the next locus is on a contig the
    /// header lacks, which no read settles.
    pub fn before<E>(
        &mut self,
        read: (usize, i32),
        mut visit: impl FnMut(usize, usize, i32) -> Result<(), E>,
    ) -> Result<bool, E> {
        while let Some(interval) = self.intervals.get(self.next.0) {
            let contig = self.contigs[self.next.0];
            while self.next.1 <= interval.end {
                if (contig, self.next.1) >= read {
                    return Ok(contig != usize::MAX);
                }
                visit(self.next.0, contig, self.next.1)?;
                self.next.1 += 1;
            }
            self.next.0 += 1;
            let next = self.intervals.get(self.next.0);
            self.next.1 = next.map_or(0, |interval| interval.start);
        }
        Ok(true)
    }
}

/// Counts forgotten at once, so a read's start does not move every column down.
const WINDOW_SLACK: i32 = 1 << 12;

impl Window {
    pub fn new(
        width: usize,
        print_base_counts: bool,
        qualities: std::ops::RangeInclusive<u8>,
        deletions: bool,
    ) -> Window {
        Window {
            start: 1,
            depths: vec![Vec::new(); width],
            base_counts: print_base_counts.then(|| vec![Vec::new(); width]),
            qualities,
            deletions,
        }
    }

    /// Whether [`Window::add`] counts this read as the pileups would. Not when the locus iterator
    /// refuses it (a cigar whose alignment starts or ends with a deletion), nor when its bases,
    /// qualities and cigar disagree on its length.
    pub fn takes(read: &BamRecord) -> bool {
        let elements = &read.cigar.elements;
        let first = elements
            .iter()
            .find(|element| element.length > 0 && !matches!(element.op, Op::H | Op::P | Op::N));
        let length = read.cigar.read_length() as usize;
        first.is_some_and(|element| element.op != Op::D)
            && elements.last().is_some_and(|element| element.op != Op::D)
            && length == read.read_bases.len()
            && length == read.base_qualities.len()
            && read.alignment_start > 0
    }

    /// Counts a read [`Window::takes`] into `columns`. Reads come in coordinate order.
    pub fn add(&mut self, read: &BamRecord, columns: &[usize]) {
        let (from, last) = crate::locus_walker::outside_adaptor(read);
        let to = last.saturating_add(1);
        let (mut position, mut offset) = (read.alignment_start, 0usize);
        for element in &read.cigar.elements {
            let length = element.length as usize;
            let end = position + element.length as i32;
            let (start, stop) = (position.max(from), end.min(to));
            match element.op {
                Op::M | Op::Eq | Op::X => {
                    if start < stop {
                        let at = offset + (start - position) as usize;
                        let run = at..at + (stop - start) as usize;
                        self.count(
                            columns,
                            start,
                            &read.read_bases[run.clone()],
                            &read.base_qualities[run],
                        );
                    }
                    (position, offset) = (end, offset + length);
                }
                Op::I | Op::S => offset += length,
                Op::D => {
                    if self.deletions && start < stop {
                        self.count_same(columns, start, stop, 5);
                    }
                    position = end;
                }
                // `includeNs()` is on: a skipped base is an element of the last base before it,
                // and none when no base comes before.
                Op::N => {
                    if offset > 0
                        && start < stop
                        && self.qualities.contains(&read.base_qualities[offset - 1])
                    {
                        let base = base_index(read.read_bases[offset - 1]);
                        self.count_same(columns, start, stop, base);
                    }
                    position = end;
                }
                Op::H | Op::P => {}
            }
        }
    }

    fn count(&mut self, columns: &[usize], start: i32, bases: &[u8], qualities: &[u8]) {
        let from = (start - self.start) as usize;
        let (low, high) = (*self.qualities.start(), *self.qualities.end());
        for column in columns {
            let depths = reach(&mut self.depths[*column], from, bases.len());
            for (depth, quality) in depths.iter_mut().zip(qualities) {
                *depth += i32::from((*quality >= low) & (*quality <= high));
            }
            if let Some(counts) = &mut self.base_counts {
                let counts = reach(&mut counts[*column], from, bases.len());
                for ((count, base), quality) in counts.iter_mut().zip(bases).zip(qualities) {
                    if (low..=high).contains(quality) {
                        count[base_index(*base)] += 1;
                    }
                }
            }
        }
    }

    fn count_same(&mut self, columns: &[usize], start: i32, stop: i32, base: usize) {
        let (from, length) = ((start - self.start) as usize, (stop - start) as usize);
        for column in columns {
            for depth in reach(&mut self.depths[*column], from, length) {
                *depth += 1;
            }
            if let Some(counts) = &mut self.base_counts {
                for count in reach(&mut counts[*column], from, length) {
                    count[base] += 1;
                }
            }
        }
    }

    /// One column's count at `position`, which no read still to come covers.
    pub fn depth(&self, column: usize, position: i32) -> i32 {
        let at = (position - self.start) as usize;
        self.depths[column].get(at).copied().unwrap_or(0)
    }

    /// The counts at `position`, which no read still to come covers, written over `locus`.
    pub fn read(&self, position: i32, locus: &mut Locus) {
        let at = (position - self.start) as usize;
        locus.position = position;
        for (column, depth) in locus.depths.iter_mut().enumerate() {
            *depth = self.depth(column, position);
        }
        if let Some(counts) = &self.base_counts {
            for (count, column) in locus.base_counts.iter_mut().zip(counts) {
                *count = column.get(at).copied().unwrap_or_default();
            }
        }
    }

    /// Drops the counts before `position`: the start of the next read, or of the next locus.
    pub fn forget_before(&mut self, position: i32) {
        if position - self.start < WINDOW_SLACK {
            return;
        }
        let gone = (position - self.start) as usize;
        for column in &mut self.depths {
            column.drain(..gone.min(column.len()));
        }
        for column in self.base_counts.iter_mut().flatten() {
            column.drain(..gone.min(column.len()));
        }
        self.start = position;
    }

    /// Drops everything, for a new contig.
    pub fn clear(&mut self) {
        self.start = 1;
        self.depths.iter_mut().for_each(Vec::clear);
        self.base_counts.iter_mut().flatten().for_each(Vec::clear);
    }
}

/// `length` counts of a column from `from` on, which the column grows to hold.
fn reach<T: Copy + Default>(column: &mut Vec<T>, from: usize, length: usize) -> &mut [T] {
    if column.len() < from + length {
        column.resize(from + length, T::default());
    }
    &mut column[from..from + length]
}

/// The header of the per-locus table over partitions, each with its sorted identifiers.
pub fn per_locus_header_for(
    partitions: &[(&str, Vec<String>)],
    print_base_counts: bool,
    separator: char,
) -> String {
    let mut out = format!("Locus{separator}Total_Depth");
    for (partition, _) in partitions {
        out.push_str(&format!("{separator}Average_Depth_{partition}"));
    }
    for (_, ids) in partitions {
        for id in ids {
            out.push_str(&format!("{separator}Depth_for_{id}"));
            if print_base_counts {
                out.push_str(&format!("{separator}{id}_base_counts"));
            }
        }
    }
    out
}

/// The header of the per-locus table, whose sample columns depend on `--print-base-counts`.
pub fn per_locus_header(samples: &[String], print_base_counts: bool) -> String {
    let mut out = String::from("Locus,Total_Depth,Average_Depth_sample");
    for sample in samples {
        out.push_str(&format!(",Depth_for_{sample}"));
        if print_base_counts {
            out.push_str(&format!(",{sample}_base_counts"));
        }
    }
    out
}

/// One row of the per-locus table, rendered as the writer renders it.
pub fn per_locus_row(locus: &Locus, print_base_counts: bool) -> String {
    let mut out = String::new();
    write_per_locus_row(
        &mut out,
        locus,
        &[locus.depths.len()],
        print_base_counts,
        false,
        ',',
    );
    out
}

/// `writePerLocusDepthSummary` over partitions of these widths, whose columns `locus` holds one
/// after the other. The total is the first partition's, and every partition's average divides it.
pub fn write_per_locus_row(
    out: &mut String,
    locus: &Locus,
    widths: &[usize],
    print_base_counts: bool,
    deletions: bool,
    separator: char,
) {
    use std::fmt::Write;
    let total: i32 = locus.depths[..widths.first().copied().unwrap_or(0)]
        .iter()
        .sum();
    // Writing to a `String` cannot fail.
    let _ = write!(out, "{}:{}{separator}{total}", locus.contig, locus.position);
    for width in widths {
        out.push(separator);
        // `DOUBLE_FORMAT_2PLACES`.
        if *width == 0 {
            out.push_str("0.00");
        } else if total % *width as i32 == 0 {
            let _ = write!(out, "{}.00", total / *width as i32);
        } else {
            out.push_str(&decimal(f64::from(total) / *width as f64, 2));
        }
    }
    for (index, depth) in locus.depths.iter().enumerate() {
        let _ = write!(out, "{separator}{depth}");
        if print_base_counts {
            out.push(separator);
            // `getBaseCountsString`: a space after every pair but the sixth, so without the `D`
            // the field ends with one.
            let shown = if deletions { 6 } else { 5 };
            for (at, base) in BASE_COUNT_ORDER.iter().enumerate().take(shown) {
                let space = if at < 5 { " " } else { "" };
                let _ = write!(
                    out,
                    "{}:{}{space}",
                    *base as char, locus.base_counts[index][at]
                );
            }
        }
    }
}

/// The four `omit` arguments, each of which removes its own files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Omissions {
    pub locus_table: bool,
    pub depth_output_at_each_base: bool,
    pub per_sample_statistics: bool,
    pub interval_statistics: bool,
}

/// The suffixes a run writes, sorted the way the dump sorts them.
///
/// Which files appear is a function of the ARGUMENTS alone: no omission depends on whether the
/// data would have filled the file.
pub fn written_suffixes(omissions: &Omissions) -> Vec<&'static str> {
    let mut out: Vec<&'static str> = Vec::new();
    if !omissions.depth_output_at_each_base {
        // The base file itself, whose suffix is empty.
        out.push("");
    }
    if !omissions.locus_table {
        out.push(".sample_cumulative_coverage_counts");
        out.push(".sample_cumulative_coverage_proportions");
    }
    if !omissions.interval_statistics {
        out.push(".sample_interval_statistics");
        out.push(".sample_interval_summary");
    }
    if !omissions.per_sample_statistics {
        out.push(".sample_statistics");
        out.push(".sample_summary");
    }
    out.sort();
    out
}

/// What the tool and its argument parser refuse.
#[derive(Debug, Clone, PartialEq)]
pub enum CoverageError {
    /// The two interval arguments, which are declared mutually exclusive.
    MutuallyExclusive { argument: String, other: String },
    /// A value that will not fit in a `Byte` at all.
    BadByte { argument: String, value: String },
    /// A value that fits but is outside the declared range.
    OutOfRange {
        argument: String,
        value: String,
        minimum: f64,
        maximum: f64,
    },
}

impl CoverageError {
    pub fn message(&self) -> String {
        match self {
            CoverageError::MutuallyExclusive { argument, other } => format!(
                "Argument '{argument}' cannot be used in conjunction with argument(s) {other}"
            ),
            CoverageError::BadByte { argument, value } => format!(
                "Argument {argument} has a bad value: {value}. Failure constructing 'Byte' from \
                 the string '{value}'."
            ),
            CoverageError::OutOfRange {
                argument,
                value,
                minimum,
                maximum,
            } => format!(
                "Argument {argument} has a bad value: {value}. allowed range [{minimum:.1}, \
                 {maximum:.1}]."
            ),
        }
    }
}

/// The argument parser's own check, which runs before a read is seen. A value outside the byte
/// range fails one of TWO ways depending on which side it is out on.
pub fn check_base_quality(argument: &str, value: i64) -> Result<(), CoverageError> {
    if value > i8::MAX as i64 || value < i8::MIN as i64 {
        return Err(CoverageError::BadByte {
            argument: argument.to_string(),
            value: value.to_string(),
        });
    }
    if !(BASE_QUALITY_MIN as i64..=BASE_QUALITY_MAX as i64).contains(&value) {
        return Err(CoverageError::OutOfRange {
            argument: argument.to_string(),
            value: value.to_string(),
            minimum: BASE_QUALITY_MIN as f64,
            maximum: BASE_QUALITY_MAX as f64,
        });
    }
    Ok(())
}

/// `CoverageUtils.calculateCoverageHistogramBinEndpoints`: `bins + 1` left endpoints from `start`
/// to `stop`, spaced on a log scale and pushed apart wherever two would land on one integer.
/// The caller has refused `bins > stop - start` and `start < 1` already.
pub fn bin_endpoints(start: i32, stop: i32, bins: i32) -> Vec<i32> {
    let mut ends = vec![0; bins as usize + 1];
    ends[0] = start;
    let scale = jmath::math::log10(f64::from(stop - start)) / f64::from(bins);
    for b in 1..bins as usize {
        let mut left =
            start + gatk_engine::math_utils::pow10((b as f64 - 1.0) * scale).floor() as i32;
        while left <= ends[b - 1] {
            left += 1;
        }
        ends[b] = left;
    }
    ends[bins as usize] = stop;
    ends
}

/// `DepthOfCoverageStats` over one gene or one interval, every column of every partition at once:
/// a partition's own figures are the sums over its columns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Stats {
    /// Per column, `endpoints.len() + 1` bins: bin `b` counts the loci whose depth is below
    /// `endpoints[b]` and at or above every earlier endpoint.
    pub histograms: Vec<Vec<i64>>,
    pub totals: Vec<i64>,
    pub loci: i64,
}

impl Stats {
    pub fn new(width: usize, endpoints: &[i32]) -> Stats {
        Stats {
            histograms: vec![vec![0; endpoints.len() + 1]; width],
            totals: vec![0; width],
            loci: 0,
        }
    }

    /// `update`: one locus, whose depth per column is the per-base table's.
    pub fn update(&mut self, depths: &[i32], endpoints: &[i32]) {
        for (column, depth) in depths.iter().enumerate() {
            self.totals[column] += i64::from(*depth);
            self.histograms[column][bin_of(*depth, endpoints)] += 1;
        }
        self.loci += 1;
    }
}

/// The bin a depth falls in: the first whose endpoint is above it. The endpoints ascend.
fn bin_of(depth: i32, endpoints: &[i32]) -> usize {
    endpoints.partition_point(|end| *end <= depth)
}

/// `CoverageUtils.getQuantile`: the bin in which the cumulative count first reaches `prop` of
/// the total, and bin zero for an empty histogram.
pub fn quantile(histogram: &[i64], prop: f64) -> usize {
    let total: i64 = histogram.iter().sum();
    let (mut counts, mut bin) = (0i64, -1i64);
    while (counts as f64) < prop * total as f64 {
        counts += histogram[(bin + 1) as usize];
        bin += 1;
    }
    bin.max(0) as usize
}

/// `DepthOfCoverageStats.value2bin`: the first bin whose left endpoint is above `value`, and the
/// LAST endpoint's index rather than one past it when none is.
pub fn value_to_bin(endpoints: &[i32], value: i32) -> usize {
    endpoints
        .iter()
        .position(|end| *end > value)
        .unwrap_or(endpoints.len() - 1)
}

/// `CoverageUtils.getPctBasesAbove`, which is `NaN` over no loci.
pub fn percent_above(histogram: &[i64], bin: usize) -> f64 {
    let below: i64 = histogram[..bin.min(histogram.len())].iter().sum();
    let above: i64 = histogram[bin.min(histogram.len())..].iter().sum();
    100.0 * above as f64 / (above + below) as f64
}

/// `CoverageOutputWriter.formatBin`.
fn format_bin(endpoints: &[i32], bin: usize) -> String {
    match endpoints.get(bin) {
        Some(end) => end.to_string(),
        None => format!(">{}", endpoints[endpoints.len() - 1]),
    }
}

/// `getIntervalSummaryHeader`: `title` is `Target` for the interval summary and `Gene` for the
/// gene summary.
pub fn summary_header(title: &str, samples: &[String], thresholds: &[i32], sep: char) -> String {
    let mut out = format!("{title}{sep}total_coverage{sep}average_coverage");
    for sample in samples {
        for suffix in [
            "_total_cvg",
            "_mean_cvg",
            "_granular_Q1",
            "_granular_median",
            "_granular_Q3",
        ] {
            out.push_str(&format!("{sep}{sample}{suffix}"));
        }
        for threshold in thresholds {
            out.push_str(&format!("{sep}{sample}_%_above_{threshold}"));
        }
    }
    out
}

/// `printIntervalSummaryLine` over the columns `columns` of `stats`, one partition's.
pub fn summary_line(
    name: &str,
    stats: &Stats,
    columns: std::ops::Range<usize>,
    endpoints: &[i32],
    thresholds: &[i32],
    sep: char,
) -> String {
    let format_decimals = decimal;
    let loci = stats.loci as f64;
    let total: i64 = stats.totals[columns.clone()].iter().sum();
    let mut out = format!(
        "{name}{sep}{total}{sep}{}",
        format_decimals(total as f64 / loci, 2)
    );
    for column in columns {
        let histogram = &stats.histograms[column];
        out.push_str(&format!(
            "{sep}{}{sep}{}{sep}{}{sep}{}{sep}{}",
            stats.totals[column],
            format_decimals(stats.totals[column] as f64 / loci, 2),
            format_bin(endpoints, quantile(histogram, 0.25)),
            format_bin(endpoints, quantile(histogram, 0.5)),
            format_bin(endpoints, quantile(histogram, 0.75)),
        ));
        for threshold in thresholds {
            let above = percent_above(histogram, value_to_bin(endpoints, *threshold));
            out.push_str(&format!("{sep}{}", format_decimals(above, 1)));
        }
    }
    out
}

/// `CoverageUtils.updateTargetTable`: row `n - 1` of a bin counts the targets whose median is in
/// that bin or above for at least `n` of the partition's samples.
pub fn update_target_table(table: &mut [Vec<i64>], stats: &Stats, columns: std::ops::Range<usize>) {
    let mut at_least = vec![0usize; table.first().map_or(0, Vec::len)];
    for column in columns {
        for count in at_least
            .iter_mut()
            .take(quantile(&stats.histograms[column], 0.5) + 1)
        {
            *count += 1;
        }
    }
    for (bin, count) in at_least.into_iter().enumerate() {
        for samples in 1..=count {
            table[samples - 1][bin] += 1;
        }
    }
}

/// `printIntervalTable`, the `_interval_statistics` and `_gene_statistics` files.
pub fn target_table(table: &[Vec<i64>], endpoints: &[i32], sep: char) -> String {
    let mut out = format!("Number_of_sources{sep}depth>=0");
    for end in &endpoints[..table[0].len() - 1] {
        out.push_str(&format!("{sep}depth>={end}"));
    }
    out.push('\n');
    for (row, counts) in table.iter().enumerate() {
        out.push_str(&format!("At_least_{}_samples", row + 1));
        for count in counts {
            out.push_str(&format!("{sep}{count}"));
        }
        out.push('\n');
    }
    out
}

/// `isRegularBase` on the reference base, which is what `apply` asks before it counts a locus
/// (unless `--include-ref-n-sites`): the reference source has already turned IUPAC codes into N.
pub fn is_regular_base(base: u8) -> bool {
    matches!(
        base,
        b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't' | b'*'
    )
}

/// `DecimalFormat("0.00")` and `("0.0")` set to HALF_UP. Both languages round the exact value; only
/// a tie differs, which Rust takes to the even digit.
fn decimal(value: f64, places: usize) -> String {
    let tie = value * f64::from(2 << places) % 2.0 == 1.0;
    let value = if tie { value.next_up() } else { value };
    format!("{value:.places$}")
}

/// `DepthOfCoverageStats.updateLocusCounts` over one partition's depths at one locus. Row `n - 1`
/// counts the loci by the highest bin at least `n` of the partition's samples reach;
/// [`cumulative_tables`] sums each row from the top, which is the reference's count per bin.
pub fn update_locus_counts(counts: &mut [Vec<i64>], depths: &[i32], endpoints: &[i32]) {
    if let ([row], [depth]) = (&mut *counts, depths) {
        row[bin_of(*depth, endpoints)] += 1;
        return;
    }
    let mut depths = depths.to_vec();
    depths.sort_unstable_by(|a, b| b.cmp(a));
    for (row, depth) in counts.iter_mut().zip(depths) {
        row[bin_of(depth, endpoints)] += 1;
    }
}

/// `outputPerLocusCumulativeSummaryAndStatistics`: the `_cumulative_coverage_counts` and
/// `_cumulative_coverage_proportions` pair. `title` is the partition's name, `read_group` for
/// read groups.
pub fn cumulative_tables(
    title: &str,
    counts: &[Vec<i64>],
    ids: &[String],
    stats: &Stats,
    columns: std::ops::Range<usize>,
    endpoints: &[i32],
    sep: char,
) -> (String, String) {
    let mut header = format!("{title}{sep}gte_0");
    for end in endpoints {
        header.push_str(&format!("{sep}gte_{end}"));
    }
    header.push('\n');
    let mut table = header.clone();
    for (row, values) in counts.iter().enumerate() {
        table.push_str(&format!("NSamples_{}", row + 1));
        let mut reached: i64 = values.iter().sum();
        for value in values {
            table.push_str(&format!("{sep}{reached}"));
            reached -= value;
        }
        table.push('\n');
    }
    // `getCoverageProportions`: the share of loci at or above each bin, summed from the top.
    let mut proportions = header;
    for (id, column) in ids.iter().zip(columns) {
        let histogram = &stats.histograms[column];
        let mut above = 0i64;
        let mut cells = vec![String::new(); histogram.len()];
        for bin in (0..histogram.len()).rev() {
            above += histogram[bin];
            cells[bin] = decimal(above as f64 / stats.loci as f64, 2);
        }
        proportions.push_str(id);
        for cell in cells {
            proportions.push_str(&format!("{sep}{cell}"));
        }
        proportions.push('\n');
    }
    (table, proportions)
}

/// `outputPerSampleCumulativeStatisticsForPartition`, the `_statistics` file: each sample's
/// histogram.
pub fn sample_statistics(
    ids: &[String],
    stats: &Stats,
    columns: std::ops::Range<usize>,
    endpoints: &[i32],
    sep: char,
) -> String {
    let mut out = format!("Source_of_reads{sep}from_0_to_{})", endpoints[0]);
    for pair in endpoints.windows(2) {
        out.push_str(&format!("{sep}from_{}_to_{})", pair[0], pair[1]));
    }
    out.push_str(&format!(
        "{sep}from_{}_to_inf\n",
        endpoints[endpoints.len() - 1]
    ));
    for (id, column) in ids.iter().zip(columns) {
        out.push_str(&format!("sample_{id}"));
        for count in &stats.histograms[column] {
            out.push_str(&format!("{sep}{count}"));
        }
        out.push('\n');
    }
    out
}

/// `outputCumulativeSummaryForPartition`, the `_summary` file: a row per sample, then `Total`.
pub fn sample_summary(
    ids: &[String],
    stats: &Stats,
    columns: std::ops::Range<usize>,
    endpoints: &[i32],
    thresholds: &[i32],
    sep: char,
) -> String {
    let mut out = ["sample_id", "total", "mean", "granular_third_quartile"]
        .into_iter()
        .chain(["granular_median", "granular_first_quartile"])
        .collect::<Vec<_>>()
        .join(&sep.to_string());
    for threshold in thresholds {
        out.push_str(&format!("{sep}%_bases_above_{threshold}"));
    }
    out.push('\n');
    let loci = stats.loci as f64;
    let mut total = 0i64;
    for (id, column) in ids.iter().zip(columns) {
        let histogram = &stats.histograms[column];
        total += stats.totals[column];
        // A quartile in the open-ended last bin is reported as the bin before it.
        let quartile = |prop: f64| {
            let bin = quantile(histogram, prop);
            endpoints[if bin == histogram.len() - 1 {
                bin - 1
            } else {
                bin
            }]
        };
        out.push_str(&format!(
            "{id}{sep}{}{sep}{}{sep}{}{sep}{}{sep}{}",
            stats.totals[column],
            decimal(stats.totals[column] as f64 / loci, 2),
            quartile(0.75),
            quartile(0.5),
            quartile(0.25),
        ));
        for threshold in thresholds {
            let above = percent_above(histogram, value_to_bin(endpoints, *threshold));
            out.push_str(&format!("{sep}{}", decimal(above, 1)));
        }
        out.push('\n');
    }
    // `getTotalCoverage` is the partition's own samples summed, as `totalLocusDepth` is.
    out.push_str(&format!(
        "Total{sep}{total}{sep}{}",
        decimal(total as f64 / loci, 2)
    ));
    for _ in 0..3 + thresholds.len() {
        out.push_str(&format!("{sep}N/A"));
    }
    out.push('\n');
    out
}

/// A span `LocusWalkerByInterval` tracks: a `-L` interval, or a RefSeq gene with its exons.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Span {
    pub name: String,
    pub contig: String,
    pub start: i32,
    pub end: i32,
    /// One-based closed exons; a locus counts toward a gene only inside one, and toward an interval
    /// (which has none) anywhere inside it.
    pub exons: Vec<(i32, i32)>,
}

impl Span {
    /// `RefSeqFeature.contains`, or `SimpleInterval.contains` when there are no exons.
    fn counts(&self, position: i32) -> bool {
        if self.exons.is_empty() {
            return (self.start..=self.end).contains(&position);
        }
        self.exons
            .iter()
            .any(|(start, end)| (*start..=*end).contains(&position))
    }
}

/// `LocusWalkerByInterval.traverse` with `DepthOfCoverage`'s hooks: each span opens at the first
/// traversed locus inside it and closes at the first one past it, or at the end, and only a span
/// some traversed locus reaches is returned. The order is the order they close in.
///
/// The loci must come in traversal order, a contig at a time and ascending within it.
///
/// shortcut: spans closing at the same locus come out in start order, where the reference's
/// `HashSet` gives an identity-hash order of its own; a fixture keeps them apart.
pub fn track(
    loci: impl IntoIterator<Item = (Locus, bool)>,
    spans: &[Span],
    width: usize,
    endpoints: &[i32],
) -> Vec<(usize, Stats)> {
    let mut tracker = Tracker::new(spans, width, endpoints);
    for (locus, counted) in loci {
        tracker.push(&locus, counted);
    }
    tracker.finish()
}

/// [`track`] a locus at a time, for a traversal that feeds several consumers in one pass.
pub struct Tracker<'s> {
    spans: &'s [Span],
    width: usize,
    endpoints: &'s [i32],
    /// Per contig, the spans in start order.
    by_contig: std::collections::HashMap<&'s str, Vec<usize>>,
    closed: Vec<(usize, Stats)>,
    open: Vec<(usize, Stats)>,
    contig: Option<String>,
    cursor: usize,
}

impl<'s> Tracker<'s> {
    pub fn new(spans: &'s [Span], width: usize, endpoints: &'s [i32]) -> Tracker<'s> {
        let mut by_contig: std::collections::HashMap<&str, Vec<usize>> = Default::default();
        for (at, span) in spans.iter().enumerate() {
            by_contig.entry(&span.contig).or_default().push(at);
        }
        for list in by_contig.values_mut() {
            list.sort_by_key(|at| spans[*at].start);
        }
        Tracker {
            spans,
            width,
            endpoints,
            by_contig,
            closed: Vec::new(),
            open: Vec::new(),
            contig: None,
            cursor: 0,
        }
    }

    pub fn push(&mut self, locus: &Locus, counted: bool) {
        let spans = self.spans;
        if self.contig.as_deref() != Some(locus.contig.as_str()) {
            self.closed.append(&mut self.open);
            self.contig = Some(locus.contig.clone());
            self.cursor = 0;
        }
        let passed = |(at, _): &mut (usize, Stats)| spans[*at].end < locus.position;
        self.closed.extend(self.open.extract_if(.., passed));
        if let Some(list) = self.by_contig.get(locus.contig.as_str()) {
            while self.cursor < list.len() && spans[list[self.cursor]].start <= locus.position {
                if spans[list[self.cursor]].end >= locus.position {
                    self.open
                        .push((list[self.cursor], Stats::new(self.width, self.endpoints)));
                }
                self.cursor += 1;
            }
        }
        // A locus `apply` skips (a reference N) still opens and closes spans, as the traversal
        // visits it, but counts toward none.
        for (at, stats) in &mut self.open {
            if counted && spans[*at].counts(locus.position) {
                stats.update(&locus.depths, self.endpoints);
            }
        }
    }

    pub fn finish(mut self) -> Vec<(usize, Stats)> {
        self.closed.append(&mut self.open);
        self.closed
    }
}

/// `RefSeqCodec.decode` over a whole file: the genes in file order, one-based and closed, with
/// a transcript of zero coding length dropped as the codec drops it.
pub fn read_refseq(text: &str) -> Result<Vec<Span>, String> {
    let mut genes = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') {
            continue;
        }
        // `String.split` drops trailing empty fields.
        let mut fields: Vec<&str> = line.split('\t').collect();
        while fields.last() == Some(&"") {
            fields.pop();
        }
        if fields.len() < 16 {
            return Err(format!(
                "RefSeq (decode) : Unable to parse line -> {line}, we expected at least 16 \
                 columns, we saw {}",
                fields.len()
            ));
        }
        let number = |text: &str| -> Result<i32, String> {
            text.parse()
                .map_err(|_| format!("For input string: \"{text}\""))
        };
        if fields[3] != "+" && fields[3] != "-" {
            return Err(format!(
                "Expected strand symbol (+/-), found: {} for line={line}",
                fields[3]
            ));
        }
        if number(fields[6])? + 1 > number(fields[7])? {
            continue;
        }
        let split = |text: &str| -> Vec<String> {
            let mut parts: Vec<String> = text.split(',').map(str::to_string).collect();
            while parts.last().is_some_and(String::is_empty) {
                parts.pop();
            }
            parts
        };
        let (starts, ends, frames) = (split(fields[9]), split(fields[10]), split(fields[15]));
        if starts.len() != ends.len() {
            return Err(format!(
                "Data format error: numbers of exon start and stop positions differ for line={line}"
            ));
        }
        if starts.len() != frames.len() {
            return Err(format!(
                "Data format error: numbers of exons and exon frameshifts differ for line={line}"
            ));
        }
        let mut exons = Vec::new();
        for (start, end) in starts.iter().zip(&ends) {
            exons.push((number(start)? + 1, number(end)?));
        }
        genes.push(Span {
            name: fields[12].to_string(),
            contig: fields[2].to_string(),
            start: number(fields[4])? + 1,
            end: number(fields[5])?,
            exons,
        });
    }
    Ok(genes)
}

#[cfg(test)]
mod tests {
    /// GATK 4.7.0.0's formatter: a tie goes up, and 1.005, whose double is below it, does not.
    #[test]
    fn a_tie_is_rounded_up_and_nothing_else_is() {
        assert_eq!(super::decimal(95.25, 1), "95.3");
        assert_eq!(super::decimal(0.125, 2), "0.13");
        assert_eq!(super::decimal(0.375, 2), "0.38");
        assert_eq!(super::decimal(201.0 / 200.0, 2), "1.00");
        assert_eq!(super::decimal(99.95, 1), "100.0");
        assert_eq!(super::decimal(f64::NAN, 1), "NaN");
    }
}
