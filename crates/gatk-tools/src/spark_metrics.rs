//! The metrics the Spark pipelines compute themselves.
//!
//! `MeanQualityByCycleSpark`, `QualityScoreDistributionSpark`,
//! `CollectBaseDistributionByCycleSpark` and `CollectQualityYieldMetricsSpark` are not their Picard
//! namesakes on another engine: each aggregates its own counts in `tools.spark.pipelines.metrics`
//! or `hellbender.metrics`, under a metric class of GATK's, so they are ported from there and read
//! one partition's reads in order.

use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram, MetricBean, MetricsFile, Value};

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;
const SECOND_OF_PAIR: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const FAILS_VENDOR_QUALITY: u16 = 0x200;
const SUPPLEMENTARY: u16 = 0x800;

/// `MetricsReadFilter`, whose secondary and supplementary checks no argument turns off.
pub fn metrics_read_filter(record: &BamRecord, pf_only: bool, aligned_only: bool) -> bool {
    (!pf_only || record.flags & FAILS_VENDOR_QUALITY == 0)
        && (!aligned_only || !gatk_engine::read::is_unmapped(record))
        && record.flags & (SECONDARY | SUPPLEMENTARY) == 0
}

/// The original qualities, or what a task that reads them fails with.
pub fn original_qualities(record: &BamRecord) -> Result<Option<Vec<u8>>, String> {
    gatk_engine::read_utils::original_base_qualities(record).map_err(|refused| {
        let class = gatk_engine::read_utils::InvalidFastqCharacter::JAVA_CLASS;
        format!("{class}: {}", refused.message())
    })
}

/// What Java's array access throws at `index`.
fn out_of_bounds(index: i64, length: usize) -> String {
    format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    )
}

fn second_of_pair(record: &BamRecord) -> bool {
    record.flags & PAIRED != 0 && record.flags & SECOND_OF_PAIR != 0
}

fn with_headers(headers: &[String]) -> MetricsFile {
    let mut file = MetricsFile::new();
    for header in headers {
        file.add_header(header);
    }
    file
}

/// A read's values from its first cycle on: a reverse strand read's are stored last cycle first.
fn by_cycle<'a>(values: &'a [u8], reverse: bool, turned: &'a mut Vec<u8>) -> &'a [u8] {
    if !reverse {
        return values;
    }
    turned.clear();
    turned.extend(values.iter().rev());
    turned
}

/// The qualities of one end of the pairs, by cycle. Java adds them as doubles, which hold every
/// sum a file can reach exactly, so the integers here divide to the same means.
#[derive(Default)]
struct CycleQualities {
    totals: Vec<i64>,
    /// How many reads have each length; a cycle was seen by the reads at least that long.
    lengths: Vec<u64>,
}

impl CycleQualities {
    /// Each cycle from 1 to the longest read's, its total and how many reads reach it.
    fn cycles(&self) -> Vec<(usize, f64, u64)> {
        let mut reach = 0;
        let mut cycles: Vec<_> = (1..self.lengths.len())
            .rev()
            .map(|cycle| {
                reach += self.lengths[cycle];
                (cycle, self.totals[cycle - 1] as f64, reach)
            })
            .collect();
        cycles.reverse();
        cycles
    }
}

/// `MeanQualityByCycleSpark.HistogramGenerator`.
#[derive(Default)]
struct MeanQualities {
    first: CycleQualities,
    second: CycleQualities,
    turned: Vec<u8>,
}

impl MeanQualities {
    fn add(&mut self, qualities: &[u8], reverse: bool, second: bool) {
        let end = if second {
            &mut self.second
        } else {
            &mut self.first
        };
        if qualities.len() >= end.lengths.len() {
            end.lengths.resize(qualities.len() + 1, 0);
            end.totals.resize(qualities.len(), 0);
        }
        end.lengths[qualities.len()] += 1;
        let qualities = by_cycle(qualities, reverse, &mut self.turned);
        for (total, quality) in end.totals.iter_mut().zip(qualities) {
            *total += i64::from(*quality as i8);
        }
    }

    /// `HistogramGenerator.isEmpty`.
    fn is_empty(&self) -> bool {
        self.first.lengths.is_empty() && self.second.lengths.is_empty()
    }

    /// `getMeanQualityHistogram`. A first-read cycle counts only if its total is positive, which
    /// is not the test the second read's cycles get, and a second read's cycle is added to
    /// whatever the first read's left at that key.
    fn histogram(&self, label: &str) -> Histogram {
        let mut bins: std::collections::BTreeMap<usize, f64> = std::collections::BTreeMap::new();
        let mut first_length = 0;
        for (cycle, total, count) in self.first.cycles() {
            if total > 0.0 {
                *bins.entry(cycle).or_default() += total / count as f64;
                first_length = cycle;
            }
        }
        for (index, total, count) in self.second.cycles() {
            if count > 0 {
                *bins.entry(first_length + index).or_default() += total / count as f64;
            }
        }
        Histogram {
            bin_label: "CYCLE".to_string(),
            value_label: label.to_string(),
            key_class: "java.lang.Integer".to_string(),
            bins: bins
                .into_iter()
                .map(|(cycle, mean)| (cycle.to_string(), mean))
                .collect(),
        }
    }
}

/// `MeanQualityByCycleSpark.calculateMeanQualityByCycle`, over reads already filtered.
pub fn mean_quality_by_cycle<R: std::borrow::Borrow<BamRecord>>(
    records: impl Iterator<Item = R>,
    headers: &[String],
) -> Result<String, String> {
    let (mut qualities, mut originals) = (MeanQualities::default(), MeanQualities::default());
    for record in records {
        let record = record.borrow();
        let reverse = record.flags & REVERSE != 0;
        let second = second_of_pair(record);
        qualities.add(&record.base_qualities, reverse, second);
        if let Some(original) = original_qualities(record)? {
            originals.add(&original, reverse, second);
        }
    }
    let mut file = with_headers(headers);
    file.histograms.push(qualities.histogram("MEAN_QUALITY"));
    if !originals.is_empty() {
        file.histograms
            .push(originals.histogram("MEAN_ORIGINAL_QUALITY"));
    }
    Ok(file.write())
}

/// `QualityScoreDistributionSpark`, over reads already filtered.
///
/// `SequenceUtil.isNoCall` is `N`, `n` or `.`, and `OQ` is indexed by the qualities' length.
pub fn quality_score_distribution<R: std::borrow::Borrow<BamRecord>>(
    records: impl Iterator<Item = R>,
    include_no_calls: bool,
    headers: &[String],
) -> Result<String, String> {
    // Four tables taken in turn: a run of one quality in one table would have each count wait for
    // the one before it.
    let mut lanes = [[0u64; 128]; 4];
    let mut original_counts = [0u64; 128];
    for record in records {
        let record = record.borrow();
        let original = original_qualities(record)?;
        let calls = record.read_bases.len() == record.base_qualities.len()
            && !record.read_bases.iter().fold(false, |seen, base| {
                seen | matches!(base, b'N' | b'n' | b'.')
            });
        if original.is_none() && (include_no_calls || calls) && record.base_qualities.is_ascii() {
            let (fours, rest) = record.base_qualities.as_chunks::<4>();
            for four in fours {
                for (lane, quality) in lanes.iter_mut().zip(four) {
                    lane[usize::from(*quality)] += 1;
                }
            }
            for quality in rest {
                lanes[0][usize::from(*quality)] += 1;
            }
            continue;
        }
        for (index, quality) in record.base_qualities.iter().enumerate() {
            let base = record.read_bases.get(index).copied().unwrap_or(b'N');
            if include_no_calls || !matches!(base, b'N' | b'n' | b'.') {
                // `qCounts` is indexed by a signed byte.
                *lanes[0]
                    .get_mut(usize::from(*quality))
                    .ok_or_else(|| out_of_bounds(i64::from(*quality as i8), 128))? += 1;
                if let Some(original) = &original {
                    let original = original
                        .get(index)
                        .ok_or_else(|| out_of_bounds(index as i64, original.len()))?;
                    original_counts[usize::from(*original)] += 1;
                }
            }
        }
    }
    let counts = std::array::from_fn(|quality| lanes.iter().map(|lane| lane[quality]).sum());
    let histogram = |label: &str, counts: &[u64; 128]| Histogram {
        bin_label: "QUALITY".to_string(),
        value_label: label.to_string(),
        key_class: "java.lang.Byte".to_string(),
        bins: counts
            .iter()
            .enumerate()
            .filter(|(_, count)| **count > 0)
            .map(|(quality, count)| (quality.to_string(), *count as f64))
            .collect(),
    };
    let mut file = with_headers(headers);
    file.histograms.push(histogram("COUNT_OF_Q", &counts));
    let originals = histogram("COUNT_OF_OQ", &original_counts);
    if !originals.bins.is_empty() {
        file.histograms.push(originals);
    }
    Ok(file.write())
}

/// `BaseDistributionByCycleMetrics`.
struct BaseDistributionMetric {
    read_end: i64,
    cycle: i64,
    percents: [f64; 5],
}

impl MetricBean for BaseDistributionMetric {
    fn class_name(&self) -> &str {
        "org.broadinstitute.hellbender.metrics.analysis.BaseDistributionByCycleMetrics"
    }

    fn columns(&self) -> &[&'static str] {
        &[
            "READ_END", "CYCLE", "PCT_A", "PCT_C", "PCT_G", "PCT_T", "PCT_N",
        ]
    }

    fn values(&self) -> Vec<Value> {
        let mut values = vec![Value::Long(self.read_end), Value::Long(self.cycle)];
        values.extend(self.percents.iter().map(|percent| Value::Double(*percent)));
        values
    }
}

/// The column each base counts in: `A`, `C`, `G`, `T` of either case, then everything else.
const BINS: [u8; 256] = {
    let mut bins = [4; 256];
    let mut bin = 0;
    while bin < 4 {
        let base = b"ACGT"[bin];
        bins[base as usize] = bin as u8;
        bins[base.to_ascii_lowercase() as usize] = bin as u8;
        bin += 1;
    }
    bins
};

/// `CollectBaseDistributionByCycleSpark.HistogramGenerator`, over reads already filtered.
pub fn base_distribution_by_cycle<R: std::borrow::Borrow<BamRecord>>(
    records: impl Iterator<Item = R>,
    headers: &[String],
) -> String {
    let (mut first, mut second): (Vec<[u64; 5]>, Vec<[u64; 5]>) = (Vec::new(), Vec::new());
    let mut seen_second = false;
    let mut turned = Vec::new();
    for record in records {
        let record = record.borrow();
        let length = record.read_bases.len();
        if length + 1 > first.len() {
            first.resize(length + 1, [0; 5]);
            second.resize(length + 1, [0; 5]);
        }
        let reverse = record.flags & REVERSE != 0;
        let is_second = second_of_pair(record);
        seen_second |= is_second;
        let totals = if is_second { &mut second } else { &mut first };
        let bases = by_cycle(&record.read_bases, reverse, &mut turned);
        for (totals, base) in totals[1..].iter_mut().zip(bases) {
            totals[usize::from(BINS[usize::from(*base)])] += 1;
        }
    }
    let metric = |read_end: i64, cycle: usize, offset: usize, totals: &[u64; 5]| {
        let count: u64 = totals.iter().sum();
        BaseDistributionMetric {
            read_end,
            cycle: (cycle + offset) as i64,
            percents: totals.map(|total| 100.0 * total as f64 / count as f64),
        }
    };
    let mut file = with_headers(headers);
    let mut last_first_cycle = 0;
    for (cycle, totals) in first.iter().enumerate() {
        if totals.iter().sum::<u64>() != 0 {
            file.add_metric(&metric(1, cycle, 0, totals));
            last_first_cycle = cycle;
        }
    }
    if seen_second {
        for (cycle, totals) in second.iter().enumerate() {
            if totals.iter().sum::<u64>() != 0 {
                file.add_metric(&metric(2, cycle, last_first_cycle, totals));
            }
        }
    }
    file.write()
}

/// `hellbender.metrics.QualityYieldMetrics`, as `QualityYieldMetricsCollectorSpark` fills it.
#[derive(Default)]
pub struct QualityYield {
    total_reads: i64,
    pf_reads: i64,
    read_length: i64,
    total_bases: i64,
    pf_bases: i64,
    q20_bases: i64,
    pf_q20_bases: i64,
    q30_bases: i64,
    pf_q30_bases: i64,
    q20_equivalent_yield: i64,
    pf_q20_equivalent_yield: i64,
}

impl MetricBean for QualityYield {
    fn class_name(&self) -> &str {
        "org.broadinstitute.hellbender.metrics.QualityYieldMetrics"
    }

    fn columns(&self) -> &[&'static str] {
        &[
            "TOTAL_READS",
            "PF_READS",
            "READ_LENGTH",
            "TOTAL_BASES",
            "PF_BASES",
            "Q20_BASES",
            "PF_Q20_BASES",
            "Q30_BASES",
            "PF_Q30_BASES",
            "Q20_EQUIVALENT_YIELD",
            "PF_Q20_EQUIVALENT_YIELD",
        ]
    }

    fn values(&self) -> Vec<Value> {
        [
            self.total_reads,
            self.pf_reads,
            self.read_length,
            self.total_bases,
            self.pf_bases,
            self.q20_bases,
            self.pf_q20_bases,
            self.q30_bases,
            self.pf_q30_bases,
            self.q20_equivalent_yield,
            self.pf_q20_equivalent_yield,
        ]
        .into_iter()
        .map(Value::Long)
        .collect()
    }
}

/// `QualityYieldMetricsCollectorSpark`, with no filter of its own beyond the tool's.
pub fn quality_yield<R: std::borrow::Borrow<BamRecord>>(
    records: impl Iterator<Item = R>,
    use_original: bool,
    headers: &[String],
) -> Result<String, String> {
    let mut yields = QualityYield::default();
    for record in records {
        let record = record.borrow();
        let original = match use_original {
            true => original_qualities(record)?,
            false => None,
        };
        yields.add(record, original.as_deref());
    }
    Ok(yields.finish(headers))
}

impl QualityYield {
    /// Counts `record`, by its `original` qualities where they are asked for and there.
    pub fn add(&mut self, record: &BamRecord, original: Option<&[u8]>) {
        let length = record.read_bases.len() as i64;
        let qualities = original.unwrap_or(&record.base_qualities);
        // Sums of one read's bytes, which 32 bits hold.
        let sum =
            |of: fn(i8) -> i32| i64::from(qualities.iter().map(|q| of(*q as i8)).sum::<i32>());
        let equivalent = sum(i32::from);
        let q20 = sum(|quality| i32::from(quality >= 20));
        let q30 = sum(|quality| i32::from(quality >= 30));
        self.total_reads += 1;
        self.total_bases += length;
        self.q20_equivalent_yield += equivalent;
        self.q20_bases += q20;
        self.q30_bases += q30;
        if record.flags & FAILS_VENDOR_QUALITY == 0 {
            self.pf_reads += 1;
            self.pf_bases += length;
            self.pf_q20_equivalent_yield += equivalent;
            self.pf_q20_bases += q20;
            self.pf_q30_bases += q30;
        }
    }

    /// The metrics file's text.
    pub fn finish(mut self, headers: &[String]) -> String {
        if self.total_reads != 0 {
            self.read_length = self.total_bases / self.total_reads;
        }
        self.q20_equivalent_yield /= 20;
        self.pf_q20_equivalent_yield /= 20;
        let mut file = with_headers(headers);
        file.add_metric(&self);
        file.write()
    }
}

/// `InsertSizeMetrics`, GATK's: no `MODE_INSERT_SIZE` and no `WIDTH_OF_95_PERCENT`, which Picard's
/// has, and the inherited `SAMPLE`, `LIBRARY` and `READ_GROUP` after the declared fields.
struct InsertSizeRow {
    median: f64,
    median_absolute_deviation: f64,
    min: i32,
    max: i32,
    mean: f64,
    standard_deviation: f64,
    read_pairs: i64,
    orientation: &'static str,
    widths: [i32; 10],
    sample: Option<String>,
    library: Option<String>,
    read_group: Option<String>,
}

impl MetricBean for InsertSizeRow {
    fn class_name(&self) -> &str {
        "org.broadinstitute.hellbender.metrics.InsertSizeMetrics"
    }

    fn columns(&self) -> &[&'static str] {
        &[
            "MEDIAN_INSERT_SIZE",
            "MEDIAN_ABSOLUTE_DEVIATION",
            "MIN_INSERT_SIZE",
            "MAX_INSERT_SIZE",
            "MEAN_INSERT_SIZE",
            "STANDARD_DEVIATION",
            "READ_PAIRS",
            "PAIR_ORIENTATION",
            "WIDTH_OF_10_PERCENT",
            "WIDTH_OF_20_PERCENT",
            "WIDTH_OF_30_PERCENT",
            "WIDTH_OF_40_PERCENT",
            "WIDTH_OF_50_PERCENT",
            "WIDTH_OF_60_PERCENT",
            "WIDTH_OF_70_PERCENT",
            "WIDTH_OF_80_PERCENT",
            "WIDTH_OF_90_PERCENT",
            "WIDTH_OF_99_PERCENT",
            "SAMPLE",
            "LIBRARY",
            "READ_GROUP",
        ]
    }

    fn values(&self) -> Vec<Value> {
        let text = |value: &Option<String>| value.clone().map_or(Value::Null, Value::Str);
        let mut values = vec![
            Value::Double(self.median),
            Value::Double(self.median_absolute_deviation),
            Value::Long(i64::from(self.min)),
            Value::Long(i64::from(self.max)),
            Value::Double(self.mean),
            Value::Double(self.standard_deviation),
            Value::Long(self.read_pairs),
            Value::Str(self.orientation.to_string()),
        ];
        values.extend(
            self.widths
                .iter()
                .map(|width| Value::Long(i64::from(*width))),
        );
        values.extend([
            text(&self.sample),
            text(&self.library),
            text(&self.read_group),
        ]);
        values
    }
}

/// What `InsertSizeMetricsArgumentCollection` hands the collector.
pub struct InsertSizeArguments {
    pub minimum_pct: f32,
    pub deviations: f64,
    pub width: Option<i32>,
    pub levels: Vec<String>,
}

/// What stops [`insert_size`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InsertSizeError {
    /// What a task says of a read.
    Read(String),
    /// `Histogram.getMax` of a category without a read, on the driver.
    EmptyCategory,
}

impl From<String> for InsertSizeError {
    fn from(message: String) -> Self {
        InsertSizeError::Read(message)
    }
}

/// `PerUnitInsertSizeMetricsCollector`. The map is a `LinkedHashMap` because Kryo cannot carry an
/// `EnumMap`, so the rows come in insertion order, FR, TANDEM, RF, where Picard's come FR, RF, TANDEM.
struct InsertSizeUnit {
    histograms: [(&'static str, htsjdk_metrics::histogram::Histogram); 3],
    sample: Option<String>,
    library: Option<String>,
    read_group: Option<String>,
}

impl InsertSizeUnit {
    fn new(sample: Option<String>, library: Option<String>, read_group: Option<String>) -> Self {
        let prefix = read_group
            .as_ref()
            .or(library.as_ref())
            .or(sample.as_ref())
            .map_or("All_Reads.".to_string(), |unit| format!("{unit}."));
        let histogram = |suffix: &str| {
            htsjdk_metrics::histogram::Histogram::new("insert_size", &format!("{prefix}{suffix}"))
        };
        InsertSizeUnit {
            histograms: [
                ("FR", histogram("fr_count")),
                ("TANDEM", histogram("tandem_count")),
                ("RF", histogram("rf_count")),
            ],
            sample,
            library,
            read_group,
        }
    }

    /// `addMetricsToFile`. The width is a FIELD that the first category to pass sets when no
    /// `--width` did, so that category's median and deviation trim every category after it.
    /// `Err` is a category with no read, which only a negative `--min-category-reads-percentage`
    /// lets pass.
    fn add_to_file(
        mut self,
        file: &mut MetricsFile,
        arguments: &InsertSizeArguments,
    ) -> Result<(), InsertSizeError> {
        let total_inserts: f64 = self.histograms.iter().map(|(_, h)| h.count()).sum();
        let mut trim_width = arguments.width;
        for (orientation, histogram) in &mut self.histograms {
            let total = histogram.count();
            let least = total_inserts * f64::from(arguments.minimum_pct);
            // No count is above NaN.
            if least.is_nan() || total <= least {
                continue;
            }
            if total == 0.0 {
                return Err(InsertSizeError::EmptyCategory);
            }
            let median = histogram.median();
            let median_absolute_deviation = histogram.median_absolute_deviation();
            let (min, max) = (
                histogram.min().unwrap_or(0.0),
                histogram.max().unwrap_or(0.0),
            );
            let widths = insert_size_widths(histogram, median, min, max, total);
            let width = *trim_width
                .get_or_insert((median + arguments.deviations * median_absolute_deviation) as i32);
            histogram.trim_by_width(width);
            file.add_metric(&InsertSizeRow {
                median,
                median_absolute_deviation,
                min: min as i32,
                max: max as i32,
                mean: histogram.mean(),
                standard_deviation: histogram.standard_deviation(),
                read_pairs: total as i64,
                orientation,
                widths,
                sample: self.sample.clone(),
                library: self.library.clone(),
                read_group: self.read_group.clone(),
            });
            file.histograms.push(Histogram {
                bin_label: histogram.bin_label.clone(),
                value_label: histogram.value_label.clone(),
                key_class: "java.lang.Integer".to_string(),
                bins: histogram
                    .bins()
                    .map(|(bin, value)| (format!("{}", bin as i64), value))
                    .collect(),
            });
        }
        Ok(())
    }
}

/// The scan outward from the median behind the `WIDTH_OF_n_PERCENT` columns.
fn insert_size_widths(
    histogram: &htsjdk_metrics::histogram::Histogram,
    median: f64,
    min: f64,
    max: f64,
    total: f64,
) -> [i32; 10] {
    const THRESHOLDS: [f64; 10] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.99];
    let mut widths = [0; 10];
    let mut covered = 0.0;
    let (mut low, mut high) = (median, median);
    while low >= min || high <= max {
        // `(int) low`, so a median of 300.5 reads the bin at 300.
        if let Some(value) = histogram.get(f64::from(low as i32)) {
            covered += value;
        }
        if low != high {
            if let Some(value) = histogram.get(f64::from(high as i32)) {
                covered += value;
            }
        }
        let percent_covered = covered / total;
        let distance = (high - low) as i32 + 1;
        for (threshold, width) in THRESHOLDS.iter().zip(&mut widths) {
            if percent_covered >= *threshold && *width == 0 {
                *width = distance;
            }
        }
        low -= 1.0;
        high += 1.0;
    }
    widths
}

/// `SamPairUtil.getPairOrientation`, indexed as the unit's histograms are: 5' ends that meet are
/// `FR`, and a forward read's mate ends where `MC` says, or where the insert size does without it.
fn insert_size_orientation(
    record: &BamRecord,
    header: &htsjdk_bam::header::SamHeader,
) -> Result<usize, String> {
    let name = &record.read_name;
    if record.flags & UNMAPPED != 0
        || record.flags & PAIRED == 0
        || record.flags & MATE_UNMAPPED != 0
    {
        return Err(format!(
            "Invalid SAMRecord: {name}. This method only works for SAMRecords that are paired \
             reads with both reads aligned."
        ));
    }
    if record.reference_index != record.mate_reference_index {
        let contig = |index: i32| {
            usize::try_from(index)
                .ok()
                .and_then(|index| header.sequences.get(index))
                .map_or("*", |sequence| sequence.name.as_str())
        };
        return Err(format!(
            "Invalid SAMRecord: {name}. This method only works for SAMRecords that are paired \
             reads with both reads aligned to the same reference. Found difference references:{} \
             and {}.",
            contig(record.reference_index),
            contig(record.mate_reference_index)
        ));
    }
    let reverse = record.flags & REVERSE != 0;
    if reverse == (record.flags & MATE_REVERSE != 0) {
        return Ok(1);
    }
    // `CoordMath.getEnd`, in Java's `int`.
    let end = |start: i32, length: i32| start.wrapping_add(length).wrapping_sub(1);
    let (positive, negative) = if reverse {
        (record.mate_alignment_start, record.alignment_end())
    } else {
        let mate_end = match record.tags.get(Tag::new(b"MC")) {
            Some(TagValue::Str(cigar)) => {
                let mate = Cigar::new(crate::sv_evidence::text_cigar(cigar)?);
                end(record.mate_alignment_start, mate.reference_length() as i32)
            }
            // shortcut: an `MC` that is no string is read as absent, where htsjdk throws a
            // `SAMException`, until a file has one.
            _ => end(record.alignment_start, record.inferred_insert_size),
        };
        (record.alignment_start, mate_end)
    };
    Ok(if positive <= negative { 0 } else { 2 })
}

/// `InsertSizeMetricsCollector`: the metrics file's text, or `None` when every category fell
/// under `--min-category-reads-percentage` and the tool writes nothing. `Err` is what
/// `getPairOrientation` says of a read that the filter chain, disabled, let through.
pub fn insert_size(
    records: impl IntoIterator<Item = impl std::borrow::Borrow<BamRecord>>,
    header: &htsjdk_bam::header::SamHeader,
    arguments: &InsertSizeArguments,
    headers: &[String],
) -> Result<Option<String>, InsertSizeError> {
    // `MultiLevelReducibleCollector.setup`, whatever order the levels were asked in.
    type Distributor = (&'static str, Vec<(Option<String>, InsertSizeUnit)>);
    let mut distributors: Vec<Distributor> = Vec::new();
    for level in ["ALL_READS", "SAMPLE", "LIBRARY", "READ_GROUP"] {
        if !arguments.levels.iter().any(|asked| asked == level) {
            continue;
        }
        let mut units: Vec<(Option<String>, InsertSizeUnit)> = Vec::new();
        if level == "ALL_READS" {
            units.push((None, InsertSizeUnit::new(None, None, None)));
        }
        for group in header.read_groups.iter().filter(|_| level != "ALL_READS") {
            let field = |tag: &str| group.attributes.get(tag).map(str::to_string);
            let (key, sample, library, read_group) = match level {
                "SAMPLE" => (field("SM"), field("SM"), None, None),
                "LIBRARY" => (field("LB"), field("SM"), field("LB"), None),
                _ => (field("PU"), field("SM"), field("LB"), field("PU")),
            };
            if !units.iter().any(|(known, _)| *known == key) {
                units.push((key, InsertSizeUnit::new(sample, library, read_group)));
            }
        }
        distributors.push((level, units));
    }
    for record in records {
        let record = record.borrow();
        let insert_size = f64::from(record.inferred_insert_size.unsigned_abs() as i32);
        let orientation = insert_size_orientation(record, header)?;
        let group = record.tags.with_str(Tag::new(b"RG"), |id| {
            id.and_then(|id| gatk_engine::read_group::position(header, id))
                .map(|group| &header.read_groups[group])
        });
        for (level, units) in &mut distributors {
            let at = if *level == "ALL_READS" {
                // A read no group answers for is `unknown`, and only this distributor makes no
                // unknown collector: `UnsupportedOperationException`, with the filters off.
                if group.is_none() {
                    return Err("Should not happen".to_string().into());
                }
                0
            } else {
                let tag = match *level {
                    "SAMPLE" => "SM",
                    "LIBRARY" => "LB",
                    _ => "PU",
                };
                // A group without the field is `unknown` too, and its own null-keyed unit stays
                // empty: the lookup never asks for a null.
                let key = group
                    .and_then(|group| group.attributes.get(tag))
                    .unwrap_or("unknown")
                    .to_string();
                match units
                    .iter()
                    .position(|(known, _)| known.as_ref() == Some(&key))
                {
                    Some(at) => at,
                    None => {
                        let unknown = || Some("unknown".to_string());
                        let unit = match *level {
                            "SAMPLE" => InsertSizeUnit::new(unknown(), None, None),
                            "LIBRARY" => InsertSizeUnit::new(unknown(), unknown(), None),
                            _ => InsertSizeUnit::new(unknown(), unknown(), unknown()),
                        };
                        units.push((Some(key), unit));
                        units.len() - 1
                    }
                }
            };
            units[at].1.histograms[orientation].1.increment(insert_size);
        }
    }
    let mut file = with_headers(headers);
    for (_, units) in distributors {
        for (_, unit) in units {
            unit.add_to_file(&mut file, arguments)?;
        }
    }
    Ok((!file.histograms.is_empty()).then(|| file.write()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_read_without_a_place_is_not_aligned_whatever_its_flag() {
        let placed = BamRecord {
            reference_index: 0,
            alignment_start: 7,
            ..BamRecord::default()
        };
        assert!(metrics_read_filter(&placed, false, true));
        for (reference_index, alignment_start) in [(-1, 7), (0, 0)] {
            let read = BamRecord {
                reference_index,
                alignment_start,
                ..BamRecord::default()
            };
            assert!(!metrics_read_filter(&read, false, true));
            assert!(metrics_read_filter(&read, false, false));
        }
    }

    /// Reads of every length from none to 40, on either strand, of either end, with no-calls,
    /// lower case and an `OQ` in some.
    fn reads() -> Vec<BamRecord> {
        let mut state = 7u32;
        let mut next = move |below: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % below
        };
        (0..400)
            .map(|index| {
                let length = next(41);
                let mut read = BamRecord {
                    flags: [0, PAIRED, PAIRED | SECOND_OF_PAIR][next(3) as usize]
                        | [0, REVERSE][next(2) as usize]
                        | [0, FAILS_VENDOR_QUALITY][next(2) as usize],
                    read_bases: (0..length)
                        .map(|_| {
                            b"ACGTacgtACGTACGTNn.R"
                                [next(if index % 2 == 0 { 16 } else { 20 }) as usize]
                        })
                        .collect(),
                    base_qualities: (0..length).map(|_| next(94) as u8).collect(),
                    ..BamRecord::default()
                };
                if index % 5 == 0 {
                    let original = (0..length)
                        .map(|_| char::from(33 + next(94) as u8))
                        .collect();
                    read.tags.insert(Tag::new(b"OQ"), TagValue::Str(original));
                }
                read
            })
            .collect()
    }

    /// The means against the reference's loop: doubles added base by base, and a count beside each.
    #[test]
    fn the_means_are_the_doubles_the_reference_adds() {
        let reads = reads();
        let mut means = MeanQualities::default();
        let (mut totals, mut counts) = (vec![[0.0f64; 2]; 41], vec![[0u64; 2]; 41]);
        for read in &reads {
            let (reverse, second) = (read.flags & REVERSE != 0, second_of_pair(read));
            means.add(&read.base_qualities, reverse, second);
            let length = read.base_qualities.len();
            for (index, quality) in read.base_qualities.iter().enumerate() {
                let cycle = if reverse { length - index } else { index + 1 };
                totals[cycle][usize::from(second)] += f64::from(*quality);
                counts[cycle][usize::from(second)] += 1;
            }
        }
        for (end, cycles) in [means.first.cycles(), means.second.cycles()]
            .iter()
            .enumerate()
        {
            assert_eq!(cycles.len(), 40);
            for (cycle, total, count) in cycles {
                assert_eq!((*total, *count), (totals[*cycle][end], counts[*cycle][end]));
            }
        }
    }

    /// The counts of `quality_score_distribution` and of `quality_yield` against a count a base.
    #[test]
    fn the_counts_are_the_ones_taken_a_base_at_a_time() {
        for reads in [
            reads(),
            reads().into_iter().filter(|r| r.tags.is_empty()).collect(),
        ] {
            for no_calls in [false, true] {
                let (mut counts, mut originals) = ([0u64; 128], [0u64; 128]);
                for read in &reads {
                    let original = original_qualities(read).unwrap();
                    for (index, quality) in read.base_qualities.iter().enumerate() {
                        if no_calls || !matches!(read.read_bases[index], b'N' | b'n' | b'.') {
                            counts[usize::from(*quality)] += 1;
                            if let Some(original) = &original {
                                originals[usize::from(original[index])] += 1;
                            }
                        }
                    }
                }
                let text = quality_score_distribution(reads.iter(), no_calls, &[]).unwrap();
                let mut rows = 0;
                for line in text.lines() {
                    let fields: Vec<&str> = line.split('\t').collect();
                    if let Ok(quality) = fields[0].parse::<usize>() {
                        rows += 1;
                        assert_eq!(fields[1], counts[quality].to_string());
                        if let Some(original) = fields.get(2) {
                            assert_eq!(*original, originals[quality].to_string());
                        }
                    }
                }
                assert!(rows > 80, "{text}");
            }
            let mut yields = QualityYield::default();
            reads.iter().for_each(|read| yields.add(read, None));
            let passing = |read: &&BamRecord| read.flags & FAILS_VENDOR_QUALITY == 0;
            let count = |least: u8, pf: bool| {
                reads
                    .iter()
                    .filter(|read| !pf || passing(read))
                    .flat_map(|read| &read.base_qualities)
                    .filter(|quality| **quality >= least)
                    .count() as i64
            };
            assert_eq!(
                [yields.total_bases, yields.q20_bases, yields.q30_bases],
                [count(0, false), count(20, false), count(30, false)]
            );
            assert_eq!(
                [yields.pf_bases, yields.pf_q20_bases, yields.pf_q30_bases],
                [count(0, true), count(20, true), count(30, true)]
            );
        }
    }

    /// Each base in its column at its cycle, against a match on the base.
    #[test]
    fn the_columns_are_the_bases() {
        for base in 0..=255u8 {
            let bin = match base {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => 4,
            };
            assert_eq!(BINS[usize::from(base)], bin);
        }
    }
}
