//! `DepthOfCoverage`: how deep the reads lie over a reference.
//!
//! The tool writes a family of files rather than one, and which of them appear is decided by four
//! `omit` arguments and the partitions rather than by the data. Every count is made per READ GROUP
//! (`CoverageUtils.getBaseCountsByReadGroup`) and then summed into each requested partition
//! (`getBaseCountsByPartition`): sample, read group, library, platform, centre and their products.
//!
//! [`Coverage`] is `DepthOfCoverage` itself as a `LocusWalkerByInterval`: it is handed every locus
//! of the traversal in order and keeps the per-locus table, the whole-traversal statistics and one
//! statistics store per `-L` interval and per gene, which it closes the way the walker does.
//! Reading the BAM and the reference is the runner's.

use std::fmt::Write as _;

/// One read, reduced to what the counter reads off it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Read {
    pub name: String,
    /// The read's `RG`, which is what the counter partitions by.
    pub read_group: String,
    pub contig: String,
    pub start: i32,
    pub bases: Vec<u8>,
    pub base_qualities: Vec<i32>,
    /// The cigar as `(operator, length)`, `M I D N S H P = X`; empty reads as all `M`.
    pub cigar: Vec<(u8, u32)>,
    /// `(reverse strand, adaptor boundary)` where `ReadUtils.isBaseInsideAdaptor` applies to the
    /// read: `LocusIteratorByState` leaves a position on or before the boundary of a reverse read,
    /// or on or after it on a forward one, out of the pileup.
    pub adaptor: Option<(bool, i32)>,
}

/// What a read holds at one reference position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Element {
    Base(u8, i32),
    Deletion,
}

impl Read {
    /// The read's elements over the reference: `M = X` carry a base, `D N` cover positions
    /// without one, and `I S` consume read bases only.
    fn elements(&self) -> Vec<(u8, u32)> {
        if self.cigar.is_empty() {
            return vec![(b'M', self.bases.len() as u32)];
        }
        self.cigar.clone()
    }

    /// The last reference position the read covers.
    pub fn end(&self) -> i32 {
        let span: u32 = self
            .elements()
            .iter()
            .filter(|(op, _)| b"MDN=X".contains(op))
            .map(|(_, length)| length)
            .sum();
        self.start + span as i32 - 1
    }

    /// The element `LocusIteratorByState` puts in the pileup at one position: a base, a deletion
    /// (which the walker keeps only under `--include-deletions`), or nothing for an `N` skip, a
    /// position off the read or one inside the adaptor.
    pub fn element(&self, position: i32) -> Option<Element> {
        match self.adaptor {
            Some((true, boundary)) if position <= boundary => return None,
            Some((false, boundary)) if position >= boundary => return None,
            _ => {}
        }
        let (mut reference, mut offset) = (self.start, 0usize);
        for (op, length) in self.elements() {
            let length = length as i32;
            let here = (reference..reference + length).contains(&position);
            match op {
                b'M' | b'=' | b'X' => {
                    if here {
                        let at = offset + (position - reference) as usize;
                        return Some(Element::Base(
                            *self.bases.get(at)?,
                            *self.base_qualities.get(at)?,
                        ));
                    }
                    reference += length;
                    offset += length as usize;
                }
                b'I' | b'S' => offset += length as usize,
                b'D' if here => return Some(Element::Deletion),
                b'N' if here => return None,
                b'D' | b'N' => reference += length,
                _ => {}
            }
        }
        None
    }

    /// The base and its quality at one reference position, if the read has a base there.
    pub fn at(&self, position: i32) -> Option<(u8, i32)> {
        match self.element(position)? {
            Element::Base(base, quality) => Some((base, quality)),
            Element::Deletion => None,
        }
    }
}

/// `MIN_BASE_QUALITY` and `MAX_BASE_QUALITY`, and the byte range the argument itself enforces.
pub const DEFAULT_MIN_BASE_QUALITY: i32 = 0;
pub const DEFAULT_MAX_BASE_QUALITY: i32 = 127;
pub const BASE_QUALITY_MIN: i32 = 0;
pub const BASE_QUALITY_MAX: i32 = 127;

/// A base counts when its quality is within BOTH bounds: the ceiling is a filter no other coverage
/// tool has. A deletion passes whatever its quality (`elementWithinQualRange`).
pub fn base_counts(quality: i32, minimum: i32, maximum: i32) -> bool {
    quality >= minimum && quality <= maximum
}

/// `BaseUtils.BASES_EXTENDED`: the six slots of a count, in the order the base-count field writes
/// them. Anything that is not one of the four bases is an `N` (`basesAreEqual(N, b)` holds for
/// every non-`ACGT` byte).
pub const BASE_COUNT_ORDER: &[u8] = b"ACGTND";

/// One read group of the header, with the fields the partitions read.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ReadGroup {
    pub id: String,
    pub sample: Option<String>,
    pub library: Option<String>,
    pub platform: Option<String>,
    pub center: Option<String>,
}

/// `DoCOutputType.Partition`, in declaration order, which is the order an `EnumSet` iterates.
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

/// `CoverageUtils.getTypeID`. A missing field is Java's `null`, which concatenation spells out.
// shortcut: a missing field on its own (library, platform, centre) becomes "null" where GATK sorts a
// null and fails; upgrade if a read group without those tags has to be measured.
pub fn partition_id(group: &ReadGroup, partition: &str) -> String {
    let field = |value: &Option<String>| value.clone().unwrap_or_else(|| "null".to_string());
    let (sm, pl, cn) = (
        field(&group.sample),
        field(&group.platform),
        field(&group.center),
    );
    match partition {
        "sample" => sm,
        "readgroup" => format!("{sm}_rg_{}", group.id),
        "library" => field(&group.library),
        "center" => cn,
        "platform" => pl,
        "sample_by_center" => format!("{sm}_cn_{cn}"),
        "sample_by_platform" => format!("{sm}_pl_{pl}"),
        _ => format!("{sm}_pl_{pl}_cn_{cn}"),
    }
}

/// `DoCOutputType.getFilePath`'s name for a partition.
pub fn file_partition_name(partition: &str) -> &str {
    if partition == "readgroup" {
        "read_group"
    } else {
        partition
    }
}

/// The requested partitions in `EnumSet` order, each with its sorted identifiers
/// (`makeGlobalIdentifierMap`) and the identifier each read group counts into.
#[derive(Debug, Clone)]
pub struct Partitioning {
    pub partitions: Vec<&'static str>,
    pub ids: Vec<Vec<String>>,
    /// `[partition][read group]`: the index of the group's identifier in `ids[partition]`.
    group_id: Vec<Vec<usize>>,
}

impl Partitioning {
    pub fn new(groups: &[ReadGroup], requested: &[String]) -> Partitioning {
        let partitions: Vec<&'static str> = PARTITIONS
            .iter()
            .copied()
            .filter(|p| requested.iter().any(|r| r == p))
            .collect();
        let mut ids = Vec::new();
        let mut group_id = Vec::new();
        for partition in &partitions {
            // The sample partition reads `getSamplesFromHeader`, which skips a group without SM.
            let mut names: Vec<String> = groups
                .iter()
                .filter(|g| *partition != "sample" || g.sample.is_some())
                .map(|g| partition_id(g, partition))
                .collect();
            names.sort();
            names.dedup();
            group_id.push(
                groups
                    .iter()
                    .map(|g| {
                        let id = partition_id(g, partition);
                        names.iter().position(|n| *n == id).unwrap_or(usize::MAX)
                    })
                    .collect(),
            );
            ids.push(names);
        }
        Partitioning {
            partitions,
            ids,
            group_id,
        }
    }

    /// Per-read-group counts summed into each partition's identifiers.
    pub fn aggregate(&self, by_group: &[[i32; 6]]) -> Vec<Vec<[i32; 6]>> {
        self.ids
            .iter()
            .zip(&self.group_id)
            .map(|(ids, group_id)| {
                let mut out = vec![[0; 6]; ids.len()];
                for (group, counts) in by_group.iter().enumerate() {
                    if let Some(slot) = out.get_mut(group_id[group]) {
                        for (a, b) in slot.iter_mut().zip(counts) {
                            *a += b;
                        }
                    }
                }
                out
            })
            .collect()
    }
}

/// Every position of `[start, end]` on `contig`, with the pileup counted per read group
/// (`[A, C, G, T, N, D]` each), in order. A read whose group is not in `groups` is not counted.
#[allow(clippy::too_many_arguments)]
pub fn for_each_locus(
    reads: &[Read],
    groups: &[ReadGroup],
    contig: &str,
    start: i32,
    end: i32,
    deletions: bool,
    minimum: i32,
    maximum: i32,
    mut each: impl FnMut(i32, &[[i32; 6]]),
) {
    let mut pending: Vec<(i32, i32, usize, usize)> = reads
        .iter()
        .enumerate()
        .filter(|(_, read)| read.contig == contig)
        .filter_map(|(index, read)| {
            let group = groups.iter().position(|g| g.id == read.read_group)?;
            let read_end = read.end();
            (read_end >= start && read.start <= end).then_some((read.start, read_end, index, group))
        })
        .collect();
    pending.sort_by_key(|entry| entry.0);
    let mut next = 0;
    let mut active: Vec<(i32, i32, usize, usize)> = Vec::new();
    let mut counts = vec![[0i32; 6]; groups.len()];
    for position in start..=end {
        while next < pending.len() && pending[next].0 <= position {
            active.push(pending[next]);
            next += 1;
        }
        active.retain(|entry| entry.1 >= position);
        counts.iter_mut().for_each(|c| *c = [0; 6]);
        for &(_, _, index, group) in &active {
            let slot = match reads[index].element(position) {
                Some(Element::Base(base, quality)) if base_counts(quality, minimum, maximum) => {
                    BASE_COUNT_ORDER[..4]
                        .iter()
                        .position(|b| *b == base.to_ascii_uppercase())
                        .unwrap_or(4)
                }
                Some(Element::Deletion) if deletions => 5,
                _ => continue,
            };
            counts[group][slot] += 1;
        }
        each(position, &counts);
    }
}

/// `DecimalFormat("0.0…")` with `RoundingMode.HALF_UP`, which rounds the double's EXACT value:
/// `2.675` is below its tie and prints `2.67`, `0.125` is a tie and prints `0.13`. Rust's own
/// `{:.N}` differs only on an exact tie, which it sends to the even side.
pub fn decimal(value: f64, places: usize) -> String {
    if value.is_finite() && value != 0.0 {
        let bits = value.abs().to_bits();
        let (exponent, fraction) = ((bits >> 52) as i32, bits & ((1 << 52) - 1));
        let (mantissa, power) = if exponent == 0 {
            (fraction, -1074)
        } else {
            (fraction | 1 << 52, exponent - 1075)
        };
        // A tie is `value * 2 * 10^places` an odd integer, which is the mantissa's trailing zeros
        // exactly cancelling the power of two (five to any power is odd).
        if mantissa.trailing_zeros() as i32 + power + 1 + places as i32 == 0 {
            let away = if value > 0.0 {
                value.next_up()
            } else {
                value.next_down()
            };
            return format!("{away:.places$}");
        }
    }
    format!("{value:.places$}")
}

/// opencsv's `writeNext(line, false)`: a field is quoted only when it holds the separator, a
/// quote or a line break.
pub fn csv_line(fields: &[String]) -> String {
    let mut out = String::new();
    for (index, field) in fields.iter().enumerate() {
        if index > 0 {
            out.push(',');
        }
        if field.contains([',', '"', '\n', '\r']) {
            out.push('"');
            out.push_str(&field.replace('"', "\"\""));
            out.push('"');
        } else {
            out.push_str(field);
        }
    }
    out.push('\n');
    out
}

/// The per-locus table's header (`writePerLocusDepthOutputSummaryHeader`).
pub fn per_locus_header(partitioning: &Partitioning, print_base_counts: bool) -> String {
    let mut columns = vec!["Locus".to_string(), "Total_Depth".to_string()];
    for partition in &partitioning.partitions {
        columns.push(format!("Average_Depth_{partition}"));
    }
    for ids in &partitioning.ids {
        for id in ids {
            columns.push(format!("Depth_for_{id}"));
            if print_base_counts {
                columns.push(format!("{id}_base_counts"));
            }
        }
    }
    csv_line(&columns)
}

/// `getBaseCountsString`: every pair followed by a space but the sixth, so without the `D` pair
/// the field ends with one.
fn base_counts_field(counts: &[i32; 6], include_deletions: bool) -> String {
    let mut text = String::new();
    for (at, base) in BASE_COUNT_ORDER.iter().enumerate() {
        if include_deletions || at != 5 {
            let _ = write!(text, "{}:{}", *base as char, counts[at]);
            if at < 5 {
                text.push(' ');
            }
        }
    }
    text
}

/// One row of the per-locus table (`writePerLocusDepthSummary`). `Total_Depth` is summed over the
/// FIRST partition only, and each average divides it by that partition's identifier count.
pub fn per_locus_row(
    contig: &str,
    position: i32,
    counts: &[Vec<[i32; 6]>],
    partitioning: &Partitioning,
    print_base_counts: bool,
    include_deletions: bool,
) -> String {
    let depth = |c: &[i32; 6]| c.iter().map(|&n| i64::from(n)).sum::<i64>();
    let total: i64 = counts
        .first()
        .map(|ids| ids.iter().map(depth).sum())
        .unwrap_or(0);
    let mut fields = vec![format!("{contig}:{position}"), total.to_string()];
    for ids in &partitioning.ids {
        fields.push(decimal(total as f64 / ids.len() as f64, 2));
    }
    for ids in counts {
        for c in ids {
            fields.push(depth(c).to_string());
            if print_base_counts {
                fields.push(base_counts_field(c, include_deletions));
            }
        }
    }
    csv_line(&fields)
}

/// `CoverageUtils.calculateCoverageHistogramBinEndpoints`, or `None` for its `BadInput`.
// shortcut: Rust's log10/powf, not HotSpot's Math intrinsics; they can differ by an ulp, which only a
// floor landing on an integer would show. Upgrade if a non-default --start/--stop/--nBins row differs.
pub fn bin_endpoints(lower: i32, upper: i32, bins: i32) -> Option<Vec<i32>> {
    if bins > upper - lower || lower < 1 {
        return None;
    }
    let mut ends = vec![0; bins as usize + 1];
    ends[0] = lower;
    let scale = f64::from(upper - lower).log10() / f64::from(bins);
    for b in 1..bins as usize {
        let mut left = lower + 10f64.powf((b as f64 - 1.0) * scale).floor() as i32;
        while left <= ends[b - 1] {
            left += 1;
        }
        ends[b] = left;
    }
    ends[bins as usize] = upper;
    Some(ends)
}

/// `CoverageUtils.getQuantile`: the bin holding the `proportion` quantile.
pub fn quantile(histogram: &[i64], proportion: f64) -> usize {
    let total: i64 = histogram.iter().sum();
    let (mut counts, mut bin) = (0i64, -1i64);
    while (counts as f64) < proportion * total as f64 {
        counts += histogram[(bin + 1) as usize];
        bin += 1;
    }
    bin.max(0) as usize
}

/// `CoverageUtils.getPctBasesAbove`: NaN over an empty histogram, as Java's 0/0 is.
pub fn pct_above(histogram: &[i64], bin: usize) -> f64 {
    let below: i64 = histogram[..bin.min(histogram.len())].iter().sum();
    let above: i64 = histogram.iter().sum::<i64>() - below;
    100.0 * above as f64 / (above + below) as f64
}

/// `DepthOfCoverageStats` for one partition: a histogram and a total per identifier, and the
/// `>= X samples at >= Y depth` locus table when it is tabulated.
#[derive(Debug, Clone)]
pub struct Stats {
    pub endpoints: Vec<i32>,
    pub histograms: Vec<Vec<i64>>,
    pub totals: Vec<i64>,
    pub locus_counts: Option<Vec<Vec<i64>>>,
    pub loci: i64,
    pub total: i64,
}

impl Stats {
    pub fn new(endpoints: &[i32], samples: usize, locus_table: bool) -> Stats {
        let bins = endpoints.len() + 1;
        Stats {
            endpoints: endpoints.to_vec(),
            histograms: vec![vec![0; bins]; samples],
            totals: vec![0; samples],
            locus_counts: locus_table.then(|| vec![vec![0; bins]; samples]),
            loci: 0,
            total: 0,
        }
    }

    /// `update`, from each identifier's depth at one locus.
    pub fn update(&mut self, depths: &[i64]) {
        let mut at_least = vec![0usize; self.endpoints.len() + 1];
        for (sample, &depth) in depths.iter().enumerate() {
            self.totals[sample] += depth;
            self.total += depth;
            let bin = self
                .endpoints
                .iter()
                .position(|&end| depth < i64::from(end))
                .unwrap_or(self.endpoints.len());
            self.histograms[sample][bin] += 1;
            at_least[..=bin].iter_mut().for_each(|n| *n += 1);
        }
        if let Some(table) = &mut self.locus_counts {
            for (bin, &samples) in at_least.iter().enumerate() {
                for row in table.iter_mut().take(samples) {
                    row[bin] += 1;
                }
            }
        }
        self.loci += 1;
    }

    pub fn mean(&self, sample: usize) -> f64 {
        self.totals[sample] as f64 / self.loci as f64
    }

    pub fn total_mean(&self) -> f64 {
        self.total as f64 / self.loci as f64
    }

    /// `value2bin`: the first bin whose left end exceeds the value, else the LAST endpoint's
    /// index rather than the overflow bin.
    pub fn value_to_bin(&self, value: i32) -> usize {
        self.endpoints
            .iter()
            .position(|&end| end > value)
            .unwrap_or(self.endpoints.len() - 1)
    }

    /// `getCoverageProportions`: the share of loci at or above each bin.
    pub fn proportions(&self, sample: usize) -> Vec<f64> {
        let histogram = &self.histograms[sample];
        let mut out = vec![0.0; histogram.len()];
        let mut count = 0;
        for i in (0..histogram.len()).rev() {
            count += histogram[i];
            out[i] = count as f64 / self.loci as f64;
        }
        out
    }
}

/// `CoverageUtils.updateTargetTable`: one interval's medians into the `>= X samples at >= Y`
/// table.
pub fn update_target_table(table: &mut [Vec<i64>], stats: &Stats) {
    let mut at_least = vec![0usize; stats.endpoints.len() + 1];
    for histogram in &stats.histograms {
        at_least[..=quantile(histogram, 0.5)]
            .iter_mut()
            .for_each(|n| *n += 1);
    }
    for (bin, &samples) in at_least.iter().enumerate() {
        for row in table.iter_mut().take(samples) {
            row[bin] += 1;
        }
    }
}

/// `formatBin`.
fn format_bin(bins: &[i32], quartile: usize) -> String {
    match bins.get(quartile) {
        Some(bin) => bin.to_string(),
        None => format!(">{}", bins[bins.len() - 1]),
    }
}

/// `getIntervalSummaryHeader`.
pub fn summary_header(title: &str, ids: &[String], thresholds: &[i32]) -> String {
    let mut columns = vec![
        title.to_string(),
        "total_coverage".to_string(),
        "average_coverage".to_string(),
    ];
    for id in ids {
        for suffix in [
            "_total_cvg",
            "_mean_cvg",
            "_granular_Q1",
            "_granular_median",
            "_granular_Q3",
        ] {
            columns.push(format!("{id}{suffix}"));
        }
        for threshold in thresholds {
            columns.push(format!("{id}_%_above_{threshold}"));
        }
    }
    csv_line(&columns)
}

/// `printIntervalSummaryLine`: Q1, median and Q3 through `formatBin`, unclamped.
pub fn summary_row(name: &str, stats: &Stats, thresholds: &[i32]) -> String {
    let mut fields = vec![
        name.to_string(),
        stats.total.to_string(),
        decimal(stats.total_mean(), 2),
    ];
    for (sample, histogram) in stats.histograms.iter().enumerate() {
        fields.push(stats.totals[sample].to_string());
        fields.push(decimal(stats.mean(sample), 2));
        for proportion in [0.25, 0.5, 0.75] {
            fields.push(format_bin(
                &stats.endpoints,
                quantile(histogram, proportion),
            ));
        }
        for &threshold in thresholds {
            fields.push(decimal(
                pct_above(histogram, stats.value_to_bin(threshold)),
                1,
            ));
        }
    }
    csv_line(&fields)
}

/// `printIntervalTable`, for the interval and gene statistics files.
pub fn target_table(table: &[Vec<i64>], endpoints: &[i32]) -> String {
    let mut columns = vec!["Number_of_sources".to_string(), "depth>=0".to_string()];
    for end in &endpoints[..table[0].len() - 1] {
        columns.push(format!("depth>={end}"));
    }
    let mut out = csv_line(&columns);
    for (row, counts) in table.iter().enumerate() {
        let mut fields = vec![format!("At_least_{}_samples", row + 1)];
        fields.extend(counts.iter().map(|n| n.to_string()));
        out.push_str(&csv_line(&fields));
    }
    out
}

/// `outputPerSampleCumulativeStatisticsForPartition`: the histogram of every identifier.
pub fn cumulative_statistics(stats: &Stats, ids: &[String]) -> String {
    let ends = &stats.endpoints;
    let mut columns = vec![
        "Source_of_reads".to_string(),
        format!("from_0_to_{})", ends[0]),
    ];
    for pair in ends.windows(2) {
        columns.push(format!("from_{}_to_{})", pair[0], pair[1]));
    }
    columns.push(format!("from_{}_to_inf", ends[ends.len() - 1]));
    let mut out = csv_line(&columns);
    for (id, histogram) in ids.iter().zip(&stats.histograms) {
        let mut fields = vec![format!("sample_{id}")];
        fields.extend(histogram.iter().map(|n| n.to_string()));
        out.push_str(&csv_line(&fields));
    }
    out
}

/// `outputCumulativeSummaryForPartition`: Q3, median, Q1 in that order, each clamped out of the
/// overflow bin, then a `Total` row filled with `N/A`.
pub fn cumulative_summary(stats: &Stats, ids: &[String], thresholds: &[i32]) -> String {
    let mut columns: Vec<String> = [
        "sample_id",
        "total",
        "mean",
        "granular_third_quartile",
        "granular_median",
        "granular_first_quartile",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    columns.extend(thresholds.iter().map(|t| format!("%_bases_above_{t}")));
    let width = columns.len();
    let mut out = csv_line(&columns);
    for (sample, id) in ids.iter().enumerate() {
        let histogram = &stats.histograms[sample];
        let clamp = |q: usize| if q == histogram.len() - 1 { q - 1 } else { q };
        let mut fields = vec![
            id.clone(),
            stats.totals[sample].to_string(),
            decimal(stats.mean(sample), 2),
        ];
        for proportion in [0.75, 0.5, 0.25] {
            fields.push(stats.endpoints[clamp(quantile(histogram, proportion))].to_string());
        }
        for &threshold in thresholds {
            fields.push(decimal(
                pct_above(histogram, stats.value_to_bin(threshold)),
                1,
            ));
        }
        out.push_str(&csv_line(&fields));
    }
    let mut total = vec![
        "Total".to_string(),
        stats.total.to_string(),
        decimal(stats.total_mean(), 2),
    ];
    total.resize(width, "N/A".to_string());
    out.push_str(&csv_line(&total));
    out
}

/// `outputPerLocusCumulativeSummaryAndStatistics`: the counts and the proportions files.
pub fn cumulative_coverage(stats: &Stats, ids: &[String], partition: &str) -> (String, String) {
    let mut columns = vec![
        file_partition_name(partition).to_string(),
        "gte_0".to_string(),
    ];
    columns.extend(stats.endpoints.iter().map(|e| format!("gte_{e}")));
    let (mut counts, mut proportions) = (csv_line(&columns), csv_line(&columns));
    for (row, values) in stats.locus_counts.iter().flatten().enumerate() {
        let mut fields = vec![format!("NSamples_{}", row + 1)];
        fields.extend(values.iter().map(|n| n.to_string()));
        counts.push_str(&csv_line(&fields));
    }
    for (sample, id) in ids.iter().enumerate() {
        let mut fields = vec![id.clone()];
        fields.extend(stats.proportions(sample).iter().map(|p| decimal(*p, 2)));
        proportions.push_str(&csv_line(&fields));
    }
    (counts, proportions)
}

/// The arguments that shape what [`Coverage`] writes.
#[derive(Debug, Clone, Default)]
pub struct Options {
    pub omissions: Omissions,
    pub print_base_counts: bool,
    pub include_deletions: bool,
    pub thresholds: Vec<i32>,
    pub endpoints: Vec<i32>,
}

/// One transcript of a `--calculate-coverage-over-genes` file, as `RefSeqCodec.decode` reads it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Gene {
    pub name: String,
    pub contig: String,
    pub start: i32,
    pub end: i32,
    /// 1-based, inclusive.
    pub exons: Vec<(i32, i32)>,
}

impl Gene {
    /// `RefSeqFeature.contains`: a locus counts toward the gene only on an exon.
    pub fn contains(&self, position: i32) -> bool {
        if self.exons.is_empty() {
            return (self.start..=self.end).contains(&position);
        }
        self.exons
            .iter()
            .any(|&(start, end)| (start..=end).contains(&position))
    }

    /// `getTotalExonLength`.
    pub fn total_exon_length(&self) -> i64 {
        if self.exons.is_empty() {
            return i64::from(self.end - self.start + 1);
        }
        self.exons
            .iter()
            .map(|&(start, end)| i64::from(end - start + 1))
            .sum()
    }
}

/// `RefSeqCodec.decode` over a whole file: `#` lines are skipped, and so is a transcript whose
/// coding start is past its coding end (a non-coding `NR_` one). A refusal is the Java class, or
/// `user` for a `UserException.MalformedFile`, and its message.
pub fn parse_refseq(text: &str) -> Result<Vec<Gene>, (&'static str, String)> {
    let malformed = |message: String| ("user", format!("Unknown file is malformed: {message}"));
    let mut genes = Vec::new();
    for line in text.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 16 {
            return Err((
                "htsjdk.tribble.TribbleException",
                format!(
                    "RefSeq (decode) : Unable to parse line -> {line}, we expected at least 16 \
                     columns, we saw {}",
                    fields.len()
                ),
            ));
        }
        let number = |text: &str| {
            text.parse::<i32>().map_err(|_| {
                (
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{text}\""),
                )
            })
        };
        if fields[3] != "+" && fields[3] != "-" {
            return Err(malformed(format!(
                "Expected strand symbol (+/-), found: {} for line={line}",
                fields[3]
            )));
        }
        if number(fields[6])? + 1 > number(fields[7])? {
            continue;
        }
        // Java's `split` drops the trailing empty field the list's last comma leaves.
        let list = |text: &str| -> Vec<String> {
            let mut parts: Vec<String> = text.split(',').map(str::to_string).collect();
            while parts.len() > 1 && parts.last().is_some_and(|p| p.is_empty()) {
                parts.pop();
            }
            parts
        };
        let (starts, ends, frames) = (list(fields[9]), list(fields[10]), list(fields[15]));
        if starts.len() != ends.len() {
            return Err(malformed(format!(
                "Data format error: numbers of exon start and stop positions differ for line={line}"
            )));
        }
        if starts.len() != frames.len() {
            return Err(malformed(format!(
                "Data format error: numbers of exons and exon frameshifts differ for line={line}"
            )));
        }
        let mut exons = Vec::new();
        for (start, end) in starts.iter().zip(&ends) {
            exons.push((number(start)? + 1, number(end)?));
        }
        genes.push(Gene {
            name: fields[12].to_string(),
            contig: fields[2].to_string(),
            start: number(fields[4])? + 1,
            end: number(fields[5])?,
            exons,
        });
    }
    Ok(genes)
}

/// An interval or a gene `getIntervalObjectsToQueryOver` hands the walker.
#[derive(Debug, Clone)]
struct Target {
    contig: String,
    start: i32,
    end: i32,
    /// The `SimpleInterval.hashCode` that places it in the walker's `HashSet`.
    hash: i32,
    gene: Option<Gene>,
    stores: Vec<Stats>,
}

/// `String.hashCode`.
fn java_string_hash(text: &str) -> i32 {
    text.encode_utf16().fold(0i32, |h, unit| {
        h.wrapping_mul(31).wrapping_add(i32::from(unit))
    })
}

/// `SimpleInterval.hashCode`.
pub fn simple_interval_hash(contig: &str, start: i32, end: i32) -> i32 {
    start
        .wrapping_mul(31)
        .wrapping_add(end)
        .wrapping_mul(31)
        .wrapping_add(java_string_hash(contig))
}

/// The order a fresh `java.util.HashSet` of this size iterates entries with these hash codes:
/// by bucket of the final table, and in insertion order within one.
// shortcut: a bucket of eight or more entries becomes a tree in Java and iterates differently;
// upgrade if that many intervals close at one locus with colliding hashes.
pub fn java_hash_set_order(hashes: &[i32], set_size: usize) -> Vec<usize> {
    let mut capacity = 16usize;
    while set_size * 4 > capacity * 3 {
        capacity *= 2;
    }
    let mut order: Vec<usize> = (0..hashes.len()).collect();
    order.sort_by_key(|&i| {
        let h = hashes[i] as u32;
        (((h ^ (h >> 16)) as usize) & (capacity - 1), i)
    });
    order
}

/// `DepthOfCoverage` as the locus walker drives it.
#[derive(Clone)]
pub struct Coverage {
    options: Options,
    partitioning: Partitioning,
    traversal: Vec<Stats>,
    targets: Vec<Target>,
    /// The targets overlapping the previous locus, in insertion order (by start then end).
    previous: Vec<usize>,
    contig: Option<String>,
    next_target: usize,
    /// A store per partition, without the locus table nothing reads off an interval.
    empty_stores: Vec<Stats>,
    per_locus: String,
    interval_summaries: Vec<String>,
    interval_tables: Vec<Option<Vec<Vec<i64>>>>,
    /// The sample partition's index, when a gene list was given.
    gene_partition: Option<usize>,
    gene_summary: String,
    gene_table: Option<Vec<Vec<i64>>>,
    omit_partially_covered_genes: bool,
}

impl Coverage {
    /// `onTraversalStart`, with the `-L` intervals unmerged and sorted
    /// (`getIntervalsWithoutMerging`) as `(contig, start, end)`. Equal intervals are one object
    /// to the walker's `HashSet` and map, so they are one target. `genes` is `Some` when a gene
    /// list was given, which needs the sample partition.
    pub fn new(
        options: Options,
        partitioning: Partitioning,
        intervals: &[(String, i32, i32)],
        genes: Option<(Vec<Gene>, bool)>,
    ) -> Coverage {
        let stores = |locus_table| {
            partitioning
                .ids
                .iter()
                .map(|ids| Stats::new(&options.endpoints, ids.len(), locus_table))
                .collect::<Vec<_>>()
        };
        let traversal = stores(!options.omissions.locus_table);
        let mut targets: Vec<Target> = Vec::new();
        for (contig, start, end) in intervals {
            if !targets
                .iter()
                .any(|t| t.contig == *contig && t.start == *start && t.end == *end)
            {
                targets.push(Target {
                    contig: contig.clone(),
                    start: *start,
                    end: *end,
                    hash: simple_interval_hash(contig, *start, *end),
                    gene: None,
                    stores: Vec::new(),
                });
            }
        }
        let gene_partition = genes
            .as_ref()
            .and_then(|_| partitioning.partitions.iter().position(|p| *p == "sample"));
        let (genes, omit_partially_covered_genes) = genes.unwrap_or_default();
        // shortcut: transcripts the walker closes at one locus come out in its HashSet's order,
        // which for a RefSeqFeature is the JVM's identity hash; this writes them in the order of
        // their start, then the file's. broadinstitute/gatk#9647 makes GATK's order the gene
        // list's; switch to plain file order once it is in a release.
        for gene in genes {
            targets.push(Target {
                contig: gene.contig.clone(),
                start: gene.start,
                end: gene.end,
                hash: 0,
                gene: Some(gene),
                stores: Vec::new(),
            });
        }
        let gene_summary = gene_partition
            .map(|p| summary_header("Gene", &partitioning.ids[p], &options.thresholds))
            .unwrap_or_default();
        let mut per_locus = String::new();
        if !options.omissions.depth_output_at_each_base {
            per_locus = per_locus_header(&partitioning, options.print_base_counts);
        }
        let interval_summaries = partitioning
            .ids
            .iter()
            .map(|ids| summary_header("Target", ids, &options.thresholds))
            .collect();
        let interval_tables = vec![None; partitioning.partitions.len()];
        targets.sort_by(|a, b| (&a.contig, a.start, a.end).cmp(&(&b.contig, b.start, b.end)));
        Coverage {
            empty_stores: stores(false),
            traversal,
            targets,
            previous: Vec::new(),
            contig: None,
            next_target: 0,
            per_locus,
            interval_summaries,
            interval_tables,
            gene_partition,
            gene_summary,
            gene_table: None,
            omit_partially_covered_genes,
            options,
            partitioning,
        }
    }

    /// One locus of the traversal. `counts` is the per-read-group pileup, or `None` where the
    /// reference base is not a regular one: such a locus still opens and closes intervals
    /// (`LocusWalkerByInterval.apply` runs first) but is not counted.
    pub fn locus(&mut self, contig: &str, position: i32, counts: Option<&[[i32; 6]]>) {
        if self.contig.as_deref() != Some(contig) {
            self.contig = Some(contig.to_string());
            self.next_target = 0;
        }
        let mut current: Vec<usize> = self
            .previous
            .iter()
            .copied()
            .filter(|&t| self.targets[t].contig == contig && self.targets[t].end >= position)
            .collect();
        while self.next_target < self.targets.len() {
            let target = &self.targets[self.next_target];
            if target.contig == contig && target.start > position {
                break;
            }
            if target.contig == contig && target.end >= position {
                current.push(self.next_target);
                self.targets[self.next_target].stores = self.empty_stores.clone();
            }
            self.next_target += 1;
        }
        if current != self.previous {
            let previous = std::mem::take(&mut self.previous);
            self.close(&previous, &current);
        }
        let Some(counts) = counts else {
            self.previous = current;
            return;
        };
        let by_partition = self.partitioning.aggregate(counts);
        if !self.options.omissions.depth_output_at_each_base {
            self.per_locus.push_str(&per_locus_row(
                contig,
                position,
                &by_partition,
                &self.partitioning,
                self.options.print_base_counts,
                self.options.include_deletions,
            ));
        }
        let depths: Vec<Vec<i64>> = by_partition
            .iter()
            .map(|ids| {
                ids.iter()
                    .map(|c| {
                        let slots = if self.options.include_deletions { 6 } else { 5 };
                        c[..slots].iter().map(|&n| i64::from(n)).sum()
                    })
                    .collect()
            })
            .collect();
        for (stats, depths) in self.traversal.iter_mut().zip(&depths) {
            stats.update(depths);
        }
        for &t in &current {
            let target = &mut self.targets[t];
            if target
                .gene
                .as_ref()
                .is_some_and(|gene| !gene.contains(position))
            {
                continue;
            }
            for (stats, depths) in target.stores.iter_mut().zip(&depths) {
                stats.update(depths);
            }
        }
        self.previous = current;
    }

    /// `onIntervalEnd` for every target of `previous` that `current` no longer holds, in the
    /// order the walker's `HashSet` iterates them.
    fn close(&mut self, previous: &[usize], current: &[usize]) {
        let hashes: Vec<i32> = previous.iter().map(|&t| self.targets[t].hash).collect();
        for i in java_hash_set_order(&hashes, previous.len()) {
            let t = previous[i];
            if current.contains(&t) {
                continue;
            }
            let target = &self.targets[t];
            if let Some(gene) = &target.gene {
                let Some(p) = self.gene_partition else {
                    continue;
                };
                let stats = &target.stores[p];
                if !self.omit_partially_covered_genes || gene.total_exon_length() <= stats.loci {
                    self.gene_summary.push_str(&summary_row(
                        &gene.name,
                        stats,
                        &self.options.thresholds,
                    ));
                    let table = self.gene_table.get_or_insert_with(|| {
                        vec![vec![0; stats.endpoints.len() + 1]; stats.histograms.len()]
                    });
                    update_target_table(table, stats);
                }
                continue;
            }
            if self.options.omissions.interval_statistics {
                continue;
            }
            let name = format!("{}:{}-{}", target.contig, target.start, target.end);
            for (p, stats) in target.stores.iter().enumerate() {
                self.interval_summaries[p].push_str(&summary_row(
                    &name,
                    stats,
                    &self.options.thresholds,
                ));
                let table = self.interval_tables[p].get_or_insert_with(|| {
                    vec![vec![0; stats.endpoints.len() + 1]; stats.histograms.len()]
                });
                update_target_table(table, stats);
            }
        }
    }

    /// `onTraversalSuccess`: every file the arguments ask for, as `(suffix, contents)`, the
    /// per-locus table's suffix being the empty one.
    pub fn finish(mut self) -> Vec<(String, String)> {
        let previous = std::mem::take(&mut self.previous);
        self.close(&previous, &[]);
        let options = &self.options;
        let mut files = Vec::new();
        if !options.omissions.depth_output_at_each_base {
            files.push((String::new(), std::mem::take(&mut self.per_locus)));
        }
        if self.gene_partition.is_some() {
            files.push((
                ".sample_gene_summary".to_string(),
                std::mem::take(&mut self.gene_summary),
            ));
            let table = self
                .gene_table
                .as_ref()
                .map(|table| target_table(table, &options.endpoints))
                .unwrap_or_default();
            files.push((".sample_gene_statistics".to_string(), table));
        }
        for (p, partition) in self.partitioning.partitions.iter().enumerate() {
            let name = file_partition_name(partition);
            let ids = &self.partitioning.ids[p];
            let stats = &self.traversal[p];
            if !options.omissions.interval_statistics {
                files.push((
                    format!(".{name}_interval_summary"),
                    self.interval_summaries[p].clone(),
                ));
                let table = self.interval_tables[p]
                    .as_ref()
                    .map(|table| target_table(table, &options.endpoints))
                    .unwrap_or_default();
                files.push((format!(".{name}_interval_statistics"), table));
            }
            if !options.omissions.per_sample_statistics {
                files.push((
                    format!(".{name}_statistics"),
                    cumulative_statistics(stats, ids),
                ));
                files.push((
                    format!(".{name}_summary"),
                    cumulative_summary(stats, ids, &options.thresholds),
                ));
            }
            if !options.omissions.locus_table {
                let (counts, proportions) = cumulative_coverage(stats, ids, partition);
                files.push((format!(".{name}_cumulative_coverage_counts"), counts));
                files.push((
                    format!(".{name}_cumulative_coverage_proportions"),
                    proportions,
                ));
            }
        }
        files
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

/// The suffixes a sample-partitioned run without a gene list writes, sorted the way the dump
/// sorts them.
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
