//! `DepthOfCoverage`: how deep the reads lie over a reference.
//!
//! The tool writes a family of files rather than one, and which of them appear is decided by four
//! `omit` arguments rather than by the data. The partition is the SAMPLE unless `--partition-type`
//! says otherwise, so by default read groups collapse
//! into one column each.
//!
//! Reading the BAM and the intervals is not ported. Which bases are counted, how they are counted
//! and which files a set of arguments produces are.
//!
//! The reference is `org.broadinstitute.hellbender.tools.walkers.coverage.DepthOfCoverage` with
//! `CoverageUtils` and `CoverageOutputWriter` (GATK 4.7.0.0; `DepthOfCoverage.java` is unchanged
//! since 4.6.2.0).
//!
//! # What the reference does that this port leaves out
//!
//! `apply` counts a locus only when
//! `includeRefNBases || (hasReference() && BaseUtils.isRegularBase(referenceContext.getBase()))`,
//! so by default a locus whose reference base is `N` writes no row. [`per_locus`] takes no
//! reference and writes a row for every position. Deletions (`e.isDeletion()`, which pass the
//! quality filter whatever their quality) are not modelled either, because only `M` cigars are.
//!
//! # Reading this file without reading Rust
//!
//! - `Option<T>` is "a value or nothing" (`Some(x)` or `None`).
//!   `let Some(x) = y else { continue; }` unwraps it or skips to the next loop iteration.
//! - `Result<(), CoverageError>` is "nothing, or an error"; `Err(..)` models the exception.
//! - `&[T]` is a borrowed, read-only view of a list; `Vec<T>` is an owned, growable list.
//! - `(a..=b)` is the closed range `a` to `b` inclusive; `.map(..).collect()` turns it into a
//!   list, as a Java stream would.
//! - `[i32; 5]` is a fixed-length array of five `int`s; `vec![x; n]` is a list of `n` copies.
//! - `x as usize`, `x as i32`, `x as f64` are casts. `i8` is Java's `byte`, `i64` is `long`.
//! - `|x| ..` is a closure, Java's lambda. `impl IntoIterator<Item = T>` takes anything that can
//!   be walked once, a list or a lazy iterator, as an `Iterable<T>` parameter would.
//! - `std::ops::Range<usize>` is `start..end` with the end excluded: here, the columns of one
//!   partition inside a locus's columns.
//! - `.partition(test)` splits a list in two by a test, each half keeping the original order.
//! - The one `HashMap` here, in [`track`], is only looked up and sorted per key, never walked
//!   into the output, so its iteration order cannot reach a file.

/// One read, reduced to what the counter reads off it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Read {
    /// The read name, which no count reads.
    pub name: String,
    /// The read group's SAMPLE, which is what the counter partitions by.
    pub sample: String,
    /// The contig the read is aligned to.
    pub contig: String,
    /// The 1-based alignment start.
    pub start: i32,
    /// The read bases, one per reference position under an all-`M` cigar.
    pub bases: Vec<u8>,
    /// The base qualities, parallel to `bases`.
    pub base_qualities: Vec<i32>,
}

/// The two lookups [`per_locus`] makes on a read.
impl Read {
    /// The last reference position the read covers, for an all-`M` read. The runner counts off the
    /// engine's pileup instead, which reads the cigar.
    pub fn end(&self) -> i32 {
        // Closed at both ends, so a read of one base ends where it starts.
        self.start + self.bases.len() as i32 - 1
    }

    /// The base and its quality at one reference position, if the read covers it.
    pub fn at(&self, position: i32) -> Option<(u8, i32)> {
        if position < self.start || position > self.end() {
            return None;
        }
        // The range check above makes the difference non-negative, so the cast to an index is
        // safe.
        let offset = (position - self.start) as usize;
        Some((self.bases[offset], self.base_qualities[offset]))
    }
}

/// `MIN_BASE_QUALITY` and `MAX_BASE_QUALITY`, and the byte range the argument itself enforces.
///
/// ```java
/// @Argument(fullName = "min-base-quality",
///         doc = "Minimum quality of bases to count towards depth",
///         optional = true, minValue = 0, maxValue = Byte.MAX_VALUE)
/// private byte minBaseQuality = 0;
/// ```
///
/// (The annotation is one line in the reference, wrapped here.)
///
/// `--max-base-quality` is declared the same way with a default of `Byte.MAX_VALUE`.
pub const DEFAULT_MIN_BASE_QUALITY: i32 = 0;
/// `maxBaseQuality = Byte.MAX_VALUE`.
pub const DEFAULT_MAX_BASE_QUALITY: i32 = 127;
/// The `minValue = 0` of both quality arguments.
pub const BASE_QUALITY_MIN: i32 = 0;
/// The `maxValue = Byte.MAX_VALUE` of both quality arguments.
pub const BASE_QUALITY_MAX: i32 = 127;

/// A base counts when its quality is within BOTH bounds: the ceiling is a filter no other coverage
/// tool has.
///
/// `CoverageUtils.elementWithinQualRange`, without its deletion clause:
///
/// ```java
/// return ( e.getQual() >= minBaseQ && e.getQual() <= maxBaseQ || e.isDeletion() );
/// ```
pub fn base_counts(quality: i32, minimum: i32, maximum: i32) -> bool {
    quality >= minimum && quality <= maximum
}

/// The columns `--print-base-counts` breaks a depth into, in the order it writes them:
/// `BaseUtils.BASES_EXTENDED`, whose `D` is written only under `--include-deletions`.
pub const BASE_COUNT_ORDER: &[u8] = b"ACGTND";

/// One locus of the per-base table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Locus {
    /// The locus contig.
    pub contig: String,
    /// The 1-based locus position.
    pub position: i32,
    /// One entry per sample, in the order the samples are listed.
    pub depths: Vec<i32>,
    /// One `A: C: G: T: N: D:` breakdown per sample.
    pub base_counts: Vec<[i32; 6]>,
}

/// The two summary columns of a row of the per-sample table.
impl Locus {
    /// `tDepth`: the per-sample depths summed.
    pub fn total_depth(&self) -> i32 {
        self.depths.iter().sum()
    }

    /// `Average_Depth_sample`, which divides by the number of SAMPLES rather than by the number
    /// that carried anything:
    /// `(double) tDepth / identifiersByType.get(type).size()`.
    pub fn average_depth(&self) -> f64 {
        // With no sample the reference divides by zero, `(double) 0 / 0`, which is NaN; this
        // answers 0 instead. The runner writes its rows through [`per_locus_row_for`], not here.
        if self.depths.is_empty() {
            return 0.0;
        }
        // A double division, as the reference's cast of `tDepth` makes it.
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
    // Every position of the closed interval, each mapped to one row and collected into a list.
    // The closure body is the reference's per-locus `getBaseCountsByPartition`.
    (start..=end)
        .map(|position| {
            let mut depths = vec![0; samples.len()];
            let mut counts = vec![[0; 6]; samples.len()];
            for read in reads {
                // A read on another contig never covers this position.
                if read.contig != contig {
                    continue;
                }
                // `.position(..)` is the index of the first match, an `Option`: Java's `indexOf`
                // with `None` where Java would return -1.
                // A read whose sample is not listed counts nowhere.
                let Some(index) = samples.iter().position(|sample| *sample == read.sample) else {
                    continue;
                };
                // Only a read covering the position is in its pileup.
                let Some((base, quality)) = read.at(position) else {
                    continue;
                };
                // `elementWithinQualRange` without its deletion clause: no deletion reaches here.
                if !base_counts(quality, minimum_base_quality, maximum_base_quality) {
                    continue;
                }
                // `updateCounts`: one more read deep, and one more of its base in the breakdown.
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
///
/// The reference tests `basesAreEqual(N, base)` and then `simpleBaseToBaseIndex(base)`, whose map
/// gives `ACGT` and `acgt` their index and every other byte -1, the same as N's. The one other
/// entry, `*` counted as `A`, cannot be a read base from a BAM: the 4-bit code has no `*`.
fn base_index(base: u8) -> usize {
    // `BASE_COUNT_ORDER[..4]` is `ACGT`; the upper-casing is the map's lower-case entries.
    BASE_COUNT_ORDER[..4]
        .iter()
        .position(|expected| *expected == base.to_ascii_uppercase())
        .unwrap_or(4)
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
    // A field inside a concatenation: Java's `"" + null` is the four letters `null`.
    let get = |key: &str| field(key).unwrap_or_else(|| "null".to_string());
    // The arms that `return` answer the field alone, `None` where the reference's is `null`; the
    // others build a string and are never `None`.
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
        // `sample`. The reference's `default:` throws, but its enum has no other value, and
        // the runner passes only names from [`PARTITIONS`].
        _ => return field("SM"),
    })
}

/// `makeGlobalIdentifierMap` for one partition: the distinct ids, sorted by `String::compareTo`.
///
/// A `null` id is first in its `HashSet`, so with any other id beside it the sort hands it to
/// `compareTo` as the argument and throws; alone it is never compared, and its column is named
/// `null`.
pub fn sorted_ids(mut ids: Vec<Option<String>>) -> Result<Vec<String>, &'static str> {
    // `Option` orders `None` before every `Some`, which is where the `HashSet` iterates `null`:
    // its hash is 0, so it sits in bucket 0. `String` orders by UTF-8 bytes, which agrees with
    // `compareTo`'s UTF-16 units except for characters above U+FFFF against U+E000..=U+FFFF.
    ids.sort();
    // The `HashSet` holds each id once; sorted, the repeats are neighbours.
    ids.dedup();
    // `null` beside another id: the sort compares them and `compareTo(null)` throws the
    // helpful `NullPointerException` text below.
    if ids.len() > 1 && ids[0].is_none() {
        return Err("Cannot read field \"value\" because \"anotherString\" is null");
    }
    // A lone `null` survives the sort and names its column through string concatenation.
    Ok(ids
        .into_iter()
        .map(|id| id.unwrap_or_else(|| "null".to_string()))
        .collect())
}

/// One pileup element as the counter reads it: the columns its read group counts into, one per
/// partition, its base, quality and whether it is a deletion.
pub struct Element {
    /// The columns, one per partition that lists the read's group, as offsets into the locus's
    /// `depths`: the partitions' columns lie one after the other.
    pub columns: Vec<usize>,
    /// The read base at the locus, unread for a deletion.
    pub base: u8,
    /// The base quality, unread for a deletion: a deletion passes the filter whatever it is.
    pub quality: i32,
    /// `PileupElement.isDeletion()`: the read has a deletion over this locus.
    pub deletion: bool,
}

/// `CoverageUtils.getBaseCountsByPartition` over one locus's pileup, into `width` columns.
///
/// A deletion is in the pileup only under `--include-deletions`, and then it counts whatever its
/// quality, into `D` and into the depth.
pub fn count_pileup(
    contig: &str,
    position: i32,
    width: usize,
    elements: impl IntoIterator<Item = Element>,
    minimum_base_quality: i32,
    maximum_base_quality: i32,
) -> Locus {
    let mut depths = vec![0; width];
    let mut counts = vec![[0; 6]; width];
    for element in elements {
        // `elementWithinQualRange`: `qual >= minBaseQ && qual <= maxBaseQ || e.isDeletion()`.
        if !element.deletion
            && !base_counts(element.quality, minimum_base_quality, maximum_base_quality)
        {
            continue;
        }
        // `updateCounts`: a deletion is `D`, index 5 of `BASES_EXTENDED`; a base is its own.
        let at = if element.deletion {
            5
        } else {
            base_index(element.base)
        };
        // The reference counts per read group, then adds each group's counts into the id it has
        // under every partition (`getBaseCountsByPartition`). Adding the element to each of its
        // columns at once gives the same sums. The depth is the sum of all six counts, `D`
        // included, which is the writer's `MathUtils.sum(countsByID.get(sample))`.
        for column in element.columns {
            depths[column] += 1;
            counts[column][at] += 1;
        }
    }
    Locus {
        contig: contig.to_string(),
        position,
        depths,
        base_counts: counts,
    }
}

/// The header of the per-locus table over partitions, each with its sorted identifiers.
pub fn per_locus_header_for(
    partitions: &[(&str, Vec<String>)],
    print_base_counts: bool,
    separator: char,
) -> String {
    // `writePerLocusDepthOutputSummaryHeader`: `Locus`, `Total_Depth`, then one average per
    // partition in `EnumSet` order, which is the order `partitions` holds them in.
    let mut out = format!("Locus{separator}Total_Depth");
    for (partition, _) in partitions {
        out.push_str(&format!("{separator}Average_Depth_{partition}"));
    }
    // Then each partition's ids in their sorted order, the base counts beside each depth.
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
///
/// The column names are `writePerLocusDepthSummary`'s: `"Depth_for_" + sample` and
/// `sample + "_base_counts"`.
pub fn per_locus_header(samples: &[String], print_base_counts: bool) -> String {
    // [`per_locus_header_for`] with the sample partition alone and a comma between columns.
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
///
/// The locus is `locus.getContig() + ":" + locus.getStart()`, and each average is formatted by
/// `DOUBLE_FORMAT_2PLACES`, here [`gatk_engine::java_format::format_decimals`]: two decimals,
/// half up, at least one integer digit.
pub fn per_locus_row(locus: &Locus, print_base_counts: bool) -> String {
    per_locus_row_for(locus, &[locus.depths.len()], print_base_counts, false, ',')
}

/// `writePerLocusDepthSummary` over partitions of these widths, whose columns `locus` holds one
/// after the other. The total is the first partition's, and every partition's average divides it.
pub fn per_locus_row_for(
    locus: &Locus,
    widths: &[usize],
    print_base_counts: bool,
    deletions: bool,
    separator: char,
) -> String {
    // `tDepth` sums the first partition's columns only: the reference's `depthCounted` flag
    // stops the sum after it, since every partition splits the same reads.
    let total: i32 = locus.depths[..widths.first().copied().unwrap_or(0)]
        .iter()
        .sum();
    let mut out = format!("{}:{}{separator}{total}", locus.contig, locus.position);
    for width in widths {
        // `DOUBLE_FORMAT_2PLACES`, HALF_UP. Every partition divides the same total by its own
        // number of ids. For a partition with none the reference divides by zero, NaN for a
        // zero total and infinity otherwise, and prints that; this prints 0.00.
        let average = if *width == 0 {
            0.0
        } else {
            f64::from(total) / *width as f64
        };
        out.push_str(&format!(
            "{separator}{}",
            gatk_engine::java_format::format_decimals(average, 2)
        ));
    }
    // Every partition's columns one after the other, in the header's order: the depth, then the
    // base counts beside it when asked.
    for (index, depth) in locus.depths.iter().enumerate() {
        out.push_str(&format!("{separator}{depth}"));
        if print_base_counts {
            let counts = locus.base_counts[index];
            // `getBaseCountsString`: a space after every pair but the sixth, so without the `D`
            // the field ends with one.
            let mut text = String::new();
            for (at, base) in BASE_COUNT_ORDER.iter().enumerate() {
                // `includeDeletions || b != D`: the `D` pair is the one that can be left out.
                if at == 5 && !deletions {
                    continue;
                }
                text.push_str(&format!("{}:{}", *base as char, counts[at]));
                if at < 5 {
                    text.push(' ');
                }
            }
            out.push_str(&format!("{separator}{text}"));
        }
    }
    out
}

/// The four `omit` arguments, each of which removes its own files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Omissions {
    /// `--omit-locus-table`.
    pub locus_table: bool,
    /// `--omit-depth-output-at-each-base`.
    pub depth_output_at_each_base: bool,
    /// `--omit-per-sample-statistics`.
    pub per_sample_statistics: bool,
    /// `--omit-interval-statistics`.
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
    // One pair a block, each the sample partition's: the default `--partition-type`, and the only
    // one this list knows. The writer opens them in its constructor, before any read.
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
    /// The two interval arguments, which are declared mutually exclusive: `argument` is the one
    /// given and `other` the one it excludes, as the message lists it.
    MutuallyExclusive { argument: String, other: String },
    /// A value that will not fit in a `Byte` at all: `value` as given on the command line.
    BadByte { argument: String, value: String },
    /// A value that fits but is outside the declared range.
    OutOfRange {
        /// The argument's name.
        argument: String,
        /// The value as given on the command line.
        value: String,
        /// `minValue`, a double in the annotation.
        minimum: f64,
        /// `maxValue`, a double in the annotation.
        maximum: f64,
    },
}

impl CoverageError {
    /// The parser's message for each refusal. Barclay has no local source, so these are the
    /// texts the port records rather than quotes.
    pub fn message(&self) -> String {
        match self {
            CoverageError::MutuallyExclusive { argument, other } => format!(
                "Argument '{argument}' cannot be used in conjunction with argument(s) {other}"
            ),
            CoverageError::BadByte { argument, value } => format!(
                "Argument {argument} has a bad value: {value}. Failure constructing 'Byte' from \
                 the string '{value}'."
            ),
            // `{:.1}` prints the bounds as the doubles they are, `0.0` and `127.0`.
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
///
/// The field is a Java `byte`, so a value outside -128..=127 cannot be constructed at all; one
/// inside it but below `minValue = 0` is constructed and then refused by the range check.
pub fn check_base_quality(argument: &str, value: i64) -> Result<(), CoverageError> {
    // Outside -128..=127: the string cannot be made into a `Byte`, so the range is never checked.
    if value > i8::MAX as i64 || value < i8::MIN as i64 {
        return Err(CoverageError::BadByte {
            argument: argument.to_string(),
            value: value.to_string(),
        });
    }
    // A byte, but below `minValue = 0`: only the negative bytes reach this, as 127 is the top.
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
    // `new int[nBins + 1]`, and `binLeftEndpoints[0] = lower`: the histogram's first bin is
    // everything below `start`.
    let mut ends = vec![0; bins as usize + 1];
    ends[0] = start;
    // `Math.log10((double) length) / nBins`, through fdlibm's log10 as every `Math.*` here is.
    let scale =
        gatk_engine::natural_log_utils::java_math_log10(f64::from(stop - start)) / f64::from(bins);
    // `for (int b = 1; b < nBins; b++)`: the last endpoint is set apart below.
    for b in 1..bins as usize {
        // `lower + (int) Math.floor(Math.pow(10.0, (b - 1.0) * scale))`. For `b = 1` the power is
        // 10^0, so the second endpoint is `start + 1`. `as i32` truncates, saturates and sends
        // NaN to 0, exactly as Java's `(int)` narrowing does.
        let mut left =
            start + gatk_engine::math_utils::pow10((b as f64 - 1.0) * scale).floor() as i32;
        // The low bins land on one integer several at a time: each is pushed one past the last.
        while left <= ends[b - 1] {
            left += 1;
        }
        ends[b] = left;
    }
    // `binLeftEndpoints[length - 1] = upper`, whatever the scale gave for it.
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
    /// Per column, the depths summed over the loci: `totalCoverages`, a `long` per sample.
    pub totals: Vec<i64>,
    /// `nLoci`: one per [`Stats::update`], whatever the depths were.
    pub loci: i64,
}

/// A span's or the traversal's statistics, kept for every column at once.
impl Stats {
    /// `new DepthOfCoverageStats(..)` with every column initialised: `initializeSample` gives each
    /// `leftEndpoints.length + 1` bins, one more than the endpoints for the bin below the first.
    pub fn new(width: usize, endpoints: &[i32]) -> Stats {
        Stats {
            histograms: vec![vec![0; endpoints.len() + 1]; width],
            totals: vec![0; width],
            loci: 0,
        }
    }

    /// `update`: one locus, whose depth per column is the per-base table's.
    pub fn update(&mut self, depths: &[i32], endpoints: &[i32]) {
        // `updateSample` per column. A column the locus left at zero is still counted, in bin 0
        // since every endpoint is at least 1, as the reference's `updateSample(sample, 0)` is.
        //
        // The depth includes the `D` counts, and the reference's `update` counts `D` only when
        // `includeDeletions` is on. The two agree: a deletion is in the pileup only when that
        // argument is on, so with it off every `D` count is already zero.
        for (column, depth) in depths.iter().enumerate() {
            self.totals[column] += i64::from(*depth);
            // The first endpoint above the depth, or the last bin when there is none.
            let bin = endpoints
                .iter()
                .position(|end| depth < end)
                .unwrap_or(endpoints.len());
            self.histograms[column][bin] += 1;
        }
        self.loci += 1;
    }
}

/// `CoverageUtils.getQuantile`: the bin in which the cumulative count first reaches `prop` of
/// the total, and bin zero for an empty histogram.
pub fn quantile(histogram: &[i64], prop: f64) -> usize {
    // `Utils.validate(prop >= 0 && prop <= 1, ..)` is not ported: the callers pass 0.25, 0.5 and
    // 0.75.
    let total: i64 = histogram.iter().sum();
    let (mut counts, mut bin) = (0i64, -1i64);
    // `counts < prop * total`, a `long` against a double: both sides are compared as doubles.
    while (counts as f64) < prop * total as f64 {
        counts += histogram[(bin + 1) as usize];
        bin += 1;
    }
    // `bin == -1 ? 0 : bin`: an empty histogram never enters the loop.
    bin.max(0) as usize
}

/// `DepthOfCoverageStats.value2bin`: the first bin whose left endpoint is above `value`, and the
/// LAST endpoint's index rather than one past it when none is.
pub fn value_to_bin(endpoints: &[i32], value: i32) -> usize {
    // `binLeftEndpoints[index] > value`, strictly. For a value equal to endpoint `i`, not the
    // last, the answer is `i + 1`, the bin that starts at that endpoint, so [`percent_above`]
    // counts the depths at or above it. A value between two endpoints answers the bin holding
    // it, whose lower depths count as above too: the histogram's granularity. A value at or past
    // the last endpoint takes the fallback, that endpoint's own index.
    endpoints
        .iter()
        .position(|end| *end > value)
        .unwrap_or(endpoints.len() - 1)
}

/// `CoverageUtils.getPctBasesAbove`, which is `NaN` over no loci.
pub fn percent_above(histogram: &[i64], bin: usize) -> f64 {
    // `index < bin` is below and the rest above. The `min` keeps a bin past the end from slicing
    // out of range; the reference's loop just finds nothing above it.
    let below: i64 = histogram[..bin.min(histogram.len())].iter().sum();
    let above: i64 = histogram[bin.min(histogram.len())..].iter().sum();
    // `100 * ((double) above) / (above + below)`: a double over a `long`, so over no loci it is
    // `0.0 / 0`, NaN, in both.
    100.0 * above as f64 / (above + below) as f64
}

/// `CoverageOutputWriter.formatBin`.
fn format_bin(endpoints: &[i32], bin: usize) -> String {
    // The reference has a third branch, `quartile < 0` printing `<` and the first endpoint,
    // which cannot be taken: [`quantile`] answers zero or more.
    match endpoints.get(bin) {
        Some(end) => end.to_string(),
        // A quartile in the last bin, past every endpoint.
        None => format!(">{}", endpoints[endpoints.len() - 1]),
    }
}

/// `getIntervalSummaryHeader`: `title` is `Target` for the interval summary and `Gene` for the
/// gene summary.
pub fn summary_header(title: &str, samples: &[String], thresholds: &[i32], sep: char) -> String {
    let mut out = format!("{title}{sep}total_coverage{sep}average_coverage");
    // `getSampleSuffixes`, built once in the writer's constructor: the five fixed suffixes, then
    // one `_%_above_` per `--summary-coverage-threshold` in the order given (15 by default).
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
    use gatk_engine::java_format::format_decimals;
    // Each mean is a double division by `nLoci`. A span that counted no locus, a gene none of
    // whose exons was traversed say, divides by zero and prints NaN, as the reference does.
    let loci = stats.loci as f64;
    // `getTotalCoverage`, `totalDepthOfCoverage`: what `updateDepths` adds up locus by locus is
    // the sum over the partition's columns, so the columns' totals summed are the same number.
    let total: i64 = stats.totals[columns.clone()].iter().sum();
    let mut out = format!(
        "{name}{sep}{total}{sep}{}",
        format_decimals(total as f64 / loci, 2)
    );
    // One block a column, in the header's order: the total, the mean, then the bins of Q1, the
    // median and Q3. The reference computes the median first but writes it second.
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
        // `DOUBLE_FORMAT_1PLACE`: one decimal, half up.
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
    // `countsOfMediansAboveCutoffs`, one counter a bin: `cutoffs.length + 1`, the table's row
    // length, so the bin below the first endpoint has one too.
    let mut at_least = vec![0usize; table.first().map_or(0, Vec::len)];
    for column in columns {
        // A median in bin `m` counts in bins 0 to `m`: covered at least to each of their left
        // ends. `take(m + 1)` is the reference's `i <= medianBin`.
        for count in at_least
            .iter_mut()
            .take(quantile(&stats.histograms[column], 0.5) + 1)
        {
            *count += 1;
        }
    }
    // The reference counts each bin's tally down to zero, adding one to row `tally - 1` each
    // time; rows 0 to `count - 1` each get one, the same increments in another order. `count` is
    // at most the partition's column count, which is the table's row count (the caller sizes it
    // so, as the reference sizes it by `getHistograms().size()`).
    for (bin, count) in at_least.into_iter().enumerate() {
        for samples in 1..=count {
            table[samples - 1][bin] += 1;
        }
    }
}

/// `printIntervalTable`, the `_interval_statistics` and `_gene_statistics` files.
pub fn target_table(table: &[Vec<i64>], endpoints: &[i32], sep: char) -> String {
    // Bin 0 holds the depths below the first endpoint, every one of them at least 0, and bin `b`
    // starts at endpoint `b - 1`: so `depth>=0` and then every endpoint, one column a bin.
    // `table[0]` is the reference's `intervalTable[0]`. A partition with no ids has no row, and
    // this panics where the reference throws `ArrayIndexOutOfBoundsException`.
    let mut out = format!("Number_of_sources{sep}depth>=0");
    for end in &endpoints[..table[0].len() - 1] {
        out.push_str(&format!("{sep}depth>={end}"));
    }
    out.push('\n');
    // Row `r` counts the spans with at least `r + 1` medians in each bin or above it.
    for (row, counts) in table.iter().enumerate() {
        out.push_str(&format!("At_least_{}_samples", row + 1));
        for count in counts {
            out.push_str(&format!("{sep}{count}"));
        }
        out.push('\n');
    }
    out
}

/// A span `LocusWalkerByInterval` tracks: a `-L` interval, or a RefSeq gene with its exons.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Span {
    /// What the summary row starts with: an interval's `toString`, `contig:start-end`, or a
    /// gene's name, column 12 of its RefSeq line.
    pub name: String,
    /// The span's contig.
    pub contig: String,
    /// One-based and closed: a gene's `txStart + 1`.
    pub start: i32,
    /// Closed: a gene's `txEnd`. The span covers the whole transcript, introns included, for
    /// opening and closing; only [`Span::counts`] looks at the exons.
    pub end: i32,
    /// One-based closed exons; a locus counts toward a gene only inside one, and toward an interval
    /// (which has none) anywhere inside it.
    pub exons: Vec<(i32, i32)>,
}

/// The test `apply` makes before it counts a locus into an open span.
impl Span {
    /// `RefSeqFeature.contains`, or `SimpleInterval.contains` when there are no exons.
    ///
    /// The contig is not compared: only spans on the locus's contig are ever open.
    fn counts(&self, position: i32) -> bool {
        if self.exons.is_empty() {
            return (self.start..=self.end).contains(&position);
        }
        // `IntervalUtils.overlaps(exon, that)` for any exon; for a one-base locus, to overlap an
        // exon is to lie inside it.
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
    loci: impl IntoIterator<Item = Locus>,
    spans: &[Span],
    width: usize,
    endpoints: &[i32],
) -> Vec<(usize, Stats)> {
    // The reference asks an `OverlapDetector` at every locus. Here each contig's spans are
    // sorted by start once, and a cursor opens them as the loci pass their starts.
    let mut by_contig: std::collections::HashMap<&str, Vec<usize>> = Default::default();
    for (at, span) in spans.iter().enumerate() {
        by_contig.entry(&span.contig).or_default().push(at);
    }
    // `sort_by_key` is stable: spans that start together keep their input order.
    for list in by_contig.values_mut() {
        list.sort_by_key(|at| spans[*at].start);
    }
    // `closed` gathers the spans in the order they close. `open` is the set the last locus
    // overlapped, the reference's `previousIntervals`, each span with its statistics.
    let mut closed = Vec::new();
    let mut open: Vec<(usize, Stats)> = Vec::new();
    let (mut contig, mut cursor): (Option<String>, usize) = (None, 0);
    let empty = Vec::new();
    for locus in loci {
        // A new contig: no open span overlaps a locus on another contig, so all of them are
        // passed, and the cursor starts over on the new contig's list.
        if contig.as_deref() != Some(locus.contig.as_str()) {
            closed.append(&mut open);
            contig = Some(locus.contig.clone());
            cursor = 0;
        }
        let list = by_contig.get(locus.contig.as_str()).unwrap_or(&empty);
        // `passedIntervals`: an open span that ends before this locus no longer overlaps it.
        // `onIntervalEnd` runs for it here, before any new span opens, as in `apply`.
        let (passed, kept): (Vec<_>, Vec<_>) = open
            .drain(..)
            .partition(|(at, _)| spans[*at].end < locus.position);
        closed.extend(passed);
        open = kept;
        // `newIntervals`: each span starting at or before this locus is looked at once. One that
        // reaches this locus opens with fresh statistics, `onIntervalStart`. One that ended
        // already fell between two traversed loci: no locus overlapped it, the reference never
        // sees it in an overlap set, and it is never written.
        while cursor < list.len() && spans[list[cursor]].start <= locus.position {
            if spans[list[cursor]].end >= locus.position {
                open.push((list[cursor], Stats::new(width, endpoints)));
            }
            cursor += 1;
        }
        // `apply`'s loop over the active spans: `if (loc.contains(alignmentContext))`, so a
        // gene's intron locus keeps the gene open but adds nothing to it.
        for (at, stats) in &mut open {
            if spans[*at].counts(locus.position) {
                stats.update(&locus.depths, endpoints);
            }
        }
    }
    // `traverse` ends every span still in `previousIntervals` once the iterator is done.
    closed.append(&mut open);
    closed
}

/// `RefSeqCodec.decode` over a whole file: the genes in file order, one-based and closed, with
/// a transcript of zero coding length dropped as the codec drops it.
///
/// The order of the checks is not quite the codec's. The codec parses the transcript bounds,
/// columns 4 and 5, first of all, before the strand; here they are parsed last. So a line whose
/// bound is not a number is refused by the codec but dropped here when its coding length is
/// zero, and a line with two faults can be refused for a different one.
pub fn read_refseq(text: &str) -> Result<Vec<Span>, String> {
    let mut genes = Vec::new();
    for line in text.lines() {
        // `COMMENT_LINE_CHARACTER`: `decode` returns null and the reader moves on.
        if line.starts_with('#') {
            continue;
        }
        // `String.split` drops trailing empty fields.
        let mut fields: Vec<&str> = line.split('\t').collect();
        while fields.last() == Some(&"") {
            fields.pop();
        }
        // `MINIMUM_LINE_FIELD_COUNT`: column 15, the exon frames, is the last one read.
        if fields.len() < 16 {
            return Err(format!(
                "RefSeq (decode) : Unable to parse line -> {line}, we expected at least 16 \
                 columns, we saw {}",
                fields.len()
            ));
        }
        // `Integer.parseInt`, whose refusal is `NumberFormatException.forInputString`. Both
        // take one leading sign; Java also takes non-ASCII Unicode digits, which this refuses.
        let number = |text: &str| -> Result<i32, String> {
            text.parse()
                .map_err(|_| format!("For input string: \"{text}\""))
        };
        // The strand is one character, `+` or `-`: `length() == 1 && charAt(0) == '+'`.
        if fields[3] != "+" && fields[3] != "-" {
            return Err(format!(
                "Expected strand symbol (+/-), found: {} for line={line}",
                fields[3]
            ));
        }
        // `coding_start > coding_stop` with `cdsStart + 1`: a transcript with no coding bases.
        // The codec warns once and returns null, and the reader skips it.
        if number(fields[6])? + 1 > number(fields[7])? {
            continue;
        }
        // `split(",")`, which drops trailing empty strings, so the comma that ends a RefSeq exon
        // list adds no exon. One case differs: Java splits an empty field into one empty
        // string, which `parseInt` then refuses, where this gives no exon at all.
        let split = |text: &str| -> Vec<String> {
            let mut parts: Vec<String> = text.split(',').map(str::to_string).collect();
            while parts.last().is_some_and(String::is_empty) {
                parts.pop();
            }
            parts
        };
        // `exonStarts`, `exonEnds` and `exonFrames`. The frames are only counted: the codec's
        // `Integer.decode` of each frame is not run, so a malformed frame is accepted here.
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
        // The file's zero-based, half-open exons as one-based closed ones: `exon_starts[i] + 1`
        // to `exon_stops[i]`. The counts were checked equal, so `zip` drops nothing.
        let mut exons = Vec::new();
        for (start, end) in starts.iter().zip(&ends) {
            exons.push((number(start)? + 1, number(end)?));
        }
        // `GENE_NAME_INDEX` 12, `CONTIG_INDEX` 2, and the transcript's bounds as the span.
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
