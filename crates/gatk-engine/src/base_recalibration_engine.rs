//! `BaseRecalibrationEngine`, ported from
//! `org.broadinstitute.hellbender.utils.recalibration` (GATK 4.7.0.0;
//! `BaseRecalibrationEngine.java` is unchanged since 4.6.2.0).
//!
//! BQSR's counting pass, and the other half of the cycle [`crate::bqsr_transformer`] closes. For
//! every read: mark which bases disagree with the reference, weigh each disagreement by the BAQ
//! array, skip the known sites, and increment the datums the covariates point at.
//!
//! # BAQ is off by default
//!
//! ```java
//! final byte[] baqArray = (nErrors == 0 || !recalArgs.enableBAQ) ? flatBAQArray(read) : calculateBAQArray(read, refDS);
//! ```
//!
//! `enableBAQ` is **false** by default, so the ordinary run uses a flat array of the constant 64
//! and the whole hidden Markov model is skipped. It is also skipped when the read has no errors at
//! all, whatever the flag says, "for efficiency reasons": for Illumina data about 85% of reads take
//! that branch.
//!
//! # An indel is marked at a different base on each strand
//!
//! A deletion marks `readPos - 1` on a forward read and `readPos` on a reverse one; an insertion
//! marks `readPos - 1` **before** advancing on a forward read and `readPos` **after** advancing on
//! a reverse one. So the mark is on the aligned base to the left of the event on a forward read and
//! the one to its right on a reverse read. A mark that would fall outside the read is dropped
//! rather than wrapped. On a forward read `1D9M` and `1I9M` mark nothing, `9M1D` marks its last
//! base and `9M1I` the base before the insertion, index 8 of 10 (golden row
//! `events trailing-insertion`). On a reverse read the ends swap: `9M1D` and `9M1I` mark nothing,
//! `1D9M` marks index 0 and `1I9M` index 1.
//!
//! # Only substitutions are counted, by default
//!
//! ```java
//! cachedEventTypes = recalArgs.computeIndelBQSRTables ? EventType.values() : new EventType[]{EventType.BASE_SUBSTITUTION};
//! ```
//!
//! `computeIndelBQSRTables` is a **hidden** argument and its default is false, so the insertion and
//! deletion tables exist for the whole run and stay empty. Every datum of a default run has event
//! index zero, which the golden shows: 46 datums and not one of them an indel. A port that looped
//! over all three event types would fill tables the reference never writes.
//!
//! # And the read group table is not counted, it is collapsed
//!
//! `finalizeData` marginalises the quality score table over the reported quality, which is the only
//! place [`crate::recal_datum::RecalDatum::combine`] runs in BQSR. That is why a read group's
//! reported quality is an **estimate** recomputed from expected errors rather than an average, and
//! why the NaN that `combine` can produce is reachable from here.
//!
//! # Reading this file without reading Rust
//!
//! - `Result<T, EngineError>` is "a `T` or one of the refusals below", this codebase's model of a
//!   method that throws; a `?` after a call rethrows that call's error, and `.map_err(..)` first
//!   wraps it in this file's error type. `Option<T>` is "a `T` or nothing", the reference's null.
//! - `&[i32]` is a borrowed, read-only view of an `int[]`; `&mut [i32]` is a writable one, which
//!   is how `calculate_is_snp_or_indel` fills the caller's three arrays as the reference does.
//! - A datum in a table is an `Rc<RefCell<RecalDatum>>`, a shared mutable object:
//!   `.borrow()` reads it, `.borrow_mut()` writes it, and each borrow ends with its statement.
//! - `match` on a cigar operator must name every operator, so a case the reference sends to its
//!   `default:` throw cannot be forgotten here; there is no such case.
//! - `x as i64` and `x as usize` are casts. Indexes are unsigned (`usize`), so a position that can
//!   be -1, like `readPos - 1`, is computed as `i64` first.

use std::cell::RefCell;
use std::rc::Rc;

use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use crate::baq::Baq;
use crate::covariates::{
    CovariateError, PerReadCovariateMatrix, RecalibrationArguments, StandardCovariateList,
    BASE_QUALITY_COVARIATE_DEFAULT_INDEX, NUM_REQUIRED_COVARITES,
    READ_GROUP_COVARIATE_DEFAULT_INDEX,
};
use crate::interval::SimpleInterval;
use crate::qual_quantizer::MIN_USABLE_Q_SCORE;
use crate::recal_datum::{EventType, RecalDatum, RecalDatumError};
use crate::recalibration_tables::{NestedArrayError, RecalibrationTables, SharedDatum};

/// `BaseRecalibrationEngine.NO_BAQ_UNCERTAINTY`, `(byte)'@'`: the value a flat BAQ array is
/// filled with, and the BQ tag's character for "the BAQ equals the quality".
pub const NO_BAQ_UNCERTAINTY: u8 = 64;

/// `ReadUtils.DEFAULT_INSERTION_DELETION_QUAL`, used when a read carries no indel qualities.
pub const DEFAULT_INSERTION_DELETION_QUAL: u8 = 45;

/// `RecalUtils.NUMBER_ERRORS_DECIMAL_PLACES`.
pub const NUMBER_ERRORS_DECIMAL_PLACES: i32 = 2;

/// `RecalUtils.REPORTED_QUALITY_DECIMAL_PLACES`.
pub const REPORTED_QUALITY_DECIMAL_PLACES: i32 = 4;

/// The arguments this engine reads beyond the covariates'.
#[derive(Debug, Clone, PartialEq)]
pub struct EngineArguments {
    /// The arguments the covariates read, passed through to them.
    pub covariates: RecalibrationArguments,
    /// `--enable-baq`, whose default is **false**.
    pub enable_baq: bool,
    /// `--compute-indel-bqsr-tables`, a hidden argument whose default is **false**.
    ///
    /// With it off, only `BASE_SUBSTITUTION` is counted, so the insertion and deletion tables exist
    /// and stay empty for the whole run. A port that looped over all three event types would fill
    /// them and produce a table the reference never writes.
    pub compute_indel_bqsr_tables: bool,
    /// `--preserve-qscores-less-than`: a base below this is skipped, not counted.
    pub preserve_qscores_less_than: i32,
    /// `--default-base-qualities`, negative for off.
    pub default_base_qualities: i8,
    /// `--use-original-qualities`. Carried, and not read: see [`BaseRecalibrationEngine::new`].
    pub use_original_base_qualities: bool,
}

/// The field initialisers of `RecalibrationArgumentCollection`, the defaults a run without the
/// flags gets.
impl Default for EngineArguments {
    fn default() -> Self {
        EngineArguments {
            covariates: RecalibrationArguments::default(),
            enable_baq: false,
            compute_indel_bqsr_tables: false,
            // `PRESERVE_QSCORES_LESS_THAN = QualityUtils.MIN_USABLE_Q_SCORE`.
            preserve_qscores_less_than: MIN_USABLE_Q_SCORE,
            // `byte defaultBaseQualities = -1`: `setDefaultBaseQualities` returns the read
            // untouched while it is negative.
            default_base_qualities: -1,
            use_original_base_qualities: false,
        }
    }
}

/// What the counting pass refuses.
#[derive(Debug, Clone, PartialEq)]
pub enum EngineError {
    /// `GATKException("Array length mismatch detected. Malformed read?")`.
    ArrayLengthMismatch,
    /// `IllegalArgumentException` from rounding to zero places.
    RoundToZeroPlaces,
    /// The reference's `default:` throw in `calculateIsSNPOrIndel`. Never produced: the `match`
    /// there names every operator.
    UnsupportedCigarOperator(String),
    /// `UserException.MalformedRead`: a read group with no platform, which nothing here defaults.
    NoPlatform(String),
    /// A covariate's refusal, passed through.
    Covariate(CovariateError),
    /// A table's refusal, passed through.
    Nested(NestedArrayError),
    /// A datum's refusal, passed through.
    Datum(RecalDatumError),
}

impl EngineError {
    /// The message of the exception the reference throws, or of the wrapped refusal.
    pub fn message(&self) -> String {
        match self {
            EngineError::ArrayLengthMismatch => {
                "Array length mismatch detected. Malformed read?".to_string()
            }
            EngineError::RoundToZeroPlaces => {
                "must round to at least one decimal place".to_string()
            }
            EngineError::UnsupportedCigarOperator(op) => {
                format!("Unsupported cigar operator: {op}")
            }
            // The message is built where the read is at hand, in `no_platform_refusal`.
            EngineError::NoPlatform(message) => message.clone(),
            // A wrapped refusal keeps its own message, as the exception would propagate as is.
            EngineError::Covariate(error) => error.message(),
            EngineError::Nested(error) => error.message(),
            EngineError::Datum(error) => error.message(),
        }
    }
}

/// `MathUtils.roundToNDecimalPlaces(in, n)`.
///
/// ```java
/// public static double roundToNDecimalPlaces(final double in, final int n) {
///      Utils.validateArg(n > 0, "must round to at least one decimal place");
///      final double mult = Math.pow(10,n);
///      return Math.round( (in+Math.ulp(in))*mult )/mult;
/// }
/// ```
///
/// **The ulp is added before the rounding**, not after, which is not the same as rounding twice. It
/// exists so that a table kept in memory equals one written to a file and read back, and the golden
/// carries the values on both sides of a half to show it.
///
/// The order is the reference's: add the ulp, multiply, round, divide. The golden row
/// `round 1.005 2` of `base_recalibration_engine.txt.gz` pins it: `1.005 * 100` is just below
/// 100.5 and rounds to 1.0, while `(1.005 + ulp) * 100` is just above and gives the golden's 1.01.
pub fn round_to_n_decimal_places(value: f64, places: i32) -> Result<f64, EngineError> {
    if places <= 0 {
        return Err(EngineError::RoundToZeroPlaces);
    }
    let multiplier = crate::math_utils::pow10(places as f64);
    // `Math.ulp(in)`: the distance to the next representable double.
    let ulp = ulp(value);
    Ok(jmath::math::round((value + ulp) * multiplier) as f64 / multiplier)
}

/// `Math.ulp(x)`: the gap between `|x|` and the next double above it.
///
/// `to_bits() + 1` steps the bit pattern of a non-negative double to the next representable value,
/// and the subtraction is exact. One end differs from the JDK: at `Double.MAX_VALUE` the step
/// reaches infinity, so this answers infinity where `Math.ulp` answers a finite power of two. No
/// count or quality rounded here comes near it.
fn ulp(x: f64) -> f64 {
    // `Math.ulp` answers NaN for NaN and positive infinity for either infinity.
    if x.is_nan() {
        return f64::NAN;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    // The gap is the same on both sides of zero: `Math.ulp(-x) == Math.ulp(x)`.
    let x = x.abs();
    // Zero's neighbour is the smallest subnormal, `Double.MIN_VALUE`, bit pattern 1.
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let next = f64::from_bits(x.to_bits() + 1);
    next - x
}

/// `flatBAQArray(read)`: no alignment uncertainty anywhere, `Arrays.fill(baq, NO_BAQ_UNCERTAINTY)`.
pub fn flat_baq_array(length: usize) -> Vec<u8> {
    vec![NO_BAQ_UNCERTAINTY; length]
}

/// `calculateIsSNPOrIndel(read, ref, snp, isIns, isDel)`.
///
/// Fills the three arrays and answers the number of events. See the module note: an indel's mark
/// lands on a different base on each strand, and it is clamped away at the read's ends.
pub fn calculate_is_snp_or_indel(
    record: &BamRecord,
    reference_bases: &[u8],
    snp: &mut [i32],
    is_ins: &mut [i32],
    is_del: &mut [i32],
) -> Result<i32, EngineError> {
    // `readPos` walks the read's bases and `refPos` the reference context's; each operator moves
    // the one, both or neither it consumes, as the reference's `switch` does.
    let mut read_pos = 0usize;
    let mut ref_pos = 0usize;
    let mut events = 0;
    let reverse = crate::read::is_reverse_strand(record);

    for element in &record.cigar.elements {
        let length = element.length as usize;
        match element.op {
            Op::M | Op::Eq | Op::X => {
                for _ in 0..length {
                    // The reference is `BaseUtils.basesAreEqual`, which compares
                    // `simpleBaseToBaseIndex` of each side (BaseUtils.java:118-119). That index is
                    // 0 to 3 for `ACGTacgt`, 0 for `*`, and -1 for everything else
                    // (BaseUtils.java:44-56), so there any two non-ACGT bases, `N` against `R`
                    // say, are equal. A case-insensitive byte comparison agrees on ACGT and on a
                    // base against itself, and **differs on two different non-ACGT bases** and on
                    // `*` against `A`.
                    let equal =
                        record.read_bases[read_pos].eq_ignore_ascii_case(&reference_bases[ref_pos]);
                    let value = if equal { 0 } else { 1 };
                    snp[read_pos] = value;
                    events += value;
                    read_pos += 1;
                    ref_pos += 1;
                }
            }
            // A deletion consumes no read base: the base next to it takes the mark, the one after
            // it on a reverse read and the one before it on a forward read.
            Op::D => {
                let index = if reverse {
                    read_pos as i64
                } else {
                    read_pos as i64 - 1
                };
                update_indel(is_del, index);
                ref_pos += length;
            }
            // A skipped region, an intron say, is not an event: only the reference moves.
            Op::N => ref_pos += length,
            Op::I => {
                // Forward marks before advancing, reverse marks after: the aligned base left of
                // the insertion on a forward read, right of it on a reverse one.
                if !reverse {
                    update_indel(is_ins, read_pos as i64 - 1);
                }
                read_pos += length;
                if reverse {
                    update_indel(is_ins, read_pos as i64);
                }
            }
            // The reference context does not carry the soft-clipped bases.
            Op::S => read_pos += length,
            // Neither consumes a base on either side: `case H: case P: break;`.
            Op::H | Op::P => {}
        }
    }

    // Summed afterwards, because two events can mark the same base and it must count once. The
    // reference's comment: "we don't sum those as we go because they might set the same place to
    // 1 twice". `.iter().sum::<i32>()` is `MathUtils.sum(int[])`; `::<i32>` names the result type.
    events += is_del.iter().sum::<i32>() + is_ins.iter().sum::<i32>();
    Ok(events)
}

/// `updateIndel(indel, index)`: clamped away at both ends rather than wrapping. The reference's
/// comment names the two cases: "events at the start or end of the read (1D3M or 3M1D)".
fn update_indel(indel: &mut [i32], index: i64) {
    if index >= 0 && (index as usize) < indel.len() {
        indel[index as usize] = 1;
    }
}

/// `calculateFractionalErrorArray(errorArray, baqArray)`.
///
/// Each error inside a block of BAQ uncertainty is spread evenly over the block, and **the block
/// starts one base before** the first uncertain one: `Math.max(0, blockStartIndex - 1)`. With a
/// flat BAQ array there are no blocks and the fractions are the marks themselves, which is what
/// the default run produces.
///
/// The reference also checks the output length against the input after the loop; the output is
/// allocated at that length, so the check is not ported.
pub fn calculate_fractional_error_array(
    error_array: &[i32],
    baq_array: &[u8],
) -> Result<Vec<f64>, EngineError> {
    if error_array.len() != baq_array.len() {
        return Err(EngineError::ArrayLengthMismatch);
    }
    const BLOCK_START_UNSET: i64 = -1;
    let mut fractional = vec![0.0f64; baq_array.len()];
    let mut in_block = false;
    let mut block_start = BLOCK_START_UNSET;
    // A `while` rather than a `for`, because `i` is read after the loop, as the reference's
    // `int i;` declared outside its `for` is.
    let mut i = 0usize;
    while i < fractional.len() {
        if baq_array[i] == NO_BAQ_UNCERTAINTY {
            if !in_block {
                fractional[i] = error_array[i] as f64;
            } else {
                store_errors_in_block(i as i64, block_start, error_array, &mut fractional);
                in_block = false;
                block_start = BLOCK_START_UNSET;
            }
        } else {
            in_block = true;
            if block_start == BLOCK_START_UNSET {
                block_start = i as i64;
            }
        }
        i += 1;
    }
    if in_block {
        // `i` has already run past the end, so the reference closes the block at `i - 1`.
        store_errors_in_block(i as i64 - 1, block_start, error_array, &mut fractional);
    }
    Ok(fractional)
}

/// `calculateAndStoreErrorsInBlock(i, blockStartIndex, errorArray, fractionalErrors)`.
///
/// The errors are summed as integers and every slot gets one division of that sum by the block
/// length, `((double) totalErrors) / ((double)(i - Math.max(0, blockStartIndex - 1) + 1))`.
fn store_errors_in_block(i: i64, block_start: i64, error_array: &[i32], fractional: &mut [f64]) {
    // `Math.max(0, blockStartIndex - 1)`: the block reaches one base back, but not before the read.
    let from = (block_start - 1).max(0);
    // Summed as `int`, as the reference's `totalErrors` is, and converted once below.
    let mut total = 0;
    for j in from..=i {
        total += error_array[j as usize];
    }
    // Inclusive at both ends: `from..=i` is the reference's `jjj <= i`.
    let denominator = (i - from + 1) as f64;
    for j in from..=i {
        fractional[j as usize] = total as f64 / denominator;
    }
}

/// `calculateKnownSites(read, knownSites)`: which read offsets a known site covers.
///
/// The conversion from a reference coordinate to a read offset goes through
/// `getReadIndexForReferenceCoordinate`, whose **deletion case steps back one base**, and a start
/// past the read's length collapses the whole range to the end.
pub fn calculate_known_sites(record: &BamRecord, known_sites: &[SimpleInterval]) -> Vec<bool> {
    // The sites as their spans alone: the contig is the read's, already matched by the caller.
    let spans: Vec<(i32, i32)> = known_sites
        .iter()
        .map(|site| (site.start, site.end))
        .collect();
    let mut covered = Vec::new();
    known_sites_into(record, &spans, &mut covered);
    covered
}

/// [`calculate_known_sites`] over the sites' `(start, end)` on the read's contig, into `covered`.
///
/// `covered` is a buffer the caller keeps between reads: it is cleared and filled to the read's
/// length, so its old contents never leak into this read's answer.
fn known_sites_into(record: &BamRecord, known_sites: &[(i32, i32)], covered: &mut Vec<bool>) {
    let read_length = record.read_bases.len();
    // `new boolean[readLength]`: every base starts not covered.
    covered.clear();
    covered.resize(read_length, false);
    // No site: nothing to mark, and the soft start and end need not be worked out.
    if known_sites.is_empty() {
        return;
    }
    let soft_start = crate::read_utils::soft_start(record);
    let soft_end = crate::read_utils::soft_end(record);

    for &(site_start, site_end) in known_sites {
        // The reference's comment: "knownSite is outside clipping window for the read, ignore".
        if site_end < soft_start || site_start > soft_end {
            continue;
        }
        // `getReadIndexForReferenceCoordinate` answers the offset and the operator there;
        // `READ_INDEX_NOT_FOUND` (-1) for the start means the site begins before the read.
        let (start_index, start_op) = crate::read_utils::read_index_for_read(record, site_start);
        let mut feature_start = if start_index == -1 { 0 } else { start_index };
        if start_op == Some(Op::D) {
            feature_start -= 1;
        }
        // For the end, not found means the site runs past the read: mark to the read's end.
        let (end_index, _) = crate::read_utils::read_index_for_read(record, site_end);
        let mut feature_end = if end_index == -1 {
            read_length as i32
        } else {
            end_index
        };
        // `featureStartOnRead = featureEndOnRead = readLength`: an empty range, nothing marked.
        if feature_start > read_length as i32 {
            feature_start = read_length as i32;
            feature_end = read_length as i32;
        }
        // `Arrays.fill(knownSitesArray, Math.max(0, featureStartOnRead),
        // Math.min(readLength, featureEndOnRead + 1), true)`. `.take(to).skip(from)` visits the
        // slots `from..to`, and none when `from >= to`, where `Arrays.fill` would throw if
        // `from > to`.
        let from = feature_start.max(0) as usize;
        let to = (feature_end + 1).min(read_length as i32).max(0) as usize;
        for slot in covered.iter_mut().take(to).skip(from) {
            *slot = true;
        }
    }
}

/// `calculateSkipArray(read, knownSites)`: a base is skipped when it is not a regular base, when
/// its quality is below the preserve threshold, or when a known site covers it.
///
/// `BaseUtils.isRegularBase` is `simpleBaseToBaseIndex(base) != -1`, which also accepts `*`
/// (BaseUtils.java:49, 174-175); this accepts ACGT only. A BAM's four-bit base code has no `*`, so
/// the two agree on every base read from a file. A missing quality reads as zero here.
pub fn calculate_skip_array(
    record: &BamRecord,
    known_sites: &[SimpleInterval],
    preserve_qscores_less_than: i32,
) -> Vec<bool> {
    // As in `calculate_known_sites`: the spans, then the buffer form into a fresh list.
    let spans: Vec<(i32, i32)> = known_sites
        .iter()
        .map(|site| (site.start, site.end))
        .collect();
    let mut skip = Vec::new();
    skip_into(record, &spans, preserve_qscores_less_than, &mut skip);
    skip
}

/// [`calculate_skip_array`] over the sites' spans, into `skip`.
fn skip_into(
    record: &BamRecord,
    known_sites: &[(i32, i32)],
    preserve_qscores_less_than: i32,
    skip: &mut Vec<bool>,
) {
    // The known-site marks first, in `skip` itself; each is then widened in place to the whole
    // skip test, which reads the mark once and never again.
    known_sites_into(record, known_sites, skip);
    for (i, known) in skip.iter_mut().enumerate() {
        // `!BaseUtils.isRegularBase(read.getBase(i))`: anything but A, C, G or T in either case.
        let base = record.read_bases[i];
        let regular = matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T');
        let quality = record.base_qualities.get(i).copied().unwrap_or(0) as i32;
        *known = !regular || quality < preserve_qscores_less_than || *known;
    }
}

/// Some of one contig's bases: `bases` are the contig's from the zero-based `start` on, and
/// `contig_length` is the whole contig's, which is what spans are clamped to. A whole contig is the
/// window that starts at zero and holds it all.
#[derive(Debug, Clone, Copy)]
///
/// A caller that walks the reads of one region loads only that region's bases and hands the
/// window in; [`BaseRecalibrationEngine::process_read`] hands in the whole contig. Either way the
/// engine reads the same bases, because [`ReferenceWindow::slice`] refuses any range the window
/// does not hold rather than reading past it.
pub struct ReferenceWindow<'a> {
    /// The bases held, the contig's from `start` on.
    pub bases: &'a [u8],
    /// The zero-based contig position of `bases[0]`.
    pub start: usize,
    /// The whole contig's length, the bound the read's span and the BAQ window are checked
    /// against, as they are against the whole contig's bases.
    pub contig_length: usize,
}

impl<'a> ReferenceWindow<'a> {
    /// The contig's bases `[from, to)`, zero-based, which the window must hold.
    fn slice(&self, from: usize, to: usize) -> &'a [u8] {
        // A range outside the window is a caller's bug (a window too small for the read), never
        // input: it stops the program rather than read the wrong bases.
        assert!(
            from >= self.start && to <= self.start + self.bases.len(),
            "bases {from}..{to} asked of a window holding {}..{}",
            self.start,
            self.start + self.bases.len()
        );
        &self.bases[from - self.start..to - self.start]
    }
}

/// `BaseRecalibrationEngine`.
pub struct BaseRecalibrationEngine {
    /// `recalArgs`.
    pub arguments: EngineArguments,
    /// `covariates`.
    pub covariates: StandardCovariateList,
    /// `recalTables`.
    pub tables: RecalibrationTables,
    /// `new BAQ()`, made the first time a read is BAQ'ed: its emission table is 49 MB, which a run
    /// without BAQ, the default, never reads.
    baq: std::cell::OnceCell<Baq>,
    /// What the counting pass has counted and not yet moved into `tables`: see [`Tally`].
    tally: Vec<Tally>,
    /// The per-read buffers, kept so each read reuses the last one's allocations.
    scratch: Scratch,
    /// `finalized`.
    finalized: bool,
    /// `numReadsProcessed`, a `long` there.
    num_reads_processed: u64,
}

impl BaseRecalibrationEngine {
    /// `new BaseRecalibrationEngine(recalArgs, readsHeader)`, with three differences from the
    /// reference's constructor (BaseRecalibrationEngine.java:83-102):
    ///
    ///  * the read group count is the read group covariate's, through
    ///    [`RecalibrationTables::new`], where the reference takes
    ///    `readsHeader.getReadGroups().size()` and refuses fewer than one;
    ///  * the BAQ model always has the default gap open penalty, where the reference passes
    ///    `recalArgs.BAQGOP`, which [`EngineArguments`] does not carry;
    ///  * `use_original_base_qualities` is never read: the read transform below has no
    ///    `resetOriginalBaseQualities` step.
    pub fn new(
        arguments: EngineArguments,
        header: &SamHeader,
    ) -> Result<BaseRecalibrationEngine, EngineError> {
        let covariates = StandardCovariateList::from_header(&arguments.covariates, header)
            .map_err(EngineError::Covariate)?;
        let tables = RecalibrationTables::new(&covariates).map_err(EngineError::Nested)?;
        // One tally per table, in the tables' order; each counts only when BAQ is off (see
        // [`Tally`] for why the errors must then be whole).
        let tally = tables
            .all_tables
            .iter()
            .map(|table| Tally::new(table.dimensions(), !arguments.enable_baq))
            .collect();
        Ok(BaseRecalibrationEngine {
            arguments,
            covariates,
            tables,
            baq: std::cell::OnceCell::new(),
            tally,
            scratch: Scratch::default(),
            finalized: false,
            num_reads_processed: 0,
        })
    }

    /// `getNumReadsProcessed()`.
    pub fn num_reads_processed(&self) -> u64 {
        self.num_reads_processed
    }

    /// `processRead(read, refDS, knownSites)`.
    ///
    /// The read is transformed first: the cigar is consolidated, default qualities are filled in,
    /// and then the adaptor **and the soft clips** are hard clipped away. The read the covariates
    /// see is not the read in the file. The reference also restores the original qualities
    /// between the second and third steps when `useOriginalBaseQualities` is set; this does not.
    /// See [`BaseRecalibrationEngine::new`].
    pub fn process_read(
        &mut self,
        original: &BamRecord,
        header: &SamHeader,
        contig_bases: &[u8],
        known_sites: &[SimpleInterval],
    ) -> Result<(), EngineError> {
        // The whole contig is the window that starts at its first base and holds every one.
        let whole = ReferenceWindow {
            bases: contig_bases,
            start: 0,
            contig_length: contig_bases.len(),
        };
        self.process_read_in(original, header, &whole, known_sites)
    }

    /// [`process_read`](BaseRecalibrationEngine::process_read) against a window of the contig,
    /// which must cover the read's aligned span, or, with BAQ on, the whole contig.
    pub fn process_read_in(
        &mut self,
        original: &BamRecord,
        header: &SamHeader,
        reference: &ReferenceWindow<'_>,
        known_sites: &[SimpleInterval],
    ) -> Result<(), EngineError> {
        // The sites' spans, which is all the counting pass reads of them.
        let spans: Vec<(i32, i32)> = known_sites
            .iter()
            .map(|site| (site.start, site.end))
            .collect();
        self.process_read_spans(original, header, reference, &spans)
    }

    /// [`process_read_in`](BaseRecalibrationEngine::process_read_in) with the known sites as their
    /// `(start, end)` on the read's contig, which is all the counting pass reads of them.
    pub fn process_read_spans(
        &mut self,
        original: &BamRecord,
        header: &SamHeader,
        reference: &ReferenceWindow<'_>,
        known_sites: &[(i32, i32)],
    ) -> Result<(), EngineError> {
        // `transform.apply(originalRead)`: borrowed when the transform would change nothing.
        let read = self.transform(original, header)?;
        // `&*` reborrows the transformed read as a plain reference, whichever form it took.
        let read = &*read;
        if read.read_bases.is_empty() {
            // The whole read was inside the adaptor.
            return Ok(());
        }
        no_platform_refusal(read, header)?;

        let length = read.read_bases.len();
        // Buffers kept from read to read: the counting pass made a dozen vectors a read.
        // Taken out of `self` for the read, so the buffers and the engine's tables can be
        // borrowed at once; every way out below puts it back before returning.
        let mut scratch = std::mem::take(&mut self.scratch);
        // `new int[readLength]` three times: each mark array cleared to the read's length.
        for marks in [
            &mut scratch.is_snp,
            &mut scratch.is_insertion,
            &mut scratch.is_deletion,
        ] {
            marks.clear();
            marks.resize(length, 0);
        }
        // The three mark arrays borrowed by name, for `calculateIsSNPOrIndel` to fill.
        let Scratch {
            is_snp,
            is_insertion,
            is_deletion,
            ..
        } = &mut scratch;
        // `queryAndPrefetch(read.getContig(), read.getStart(), read.getEnd())`: the read's own span.
        let span_start = crate::read_utils::start(read).max(1) as usize - 1;
        let span_end = (crate::read_utils::end(read) as usize).min(reference.contig_length);
        // `a..b` is half open, so one-based start and end become `start - 1..end`.
        let reference_bases = reference.slice(span_start, span_end);
        let n_errors =
            calculate_is_snp_or_indel(read, reference_bases, is_snp, is_insertion, is_deletion);
        // A refusal still returns the buffers to the engine before it propagates.
        let n_errors = match n_errors {
            Ok(n_errors) => n_errors,
            Err(error) => {
                self.scratch = scratch;
                return Err(error);
            }
        };

        // See the module note: the model runs only when there is something to marginalise over AND
        // the flag is on, and the flag is off by default.
        // `None` is the flat array, whose fractional errors are the marks themselves.
        let baq_array = if n_errors == 0 || !self.arguments.enable_baq {
            None
        } else {
            match self.calculate_baq_array(read, reference) {
                Some(array) => Some(array),
                // "some reads just can't be BAQ'ed". The read is still counted as processed and
                // then dropped, because the reference's `if (baqArray != null)` guards only the
                // counting and `numReadsProcessed++` is outside it.
                None => {
                    self.scratch = scratch;
                    self.num_reads_processed += 1;
                    return Ok(());
                }
            }
        };

        // The counting, as a closure called at once, so that every `?` in it lands in `counted`
        // and the buffers go back to the engine on success and failure alike.
        let counted = (|| {
            // Substitutions only, which is every run without the hidden indel flag: the lighter
            // path that builds no covariate matrix.
            if !self.arguments.compute_indel_bqsr_tables {
                return self.count_substitutions(
                    read,
                    header,
                    known_sites,
                    baq_array.as_deref(),
                    &mut scratch,
                );
            }
            let Scratch {
                is_snp,
                is_insertion,
                is_deletion,
                skip,
                ..
            } = &mut scratch;
            // The reference's path whole: the matrix of every covariate at every offset and
            // event, the skip array, the three error arrays, then `updateRecalTablesForRead`.
            let mut matrix = PerReadCovariateMatrix::new(length, self.covariates.size());
            self.covariates
                .populate_per_read_covariate_matrix(read, header, &mut matrix, true)
                .map_err(EngineError::Covariate)?;
            skip_into(
                read,
                known_sites,
                self.arguments.preserve_qscores_less_than,
                skip,
            );
            // A flat BAQ array leaves the marks as they are, so they are read directly.
            let errors = match &baq_array {
                None => Errors::Marks([is_snp, is_insertion, is_deletion].map(|marks| &marks[..])),
                Some(baq_array) => Errors::Fractions([
                    calculate_fractional_error_array(is_snp, baq_array)?,
                    calculate_fractional_error_array(is_insertion, baq_array)?,
                    calculate_fractional_error_array(is_deletion, baq_array)?,
                ]),
            };
            self.update_tables(read, &matrix, skip, &errors)
        })();
        // The buffers back first, then the counting's own refusal, if any; a refused read is
        // not counted as processed, as the exception leaves `processRead` before the `++`.
        self.scratch = scratch;
        counted?;
        self.num_reads_processed += 1;
        Ok(())
    }

    /// The covariates, the skip array and the counting of a read when only substitutions are
    /// counted, which is every run without the hidden indel flag: the same keys, refusals and
    /// increments in the same order as the matrix and [`update_tables`](Self::update_tables), less
    /// the insertion and deletion keys that nothing would read.
    fn count_substitutions(
        &mut self,
        read: &BamRecord,
        header: &SamHeader,
        known_sites: &[(i32, i32)],
        baq_array: Option<&[u8]>,
        scratch: &mut Scratch,
    ) -> Result<(), EngineError> {
        let covariates = &self.covariates;
        // The key is the read's `RG` tag looked up in the header: each header group's key is kept.
        // Worked out again only when the header is another one; a run has one header, so this is
        // once per run. The test is by address: the same header object, not an equal one.
        if !scratch
            .read_groups
            .as_ref()
            .is_some_and(|(seen, _)| std::ptr::eq(*seen, header))
        {
            let keys = header
                .read_groups
                .iter()
                .map(|group| {
                    covariates.read_group.key_from_value(
                        &crate::covariates::ReadGroupCovariate::read_group_identifier(group),
                    )
                })
                .collect();
            scratch.read_groups = Some((header as *const SamHeader, keys));
        }
        // Read from the tag block, which decoding the read's whole tag list would not need.
        let known = scratch.read_groups.as_ref().and_then(|(_, keys)| {
            read.tags.with_str(htsjdk_bam::tag::Tag::new(b"RG"), |tag| {
                let tag = tag?;
                // `read_group::resolve`'s own search: the first group of that ID.
                let index = header
                    .read_groups
                    .iter()
                    .position(|group| group.id == tag)?;
                Some(keys[index])
            })
        });
        // The cached key when the read's group is in the header, else the covariate's own path,
        // which raises the reference's error for that read.
        let read_group = match known {
            Some(key) => key,
            // No group of that ID, or no `RG` string: the covariate's own refusal.
            None => covariates
                .read_group
                .key_for_read(read, header)
                .map_err(EngineError::Covariate)?,
        };
        // The context and cycle keys of every offset, substitution event only: the two arrays
        // the matrix's substitution column would hold, written into kept buffers.
        covariates
            .context
            .substitution_keys(
                read,
                Some(header),
                &mut scratch.context_buffers,
                &mut scratch.context,
            )
            .map_err(EngineError::Covariate)?;
        covariates
            .cycle
            .substitution_keys(read, &mut scratch.cycle)
            .map_err(EngineError::Covariate)?;
        skip_into(
            read,
            known_sites,
            self.arguments.preserve_qscores_less_than,
            &mut scratch.skip,
        );
        // With BAQ, the fractional substitution errors; without, the marks are read directly.
        let fractions = match baq_array {
            None => None,
            Some(baq_array) => Some(calculate_fractional_error_array(
                &scratch.is_snp,
                baq_array,
            )?),
        };
        let substitution = EventType::BaseSubstitution.ordinal() as i32;
        // The four standard tables by name: read group (counted only by the collapse at
        // finalize), quality score, context, cycle. A slice pattern borrows each separately.
        let [_, quality_table, context_table, cycle_table] = &mut self.tables.all_tables[..] else {
            unreachable!("the standard covariates make four tables");
        };
        let [_, quality_tally, context_tally, cycle_tally] = &mut self.tally[..] else {
            unreachable!("one tally a table");
        };
        // `updateRecalTablesForRead` for the substitution event: each base not skipped
        // increments the quality score table, then the context and cycle tables where the
        // covariate gave a key (a negative one is none), in that order.
        for offset in 0..read.read_bases.len() {
            if scratch.skip[offset] {
                continue;
            }
            // `recalInfo.getQual(BASE_SUBSTITUTION, offset)`: the base's own quality.
            let qual = read.base_qualities[offset];
            // The quality covariate's key, which is the quality itself.
            let base_quality = qual as i32;
            let is_error = match &fractions {
                None => scratch.is_snp[offset] as f64,
                Some(fractions) => fractions[offset],
            };
            // `incrementDatum3keys(qualityScoreTable, qual, isError, readGroup, baseQuality,
            // eventIndex)`: every base not skipped counts here.
            increment(
                quality_tally,
                quality_table,
                qual,
                is_error,
                &[read_group, base_quality, substitution],
            )?;
            // `incrementDatum4keys` with the covariate's key third, for the context table and then
            // the cycle table, the order of `covariates`; `specialCovariate >= 0` guards each.
            let context = scratch.context[offset];
            if context >= 0 {
                increment(
                    context_tally,
                    context_table,
                    qual,
                    is_error,
                    &[read_group, base_quality, context, substitution],
                )?;
            }
            let cycle = scratch.cycle[offset];
            if cycle >= 0 {
                increment(
                    cycle_tally,
                    cycle_table,
                    qual,
                    is_error,
                    &[read_group, base_quality, cycle, substitution],
                )?;
            }
        }
        Ok(())
    }

    /// `calculateBAQArray(read, refDS)`, which is **not** the BAQ array.
    ///
    /// ```java
    /// baq.baqRead(read, refDS, BAQ.CalculationMode.RECALCULATE, BAQ.QualityMode.ADD_TAG);
    /// return BAQ.getBAQTag(read);
    /// ```
    ///
    /// `ADD_TAG` writes the **encoded** tag, the bytes `quality + 64 - baq` (BAQ.java:391-400),
    /// and `getBAQTag` reads those bytes straight back out. So what reaches
    /// `calculateFractionalErrorArray` is the tag's encoding and not the model's qualities, and
    /// `NO_BAQ_UNCERTAINTY` being 64 is exactly the character for "the BAQ equals the quality".
    /// A port that passed the model's `bq` array would detect completely different blocks.
    ///
    /// The model runs over the **reference window**, not the read's span, and answers nothing when
    /// that window runs past the contig, which is the "some reads just can't be BAQ'ed" case.
    fn calculate_baq_array(
        &self,
        read: &BamRecord,
        reference: &ReferenceWindow<'_>,
    ) -> Option<Vec<u8>> {
        // `excludeReadFromBAQ`: an unmapped, vendor-failed or duplicate read is not modelled.
        // **The reference then returns whatever BQ tag the read already carries**: `baqRead` falls
        // through untouched (BAQ.java:646-647) and `getBAQTag` reads the existing tag. This
        // answers nothing, so such a read is dropped here even when the file gave it a tag.
        if crate::read::is_unmapped(read)
            || crate::read::fails_vendor_quality_check(read)
            || crate::read::is_duplicate(read)
        {
            return None;
        }
        // The model built on the first read that needs it, then kept for every later one.
        let baq = self.baq.get_or_init(Baq::default);
        let window = crate::baq::reference_window_for_read(read, "", baq.band_width())?;
        if window.end as usize > reference.contig_length {
            return None;
        }
        let from = window.start.max(1) as usize - 1;
        let to = window.end as usize;
        let offset = window.start - crate::read_utils::start(read);
        // `.ok()` turns an error into `None`, and each `?` returns `None` from this function if
        // there is nothing: the first for an error, the second for a read the model skips.
        let result = baq
            .calc_baq_from_hmm(read, reference.slice(from, to), offset)
            .ok()??;
        Some(crate::baq::encode_bq_tag(&read.base_qualities, &result.bq).into_bytes())
    }

    /// `makeReadTransform()`: four transforms in this order.
    ///
    /// The reference chains five: `consolidateCigar`, `setDefaultBaseQualities`,
    /// `resetOriginalBaseQualities`, `hardClipAdaptorSequence`, `hardClipSoftClippedBases`. This
    /// applies four; `resetOriginalBaseQualities` is missing.
    ///
    /// A step that fails here leaves the read as it was. For the cigar step the reference would
    /// throw instead, for example `"cigar is completely soft-clipped"` (CigarBuilder.java:129).
    fn transform<'r>(
        &self,
        read: &'r BamRecord,
        header: &SamHeader,
    ) -> Result<std::borrow::Cow<'r, BamRecord>, EngineError> {
        // Most reads come out as they went in: a consolidated cigar equal to theirs, qualities
        // present, and nothing to clip. Those are not copied at all.
        if self.untouched(read) {
            return Ok(std::borrow::Cow::Borrowed(read));
        }
        let mut out = read.clone();
        // `consolidateCigar`, which collapses zero-length and repeated elements:
        // `read.setCigar(new CigarBuilder().addAll(read.getCigar()).make());`.
        // **This disagrees with the reference.** The no-argument `CigarBuilder()` is `this(true)`,
        // which removes deletions at the ends, and `make()` is `make(false)`
        // (CigarBuilder.java:49-51, 142-144). The call below passes `false` and `true`, so a cigar
        // that starts or ends with a deletion keeps it here and loses it there.
        let mut builder = crate::cigar_builder::CigarBuilder::new(false);
        let mut consolidated = Ok(out.cigar.clone());
        for element in &out.cigar.elements {
            if builder.add(*element).is_err() {
                consolidated = Err(());
                break;
            }
        }
        if consolidated.is_ok() {
            if let Ok(cigar) = builder.make(true) {
                out.cigar = cigar;
            }
        }
        if self.arguments.default_base_qualities >= 0
            && out.base_qualities.len() < out.read_bases.len()
        {
            out.base_qualities =
                vec![self.arguments.default_base_qualities as u8; out.read_bases.len()];
        }
        // Both clips hand back a copy of the read when they have nothing to cut, which is most
        // reads: no soft clip and an adaptor boundary outside the read (or none). Such a read is
        // returned as it is rather than copied twice.
        // `is_none_or`: true when there is no boundary, or when the closure accepts it.
        let adaptor_outside = crate::read_utils::adaptor_boundary(&out)
            .is_none_or(|boundary| !crate::read_utils::is_inside_read(&out, boundary));
        let soft_clipped = out
            .cigar
            .elements
            .iter()
            .any(|element| element.op == htsjdk_bam::cigar::Op::S);
        if adaptor_outside && !soft_clipped {
            return Ok(std::borrow::Cow::Owned(out));
        }
        let clipped = crate::clipping::hard_clip_adaptor_sequence(&out, Some(header))
            .and_then(|read| crate::clipping::hard_clip_soft_clipped_bases(&read, Some(header), 0));
        Ok(std::borrow::Cow::Owned(clipped.unwrap_or(out)))
    }

    /// Whether [`transform`](Self::transform) would hand back a copy of `read` unchanged: its cigar
    /// consolidates to itself, no default qualities are filled in, no soft clip and no adaptor
    /// boundary inside the read. The same tests in the same order, on the read itself.
    fn untouched(&self, read: &BamRecord) -> bool {
        // `setDefaultBaseQualities` fills in qualities shorter than the bases when asked to.
        if self.arguments.default_base_qualities >= 0
            && read.base_qualities.len() < read.read_bases.len()
        {
            return false;
        }
        // Any soft clip is hard clipped by `hardClipSoftClippedBases`.
        if read
            .cigar
            .elements
            .iter()
            .any(|element| element.op == htsjdk_bam::cigar::Op::S)
        {
            return false;
        }
        // `consolidateCigar`: the cigar rebuilt through `CigarBuilder`, which changes the read
        // only when the rebuilt cigar differs.
        let mut builder = crate::cigar_builder::CigarBuilder::new(false);
        for element in &read.cigar.elements {
            if builder.add(*element).is_err() {
                // The transform keeps the cigar as it is then.
                return crate::read_utils::adaptor_boundary(read)
                    .is_none_or(|boundary| !crate::read_utils::is_inside_read(read, boundary));
            }
        }
        // A cigar the builder refuses to make is kept as it is, as in the transform.
        if builder.make(true).is_ok_and(|cigar| cigar != read.cigar) {
            return false;
        }
        // `hardClipAdaptorSequence` cuts only at a boundary inside the read.
        crate::read_utils::adaptor_boundary(read)
            .is_none_or(|boundary| !crate::read_utils::is_inside_read(read, boundary))
    }

    /// `updateRecalTablesForRead`: only the quality score table and the additional ones are
    /// counted. The read group table is filled by [`BaseRecalibrationEngine::finalize_data`].
    ///
    /// The reference opens with `Utils.validate(!finalized, "FinalizeData() has already been
    /// called")`; that guard is not ported, so counting after finalising is not refused here.
    fn update_tables(
        &mut self,
        read: &BamRecord,
        matrix: &PerReadCovariateMatrix,
        skip: &[bool],
        errors: &Errors<'_>,
    ) -> Result<(), EngineError> {
        // Only the hidden indel flag counts insertions and deletions, so only it reads their
        // qualities.
        let (insertion_quals, deletion_quals) = if self.arguments.compute_indel_bqsr_tables {
            (
                crate::read_utils::base_insertion_qualities(read),
                crate::read_utils::base_deletion_qualities(read),
            )
        } else {
            (Vec::new(), Vec::new())
        };

        for offset in 0..read.read_bases.len() {
            if skip[offset] {
                continue;
            }
            // `cachedEventTypes`, which is one element unless the hidden indel flag is set.
            // `&EventType::VALUES` and `&[EventType::BaseSubstitution]` are both read-only views
            // of a fixed array, so one variable can hold either.
            let events: &[EventType] = if self.arguments.compute_indel_bqsr_tables {
                &EventType::VALUES
            } else {
                &[EventType::BaseSubstitution]
            };
            for event in events.iter().copied() {
                let keys = matrix.covariates_at_offset(offset, event);
                let event_index = event.ordinal() as i32;
                let qual = match event {
                    EventType::BaseSubstitution => read.base_qualities[offset],
                    EventType::BaseInsertion => insertion_quals[offset],
                    EventType::BaseDeletion => deletion_quals[offset],
                };
                // `snpErrors[offset]` and its siblings, by event.
                let is_error = errors.at(event, offset);
                let read_group = keys[READ_GROUP_COVARIATE_DEFAULT_INDEX];
                let base_quality = keys[BASE_QUALITY_COVARIATE_DEFAULT_INDEX];

                increment(
                    &mut self.tally[1],
                    &mut self.tables.all_tables[1],
                    qual,
                    is_error,
                    &[read_group, base_quality, event_index],
                )?;

                // Indexed rather than iterated because the index IS the table this covariate
                // belongs to, which is what `recalTables.getTable(i)` means.
                #[allow(clippy::needless_range_loop)]
                for i in NUM_REQUIRED_COVARITES..self.covariates.size() {
                    let special = keys[i];
                    if special >= 0 {
                        increment(
                            &mut self.tally[i],
                            &mut self.tables.all_tables[i],
                            qual,
                            is_error,
                            &[read_group, base_quality, special, event_index],
                        )?;
                    }
                }
            }
        }
        Ok(())
    }

    /// What this engine counted, as plain values that can cross threads (a table's datum is an
    /// `Rc`): every table's cells with their keys, and the reads it processed. Not a reference
    /// method; it is how a counting thread hands its share to [`BaseRecalibrationEngine::absorb`].
    pub fn counted(&mut self) -> Counted {
        // The tallies first, so the tables hold every count.
        self.flush();
        // Every leaf of every table, with its keys and a copy of its datum, the table's index
        // first so `absorb` puts it back in the same table.
        let cells = self
            .tables
            .all_tables
            .iter()
            .enumerate()
            .flat_map(|(table, nested)| {
                nested
                    .all_leaves()
                    .into_iter()
                    .map(move |(keys, datum)| (table, keys, datum.borrow().clone()))
            })
            .collect();
        Counted {
            cells,
            reads: self.num_reads_processed,
        }
    }

    /// Adds another engine's [`counted`](BaseRecalibrationEngine::counted) cells into these
    /// tables: summed where the cell exists, placed where it does not. The tables are indexed by
    /// key, so the order cells arrive in changes nothing; the sums are exact only for whole-number
    /// errors, so only a run without BAQ may count on several threads (see [`RecalDatum::absorb`]).
    pub fn absorb(&mut self, counted: Counted) -> Result<(), EngineError> {
        for (table, keys, datum) in counted.cells {
            let nested = &mut self.tables.all_tables[table];
            // `get` refuses only a key outside the table's dimensions, which a cell from an
            // engine built on the same covariates cannot have.
            match nested.get(&keys).map_err(EngineError::Nested)? {
                Some(existing) => existing.borrow_mut().absorb(&datum),
                None => nested
                    .put(Rc::new(RefCell::new(datum)), &keys)
                    .map_err(EngineError::Nested)?,
            }
        }
        self.num_reads_processed += counted.reads;
        Ok(())
    }

    /// `finalizeData()`: collapse the quality score table into the read group table, then round.
    ///
    /// The reference refuses a second call with `Utils.validate(!finalized, ...)`; this does not,
    /// and a second call would combine the quality score table into the read group table again.
    pub fn finalize_data(&mut self) -> Result<(), EngineError> {
        // Counts still in the tallies are moved into the tables before anything reads them.
        self.flush();
        collapse_quality_score_table_to_read_group_table(&mut self.tables)?;
        round_table_values(&mut self.tables)?;
        self.finalized = true;
        Ok(())
    }

    /// Moves the [`Tally`]'s cells into `tables`, which hold every count once this has run.
    fn flush(&mut self) {
        // Tally `i` is table `i`'s, as `new` built them.
        for (tally, table) in self.tally.iter_mut().zip(&mut self.tables.all_tables) {
            tally.flush_into(table);
        }
    }

    /// Whether [`BaseRecalibrationEngine::finalize_data`] has run: the reference's private
    /// `finalized`, which it reads through `getFinalRecalibrationTables`.
    pub fn is_finalized(&self) -> bool {
        self.finalized
    }
}

/// One engine's counts, by table index and keys, as [`BaseRecalibrationEngine::counted`] gives them.
#[derive(Debug, Clone)]
pub struct Counted {
    /// Each cell: its table's index, its keys, its datum.
    cells: Vec<(usize, Vec<i32>, RecalDatum)>,
    /// `numReadsProcessed` of the engine that counted them.
    reads: u64,
}

/// The per-read buffers the counting pass keeps between reads.
#[derive(Default)]
struct Scratch {
    /// `isSNP`, `isInsertion`, `isDeletion`: a 1 at each offset with that event, else 0.
    is_snp: Vec<i32>,
    is_insertion: Vec<i32>,
    is_deletion: Vec<i32>,
    /// `skip`: the bases not counted.
    skip: Vec<bool>,
    /// The context covariate's substitution key at each offset, negative for none.
    context: Vec<i32>,
    /// The context covariate's own working buffers.
    context_buffers: crate::covariates::ContextScratch,
    /// The cycle covariate's substitution key at each offset, negative for none.
    cycle: Vec<i32>,
    /// A header and the read group key of each of its `@RG` lines, in its order.
    read_groups: Option<(*const SamHeader, Vec<i32>)>,
}

/// A read's errors by event: the marks themselves when the BAQ array is flat, which is what
/// `calculateFractionalErrorArray` makes of them then, or the fractions it computes.
enum Errors<'a> {
    /// The three mark arrays, by event ordinal, each mark 0 or 1.
    Marks([&'a [i32]; 3]),
    /// `calculateFractionalErrorArray` of each, by event ordinal.
    Fractions([Vec<f64>; 3]),
}

impl Errors<'_> {
    /// The error at `offset` for `event`: a mark widened to `0.0` or `1.0`, or the fraction.
    fn at(&self, event: EventType, offset: usize) -> f64 {
        match self {
            Errors::Marks(marks) => marks[event.ordinal()][offset] as f64,
            Errors::Fractions(fractions) => fractions[event.ordinal()][offset],
        }
    }
}

/// [`increment_datum`] into the engine's [`Tally`] where it counts (see there), every key is inside
/// its table and the quality is the key's, and into the table itself otherwise, which is where the
/// table's own refusal, or the datum's, comes from.
#[inline(always)]
fn increment(
    tally: &mut Tally,
    table: &mut crate::recalibration_tables::NestedIntegerArray,
    qual: u8,
    is_error: f64,
    keys: &[i32],
) -> Result<(), EngineError> {
    // The common case inline: a cell of the tally, one addition. Everything else, the rare
    // cases, is in the out-of-line function below so this stays small enough to inline.
    match tally.counted_cell(qual, keys) {
        Some(count) => {
            count_into(count, is_error);
            // Every cell's count is at most `pending`, so this bounds them all at once.
            tally.pending += 1;
            Ok(())
        }
        None => increment_elsewhere(tally, table, qual, is_error, keys),
    }
}

/// One base into a [`Count`].
#[inline(always)]
fn count_into(count: &mut Count, is_error: f64) {
    // Without BAQ an error is a whole mark, which is what a count holds.
    assert!(
        is_error == 0.0 || is_error == 1.0,
        "a fractional error counted without BAQ"
    );
    // One observation in the low half, and one error in the high half when it is one; the
    // `pending` bound keeps the low half from carrying into the high.
    *count += 1 | (u64::from(is_error == 1.0) << 32);
}

/// [`increment`]'s way for a base its tally does not take as it stands: after the tally is moved
/// into the table when a count could pass `u32::MAX`, or into the table itself.
#[cold]
#[inline(never)]
fn increment_elsewhere(
    tally: &mut Tally,
    table: &mut crate::recalibration_tables::NestedIntegerArray,
    qual: u8,
    is_error: f64,
    keys: &[i32],
) -> Result<(), EngineError> {
    // The tally is full: empty it into the table and count this base afresh. The flushed counts
    // are exact (whole errors), so splitting a cell's count across two flushes changes nothing.
    if tally.counting && tally.pending == u64::from(u32::MAX) {
        tally.flush_into(table);
        if let Some(count) = tally.counted_cell(qual, keys) {
            count_into(count, is_error);
            tally.pending += 1;
            return Ok(());
        }
    }
    // Not the tally's to count: the table itself, with its own refusals.
    increment_datum(table, qual, is_error, keys)
}

/// One cell of a [`Tally`]: how many bases in the low 32 bits, how many of them errors in the
/// high 32, so that one addition counts a base.
type Count = u64;

/// The bases a [`Count`] holds.
fn observations(count: Count) -> u32 {
    // `as u32` keeps the low 32 bits.
    count as u32
}

/// The errors a [`Count`] holds.
fn errors(count: Count) -> u32 {
    (count >> 32) as u32
}

/// One table's counts, flat, as a counting pass WITHOUT BAQ makes them, for the datum each cell
/// becomes when it is moved into the table ([`Tally::flush_into`]). Without BAQ every error a
/// datum is incremented by is 0 or 1, so its mismatches are 0 or `MULTIPLIER` added up, which no
/// order rounds: they are exactly the errors counted here times `MULTIPLIER`, and the datum is the
/// one counting into the table would have made, its reported quality being the cell's quality key.
/// With BAQ the errors are fractions whose sums depend on their order, and the table is counted
/// into directly, as before. The table's `Rc<RefCell>` tree, walked key by key and checked at
/// every level for every base, was half the counting pass.
///
/// The cells are one array per event over the keys inside the table's dimensions; any other key is
/// the table's to refuse. They are moved into the table before any count could pass `u32::MAX`. A
/// covariate's key is the outermost index, read group and quality the inner ones, and an array
/// holds only the rows up to the highest key counted, in room reserved for all of them: reads use
/// the low context and cycle keys only (a quarter of 1024 and a third of 1002 at 151 bases), so
/// the pages of the others are never written nor read by a flush (six counting threads held
/// 130 MB more, and 300 MB at the flush, with every key's cells made).
struct Tally {
    /// Whether this tally counts at all: only without BAQ.
    counting: bool,
    /// The table's dimensions, outermost first: read group, quality, then the covariate (for the
    /// four-key tables), then the event.
    dimensions: Vec<usize>,
    /// Cells per event: every dimension but the event's, multiplied.
    width: usize,
    /// Cells per key of the outermost dimension: the read group and quality dimensions.
    row: usize,
    /// One array per event, its rows up to the highest key counted into.
    cells: Vec<Vec<Count>>,
    /// Increments since the last flush, which bounds every cell's count.
    pending: u64,
}

impl Tally {
    fn new(dimensions: &[usize], counting: bool) -> Tally {
        // The read group table, of two dimensions, is never counted into.
        let counting = counting && dimensions.len() >= 3;
        // `width` is every cell of one event; `row` is one outermost key's cells, the unit an
        // array grows by. No cell array exists until a base is counted into it.
        Tally {
            counting,
            dimensions: dimensions.to_vec(),
            width: dimensions[..dimensions.len() - 1].iter().product(),
            row: match dimensions {
                [_, qualities, _] => *qualities,
                [groups, qualities, _, _] => groups * qualities,
                _ => 1,
            },
            cells: vec![Vec::new(); dimensions.last().copied().unwrap_or(0)],
            pending: 0,
        }
    }

    /// The cell a base of quality `qual` at `keys` is counted into: `None` where this tally does
    /// not count, where `new RecalDatum(1, isError, qual)` would refuse the quality, where the
    /// quality is not the quality key (a key the tally keeps instead of a quality in every cell),
    /// where a count could pass `u32::MAX`, and for a key outside its dimension.
    #[inline(always)]
    fn counted_cell(&mut self, qual: u8, keys: &[i32]) -> Option<&mut Count> {
        // `(qual as i8) < 0` is a quality above 127, which `RecalDatum`'s byte refuses.
        if !self.counting
            || (qual as i8) < 0
            || keys.get(1) != Some(&(qual as i32))
            || self.pending >= u64::from(u32::MAX)
        {
            return None;
        }
        self.cell(keys)
    }

    /// The cell for `keys`; `None` for a key outside its dimension or a table of another shape.
    #[inline(always)]
    fn cell(&mut self, keys: &[i32]) -> Option<&mut Count> {
        // A negative key is a huge one as a `u32`, so one comparison checks both ends.
        let inside =
            |key: i32, width: usize| ((key as u32 as usize) < width).then_some(key as usize);
        // The flat index: quality fastest, then read group, then the covariate key. Putting the
        // covariate outermost is what lets an array stop at the highest covariate key counted.
        let (at, event) = match (keys, &self.dimensions[..]) {
            (&[read_group, quality, event], &[d0, d1, d2]) => (
                inside(read_group, d0)? * d1 + inside(quality, d1)?,
                inside(event, d2)?,
            ),
            (&[read_group, quality, middle, event], &[d0, d1, d2, d3]) => (
                (inside(middle, d2)? * d0 + inside(read_group, d0)?) * d1 + inside(quality, d1)?,
                inside(event, d3)?,
            ),
            _ => return None,
        };
        // Past the rows made so far: grow to this row, out of line as it is rare.
        let cells = &mut self.cells[event];
        if at >= cells.len() {
            return Some(Tally::grow(cells, at, self.row, self.width));
        }
        Some(&mut cells[at])
    }

    /// `cells` made long enough for `at`'s row, `at` being inside the table's `width`.
    #[cold]
    #[inline(never)]
    fn grow(cells: &mut Vec<Count>, at: usize, row: usize, width: usize) -> &mut Count {
        if cells.capacity() == 0 {
            // Address space only: a page is mapped once a row on it is.
            cells.reserve_exact(width);
        }
        // Whole rows up to and including `at`'s, the new ones zero.
        cells.resize((at / row + 1) * row, 0);
        &mut cells[at]
    }

    /// Every counted cell into `table`, placed where the table has none and added where it has one
    /// (exact, the errors being whole: see [`RecalDatum::absorb`]); the tally is empty after.
    fn flush_into(&mut self, table: &mut crate::recalibration_tables::NestedIntegerArray) {
        let (groups, qualities) = (self.dimensions[0], self.dimensions[1]);
        let four = self.dimensions.len() == 4;
        // Cells in index order. The tables are keyed, so the order cells are placed in does not
        // show in them.
        for (event, cells) in self.cells.iter_mut().enumerate() {
            for (at, &count) in cells.iter().enumerate() {
                // A cell no base reached: the table gets no datum for it, as without the tally.
                if observations(count) == 0 {
                    continue;
                }
                // The keys back from the place `cell` made of them.
                let (rest, quality) = ((at / qualities), (at % qualities) as i32);
                let mut keys = vec![(rest % groups) as i32, quality];
                if four {
                    keys.push((rest / groups) as i32);
                }
                keys.push(event as i32);
                // `numObservations` the bases, `numMismatches` the errors times `MULTIPLIER`, and
                // the reported quality the cell's quality key, which is every base's quality.
                let datum = RecalDatum::from_scaled_counts(
                    i64::from(observations(count)),
                    f64::from(errors(count)) * crate::recal_datum::MULTIPLIER,
                    keys[1] as i8,
                );
                // Every key is inside the table's dimensions, so neither call can refuse.
                match table.get(&keys).expect("a key inside the table") {
                    Some(existing) => existing.borrow_mut().absorb(&datum),
                    None => table
                        .put(Rc::new(RefCell::new(datum)), &keys)
                        .expect("a key inside the table"),
                }
            }
            // The array freed, not cleared: its memory goes back until a base needs it again.
            *cells = Vec::new();
        }
        self.pending = 0;
    }
}

/// `RecalUtils.incrementDatum*keys`: increment where there is a datum, create one where there is
/// not. The created datum has **one** observation and the reported quality of the base.
///
/// The key count picks the getter the reference calls: `get3Keys` for the quality score table,
/// `get4Keys` for an additional one; both check every key, unlike the varargs `get`. `qual as i8`
/// reads the unsigned byte as Java's signed one, so a quality above 127 is refused as negative by
/// [`RecalDatum::new`], as `createDatumObject` would be.
fn increment_datum(
    table: &mut crate::recalibration_tables::NestedIntegerArray,
    qual: u8,
    is_error: f64,
    keys: &[i32],
) -> Result<(), EngineError> {
    // A key the table refuses ends the counting with the getter's error, as its exception would.
    let existing = match keys.len() {
        3 => table.get3_keys(keys[0], keys[1], keys[2]),
        4 => table.get4_keys(keys[0], keys[1], keys[2], keys[3]),
        _ => table.get(keys),
    }
    .map_err(EngineError::Nested)?;

    match existing {
        // `existingDatum.increment(1L, isError)`: one more observation, `isError` more errors.
        Some(datum) => datum.borrow_mut().increment(1, is_error),
        // `table.put(createDatumObject(qual, isError), keys)`.
        None => {
            let datum: SharedDatum = Rc::new(RefCell::new(
                RecalDatum::new(1, is_error, qual as i8).map_err(EngineError::Datum)?,
            ));
            table.put(datum, keys).map_err(EngineError::Nested)?;
        }
    }
    Ok(())
}

/// `RecalUtils.updatePlatformForRead` with neither `FORCE_PLATFORM` nor `DEFAULT_PLATFORM`, which
/// no tool here declares.
///
/// A read with no `RG` tag, or one naming a group the header lacks, is let through here. The
/// reference reads `readGroup.getPlatform()` from the record `getSAMReadGroupRecord` returned,
/// which for a read with no `RG` tag is null (ReadUtils.java:229-231).
fn no_platform_refusal(read: &BamRecord, header: &SamHeader) -> Result<(), EngineError> {
    // `getSAMReadGroupRecord`: the read's `RG` string, looked up by ID; `None` for no tag, a
    // tag that is not a string, or an ID the header lacks.
    let group = read
        .tags
        .with_str(htsjdk_bam::tag::Tag::new(b"RG"), |name| {
            let name = name?;
            header.read_groups.iter().find(|group| group.id == name)
        });
    // `is_some_and(..)` is true only when there is a group and the lambda accepts it.
    if group.is_some_and(|group| group.attributes.get("PL").is_none()) {
        // `UserException.MalformedRead(read, message)`: `"Read %s is malformed: %s"`, the read
        // printed by `commonToString` as `name contig:start-end`. That form is the mapped one;
        // BQSR's `MAPPED` filter keeps unmapped reads, printed `name UNMAPPED`, from reaching here.
        let name = &read.read_name;
        let contig = usize::try_from(read.reference_index)
            .ok()
            .and_then(|index| header.sequences.get(index))
            .map_or("*", |sequence| sequence.name.as_str());
        return Err(EngineError::NoPlatform(format!(
            "Read {name} {contig}:{}-{} is malformed: The input .bam file contains reads with no \
             platform information. First observed at read with name = {name}",
            crate::read_utils::start(read),
            crate::read_utils::end(read),
        )));
    }
    Ok(())
}

/// `collapseQualityScoreTableToReadGroupTable`.
///
/// The read group table is never counted into: it is marginalised out of the quality score table
/// here, which is the only place `RecalDatum::combine` runs in BQSR. That is why a read group's
/// reported quality is an estimate recomputed from expected errors rather than an average.
pub fn collapse_quality_score_table_to_read_group_table(
    tables: &mut RecalibrationTables,
) -> Result<(), EngineError> {
    // The leaves are collected before the loop, so the walk does not hold a borrow of `tables`
    // while the loop writes to the read group table.
    let leaves = tables.quality_score_table().all_leaves();
    for (keys, qual_datum) in leaves {
        // `readGroupIndex = 0` and `errorModeIndex = 2` in the reference.
        let read_group = keys[0];
        let event = keys[2];
        let existing = tables
            .read_group_table()
            .get(&[read_group, event])
            .map_err(EngineError::Nested)?;
        match existing {
            None => {
                // `new RecalDatum(qualDatum)`, a copy: the two tables do not share this one.
                let copy = qual_datum.borrow().clone();
                tables
                    .read_group_table_mut()
                    .put(Rc::new(RefCell::new(copy)), &[read_group, event])
                    .map_err(EngineError::Nested)?;
            }
            // `rgDatum.combine(qualDatum)`: the counts summed, the reported quality re-estimated.
            Some(datum) => {
                // A copy, so the read of `qual_datum` ends before `datum` is borrowed to write.
                let other = qual_datum.borrow().clone();
                datum
                    .borrow_mut()
                    .combine(&other)
                    .map_err(EngineError::Datum)?;
            }
        }
    }
    Ok(())
}

/// `roundTableValues(rt)`: trim every datum to what a file would hold.
///
/// The empirical quality is an integer and needs no rounding, which the reference's own comment
/// says.
pub fn round_table_values(tables: &mut RecalibrationTables) -> Result<(), EngineError> {
    for table in &tables.all_tables {
        for (_, datum) in table.all_leaves() {
            let mismatches = round_to_n_decimal_places(
                datum.borrow().num_mismatches(),
                NUMBER_ERRORS_DECIMAL_PLACES,
            )?;
            let reported = round_to_n_decimal_places(
                datum.borrow().reported_quality(),
                REPORTED_QUALITY_DECIMAL_PLACES,
            )?;
            // Both values are read before either is written; neither setter touches the other's
            // field, so the result is the reference's read-set, read-set order.
            datum
                .borrow_mut()
                .set_num_mismatches(mismatches)
                .map_err(EngineError::Datum)?;
            datum
                .borrow_mut()
                .set_reported_quality(reported)
                .map_err(EngineError::Datum)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_indel_mark_is_clamped_away_at_the_ends() {
        let mut is_del = vec![0i32; 4];
        // -1 is a forward read's `1D3M`, the deletion before the first base: no mark, no panic.
        update_indel(&mut is_del, -1);
        assert_eq!(is_del, vec![0, 0, 0, 0]);
        // 4 is a reverse read's `3M1D` on a read of four: one past the end, dropped too.
        update_indel(&mut is_del, 4);
        assert_eq!(is_del, vec![0, 0, 0, 0]);
        // The last base itself is inside and takes the mark.
        update_indel(&mut is_del, 3);
        assert_eq!(is_del, vec![0, 0, 0, 1]);
    }

    #[test]
    fn a_flat_baq_array_leaves_the_marks_alone() {
        // Every base is `NO_BAQ_UNCERTAINTY`, so no block opens and each fraction is its mark as a
        // double: the default run, BAQ off, sees exactly its 0/1 errors.
        let errors = vec![0, 1, 0, 0];
        let flat = flat_baq_array(4);
        assert_eq!(
            calculate_fractional_error_array(&errors, &flat).unwrap(),
            vec![0.0, 1.0, 0.0, 0.0]
        );
    }

    #[test]
    fn a_block_reaches_one_base_before_it_and_one_after_it() {
        // The uncertain run is at indexes 1 and 2. The block starts one base EARLIER, at 0, and the
        // base that closes it, at 3, is inside it too: the store runs from `blockStartIndex - 1` to
        // the index that ended the block. So the one error is spread over four bases and not three,
        // and nothing outside the read is left at zero.
        let errors = vec![1, 0, 0, 0];
        let baq = vec![64, 60, 60, 64];
        let out = calculate_fractional_error_array(&errors, &baq).unwrap();
        assert_eq!(out, vec![0.25, 0.25, 0.25, 0.25]);
    }

    #[test]
    fn the_lengths_must_agree() {
        // Checked before anything is allocated, with the reference's `GATKException` text.
        assert_eq!(
            calculate_fractional_error_array(&[0; 3], &[64; 4])
                .unwrap_err()
                .message(),
            "Array length mismatch detected. Malformed read?"
        );
    }

    #[test]
    fn rounding_adds_the_ulp_before_it_rounds() {
        // `1.005 * 100` is just under 100.5; the ulp added first lifts it over: 1.01, not 1.0.
        assert_eq!(round_to_n_decimal_places(1.005, 2).unwrap(), 1.01);
        // Zero's ulp is `Double.MIN_VALUE`, far too small to move it off 0 once rounded.
        assert_eq!(round_to_n_decimal_places(0.0, 2).unwrap(), 0.0);
        // `Utils.validateArg(n > 0, ..)`: zero places is refused with the reference's message.
        assert_eq!(
            round_to_n_decimal_places(1.0, 0).unwrap_err().message(),
            "must round to at least one decimal place"
        );
    }
}
