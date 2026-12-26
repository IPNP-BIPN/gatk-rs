//! `BaseRecalibrationEngine`, ported from
//! `org.broadinstitute.hellbender.utils.recalibration` (GATK 4.6.2.0).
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
//! `enableBAQ` is **false** by default, so the ordinary run uses a flat array of the constant 64 and
//! the whole hidden Markov model is skipped. It is also skipped when the read has no errors at all,
//! whatever the flag says, "for efficiency reasons": for Illumina data about 85% of reads take that
//! branch.
//!
//! # An indel is marked at a different base on each strand
//!
//! A deletion marks `readPos - 1` on a forward read and `readPos` on a reverse one; an insertion
//! marks `readPos - 1` **before** advancing on a forward read and `readPos` **after** advancing on a
//! reverse one. Both are the base on the far side of the event, and both are clamped away rather
//! than wrapping when the event is at an end: `1D9M` and `1I9M` mark nothing, while `9M1D` and
//! `9M1I` mark the last base.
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

/// `BAQ.NO_BAQ_UNCERTAINTY`, the value a flat BAQ array is filled with.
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
    pub covariates: RecalibrationArguments,
    /// `--enable-baq`, whose default is **false**.
    pub enable_baq: bool,
    /// `--bqsr-baq-gap-open-penalty`, Phred scaled, which only BAQ reads.
    pub baq_gap_open_penalty: f64,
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
    /// `--use-original-qualities`.
    pub use_original_base_qualities: bool,
}

impl Default for EngineArguments {
    fn default() -> Self {
        EngineArguments {
            covariates: RecalibrationArguments::default(),
            enable_baq: false,
            baq_gap_open_penalty: crate::baq::DEFAULT_GOP,
            compute_indel_bqsr_tables: false,
            preserve_qscores_less_than: MIN_USABLE_Q_SCORE,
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
    /// A cigar operator the counting loop does not know.
    UnsupportedCigarOperator(String),
    /// `UserException.MalformedRead`: a read group with no platform, which nothing here defaults.
    NoPlatform(String),
    /// The constructor's `UserException` on a header with no read group.
    NoReadGroups,
    /// `updatePlatformForRead` on a read whose `RG` names no group of the header.
    NoReadGroup,
    /// The reference query of a read that ends past its contig.
    PastContigEnd {
        contig: String,
        start: i32,
        stop: i32,
        contig_length: usize,
    },
    /// `resetOriginalBaseQualities` on an `OQ` tag that is no FASTQ text.
    OriginalQualities(crate::read_utils::InvalidFastqCharacter),
    /// The BAQ model's own refusals and its tag's.
    Baq(crate::baq::BaqError),
    /// `consolidateCigar`.
    Cigar(crate::cigar_builder::CigarError),
    /// The adaptor's or the soft clips' hard clip.
    Clip(crate::clipping::ClipError),
    Covariate(CovariateError),
    Nested(NestedArrayError),
    Datum(RecalDatumError),
    /// `Arrays.fill` over the bases of a known site that ends before it starts.
    ReversedSite {
        from: usize,
        to: usize,
    },
    /// `new QuantizationInfo` after the last read, on `--quantizing-levels`.
    Quantizer(crate::qual_quantizer::QuantizerError),
}

impl EngineError {
    /// The Java class the reference throws, which decides the exit status: a `UserException`
    /// leaves 2 and anything else 3.
    pub fn java_class(&self) -> &'static str {
        match self {
            EngineError::ArrayLengthMismatch | EngineError::UnsupportedCigarOperator(_) => {
                "org.broadinstitute.hellbender.exceptions.GATKException"
            }
            EngineError::NoPlatform(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$MalformedRead"
            }
            EngineError::NoReadGroups => "org.broadinstitute.hellbender.exceptions.UserException",
            EngineError::NoReadGroup => "java.lang.NullPointerException",
            EngineError::PastContigEnd { .. } => "htsjdk.samtools.SAMException",
            EngineError::OriginalQualities(_) => {
                crate::read_utils::InvalidFastqCharacter::JAVA_CLASS
            }
            EngineError::Baq(error) => error.java_class(),
            EngineError::Cigar(error) => error.java_class(),
            EngineError::Clip(error) => error.java_class(),
            EngineError::Covariate(error) => error.java_class(),
            EngineError::Quantizer(error) => error.java_class(),
            EngineError::Nested(error) => error.java_class(),
            EngineError::RoundToZeroPlaces
            | EngineError::Datum(_)
            | EngineError::ReversedSite { .. } => "java.lang.IllegalArgumentException",
        }
    }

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
            EngineError::NoPlatform(message) => message.clone(),
            EngineError::NoReadGroups => {
                "Number of read groups must be >= 1, but is 0".to_string()
            }
            EngineError::NoReadGroup => {
                "Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getPlatform()\" because \"readGroup\" is null".to_string()
            }
            EngineError::PastContigEnd {
                contig,
                start,
                stop,
                contig_length,
            } => format!(
                "Query asks for data past end of contig. Query contig {contig} start:{start} stop:{stop} contigLength:{contig_length}"
            ),
            EngineError::OriginalQualities(error) => error.message(),
            EngineError::Baq(error) => error.message(),
            EngineError::Cigar(error) => error.message().to_string(),
            EngineError::Clip(error) => error.message(),
            EngineError::Covariate(error) => error.message(),
            EngineError::Nested(error) => error.message(),
            EngineError::Datum(error) => error.message(),
            EngineError::ReversedSite { from, to } => format!("fromIndex({from}) > toIndex({to})"),
            EngineError::Quantizer(error) => error.message(),
        }
    }
}

/// `MathUtils.roundToNDecimalPlaces(in, n)`.
///
/// **The ulp is added before the rounding**, not after, which is not the same as rounding twice. It
/// exists so that a table kept in memory equals one written to a file and read back, and the golden
/// carries the values on both sides of a half to show it.
pub fn round_to_n_decimal_places(value: f64, places: i32) -> Result<f64, EngineError> {
    if places <= 0 {
        return Err(EngineError::RoundToZeroPlaces);
    }
    let multiplier = crate::math_utils::pow10(places as f64);
    // `Math.ulp(in)`: the distance to the next representable double.
    let ulp = ulp(value);
    Ok(jmath::math::round((value + ulp) * multiplier) as f64 / multiplier)
}

/// `Math.ulp(x)`.
fn ulp(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    let x = x.abs();
    if x == 0.0 {
        return f64::from_bits(1);
    }
    let next = f64::from_bits(x.to_bits() + 1);
    next - x
}

/// `flatBAQArray(read)`: no alignment uncertainty anywhere.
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
    let mut read_pos = 0usize;
    let mut ref_pos = 0usize;
    let mut events = 0;
    let reverse = crate::read::is_reverse_strand(record);

    for element in &record.cigar.elements {
        let length = element.length as usize;
        match element.op {
            Op::M | Op::Eq | Op::X => {
                let bases = &record.read_bases[read_pos..][..length];
                let reference = &reference_bases[ref_pos..][..length];
                for ((mark, base), reference) in snp[read_pos..][..length]
                    .iter_mut()
                    .zip(bases)
                    .zip(reference)
                {
                    // `BaseUtils.basesAreEqual`, which upper-cases both sides.
                    *mark = i32::from(!base.eq_ignore_ascii_case(reference));
                    events += *mark;
                }
                read_pos += length;
                ref_pos += length;
            }
            Op::D => {
                let index = if reverse {
                    read_pos as i64
                } else {
                    read_pos as i64 - 1
                };
                update_indel(is_del, index);
                ref_pos += length;
            }
            Op::N => ref_pos += length,
            Op::I => {
                // Forward marks before advancing, reverse marks after: both name the base on the
                // far side of the insertion.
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
            Op::H | Op::P => {}
        }
    }

    // Summed afterwards, because two events can mark the same base and it must count once.
    events += is_del.iter().sum::<i32>() + is_ins.iter().sum::<i32>();
    Ok(events)
}

/// `updateIndel(indel, index)`: clamped away at both ends rather than wrapping.
fn update_indel(indel: &mut [i32], index: i64) {
    if index >= 0 && (index as usize) < indel.len() {
        indel[index as usize] = 1;
    }
}

/// `calculateFractionalErrorArray(errorArray, baqArray)`.
///
/// Each error inside a block of BAQ uncertainty is spread evenly over the block, and **the block
/// starts one base before** the first uncertain one: `Math.max(0, blockStartIndex - 1)`. With a flat
/// BAQ array there are no blocks and the fractions are the marks themselves, which is what the
/// default run produces.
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

fn store_errors_in_block(i: i64, block_start: i64, error_array: &[i32], fractional: &mut [f64]) {
    let from = (block_start - 1).max(0);
    let mut total = 0;
    for j in from..=i {
        total += error_array[j as usize];
    }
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
pub fn calculate_known_sites(
    record: &BamRecord,
    known_sites: &[SimpleInterval],
) -> Result<Vec<bool>, EngineError> {
    let spans: Vec<(i32, i32)> = known_sites
        .iter()
        .map(|site| (site.start, site.end))
        .collect();
    let mut covered = Vec::new();
    known_sites_into(record, &spans, &mut covered)?;
    Ok(covered)
}

/// [`calculate_known_sites`] over the sites' `(start, end)` on the read's contig, into `covered`.
fn known_sites_into(
    record: &BamRecord,
    known_sites: &[(i32, i32)],
    covered: &mut Vec<bool>,
) -> Result<(), EngineError> {
    let read_length = record.read_bases.len();
    covered.clear();
    covered.resize(read_length, false);
    if known_sites.is_empty() {
        return Ok(());
    }
    let soft_start = crate::read_utils::soft_start(record);
    let soft_end = crate::read_utils::soft_end(record);

    for &(site_start, site_end) in known_sites {
        if site_end < soft_start || site_start > soft_end {
            continue;
        }
        let (start_index, start_op) = crate::read_utils::read_index_for_read(record, site_start);
        let mut feature_start = if start_index == -1 { 0 } else { start_index };
        if start_op == Some(Op::D) {
            feature_start -= 1;
        }
        let (end_index, _) = crate::read_utils::read_index_for_read(record, site_end);
        let mut feature_end = if end_index == -1 {
            read_length as i32
        } else {
            end_index
        };
        if feature_start > read_length as i32 {
            feature_start = read_length as i32;
            feature_end = read_length as i32;
        }
        let from = feature_start.max(0) as usize;
        let to = (feature_end + 1).min(read_length as i32).max(0) as usize;
        if from > to {
            return Err(EngineError::ReversedSite { from, to });
        }
        covered[from..to].fill(true);
    }
    Ok(())
}

/// `calculateSkipArray(read, knownSites)`: a base is skipped when it is not a regular base, when its
/// quality is below the preserve threshold, or when a known site covers it.
pub fn calculate_skip_array(
    record: &BamRecord,
    known_sites: &[SimpleInterval],
    preserve_qscores_less_than: i32,
) -> Result<Vec<bool>, EngineError> {
    let spans: Vec<(i32, i32)> = known_sites
        .iter()
        .map(|site| (site.start, site.end))
        .collect();
    let mut skip = Vec::new();
    skip_into(record, &spans, preserve_qscores_less_than, &mut skip)?;
    Ok(skip)
}

/// [`calculate_skip_array`] over the sites' spans, into `skip`.
fn skip_into(
    record: &BamRecord,
    known_sites: &[(i32, i32)],
    preserve_qscores_less_than: i32,
    skip: &mut Vec<bool>,
) -> Result<(), EngineError> {
    known_sites_into(record, known_sites, skip)?;
    // A base past the qualities is of quality 0.
    let qualities = record.base_qualities.iter().chain(std::iter::repeat(&0));
    for ((known, base), &quality) in skip.iter_mut().zip(&record.read_bases).zip(qualities) {
        let base = base.to_ascii_uppercase();
        let regular = (base == b'A') | (base == b'C') | (base == b'G') | (base == b'T');
        // Java's qualities are signed bytes: one of 128 or more is below any threshold.
        *known |= !regular | (i32::from(quality as i8) < preserve_qscores_less_than);
    }
    Ok(())
}

/// Some of one contig's bases: `bases` are the contig's from the zero-based `start` on, and
/// `contig_length` is the whole contig's, which is what spans are clamped to. A whole contig is the
/// window that starts at zero and holds it all.
#[derive(Debug, Clone, Copy)]
pub struct ReferenceWindow<'a> {
    pub bases: &'a [u8],
    pub start: usize,
    pub contig_length: usize,
}

impl<'a> ReferenceWindow<'a> {
    /// The contig's bases `[from, to)`, zero-based, which the window must hold.
    fn slice(&self, from: usize, to: usize) -> &'a [u8] {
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
    pub arguments: EngineArguments,
    pub covariates: StandardCovariateList,
    pub tables: RecalibrationTables,
    /// `new BAQ(BAQGOP)`, made the first time a read is BAQ'ed: its emission table is 49 MB, which a run
    /// without BAQ, the default, never reads.
    baq: std::cell::OnceCell<Baq>,
    /// What the counting pass has counted and not yet moved into `tables`: see [`Tally`].
    tally: Vec<Tally>,
    scratch: Scratch,
    finalized: bool,
    num_reads_processed: u64,
}

impl BaseRecalibrationEngine {
    pub fn new(
        arguments: EngineArguments,
        header: &SamHeader,
    ) -> Result<BaseRecalibrationEngine, EngineError> {
        let covariates = StandardCovariateList::from_header(&arguments.covariates, header)
            .map_err(EngineError::Covariate)?;
        if header.read_groups.is_empty() {
            return Err(EngineError::NoReadGroups);
        }
        let tables = RecalibrationTables::new(&covariates).map_err(EngineError::Nested)?;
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

    pub fn num_reads_processed(&self) -> u64 {
        self.num_reads_processed
    }

    /// `processRead(read, refDS, knownSites)`.
    ///
    /// The read is transformed first: the cigar is consolidated, default qualities are filled in,
    /// original qualities are restored, and then the adaptor **and the soft clips** are hard clipped
    /// away. The read the covariates see is not the read in the file.
    pub fn process_read(
        &mut self,
        original: &BamRecord,
        header: &SamHeader,
        contig_bases: &[u8],
        known_sites: &[SimpleInterval],
    ) -> Result<(), EngineError> {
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
        let read = self.transform(original, header)?;
        let read = &*read;
        if read.read_bases.is_empty() {
            // The whole read was inside the adaptor.
            return Ok(());
        }
        no_platform_refusal(read, header, &self.arguments.covariates)?;

        let length = read.read_bases.len();
        // Buffers kept from read to read: the counting pass made a dozen vectors a read.
        let mut scratch = std::mem::take(&mut self.scratch);
        for marks in [
            &mut scratch.is_snp,
            &mut scratch.is_insertion,
            &mut scratch.is_deletion,
        ] {
            marks.clear();
            marks.resize(length, 0);
        }
        let Scratch {
            is_snp,
            is_insertion,
            is_deletion,
            ..
        } = &mut scratch;
        // `queryAndPrefetch(read.getContig(), read.getStart(), read.getEnd())`: the read's own span.
        let span_start = crate::read_utils::start(read).max(1) as usize - 1;
        let span_end = crate::read_utils::end(read) as usize;
        if span_end > reference.contig_length {
            self.scratch = scratch;
            return Err(EngineError::PastContigEnd {
                contig: contig_name(read, header).to_string(),
                start: crate::read_utils::start(read),
                stop: crate::read_utils::end(read),
                contig_length: reference.contig_length,
            });
        }
        let reference_bases = reference.slice(span_start, span_end);
        let n_errors =
            calculate_is_snp_or_indel(read, reference_bases, is_snp, is_insertion, is_deletion);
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
            match self.calculate_baq_array(read, header, reference) {
                Err(error) => {
                    self.scratch = scratch;
                    return Err(error);
                }
                Ok(Some(array)) => Some(array),
                // "some reads just can't be BAQ'ed". The read is still counted as processed and
                // then dropped, because the reference's `if (baqArray != null)` guards only the
                // counting and `numReadsProcessed++` is outside it.
                Ok(None) => {
                    self.scratch = scratch;
                    self.num_reads_processed += 1;
                    return Ok(());
                }
            }
        };

        let counted = (|| {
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
            let mut matrix = PerReadCovariateMatrix::new(length, self.covariates.size());
            self.covariates
                .populate_per_read_covariate_matrix(read, header, &mut matrix, true)
                .map_err(EngineError::Covariate)?;
            skip_into(
                read,
                known_sites,
                self.arguments.preserve_qscores_less_than,
                skip,
            )?;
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
        let read_group = match known {
            Some(key) => key,
            // No group of that ID, or no `RG` string: the covariate's own refusal.
            None => covariates
                .read_group
                .key_for_read(read, header)
                .map_err(EngineError::Covariate)?,
        };
        crate::covariates::QualityScoreCovariate::in_read(read).map_err(EngineError::Covariate)?;
        covariates
            .context
            .substitution_keys(read, Some(header), &mut scratch.context)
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
        )?;
        let fractions = match baq_array {
            None => None,
            Some(baq_array) => Some(calculate_fractional_error_array(
                &scratch.is_snp,
                baq_array,
            )?),
        };
        let substitution = EventType::BaseSubstitution.ordinal() as i32;
        let [_, quality_table, context_table, cycle_table] = &mut self.tables.all_tables[..] else {
            unreachable!("the standard covariates make four tables");
        };
        let [_, quality_tally, context_tally, cycle_tally] = &mut self.tally[..] else {
            unreachable!("one tally a table");
        };
        if fractions.is_none()
            && count_marks(
                [quality_tally, context_tally, cycle_tally],
                read_group,
                substitution,
                &read.base_qualities,
                scratch,
            )
        {
            return Ok(());
        }
        for offset in 0..read.read_bases.len() {
            if scratch.skip[offset] {
                continue;
            }
            let qual = read.base_qualities[offset];
            // The quality covariate's key, which is the quality itself.
            let base_quality = qual as i32;
            let is_error = match &fractions {
                None => scratch.is_snp[offset] as f64,
                Some(fractions) => fractions[offset],
            };
            increment(
                quality_tally,
                quality_table,
                qual,
                is_error,
                &[read_group, base_quality, substitution],
            )?;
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
    /// `ADD_TAG` writes the **encoded** tag, `(char)(quality - baq + 64)`, and `getBAQTag` reads
    /// those characters straight back out. So what reaches `calculateFractionalErrorArray` is the
    /// tag's encoding and not the model's qualities, and `NO_BAQ_UNCERTAINTY` being 64 is exactly
    /// the character for "the BAQ equals the quality". A port that passed the model's `bq` array
    /// would detect completely different blocks.
    ///
    /// The model runs over the **reference window**, not the read's span, and answers nothing when
    /// that window runs past the contig, which is the "some reads just can't be BAQ'ed" case.
    fn calculate_baq_array(
        &self,
        read: &BamRecord,
        header: &SamHeader,
        reference: &ReferenceWindow<'_>,
    ) -> Result<Option<Vec<u8>>, EngineError> {
        // `excludeReadFromBAQ`: unmapped, vendor-failed or duplicate reads are given no tag, so the
        // caller drops the read, unless the file already gave it one.
        if crate::read::is_unmapped(read)
            || crate::read::fails_vendor_quality_check(read)
            || crate::read::is_duplicate(read)
        {
            return Ok(read.tags.with_str(htsjdk_bam::tag::Tag::new(b"BQ"), |tag| {
                tag.map(|tag| tag.as_bytes().to_vec())
            }));
        }
        let baq = self
            .baq
            .get_or_init(|| Baq::new(self.arguments.baq_gap_open_penalty));
        let Some(window) = crate::baq::reference_window_for_read(read, "", baq.band_width()) else {
            return Ok(None);
        };
        if window.end as usize > reference.contig_length {
            return Ok(None);
        }
        let from = window.start.max(1) as usize - 1;
        let to = window.end as usize;
        let offset = window.start - crate::read_utils::start(read);
        baq.calc_baq_from_hmm(read, reference.slice(from, to), offset)
            .and_then(|result| {
                result
                    .map(|result| {
                        let locus = || {
                            format!(
                                "{} {}:{}-{}",
                                read.read_name,
                                contig_name(read, header),
                                crate::read_utils::start(read),
                                crate::read_utils::end(read)
                            )
                        };
                        crate::baq::encode_bq_tag(&read.base_qualities, &result.bq, locus)
                    })
                    .transpose()
            })
            .map_err(EngineError::Baq)
    }

    /// `makeReadTransform()`: five transforms in this order.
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
        out.cigar = consolidated_cigar(&out.cigar).map_err(EngineError::Cigar)?;
        if self.arguments.default_base_qualities >= 0
            && out.base_qualities.len() < out.read_bases.len()
        {
            out.base_qualities =
                vec![self.arguments.default_base_qualities as u8; out.read_bases.len()];
        }
        if self.arguments.use_original_base_qualities {
            let original = crate::read_utils::original_base_qualities(&out)
                .map_err(EngineError::OriginalQualities)?;
            if let Some(original) = original {
                out.base_qualities = original;
            }
        }
        // Both clips hand back a copy of the read when they have nothing to cut, which is most
        // reads: no soft clip and an adaptor boundary outside the read (or none). Such a read is
        // returned as it is rather than copied twice.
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
        crate::clipping::hard_clip_adaptor_sequence(&out, Some(header))
            .and_then(|read| crate::clipping::hard_clip_soft_clipped_bases(&read, Some(header), 0))
            .map(std::borrow::Cow::Owned)
            .map_err(EngineError::Clip)
    }

    /// Whether [`transform`](Self::transform) would hand back a copy of `read` unchanged: its cigar
    /// consolidates to itself, no default or original qualities are put in, no soft clip and no
    /// adaptor boundary inside the read. The same tests in the same order, on the read itself.
    fn untouched(&self, read: &BamRecord) -> bool {
        if self.arguments.use_original_base_qualities
            && read.tags.contains(htsjdk_bam::tag::Tag::new(b"OQ"))
        {
            return false;
        }
        if self.arguments.default_base_qualities >= 0
            && read.base_qualities.len() < read.read_bases.len()
        {
            return false;
        }
        if read
            .cigar
            .elements
            .iter()
            .any(|element| element.op == htsjdk_bam::cigar::Op::S)
        {
            return false;
        }
        // A refused cigar is the transform's to refuse.
        if consolidated_cigar(&read.cigar).as_ref() != Ok(&read.cigar) {
            return false;
        }
        crate::read_utils::adaptor_boundary(read)
            .is_none_or(|boundary| !crate::read_utils::is_inside_read(read, boundary))
    }

    /// `updateRecalTablesForRead`: only the quality score table and the additional ones are counted.
    /// The read group table is filled by [`BaseRecalibrationEngine::finalize_data`].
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
        self.flush();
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
    pub fn finalize_data(&mut self) -> Result<(), EngineError> {
        self.flush();
        collapse_quality_score_table_to_read_group_table(&mut self.tables)?;
        round_table_values(&mut self.tables)?;
        self.finalized = true;
        Ok(())
    }

    /// Moves the [`Tally`]'s cells into `tables`, which hold every count once this has run.
    fn flush(&mut self) {
        for (tally, table) in self.tally.iter_mut().zip(&mut self.tables.all_tables) {
            tally.flush_into(table);
        }
    }

    pub fn is_finalized(&self) -> bool {
        self.finalized
    }
}

/// One engine's counts, by table index and keys, as [`BaseRecalibrationEngine::counted`] gives them.
#[derive(Debug, Clone)]
pub struct Counted {
    cells: Vec<(usize, Vec<i32>, RecalDatum)>,
    reads: u64,
}

/// The per-read buffers the counting pass keeps between reads.
#[derive(Default)]
struct Scratch {
    is_snp: Vec<i32>,
    is_insertion: Vec<i32>,
    is_deletion: Vec<i32>,
    skip: Vec<bool>,
    context: Vec<i32>,
    cycle: Vec<i32>,
    /// A header and the read group key of each of its `@RG` lines, in its order.
    read_groups: Option<(*const SamHeader, Vec<i32>)>,
}

/// A read's errors by event: the marks themselves when the BAQ array is flat, which is what
/// `calculateFractionalErrorArray` makes of them then, or the fractions it computes.
enum Errors<'a> {
    Marks([&'a [i32]; 3]),
    Fractions([Vec<f64>; 3]),
}

impl Errors<'_> {
    fn at(&self, event: EventType, offset: usize) -> f64 {
        match self {
            Errors::Marks(marks) => marks[event.ordinal()][offset] as f64,
            Errors::Fractions(fractions) => fractions[event.ordinal()][offset],
        }
    }
}

/// Counts a whole read into the quality, context and cycle tallies: what [`increment`] makes of it
/// base by base when it takes every base as it stands, which is checked once here for the read.
/// `false`, with nothing counted, when it might not.
fn count_marks(
    [quality_tally, context_tally, cycle_tally]: [&mut Tally; 3],
    read_group: i32,
    event: i32,
    qualities: &[u8],
    scratch: &Scratch,
) -> bool {
    let bases = scratch.skip.len();
    let highest = |keys: &[i32]| keys.iter().copied().max().unwrap_or(-1);
    let (context, cycle) = (highest(&scratch.context), highest(&scratch.cycle));
    let quality = qualities.iter().copied().max().unwrap_or(0);
    if qualities.len() != bases || quality > i8::MAX as u8 {
        return false;
    }
    let (Some(by_quality), Some(by_context), Some(by_cycle)) = (
        quality_tally.rows(0, read_group, quality, event, bases),
        context_tally.rows(context, read_group, quality, event, bases),
        cycle_tally.rows(cycle, read_group, quality, event, bases),
    ) else {
        return false;
    };
    // Qualities come in runs, and a cell added to again at once waits for its own last store, so a
    // run is added up first.
    let (mut run, mut of_run) = (0, 0);
    let keys = scratch.context.iter().zip(&scratch.cycle);
    for (((&skip, &mark), (&context, &cycle)), &quality) in scratch
        .skip
        .iter()
        .zip(&scratch.is_snp)
        .zip(keys)
        .zip(qualities)
    {
        if skip {
            continue;
        }
        let quality = usize::from(quality);
        let count = 1 | (Count::from(mark != 0) << 32);
        if quality != of_run {
            by_quality.cells[of_run] += run;
            (run, of_run) = (0, quality);
        }
        run += count;
        if context >= 0 {
            by_context.cells[context as usize * by_context.row + quality] += count;
        }
        if cycle >= 0 {
            by_cycle.cells[cycle as usize * by_cycle.row + quality] += count;
        }
    }
    by_quality.cells[of_run] += run;
    true
}

/// A tally's cells for one event and read group: `key * row + quality` for a key of the outermost
/// dimension, 0 where the table has none.
struct Rows<'a> {
    cells: &'a mut [Count],
    row: usize,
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
    match tally.counted_cell(qual, keys) {
        Some(count) => {
            count_into(count, is_error);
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
    if tally.counting && tally.pending == u64::from(u32::MAX) {
        tally.flush_into(table);
        if let Some(count) = tally.counted_cell(qual, keys) {
            count_into(count, is_error);
            tally.pending += 1;
            return Ok(());
        }
    }
    increment_datum(table, qual, is_error, keys)
}

/// One cell of a [`Tally`]: how many bases in the low 32 bits, how many of them errors in the
/// high 32, so that one addition counts a base.
type Count = u64;

/// The bases a [`Count`] holds.
fn observations(count: Count) -> u32 {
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
        if !self.counting
            || (qual as i8) < 0
            || keys.get(1) != Some(&(qual as i32))
            || self.pending >= u64::from(u32::MAX)
        {
            return None;
        }
        self.cell(keys)
    }

    /// The cells that `bases` bases of one read are counted into, their keys being at most
    /// `highest` and `quality`, with the bases counted in already; `None` where
    /// [`counted_cell`](Self::counted_cell) could refuse one of them.
    fn rows(
        &mut self,
        highest: i32,
        read_group: i32,
        quality: u8,
        event: i32,
        bases: usize,
    ) -> Option<Rows<'_>> {
        let pending = self.pending + bases as u64;
        if !self.counting || pending > u64::from(u32::MAX) {
            return None;
        }
        let keys = [read_group, i32::from(quality), highest.max(0), event];
        let place = if self.dimensions.len() == 4 {
            self.cell(&keys).is_some()
        } else {
            self.cell(&[keys[0], keys[1], keys[3]]).is_some()
        };
        if !place {
            return None;
        }
        self.pending = pending;
        Some(Rows {
            cells: &mut self.cells[event as usize][read_group as usize * self.dimensions[1]..],
            row: self.row,
        })
    }

    /// The cell for `keys`; `None` for a key outside its dimension or a table of another shape.
    #[inline(always)]
    fn cell(&mut self, keys: &[i32]) -> Option<&mut Count> {
        // A negative key is a huge one as a `u32`, so one comparison checks both ends.
        let inside =
            |key: i32, width: usize| ((key as u32 as usize) < width).then_some(key as usize);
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
        cells.resize((at / row + 1) * row, 0);
        &mut cells[at]
    }

    /// Every counted cell into `table`, placed where the table has none and added where it has one
    /// (exact, the errors being whole: see [`RecalDatum::absorb`]); the tally is empty after.
    fn flush_into(&mut self, table: &mut crate::recalibration_tables::NestedIntegerArray) {
        let (groups, qualities) = (self.dimensions[0], self.dimensions[1]);
        let four = self.dimensions.len() == 4;
        for (event, cells) in self.cells.iter_mut().enumerate() {
            for (at, &count) in cells.iter().enumerate() {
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
            *cells = Vec::new();
        }
        self.pending = 0;
    }
}

/// `RecalUtils.incrementDatum*keys`: increment where there is a datum, create one where there is
/// not. The created datum has **one** observation and the reported quality of the base.
fn increment_datum(
    table: &mut crate::recalibration_tables::NestedIntegerArray,
    qual: u8,
    is_error: f64,
    keys: &[i32],
) -> Result<(), EngineError> {
    let existing = match keys.len() {
        3 => table.get3_keys(keys[0], keys[1], keys[2]),
        4 => table.get4_keys(keys[0], keys[1], keys[2], keys[3]),
        _ => table.get(keys),
    }
    .map_err(EngineError::Nested)?;

    match existing {
        Some(datum) => datum.borrow_mut().increment(1, is_error),
        None => {
            let datum: SharedDatum = Rc::new(RefCell::new(
                RecalDatum::new(1, is_error, qual as i8).map_err(EngineError::Datum)?,
            ));
            table.put(datum, keys).map_err(EngineError::Nested)?;
        }
    }
    Ok(())
}

/// `consolidateCigar`: `new CigarBuilder().addAll(cigar).make()`, which merges repeated elements
/// and drops empty ones and deletions at the ends.
fn consolidated_cigar(
    cigar: &htsjdk_bam::cigar::Cigar,
) -> Result<htsjdk_bam::cigar::Cigar, crate::cigar_builder::CigarError> {
    let mut builder = crate::cigar_builder::CigarBuilder::default();
    for element in &cigar.elements {
        builder.add(*element)?;
    }
    builder.make(false)
}

/// `read.getContig()`.
fn contig_name<'h>(read: &BamRecord, header: &'h SamHeader) -> &'h str {
    usize::try_from(read.reference_index)
        .ok()
        .and_then(|index| header.sequences.get(index))
        .map_or("*", |sequence| sequence.name.as_str())
}

/// `RecalUtils.updatePlatformForRead`, whose platform nothing reads: only its refusals are left.
fn no_platform_refusal(
    read: &BamRecord,
    header: &SamHeader,
    arguments: &RecalibrationArguments,
) -> Result<(), EngineError> {
    let group = read
        .tags
        .with_str(htsjdk_bam::tag::Tag::new(b"RG"), |name| {
            let name = name?;
            header.read_groups.iter().find(|group| group.id == name)
        });
    let group = group.ok_or(EngineError::NoReadGroup)?;
    if group.attributes.get("PL").is_none()
        && arguments.default_platform.is_none()
        && arguments.force_platform.is_none()
    {
        let name = &read.read_name;
        let contig = contig_name(read, header);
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
    let leaves = tables.quality_score_table().all_leaves();
    for (keys, qual_datum) in leaves {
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
            Some(datum) => {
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
        update_indel(&mut is_del, -1);
        assert_eq!(is_del, vec![0, 0, 0, 0]);
        update_indel(&mut is_del, 4);
        assert_eq!(is_del, vec![0, 0, 0, 0]);
        update_indel(&mut is_del, 3);
        assert_eq!(is_del, vec![0, 0, 0, 1]);
    }

    #[test]
    fn a_flat_baq_array_leaves_the_marks_alone() {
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
        assert_eq!(
            calculate_fractional_error_array(&[0; 3], &[64; 4])
                .unwrap_err()
                .message(),
            "Array length mismatch detected. Malformed read?"
        );
    }

    #[test]
    fn rounding_adds_the_ulp_before_it_rounds() {
        assert_eq!(round_to_n_decimal_places(1.005, 2).unwrap(), 1.01);
        assert_eq!(round_to_n_decimal_places(0.0, 2).unwrap(), 0.0);
        assert_eq!(
            round_to_n_decimal_places(1.0, 0).unwrap_err().message(),
            "must round to at least one decimal place"
        );
    }
}
