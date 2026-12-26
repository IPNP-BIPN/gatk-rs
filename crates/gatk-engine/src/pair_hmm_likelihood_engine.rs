//! Ported from `org.broadinstitute.hellbender.tools.walkers.haplotypecaller`
//! (`PairHMMLikelihoodCalculationEngine`, `ReadLikelihoodCalculationEngine`'s statics and
//! defaults, `StandardPairHMMInputScoreImputator`) and `utils.pairhmm.PairHMM.computeLog10Likelihoods`,
//! GATK 4.6.2.0: every read against every haplotype, the way HaplotypeCaller and Mutect2 score
//! their reads.
//!
//! Each read is prepared, scored with the PairHMM asked for ([`crate::pair_hmm`]), and the matrix
//! is then normalized and filtered:
//!
//! 1. the soft clips are hard-clipped away unless soft-clipped bases are kept;
//! 2. the PCR indel error model caps each base's insertion and deletion quality by the length of
//!    the tandem repeat that ends there;
//! 3. base qualities are capped by the mapping quality and squashed to Q6 under the threshold
//!    (Q18 by default), indel qualities squashed to Q6 under Q6;
//! 4. the PairHMM runs with those qualities and a constant gap continuation penalty;
//! 5. `normalizeLikelihoods` keeps every likelihood within the mismapping rate of the best;
//! 6. `filterPoorlyModeledEvidence` removes the reads no haplotype explains.
//!
//! What a reader would not guess:
//!
//! * the PairHMM keeps its matrices between haplotypes and only re-seeds the deletion row when the
//!   haplotype length changes, but `computeLog10Likelihoods` always passes `recacheReadValues`, so
//!   no state crosses a call and the stateless recursion gives the same bits;
//! * the filtering threshold reads the length of the PREPARED qualities, so a hard-clipped read is
//!   judged by its clipped length; the quality comparisons are on signed bytes, as in Java;
//! * `findTandemRepeatUnits` counts the repeat that ENDS at the base backwards and the one that
//!   starts after it forwards, adds them only when the units agree, and otherwise re-counts the
//!   forward unit backwards over the whole prefix.

use htsjdk_bam::record::BamRecord;

use crate::allele_likelihoods::{AlleleLikelihoods, LikelihoodsError};
use crate::allele_list::{AlleleList, SampleList};
use crate::clipping::{hard_clip_soft_clipped_bases_cow, ClipError};
use crate::dragstr::{dragstr_impute, DragstrError, DragstrParams};
use crate::haplotype::Haplotype;
use crate::idle::{part, spread};
use crate::java_format::format_scientific;
use crate::pair_hmm::{
    cells, fast_round, read_likelihood_given_haplotype_in_log10_space,
    reads_likelihoods_given_haplotypes_log10, HmmRead, JAVA_ORDER_PART,
};
use crate::partially_determined::PartiallyDetermined;
use crate::read_utils::{base_deletion_qualities, base_insertion_qualities};
use crate::tsv_table::java_double_to_string;

/// `ReadLikelihoodCalculationEngine.MAX_STR_UNIT_LENGTH`.
pub const MAX_STR_UNIT_LENGTH: usize = 8;
/// `ReadLikelihoodCalculationEngine.MAX_REPEAT_LENGTH`.
pub const MAX_REPEAT_LENGTH: i32 = 20;
/// `ReadLikelihoodCalculationEngine.DEFAULT_EXPECTED_ERROR_RATE_PER_BASE`.
pub const DEFAULT_EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;
/// `PairHMM.BASE_QUALITY_SCORE_THRESHOLD`.
pub const BASE_QUALITY_SCORE_THRESHOLD: u8 = 18;
/// `QualityUtils.MIN_USABLE_Q_SCORE`.
pub const MIN_USABLE_Q_SCORE: u8 = 6;
/// `MIN_ADJUSTED_QSCORE`.
const MIN_ADJUSTED_QSCORE: i32 = 10;
/// `INITIAL_QSCORE`.
const INITIAL_QSCORE: f64 = 40.0;

/// `PCRErrorModel`, with its rate factor.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PcrErrorModel {
    None,
    Hostile,
    Aggressive,
    Conservative,
}

impl PcrErrorModel {
    pub fn rate_factor(self) -> f64 {
        match self {
            PcrErrorModel::None => 0.0,
            PcrErrorModel::Hostile => 1.0,
            PcrErrorModel::Aggressive => 2.0,
            PcrErrorModel::Conservative => 3.0,
        }
    }

    pub fn has_rate_factor(self) -> bool {
        self.rate_factor() != 0.0
    }
}

/// What the engine refuses, with the reference's exception.
#[derive(Debug, Clone, PartialEq)]
pub enum LikelihoodEngineError {
    /// `IllegalArgumentException("gap continuation penalty must be non-negative")`.
    NegativeGapContinuationPenalty,
    /// `IllegalArgumentException("log10globalReadMismappingRate must be negative")`.
    PositiveMismappingRate,
    /// `IllegalArgumentException("baseQualityScoreThreshold must be greater than or equal to 6 ...")`.
    BaseQualityThresholdTooLow,
    /// `PairHMM.initialize`: `haplotypeMaxLength must be > 0`.
    NoHaplotypeBases,
    /// `IllegalStateException`: a PairHMM answer above zero, or not a number.
    InvalidLikelihood(f64),
    Clip(ClipError),
    Likelihoods(LikelihoodsError),
    Dragstr(DragstrError),
    /// A reference exception, as `class: message`.
    Thrown(String),
}

/// A read as the PairHMM sees it: `createQualityModifiedRead`'s bases and three quality arrays.
#[derive(Debug, Clone, PartialEq)]
pub struct ProcessedRead {
    pub bases: Vec<u8>,
    pub qualities: Vec<u8>,
    pub insertion_qualities: Vec<u8>,
    pub deletion_qualities: Vec<u8>,
}

/// `PairHMM.Implementation`: the kernel `--pair-hmm-implementation` names.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum PairHmmImplementation {
    /// `LoglessPairHMM`: `LOGLESS_CACHING`.
    #[default]
    Logless,
    /// `FASTEST_AVAILABLE`, the reference's default: fgkl's kernel ([`crate::pairhmm_fgkl`])
    /// before the Java-order one, for the same normalised likelihoods.
    Fastest,
    /// `VectorLoglessPairHMM`: `AVX_LOGLESS_CACHING(_OMP)`, GKL's kernel ([`crate::pairhmm_gkl`]).
    Native(crate::pairhmm_gkl::Native),
    /// `Log10PairHMM`: `EXACT`, or `ORIGINAL` when not `exact`.
    Log10 { exact: bool },
}

/// `PairHMMLikelihoodCalculationEngine`'s arguments, defaulted as HaplotypeCaller defaults them.
#[derive(Debug, Clone, PartialEq)]
pub struct LikelihoodEngineArguments {
    pub gap_continuation_penalty: i8,
    pub log10_global_read_mismapping_rate: f64,
    pub pcr_error_model: PcrErrorModel,
    pub base_quality_score_threshold: i8,
    pub dynamic_disqualification: bool,
    pub read_disqualification_scale: f64,
    pub expected_error_rate_per_base: f64,
    pub symmetrically_normalize_alleles_to_reference: bool,
    pub disable_cap_read_qualities_to_map_q: bool,
    pub modify_soft_clipped_bases: bool,
    /// `dragstrParams`: with them, `DragstrPairHMMInputScoreImputator` replaces the standard one.
    pub dragstr_params: Option<DragstrParams>,
    /// `--pair-hmm-results-file`: every read-haplotype pair scored, appended as it is.
    pub results_file: Option<std::path::PathBuf>,
    pub pair_hmm: PairHmmImplementation,
}

impl Default for LikelihoodEngineArguments {
    fn default() -> Self {
        LikelihoodEngineArguments {
            gap_continuation_penalty: 10,
            log10_global_read_mismapping_rate: -4.5,
            pcr_error_model: PcrErrorModel::Conservative,
            base_quality_score_threshold: BASE_QUALITY_SCORE_THRESHOLD as i8,
            dynamic_disqualification: false,
            read_disqualification_scale: 1.0,
            expected_error_rate_per_base: DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
            symmetrically_normalize_alleles_to_reference: true,
            disable_cap_read_qualities_to_map_q: false,
            modify_soft_clipped_bases: false,
            dragstr_params: None,
            results_file: None,
            pair_hmm: PairHmmImplementation::Logless,
        }
    }
}

/// `PairHMMLikelihoodCalculationEngine`.
#[derive(Debug, Clone)]
pub struct PairHmmLikelihoodEngine {
    arguments: LikelihoodEngineArguments,
    /// `pcrIndelErrorModelCache`, indexed by repeat length; empty without a rate factor.
    pcr_indel_error_model_cache: Vec<u8>,
}

/// `getErrorModelAdjustedQual(repeatLength, rateFactor)`.
pub fn error_model_adjusted_qual(repeat_length: i32, rate_factor: f64) -> u8 {
    // `Math.exp`; the answer is rounded to an integer, and the `pcr` rows measure every value.
    let penalty =
        jmath::strict_exp::exp(f64::from(repeat_length) / (rate_factor * std::f64::consts::PI));
    MIN_ADJUSTED_QSCORE.max(fast_round(INITIAL_QSCORE - penalty + 1.0)) as u8
}

impl PairHmmLikelihoodEngine {
    /// The fourteen-argument constructor, `resultsFile` absent.
    pub fn new(arguments: LikelihoodEngineArguments) -> Result<Self, LikelihoodEngineError> {
        if arguments.gap_continuation_penalty < 0 {
            return Err(LikelihoodEngineError::NegativeGapContinuationPenalty);
        }
        if arguments.log10_global_read_mismapping_rate > 0.0 {
            return Err(LikelihoodEngineError::PositiveMismappingRate);
        }
        let mut cache = Vec::new();
        if arguments.pcr_error_model.has_rate_factor() {
            let rate = arguments.pcr_error_model.rate_factor();
            cache = (0..=MAX_REPEAT_LENGTH)
                .map(|i| error_model_adjusted_qual(i, rate))
                .collect();
        }
        if arguments.base_quality_score_threshold < MIN_USABLE_Q_SCORE as i8 {
            return Err(LikelihoodEngineError::BaseQualityThresholdTooLow);
        }
        // `setAndInitializeDebugOutputStream`: the file opened with its header line.
        if let Some(path) = &arguments.results_file {
            let _ = std::fs::write(
                path,
                "# hap-bases read-bases read-qual read-ins-qual read-del-qual gcp expected-result",
            );
        }
        Ok(PairHmmLikelihoodEngine {
            arguments,
            pcr_indel_error_model_cache: cache,
        })
    }

    /// `modifyReadQualities`: the prepared copies, in order. The base qualities of each are what
    /// the reference stores on the original read as `HMMQuals`.
    pub fn modify_read_qualities(
        &self,
        reads: &[BamRecord],
    ) -> Result<Vec<ProcessedRead>, LikelihoodEngineError> {
        let mut result = Vec::with_capacity(reads.len());
        for read in reads {
            let clipped;
            let maybe_unclipped = if self.arguments.modify_soft_clipped_bases {
                read
            } else {
                clipped = hard_clip_soft_clipped_bases_cow(read, None, 0)
                    .map_err(LikelihoodEngineError::Clip)?;
                &*clipped
            };
            let bases = maybe_unclipped.read_bases.clone();
            let mut qualities = maybe_unclipped.base_qualities.clone();
            let mut insertion = base_insertion_qualities(maybe_unclipped);
            let mut deletion = base_deletion_qualities(maybe_unclipped);
            self.apply_pcr_error_model(&bases, &mut insertion, &mut deletion);
            self.cap_minimum_read_qualities(
                maybe_unclipped.mapping_quality,
                &mut qualities,
                &mut insertion,
                &mut deletion,
            );
            result.push(ProcessedRead {
                bases,
                qualities,
                insertion_qualities: insertion,
                deletion_qualities: deletion,
            });
        }
        Ok(result)
    }

    /// `applyPCRErrorModel`: the base before each position takes the cache's quality for the
    /// tandem repeat ending there, when lower.
    fn apply_pcr_error_model(&self, bases: &[u8], insertion: &mut [u8], deletion: &mut [u8]) {
        if self.arguments.pcr_error_model == PcrErrorModel::None {
            return;
        }
        for_each_tandem_repeat_length(bases, |offset, repeat_length| {
            let cap = self.pcr_indel_error_model_cache[repeat_length as usize];
            insertion[offset] = insertion[offset].min(cap);
            deletion[offset] = deletion[offset].min(cap);
        });
    }

    /// `capMinimumReadQualities`; `setToFixedValueIfTooLow` compares signed bytes.
    fn cap_minimum_read_qualities(
        &self,
        mapping_quality: u8,
        qualities: &mut [u8],
        insertion: &mut [u8],
        deletion: &mut [u8],
    ) {
        let fixed = |value: u8, min: i8| {
            if (value as i8) < min {
                MIN_USABLE_Q_SCORE
            } else {
                value
            }
        };
        for i in 0..qualities.len() {
            if !self.arguments.disable_cap_read_qualities_to_map_q {
                qualities[i] = qualities[i].min(mapping_quality);
            }
            qualities[i] = fixed(qualities[i], self.arguments.base_quality_score_threshold);
            insertion[i] = fixed(insertion[i], MIN_USABLE_Q_SCORE as i8);
            deletion[i] = fixed(deletion[i], MIN_USABLE_Q_SCORE as i8);
        }
    }

    /// `computeReadLikelihoods(haplotypeList, header, samples, perSampleReadList, filterPoorly)`:
    /// `reads` holds each sample's reads in sample order.
    pub fn compute_read_likelihoods(
        &self,
        haplotypes: &[Haplotype],
        samples: &[String],
        reads: &[Vec<BamRecord>],
    ) -> Result<AlleleLikelihoods<BamRecord, Haplotype>, LikelihoodEngineError> {
        self.compute_read_likelihoods_owned(haplotypes, samples, reads.to_vec())
    }

    /// [`Self::compute_read_likelihoods`], the result keeping the reads it is given rather than
    /// copies of them.
    pub fn compute_read_likelihoods_owned(
        &self,
        haplotypes: &[Haplotype],
        samples: &[String],
        reads: Vec<Vec<BamRecord>>,
    ) -> Result<AlleleLikelihoods<BamRecord, Haplotype>, LikelihoodEngineError> {
        // `initializePairHMM`: refused for haplotypes with no bases, before any read is looked at.
        let haplotype_max_length = haplotypes
            .iter()
            .map(|h| h.bases().len())
            .max()
            .unwrap_or(0);
        if haplotype_max_length == 0 {
            return Err(LikelihoodEngineError::NoHaplotypeBases);
        }
        let haplotype_bases: Vec<Vec<u8>> = haplotypes.iter().map(Haplotype::bases).collect();

        let mut values = Vec::with_capacity(samples.len());
        // The length of each read's `HMMQuals`, which the fixed threshold reads, and the qualities,
        // which the dynamic one reads.
        let mut hmm_qualities: Vec<Vec<Vec<u8>>> = Vec::with_capacity(samples.len());
        for sample_reads in &reads {
            let processed = self.modify_read_qualities(sample_reads)?;
            Self::print_processed(&processed, sample_reads, None);
            let mut sample_values = vec![vec![0.0; processed.len()]; haplotypes.len()];
            // `inputScoreImputator.impute(read)`: the read's own indel qualities and a constant
            // continuation penalty, or the DRAGstr penalties of its sequence. A failure stops at
            // that read, after the reads before it have been computed and written, as the
            // reference's read-by-read loop does.
            let mut imputed = Vec::with_capacity(processed.len());
            let mut impute_error = None;
            for read in &processed {
                match &self.arguments.dragstr_params {
                    Some(params) => match dragstr_impute(params, &read.bases) {
                        Ok((gop, gcp)) => imputed.push((gop.clone(), gop, gcp)),
                        Err(error) => {
                            impute_error = Some(LikelihoodEngineError::Dragstr(error));
                            break;
                        }
                    },
                    None => imputed.push((
                        read.insertion_qualities.clone(),
                        read.deletion_qualities.clone(),
                        vec![self.arguments.gap_continuation_penalty as u8; read.bases.len()],
                    )),
                }
            }
            let hmm_reads: Vec<HmmRead<'_>> = processed
                .iter()
                .zip(&imputed)
                .map(|(read, (insertion, deletion, gap_continuation))| HmmRead {
                    bases: &read.bases,
                    quals: &read.qualities,
                    insertion_quals: insertion,
                    deletion_quals: deletion,
                    gap_continuation,
                })
                .collect();
            if !hmm_reads.is_empty() {
                let views: Vec<&[u8]> = haplotype_bases.iter().map(Vec::as_slice).collect();
                match self.arguments.pair_hmm {
                    PairHmmImplementation::Fastest | PairHmmImplementation::Logless => {
                        self.java_order_likelihoods(
                            haplotypes,
                            &views,
                            &hmm_reads,
                            &mut sample_values,
                        );
                    }
                    PairHmmImplementation::Native(native) => {
                        let mut flat = vec![0.0; views.len() * hmm_reads.len()];
                        crate::pairhmm_gkl::reads_likelihoods_given_haplotypes_log10(
                            native.variant,
                            native.use_double,
                            &views,
                            &hmm_reads,
                            &mut flat,
                        );
                        for (values, answers) in
                            sample_values.iter_mut().zip(flat.chunks(hmm_reads.len()))
                        {
                            values[..hmm_reads.len()].copy_from_slice(answers);
                        }
                    }
                    PairHmmImplementation::Log10 { exact } => {
                        for (values, haplotype) in sample_values.iter_mut().zip(&views) {
                            for (value, read) in values.iter_mut().zip(&hmm_reads) {
                                *value = read_likelihood_given_haplotype_in_log10_space(
                                    exact, haplotype, read,
                                );
                            }
                        }
                    }
                }
            }
            // The checks and the results file in the reference's order: read by read.
            for (r, read) in hmm_reads.iter().enumerate() {
                for (a, haplotype) in haplotype_bases.iter().enumerate() {
                    let likelihood = sample_values[a][r];
                    if likelihood > 0.0 || likelihood.is_nan() {
                        return Err(LikelihoodEngineError::InvalidLikelihood(likelihood));
                    }
                    // `writeToResultsFileIfApplicable`.
                    if let Some(path) = &self.arguments.results_file {
                        let fastq = |q: &[u8]| -> String {
                            q.iter().map(|&b| b.saturating_add(33) as char).collect()
                        };
                        let line = format!(
                            "\n{} {} {} {} {} {} {}",
                            String::from_utf8_lossy(haplotype),
                            String::from_utf8_lossy(read.bases),
                            fastq(read.quals),
                            fastq(read.insertion_quals),
                            fastq(read.deletion_quals),
                            fastq(read.gap_continuation),
                            format_scientific(likelihood, 6),
                        );
                        if let Ok(mut file) = std::fs::OpenOptions::new().append(true).open(path) {
                            let _ = std::io::Write::write_all(&mut file, line.as_bytes());
                        }
                    }
                }
            }
            if let Some(error) = impute_error {
                return Err(error);
            }
            hmm_qualities.push(processed.into_iter().map(|p| p.qualities).collect());
            values.push(sample_values);
        }

        let mut result = AlleleLikelihoods::new(
            SampleList::new(samples),
            AlleleList::new(haplotypes),
            reads,
            values,
        )
        .map_err(LikelihoodEngineError::Likelihoods)?;
        result
            .normalize_likelihoods(
                self.arguments.log10_global_read_mismapping_rate,
                self.arguments.symmetrically_normalize_alleles_to_reference,
            )
            .map_err(LikelihoodEngineError::Likelihoods)?;

        self.filter_poorly_modeled(&mut result, &hmm_qualities)?;
        // `filterPoorlyModeledEvidence` removed entries; the HMM qualities it read are dropped
        // with them by the reference too, being transient attributes of the removed reads.
        Ok(result)
    }
}

impl PairHmmLikelihoodEngine {
    /// Every haplotype against a sample's reads, a row of `sample_values` each. The Java-order
    /// kernel resumes each haplotype from the columns of the earlier one it shares the longest
    /// prefix with: the same bits as one pair at a time. fgkl spares it the pairs whose answer the
    /// normalisation and the filter replace; what prints an answer needs them all.
    fn java_order_likelihoods(
        &self,
        haplotypes: &[Haplotype],
        views: &[&[u8]],
        hmm_reads: &[HmmRead<'_>],
        sample_values: &mut [Vec<f64>],
    ) {
        let cap = self.arguments.log10_global_read_mismapping_rate;
        let barred = (!self.arguments.symmetrically_normalize_alleles_to_reference)
            .then(|| haplotypes.iter().position(Haplotype::is_reference))
            .flatten();
        if self.arguments.pair_hmm == PairHmmImplementation::Fastest
            && self.arguments.results_file.is_none()
            // The tools hand a disabled cap as `-Double.MAX_VALUE`: no answer to spare.
            && cap > -f64::MAX
            && views.len() >= crate::pairhmm_fgkl::FEWEST_HAPLOTYPES
            && !crate::genotyper_debug::is_enabled()
            && crate::pairhmm_fgkl::reads_likelihoods_to_normalize(
                views,
                hmm_reads,
                cap,
                barred,
                |read| self.min_true_likelihood(read.quals),
                sample_values,
            )
        {
            return;
        }
        let together =
            part(hmm_reads.len(), cells(hmm_reads, views), JAVA_ORDER_PART).next_multiple_of(32);
        let answered = spread(hmm_reads.chunks(together), |reads| {
            let mut flat = vec![0.0; views.len() * reads.len()];
            reads_likelihoods_given_haplotypes_log10(views, reads, &mut flat);
            flat
        });
        let starts = (0..hmm_reads.len()).step_by(together);
        for ((from, reads), flat) in starts.zip(hmm_reads.chunks(together)).zip(&answered) {
            for (values, answers) in sample_values.iter_mut().zip(flat.chunks(reads.len())) {
                values[from..from + reads.len()].copy_from_slice(answers);
            }
        }
    }

    /// The best likelihood under which [`Self::filter_poorly_modeled`] drops a read of these HMM
    /// qualities.
    fn min_true_likelihood(&self, qualities: &[u8]) -> f64 {
        let error_rate = self.arguments.expected_error_rate_per_base;
        if !self.arguments.dynamic_disqualification {
            return log10_min_true_likelihood(qualities.len(), error_rate, true);
        }
        let scale = self.arguments.read_disqualification_scale;
        log10_dynamic_read_qual_threshold(qualities, scale).min(log10_min_true_likelihood(
            qualities.len(),
            error_rate,
            false,
        ))
    }

    /// `filterPoorlyModeledEvidence(result, dynamicDisqualification, ...)`: the fixed threshold
    /// from each read's HMM qualities, or the dynamic one where it is lower.
    fn filter_poorly_modeled(
        &self,
        result: &mut AlleleLikelihoods<BamRecord, Haplotype>,
        hmm_qualities: &[Vec<Vec<u8>>],
    ) -> Result<(), LikelihoodEngineError> {
        let error_rate = self.arguments.expected_error_rate_per_base;
        let dynamic = self.arguments.dynamic_disqualification;
        let name = |read: &BamRecord| read.read_name.clone();
        result
            .filter_poorly_modeled_evidence_named(
                |sample, evidence, read: &BamRecord| {
                    let qualities = &hmm_qualities[sample][evidence];
                    let threshold = self.min_true_likelihood(qualities);
                    let maximum = log10_min_true_likelihood(qualities.len(), error_rate, false);
                    if dynamic && threshold < maximum {
                        crate::genotyper_debug::println(&format!(
                            "For read {} replacing old threshold ({}) with new threshold: {}",
                            read.read_name,
                            java_double_to_string(maximum),
                            java_double_to_string(threshold)
                        ));
                    }
                    threshold
                },
                Some(&name),
            )
            .map_err(LikelihoodEngineError::Likelihoods)
    }

    /// The `--debug-genotyper-output` lines for each processed read: as the reference prints a
    /// read it rebuilt from bases and qualities, unplaced and without a CIGAR.
    fn print_processed(processed: &[ProcessedRead], names: &[BamRecord], pd_range: Option<i32>) {
        if !crate::genotyper_debug::is_enabled() {
            return;
        }
        for (counter, (read, original)) in processed.iter().zip(names).enumerate() {
            if let Some(range) = pd_range {
                crate::genotyper_debug::println(&format!(
                    "Range for Overlaps to Variants for consideration: {range}"
                ));
            }
            crate::genotyper_debug::println(&format!(
                "read {counter}: {} cigar: * mapQ: 0 loc: [0-0] unclippedloc: [0-0]",
                original.read_name
            ));
            let qualities: Vec<String> = read
                .qualities
                .iter()
                .map(|q| (*q as i8).to_string())
                .collect();
            crate::genotyper_debug::println(&format!("[{}]", qualities.join(", ")));
        }
    }
}

/// `log10MinTrueLikelihood(maximumErrorPerBase, capLikelihoods)` for a read whose prepared
/// qualities are `length` long: Q40 for each tolerated error, at most two when capped.
/// A read's insertion and deletion opening penalties and its continuation penalties.
type Imputed = (Vec<u8>, Vec<u8>, Vec<u8>);

impl PairHmmLikelihoodEngine {
    /// `inputScoreImputator.impute(read)`: the read's own indel qualities and a constant
    /// continuation penalty, or the DRAGstr penalties of its sequence.
    fn impute(&self, read: &ProcessedRead) -> Result<Imputed, LikelihoodEngineError> {
        Ok(match &self.arguments.dragstr_params {
            Some(params) => {
                let (gop, gcp) =
                    dragstr_impute(params, &read.bases).map_err(LikelihoodEngineError::Dragstr)?;
                (gop.clone(), gop, gcp)
            }
            None => (
                read.insertion_qualities.clone(),
                read.deletion_qualities.clone(),
                vec![self.arguments.gap_continuation_penalty as u8; read.bases.len()],
            ),
        })
    }

    /// `PDPairHMMLikelihoodCalculationEngine.computeReadLikelihoodsPartiallyDetermined`: every
    /// haplotype partially determined, scored by [`crate::pd_pair_hmm`]. With `overlap_range` at
    /// zero or above, a read whose unclipped span is not within that range plus one of a
    /// haplotype's determined extent is not scored against it and gets negative infinity. Each
    /// pair scored is appended to `results`, the `--pdhmm-results-file` text, when there is one.
    /// `native` is GKL's kernel in place of the Java one: it scores every pair, near or not.
    pub fn compute_read_likelihoods_partially_determined(
        &self,
        haplotypes: &[Haplotype],
        samples: &[String],
        reads: &[Vec<BamRecord>],
        overlap_range: i32,
        native: Option<crate::pd_pair_hmm::GklPdPairHmm>,
        mut results: Option<&mut String>,
    ) -> Result<AlleleLikelihoods<BamRecord, Haplotype>, LikelihoodEngineError> {
        let mut pd = Vec::with_capacity(haplotypes.len());
        for haplotype in haplotypes {
            pd.push(haplotype.partially_determined().ok_or_else(|| {
                LikelihoodEngineError::Thrown(
                    "org.broadinstitute.hellbender.exceptions.GATKException: PDHMM engine requires \
                     PartiallyDeterminedHaplotype objects as input"
                        .to_string(),
                )
            })?);
        }
        if haplotypes
            .iter()
            .map(|h| h.bases().len())
            .max()
            .unwrap_or(0)
            == 0
        {
            return Err(LikelihoodEngineError::NoHaplotypeBases);
        }
        let haplotype_bases: Vec<Vec<u8>> = haplotypes.iter().map(Haplotype::bases).collect();

        let mut values = Vec::with_capacity(samples.len());
        let mut hmm_qualities: Vec<Vec<Vec<u8>>> = Vec::with_capacity(samples.len());
        for sample_reads in reads {
            let processed = self.modify_read_qualities(sample_reads)?;
            Self::print_processed(&processed, sample_reads, Some(overlap_range));
            let mut sample_values = vec![vec![0.0; processed.len()]; haplotypes.len()];
            // Each haplotype against its reads at once; what is refused is reported below, in the
            // reference's order, read by read.
            let mut imputed = Vec::with_capacity(processed.len());
            let mut refused = None;
            for read in &processed {
                match self.impute(read) {
                    Ok(penalties) => imputed.push(penalties),
                    Err(error) => {
                        refused = Some(error);
                        break;
                    }
                }
            }
            // The native kernel is called once every read has its penalties.
            let refused = match refused {
                Some(error) if native.is_some() => return Err(error),
                refused => refused,
            };
            let hmm_reads: Vec<HmmRead<'_>> = (processed.iter().zip(&imputed))
                .map(|(read, (insertion, deletion, gap_continuation))| HmmRead {
                    bases: &read.bases,
                    quals: &read.qualities,
                    insertion_quals: insertion,
                    deletion_quals: deletion,
                    gap_continuation,
                })
                .collect();
            // `UNCLIPPED_ORIGINAL_SPAN_ATTR`: the original read's unclipped span.
            let spans: Vec<(i32, i32)> = (sample_reads.iter())
                .map(|original| {
                    (
                        crate::read_utils::unclipped_start(original),
                        crate::read_utils::unclipped_end(original),
                    )
                })
                .collect();
            let views: Vec<&[u8]> = haplotype_bases.iter().map(Vec::as_slice).collect();
            let near = |pd: &PartiallyDetermined, r: usize| {
                let (extent, span) = (&pd.determined_extent, spans[r]);
                let margin = overlap_range + 1;
                overlap_range < 0
                    || (extent.start <= span.1 + margin && span.0 - margin <= extent.end)
            };
            let answer = |(haplotype, pd): (&Vec<u8>, &&PartiallyDetermined)| {
                let near: Vec<usize> = (0..hmm_reads.len()).filter(|&r| near(pd, r)).collect();
                let scored = crate::pd_pair_hmm::pd_reads_likelihoods_given_haplotype_log10(
                    haplotype,
                    &pd.alternate_bases,
                    &near.iter().map(|&r| hmm_reads[r]).collect::<Vec<_>>(),
                );
                let mut row = vec![Ok(f64::NEG_INFINITY); hmm_reads.len()];
                for (r, answer) in near.into_iter().zip(scored) {
                    row[r] = answer;
                }
                row
            };
            let together = part(views.len(), cells(&hmm_reads, &views), JAVA_ORDER_PART);
            let parts = haplotype_bases.chunks(together).zip(pd.chunks(together));
            let mut answers: Vec<Vec<Result<f64, String>>> = match native {
                None => spread(parts, |(haplotypes, pd)| {
                    haplotypes.iter().zip(pd).map(answer).collect::<Vec<_>>()
                })
                .into_iter()
                .flatten()
                .collect(),
                Some(_) if hmm_reads.is_empty() => vec![Vec::new(); haplotypes.len()],
                Some(kernel) => {
                    let flags = pd.iter().map(|pd| pd.alternate_bases.as_slice());
                    let pairs: Vec<_> = views.iter().copied().zip(flags).collect();
                    let mut scored =
                        crate::pd_pair_hmm::gkl_likelihoods(kernel, &pairs, &hmm_reads)
                            .map_err(LikelihoodEngineError::Thrown)?;
                    // GKL's PairHMM leaves the thread flushing subnormals to zero, which its
                    // PDPairHMM then does too.
                    let native =
                        matches!(self.arguments.pair_hmm, PairHmmImplementation::Native(_));
                    if native && reach_subnormals(&scored) {
                        return Err(LikelihoodEngineError::Thrown(
                            "gatk_rs::PortLimitation: a read is so unlikely that the native \
                             PDPairHMM reaches subnormal numbers, which --pair-hmm-implementation \
                             AVX_LOGLESS_CACHING flushes to zero; run it with LOGLESS_CACHING. \
                             This message is the port's own and not GATK's."
                                .to_string(),
                        ));
                    }
                    for (row, pd) in scored.iter_mut().zip(&pd) {
                        for (r, answer) in row.iter_mut().enumerate() {
                            if !near(pd, r) {
                                *answer = f64::NEG_INFINITY;
                            }
                        }
                    }
                    scored
                        .into_iter()
                        .map(|row| row.into_iter().map(Ok).collect())
                        .collect()
                }
            };
            for (r, read) in hmm_reads.iter().enumerate() {
                for (a, haplotype) in haplotype_bases.iter().enumerate() {
                    let likelihood = std::mem::replace(&mut answers[a][r], Ok(0.0))
                        .map_err(LikelihoodEngineError::Thrown)?;
                    sample_values[a][r] = likelihood;
                    if let Some(text) = results.as_deref_mut() {
                        let fastq =
                            |q: &[u8]| -> String { q.iter().map(|&b| (b + 33) as char).collect() };
                        let flags: Vec<String> = pd[a]
                            .alternate_bases
                            .iter()
                            .map(|&b| (b as i8).to_string())
                            .collect();
                        text.push_str(&format!(
                            "\n{}\t[{}]\t{}\t{}\t{}\t{}\t{}\t{}",
                            String::from_utf8_lossy(haplotype),
                            flags.join(", "),
                            String::from_utf8_lossy(read.bases),
                            fastq(read.quals),
                            fastq(read.insertion_quals),
                            fastq(read.deletion_quals),
                            fastq(read.gap_continuation),
                            format_scientific(likelihood, 6),
                        ));
                    }
                }
            }
            if let Some(error) = refused {
                return Err(error);
            }
            hmm_qualities.push(processed.into_iter().map(|p| p.qualities).collect());
            values.push(sample_values);
        }

        let mut result = AlleleLikelihoods::new(
            SampleList::new(samples),
            AlleleList::new(haplotypes),
            reads.to_vec(),
            values,
        )
        .map_err(LikelihoodEngineError::Likelihoods)?;
        result
            .normalize_likelihoods(
                self.arguments.log10_global_read_mismapping_rate,
                self.arguments.symmetrically_normalize_alleles_to_reference,
            )
            .map_err(LikelihoodEngineError::Likelihoods)?;
        self.filter_poorly_modeled(&mut result, &hmm_qualities)?;
        Ok(result)
    }
}

/// Whether a sum behind one of these answers may have held a subnormal, as none over 2^-1920 did.
fn reach_subnormals(answers: &[Vec<f64>]) -> bool {
    answers.iter().flatten().any(|&answer| answer < -578.0)
}

pub fn log10_min_true_likelihood(length: usize, maximum_error_per_base: f64, cap: bool) -> f64 {
    let errors = (length as f64 * maximum_error_per_base).ceil();
    let errors = if cap { 2.0f64.min(errors) } else { errors };
    errors * -4.0
}

/// `calculateLog10DynamicReadQualThreshold`: the table's means summed, plus the scale times the
/// square root of its variances summed, as a phred score.
pub fn log10_dynamic_read_qual_threshold(qualities: &[u8], scale: f64) -> f64 {
    let mut sum_mean = 0.0;
    let mut sum_variance = 0.0;
    for &quality in qualities {
        let bq = quality as usize;
        let entry = if bq <= 1 {
            0
        } else {
            bq.min(MAXIMUM_DYNAMIC_QUAL_THRESHOLD_ENTRY_BASEQ) - 1
        };
        let mean = entry * 3 + 1;
        sum_mean += DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE[mean];
        sum_variance += DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE[mean + 1];
    }
    let threshold = sum_mean + scale * jmath::math::sqrt(sum_variance);
    // `QualityUtils.qualToErrorProbLog10`.
    threshold * -0.1
}

const MAXIMUM_DYNAMIC_QUAL_THRESHOLD_ENTRY_BASEQ: usize = 40;

/// `dynamicReadQualThreshLookupTable`: base quality, mean, variance.
#[rustfmt::skip]
const DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE: [f64; 120] = [
    1.0,  5.996842844, 0.196616587, 2.0,  5.870018422, 1.388545569, 3.0,  5.401558531, 5.641990128,
    4.0,  4.818940919, 10.33176216, 5.0,  4.218758304, 14.25799688, 6.0,  3.646319832, 17.02880749,
    7.0,  3.122346753, 18.64537883, 8.0,  2.654731979, 19.27521677, 9.0,  2.244479156, 19.13584613,
    10.0, 1.88893867,  18.43922003, 11.0, 1.583645342, 17.36842261, 12.0, 1.3233807, 16.07088712,
    13.0, 1.102785365, 14.65952563, 14.0, 0.916703025, 13.21718577, 15.0, 0.760361881, 11.80207947,
    16.0, 0.629457387, 10.45304833, 17.0, 0.520175654, 9.194183767, 18.0, 0.42918208,  8.038657241,
    19.0, 0.353590663, 6.991779595, 20.0, 0.290923699, 6.053379213, 21.0, 0.23906788,  5.219610436,
    22.0, 0.196230431, 4.484302033, 23.0, 0.160897421, 3.839943445, 24.0, 0.131795374, 3.27839108,
    25.0, 0.1078567,   2.791361596, 26.0, 0.088189063, 2.370765375, 27.0, 0.072048567, 2.008921719,
    28.0, 0.058816518, 1.698687797, 29.0, 0.047979438, 1.433525748, 30.0, 0.039111985, 1.207526336,
    31.0, 0.031862437, 1.015402928, 32.0, 0.025940415, 0.852465956, 33.0, 0.021106532, 0.714585285,
    34.0, 0.017163711, 0.598145851, 35.0, 0.013949904, 0.500000349, 36.0, 0.011332027, 0.41742159,
    37.0, 0.009200898, 0.348056286, 38.0, 0.007467036, 0.289881373, 39.0, 0.006057179, 0.241163527,
    40.0, 0.004911394, 0.200422214,
];

/// `GATKVariantContextUtils.findNumberOfRepetitions(repeatUnit, testString, leadingRepeats)`; the
/// offset form the engine calls is this one over sub-slices.
fn find_number_of_repetitions(
    repeat_unit: &[u8],
    test_string: &[u8],
    leading_repeats: bool,
) -> i32 {
    if test_string.is_empty() {
        return 0;
    }
    let unit = repeat_unit.len() as i64;
    let length_difference = test_string.len() as i64 - unit;
    let mut repeats = 0;
    let mut start = if leading_repeats {
        0
    } else {
        length_difference
    };
    while (leading_repeats && start <= length_difference) || (!leading_repeats && start >= 0) {
        if test_string[start as usize..(start + unit) as usize] != *repeat_unit {
            return repeats;
        }
        repeats += 1;
        start += if leading_repeats { unit } else { -unit };
    }
    repeats
}

/// `ReadLikelihoodCalculationEngine.findTandemRepeatUnits(readBases, offset)`: the repeat unit
/// around `offset` and its length in units, capped at `MAX_REPEAT_LENGTH`.
pub fn find_tandem_repeat_units(bases: &[u8], offset: usize) -> (&[u8], i32) {
    // A unit found twice has its first (or last) base again one unit away, which settles most
    // lengths without comparing units.
    let (before, after) = bases.split_at(offset + 1);
    let mut max_bw = 1;
    let mut best_bw_unit = &before[offset..];
    for str_len in 1..=MAX_STR_UNIT_LENGTH.min(before.len() / 2) {
        let unit = &before[before.len() - str_len..];
        if before[offset] == before[offset - str_len]
            && *unit == before[before.len() - 2 * str_len..before.len() - str_len]
        {
            max_bw = find_number_of_repetitions(unit, before, false);
            best_bw_unit = unit;
            break;
        }
    }
    let mut best_unit = best_bw_unit;
    let mut max_rl = max_bw;
    if !after.is_empty() {
        let mut best_fw_unit = &after[..1];
        let mut max_fw = 1;
        for str_len in 1..=MAX_STR_UNIT_LENGTH.min(after.len() / 2) {
            let unit = &after[..str_len];
            if after[0] == after[str_len] && *unit == after[str_len..2 * str_len] {
                max_fw = find_number_of_repetitions(unit, after, true);
                best_fw_unit = unit;
                break;
            }
        }
        if best_fw_unit == best_bw_unit {
            max_rl = max_bw + max_fw;
        } else {
            // The backward unit may still be part of the forward one: `TTCTT(C) CCC` at (C) is
            // `(TTC)2` backwards and `(C)3` forwards, and is `(C)4`.
            let backwards = find_number_of_repetitions(best_fw_unit, before, false);
            max_rl = max_fw + backwards;
        }
        best_unit = best_fw_unit;
    }
    (best_unit, max_rl.min(MAX_REPEAT_LENGTH))
}

/// The length [`find_tandem_repeat_units`] gives at every offset but the last, from the last back.
///
/// Where a base follows, the unit is the one of the bases after the offset, and its length is how
/// often it comes there and, going back, before. A unit of `n` bases comes twice where `n` bases in
/// a row equal the one `n` further on, and `k + 1` times where `k * n` do. Those runs are carried
/// from base to base for every `n` at once, instead of comparing units at each offset.
fn for_each_tandem_repeat_length(bases: &[u8], mut each: impl FnMut(usize, i32)) {
    // `runs[n - 1]`: the bases from `at` on that equal the one `n` further on. At 255 a run is past
    // `MAX_REPEAT_LENGTH` units of any length.
    let mut runs = [0u8; MAX_STR_UNIT_LENGTH];
    for at in (1..bases.len()).rev() {
        let base = bases[at];
        // Past the last base there is none equal.
        let mut further = [!base; MAX_STR_UNIT_LENGTH];
        match bases.get(at + 1..=at + MAX_STR_UNIT_LENGTH) {
            Some(next) => further.copy_from_slice(next),
            None => further[..bases.len() - at - 1].copy_from_slice(&bases[at + 1..]),
        }
        let mut twice = [0u8; MAX_STR_UNIT_LENGTH];
        for n in 0..MAX_STR_UNIT_LENGTH {
            runs[n] = if further[n] == base {
                runs[n].saturating_add(1)
            } else {
                0
            };
            twice[n] = u8::from(runs[n] > n as u8);
        }
        // The shortest unit that comes twice, or the base alone.
        let shortest = u64::from_le_bytes(twice).trailing_zeros() as usize / 8;
        let (unit, forwards) = match runs.get(shortest) {
            Some(run) => (shortest + 1, 1 + usize::from(*run) / (shortest + 1)),
            None => (1, 1),
        };
        let offset = at - 1;
        let backwards = if bases[offset] == bases[offset + unit] {
            find_number_of_repetitions(&bases[at..at + unit], &bases[..at], false)
        } else {
            0
        };
        each(offset, (forwards as i32 + backwards).min(MAX_REPEAT_LENGTH));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_answer_under_two_to_the_minus_1920_may_hide_a_subnormal() {
        assert!(!reach_subnormals(&[vec![0.0, -577.9], vec![]]));
        assert!(reach_subnormals(&[vec![0.0], vec![0.0, -578.1]]));
    }

    #[test]
    fn every_offset_has_the_repeat_length_found_there() {
        let mut state = 1u32;
        let mut draw = |below: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % below
        };
        let mut longest = 0;
        for length in 0..600 {
            // Repeats of drawn units, the odd base wrong, in an alphabet of one to four letters.
            let letters = 1 + draw(4);
            let mut bases = Vec::new();
            while bases.len() < length {
                let unit: Vec<u8> = (0..1 + draw(10))
                    .map(|_| b"ACGT"[draw(letters) as usize])
                    .collect();
                for _ in 0..1 + draw(30) {
                    bases.extend(&unit);
                }
                if draw(3) == 0 {
                    bases.push(b'N');
                }
            }
            bases.truncate(length);
            let mut offsets = (0..length.saturating_sub(1)).rev();
            for_each_tandem_repeat_length(&bases, |offset, found| {
                assert_eq!(Some(offset), offsets.next());
                let expected = find_tandem_repeat_units(&bases, offset).1;
                assert_eq!(found, expected, "{offset} of {bases:?}");
                longest = longest.max(found);
            });
            assert_eq!(offsets.next(), None);
        }
        assert_eq!(longest, MAX_REPEAT_LENGTH);
    }
}
