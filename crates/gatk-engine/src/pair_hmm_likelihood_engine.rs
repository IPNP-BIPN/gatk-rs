//! Ported from `org.broadinstitute.hellbender.tools.walkers.haplotypecaller`
//! (`PairHMMLikelihoodCalculationEngine`, `ReadLikelihoodCalculationEngine`'s statics and
//! defaults, `StandardPairHMMInputScoreImputator`) and
//! `utils.pairhmm.PairHMM.computeLog10Likelihoods`, GATK 4.7.0.0 (the four Java files are
//! unchanged since 4.6.2.0): every read against every haplotype, the way HaplotypeCaller and
//! Mutect2 score their reads. The partially determined function below follows
//! `PDPairHMMLikelihoodCalculationEngine`, whose 4.7.0.0 file differs from 4.6.2.0's (its
//! constructor builds the HMM with `hmmType.makeNewHMM` and can choose the AVX
//! `VectorLoglessPairPDHMM`); the Java recursion it reaches is [`crate::pd_pair_hmm`]'s.
//!
//! Each read is prepared, scored with the Java `LoglessPairHMM` ([`crate::pair_hmm`]), and the
//! matrix is then normalized and filtered:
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
//!
//! On the second point, the reference's per-read loop sets the flag once and never changes it:
//!
//! ```java
//! final boolean isFirstHaplotype = true;
//! ```
//!
//! (`PairHMM.java:228`), and it is the argument passed as `recacheReadValues`.
//!
//! # Which kernel, and why
//!
//! The Java `LoglessPairHMM` is the kernel the goldens pin. HaplotypeCaller's `FASTEST_AVAILABLE`
//! would pick the Intel GKL `VectorLoglessPairHMM`, but in the pinned oracle image both vectorised
//! flavours raise `HardwareFeatureException` (no `libgomp.so.1`), so every golden taken there is
//! the scalar Java kernel's answer; the `pair-hmm` suite also shows that `LoglessPairHMM` and
//! `Log10PairHMM` disagree on all twelve of its pairs, so the choice is not free. The fgkl PairHMM
//! was rejected for the port (`docs/fgkl-and-lorikeet.md`, issue 1391): its last step is the
//! platform's log10 and not Java's.
//!
//! The `pair-hmm-likelihood-engine` suite (`pair_hmm_likelihood_engine.txt.gz`, 1191 rows) then
//! pins this file's preparation, normalization and filtering: the `processed` rows the prepared
//! qualities, the `lk` rows each likelihood's bits, the `pcr` rows (63) every entry of the PCR
//! cache, and the `repeat` rows `findTandemRepeatUnits`.
//!
//! # Reading this file without reading Rust
//!
//! - `u8` is an unsigned byte, where Java's `byte` is signed; `value as i8` reinterprets the same
//!   bits as signed, which is how the quality comparisons stay Java's. `0xff & b` in the reference
//!   is the opposite move, and the port's `u8` already holds that value.
//! - `Result<T, LikelihoodEngineError>` is "a value or the reference's exception"; `?` returns
//!   the error from the enclosing function at once, and `.map_err(...)` wraps it first.
//! - `Option<T>` is "a value or nothing": `Some(params)` where the reference's `dragstrParams` is
//!   set, `None` where it is `null`.
//! - `for (a, x) in v.iter().enumerate()` walks `v` with the index `a`; `zip` walks two lists in
//!   step.
//! - `&bases[a..b]` is a view of `bases` from `a` up to `b`, not a copy: the reference's
//!   `(array, offset, length)` arguments.

use htsjdk_bam::record::BamRecord;

use crate::allele_likelihoods::{AlleleLikelihoods, LikelihoodsError};
use crate::allele_list::{AlleleList, SampleList};
use crate::clipping::{hard_clip_soft_clipped_bases_cow, ClipError};
use crate::dragstr::{dragstr_impute, DragstrError, DragstrParams};
use crate::gpu;
use crate::haplotype::Haplotype;
use crate::pair_hmm::{
    fast_round, log10_read_likelihood_given_haplotype_log10,
    reads_likelihoods_given_haplotypes_log10, HmmRead,
};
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
    /// `IllegalArgumentException("baseQualityScoreThreshold must be greater than or equal to 6
    /// ...")`.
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
    /// `AVX_LOGLESS_CACHING(_OMP)`: GKL's native kernel ([`crate::pairhmm_gkl`]) instead of the
    /// Java one.
    pub native_pair_hmm: Option<crate::pairhmm_gkl::Native>,
    /// `EXACT` (`Some(true)`) or `ORIGINAL` (`Some(false)`): `Log10PairHMM(doExactLog10)` instead
    /// of `LoglessPairHMM`.
    pub log10_pair_hmm: Option<bool>,
    /// `--dragen-pd-pair-hmm-implementation AVX_LOGLESS_CACHING`: GKL's native PDHMM
    /// ([`crate::pairhmm_gkl::pdhmm`]) instead of the Java `LoglessPDPairHMM`.
    pub native_pd_pair_hmm: Option<crate::pairhmm_gkl::pdhmm::NativePd>,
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
            native_pair_hmm: None,
            log10_pair_hmm: None,
            native_pd_pair_hmm: None,
        }
    }
}

/// `PairHMMLikelihoodCalculationEngine` with the Java `LOGLESS_CACHING` PairHMM and no DRAGstr
/// parameters.
#[derive(Debug, Clone)]
pub struct PairHmmLikelihoodEngine {
    arguments: LikelihoodEngineArguments,
    /// `pcrIndelErrorModelCache`, indexed by repeat length; empty without a rate factor.
    pcr_indel_error_model_cache: Vec<u8>,
}

/// `getErrorModelAdjustedQual(repeatLength, rateFactor)`.
pub fn error_model_adjusted_qual(repeat_length: i32, rate_factor: f64) -> u8 {
    // `Math.exp`; the answer is rounded to an integer, and the `pcr` rows measure every value.
    // `MathUtils.fastRound`, `(int) (d + 0.5d)` for a positive `d`, which [`fast_round`]
    // reproduces; the `(byte)` cast of a value from 10 to 40 is the value.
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
        // The reference first replaces the PCR model with `NONE` when DRAGstr parameters are set:
        //
        // ```java
        // this.pcrErrorModel = this.dragstrParams == null ? pcrErrorModel : PCRErrorModel.NONE;
        // ```
        //
        // (`PairHMMLikelihoodCalculationEngine.java:144`). The port keeps the model, but with
        // DRAGstr the imputation discards the indel qualities it caps, so nothing printed or
        // scored differs.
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
        for i in 1..bases.len() {
            let (_, repeat_length) = find_tandem_repeat_units(bases, i - 1);
            let cap = self.pcr_indel_error_model_cache[repeat_length as usize];
            insertion[i - 1] = insertion[i - 1].min(cap);
            deletion[i - 1] = deletion[i - 1].min(cap);
        }
    }

    /// `capMinimumReadQualities`; `setToFixedValueIfTooLow` compares signed bytes:
    ///
    /// ```java
    /// return currentVal < minQual ? fixedQual : currentVal;
    /// ```
    ///
    /// so a quality of 128 or more, negative as a Java `byte`, is squashed to Q6 like a low one.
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
                // `(byte) Math.min(0xff & readQuals[i], read.getMappingQuality())`: unsigned.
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
            // Milestone GPU: the same likelihoods from the device, for every read up to the first
            // the imputation refuses.
            let device = if gpu::requested() && self.arguments.log10_pair_hmm.is_none() {
                let inputs: Vec<_> = hmm_reads
                    .iter()
                    .map(|read| gpu::ReadInputs {
                        bases: read.bases,
                        qualities: read.quals,
                        insertion: read.insertion_quals,
                        deletion: read.deletion_quals,
                        gap_continuation: read.gap_continuation,
                    })
                    .collect();
                gpu::pair_hmm_log10(&haplotype_bases, &inputs)
            } else {
                None
            };
            // Otherwise on the CPU, every haplotype at once: `Log10PairHMM` for `EXACT` and
            // `ORIGINAL`, GKL's kernel when `--pair-hmm-implementation` names it, the Java
            // `LoglessPairHMM` otherwise. Each gives the same bits as one pair at a time.
            if device.is_none() && !hmm_reads.is_empty() {
                let views: Vec<&[u8]> = haplotype_bases.iter().map(Vec::as_slice).collect();
                let mut flat = vec![0.0; views.len() * hmm_reads.len()];
                match (
                    self.arguments.log10_pair_hmm,
                    self.arguments.native_pair_hmm,
                ) {
                    // `Log10PairHMM` has no batch form: one pair at a time, haplotype-major as the
                    // batch kernels fill `flat`.
                    (Some(exact), _) => {
                        for (values, haplotype) in flat.chunks_mut(hmm_reads.len()).zip(&views) {
                            for (value, read) in values.iter_mut().zip(&hmm_reads) {
                                *value = log10_read_likelihood_given_haplotype_log10(
                                    haplotype, read, exact,
                                );
                            }
                        }
                    }
                    (None, Some(native)) => {
                        crate::pairhmm_gkl::reads_likelihoods_given_haplotypes_log10(
                            native.variant,
                            native.use_double,
                            &views,
                            &hmm_reads,
                            &mut flat,
                        )
                    }
                    (None, None) => {
                        reads_likelihoods_given_haplotypes_log10(&views, &hmm_reads, &mut flat)
                    }
                }
                for (values, answers) in sample_values.iter_mut().zip(flat.chunks(hmm_reads.len()))
                {
                    values[..hmm_reads.len()].copy_from_slice(answers);
                }
            }
            // The checks and the results file in the reference's order: read by read.
            for (r, read) in hmm_reads.iter().enumerate() {
                for (a, haplotype) in haplotype_bases.iter().enumerate() {
                    let likelihood = match &device {
                        Some(values) => values[r * haplotype_bases.len() + a],
                        None => sample_values[a][r],
                    };
                    sample_values[a][r] = likelihood;
                    if likelihood > 0.0 || likelihood.is_nan() {
                        return Err(LikelihoodEngineError::InvalidLikelihood(likelihood));
                    }
                    // `writeToResultsFileIfApplicable`: space-separated, each line starting with
                    // its newline, after the header the constructor wrote without one.
                    // `String.format("%e", lk)` is [`java_scientific`], which does not always
                    // print the same digits; see its documentation.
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
                            java_scientific(likelihood),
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
    /// `filterPoorlyModeledEvidence(result, dynamicDisqualification, ...)`: the fixed threshold
    /// from each read's HMM qualities, or the dynamic one where it is lower.
    fn filter_poorly_modeled(
        &self,
        result: &mut AlleleLikelihoods<BamRecord, Haplotype>,
        hmm_qualities: &[Vec<Vec<u8>>],
    ) -> Result<(), LikelihoodEngineError> {
        let fixed = |length: usize, cap: bool| {
            log10_min_true_likelihood(length, self.arguments.expected_error_rate_per_base, cap)
        };
        let dynamic = self.arguments.dynamic_disqualification;
        let scale = self.arguments.read_disqualification_scale;
        let name = |read: &BamRecord| read.read_name.clone();
        result
            .filter_poorly_modeled_evidence_named(
                |sample, evidence, read: &BamRecord| {
                    let qualities = &hmm_qualities[sample][evidence];
                    if !dynamic {
                        return fixed(qualities.len(), true);
                    }
                    let threshold = log10_dynamic_read_qual_threshold(qualities, scale);
                    let maximum = fixed(qualities.len(), false);
                    if threshold < maximum {
                        crate::genotyper_debug::println(&format!(
                            "For read {} replacing old threshold ({}) with new threshold: {}",
                            read.read_name,
                            java_double_to_string(maximum),
                            java_double_to_string(threshold)
                        ));
                        threshold
                    } else {
                        maximum
                    }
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
    pub fn compute_read_likelihoods_partially_determined(
        &self,
        haplotypes: &[Haplotype],
        samples: &[String],
        reads: &[Vec<BamRecord>],
        overlap_range: i32,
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
            // `VectorLoglessPairPDHMM`: every read imputed, then every pair scored in one native
            // call, read-major, before the overlap check rules pairs out.
            let native = match self.arguments.native_pd_pair_hmm {
                Some(native) if !processed.is_empty() => {
                    let imputed = processed
                        .iter()
                        .map(|read| self.impute(read))
                        .collect::<Result<Vec<_>, _>>()?;
                    let hmm_reads: Vec<HmmRead<'_>> = processed
                        .iter()
                        .zip(&imputed)
                        .map(|(read, (insertion, deletion, gap))| HmmRead {
                            bases: &read.bases,
                            quals: &read.qualities,
                            insertion_quals: insertion,
                            deletion_quals: deletion,
                            gap_continuation: gap,
                        })
                        .collect();
                    let pd_haplotypes: Vec<(&[u8], &[u8])> = haplotype_bases
                        .iter()
                        .zip(&pd)
                        .map(|(bases, pd)| (bases.as_slice(), pd.alternate_bases.as_slice()))
                        .collect();
                    Some(
                        native
                            .compute(&pd_haplotypes, &hmm_reads)
                            .map_err(|failure| LikelihoodEngineError::Thrown(failure.gatk()))?,
                    )
                }
                _ => None,
            };
            for (r, read) in processed.iter().enumerate() {
                let (insertion, deletion, gap_continuation) = self.impute(read)?;
                // `UNCLIPPED_ORIGINAL_SPAN_ATTR`: the original read's unclipped span.
                let original = &sample_reads[r];
                let span = (
                    crate::read_utils::unclipped_start(original),
                    crate::read_utils::unclipped_end(original),
                );
                for (a, haplotype) in haplotype_bases.iter().enumerate() {
                    let extent = &pd[a].determined_extent;
                    let margin = overlap_range + 1;
                    let likelihood = if overlap_range >= 0
                        && !(extent.start <= span.1 + margin && span.0 - margin <= extent.end)
                    {
                        f64::NEG_INFINITY
                    } else if let Some(native) = &native {
                        native[r * haplotypes.len() + a]
                    } else {
                        crate::pd_pair_hmm::pd_read_likelihood_given_haplotype_log10(
                            haplotype,
                            &pd[a].alternate_bases,
                            &read.bases,
                            &read.qualities,
                            &insertion,
                            &deletion,
                            &gap_continuation,
                        )
                        .map_err(LikelihoodEngineError::Thrown)?
                    };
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
                            String::from_utf8_lossy(&read.bases),
                            fastq(&read.qualities),
                            fastq(&insertion),
                            fastq(&deletion),
                            fastq(&gap_continuation),
                            java_scientific(likelihood),
                        ));
                    }
                }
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

/// `String.format("%e", value)`: six decimals and an exponent of at least two digits.
///
/// The six decimals are Rust's `{:.6e}`, the exact binary value rounded half to even, where Java
/// rounds the `Double.toString` digits half-up ([`crate::java_format`] explains the difference
/// and does it Java's way for `%E`). The two disagree when the shortest digits end in a 5 right
/// after the sixth decimal: `-3.6202785` is stored as `-3.62027849999...`, which Rust prints as
/// `-3.620278e+00` and Java as `-3.620279e+00`. It reaches `--pair-hmm-results-file` and
/// `--pdhmm-results-file`; no golden row prints through it.
pub fn java_scientific(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    let text = format!("{value:.6e}");
    let (mantissa, exponent) = text.split_once('e').expect("an exponent");
    let exponent: i32 = exponent.parse().expect("a number");
    let sign = if exponent < 0 { '-' } else { '+' };
    format!("{mantissa}e{sign}{:02}", exponent.abs())
}

/// `log10MinTrueLikelihood(maximumErrorPerBase, capLikelihoods)` for a read whose prepared
/// qualities are `length` long: Q40 for each tolerated error, at most two when capped.
///
/// `length` is the `HMMQuals` length, the hard-clipped read's, which the reference reads from the
/// transient attribute before falling back to `read.getLength()`. `-4.0` is
/// `log10QualPerBase`, and the multiplication by it is the reference's last operation.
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
    // `Math.sqrt` through `jmath`, the same correctly rounded square root, in the reference's
    // order: the scale times the root, then added to the summed means.
    let threshold = sum_mean + scale * jmath::math::sqrt(sum_variance);
    // `QualityUtils.qualToErrorProbLog10`:
    //
    // ```java
    // return QualityUtils.qualToErrorProbLog10(threshold); // = threshold * -.1;
    // ```
    //
    // The reference also refuses a negative `threshold` (`qual must be >= 0.0`), which a negative
    // scale can produce; the port returns the positive product.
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
    let mut max_bw = 0;
    let mut best_bw_unit = &bases[offset..=offset];
    for str_len in 1..=MAX_STR_UNIT_LENGTH {
        if offset + 1 < str_len {
            break;
        }
        let unit = &bases[offset + 1 - str_len..offset + 1];
        max_bw = find_number_of_repetitions(unit, &bases[..offset + 1], false);
        if max_bw > 1 {
            best_bw_unit = unit;
            break;
        }
    }
    let mut best_unit = best_bw_unit;
    let mut max_rl = max_bw;
    if offset < bases.len() - 1 {
        let mut best_fw_unit = &bases[offset + 1..offset + 2];
        let mut max_fw = 0;
        for str_len in 1..=MAX_STR_UNIT_LENGTH {
            if offset + str_len + 1 > bases.len() {
                break;
            }
            let unit = &bases[offset + 1..offset + str_len + 1];
            max_fw = find_number_of_repetitions(unit, &bases[offset + 1..], true);
            if max_fw > 1 {
                best_fw_unit = unit;
                break;
            }
        }
        if best_fw_unit == best_bw_unit {
            max_rl = max_bw + max_fw;
        } else {
            // The backward unit may still be part of the forward one: `TTCTT(C) CCC` at (C) is
            // `(TTC)2` backwards and `(C)3` forwards, and is `(C)4`.
            let backwards = find_number_of_repetitions(best_fw_unit, &bases[..offset + 1], false);
            // The reference stores this count back into `maxBW` before summing; nothing reads
            // `maxBW` afterwards.
            max_rl = max_fw + backwards;
        }
        best_unit = best_fw_unit;
    }
    (best_unit, max_rl.min(MAX_REPEAT_LENGTH))
}
