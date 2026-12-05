//! Ported from `org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine`
//! (`isActive`) and `ReferenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny` (GATK 4.6.2.0):
//! how likely a locus is to hold a variant, which the activity profile turns into assembly
//! regions.
//!
//! Each sample's pileup is scored as reference against anything else: a base at or under the
//! minimum base quality is skipped (a deletion never is, and is scored at the reference-model
//! deletion quality), and a base is "alternate" if it differs from the reference or sits in, next
//! to, or beside an indel or a soft clip. The likelihoods are then stored as PLs, so what the rest
//! of the computation reads is **the PL-rounded likelihoods**, not the ones just computed. One
//! sample's state is the Dirichlet posterior that it is not hom-ref; several samples' is the QUAL
//! of a genotyping engine run on a fake `N`/`<FAKE_ALT>` site at a calling confidence of 4, as a
//! probability. Alternate bases next to a soft clip add the read's soft-clipped bases of quality
//! above 28 to a running average, and an average above 6 marks the state as high-quality soft
//! clips with that average as its value.
//!
//! The force-calling and pileup-detection branches are not ported.
//!
//! # Reading this file without reading Rust
//!
//! - `Result<T, E>` is "a value or an error"; [`EngineError`] stands for the exceptions the Java
//!   throws, and `?` after a call returns its error to the caller at once;
//! - `Option<T>` is "a value or nothing", Java's nullable reference checked by the compiler;
//! - `&T` is a read-only borrow and `&mut T` a writable one (only one at a time); `'_` in a type
//!   such as `ReadPileup<'_>` only says the value borrows from something else;
//! - `u8` is an unsigned byte, where Java's `byte` is signed: `x as i8` reinterprets the same
//!   eight bits as Java would read them;
//! - `usize` is an unsigned index type Java lacks; `as f64` converts it to a `double`.

use gatk_engine::allele_frequency_calculator::{AlleleFrequencyCalculator, Priors};
use gatk_engine::locus_iterator::AlignmentContext;
use gatk_engine::math_utils::{max_element_index, qual_to_prob};
use gatk_engine::pileup::PileupElement;
use gatk_engine::read_pileup::ReadPileup;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::variant::{Genotype, VariantContext};

use crate::calculate_genotype_posteriors::gls_to_pls;
use crate::genotyping_engine::{Configuration, EngineError, GenotypingEngine, SubsetMethod};

/// `HaplotypeCallerEngine.AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD`.
const AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD: f64 = 6.0;
/// `HaplotypeCallerEngine`'s
/// `MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY`.
const MAXMIN_CONFIDENCE_FOR_ACTIVE_REGION_DISCOVERY: f64 = 4.0;
/// `HaplotypeCallerEngine.MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY`.
const MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY: usize = 2;
/// `ReferenceConfidenceModel.HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD`.
const HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD: u8 = 28;
/// `ReferenceConfidenceModel.REF_MODEL_DELETION_QUAL`.
pub const REF_MODEL_DELETION_QUAL: u8 = 30;

/// `ActivityProfileState.Type`, the two kinds `isActive` sets.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ActivityType {
    None,
    HighQualitySoftClips,
}

impl ActivityType {
    /// The Java enum constant's `name()`.
    pub fn name(self) -> &'static str {
        match self {
            ActivityType::None => "NONE",
            ActivityType::HighQualitySoftClips => "HIGH_QUALITY_SOFT_CLIPS",
        }
    }
}

/// `ActivityProfileState`, with the original active probability `isActive` sets on it.
#[derive(Debug, Clone, PartialEq)]
pub struct ActivityState {
    /// The active probability, `isActiveProb`.
    pub prob: f64,
    pub kind: ActivityType,
    /// `getResultValue()`, null for a locus with no pileup.
    pub result_value: Option<f64>,
    /// `setOriginalActiveProb(gts[maxElementIndex] - gts[0])`: the best genotype's
    /// PL-rounded likelihood less the hom-ref one, from the first sample.
    pub original_active_prob: f64,
}

/// The `HaplotypeCallerArgumentCollection` fields `isActive` reads.
#[derive(Debug, Clone)]
pub struct IsActiveArguments {
    pub sample_ploidy: usize,
    pub snp_heterozygosity: f64,
    pub indel_heterozygosity: f64,
    pub heterozygosity_standard_deviation: f64,
    pub standard_confidence_for_calling: f64,
    pub max_alternate_alleles: usize,
    pub min_base_quality_score: u8,
    pub ref_model_deletion_quality: u8,
    /// `flowBasedModel`: a likelihood engine of the flow-based kind, under which a deletion below
    /// the base quality threshold is skipped like a base.
    pub flow_based_model: bool,
    /// `--activeregion-alt-multiplier` (4.7.0.0): the weight of an ALT read's terms.
    pub active_region_alt_multiplier: f64,
}

/// The argument collection's own defaults (`HaplotypeCallerArgumentCollection` and
/// `StandardCallerArgumentCollection`), what a command line that sets none of them gets.
impl Default for IsActiveArguments {
    fn default() -> Self {
        IsActiveArguments {
            sample_ploidy: 2,
            snp_heterozygosity: 0.001,
            indel_heterozygosity: 1.25e-4,
            heterozygosity_standard_deviation: 0.01,
            standard_confidence_for_calling: 30.0,
            max_alternate_alleles: 6,
            min_base_quality_score: 10,
            ref_model_deletion_quality: REF_MODEL_DELETION_QUAL,
            flow_based_model: false,
            active_region_alt_multiplier: 1.0,
        }
    }
}

/// `MathUtils.RunningAverage`: Welford's running mean.
///
/// ```java
/// obs_count++;
/// double oldMean = mean;
/// mean += (obs - mean) / obs_count; // update mean
/// ```
///
/// The mean is updated incrementally, as the Java does, rather than summed and divided at the
/// end; the two can round differently. The Java's running variance `s` is not kept: `isActive`
/// only reads `mean()`.
#[derive(Debug, Clone, Default)]
pub struct RunningAverage {
    mean: f64,
    count: u64,
}

impl RunningAverage {
    /// `add(obs)`: the count first, then the mean moved by the observation's share of the gap.
    pub fn add(&mut self, observation: f64) {
        self.count += 1;
        self.mean += (observation - self.mean) / self.count as f64;
    }

    /// `mean()`, which is zero before the first observation, as the Java field starts.
    pub fn mean(&self) -> f64 {
        self.mean
    }
}

/// The active-region evaluator: `isActive` with the engine it builds for it.
///
/// `calculator` serves the single-sample shortcut and `engine` the multi-sample genotyping; the
/// Java reaches both through one `MinimalGenotypingEngine`, which the port splits.
pub struct ActiveRegionEvaluator {
    arguments: IsActiveArguments,
    ploidy: usize,
    calculator: AlleleFrequencyCalculator,
    engine: GenotypingEngine,
    samples: Vec<String>,
    // What each pileup element adds to each genotype, per quality and alternate-ness.
    terms: crate::reference_confidence_model::RefVsAnyTerms,
}

impl ActiveRegionEvaluator {
    /// `initializeActiveRegionEvaluationGenotyperEngine`: the caller's arguments with a ploidy of
    /// at least two, a calling confidence of at most 4, and variant sites only.
    ///
    /// ```java
    /// activeRegionArgs.outputMode = OutputMode.EMIT_VARIANTS_ONLY;
    /// ```
    ///
    /// The contamination fraction the Java also sets to zero is not modelled here.
    pub fn new(arguments: IsActiveArguments, samples: Vec<String>) -> Self {
        let ploidy = arguments
            .sample_ploidy
            .max(MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY);
        let priors = Priors {
            snp_heterozygosity: arguments.snp_heterozygosity,
            indel_heterozygosity: arguments.indel_heterozygosity,
            heterozygosity_standard_deviation: arguments.heterozygosity_standard_deviation,
            sample_ploidy: ploidy,
        };
        // Two calculators from the same priors: one answers the single-sample shortcut, the other
        // is owned by the genotyping engine for the multi-sample path.
        let calculator = AlleleFrequencyCalculator::make_calculator(&priors);
        // `activeRegionArgs`: the caller's confidence capped at 4 (`Math.min`), every output
        // flag off but the ones `configure_from_caller` sets later.
        let configuration = Configuration {
            standard_confidence_for_calling: MAXMIN_CONFIDENCE_FOR_ACTIVE_REGION_DISCOVERY
                .min(arguments.standard_confidence_for_calling),
            max_alternate_alleles: arguments.max_alternate_alleles,
            sample_ploidy: ploidy,
            annotate_number_of_alleles_discovered: false,
            emit_all_active_sites: false,
            allele_specific: false,
            emit_all_confident_sites: false,
            annotate_all_sites_with_pls: false,
            force_keep_all_alleles: false,
            force_keep_non_ref: false,
            assignment_method: SubsetMethod::UsePlsToAssign,
        };
        let engine = GenotypingEngine::new(
            configuration,
            AlleleFrequencyCalculator::make_calculator(&priors),
        );
        ActiveRegionEvaluator {
            arguments,
            ploidy,
            calculator,
            engine,
            samples,
            terms: crate::reference_confidence_model::RefVsAnyTerms::new(ploidy),
        }
    }

    /// What `activeRegionArgs` copies from the caller's arguments with
    /// `copyStandardCallerArgsFrom`, after `validateAndInitializeArgs` has run: the assignment
    /// method, `--use-posteriors-to-calculate-qual`, and `annotateAllSitesWithPLs` (forced on in
    /// reference-confidence mode), which `MinimalGenotypingEngine.forceKeepAllele` also answers.
    /// Its `calculateGenotypes` hands over a Hardy-Weinberg prior calculator.
    pub fn configure_from_caller(
        &mut self,
        method: SubsetMethod,
        use_posteriors_to_calculate_qual: bool,
        annotate_all_sites_with_pls: bool,
    ) {
        self.engine.configuration.assignment_method = method;
        self.engine.configuration.annotate_all_sites_with_pls = annotate_all_sites_with_pls;
        self.engine.configuration.force_keep_all_alleles = annotate_all_sites_with_pls;
        self.engine
            .set_use_posteriors_to_calculate_qual(use_posteriors_to_calculate_qual);
        self.engine
            .set_genotype_priors(crate::genotyping_engine::GenotypePriors::assuming_hw(
                gatk_engine::natural_log_utils::java_math_log10(self.arguments.snp_heterozygosity),
                gatk_engine::natural_log_utils::java_math_log10(
                    self.arguments.indel_heterozygosity,
                ),
            ));
    }

    /// `isActive(context, ref, features)`, `ref_base` being the reference base at the locus.
    ///
    /// **What**: the locus's active probability, its soft-clip state and the original active
    /// probability, as the module header describes.
    ///
    /// **Why** each sample's likelihoods go through PLs before being read: the Java stores them
    /// with `GenotypeBuilder(..).PL(genotypeLikelihoods)` and then reads
    /// `genotypes.get(0).getLikelihoods().getAsVector()`, which are the PLs over -10. Reading the
    /// unrounded values would give a different probability.
    pub fn is_active(
        &mut self,
        context: &AlignmentContext<'_>,
        ref_base: u8,
        header: &SamHeader,
    ) -> Result<ActivityState, EngineError> {
        if context.pileup.is_empty() {
            return Ok(ActivityState {
                prob: 0.0,
                kind: ActivityType::None,
                result_value: None,
                original_active_prob: 0.0,
            });
        }
        let mut soft_clips = RunningAverage::default();
        // `splitContextBySampleName`: the one sample takes the whole pileup, as is; its genotype
        // is read back only for its likelihoods, which are the PLs over -10.
        let (prob, first_gls) = if self.samples.len() == 1 {
            let mut first_gls =
                self.ref_vs_any_likelihoods(&context.pileup, ref_base, &mut soft_clips);
            pls_as_gls_in_place(&mut first_gls);
            let prob = self
                .calculator
                .calculate_single_sample_biallelic_non_ref_posterior(&first_gls, true);
            (prob, first_gls)
        } else {
            self.multi_sample_prob(context, ref_base, header, &mut soft_clips)?
        };
        // The soft-clip average decides the state's type; it is the state's value either way.
        let mean = soft_clips.mean();
        let kind = if mean > AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD {
            ActivityType::HighQualitySoftClips
        } else {
            ActivityType::None
        };
        // `MathUtils.maxElementIndex(gts)`: the first of equal maxima, which is why it is not a
        // plain `max_by` (that keeps the last).
        let max = max_element_index(&first_gls, 0, first_gls.len());
        Ok(ActivityState {
            prob,
            kind,
            result_value: Some(mean),
            original_active_prob: first_gls[max] - first_gls[0],
        })
    }

    /// [`Self::is_active`] past the split, with more than one sample: the active probability and
    /// the first genotype's likelihoods.
    fn multi_sample_prob(
        &mut self,
        context: &AlignmentContext<'_>,
        ref_base: u8,
        header: &SamHeader,
        soft_clips: &mut RunningAverage,
    ) -> Result<(f64, Vec<f64>), EngineError> {
        // Each sample with reads, in the pileup's sample order.
        let split: Vec<(String, ReadPileup<'_>)> = {
            context
                .pileup
                .split_by_sample(header, None)
                .map_err(|message| EngineError::Runtime {
                    class: "UserException.ReadMissingReadGroup".to_string(),
                    message,
                })?
                .into_iter()
                .filter(|(_, pileup)| !pileup.is_empty())
                .collect()
        };

        let mut genotypes = Vec::with_capacity(split.len());
        for (sample, pileup) in &split {
            let likelihoods = self.ref_vs_any_likelihoods(pileup, ref_base, soft_clips);
            let mut genotype = Genotype::new(sample, vec![Allele::no_call(); self.ploidy]);
            genotype.pl = Some(gls_to_pls(&likelihoods));
            genotypes.push(genotype);
        }

        // What `genotypes.get(0).getLikelihoods().getAsVector()` gives back: the PLs over -10.
        // With one genotype, `calculateSingleSampleRefVsAnyActiveStateProfileValue`, which is
        // `alleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(
        // log10GenotypeLikelihoods, true)`; otherwise a full `calculateGenotypes` on the fake
        // site, `vcOut == null ? 0.0 : QualityUtils.qualToProb(vcOut.getPhredScaledQual())`.
        let first_gls = gls_of(&genotypes[0]);
        let prob = if genotypes.len() == 1 {
            self.calculator
                .calculate_single_sample_biallelic_non_ref_posterior(&first_gls, true)
        } else {
            let alleles = vec![
                Allele::create(b"N", true).expect("the fake reference"),
                Allele::create(b"<FAKE_ALT>", false).expect("the fake alternate"),
            ];
            let mut vc = VariantContext::new(&context.contig, i64::from(context.position), alleles);
            vc.genotypes = GenotypesContext::new(genotypes.clone());
            // `None` is the Java's `vcOut == null`; `-10 * log10PError` is `getPhredScaledQual()`.
            match self.engine.calculate_genotypes(&vc)? {
                None => 0.0,
                Some(out) => qual_to_prob(-10.0 * out.log10_p_error),
            }
        };
        Ok((prob, first_gls))
    }

    /// `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, minBaseQual, hqSoftClips,
    /// false, activeRegionAltMultiplier)`.
    ///
    /// `readsWereRealigned` is false here, so the Java's `getDeletionQuality` returns
    /// `refModelDeletionQuality` for every deletion, `isAltBeforeAssembly` decides `isAlt`, and the
    /// original-soft-clip skip (`!useSoftClippedBases && readsWereRealigned`) never runs. Each
    /// counted element then adds, as `applyPileupElementRefVsNonRefLikelihoodAndCount` does:
    ///
    /// ```java
    /// final double readWeight = isAlt ? altReadWeight : 1.0;
    /// // Homozygous likelihoods don't need the logSum trick.
    /// result.genotypeLikelihoods[0] += readWeight * (referenceLikelihood + log10Ploidy);
    /// ```
    ///
    /// and likewise the last entry with `nonRefLikelihood`, and the heterozygous entries through
    /// `approximateLog10SumLog10`, each term weighted the same way.
    fn ref_vs_any_likelihoods(
        &mut self,
        pileup: &ReadPileup<'_>,
        ref_base: u8,
        soft_clips: &mut RunningAverage,
    ) -> Vec<f64> {
        let count = self.ploidy + 1;
        let log10_ploidy = self.terms.log10_ploidy;
        let mut likelihoods = vec![0.0; count];
        let mut read_count = 0usize;
        for element in &pileup.elements {
            let qual = if element.is_deletion() {
                self.arguments.ref_model_deletion_quality
            } else {
                element.qual()
            };
            // `if ( (qual <= minBaseQual) && (flowBasedModel || !p.isDeletion()))`: the Java
            // compares two signed bytes, so both are read as `i8` here.
            if (qual as i8) <= (self.arguments.min_base_quality_score as i8)
                && (self.arguments.flow_based_model || !element.is_deletion())
            {
                continue;
            }
            read_count += 1;
            let is_alt = is_alt_before_assembly(element, ref_base);
            let weight = if is_alt {
                self.arguments.active_region_alt_multiplier
            } else {
                1.0
            };
            for (slot, term) in likelihoods.iter_mut().zip(self.terms.get(qual, is_alt)) {
                *slot += weight * term;
            }
            // `hqSoftClips != null` always holds here: `isActive` passes its running average.
            if is_alt && element.is_next_to_soft_clip() {
                soft_clips.add(f64::from(count_high_quality_soft_clips(
                    element.read,
                    HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD,
                )));
            }
        }
        let denominator = read_count as f64 * log10_ploidy;
        for value in &mut likelihoods {
            *value -= denominator;
        }
        likelihoods
    }
}

/// `GenotypeLikelihoods.fromPLs(pls).getAsVector()`: each PL divided by -10.
///
/// `expect` aborts with the message if the genotype has no PL; every genotype `is_active` builds
/// has one.
fn gls_of(genotype: &Genotype) -> Vec<f64> {
    gls_from_pls(genotype.pl.as_ref().expect("a PL"))
}

/// The PLs read back as log10 likelihoods: an `int` widened to `double`, then divided, as
/// `GenotypeLikelihoods.PLsToGLs` does.
fn gls_from_pls(pls: &[i32]) -> Vec<f64> {
    pls.iter().map(|&pl| f64::from(pl) / -10.0).collect()
}

/// `gls_from_pls(&gls_to_pls(likelihoods))`, written over the likelihoods.
fn pls_as_gls_in_place(likelihoods: &mut [f64]) {
    let adjust = likelihoods
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    // `gls_to_pls` inlined, without its vector: `floor(x + 0.5)` and the saturating `as i32`
    // stand for its `Math.round` and its cap at `MAX_PL`. The test below holds the two together
    // bit for bit on its cases, infinities included.
    for value in likelihoods {
        let pl = ((-10.0 * (*value - adjust)) + 0.5).floor() as i32;
        *value = f64::from(pl) / -10.0;
    }
}

/// `ReferenceConfidenceModel.isAltBeforeAssembly`: the same seven tests, in the Java's order.
fn is_alt_before_assembly(element: &PileupElement<'_>, ref_base: u8) -> bool {
    element.base() != ref_base
        || element.is_deletion()
        || element.is_before_deletion_start()
        || element.is_after_deletion_end()
        || element.is_before_insertion()
        || element.is_after_insertion()
        || element.is_next_to_soft_clip()
}

/// `AlignmentUtils.countHighQualitySoftClips`: soft-clipped bases of quality above the threshold.
///
/// Walks the CIGAR with a read offset: a soft clip counts its bases one by one, any other
/// read-consuming operator only advances the offset. A quality missing from the record counts as
/// zero (`unwrap_or(0)`) where the Java's `read.getBaseQuality(alignPos++)` would read the array.
pub fn count_high_quality_soft_clips(read: &BamRecord, threshold: u8) -> i32 {
    let mut count = 0;
    let mut position = 0usize;
    for element in &read.cigar.elements {
        let length = element.length as usize;
        if element.op == Op::S {
            for _ in 0..length {
                if read.base_qualities.get(position).copied().unwrap_or(0) > threshold {
                    count += 1;
                }
                position += 1;
            }
        } else if element.op.consumes_read_bases() {
            position += length;
        }
    }
    count
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_in_place_gls_are_the_rounded_pls_read_back() {
        let cases: [&[f64]; 5] = [
            &[0.0, -1.25, -7.5],
            &[-3.3, -0.04, -12.0],
            &[-0.05, -0.05],
            &[-1e300, -2.0, -4.0, -8.0],
            &[f64::NEG_INFINITY, -1.0, -2.0],
        ];
        for case in cases {
            let mut got = case.to_vec();
            pls_as_gls_in_place(&mut got);
            let expected = gls_from_pls(&gls_to_pls(case));
            let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(&got), bits(&expected), "{case:?}");
        }
    }
}
