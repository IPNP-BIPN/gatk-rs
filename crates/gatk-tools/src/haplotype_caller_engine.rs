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

use gatk_engine::allele_frequency_calculator::{AlleleFrequencyCalculator, Priors};
use gatk_engine::interval::SimpleInterval;
use gatk_engine::locus_iterator::{pieces_of, AlignmentContext, Piece};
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
use crate::reference_confidence_model::RefVsAnyTerms;

/// `HaplotypeCallerEngine.AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD`.
const AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD: f64 = 6.0;
/// `HaplotypeCallerEngine.MAXMIN_CONFIDENCE_FOR_CONSIDERING_A_SITE_AS_POSSIBLE_VARIANT_IN_ACTIVE_REGION_DISCOVERY`.
const MAXMIN_CONFIDENCE_FOR_ACTIVE_REGION_DISCOVERY: f64 = 4.0;
/// `HaplotypeCallerEngine.MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY`.
const MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY: usize = 2;
/// `ReferenceConfidenceModel.HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD`.
const HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD: u8 = 28;
/// `ReferenceConfidenceModel.REF_MODEL_DELETION_QUAL`.
pub const REF_MODEL_DELETION_QUAL: u8 = 30;

/// `ActivityProfileState.Type`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ActivityType {
    None,
    HighQualitySoftClips,
}

impl ActivityType {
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
    pub prob: f64,
    pub kind: ActivityType,
    /// `getResultValue()`, null for a locus with no pileup.
    pub result_value: Option<f64>,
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
#[derive(Debug, Clone, Default)]
pub struct RunningAverage {
    mean: f64,
    count: u64,
}

impl RunningAverage {
    pub fn add(&mut self, observation: f64) {
        self.count += 1;
        self.mean += (observation - self.mean) / self.count as f64;
    }

    pub fn mean(&self) -> f64 {
        self.mean
    }
}

/// The active-region evaluator: `isActive` with the engine it builds for it.
#[derive(Clone)]
pub struct ActiveRegionEvaluator {
    arguments: IsActiveArguments,
    ploidy: usize,
    calculator: AlleleFrequencyCalculator,
    engine: GenotypingEngine,
    samples: Vec<String>,
    // What each pileup element adds to each genotype, per quality and alternate-ness.
    terms: RefVsAnyTerms,
    /// The last locus' likelihoods, to be written over.
    likelihoods: Vec<f64>,
}

impl ActiveRegionEvaluator {
    /// `initializeActiveRegionEvaluationGenotyperEngine`: the caller's arguments with a ploidy of
    /// at least two, a calling confidence of at most 4, and variant sites only.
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
        let calculator = AlleleFrequencyCalculator::make_calculator(&priors);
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
            terms: RefVsAnyTerms::new(
                ploidy,
                arguments.min_base_quality_score,
                arguments.active_region_alt_multiplier,
            ),
            arguments,
            ploidy,
            calculator,
            engine,
            samples,
            likelihoods: Vec::new(),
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
                jmath::math::log10(self.arguments.snp_heterozygosity),
                jmath::math::log10(self.arguments.indel_heterozygosity),
            ));
    }

    /// `isActive(context, ref, features)`, `ref_base` being the reference base at the locus.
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
        // `splitContextBySampleName`: the one sample takes the whole pileup, as is.
        let (prob, first_gls) = if self.samples.len() == 1 {
            let mut first_gls =
                self.ref_vs_any_likelihoods(&context.pileup, ref_base, &mut soft_clips);
            (self.only_sample_prob(&mut first_gls), first_gls)
        } else {
            self.multi_sample_prob(context, ref_base, header, &mut soft_clips)?
        };
        let state = activity_state(prob, &first_gls, &soft_clips);
        self.likelihoods = first_gls;
        Ok(state)
    }

    /// [`Self::is_active`] of each locus of `interval`, `None` where no read covers it: what its
    /// pileups add up to, added up one read after the other ([`pieces_of`]).
    ///
    /// `reads` hold, sample by sample and in the order of the pileups, all those over the interval,
    /// and `bases` are the contig's.
    pub fn are_active(
        &mut self,
        reads: &[Vec<&BamRecord>],
        interval: &SimpleInterval,
        bases: &[u8],
    ) -> Result<Vec<Option<ActivityState>>, EngineError> {
        let count = (interval.start..=interval.end).count();
        let width = self.terms.width;
        // Of each sample, at each locus: whether a read of it is there, and its sums. The one sample
        // takes every read.
        let one = self.samples.len() == 1;
        let of_none = || (vec![false; count], vec![0.0; count * width]);
        let mut of_samples = vec![of_none(); if one { 1 } else { reads.len() }];
        let mut soft_clips = vec![RunningAverage::default(); count];
        for (sample, reads) in reads.iter().enumerate() {
            let (covered, sums) = &mut of_samples[if one { 0 } else { sample }];
            for read in reads {
                pieces_of(read, (interval.start, interval.end), |piece| match piece {
                    Piece::Run(run) => {
                        let at = (run.locus - interval.start) as usize;
                        let ref_bases = &bases[run.locus as usize - 1..][..run.bases.len()];
                        covered[at..at + run.bases.len()].fill(true);
                        (self.terms).add_run(&mut sums[at * width..], &run, ref_bases);
                    }
                    Piece::One(position, element) => {
                        let at = (position - interval.start) as usize;
                        covered[at] = true;
                        self.add(
                            &element,
                            bases[position as usize - 1],
                            &mut sums[at * width..(at + 1) * width],
                            &mut soft_clips[at],
                        );
                    }
                })
                .map_err(|error| EngineError::Runtime {
                    class: "IllegalStateException".to_string(),
                    message: format!("{error:?}"),
                })?;
            }
        }
        let mut states = Vec::with_capacity(count);
        for (at, soft_clips) in soft_clips.iter().enumerate() {
            let there = of_samples.iter_mut().enumerate();
            let mut there = there.filter(|(_, (covered, _))| covered[at]);
            let mut likelihoods = || {
                let (sample, (_, sums)) = there.next()?;
                let sums = &mut sums[at * width..(at + 1) * width];
                self.terms.take_ploidy_off(sums);
                Some((sample, &mut sums[..=self.ploidy]))
            };
            let Some((first, first_gls)) = likelihoods() else {
                states.push(None);
                continue;
            };
            let mut genotypes = Vec::new();
            while let Some((sample, likelihoods)) = likelihoods() {
                if genotypes.is_empty() {
                    genotypes.push(self.genotype(&self.samples[first], first_gls));
                }
                genotypes.push(self.genotype(&self.samples[sample], likelihoods));
            }
            let prob = if genotypes.is_empty() {
                self.only_sample_prob(first_gls)
            } else {
                pls_as_gls_in_place(first_gls);
                self.prob_of_samples(&interval.contig, interval.start + at as i32, genotypes)?
            };
            states.push(Some(activity_state(prob, first_gls, soft_clips)));
        }
        Ok(states)
    }

    /// The active probability of the one sample, whose genotype is read back only for its
    /// likelihoods: these become the PLs over -10.
    fn only_sample_prob(&self, likelihoods: &mut [f64]) -> f64 {
        pls_as_gls_in_place(likelihoods);
        self.calculator
            .calculate_single_sample_biallelic_non_ref_posterior(likelihoods, true)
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
            genotypes.push(self.genotype(sample, &likelihoods));
        }

        // What `genotypes.get(0).getLikelihoods().getAsVector()` gives back: the PLs over -10.
        let first_gls = gls_of(&genotypes[0]);
        let prob = if genotypes.len() == 1 {
            self.calculator
                .calculate_single_sample_biallelic_non_ref_posterior(&first_gls, true)
        } else {
            self.prob_of_samples(&context.contig, context.position, genotypes)?
        };
        Ok((prob, first_gls))
    }

    /// The genotype `isActive` gives a sample.
    fn genotype(&self, sample: &str, likelihoods: &[f64]) -> Genotype {
        let mut genotype = Genotype::new(sample, vec![Allele::no_call(); self.ploidy]);
        genotype.pl = Some(gls_to_pls(likelihoods));
        genotype
    }

    /// The active probability at a locus where several samples have reads.
    fn prob_of_samples(
        &mut self,
        contig: &str,
        position: i32,
        genotypes: Vec<Genotype>,
    ) -> Result<f64, EngineError> {
        let alleles = vec![
            Allele::create(b"N", true).expect("the fake reference"),
            Allele::create(b"<FAKE_ALT>", false).expect("the fake alternate"),
        ];
        let mut vc = VariantContext::new(contig, i64::from(position), alleles);
        vc.genotypes = GenotypesContext::new(genotypes);
        Ok(match self.engine.calculate_genotypes(&vc)? {
            None => 0.0,
            Some(out) => qual_to_prob(-10.0 * out.log10_p_error),
        })
    }

    /// `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, minBaseQual, hqSoftClips,
    /// false, activeRegionAltMultiplier)`.
    fn ref_vs_any_likelihoods(
        &mut self,
        pileup: &ReadPileup<'_>,
        ref_base: u8,
        soft_clips: &mut RunningAverage,
    ) -> Vec<f64> {
        let mut likelihoods = std::mem::take(&mut self.likelihoods);
        likelihoods.clear();
        likelihoods.resize(self.terms.width, 0.0);
        for element in &pileup.elements {
            self.add(element, ref_base, &mut likelihoods, soft_clips);
        }
        self.terms.take_ploidy_off(&mut likelihoods);
        likelihoods.pop();
        likelihoods
    }

    /// What one element of the pileup adds to its sums.
    #[inline]
    fn add(
        &mut self,
        element: &PileupElement<'_>,
        ref_base: u8,
        sums: &mut [f64],
        soft_clips: &mut RunningAverage,
    ) {
        let qual = if element.is_deletion() {
            self.arguments.ref_model_deletion_quality
        } else {
            element.qual()
        };
        if (qual as i8) <= (self.arguments.min_base_quality_score as i8)
            && (self.arguments.flow_based_model || !element.is_deletion())
        {
            return;
        }
        let is_alt = is_alt_before_assembly(element, ref_base);
        self.terms.add(sums, qual, is_alt);
        if is_alt && element.is_next_to_soft_clip() {
            soft_clips.add(f64::from(count_high_quality_soft_clips(
                element.read,
                HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD,
            )));
        }
    }
}

/// `ActivityProfileState`, from the active probability and the first genotype's likelihoods.
fn activity_state(prob: f64, first_gls: &[f64], soft_clips: &RunningAverage) -> ActivityState {
    let mean = soft_clips.mean();
    let kind = if mean > AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD {
        ActivityType::HighQualitySoftClips
    } else {
        ActivityType::None
    };
    let max = max_element_index(first_gls, 0, first_gls.len());
    ActivityState {
        prob,
        kind,
        result_value: Some(mean),
        original_active_prob: first_gls[max] - first_gls[0],
    }
}

/// `GenotypeLikelihoods.fromPLs(pls).getAsVector()`.
fn gls_of(genotype: &Genotype) -> Vec<f64> {
    gls_from_pls(genotype.pl.as_ref().expect("a PL"))
}

fn gls_from_pls(pls: &[i32]) -> Vec<f64> {
    pls.iter().map(|&pl| f64::from(pl) / -10.0).collect()
}

/// `gls_from_pls(&gls_to_pls(likelihoods))`, written over the likelihoods.
fn pls_as_gls_in_place(likelihoods: &mut [f64]) {
    let adjust = likelihoods
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    for value in likelihoods {
        let pl = ((-10.0 * (*value - adjust)) + 0.5).floor() as i32;
        *value = f64::from(pl) / -10.0;
    }
}

/// `ReferenceConfidenceModel.isAltBeforeAssembly`.
fn is_alt_before_assembly(element: &PileupElement<'_>, ref_base: u8) -> bool {
    element.base() != ref_base
        || element.is_deletion()
        || !element.is_inside_current_cigar()
            && (element.is_before_deletion_start()
                || element.is_after_deletion_end()
                || element.is_before_insertion()
                || element.is_after_insertion()
                || element.is_next_to_soft_clip())
}

/// `AlignmentUtils.countHighQualitySoftClips`: soft-clipped bases of quality above the threshold.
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
