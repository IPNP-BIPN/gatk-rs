//! `CalculateGenotypePosteriors` and `PosteriorProbabilitiesUtils`, ported from GATK 4.6.2.0.
//!
//! Genotype likelihoods turned into posteriors under a Dirichlet-multinomial prior built from
//! allele counts. Where those counts come from is the whole of the tool. The family-prior half,
//! which runs first when `--pedigree` names a trio, is [`crate::family_priors`].
//!
//! # A site nothing supplies counts for gets a flat prior
//!
//! ```java
//! final boolean useFlatPriors = (!vc1.isSNP() && opts.useFlatPriorsForIndels)
//!         || (resources.isEmpty() && !useDiscoveredACForMissing && numRefSamplesFromMissingResources == 0);
//! ```
//!
//! A flat prior is 1.0 for every genotype, so `PG` comes out all zeros and `PP` equals `PL`.
//!
//! # And the input's own samples only count when there are ten of them
//!
//! ```java
//! final boolean useDiscoveredACForMissing = !opts.ignoreInputSamplesForMissingResources
//!         && (vc1.getNSamples() >= minSamplesToUseInputs || numRefSamplesFromMissingResources != 0);
//! ```
//!
//! `minSamplesToUseInputs` is 10. Below that, a site the panel does not carry falls back to flat
//! priors unless `--num-reference-samples-if-no-call` was given.
//!
//! # MLEAC is preferred, and the reference count is AN minus the alternates
//!
//! ```java
//! if ( context.hasAttribute(MLEAC) && !useAC ) { ac = getAlleleCounts(MLEAC, context); }
//! else if ( context.hasAttribute(AC) ) { ac = getAlleleCounts(AC, context); }
//! ```
//!
//! A panel with `AN=2000;MLEAC=20;AC=200` contributes 1980 reference chromosomes and 20 alternate
//! ones, and `--default-to-allele-count` makes it 1800 and 200. A panel carrying no MLEAC at all
//! falls through to AC and gives the same answer as the flag. The reference count is floored at
//! zero, "because occasionally an MLEAC value will sneak in that's greater than the AN".
//!
//! # The reference samples enter as chromosomes, and only where the panel is silent
//!
//! `--num-reference-samples-if-no-call` is doubled before it enters the prior, and it reaches
//! `calculatePosteriorProbs` as zero at every site the panel does carry.
//!
//! # The SNP pseudocount is chosen by allele LENGTH
//!
//! An allele the same length as the reference takes the SNP pseudocount, a symbolic one takes the
//! larger of the two, and everything else takes the indel one. So a single site can mix them.
//!
//! # And the genotypes are recalled from the posteriors
//!
//! `makeGenotypeCall` with `USE_PLS_TO_ASSIGN` picks the most likely posterior, so a `GT` can
//! change and the `GQ` is recomputed from the `PP` rather than kept from the `PL`.

use gatk_engine::math_utils::{java_math_pow, log10_sum_log10};
use htsjdk_vcf::variant::Value;
use jmath::gamma::log_gamma;
use std::collections::BTreeMap;

/// `PosteriorProbabilitiesUtils.minSamplesToUseInputs`.
pub const MIN_SAMPLES_TO_USE_INPUTS: usize = 10;
/// `HomoSapiensConstants.SNP_HETEROZYGOSITY`, which is both defaults.
pub const DEFAULT_PRIOR: f64 = 1e-3;

/// `HomoSapiensConstants.DEFAULT_PLOIDY`.
pub const DEFAULT_PLOIDY: usize = 2;

/// One allele, which is the reference one or not.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Allele {
    pub bases: String,
    pub is_ref: bool,
}

impl Allele {
    /// `isSymbolic()`, which `*` is not.
    pub fn is_symbolic(&self) -> bool {
        htsjdk_vcf::allele::would_be_symbolic(self.bases.as_bytes())
    }

    pub fn is_non_ref(&self) -> bool {
        self.bases == "<NON_REF>"
    }
}

/// One sample's genotype, reduced to what the posteriors read and write.
#[derive(Debug, Clone, PartialEq)]
pub struct Genotype {
    pub sample: String,
    /// Allele indices into the record's allele list, [`NO_CALL`] for each no-call: the ploidy is
    /// their number.
    pub alleles: Vec<usize>,
    /// `isFiltered()`, whose alleles no count sees.
    pub filtered: bool,
    pub depth: Option<i32>,
    pub gq: Option<i32>,
    pub likelihoods: Option<Vec<i32>>,
    /// `PP`, which a second pass would read in preference to `PL`.
    pub posteriors: Option<Vec<f64>>,
}

/// One record, reduced the same way.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub id: String,
    pub start: i32,
    pub alleles: Vec<Allele>,
    /// The INFO attributes this reads: `AC`, `AN` and `MLEAC`, as they appear in the file, a flag
    /// as nothing.
    pub attributes: BTreeMap<String, String>,
    pub genotypes: Vec<Genotype>,
}

impl Record {
    pub fn reference(&self) -> &Allele {
        self.alleles.first().expect("a reference allele")
    }

    pub fn alternates(&self) -> Vec<&Allele> {
        self.alleles.iter().skip(1).collect()
    }

    /// `VariantContext.isSNP`, which does NOT require the site to be biallelic: a reference of one
    /// base and every alternate of one base is a SNP however many alternates there are.
    ///
    /// Getting this wrong makes `--use-flat-priors-for-indels` flatten a triallelic SNP, which is
    /// what the first version of this port did and what the golden caught.
    pub fn is_snp(&self) -> bool {
        self.alleles.len() > 1
            && self.reference().bases.len() == 1
            && self
                .alternates()
                .iter()
                .all(|allele| allele.bases.len() == 1 && !allele.is_symbolic())
    }

    /// `getAlleleCounts`: AC's or MLEAC's `text`, one count for each alternate.
    fn allele_counts(&self, text: &str) -> Result<Vec<i32>, Refused> {
        if text.is_empty() {
            return Err(Refused::Flag);
        }
        if text.split(',').count() + 1 != self.alleles.len() {
            return Err(Refused::Counts { start: self.start });
        }
        text.split(',').map(integer).collect()
    }

    /// `getAttributeAsInt(AN, -1)`, for the `text` of one.
    fn allele_number(text: &str) -> Result<i32, Refused> {
        match text {
            "" => Err(Refused::NotAString("java.lang.Boolean")),
            _ if text.contains(',') => Err(Refused::NotAString("java.util.ArrayList")),
            _ => integer(text),
        }
    }

    /// The alleles `getCalledChrCount` counts.
    fn called(&self) -> impl Iterator<Item = usize> + '_ {
        (self.genotypes.iter())
            .filter(|genotype| !genotype.filtered)
            .flat_map(|genotype| genotype.alleles.iter().copied())
            .filter(|index| *index != NO_CALL)
    }
}

/// `Integer.parseInt`.
fn integer(text: &str) -> Result<i32, Refused> {
    text.parse()
        .map_err(|_| Refused::NotAnInteger(text.to_string()))
}

/// `PosteriorProbabilitiesOptions`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Options {
    pub snp_prior_dirichlet: f64,
    pub indel_prior_dirichlet: f64,
    pub use_input_samples_allele_counts: bool,
    pub use_mleac: bool,
    pub ignore_input_samples_for_missing_resources: bool,
    pub use_flat_priors_for_indels: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            snp_prior_dirichlet: DEFAULT_PRIOR,
            indel_prior_dirichlet: DEFAULT_PRIOR,
            use_input_samples_allele_counts: true,
            use_mleac: true,
            ignore_input_samples_for_missing_resources: false,
            use_flat_priors_for_indels: false,
        }
    }
}

/// `MathUtils.dirichletMultinomial`, over `Gamma.logGamma`.
pub fn dirichlet_multinomial(params: &[f64], counts: &[i32]) -> f64 {
    let dirichlet_sum: f64 = params.iter().sum();
    let count_sum: f64 = counts.iter().map(|count| f64::from(*count)).sum();
    let mut value = log_gamma(count_sum + 1.0) + log_gamma(dirichlet_sum)
        - log_gamma(dirichlet_sum + count_sum);
    for (param, count) in params.iter().zip(counts) {
        let count = f64::from(*count);
        value += log_gamma(count + param) - log_gamma(*param) - log_gamma(count + 1.0);
    }
    // `logToLog10`.
    value / std::f64::consts::LN_10
}

/// `getDirichletPrior`, over the diploid genotype order AA AB BB AC BC CC.
pub fn get_dirichlet_prior(known_counts: &[f64], ploidy: usize, flat: bool) -> Vec<f64> {
    assert_eq!(
        ploidy, 2,
        "genotype priors are only implemented for ploidy 2"
    );
    let mut priors = Vec::with_capacity(known_counts.len() * (known_counts.len() + 1) / 2);
    for allele2 in 0..known_counts.len() {
        for allele1 in 0..=allele2 {
            if flat {
                priors.push(1.0);
            } else {
                let mut counts = vec![0; known_counts.len()];
                counts[allele1] += 1;
                counts[allele2] += 1;
                priors.push(dirichlet_multinomial(known_counts, &counts));
            }
        }
    }
    priors
}

/// `GenotypeLikelihoods.GLsToPLs`: the maximum becomes zero and the rest are rounded distances.
pub fn gls_to_pls(log10: &[f64]) -> Vec<i32> {
    let adjust = log10.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    log10
        .iter()
        .map(|value| ((-10.0 * (value - adjust)) + 0.5).floor() as i32)
        .collect()
}

/// `GenotypeLikelihoods.getGQLog10FromLikelihoods`, for the chosen genotype.
pub fn gq_log10_from_likelihoods(chosen: usize, likelihoods: &[f64]) -> f64 {
    let mut qual = f64::NEG_INFINITY;
    for (index, value) in likelihoods.iter().enumerate() {
        if index != chosen && *value >= qual {
            qual = *value;
        }
    }
    let qual = likelihoods[chosen] - qual;
    if qual < 0.0 {
        let maximum = likelihoods
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        let total: f64 = likelihoods
            .iter()
            .map(|value| java_math_pow(10.0, value - maximum))
            .sum();
        let chosen_probability = java_math_pow(10.0, likelihoods[chosen] - maximum) / total;
        jmath::math::log10(1.0 - chosen_probability)
    } else {
        -qual
    }
}

/// `hasRealLikelihoods`: a genotype at depth zero whose PLs are all zero carries no data.
pub fn has_real_likelihoods(genotype: &Genotype) -> bool {
    let Some(likelihoods) = &genotype.likelihoods else {
        return false;
    };
    if genotype.depth == Some(0) {
        return likelihoods.iter().max().copied().unwrap_or(0) > 0;
    }
    true
}

/// `parsePosteriorsIntoProbSpace`: the `PP` if there is one, otherwise the `PL`.
pub fn parse_posteriors_into_prob_space(genotype: &Genotype) -> Option<Vec<f64>> {
    if let Some(posteriors) = &genotype.posteriors {
        return Some(posteriors.iter().map(|value| value / -10.0).collect());
    }
    if !has_real_likelihoods(genotype) {
        return None;
    }
    genotype.likelihoods.as_ref().map(|likelihoods| {
        likelihoods
            .iter()
            .map(|value| f64::from(*value) / -10.0)
            .collect()
    })
}

/// `GATKVariantContextUtils.determineReferenceAllele`: the longest reference among the resources
/// that start where `record` does and the record itself, so that a deletion in a resource pads a
/// shorter input. Two of one length must be the same bases.
fn common_reference(record: &Record, resources: &[Record]) -> Result<Allele, Refused> {
    let mut common: Option<&Allele> = None;
    for candidate in resources
        .iter()
        .filter(|resource| resource.start == record.start)
        .chain(std::iter::once(record))
    {
        let mine = candidate.reference();
        match common {
            Some(found) if found.bases.len() > mine.bases.len() || found == mine => {}
            Some(found) if found.bases.len() == mine.bases.len() => {
                return Err(Refused::References {
                    start: record.start,
                    first: found.bases.clone(),
                    second: mine.bases.clone(),
                });
            }
            _ => common = Some(mine),
        }
    }
    Ok(common.expect("the record's own").clone())
}

/// `ReferenceConfidenceVariantContextMerger.remapAlleles`: the common reference, then each
/// alternate extended by the reference bases this record's own reference lacks.
///
/// Symbolic alleles, `*` and no-calls are kept as they are, as in Java.
fn remap_alleles(record: &Record, common_ref: &Allele) -> Vec<Allele> {
    let extra = &common_ref.bases[record.reference().bases.len()..];
    std::iter::once(common_ref.clone())
        .chain(record.alternates().into_iter().map(|allele| {
            if allele.is_symbolic() || matches!(allele.bases.as_str(), "*" | ".") {
                allele.clone()
            } else {
                Allele {
                    bases: format!("{}{extra}", allele.bases),
                    is_ref: false,
                }
            }
        }))
        .collect()
}

/// Why the priors of a record cannot be computed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refused {
    /// `getAlleleCounts`: a record at `start` whose AC or MLEAC has not one value for each
    /// alternate.
    Counts { start: i32 },
    /// `extractInts`: an AC or MLEAC that is a flag.
    Flag,
    /// `Integer.parseInt`: a count that is no integer.
    NotAnInteger(String),
    /// `getAttributeAsInt`: an AN of this class, a flag's or a list's.
    NotAString(&'static str),
    /// `determineReferenceAllele`: two references of one length that differ.
    References {
        start: i32,
        first: String,
        second: String,
    },
    /// Any other: its class and its message.
    Java(&'static str, String),
}

/// What `Integer.parseInt` and `Double.parseDouble` throw for a text that is no number.
fn number_format(text: &str) -> Refused {
    Refused::Java(
        "java.lang.NumberFormatException",
        format!("For input string: \"{text}\""),
    )
}

impl Refused {
    /// The exception's class.
    pub fn class(&self) -> &'static str {
        match self {
            Refused::Counts { .. } => "org.broadinstitute.hellbender.exceptions.UserException",
            Refused::Flag => "java.lang.IllegalArgumentException",
            Refused::NotAnInteger(_) => "java.lang.NumberFormatException",
            Refused::NotAString(_) => "java.lang.ClassCastException",
            Refused::References { .. } => "java.lang.IllegalStateException",
            Refused::Java(class, _) => class,
        }
    }

    /// The exception's message, for a record of `contig`.
    pub fn message(&self, contig: &str) -> String {
        match self {
            Refused::Counts { start } => format!(
                "Variant does not contain the same number of MLE allele counts as alternate \
                 alleles for record at {contig}:{start}"
            ),
            Refused::Flag => "VCF does not have properly formatted MLEAC or AC.".to_string(),
            Refused::NotAnInteger(text) => format!("For input string: \"{text}\""),
            Refused::NotAString(class) => format!(
                "class {class} cannot be cast to class java.lang.String ({class} and \
                 java.lang.String are in module java.base of loader 'bootstrap')"
            ),
            Refused::References {
                start,
                first,
                second,
            } => format!(
                "The provided variant file(s) have inconsistent references for the same \
                 position(s) at {contig}:{start}, {first}* vs. {second}*"
            ),
            Refused::Java(_, message) => message.clone(),
        }
    }
}

/// `addAlleleCounts`: MLEAC first unless `use_ac`, then AC, then the genotypes themselves.
///
/// Each count is keyed by the allele as `remapped` onto the common reference, so a panel that
/// writes a deletion with more padding than the input still counts towards the input's allele.
pub fn add_allele_counts(
    counts: &mut BTreeMap<Allele, i32>,
    record: &Record,
    remapped: &[Allele],
    use_ac: bool,
) -> Result<(), Refused> {
    let mleac = record.attributes.get("MLEAC").filter(|_| !use_ac);
    let allele_counts: Vec<i32> = match mleac.or(record.attributes.get("AC")) {
        Some(text) => record.allele_counts(text)?,
        None => (1..record.alleles.len())
            .map(|index| record.called().filter(|called| *called == index).count() as i32)
            .collect(),
    };
    let alternate_sum: i32 = allele_counts.iter().sum();

    for (index, allele) in record.alleles.iter().enumerate() {
        let count = if allele.is_ref {
            // The reference count is never written down, so it is AN minus the alternates, and
            // floored at zero because an MLEAC can exceed the AN.
            let total = match record.attributes.get("AN") {
                Some(text) => Record::allele_number(text)?,
                None => record.called().count() as i32,
            };
            (total - alternate_sum).max(0)
        } else {
            allele_counts[index - 1]
        };
        *counts.entry(remapped[index].clone()).or_insert(0) += count;
    }
    Ok(())
}

/// What one record comes out as.
#[derive(Debug, Clone, PartialEq)]
pub struct Posteriors {
    /// The `PG` INFO field, absent for a hom-ref block.
    pub prior: Option<Vec<i32>>,
    /// Per sample: the recalled allele indices, the `GQ` and the `PP`.
    pub genotypes: Vec<CalledGenotype>,
}

/// A `CalledGenotype` allele index that stands for `Allele.NO_CALL`.
pub const NO_CALL: usize = usize::MAX;

#[derive(Debug, Clone, PartialEq)]
pub struct CalledGenotype {
    pub sample: String,
    /// Allele indices into the record's alleles, [`NO_CALL`] for a no-call's (`./.`).
    pub alleles: Vec<usize>,
    pub gq: Option<i32>,
    pub posteriors: Option<Vec<i32>>,
    /// The genotype loses its AD, DP, PL and other FORMAT attributes before PP is added.
    pub stripped: bool,
    /// The best genotype holds `<NON_REF>`: the PL written are zeros.
    pub non_ref: bool,
}

impl Posteriors {
    /// What `calculatePosteriorProbs` builds of `vc`: the genotypes that have posteriors called
    /// from them, and but for a hom-ref block the `PG` and the counts of those calls.
    pub fn write_into(&self, vc: &mut htsjdk_vcf::variant::VariantContext) {
        let joined = |values: &[i32]| {
            let texts: Vec<String> = values.iter().map(i32::to_string).collect();
            htsjdk_vcf::variant::Value::Str(texts.join(","))
        };
        for called in &self.genotypes {
            // A genotype with neither PP nor real PLs is copied through as it is.
            let Some(values) = &called.posteriors else {
                continue;
            };
            let Some(genotype) =
                (vc.genotypes.iter_mut()).find(|genotype| genotype.sample_name == called.sample)
            else {
                continue;
            };
            genotype.alleles = (called.alleles.iter())
                // `NO_CALL` is past every record's alleles.
                .map(|index| match vc.alleles.get(*index) {
                    Some(allele) => allele.clone(),
                    None => htsjdk_vcf::allele::Allele::no_call(),
                })
                .collect();
            genotype.gq = called.gq.or(genotype.gq);
            if called.stripped {
                genotype.ad = None;
                genotype.dp = None;
                genotype.pl = None;
                genotype.extended.clear();
            }
            if called.non_ref {
                genotype.pl = Some(vec![0; values.len()]);
            }
            genotype.extended.retain(|(key, _)| key != "PP");
            genotype.extended.push(("PP".to_string(), joined(values)));
        }
        if let Some(prior) = &self.prior {
            vc.attributes.retain(|(key, _)| key != "PG");
            vc.attributes.push(("PG".to_string(), joined(prior)));
            crate::population_priors::chromosome_counts(vc);
        }
    }
}

/// `calculatePosteriorProbs`, over one record and the resources that start where it does.
pub fn calculate_posterior_probs(
    record: &Record,
    resources: &[Record],
    num_ref_samples_from_missing_resources: i32,
    options: &Options,
) -> Result<Posteriors, Refused> {
    let use_discovered_ac_for_missing = !options.ignore_input_samples_for_missing_resources
        && (record.genotypes.len() >= MIN_SAMPLES_TO_USE_INPUTS
            || num_ref_samples_from_missing_resources != 0);

    let mut total_allele_counts: BTreeMap<Allele, i32> = BTreeMap::new();
    let reference_allele_count_for_missing = if resources.is_empty() {
        DEFAULT_PLOIDY as i32 * num_ref_samples_from_missing_resources
    } else {
        0
    };

    let common_ref = common_reference(record, resources)?;
    let remapped = remap_alleles(record, &common_ref);
    for resource in resources {
        if resource.start == record.start {
            let resource_remapped = remap_alleles(resource, &common_ref);
            add_allele_counts(
                &mut total_allele_counts,
                resource,
                &resource_remapped,
                !options.use_mleac,
            )?;
        }
    }
    if (options.use_input_samples_allele_counts && !resources.is_empty())
        || (resources.is_empty() && use_discovered_ac_for_missing)
    {
        add_allele_counts(
            &mut total_allele_counts,
            record,
            &remapped,
            !options.use_mleac,
        )?;
    }

    *total_allele_counts.entry(common_ref.clone()).or_insert(0) +=
        reference_allele_count_for_missing;

    // The pseudocount is chosen by LENGTH, not by the site's type.
    let mut allele_counts: Vec<f64> = remapped
        .iter()
        .map(|allele| {
            let observed = f64::from(*total_allele_counts.get(allele).unwrap_or(&0));
            if allele.bases.len() == common_ref.bases.len() && !allele.is_symbolic() {
                options.snp_prior_dirichlet + observed
            } else if allele.is_symbolic() {
                options
                    .snp_prior_dirichlet
                    .max(options.indel_prior_dirichlet)
                    + observed
            } else {
                options.indel_prior_dirichlet + observed
            }
        })
        .collect();

    // Every count belonging to an allele the input did not carry goes to <NON_REF>, which also
    // takes the larger of the two pseudocounts rather than one of them.
    if let Some(non_ref_index) = record.alleles.iter().position(Allele::is_non_ref) {
        let resource_only: i32 = total_allele_counts
            .iter()
            .filter(|(allele, _)| !remapped.contains(allele))
            .map(|(_, count)| *count)
            .sum();
        allele_counts[non_ref_index] = options
            .snp_prior_dirichlet
            .max(options.indel_prior_dirichlet)
            + f64::from(resource_only);
    }

    let use_flat_priors = (!record.is_snp() && options.use_flat_priors_for_indels)
        || (resources.is_empty()
            && !use_discovered_ac_for_missing
            && num_ref_samples_from_missing_resources == 0);

    let illegal_state = |message: String| Refused::Java("java.lang.IllegalStateException", message);
    // `getMaxPloidy(DEFAULT_PLOIDY)`: the default where no genotype has an allele.
    let ploidy = (record
        .genotypes
        .iter()
        .map(|genotype| genotype.alleles.len())
        .max())
    .filter(|ploidy| *ploidy > 0)
    .unwrap_or(DEFAULT_PLOIDY);
    if ploidy != DEFAULT_PLOIDY {
        return Err(illegal_state(
            "Genotype posteriors not yet implemented for ploidy != 2".to_string(),
        ));
    }
    let prior = get_dirichlet_prior(&allele_counts, DEFAULT_PLOIDY, use_flat_priors);
    let mut called = Vec::new();
    for genotype in &record.genotypes {
        let likelihoods = parse_posteriors_into_prob_space(genotype);
        match likelihoods {
            None => called.push(CalledGenotype {
                sample: genotype.sample.clone(),
                alleles: genotype.alleles.clone(),
                gq: None,
                posteriors: None,
                stripped: false,
                non_ref: false,
            }),
            Some(likelihoods) => {
                if likelihoods.len() != prior.len() {
                    return Err(illegal_state(format!(
                        "Likelihoods not of correct size: expected {}, observed {}",
                        prior.len(),
                        likelihoods.len()
                    )));
                }
                let unnormalized: Vec<f64> = likelihoods
                    .iter()
                    .zip(&prior)
                    .map(|(likelihood, prior)| likelihood + prior)
                    .collect();
                // `MathUtils.normalizeLog10`: the GQ test below is sensitive to the last bit.
                let log10_sum = log10_sum_log10(&unnormalized);
                let posterior: Vec<f64> =
                    unnormalized.iter().map(|value| value - log10_sum).collect();
                let best = max_element_index(&posterior);
                let gq = gq_log10_from_likelihoods(best, &posterior);
                // `makeGenotypeCall`'s "no data" case: a hom-ref or no-call at GQ 0 and DP 0 is
                // stripped to its GT.
                let stripped = genotype.gq == Some(0)
                    && genotype.depth == Some(0)
                    && matches!(genotype.alleles.first(), Some(&(0 | NO_CALL)))
                    && genotype
                        .alleles
                        .iter()
                        .all(|index| *index == genotype.alleles[0]);
                let mut alleles = genotype_alleles(DEFAULT_PLOIDY, best);
                let non_ref = !stripped
                    && alleles
                        .iter()
                        .any(|index| record.alleles[*index].is_non_ref());
                // With no PL left the genotype is called straight from the posteriors, at its own
                // ploidy and without the <NON_REF> or no-call rules below.
                let direct = stripped || (genotype.likelihoods.is_none() && !non_ref);
                if direct {
                    alleles = genotype_alleles(genotype.alleles.len(), best);
                    if let Some(past) = alleles.iter().find(|i| **i >= record.alleles.len()) {
                        return Err(Refused::Java(
                            "java.lang.IndexOutOfBoundsException",
                            format!(
                                "Index {past} out of bounds for length {}",
                                record.alleles.len()
                            ),
                        ));
                    }
                } else if non_ref {
                    // A recalled genotype whose alleles include <NON_REF> is written as hom-ref.
                    alleles = vec![0; DEFAULT_PLOIDY];
                } else if best == 0 && gq > crate::reference_confidence_merger::SUM_GL_THRESH_NOCALL
                {
                    // A hom-ref call less sure than SUM_GL_THRESH_NOCALL (-0.1) is no-called, so a
                    // PL of 0,0,34 comes out as `./.`.
                    alleles = vec![NO_CALL; DEFAULT_PLOIDY];
                }
                called.push(CalledGenotype {
                    sample: genotype.sample.clone(),
                    alleles,
                    gq: (direct || record.alleles.len() > 1).then(|| gq_to_phred(gq)),
                    posteriors: Some(gls_to_pls(&posterior)),
                    stripped,
                    non_ref,
                });
            }
        }
    }

    // A hom-ref block keeps its counts and gains no prior.
    let is_hom_ref_block =
        record.alternates().len() == 1 && record.alleles.iter().any(Allele::is_non_ref);
    Ok(Posteriors {
        prior: if is_hom_ref_block {
            None
        } else {
            Some(gls_to_pls(&prior))
        },
        genotypes: called,
    })
}

/// `MathUtils.maxElementIndex`, which keeps the FIRST maximum.
fn max_element_index(values: &[f64]) -> usize {
    let mut best = 0;
    for (index, value) in values.iter().enumerate() {
        if *value > values[best] {
            best = index;
        }
    }
    best
}

/// `GenotypesCache.get(ploidy, index).asAlleleList`, whose diploid order is AA AB BB AC BC CC.
pub fn genotype_alleles(ploidy: usize, index: usize) -> Vec<usize> {
    if ploidy < 2 {
        return vec![index; ploidy];
    }
    assert_eq!(ploidy, 2, "a record of another ploidy is refused");
    let mut position = 0;
    for allele2 in 0.. {
        for allele1 in 0..=allele2 {
            if position == index {
                return vec![allele1, allele2];
            }
            position += 1;
        }
    }
    unreachable!()
}

/// `Genotype.getGQ`, which is the log10 error rounded and capped at 99.
fn gq_to_phred(log10_perror: f64) -> i32 {
    let value = ((-10.0 * log10_perror) + 0.5).floor() as i64;
    value.clamp(0, 99) as i32
}

/// `apply`: the resources that start where the record does, and the reference-sample count that
/// only applies when there are none.
pub fn apply(
    record: &Record,
    resources: &[Record],
    num_ref_if_missing: i32,
    options: &Options,
    skip_population_priors: bool,
) -> Option<Posteriors> {
    if skip_population_priors {
        return None;
    }
    let matching: Vec<Record> = resources
        .iter()
        .filter(|resource| resource.start == record.start)
        .cloned()
        .collect();
    let num_ref = if matching.is_empty() {
        num_ref_if_missing
    } else {
        0
    };
    Some(
        calculate_posterior_probs(record, &matching, num_ref, options)
            .expect("a count for every alternate"),
    )
}

/// One record as the posteriors read it: the alleles, the counts in INFO, and the genotypes.
pub fn record_from_vc(vc: &htsjdk_vcf::variant::VariantContext) -> Result<Record, Refused> {
    record_with(vc, &vc.genotypes)
}

/// [`record_from_vc`] with these `genotypes`, none for a caller that needs none of the record's.
pub fn record_with(
    vc: &htsjdk_vcf::variant::VariantContext,
    genotypes: &[htsjdk_vcf::variant::Genotype],
) -> Result<Record, Refused> {
    // `parsePosteriorsIntoProbSpace`: a PP that starts with a dot is none.
    let posteriors = |genotype: &htsjdk_vcf::variant::Genotype| -> Result<_, Refused> {
        let Some(text) = genotype.get("PP").and_then(|value| value.format()) else {
            return Ok(None);
        };
        if text.starts_with('.') {
            return Ok(None);
        }
        text.split(',')
            .map(|number| {
                htsjdk_vcf::genotype_likelihoods::parse_java_double(number)
                    .ok_or_else(|| number_format(number))
            })
            .collect::<Result<_, _>>()
            .map(Some)
    };
    let mut attributes = std::collections::BTreeMap::new();
    for key in ["AC", "AN", "MLEAC"] {
        if let Some((_, value)) = vc.attributes.iter().find(|(name, _)| name == key) {
            let text = match value {
                // `getAttributeAsInt` answers its default to an AN without a value.
                Value::Missing if key == "AN" => Some("-1".to_string()),
                value => value.format(),
            };
            if let Some(text) = text {
                attributes.insert(key.to_string(), text);
            }
        }
    }
    Ok(Record {
        id: vc.id.clone(),
        start: vc.start as i32,
        alleles: vc
            .alleles
            .iter()
            .map(|allele| Allele {
                bases: allele.display_string(),
                is_ref: allele.is_reference(),
            })
            .collect(),
        attributes,
        genotypes: genotypes
            .iter()
            .map(|genotype| -> Result<_, Refused> {
                Ok(Genotype {
                    sample: genotype.sample_name.clone(),
                    alleles: genotype
                        .alleles
                        .iter()
                        .map(|allele| {
                            (vc.alleles.iter().position(|candidate| candidate == allele))
                                .unwrap_or(NO_CALL)
                        })
                        .collect(),
                    filtered: genotype.is_filtered(),
                    depth: genotype.dp,
                    gq: genotype.gq,
                    likelihoods: genotype.pl.clone(),
                    posteriors: posteriors(genotype)?,
                })
            })
            .collect::<Result<_, _>>()?,
    })
}
