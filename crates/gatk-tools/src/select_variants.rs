//! `SelectVariants`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.variantutils.SelectVariants` (GATK 4.6.2.0).
//!
//! The first piece of it: the sample selection, which `createSampleNameInclusionList` decides once
//! in `onTraversalStart` before any record is read. Four arguments feed it, `-sn`, `-se`, `-xl-sn`
//! and `-xl-se`, and what they do is not what their names suggest.
//!
//! # Matching nothing selects everything, twice over
//!
//! The accumulated set is empty in two different situations that the code cannot tell apart: no
//! sample was asked for, and every sample asked for turned out not to exist. Both reach
//! `if (samples.isEmpty()) { samples.addAll(vcfSamples); noSamplesSpecified = true; }`, so
//!
//!  * `-se zzz`, an expression matching nothing, outputs **the whole cohort**;
//!  * and `-sn ghost --allow-nonoverlapping-command-line-samples`, whose only name is removed as
//!    missing, does the same.
//!
//! Neither is an empty output and neither is a refusal. A pipeline that selects one sample by
//! pattern and gets the pattern slightly wrong silently carries every sample forward.
//!
//! # The expressions are `find()`, not `matches()`
//!
//! `Utils.filterCollectionByExpressions` compiles each expression and searches with it, so `-se s1`
//! selects a sample named `xs10`. See [`gatk_engine::java_regex`], which is where the search lives
//! and where the reference's compile failure is reproduced: an uncompilable expression comes out as
//! the regex engine's own `PatternSyntaxException`, not wrapped into a `UserException`.
//!
//! # The missing-name check looks at `-sn` only
//!
//! `samplesNotInHeader` is seeded from `sampleNames` alone, never from the expression results, so a
//! name that matches nothing is a four-paragraph refusal while an expression that matches nothing
//! is silent. The names in that message keep the order they were given, comma-separated, while
//! everything else here is sorted: both the header's sample set and the accumulated set are
//! `TreeSet`s, so `-sn tumor -sn s0` writes `s0` first.
//!
//! # Exclusion beats inclusion, and empties by two different routes
//!
//! Exclusion is applied after the empty-means-all rule, so it can empty the set again, and that
//! emptiness **is** a refusal. `noSamplesSpecified` is then `false` either because something was
//! included or because something was excluded, which is why excluding every sample with nothing
//! included reaches the same `UserException` as excluding exactly what was included.
//!
//! # `no_samples_specified` is what decides whether the record is touched at all
//!
//! `subsetGenotypesBySampleNames` returns the record unchanged when it is set, so a run that
//! selects everything keeps the record's INFO as it was, without the `AC`, `AF` and `AN` that a
//! genuinely subset record gains. An exclusion naming a sample that is not in the file clears the
//! flag without removing a column, and the record still comes out unrewritten, but by the later
//! check that the subset has as many samples and alleles as the original.
//!
//! **The genotype columns move regardless.** The writer emits calls in the header's sample order,
//! and the header's order is this sorted list, so a file whose samples are declared `tumor, s1,
//! NA12891, xs10, s0, NA12878` comes out `NA12878, NA12891, s0, s1, tumor, xs10` even when no
//! record was touched. The values follow their sample names rather than their places, which is why
//! nothing is lost, and it is also why a line-by-line comparison of input and output shows a
//! difference that is not a rewriting.

use gatk_engine::genotype_index::GenotypeIndexError;
use gatk_engine::java_hash::compare_strings;
use gatk_engine::java_regex::{self, PatternSyntaxError};
use gatk_engine::jexl::{
    create_expression, create_expression_with_methods, Expression, JexlError, Value as JexlValue,
};
use gatk_engine::subset_alleles::{subset_alleles, AssignmentMethod, Genotype};
use gatk_engine::variant_context_utils::{never_trimmed, trim_alleles, Allele, Variant};

/// The four sample arguments and the flag that forgives a missing name.
#[derive(Debug, Clone, Default)]
pub struct SampleArguments {
    /// `-sn`, in the order given: a `LinkedHashSet` in the reference.
    pub sample_names: Vec<String>,
    /// `-se`.
    pub sample_expressions: Vec<String>,
    /// `-xl-sn`.
    pub exclude_sample_names: Vec<String>,
    /// `-xl-se`.
    pub exclude_sample_expressions: Vec<String>,
    pub allow_nonoverlapping_command_line_samples: bool,
}

/// What the selection decided.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SampleSelection {
    /// The samples to keep, sorted, which is the order the output header carries.
    pub samples: Vec<String>,
    /// Whether nothing was asked for, which is what keeps a record from being rewritten.
    pub no_samples_specified: bool,
}

impl SampleSelection {
    pub fn holds(&self, name: &str) -> bool {
        let found = |held: &String| compare_strings(held, name);
        self.samples.binary_search_by(found).is_ok()
    }
}

/// The two refusals, plus the regex engine's own.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SampleSelectionError {
    /// Names given to `-sn` that the header does not have, in the order they were given.
    SamplesNotInHeader(Vec<String>),
    /// The accumulated set emptied by exclusion.
    AllExcluded,
    /// An expression the pattern compiler refused.
    BadPattern(PatternSyntaxError),
}

impl SampleSelectionError {
    /// The message the reference's exception carries, without the prefix its class adds.
    pub fn message(&self) -> String {
        match self {
            // `String.format("%s%n%n%s%n%n%s%n%n%s", ...)`: `%n` is the platform separator, and the
            // oracle runs on Linux.
            SampleSelectionError::SamplesNotInHeader(names) => format!(
                "Samples entered on command line (through -sf or -sn) that are not present in the \
                 VCF.\n\nA list of these samples:\n\n{}\n\nTo ignore these samples, run with \
                 --allow-nonoverlapping-command-line-samples",
                names.join(",")
            ),
            SampleSelectionError::AllExcluded => {
                "All samples requested to be included were also requested to be excluded."
                    .to_string()
            }
            SampleSelectionError::BadPattern(error) => error.message(),
        }
    }

    pub fn java_class(&self) -> &'static str {
        match self {
            SampleSelectionError::SamplesNotInHeader(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
            }
            SampleSelectionError::AllExcluded => {
                "org.broadinstitute.hellbender.exceptions.UserException"
            }
            SampleSelectionError::BadPattern(error) => error.java_class(),
        }
    }
}

/// `createSampleNameInclusionList`, given the header's samples in whatever order the file has them.
pub fn create_sample_name_inclusion_list(
    header_samples: &[String],
    arguments: &SampleArguments,
) -> Result<SampleSelection, SampleSelectionError> {
    // `VcfUtils.getSortedSampleSet` is a TreeSet, so the order the file declares is already lost.
    // Its order is `String.compareTo`'s, which is UTF-16 code units and not UTF-8 bytes: measured,
    // the two disagree above the BMP, where a sample named with a supplementary character sorts
    // before one named `Ａ` in Java and after it under Rust's own `Ord`.
    let mut vcf_samples: Vec<String> = header_samples.to_vec();
    vcf_samples.sort_by(|left, right| compare_strings(left, right));
    vcf_samples.dedup();

    let from_expressions = filter(&vcf_samples, &arguments.sample_expressions)?;

    // Seeded from `-sn` alone: the expressions are never checked against the header.
    let not_in_header: Vec<String> = arguments
        .sample_names
        .iter()
        .filter(|name| !vcf_samples.contains(name))
        .cloned()
        .collect();

    let mut samples = SortedSet::new();
    samples.extend(&arguments.sample_names);
    samples.extend(&from_expressions);

    if !not_in_header.is_empty() {
        if arguments.allow_nonoverlapping_command_line_samples {
            samples.remove_all(&not_in_header);
        } else {
            return Err(SampleSelectionError::SamplesNotInHeader(not_in_header));
        }
    }

    // The empty set that means "all", reached either by asking for nothing or by asking only for
    // what does not exist.
    let mut no_samples_specified = false;
    if samples.is_empty() {
        samples.extend(&vcf_samples);
        no_samples_specified = true;
    }

    let excluded_from_expressions = filter(&vcf_samples, &arguments.exclude_sample_expressions)?;
    samples.remove_all(&arguments.exclude_sample_names);
    samples.remove_all(&excluded_from_expressions);
    no_samples_specified = no_samples_specified
        && arguments.exclude_sample_names.is_empty()
        && excluded_from_expressions.is_empty();

    if samples.is_empty() && !no_samples_specified {
        return Err(SampleSelectionError::AllExcluded);
    }

    Ok(SampleSelection {
        samples: samples.into_vec(),
        no_samples_specified,
    })
}

fn filter(values: &[String], expressions: &[String]) -> Result<Vec<String>, SampleSelectionError> {
    java_regex::filter_collection_by_expressions(values, expressions, false)
        .map_err(SampleSelectionError::BadPattern)
}

/// The `TreeSet<String>` the reference accumulates into: sorted, and without duplicates.
///
/// Sorted by `String.compareTo`, which is UTF-16 code-unit order. Rust's own `Ord` for `str` is
/// UTF-8 byte order, and the two disagree for every supplementary character: `"\u{1f600}"` sorts
/// before `"\u{ff21}"` in Java and after it here. Sample names are ASCII in practice, and a sort
/// order that is right in practice is exactly the kind of thing that is wrong once.
struct SortedSet {
    values: Vec<String>,
}

impl SortedSet {
    fn new() -> SortedSet {
        SortedSet { values: Vec::new() }
    }

    fn extend(&mut self, values: &[String]) {
        for value in values {
            if let Err(at) = self
                .values
                .binary_search_by(|held| compare_strings(held, value))
            {
                self.values.insert(at, value.clone());
            }
        }
    }

    fn remove_all(&mut self, values: &[String]) {
        self.values.retain(|value| !values.contains(value));
    }

    fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    fn into_vec(self) -> Vec<String> {
        self.values
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `vc.getGenotype("S")` over a filtered half call, `./C`.
    #[test]
    fn a_select_expression_calls_the_genotype_s_methods() {
        use htsjdk_vcf::allele::Allele;
        let alleles = vec![Allele::no_call(), Allele::create(b"C", false).unwrap()];
        let mut genotype = htsjdk_vcf::variant::Genotype::new("S", alleles);
        genotype.dp = Some(3);
        genotype.filters = Some("lowGQ".to_string());
        let record = FilterRecord {
            id: String::new(),
            filters: Vec::new(),
            info: Default::default(),
            genotype_fields: vec![genotype_jexl_context(&genotype)],
            genotype_objects: vec![("S".to_string(), Default::default())],
            genotypes_read: Default::default(),
        };
        let sample = JexlValue::Str("S".to_string());
        let get = ("getGenotype".to_string(), vec![sample]);
        let call = |name: &str| vc_method(&record, "vc", &[get.clone(), (name.into(), vec![])]);
        for name in ["isCalled", "isMixed", "isAvailable", "isFiltered"] {
            assert_eq!(call(name).unwrap(), JexlValue::Bool(true), "{name}");
        }
        for name in ["isHom", "isHomRef", "isHet", "isHomVar", "isNoCall"] {
            assert_eq!(call(name).unwrap(), JexlValue::Bool(false), "{name}");
        }
        assert_eq!(call("getDP").unwrap(), JexlValue::Int(3));
        assert_eq!(call("getGQ").unwrap(), JexlValue::Int(-1));
        assert!(call("isHetNonRef").is_err());
        assert!(record.genotypes_read.get());
    }

    /// The rows of the corpus's `sv_trio.vcf` (dad, kid, mom), against `fam1`'s one child.
    #[test]
    fn mendelian_violations_judge_complete_trios_only() {
        let call = |text: &str, gq: i32| Genotype {
            alleles: text.split('/').map(|allele| allele.parse().ok()).collect(),
            pl: None,
            gq: Some(gq),
            ad: None,
            dp: None,
            attributes: Vec::new(),
        };
        let trio = |dad: &str, kid: &str, kid_gq: i32, mom: &str| Record {
            variant: Variant {
                genotypes: vec![call(dad, 40), call(kid, kid_gq), call(mom, 40)],
                ..Variant::default()
            },
            samples: names(&["dad", "kid", "mom"]),
        };
        let family: Vec<Family> = vec![(Some("mom".into()), Some("dad".into()), "kid".into())];
        let judged = |record: &Record, gq: f64| {
            has_mendelian_violation(record, &family, gq).expect("a diploid child")
        };
        assert!(judged(&trio("0/0", "0/1", 40, "0/0"), 0.0));
        assert!(!judged(&trio("0/1", "0/1", 40, "0/0"), 0.0));
        assert!(judged(&trio("1/1", "0/0", 40, "0/0"), 0.0));
        assert!(judged(&trio("0/0", "0/1", 10, "0/0"), 0.0));
        assert!(!judged(&trio("0/0", "0/1", 10, "0/0"), 20.0));
        assert!(!judged(&trio(".", "1/1", 40, "0/0"), 0.0));
        assert!(!judged(&trio("0/1", "1/1", 40, "0/1"), 0.0));
        assert!(!judged(&trio("0/0", "./.", 40, "0/0"), 0.0));
        assert!(!judged(&trio("0/0", "0/0", 40, "0/0"), 0.0));
        // A child the PED names but the record does not carry is skipped, not refused.
        let orphan: Vec<Family> = vec![(Some("mom".into()), None, "kid".into())];
        let judged = |kid: &str, families: &[Family]| {
            has_mendelian_violation(&trio("0/0", kid, 40, "0/0"), families, 0.0)
        };
        assert_eq!(judged("1/1", &orphan), Some(false));
        // `getAlleles().get(1)` of a haploid child, unless all three are homozygous reference.
        assert_eq!(judged("1", &family), None);
        assert_eq!(judged("0", &family), Some(false));
    }

    fn names(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| value.to_string()).collect()
    }

    /// `TreeSet<String>` is `String.compareTo`, which is UTF-16 code units. Measured against the
    /// reference: Java orders a supplementary character before `Ａ`, Rust's own `Ord` after it.
    #[test]
    fn the_sorted_order_is_javas_and_not_rusts() {
        let samples = names(&["\u{ff21}", "\u{1f600}", "s0"]);
        let selection =
            create_sample_name_inclusion_list(&samples, &SampleArguments::default()).expect("all");
        assert_eq!(
            selection.samples,
            names(&["s0", "\u{1f600}", "\u{ff21}"]),
            "the emoji sorts before Ａ, as its leading surrogate 0xd83d is below 0xff21"
        );

        let mut rusts_own = samples.clone();
        rusts_own.sort();
        assert_ne!(selection.samples, rusts_own);
    }
}

/// The four arguments that change what is written once the samples are known.
#[derive(Debug, Clone, Default)]
pub struct SubsetArguments {
    /// `--remove-unused-alternates`, which also forces the subsetting path for a whole-cohort run.
    pub remove_unused_alternates: bool,
    /// `--preserve-alleles`, which skips the trimming the subset would otherwise end with.
    pub preserve_alleles: bool,
    /// `--keep-original-ac`.
    pub keep_original_chr_counts: bool,
    /// `--keep-original-dp`.
    pub keep_original_depth: bool,
    /// `--remove-fraction-genotypes`, which no-calls genotypes of a record the subset rewrote.
    pub remove_fraction_genotypes: f64,
    /// `--concordance` is given. A record it kept went through `isConcordant`, whose
    /// `vc.getSampleNames().retainAll(samples)` cut the record's own sample map down to the
    /// selected samples, so `subContextFromSamples` takes its fast path and the record is written
    /// as read, with no AC, AN, AF or DP recomputed (broadinstitute/gatk#9646).
    pub concordance_track: bool,
}

/// A record and the names its genotype columns carry, which the engine's `Variant` does not hold.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub variant: Variant,
    pub samples: Vec<String>,
}

/// `subsetGenotypesBySampleNames` followed by `addAnnotations`, which between them decide the whole
/// of the output record.
///
/// Returns the record unchanged where the reference returns `vc` itself, which is what keeps a
/// whole-cohort run from gaining annotations. The two early exits are both the reference's: the
/// first is `noSamplesSpecified && !removeUnusedAlternates`, before anything is decoded, and the
/// second is the subset having as many samples and as many alleles as the original.
pub fn subset_record(
    record: &Record,
    selection: &SampleSelection,
    arguments: &SubsetArguments,
) -> Result<Record, GenotypeIndexError> {
    into_subset(record.clone(), selection, arguments)
}

/// [`subset_record`] of a record the caller is done with.
pub fn into_subset(
    record: Record,
    selection: &SampleSelection,
    arguments: &SubsetArguments,
) -> Result<Record, GenotypeIndexError> {
    fn keep<T>(columns: &mut Vec<T>, kept: &[bool]) {
        let mut kept = kept.iter();
        columns.retain(|_| kept.next() == Some(&true));
    }
    if selection.no_samples_specified && !arguments.remove_unused_alternates {
        return Ok(record);
    }

    // `subContextFromSamples`: the kept columns, in the record's own order.
    let kept: Vec<bool> = record
        .samples
        .iter()
        .map(|name| selection.holds(name))
        .collect();
    if arguments.concordance_track && !arguments.remove_unused_alternates {
        // The writer prints the header's samples, and only theirs.
        let mut record = record;
        keep(&mut record.variant.genotypes, &kept);
        keep(&mut record.samples, &kept);
        return Ok(record);
    }
    let kept_genotypes = || {
        let columns = record.variant.genotypes.iter().zip(&kept);
        columns.filter(|(_, kept)| **kept).map(|(call, _)| call)
    };

    // `rederiveAllelesFromGenotypes`: the alleles some kept genotype actually calls, in the
    // record's order, with the reference put back when no genotype called it.
    let allele_count = record.variant.alleles.len();
    let kept_alleles: Vec<usize> = if arguments.remove_unused_alternates {
        let mut called = vec![false; allele_count];
        let mut added_reference = false;
        for genotype in kept_genotypes() {
            for allele in genotype.alleles.iter().flatten() {
                added_reference = added_reference || *allele == 0;
                called[*allele] = true;
            }
        }
        if !added_reference {
            called[0] = true;
        }
        (0..allele_count).filter(|index| called[*index]).collect()
    } else {
        (0..allele_count).collect()
    };

    // The second early exit, which is why an exclusion naming nobody leaves the record alone.
    if kept.iter().all(|kept| *kept) && kept_alleles.len() == allele_count {
        return Ok(record);
    }

    // `Genotype.hasGQ` and `hasDP`: a field written -1 is one the genotype does not have.
    // shortcut: htsjdk-rs's reader is the place for it, for every tool; move it there when decision
    // 0056 lets that crate change.
    let mut record = record;
    for genotype in &mut record.variant.genotypes {
        genotype.gq = genotype.gq.filter(|gq| *gq != -1);
        genotype.dp = genotype.dp.filter(|dp| *dp != -1);
    }
    let kept_genotypes = || {
        let columns = record.variant.genotypes.iter().zip(&kept);
        columns.filter(|(_, kept)| **kept).map(|(call, _)| call)
    };

    // The depth is summed over the kept samples' ORIGINAL genotypes (`originalVC.getGenotype`),
    // so a DP the subsetting clears still counts, skipping the filtered ones, and written only
    // where at least one of them had a DP at all: where none does, the record keeps its own.
    let depth = kept_genotypes()
        .filter(|genotype| !is_filtered(genotype))
        .filter_map(|genotype| genotype.dp)
        .reduce(i32::wrapping_add);

    let Record {
        mut variant,
        mut samples,
    } = record;
    keep(&mut variant.genotypes, &kept);
    keep(&mut samples, &kept);
    if kept_alleles.len() != allele_count {
        variant.genotypes = subset_alleles(
            &variant.genotypes,
            2,
            allele_count,
            &kept_alleles,
            AssignmentMethod::DoNotAssignGenotypes,
        )?;
        variant.alleles = kept_alleles
            .iter()
            .map(|index| variant.alleles[*index].clone())
            .collect();
    }

    // `--remove-fraction-genotypes`: a genotype is no-called, everything but its GQ kept, unless
    // `randomGenotypes.nextDouble() > fraction`. That generator is an UNSEEDED `new Random()`, so a
    // fraction under one is a draw no run repeats, and one or more no-calls every genotype.
    if arguments.remove_fraction_genotypes > 0.0 {
        for genotype in &mut variant.genotypes {
            if unseeded_double() <= arguments.remove_fraction_genotypes {
                genotype.alleles.fill(None);
                genotype.gq = None;
            }
        }
    }

    // The MLE tags describe a calling that no longer applies, so the reference strips them rather
    // than recomputing them. AC and AF are recomputed below, not stripped.
    variant
        .attributes
        .retain(|(key, _)| key != "MLEAC" && key != "MLEAF");
    add_annotations(&mut variant, allele_count, depth, &kept_alleles, arguments);

    if !arguments.preserve_alleles && !never_trimmed(&variant.alleles) {
        // The trimmer refuses nothing this path can produce: the alleles come from the record's
        // own list, and a subset of them is still a set of plain alleles.
        variant = trim_alleles(&variant, true, true).expect("a subset of the record's own alleles");
    }
    Ok(Record { variant, samples })
}

/// `new Random().nextDouble()`, from a generator seeded off the clock as the reference's is.
fn unseeded_double() -> f64 {
    thread_local! {
        static RANDOM: std::cell::RefCell<gatk_engine::java_random::JavaRandom> =
            std::cell::RefCell::new(gatk_engine::java_random::JavaRandom::new(
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map_or(0, |elapsed| elapsed.as_nanos() as i64),
            ));
    }
    RANDOM.with(|random| random.borrow_mut().next_double())
}

/// `addAnnotations`, in the reference's order: the originals first, read before anything here
/// replaces them, then the recount, then the depth.
fn add_annotations(
    subset: &mut Variant,
    allele_count: usize,
    depth: Option<i32>,
    kept_alleles: &[usize],
    arguments: &SubsetArguments,
) {
    if arguments.keep_original_chr_counts {
        // The per-allele originals are reordered to the new allele list; `.` stands where an
        // allele the original counted no longer exists. AN is a single number and is copied.
        let reorder = |value: &str| -> String {
            if kept_alleles.len() == allele_count {
                return value.to_string();
            }
            let parts: Vec<&str> = value.split(',').collect();
            let mapped: Vec<String> = kept_alleles
                .iter()
                .skip(1)
                .map(|index| {
                    parts
                        .get(index - 1)
                        .map(|part| part.to_string())
                        .unwrap_or_else(|| ".".to_string())
                })
                .collect();
            if mapped.is_empty() {
                ".".to_string()
            } else {
                mapped.join(",")
            }
        };
        for (key, original_key) in [("AC", "AC_Orig"), ("AF", "AF_Orig")] {
            if let Some(reordered) = attribute(subset, key).map(reorder) {
                set_attribute(subset, original_key, &reordered);
            }
        }
        if let Some(value) = attribute(subset, "AN").map(str::to_string) {
            set_attribute(subset, "AN_Orig", &value);
        }
    }

    calculate_chromosome_counts(subset);

    if arguments.keep_original_depth {
        if let Some(value) = attribute(subset, "DP").map(str::to_string) {
            set_attribute(subset, "DP_Orig", &value);
        }
    }

    if let Some(depth) = depth {
        set_attribute(subset, "DP", &depth.to_string());
    }
}

/// `VariantContextUtils.calculateChromosomeCounts(builder, false)`.
///
/// AN is the called chromosome count, AC the count per alternate and AF each of those over AN,
/// and all three skip a FILTERED genotype: a genotype carrying FT is not a called one. AC and AF
/// are removed outright where no alternate is left, which is what an ALT column of `.` means.
///
/// Public because it is the ENGINE's and not this tool's: `CalculateGenotypePosteriors` calls it
/// on every record before the priors are applied, so the counts the posteriors read are the
/// recomputed ones rather than whatever the file carried.
pub fn calculate_chromosome_counts(variant: &mut Variant) {
    if variant.genotypes.is_empty() {
        return;
    }
    // How many chromosomes carry each allele, over the genotypes that are not filtered.
    let mut counts = vec![0i32; variant.alleles.len()];
    for genotype in &variant.genotypes {
        if !is_filtered(genotype) {
            for allele in genotype.alleles.iter().flatten() {
                counts[*allele] += 1;
            }
        }
    }
    let allele_number: i32 = counts.iter().sum();
    set_attribute(variant, "AN", &allele_number.to_string());

    if variant.alleles.len() < 2 {
        variant
            .attributes
            .retain(|(key, _)| key != "AC" && key != "AF");
        return;
    }
    let joined = |text: &dyn Fn(i32) -> String| -> String {
        let alternates: Vec<String> = counts[1..].iter().map(|count| text(*count)).collect();
        alternates.join(",")
    };
    set_attribute(variant, "AC", &joined(&|count| count.to_string()));
    // `(double) count / AN`, formatted by the writer rather than here, which is why 0.5 is `0.500`
    // and 0.0 is `0.00`.
    let frequencies = joined(&|count| {
        htsjdk_vcf::variant::format_vcf_double(if allele_number == 0 {
            0.0
        } else {
            f64::from(count) / f64::from(allele_number)
        })
    });
    set_attribute(variant, "AF", &frequencies);
}

/// `Genotype.isFiltered()`, which `PASS` and an absent field are not.
fn is_filtered(genotype: &Genotype) -> bool {
    genotype
        .attributes
        .iter()
        .any(|(key, value)| key == "FT" && value != "PASS" && value != ".")
}

fn attribute<'a>(variant: &'a Variant, key: &str) -> Option<&'a str> {
    let held = variant.attributes.iter().find(|(name, _)| name == key);
    held.map(|(_, value)| value.as_str())
}

fn set_attribute(variant: &mut Variant, key: &str, value: &str) {
    match variant.attributes.iter_mut().find(|(name, _)| name == key) {
        Some((_, held)) => *held = value.to_string(),
        None => variant
            .attributes
            .push((key.to_string(), value.to_string())),
    }
}

/// `VariantContext.Type`, as `determineType` decides it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VariantType {
    NoVariation,
    Snp,
    Mnp,
    Indel,
    Symbolic,
    Mixed,
}

/// `determineType`: one alternate decides alone, several must agree or the record is MIXED.
///
/// The spanning deletion is not symbolic here: `*` is one base against a one-base reference, so a
/// record whose only alternate is `*` is a SNP, and `--select-type-to-include SNP` keeps it.
pub fn variant_type(alleles: &[Allele]) -> VariantType {
    variant_type_of(alleles, false)
}

/// `vc.getType(ignoreNonRef)`: with it, `<NON_REF>` and `<*>` are skipped, and a record of only
/// those is NO_VARIATION.
pub fn variant_type_of(alleles: &[Allele], ignore_non_ref: bool) -> VariantType {
    if alleles.len() < 2 {
        return VariantType::NoVariation;
    }
    let reference = &alleles[0];
    let mut kind: Option<VariantType> = None;
    for alternate in &alleles[1..] {
        if ignore_non_ref && matches!(alternate.bases.as_slice(), b"<NON_REF>" | b"<*>") {
            continue;
        }
        let this = if alternate.is_symbolic() {
            VariantType::Symbolic
        } else if alternate.len() == reference.len() {
            if reference.len() == 1 {
                VariantType::Snp
            } else {
                VariantType::Mnp
            }
        } else {
            VariantType::Indel
        };
        match kind {
            None => kind = Some(this),
            Some(seen) if seen != this => return VariantType::Mixed,
            Some(_) => {}
        }
    }
    kind.unwrap_or(VariantType::NoVariation)
}

#[cfg(test)]
mod variant_type_tests {
    use super::*;

    #[test]
    fn non_ref_is_ignored_only_when_asked() {
        let alleles = |alts: &[&str]| -> Vec<Allele> {
            std::iter::once(Allele::new(b"A", true))
                .chain(alts.iter().map(|alt| Allele::new(alt.as_bytes(), false)))
                .collect()
        };
        assert_eq!(
            variant_type_of(&alleles(&["G", "<NON_REF>"]), false),
            VariantType::Mixed
        );
        assert_eq!(
            variant_type_of(&alleles(&["G", "<NON_REF>"]), true),
            VariantType::Snp
        );
        assert_eq!(
            variant_type_of(&alleles(&["<NON_REF>"]), true),
            VariantType::NoVariation
        );
    }
}

/// `getIndelLengths`, which is `null` for anything but an INDEL or a MIXED record.
fn indel_lengths(alleles: &[Allele]) -> Option<Vec<i32>> {
    match variant_type(alleles) {
        VariantType::Indel | VariantType::Mixed => Some(
            alleles[1..]
                .iter()
                .map(|alternate| alternate.len() as i32 - alleles[0].len() as i32)
                .collect(),
        ),
        _ => None,
    }
}

/// `--restrict-alleles-to`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlleleRestriction {
    All,
    Biallelic,
    Multiallelic,
}

/// The arguments that decide which records survive.
#[derive(Debug, Clone)]
pub struct FilterArguments {
    pub types_to_include: Vec<VariantType>,
    pub types_to_exclude: Vec<VariantType>,
    /// `--ignore-non-ref-in-types`: `vc.getType(true)`, blind to `<NON_REF>` and `<*>`.
    pub ignore_non_ref_in_types: bool,
    pub allele_restriction: AlleleRestriction,
    pub max_indel_size: i32,
    pub min_indel_size: i32,
    pub keep_ids: Vec<String>,
    pub exclude_ids: Vec<String>,
    pub exclude_filtered: bool,
    pub exclude_non_variants: bool,
    pub max_filtered_genotypes: i32,
    pub min_filtered_genotypes: i32,
    pub max_fraction_filtered_genotypes: f64,
    pub min_fraction_filtered_genotypes: f64,
    pub max_nocall_number: i32,
    pub max_nocall_fraction: f64,
    pub select_expressions: Vec<String>,
    pub select_genotype_expressions: Vec<String>,
    pub invert_select: bool,
    pub apply_jexl_filters_first: bool,
    /// The two lists compiled, at the first record that evaluates them: `None` for one that does
    /// not compile.
    pub compiled: std::cell::OnceCell<[Vec<Option<Expression>>; 2]>,
}

impl Default for FilterArguments {
    fn default() -> FilterArguments {
        FilterArguments {
            types_to_include: Vec::new(),
            types_to_exclude: Vec::new(),
            ignore_non_ref_in_types: false,
            allele_restriction: AlleleRestriction::All,
            max_indel_size: i32::MAX,
            min_indel_size: 0,
            keep_ids: Vec::new(),
            exclude_ids: Vec::new(),
            exclude_filtered: false,
            exclude_non_variants: false,
            max_filtered_genotypes: i32::MAX,
            min_filtered_genotypes: 0,
            max_fraction_filtered_genotypes: 1.0,
            min_fraction_filtered_genotypes: 0.0,
            max_nocall_number: i32::MAX,
            max_nocall_fraction: 1.0,
            select_expressions: Vec::new(),
            select_genotype_expressions: Vec::new(),
            invert_select: false,
            apply_jexl_filters_first: false,
            compiled: Default::default(),
        }
    }
}

impl FilterArguments {
    /// Whether a `--select` expression calls a method, which [`vc_method`] answers from the
    /// record's genotypes.
    pub fn calls_methods(&self) -> bool {
        let lacks =
            |text: &String| matches!(create_expression(text), Err(JexlError::Unsupported(_)));
        self.select_expressions.iter().any(lacks)
    }

    /// `considerFilteredGenotypes`: the gate runs only where an argument moved a default.
    fn consider_filtered_genotypes(&self) -> bool {
        self.max_filtered_genotypes != i32::MAX
            || self.min_filtered_genotypes != 0
            || self.max_fraction_filtered_genotypes != 1.0
            || self.min_fraction_filtered_genotypes != 0.0
    }

    fn consider_no_call_genotypes(&self) -> bool {
        self.max_nocall_number != i32::MAX || self.max_nocall_fraction != 1.0
    }
}

/// What an expression can refuse with, both of which reach the user.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SelectError {
    /// The expression compiled and then failed on a record, which a per-allele annotation does.
    Invalid { index: usize, genotype: bool },
    /// The expression did not compile, refused by the argument parser before any record was read.
    Unparseable {
        index: usize,
        text: String,
        genotype: bool,
    },
    /// The expression evaluated to something that is not a Boolean, which the reference CASTS
    /// rather than tests: `(Boolean) filter.evaluate(...)`. A `--select QUAL` is a Double there and
    /// the JVM's own `ClassCastException` reaches the handler, which prints its class and ends the
    /// run at three. Carries the class the value had, because the message names it twice.
    NotBoolean { class: &'static str },
}

impl SelectError {
    pub fn message(&self) -> String {
        match self {
            SelectError::Invalid { index, genotype } => format!(
                "Invalid JEXL expression detected for {}-{index}\nSee \
                 https://gatk.broadinstitute.org/hc/en-us/articles/360035891011-JEXL-filtering-expressions \
                 for documentation on using JEXL in GATK",
                if *genotype { "select-genotype" } else { "select" }
            ),
            // The reference's own string, missing the space after the argument name.
            SelectError::Unparseable {
                index,
                text,
                genotype,
            } => format!(
                "Argument {}select-{index}has a bad value. Invalid expression used ({text}). \
                 Please see the JEXL docs for correct syntax.",
                if *genotype { "genotype-" } else { "" }
            ),
            // The JVM's message for a failed cast, which names the class, the target, and the
            // module and loader both live in.
            SelectError::NotBoolean { class } => format!(
                "class {class} cannot be cast to class java.lang.Boolean ({class} and \
                 java.lang.Boolean are in module java.base of loader 'bootstrap')"
            ),
        }
    }

    pub fn java_class(&self) -> &'static str {
        match self {
            SelectError::Invalid { .. } => "org.broadinstitute.hellbender.exceptions.UserException",
            SelectError::Unparseable { .. } => "java.lang.IllegalArgumentException",
            SelectError::NotBoolean { .. } => "java.lang.ClassCastException",
        }
    }
}

/// The Java class a JEXL value has, which a failed cast to Boolean names.
///
/// The engine's literals are the reference's: a real is a Float unless it needs a Double, an
/// integer is an Integer unless it needs a Long, and a variable's value keeps whatever class the
/// context put in it. `QUAL` is a Double, which is the one this port has measured.
fn jexl_value_class(value: &JexlValue) -> &'static str {
    match value {
        JexlValue::Null => "null",
        JexlValue::Bool(_) => "java.lang.Boolean",
        JexlValue::Int(_) => "java.lang.Integer",
        JexlValue::Long(_) => "java.lang.Long",
        JexlValue::Float(_) => "java.lang.Float",
        JexlValue::Double(_) => "java.lang.Double",
        JexlValue::Str(_) => "java.lang.String",
    }
}

/// As much of a record as the filtering reads, beside the [`Record`] the subsetting works on.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FilterRecord {
    pub id: String,
    /// The FILTER column: empty for `.` or `PASS`, the names otherwise.
    pub filters: Vec<String>,
    /// The names an expression reads, TYPED as `VariantJEXLContext` hands them over: `POS` is an
    /// `Integer`, `QUAL` a `Double`, an INFO attribute the `String` htsjdk's codec decoded it to.
    /// A `Number=A` field decodes to a list, so its value here is `[2]` or `[1, 1]`, and nothing
    /// numeric compares against that: an expression over a per-allele annotation is a refusal
    /// rather than a false, which is what the golden holds.
    pub info: gatk_engine::jexl::Context,
    /// Per sample, the fields a genotype expression reads.
    pub genotype_fields: Vec<gatk_engine::jexl::Context>,
    /// Per sample, in the same order: its name and its extended attributes alone, which is what
    /// `vc.getGenotype(name).getExtendedAttribute(key)` reads.
    pub genotype_objects: Vec<(String, gatk_engine::jexl::Context)>,
    /// Whether an expression has read a genotype, which decodes the record's: they are then written
    /// rebuilt, where untouched ones are written as the file's own text.
    pub genotypes_read: std::cell::Cell<bool>,
}

/// The methods a `--select` expression may call on `vc`, as `VariantJEXLContext` hands JEXL the
/// VariantContext itself: `getGenotype(name)`, then `getGQ()`, `getDP()`, `isFiltered()`, a
/// predicate on the call's type or `getExtendedAttribute(key)` on it. A sample the record lacks is
/// a null Genotype, and a method on null is the strict engine's `JexlException`.
///
/// shortcut: only these methods are answered and any other is refused; extend this match when a
/// replay reaches another.
fn vc_method(
    record: &FilterRecord,
    root: &str,
    chain: &[(String, Vec<JexlValue>)],
) -> Result<JexlValue, JexlError> {
    {
        let unsupported = || {
            JexlError::Unsupported(format!(
                "method call {root}.{}(...)",
                chain
                    .iter()
                    .map(|(method, _)| method.as_str())
                    .collect::<Vec<_>>()
                    .join("(...).")
            ))
        };
        let [(get, arguments), (method, method_arguments)] = chain else {
            return Err(unsupported());
        };
        let (true, [JexlValue::Str(sample)]) =
            (root == "vc" && get == "getGenotype", arguments.as_slice())
        else {
            return Err(unsupported());
        };
        record.genotypes_read.set(true);
        let Some(index) = record
            .genotype_objects
            .iter()
            .position(|(name, _)| name == sample)
        else {
            return Err(JexlError::NullReceiver(format!(
                "{method} on a null Genotype"
            )));
        };
        let fields = &record.genotype_fields[index];
        let flag = |name: &str, on: &str| {
            Ok(JexlValue::Bool(
                fields.get(name) == Some(&JexlValue::Str(on.to_string())),
            ))
        };
        match (method.as_str(), method_arguments.as_slice()) {
            ("getGQ", []) => Ok(fields.get("GQ").cloned().unwrap_or(JexlValue::Int(-1))),
            ("getDP", []) => Ok(fields.get("DP").cloned().unwrap_or(JexlValue::Int(-1))),
            (
                "isHom" | "isHomRef" | "isHet" | "isHomVar" | "isCalled" | "isNoCall" | "isMixed"
                | "isAvailable",
                [],
            ) => flag(method, "1"),
            ("isFiltered", []) => flag("isPassFT", "0"),
            ("getExtendedAttribute", [JexlValue::Str(key)]) => Ok(record.genotype_objects[index]
                .1
                .get(key)
                .cloned()
                .unwrap_or(JexlValue::Null)),
            _ => Err(unsupported()),
        }
    }
}

/// `GenotypeJEXLContext.get` for one genotype, in its order: the fixed map, then
/// `getAnyAttribute`, then a name the genotype's filters contain. What none of them knows falls
/// through to the variant's context, which [`passes_jexl_filters`] lays underneath.
///
/// The fixed map is `"1"`/`"0"` text for every `is*` name, `GT` as `getGenotypeString()`, `FT` as
/// the filter text or `PASS`, and `GQ` as `getGQ()`, an `Integer` that is -1 when there is none.
/// `isFiltered()` is asked rather than `filters` read, because htsjdk-rs holds a genotype
/// `FT=PASS` as `Some("")` where htsjdk holds null. `getAnyAttribute` makes `DP` an `Integer` and
/// `AD`/`PL` lists, which an expression sees as their `toString`; the rest are the codec's text.
/// `g`, the Genotype object itself, is not here: its only use is a method call, which the engine
/// refuses.
pub fn genotype_jexl_context(
    genotype: &htsjdk_vcf::variant::Genotype,
) -> gatk_engine::jexl::Context {
    let flag = |value: bool| JexlValue::Str(if value { "1" } else { "0" }.to_string());
    let java_list = |values: &Vec<i32>| {
        let items: Vec<String> = values.iter().map(|value| value.to_string()).collect();
        JexlValue::Str(format!("[{}]", items.join(", ")))
    };
    let mut fields: gatk_engine::jexl::Context = genotype
        .extended
        .iter()
        .map(|(key, value)| {
            (
                key.clone(),
                JexlValue::Str(value.format().unwrap_or_default()),
            )
        })
        .collect();
    if let Some(dp) = genotype.dp {
        fields.insert("DP".to_string(), JexlValue::Int(dp));
    }
    if let Some(ad) = &genotype.ad {
        fields.insert("AD".to_string(), java_list(ad));
    }
    if let Some(pl) = &genotype.pl {
        fields.insert("PL".to_string(), java_list(pl));
    }
    let filtered = genotype.is_filtered();
    // `getFilters()`: `GenotypeBuilder.filters(List)` sorts two or more names before joining them,
    // where htsjdk-rs keeps the order the FT field was written in.
    let filters = genotype
        .filters
        .as_ref()
        .filter(|_| filtered)
        .map(|filters| {
            let mut names: Vec<&str> = filters.split(';').collect();
            names.sort_unstable();
            names.join(";")
        });
    let separator = if genotype.phased { "|" } else { "/" };
    let alleles: Vec<String> = genotype
        .alleles
        .iter()
        .map(|allele| allele.base_string())
        .collect();
    let fixed = [
        (
            "GT",
            JexlValue::Str(if alleles.is_empty() {
                "NA".to_string()
            } else {
                alleles.join(separator)
            }),
        ),
        ("isHom", flag(genotype.is_hom())),
        ("isHomRef", flag(genotype.is_hom_ref())),
        ("isHet", flag(genotype.is_het())),
        ("isHomVar", flag(genotype.is_hom_var())),
        ("isCalled", flag(genotype.is_called())),
        ("isNoCall", flag(genotype.is_no_call())),
        ("isMixed", flag(genotype.is_mixed())),
        ("isAvailable", flag(genotype.is_available())),
        ("isPassFT", flag(!filtered)),
        (
            "FT",
            JexlValue::Str(filters.clone().unwrap_or_else(|| "PASS".to_string())),
        ),
        ("GQ", JexlValue::Int(genotype.gq.unwrap_or(-1))),
    ];
    for (name, value) in fixed {
        fields.insert(name.to_string(), value);
    }
    // `getFilters().contains(name)`: String.contains, so every substring of the filter text is a
    // name that resolves to "1", and `LowQD` answers for `QD` before the INFO field can.
    // shortcut: every substring is a key, quadratic in the FT length; fine for filter names, and
    // a lookup hook in the engine is the upgrade if one ever runs long.
    if let Some(filters) = &filters {
        for start in 0..filters.len() {
            for end in start + 1..=filters.len() {
                if let Some(name) = filters.get(start..end) {
                    fields
                        .entry(name.to_string())
                        .or_insert_with(|| JexlValue::Str("1".to_string()));
                }
            }
        }
    }
    fields
}

/// `applyFirstRoundOfFiltering` plus the two genotype-count gates, which run before the subset.
///
/// Returns whether the record survives. It is [`passes_variant_filter`] then
/// [`keeps_after_tracks`], without the random, Mendelian and concordance gates that sit between.
pub fn keeps_before_subset(
    record: &Record,
    filter_record: &FilterRecord,
    arguments: &FilterArguments,
    selection: &SampleSelection,
) -> Result<bool, SelectError> {
    if !passes_variant_filter(record, filter_record, arguments) {
        return Ok(false);
    }
    keeps_after_tracks(record, filter_record, arguments, selection)
}

/// `makeVariantFilter` and `--exclude-filtered`: everything before the first random draw.
pub fn passes_variant_filter(
    record: &Record,
    filter_record: &FilterRecord,
    arguments: &FilterArguments,
) -> bool {
    if arguments.exclude_filtered && !filter_record.filters.is_empty() {
        return false;
    }

    // `makeVariantFilter` runs before `apply` and is the same decision, so it is here.
    //
    // An EMPTY set is no filter rather than no types: `if (!selectedTypes.isEmpty())` is what gates
    // the `VariantTypesVariantFilter`, so a command line naming the same type on both
    // `--select-type-to-include` and `--select-type-to-exclude` selects everything rather than
    // nothing. Measured on rows 12 and 17 of this tool's array, where the reference kept the record
    // the port had dropped.
    let selected_types = selected_types(arguments);
    if !selected_types.is_empty()
        && !selected_types.contains(&variant_type_of(
            &record.variant.alleles,
            arguments.ignore_non_ref_in_types,
        ))
    {
        return false;
    }
    // `VariantIDsVariantFilter` matches any one of the record's `;`-separated IDs.
    let any_id = |ids: &[String]| {
        filter_record
            .id
            .split(';')
            .any(|id| ids.iter().any(|k| k == id))
    };
    if !arguments.keep_ids.is_empty() && !any_id(&arguments.keep_ids) {
        return false;
    }
    !any_id(&arguments.exclude_ids)
}

/// `Genotype.getType()`, which `determineType` reads off the alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CallType {
    Unavailable,
    NoCall,
    Mixed,
    HomRef,
    Het,
    HomVar,
}

fn call_type(genotype: &Genotype) -> CallType {
    if genotype.alleles.is_empty() {
        return CallType::Unavailable;
    }
    let called: Vec<usize> = genotype.alleles.iter().flatten().copied().collect();
    match called.first() {
        None => CallType::NoCall,
        Some(_) if called.len() < genotype.alleles.len() => CallType::Mixed,
        Some(first) if called.iter().any(|allele| allele != first) => CallType::Het,
        Some(0) => CallType::HomRef,
        Some(_) => CallType::HomVar,
    }
}

/// `isCalled()`, which a MIXED genotype is.
fn is_called(genotype: &Genotype) -> bool {
    !matches!(
        call_type(genotype),
        CallType::NoCall | CallType::Unavailable
    )
}

/// One child the Mendelian gate judges: `(mother, father, child)` by ID, as `updateViolations`
/// is handed them. A parent the PED leaves out is `None`, whose genotype is never found.
pub type Family = (Option<String>, Option<String>, String);

/// `new MendelianViolation(threshold, false, true).countFamilyViolations(db, samples, vc) > 0`.
///
/// Complete trios only: a family with a member missing from the record, or one not called, is
/// skipped, and so is one with a GQ under a positive threshold (an absent GQ is `-1`). `None` is
/// the `IndexOutOfBoundsException` of a haploid child's `getAlleles().get(1)`.
pub fn has_mendelian_violation(record: &Record, families: &[Family], min_gq: f64) -> Option<bool> {
    let mut violations = families.iter().map(|(mother, father, child)| {
        let find = |id: Option<&str>| id.and_then(|id| genotype_of(record, id)).map(|(g, _)| g);
        let (Some(mom), Some(dad), Some(kid)) = (
            find(mother.as_deref()),
            find(father.as_deref()),
            find(Some(child)),
        ) else {
            return Some(false);
        };
        if !is_called(mom) || !is_called(dad) || !is_called(kid) {
            return Some(false);
        }
        if min_gq > 0.0
            && [mom, dad, kid]
                .iter()
                .any(|g| f64::from(g.gq.unwrap_or(-1)) < min_gq)
        {
            return Some(false);
        }
        // `isViolation(gMom, gDad, gChild)` with all three called, so only its last branch.
        if [mom, dad, kid]
            .iter()
            .all(|g| call_type(g) == CallType::HomRef)
        {
            return Some(false);
        }
        let (first, second) = (kid.alleles.first()?, kid.alleles.get(1)?);
        Some(
            !(mom.alleles.contains(first) && dad.alleles.contains(second)
                || mom.alleles.contains(second) && dad.alleles.contains(first)),
        )
    });
    // Every family is judged, so a child that throws does whatever the one before it answered.
    violations.try_fold(false, |found, one| Some(found | one?))
}

/// The rest of `applyFirstRoundOfFiltering` after the concordance tracks, and the two
/// genotype-count gates.
pub fn keeps_after_tracks(
    record: &Record,
    filter_record: &FilterRecord,
    arguments: &FilterArguments,
    selection: &SampleSelection,
) -> Result<bool, SelectError> {
    let biallelic = record.variant.alleles.len() == 2;
    match arguments.allele_restriction {
        AlleleRestriction::Biallelic if !biallelic => return Ok(false),
        AlleleRestriction::Multiallelic if biallelic => return Ok(false),
        _ => {}
    }

    // Both gates are about ABSOLUTE length and both reject the RECORD: one alternate out of range
    // takes the whole record with it.
    if let Some(lengths) = indel_lengths(&record.variant.alleles) {
        if lengths.iter().any(|length| {
            length.abs() > arguments.max_indel_size || length.abs() < arguments.min_indel_size
        }) {
            return Ok(false);
        }
    }

    if arguments.apply_jexl_filters_first && !passes_jexl_filters(filter_record, arguments)? {
        return Ok(false);
    }

    // The two counting gates, over the SELECTED samples.
    let kept = || {
        let calls = record.samples.iter().zip(&record.variant.genotypes);
        calls.filter(|(name, _)| selection.holds(name))
    };
    let sample_count = selection.samples.len();

    if arguments.consider_filtered_genotypes() {
        let filtered = kept().filter(|(_, genotype)| is_filtered(genotype)).count() as i32;
        // `numFilteredSamples / samples.size()` is INT OVER INT in the reference, assigned to a
        // double afterwards: the fraction is 0 unless every sample is filtered. Reproduced, since
        // a port that divided properly would keep different records.
        let fraction = if sample_count == 0 {
            0.0
        } else {
            f64::from(filtered / sample_count as i32)
        };
        if filtered > arguments.max_filtered_genotypes
            || filtered < arguments.min_filtered_genotypes
            || fraction > arguments.max_fraction_filtered_genotypes
            || fraction < arguments.min_fraction_filtered_genotypes
        {
            return Ok(false);
        }
    }

    if arguments.consider_no_call_genotypes() {
        let no_calls = kept()
            .filter(|(_, genotype)| {
                !genotype.alleles.is_empty() && genotype.alleles.iter().all(Option::is_none)
            })
            .count() as i32;
        // One line below the other in the reference, and this one casts.
        let fraction = if sample_count == 0 {
            0.0
        } else {
            f64::from(no_calls) / sample_count as f64
        };
        if no_calls > arguments.max_nocall_number || fraction > arguments.max_nocall_fraction {
            return Ok(false);
        }
    }

    Ok(true)
}

/// `--exclude-non-variants` and the JEXL expressions that did not run first, both of which see the
/// record as the subset left it.
pub fn keeps_after_subset(
    subset: &Record,
    filter_record: &FilterRecord,
    arguments: &FilterArguments,
) -> Result<bool, SelectError> {
    if arguments.exclude_non_variants {
        // `isPolymorphicInSamples`: some genotype calls an alternate. `isSpanningDeletionOnly`
        // takes the other half: a record whose only alternate is `*` is not a variant either.
        // `getCalledChrCount` skips a filtered genotype, so a record whose only carriers are
        // filtered is not polymorphic. The count is only asked when `hasGenotypes()`: a variant
        // with no genotypes at all, as in a sites-only file, is polymorphic.
        let genotypes = &subset.variant.genotypes;
        let polymorphic = subset.variant.alleles.len() > 1
            && (genotypes.is_empty()
                || genotypes
                    .iter()
                    .filter(|genotype| !is_filtered(genotype))
                    .any(|genotype| genotype.alleles.iter().flatten().any(|allele| *allele > 0)));
        let spanning_only =
            subset.variant.alleles.len() == 2 && subset.variant.alleles[1].is_span_del();
        if !polymorphic || spanning_only {
            return Ok(false);
        }
    }

    Ok(arguments.apply_jexl_filters_first || passes_jexl_filters(filter_record, arguments)?)
}

/// `initializeMatchExps` at `onTraversalStart`: every expression parses, or the run is refused
/// before a record is read, whether or not one would have reached it.
pub fn check_expressions(arguments: &FilterArguments) -> Result<(), SelectError> {
    let site = arguments.select_expressions.iter().enumerate();
    let genotype = arguments.select_genotype_expressions.iter().enumerate();
    for (genotype, (index, text)) in site.map(|e| (false, e)).chain(genotype.map(|e| (true, e))) {
        // What the port's JEXL lacks is said at the first record that needs it.
        if matches!(create_expression(text), Err(error) if !matches!(error, JexlError::Unsupported(_)))
        {
            return Err(SelectError::Unparseable {
                index,
                text: text.clone(),
                genotype,
            });
        }
    }
    Ok(())
}

/// `passesJexlFilters`: the expressions are OR-ed, and `--invert-select` inverts EACH of them
/// before the or, which is not the complement of the whole.
fn passes_jexl_filters(
    record: &FilterRecord,
    arguments: &FilterArguments,
) -> Result<bool, SelectError> {
    if arguments.select_expressions.is_empty() && arguments.select_genotype_expressions.is_empty() {
        return Ok(true);
    }
    let [select, select_genotype] = arguments.compiled.get_or_init(|| {
        let compile = |texts: &[String], create: fn(&str) -> Result<Expression, JexlError>| {
            texts.iter().map(|text| create(text).ok()).collect()
        };
        [
            compile(
                &arguments.select_expressions,
                create_expression_with_methods,
            ),
            compile(&arguments.select_genotype_expressions, create_expression),
        ]
    });
    let methods = |root: &str, chain: &[(String, Vec<JexlValue>)]| vc_method(record, root, chain);
    for (index, text) in arguments.select_expressions.iter().enumerate() {
        let expression = (select[index].as_ref()).ok_or_else(|| SelectError::Unparseable {
            index,
            text: text.clone(),
            genotype: false,
        })?;
        let matched = match expression.evaluate_with(&record.info, &methods) {
            Ok(JexlValue::Bool(value)) => value,
            // A method this port does not answer is the refusal it was when it did not parse.
            Err(JexlError::Unsupported(what)) if what.starts_with("method call") => {
                return Err(SelectError::Unparseable {
                    index,
                    text: text.clone(),
                    genotype: false,
                })
            }
            // `JEXLMap.evaluateExpression` catches `JexlException.Variable` and a null result and
            // answers with the default `TREAT_AS_MISMATCH`, so a name nothing resolves is a false,
            // which `--invert-select` then turns into a true like any other false.
            Ok(JexlValue::Null) | Err(JexlError::UndefinedVariable(_)) => false,
            // `(Boolean) filter.evaluate(...)`: a value of any other class is a failed CAST and not
            // a false. Measured on rows of this tool's array where `--select QUAL` reaches a Double.
            Ok(other) => {
                return Err(SelectError::NotBoolean {
                    class: jexl_value_class(&other),
                })
            }
            // A per-allele annotation reaches here: the comparison is not defined over a list, and
            // the reference turns the engine's complaint into a UserException naming the index.
            Err(_) => {
                return Err(SelectError::Invalid {
                    index,
                    genotype: false,
                })
            }
        };
        if matched != arguments.invert_select {
            return Ok(true);
        }
    }
    for (index, text) in arguments.select_genotype_expressions.iter().enumerate() {
        let expression =
            (select_genotype[index].as_ref()).ok_or_else(|| SelectError::Unparseable {
                index,
                text: text.clone(),
                genotype: true,
            })?;
        // Any genotype matching is enough, and the result joins the or above rather than an and.
        for fields in &record.genotype_fields {
            // `GenotypeJEXLContext extends VariantJEXLContext`: what the genotype does not know,
            // the variant's context answers.
            let mut context = record.info.clone();
            context.extend(
                fields
                    .iter()
                    .map(|(key, value)| (key.clone(), value.clone())),
            );
            let matched = match expression.evaluate(&context) {
                Ok(JexlValue::Bool(value)) => value,
                Ok(JexlValue::Null) | Err(JexlError::UndefinedVariable(_)) => false,
                Ok(other) => {
                    return Err(SelectError::NotBoolean {
                        class: jexl_value_class(&other),
                    })
                }
                Err(_) => {
                    return Err(SelectError::Invalid {
                        index,
                        genotype: true,
                    })
                }
            };
            if matched != arguments.invert_select {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// `createSampleTypeInclusionList`: every type when none is asked for, minus the exclusions, which
/// is why an exclusion beats an inclusion of the same type.
fn selected_types(arguments: &FilterArguments) -> Vec<VariantType> {
    let all = [
        VariantType::NoVariation,
        VariantType::Snp,
        VariantType::Mnp,
        VariantType::Indel,
        VariantType::Symbolic,
        VariantType::Mixed,
    ];
    let included: Vec<VariantType> = if arguments.types_to_include.is_empty() {
        all.to_vec()
    } else {
        arguments.types_to_include.clone()
    };
    included
        .into_iter()
        .filter(|kind| !arguments.types_to_exclude.contains(kind))
        .collect()
}

/// `--set-filtered-gt-to-nocall`, `--drop-info-annotation` and `--drop-genotype-annotation`.
#[derive(Debug, Clone, Default)]
pub struct OutputArguments {
    pub set_filtered_genotypes_to_no_call: bool,
    pub info_annotations_to_drop: Vec<String>,
    pub genotype_annotations_to_drop: Vec<String>,
}

/// `setFilteredGenotypeToNocall`, which replaces the call and keeps the filter that caused it.
///
/// The counts are recomputed **here** rather than left stale, and only when something was actually
/// replaced: `calculateChromosomeCounts` is called with `removeStaleValues`, so a whole-cohort run
/// that rewrites nothing else still rewrites this record's AC and AN, and adds the AF an input
/// without one never had.
pub fn set_filtered_genotypes_to_no_call(record: &mut Record) {
    let mut replaced = false;
    for genotype in &mut record.variant.genotypes {
        let called = !genotype.alleles.is_empty() && genotype.alleles.iter().any(Option::is_some);
        if called && is_filtered(genotype) {
            replaced = true;
            genotype.alleles = vec![None; genotype.alleles.len()];
        }
    }
    if replaced {
        calculate_chromosome_counts(&mut record.variant);
        // `removeStaleValues` is true here: a record no genotype of which is called any more loses
        // its counts rather than carrying AN=0.
        let uncalled = record
            .variant
            .attributes
            .iter()
            .any(|(key, value)| key == "AN" && value == "0");
        if uncalled {
            record
                .variant
                .attributes
                .retain(|(key, _)| key != "AN" && key != "AC" && key != "AF");
        }
    }
}

/// `dropAnnotations`, which is a no-op when nothing is named.
///
/// The genotype keys it can reach are the EXTENDED attributes alone: GT, GQ, DP, AD and PL live in
/// their own fields and survive whatever is asked for.
pub fn drop_annotations(record: &mut Record, arguments: &OutputArguments) {
    if arguments.info_annotations_to_drop.is_empty()
        && arguments.genotype_annotations_to_drop.is_empty()
    {
        return;
    }
    record
        .variant
        .attributes
        .retain(|(key, _)| !arguments.info_annotations_to_drop.contains(key));
    if arguments.genotype_annotations_to_drop.is_empty() {
        return;
    }
    for genotype in &mut record.variant.genotypes {
        genotype
            .attributes
            .retain(|(key, _)| !arguments.genotype_annotations_to_drop.contains(key));
    }
}

/// The writer's queue: records are held until the record being read is at or past them.
///
/// `apply` drains with `<=` against the current record's start, or entirely when the contig
/// changes, then adds the record it just finished. `onTraversalSuccess` drains the rest. The queue
/// exists because trimming moves a record RIGHT, so a file written in the order it was read would
/// not be sorted; it is the tool repairing an order it broke itself.
///
/// `T` is whatever the caller wants back beside the record. A tool that only measures the ORDER
/// passes `()`; a runner that has to write the file passes the record the file was decoded from,
/// because the queue reorders and nothing else can pair the two afterwards. The ordering itself
/// reads only the record, so the payload cannot change the answer.
#[derive(Debug, Default)]
pub struct PendingWriter<T = ()> {
    pending: Vec<(Record, T)>,
}

impl<T> PendingWriter<T> {
    pub fn new() -> PendingWriter<T> {
        PendingWriter {
            pending: Vec::new(),
        }
    }

    /// What is written before `record` is read, in order.
    pub fn drain_before(&mut self, contig: &str, start: i32) -> Vec<(Record, T)> {
        let mut written = Vec::new();
        // `PriorityQueue.peek` is the smallest start; ties keep insertion order here, which is the
        // order the reference's heap gives for equal keys of a two-element comparison.
        while let Some(head) = self.head() {
            let same_contig = self.pending[head].0.variant.contig == contig;
            if same_contig && self.pending[head].0.variant.start > start {
                break;
            }
            written.push(self.pending.remove(head));
        }
        written
    }

    /// The record joins the queue rather than the file.
    pub fn add(&mut self, record: Record, payload: T) {
        self.pending.push((record, payload));
    }

    /// `onTraversalSuccess`: whatever is left, in start order.
    pub fn drain(&mut self) -> Vec<(Record, T)> {
        let mut written = Vec::new();
        while let Some(head) = self.head() {
            written.push(self.pending.remove(head));
        }
        written
    }

    fn head(&self) -> Option<usize> {
        self.pending
            .iter()
            .enumerate()
            .min_by_key(|(index, (record, _))| (record.variant.start, *index))
            .map(|(index, _)| index)
    }
}

/// `--discordance` and `--concordance`, which need the other file's records at the same position.
#[derive(Debug, Clone, Default)]
pub struct ComparisonArguments {
    pub discordance_only: bool,
    pub concordance_only: bool,
    /// `--exclude-filtered`, which both comparisons read and neither is changed by. See
    /// [`have_same_genotypes`].
    pub exclude_filtered: bool,
}

/// `haveSameGenotypes`, which compares ALLELE SETS and refuses anything filtered.
///
/// Two things about it are worth stating, because both are surprising and both are measured:
///
///  * the comparison is `a1.containsAll(a2) && a2.containsAll(a1)`, so multiplicity is invisible:
///    `0/1` matches `1/0`, and `1/1` matches a haploid `1`;
///  * **a filtered genotype never matches anything, including another filtered genotype.** The
///    first clause is `g1.isCalled() && g2.isFiltered()`, and `isCalled()` is about alleles rather
///    than filters, so a genotype carrying an FT is still called. Two identically filtered
///    genotypes therefore take that clause and are declared different, which makes the third
///    clause, `g1.isFiltered() && g2.isFiltered() && excludeFiltered`, unreachable. It is written
///    out here anyway, in the reference's order, because a reader who deletes it will conclude the
///    behaviour is a bug in the port rather than in what it ports.
pub fn have_same_genotypes(
    left: Option<(&Genotype, &[Allele])>,
    right: Option<(&Genotype, &[Allele])>,
    exclude_filtered: bool,
) -> bool {
    let (Some((left, left_alleles)), Some((right, right_alleles))) = (left, right) else {
        return false;
    };
    let called = |genotype: &Genotype| {
        !genotype.alleles.is_empty() && genotype.alleles.iter().any(Option::is_some)
    };
    if (called(left) && is_filtered(right))
        || (called(right) && is_filtered(left))
        || (is_filtered(left) && is_filtered(right) && exclude_filtered)
    {
        return false;
    }
    let bases = |genotype: &Genotype, alleles: &[Allele]| -> Vec<Vec<u8>> {
        genotype
            .alleles
            .iter()
            .map(|allele| match allele {
                Some(index) => alleles[*index].bases.clone(),
                None => b".".to_vec(),
            })
            .collect()
    };
    let left_bases = bases(left, left_alleles);
    let right_bases = bases(right, right_alleles);
    left_bases.iter().all(|allele| right_bases.contains(allele))
        && right_bases.iter().all(|allele| left_bases.contains(allele))
}

/// `isDiscordant`: without a sample it is only "the other file has nothing here".
pub fn is_discordant(
    record: &Record,
    others: &[Record],
    selection: &SampleSelection,
    arguments: &ComparisonArguments,
) -> bool {
    if selection.no_samples_specified {
        return others.is_empty();
    }
    for (index, name) in record.samples.iter().enumerate() {
        if !selection.holds(name) {
            continue;
        }
        let genotype = &record.variant.genotypes[index];
        // `sampleHasVariant`, whose `isFiltered && !excludeFiltered` half is unreachable for the
        // same reason as above: a filtered genotype with alleles is still called.
        let hom_ref =
            !genotype.alleles.is_empty() && genotype.alleles.iter().all(|a| *a == Some(0));
        let called = !genotype.alleles.is_empty() && genotype.alleles.iter().any(Option::is_some);
        if hom_ref || !(called || (is_filtered(genotype) && !arguments.exclude_filtered)) {
            continue;
        }
        let found = others.iter().any(|other| {
            have_same_genotypes(
                Some((genotype, &record.variant.alleles)),
                genotype_of(other, name),
                arguments.exclude_filtered,
            )
        });
        if !found {
            return true;
        }
    }
    false
}

/// `isConcordant`: every selected sample must match somewhere, which is not the negation of
/// discordance.
pub fn is_concordant(
    record: &Record,
    others: &[Record],
    selection: &SampleSelection,
    arguments: &ComparisonArguments,
) -> bool {
    if others.is_empty() {
        return false;
    }
    if selection.no_samples_specified {
        return true;
    }
    for (index, name) in record.samples.iter().enumerate() {
        if !selection.holds(name) {
            continue;
        }
        let genotype = &record.variant.genotypes[index];
        let found = others.iter().any(|other| {
            have_same_genotypes(
                Some((genotype, &record.variant.alleles)),
                genotype_of(other, name),
                arguments.exclude_filtered,
            )
        });
        if !found {
            return false;
        }
    }
    true
}

fn genotype_of<'a>(record: &'a Record, sample: &str) -> Option<(&'a Genotype, &'a [Allele])> {
    record
        .samples
        .iter()
        .position(|name| name == sample)
        .map(|index| {
            (
                &record.variant.genotypes[index],
                &record.variant.alleles[..],
            )
        })
}
