//! `VariantFiltration`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.filters.VariantFiltration` (GATK 4.6.2.0).
//!
//! A variant transform whose whole job is the FILTER column: JEXL expressions at the site and at
//! the genotype, a clustered-SNP test that looks at neighbours, and a mask read from a second file.
//!
//! # An empty set is not nothing
//!
//! ```java
//! //Note that making this empty set effectively converts the VC to PASS, whereas an unfiltered VC has null filters
//! if ( filters.isEmpty() ) {
//!     if (!invalidatePreviousFilters) {
//!         builder.passFilters();
//!     } else {
//!         builder.unfiltered();
//!     }
//! ```
//!
//! The comment is the reference's own. One condition, two columns: `PASS` normally, and `.` under
//! `--invalidate-previous-filters`, which also wipes whatever filter the record arrived with.
//!
//! # The order in the file is the writer's
//!
//! The tool builds a `LinkedHashSet` seeded from the record's own filters, so insertion order is
//! deliberate; the vcf writer then **sorts**, so `OldFilter` plus `LowQD` is written
//! `LowQD;OldFilter`, and two expressions given as LowQD then LowDP are written `LowDP;LowQD`. This
//! port returns the set and leaves the ordering to whoever writes, which is where it belongs.
//!
//! # What is not ported here
//!
//! The context a JEXL expression sees is [`crate::variant_filtration::Context`], built from the
//! INFO attributes and the genotype's own fields, which is what the golden exercises. GATK's full
//! `VariantJEXLContext` also exposes derived predicates (`vc.isSNP`, `isHet`, and the rest); those
//! are a brick of their own and nothing here pretends to them.

use gatk_engine::jexl::{create_expression, Expression, JexlError};
use htsjdk_vcf::variant::{Genotype, VariantContext};

use crate::jexl_match::{self, Names, Refusal};
use crate::remove_nearby_indels::{variant_type, VariantType};

/// `FILTER_DELIMITER`, which is how an existing FT is split back into names.
pub const FILTER_DELIMITER: char = ';';
/// `CLUSTERED_SNP_FILTER_NAME`.
pub const CLUSTERED_SNP_FILTER_NAME: &str = "SnpCluster";

/// One named expression, which is `JexlVCMatchExp`.
pub struct MatchExp {
    pub name: String,
    pub expression: Expression,
}

impl MatchExp {
    pub fn new(name: &str, text: &str) -> Result<MatchExp, JexlError> {
        Ok(MatchExp {
            name: name.to_string(),
            expression: create_expression(text)?,
        })
    }
}

/// The arguments this port reads.
pub struct Arguments {
    pub cluster_size: i32,
    pub cluster_window: i32,
    pub mask_name: String,
    pub filter_records_not_in_mask: bool,
    pub invert_filter_expression: bool,
    pub invert_genotype_filter_expression: bool,
    pub missing_values_evaluate_as_failing: bool,
    pub invalidate_previous_filters: bool,
    pub set_filtered_genotypes_to_no_call: bool,
    pub mask_extension: i32,
}

impl Default for Arguments {
    fn default() -> Arguments {
        Arguments {
            cluster_size: 3,
            cluster_window: 0,
            mask_name: "Mask".to_string(),
            filter_records_not_in_mask: false,
            invert_filter_expression: false,
            invert_genotype_filter_expression: false,
            missing_values_evaluate_as_failing: false,
            invalidate_previous_filters: false,
            set_filtered_genotypes_to_no_call: false,
            mask_extension: 0,
        }
    }
}

/// What one record becomes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Filtered {
    /// `None` writes `.`, an empty list writes `PASS`, and the rest are the names, unsorted: the
    /// writer sorts them.
    pub filters: Option<Vec<String>>,
    /// One list per sample, empty where that sample is unfiltered. The FT column exists in the file
    /// only when at least one of these is non-empty.
    pub genotype_filters: Vec<Vec<String>>,
    /// Whether each call is replaced by a no-call, which `--set-filtered-genotype-to-no-call` does.
    pub no_called: Vec<bool>,
}

/// Records that are the whole input, each with its neighbours among them.
pub fn filter_records(
    records: &[VariantContext],
    site_expressions: &[MatchExp],
    genotype_expressions: &[MatchExp],
    mask: &Mask,
    arguments: &Arguments,
) -> Result<Vec<Filtered>, Refusal> {
    let clusters = Clusters::new(records, arguments);
    let (site, genotype) = (site_expressions, genotype_expressions);
    filter_among(records, &clusters, site, genotype, mask, arguments)
}

/// The filters of `records`, whose neighbours `clusters` holds.
pub fn filter_among(
    records: &[VariantContext],
    clusters: &Clusters,
    site_expressions: &[MatchExp],
    genotype_expressions: &[MatchExp],
    mask: &Mask,
    arguments: &Arguments,
) -> Result<Vec<Filtered>, Refusal> {
    records
        .iter()
        .map(|record| {
            filter_one(
                record,
                clusters,
                site_expressions,
                genotype_expressions,
                mask,
                arguments,
            )
        })
        .collect()
}

/// Where the mask's features are: by contig, the starts in order, each with the furthest stop of the
/// features up to it.
#[derive(Default)]
pub struct Mask(std::collections::HashMap<String, Vec<(i32, i32)>>);

impl FromIterator<(String, i32, i32)> for Mask {
    fn from_iter<I: IntoIterator<Item = (String, i32, i32)>>(features: I) -> Self {
        let mut contigs: std::collections::HashMap<String, Vec<(i32, i32)>> = Default::default();
        for (contig, start, stop) in features {
            // `FeatureCache` keeps a feature that starts where the query does, whatever its stop:
            // a BED line of no length stops a base before it starts.
            let span = (start, stop.max(start));
            contigs.entry(contig).or_default().push(span);
        }
        for spans in contigs.values_mut() {
            spans.sort_unstable();
            let mut furthest = i32::MIN;
            for (_, stop) in spans {
                furthest = furthest.max(*stop);
                *stop = furthest;
            }
        }
        Mask(contigs)
    }
}

impl Mask {
    /// Whether a feature overlaps `record` extended by `extension` both ways.
    fn overlaps(&self, record: &VariantContext, extension: i32) -> bool {
        let from = (record.start as i32).saturating_sub(extension);
        let to = (record.stop as i32).saturating_add(extension);
        self.0.get(&record.contig).is_some_and(|spans| {
            let reached = spans.partition_point(|(start, _)| *start <= to);
            reached > 0 && from <= spans[reached - 1].1
        })
    }
}

/// The SNPs of every contig by start, so the cluster test of one SNP reads only those around it:
/// the start, the stop, and the furthest stop of the SNPs up to it.
#[derive(Default)]
pub struct Clusters(std::collections::HashMap<String, Vec<(i64, i64, i64)>>);

impl Clusters {
    /// `records` is the whole input: GATK asks the file for a SNP's neighbours, so `-L` hides none.
    /// Empty when the window is closed, which is when no record is ever tested.
    pub fn new(records: &[VariantContext], arguments: &Arguments) -> Self {
        let mut clusters = Clusters::default();
        clusters.add(records, arguments);
        clusters
    }

    /// The SNPs of `records` beside those held, for a file read a part at a time.
    pub fn add(&mut self, records: &[VariantContext], arguments: &Arguments) {
        if arguments.cluster_window < 1 {
            return;
        }
        for vc in records.iter().filter(|vc| is_snp(vc)) {
            let snps = self.0.entry(vc.contig.clone()).or_default();
            snps.push((vc.start, vc.stop, vc.stop));
        }
        for snps in self.0.values_mut() {
            snps.sort_unstable();
            let mut furthest = i64::MIN;
            for snp in snps {
                furthest = furthest.max(snp.1);
                snp.2 = furthest;
            }
        }
    }

    /// How many of `read`, in the file's order, have all their neighbours among them: a record that
    /// starts further than the window after a SNP is needed for that, unless `read` is the `last`.
    pub fn settled(read: &[VariantContext], last: bool, arguments: &Arguments) -> usize {
        let window = i64::from(arguments.cluster_window);
        let Some(end) = read.last().filter(|_| !last && window >= 1) else {
            return read.len();
        };
        let waits = |vc: &VariantContext| vc.contig == end.contig && vc.stop + window >= end.start;
        (read.iter().position(|vc| is_snp(vc) && waits(vc))).unwrap_or(read.len() - 1)
    }

    /// Lets go of the SNPs that no record from the first of `left` on is near.
    pub fn leave(&mut self, left: &[VariantContext], arguments: &Arguments) {
        let low = |vc: &VariantContext| vc.start - i64::from(arguments.cluster_window);
        let first = left.first();
        self.0.retain(|contig, snps| match first {
            Some(first) if first.contig == *contig => {
                snps.retain(|&(_, stop, _)| stop >= low(first));
                true
            }
            _ => left.iter().any(|vc| vc.contig == *contig),
        });
    }

    /// `areClusteredSNPs`: only SNPs count, as candidate and as neighbour.
    ///
    /// The run of `clusterSize` neighbours has to start at or before the record and nothing more:
    /// it may end before it too, so the SNP after a cluster is filtered as long as the cluster is
    /// in its window. The run spans less than the window, not as much.
    fn hold(&self, vc: &VariantContext, arguments: &Arguments) -> bool {
        let Some(snps) = self.0.get(&vc.contig).filter(|_| is_snp(vc)) else {
            return false;
        };
        let window = i64::from(arguments.cluster_window);
        let (low, high) = (vc.start - window, vc.stop + window);
        let first = snps.partition_point(|&(_, _, furthest)| furthest < low);
        let vicinity: Vec<i64> = snps[first..]
            .iter()
            .take_while(|&&(start, _, _)| start <= high)
            .filter(|&&(_, stop, _)| stop >= low)
            .map(|&(start, _, _)| start)
            .collect();
        let size = arguments.cluster_size as usize;
        vicinity
            .windows(size)
            .any(|run| run[0] <= vc.start && run[size - 1] - run[0] < window)
    }
}

fn is_snp(record: &VariantContext) -> bool {
    variant_type(record) == VariantType::Snp
}

/// One record's filters, or those of an allele-specific split of it, its neighbours in `clusters`.
pub fn filter_one(
    record: &VariantContext,
    clusters: &Clusters,
    site_expressions: &[MatchExp],
    genotype_expressions: &[MatchExp],
    mask: &Mask,
    arguments: &Arguments,
) -> Result<Filtered, Refusal> {
    // `invalidatePreviousFilters` empties the record BEFORE anything is added, so a filter it
    // arrived with is gone whatever happens next.
    let mut filters: Vec<String> = if arguments.invalidate_previous_filters {
        Vec::new()
    } else {
        record.filters.clone().unwrap_or_default()
    };

    // The mask is only added when it is not already there, which is what `isMaskFilterPresent`
    // guards.
    if !filters.contains(&arguments.mask_name) {
        let overlaps = mask.overlaps(record, arguments.mask_extension);
        if overlaps != arguments.filter_records_not_in_mask {
            filters.push(arguments.mask_name.clone());
        }
    }

    if clusters.hold(record, arguments) {
        filters.push(CLUSTERED_SNP_FILTER_NAME.to_string());
    }

    // `VariantContextUtils.engine.setSilent(true)`: an expression the engine fails on is a null, and
    // a null is what `--missing-values-evaluate-as-failing` says.
    let matches = |expression: &MatchExp, names: &Names, invert: bool| {
        let missing = arguments.missing_values_evaluate_as_failing;
        jexl_match::matches(&expression.expression, names, missing, true)
            .map(|matched| matched != invert)
    };
    let names = Names::new(record, None);
    for expression in site_expressions {
        if matches(expression, &names, arguments.invert_filter_expression)? {
            push_once(&mut filters, &expression.name);
        }
    }

    // Looked at for these alone: they are otherwise written as the file had them.
    let genotypes: &[Genotype] =
        if genotype_expressions.is_empty() && !arguments.set_filtered_genotypes_to_no_call {
            &[]
        } else {
            &record.genotypes
        };
    let mut genotype_filters = Vec::with_capacity(genotypes.len());
    let mut no_called = Vec::with_capacity(genotypes.len());
    // `setFilteredGenotypeToNocall`: a genotype that is not called is kept as it is, and a called
    // one's filters are a LIST, its FT split and every matching expression's name appended, so a
    // name it already carried is there twice.
    for genotype in genotypes {
        // `getFilters().split(";")`, asked only of a genotype `isFiltered()` says is one.
        let filters = genotype.filters.as_ref().filter(|_| genotype.is_filtered());
        let mut names: Vec<String> = filters
            .map(|text| text.split(';').map(str::to_string).collect())
            .unwrap_or_default();
        let called = genotype.is_called();
        if called {
            let context = Names::new(record, Some(genotype));
            for expression in genotype_expressions {
                if matches(
                    expression,
                    &context,
                    arguments.invert_genotype_filter_expression,
                )? {
                    names.push(expression.name.clone());
                }
            }
        }
        no_called.push(arguments.set_filtered_genotypes_to_no_call && called && !names.is_empty());
        genotype_filters.push(names);
    }

    Ok(Filtered {
        filters: if filters.is_empty() {
            if arguments.invalidate_previous_filters {
                None
            } else {
                Some(Vec::new())
            }
        } else {
            Some(filters)
        },
        genotype_filters,
        no_called,
    })
}

/// `AlleleFilterUtils.addAlleleAndSiteFilters`: each alternate's new filters merged into its
/// `AS_FilterStatus` entry, and the filters every alternate shares added to the site.
///
/// Returns the new `AS_FilterStatus` and FILTER column, or `None` where the reference hands the
/// record back untouched: no alternate, or an existing status of another length.
pub fn add_allele_and_site_filters(
    status: Option<&str>,
    filters: Option<Vec<String>>,
    new_allele_filters: &[Vec<String>],
    invalidate_previous_filters: bool,
) -> Option<(String, Option<Vec<String>>)> {
    use crate::numt_filter::{decode_as_filters, encode_as_filters, SITE_LEVEL_FILTERS};
    let first = new_allele_filters.first()?;
    let mut current = decode_as_filters(status);
    if !current.is_empty() && current.len() != new_allele_filters.len() {
        return None;
    }
    if current.is_empty() || invalidate_previous_filters {
        current = vec![vec![SITE_LEVEL_FILTERS.to_string()]; new_allele_filters.len()];
    }
    // `addAlleleFilters`: SITE is replaced, anything else is a `LinkedHashSet` union.
    let updated: Vec<Vec<String>> = current
        .iter()
        .zip(new_allele_filters)
        .map(|(current, new)| {
            if new.is_empty() {
                current.clone()
            } else if current.is_empty() || (current.len() == 1 && current[0] == SITE_LEVEL_FILTERS)
            {
                new.clone()
            } else {
                let mut union = current.clone();
                for name in new {
                    push_once(&mut union, name);
                }
                union
            }
        })
        .collect();
    let mut site = if invalidate_previous_filters {
        Vec::new()
    } else {
        filters.unwrap_or_default()
    };
    // `siteFiltersToAdd` is a `HashSet`.
    let shared = gatk_engine::java_hash::hash_set_order(first).unwrap_or_else(|_| first.clone());
    for name in &shared {
        if new_allele_filters[1..]
            .iter()
            .all(|other| other.contains(name))
        {
            push_once(&mut site, name);
        }
    }
    // `unfiltered()` writes `.`, `passFilters()` writes `PASS`.
    let filters = match (site.is_empty(), invalidate_previous_filters) {
        (true, true) => None,
        (true, false) => Some(Vec::new()),
        (false, _) => Some(site),
    };
    Some((encode_as_filters(&updated), filters))
}

/// A `LinkedHashSet` keeps the first insertion and ignores the rest.
fn push_once(names: &mut Vec<String>, name: &str) {
    if !names.iter().any(|seen| seen == name) {
        names.push(name.to_string());
    }
}

/// How the writer renders a filter set: sorted, or `PASS`, or `.`.
pub fn rendered_filters(filtered: &Filtered) -> String {
    match &filtered.filters {
        None => ".".to_string(),
        Some(names) if names.is_empty() => "PASS".to_string(),
        Some(names) => {
            let mut sorted = names.clone();
            sorted.sort();
            sorted.join(";")
        }
    }
}

/// The FT of one sample, which is `PASS` when the record has an FT column at all and this sample is
/// unfiltered, and absent when no sample of the record was filtered.
pub fn rendered_genotype_filter(filtered: &Filtered, sample: usize) -> Option<String> {
    if filtered
        .genotype_filters
        .iter()
        .all(|names| names.is_empty())
    {
        return None;
    }
    let names = &filtered.genotype_filters[sample];
    if names.is_empty() {
        return Some("PASS".to_string());
    }
    let mut sorted = names.clone();
    sorted.sort();
    Some(sorted.join(";"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_vcf::allele::Allele;
    use htsjdk_vcf::variant::Value;

    fn names(list: &[&str]) -> Vec<String> {
        list.iter().map(|name| name.to_string()).collect()
    }

    #[test]
    fn allele_filters_merge_into_the_status_and_the_shared_ones_reach_the_site() {
        // testMaskWithFilters[0]: the mask joins the allele's filters and the site's.
        let (status, filters) = add_allele_and_site_filters(
            Some("weak_evidence,low_allele_frac,possible_numt"),
            Some(names(&[
                "low_allele_frac",
                "possible_numt",
                "weak_evidence",
            ])),
            &[names(&["blacklisted_site"])],
            false,
        )
        .expect("one alternate, one status entry");
        assert_eq!(
            status,
            "weak_evidence,low_allele_frac,possible_numt,blacklisted_site"
        );
        assert_eq!(filters.expect("filtered").len(), 4);
        // testMaskWithFilters[1]: invalidated, nothing new, so SITE and an unfiltered record.
        assert_eq!(
            add_allele_and_site_filters(Some("weak_evidence"), None, &[vec![]], true),
            Some(("SITE".to_string(), None))
        );
        // Two alternates: only the filter both carry reaches FILTER; an unfiltered record passes.
        assert_eq!(
            add_allele_and_site_filters(None, None, &[names(&["a", "b"]), names(&["b"])], false),
            Some(("a,b|b".to_string(), Some(names(&["b"]))))
        );
        // A status of another length leaves the record as it was.
        assert_eq!(
            add_allele_and_site_filters(Some("SITE|SITE"), None, &[names(&["a"])], false),
            None
        );
    }

    fn alleles(is_snp: bool) -> Vec<Allele> {
        let allele = |text, reference| Allele::from_str(text, reference).expect("an allele");
        vec![
            allele("A", true),
            allele(if is_snp { "C" } else { "AT" }, false),
        ]
    }

    fn record(
        start: i32,
        is_snp: bool,
        info: &[(&str, &str)],
        filters: Option<&[&str]>,
    ) -> VariantContext {
        let mut record = VariantContext::new("chr1", i64::from(start), alleles(is_snp));
        record.filters = filters.map(|names| names.iter().map(|n| n.to_string()).collect());
        record.attributes = (info.iter())
            .map(|(key, value)| (key.to_string(), Value::Str(value.to_string())))
            .collect();
        record
    }

    #[test]
    fn an_empty_set_is_pass_or_a_dot() {
        let records = vec![record(100, true, &[("QD", "20.0")], None)];
        let expressions = vec![MatchExp::new("Never", "QD > 1000.0").expect("parses")];

        let kept = filter_records(
            &records,
            &expressions,
            &[],
            &Mask::default(),
            &Arguments::default(),
        )
        .expect("answers");
        assert_eq!(rendered_filters(&kept[0]), "PASS");

        let invalidated = filter_records(
            &records,
            &expressions,
            &[],
            &Mask::default(),
            &Arguments {
                invalidate_previous_filters: true,
                ..Arguments::default()
            },
        )
        .expect("answers");
        assert_eq!(rendered_filters(&invalidated[0]), ".");
    }

    #[test]
    fn a_genotype_without_gq_reads_it_as_minus_one_not_missing() {
        let mut records = vec![record(100, true, &[], None)];
        let called = vec![Genotype::new("S", alleles(true))];
        records[0].genotypes = called.into();
        let expressions = vec![MatchExp::new("LowGQ", "GQ>10.0").expect("parses")];
        let kept = filter_records(
            &records,
            &[],
            &expressions,
            &Mask::default(),
            &Arguments {
                missing_values_evaluate_as_failing: true,
                ..Arguments::default()
            },
        )
        .expect("answers");
        assert!(kept[0].genotype_filters[0].is_empty());
    }

    #[test]
    fn the_writer_sorts_what_the_tool_ordered() {
        let records = vec![record(100, true, &[("QD", "1.0")], Some(&["OldFilter"]))];
        let expressions = vec![MatchExp::new("LowQD", "QD < 2.0").expect("parses")];
        let kept = filter_records(
            &records,
            &expressions,
            &[],
            &Mask::default(),
            &Arguments::default(),
        )
        .expect("answers");
        // Insertion order is OldFilter then LowQD; the file says otherwise.
        assert_eq!(
            kept[0].filters,
            Some(vec!["OldFilter".to_string(), "LowQD".to_string()])
        );
        assert_eq!(rendered_filters(&kept[0]), "LowQD;OldFilter");
    }

    /// GATK masks the record at 101 with the BED line `1 100 100`.
    #[test]
    fn a_feature_of_no_length_masks_the_base_it_starts_at() {
        let contig = record(1, true, &[], None).contig;
        let mask: Mask = [(contig, 101, 100)].into_iter().collect();
        let masked = [100, 101, 102].map(|at| mask.overlaps(&record(at, true, &[], None), 0));
        assert_eq!(masked, [false, true, false]);
    }

    /// The scan the index replaced: every record, for every SNP.
    #[test]
    fn the_mask_answers_as_a_scan_of_its_features_does() {
        let features = [(5, 40), (10, 12), (11, 11), (60, 61), (60, 80), (90, 95)];
        let mask: Mask = features
            .iter()
            .map(|(start, stop)| (record(1, true, &[], None).contig, *start, *stop))
            .collect();
        for extension in [0, 3] {
            for (start, length) in (1..110).flat_map(|start| [(start, 0), (start, 7)]) {
                let mut record = record(start, true, &[], None);
                record.stop = i64::from(start + length);
                let scanned = features.iter().any(|(from, to)| {
                    record.start as i32 <= to + extension && from - extension <= record.stop as i32
                });
                assert_eq!(
                    mask.overlaps(&record, extension),
                    scanned,
                    "{start} {length}"
                );
                let elsewhere = VariantContext {
                    contig: "2".to_string(),
                    ..record
                };
                assert!(!mask.overlaps(&elsewhere, extension));
            }
        }
    }

    /// `areClusteredSNPs` as GATK writes it, over every record for every SNP.
    fn clustered_by_scan(
        records: &[VariantContext],
        current: &VariantContext,
        arguments: &Arguments,
    ) -> bool {
        let window = i64::from(arguments.cluster_window);
        if window < 1 || !is_snp(current) {
            return false;
        }
        let mut starts: Vec<i64> = records
            .iter()
            .filter(|other| {
                is_snp(other)
                    && other.contig == current.contig
                    && other.stop >= current.start - window
                    && other.start <= current.stop + window
            })
            .map(|other| other.start)
            .collect();
        starts.sort_unstable();
        let n = arguments.cluster_size as usize - 1;
        let mut first = 0;
        while first + n < starts.len() && starts[first] <= current.start {
            if starts[first + n] - starts[first] < window {
                return true;
            }
            first += 1;
        }
        false
    }

    #[test]
    fn the_cluster_index_answers_as_the_scan_did() {
        // Three contigs, unsorted, with repeated starts, indels, SNPs whose END is further, and
        // runs that sit exactly on the window's edges and exactly at the cluster size.
        let mut state: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = |bound: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % bound
        };
        let mut records = Vec::new();
        for _ in 0..600 {
            let mut one = record(1 + next(400) as i32, next(4) != 0, &[], None);
            one.contig = ["chr1", "chr2", "chrX"][next(3) as usize].to_string();
            one.stop += if next(20) == 0 { 60 } else { 0 };
            records.push(one);
        }
        records.extend(
            [1000, 1010, 1020, 2000, 2010, 2011].map(|start| record(start, true, &[], None)),
        );
        for window in [1, 5, 10, 30] {
            for size in [1, 2, 3, 4] {
                let arguments = Arguments {
                    cluster_size: size,
                    cluster_window: window,
                    ..Arguments::default()
                };
                let clusters = Clusters::new(&records, &arguments);
                // Read a part at a time, sorted as an indexed file is, each record answers the same.
                let mut sorted = records.clone();
                sorted.sort_by(|a, b| (&a.contig, a.start).cmp(&(&b.contig, b.start)));
                let (mut held, mut read, mut answered) = (Clusters::default(), Vec::new(), 0);
                for part in sorted.chunks(7).chain([&[][..]]) {
                    held.add(part, &arguments);
                    read.extend_from_slice(part);
                    let settled = Clusters::settled(&read, part.is_empty(), &arguments);
                    for one in read.drain(..settled) {
                        assert_eq!(held.hold(&one, &arguments), clusters.hold(&one, &arguments));
                        answered += 1;
                    }
                    held.leave(&read, &arguments);
                }
                assert_eq!(answered, records.len());
                for (index, one) in records.iter().enumerate() {
                    // The record, and an allele-specific split of it that is no SNP or a SNP.
                    let mut split = record(one.start as i32, !is_snp(one), &[], None);
                    split.contig.clone_from(&one.contig);
                    for one in [one, &split] {
                        assert_eq!(
                            clusters.hold(one, &arguments),
                            clustered_by_scan(&records, one, &arguments),
                            "window {window}, size {size}, record {index}"
                        );
                    }
                }
            }
        }
    }

    /// Measured on GATK 4.7.0.0 with these positions: a run as long as the window is no cluster, an
    /// indel is never in one, and the SNP a window after two at one position is filtered with them.
    #[test]
    fn the_cluster_test_ignores_indels_and_a_narrow_window() {
        let records: Vec<VariantContext> = [500, 500, 520, 600, 605, 610, 700, 704, 709]
            .iter()
            .map(|&start| record(start, start != 704, &[], None))
            .collect();
        for (cluster_size, cluster_window, clustered) in [
            (2, 9, vec![500, 500, 600, 605, 610]),
            (2, 10, vec![500, 500, 600, 605, 610, 700, 709]),
            (2, 20, vec![500, 500, 520, 600, 605, 610, 700, 709]),
            (3, 10, vec![]),
            (3, 11, vec![600, 605, 610]),
        ] {
            let arguments = Arguments {
                cluster_size,
                cluster_window,
                ..Arguments::default()
            };
            let kept = filter_records(&records, &[], &[], &Mask::default(), &arguments);
            let filters: Vec<String> = (kept.expect("answers").iter())
                .map(rendered_filters)
                .collect();
            let found: Vec<i64> = (records.iter().zip(&filters))
                .filter(|(_, filters)| *filters == "SnpCluster")
                .map(|(one, _)| one.start)
                .collect();
            assert_eq!(found, clustered, "{cluster_size} in {cluster_window}");
        }
    }
}
