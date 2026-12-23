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

use gatk_engine::jexl::{create_expression, Expression, JexlError, Value};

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

/// The attributes an expression reads: the INFO fields, and a genotype's own fields when one is
/// given.
///
/// Typed, for the reason [`gatk_engine::jexl::Context`] gives: the reference's context hands JEXL
/// the object and not its text, and the arithmetic reads the class.
pub type Context = gatk_engine::jexl::Context;

/// As much of a record as the filtering reads.
///
/// `Eq` is gone with the typed context: a JEXL value can be a `Double`, and a double is not
/// totally ordered.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub contig: String,
    pub start: i32,
    pub stop: i32,
    /// True where every alternate is one base against a one-base reference.
    pub is_snp: bool,
    /// The FILTER column as it arrived: `None` for `.`, empty for `PASS`.
    pub filters: Option<Vec<String>>,
    pub info: Context,
    pub genotypes: Vec<GenotypeFields>,
}

/// One sample's fields, as far as a genotype expression reads them.
#[derive(Debug, Clone, PartialEq)]
pub struct GenotypeFields {
    /// `GenotypeJEXLContext`'s names for this genotype, laid over the record's context.
    pub fields: Context,
    /// `isCalled`: `setFilteredGenotypeToNocall` evaluates no expression on any other genotype
    /// and passes it through as it arrived.
    pub called: bool,
    /// The FT the genotype arrived with, already split.
    pub filters: Vec<String>,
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

/// The whole traversal, which the cluster test makes non-local: a record's filters depend on its
/// neighbours.
pub fn filter_records(
    records: &[Record],
    site_expressions: &[MatchExp],
    genotype_expressions: &[MatchExp],
    mask: &Mask,
    arguments: &Arguments,
) -> Vec<Filtered> {
    let clusters = ClusterIndex::new(records, arguments);
    records
        .iter()
        .enumerate()
        .map(|(index, _record)| {
            filter_one(
                records,
                &clusters,
                index,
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
            contigs.entry(contig).or_default().push((start, stop));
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
    fn overlaps(&self, record: &Record, extension: i32) -> bool {
        let from = record.start.saturating_sub(extension);
        let to = record.stop.saturating_add(extension);
        self.0.get(&record.contig).is_some_and(|spans| {
            let reached = spans.partition_point(|(start, _)| *start <= to);
            reached > 0 && from <= spans[reached - 1].1
        })
    }
}

/// The SNP starts of every contig, sorted, so the cluster test of one SNP reads only its window.
pub struct ClusterIndex {
    starts: std::collections::HashMap<String, Vec<i32>>,
    /// The start each record was indexed under, `None` where it is not a SNP.
    indexed: Vec<Option<i32>>,
}

impl ClusterIndex {
    /// Empty when the window is closed, which is when no record is ever tested.
    pub fn new(records: &[Record], arguments: &Arguments) -> Self {
        let mut starts: std::collections::HashMap<String, Vec<i32>> = Default::default();
        let mut indexed = Vec::new();
        if arguments.cluster_window >= 1 {
            indexed = records
                .iter()
                .map(|record| {
                    record.is_snp.then(|| {
                        starts
                            .entry(record.contig.clone())
                            .or_default()
                            .push(record.start);
                        record.start
                    })
                })
                .collect();
            starts.values_mut().for_each(|list| list.sort_unstable());
        }
        ClusterIndex { starts, indexed }
    }
}

/// One record's filters, against its neighbours in `records`. `clusters` is built from `records`,
/// whose `index`-th entry alone may since have been replaced by another on the same contig (an
/// allele-specific split).
pub fn filter_one(
    records: &[Record],
    clusters: &ClusterIndex,
    index: usize,
    site_expressions: &[MatchExp],
    genotype_expressions: &[MatchExp],
    mask: &Mask,
    arguments: &Arguments,
) -> Filtered {
    let record = &records[index];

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

    if are_clustered_snps(records, clusters, index, arguments) {
        filters.push(CLUSTERED_SNP_FILTER_NAME.to_string());
    }

    for expression in site_expressions {
        if matches(
            &record.info,
            expression,
            arguments.invert_filter_expression,
            arguments.missing_values_evaluate_as_failing,
        ) {
            push_once(&mut filters, &expression.name);
        }
    }

    let mut genotype_filters = Vec::with_capacity(record.genotypes.len());
    let mut no_called = Vec::with_capacity(record.genotypes.len());
    // `setFilteredGenotypeToNocall`: a genotype that is not called is kept as it is, and a called
    // one's filters are a LIST, its FT split and every matching expression's name appended, so a
    // name it already carried is there twice.
    for genotype in &record.genotypes {
        let mut names = genotype.filters.clone();
        let expressions = if genotype.called {
            genotype_expressions
        } else {
            &[]
        };
        for expression in expressions {
            let mut context = record.info.clone();
            context.extend(genotype.fields.clone());
            // `GenotypeJEXLContext` binds `GQ` to `Genotype.getGQ()`, which is -1 when the
            // genotype has none: never a missing value, so `--missing-values-evaluate-as-failing`
            // cannot reach it.
            context
                .entry("GQ".to_string())
                .or_insert(gatk_engine::jexl::Value::Int(-1));
            if matches(
                &context,
                expression,
                arguments.invert_genotype_filter_expression,
                arguments.missing_values_evaluate_as_failing,
            ) {
                names.push(expression.name.clone());
            }
        }
        no_called.push(
            arguments.set_filtered_genotypes_to_no_call && genotype.called && !names.is_empty(),
        );
        genotype_filters.push(names);
    }

    Filtered {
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
    }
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

/// `areClusteredSNPs`: a window below 1 disables it, and only SNPs count, as candidate and as
/// neighbour.
fn are_clustered_snps(
    records: &[Record],
    clusters: &ClusterIndex,
    index: usize,
    arguments: &Arguments,
) -> bool {
    if arguments.cluster_window < 1 {
        return false;
    }
    let current = &records[index];
    if !current.is_snp {
        return false;
    }
    // Every SNP of the contig whose start is within the window, this one as it now is.
    let all = clusters
        .starts
        .get(&current.contig)
        .map_or(&[][..], Vec::as_slice);
    let low = all.partition_point(|&start| start < current.start - arguments.cluster_window);
    let high = all.partition_point(|&start| start <= current.start + arguments.cluster_window);
    let mut nearby = all[low..high].to_vec();
    if let Some(indexed) = clusters.indexed.get(index).copied().flatten() {
        if let Some(at) = nearby.iter().position(|&start| start == indexed) {
            nearby.swap_remove(at);
        }
    }
    nearby.push(current.start);
    if (nearby.len() as i32) < arguments.cluster_size {
        return false;
    }

    // Any run of `clusterSize` neighbours containing this one and spanning no more than the window.
    let mut sorted = nearby;
    sorted.sort_unstable();
    let size = arguments.cluster_size as usize;
    sorted.windows(size).any(|run| {
        run.first().copied().unwrap_or(0) <= current.start
            && current.start <= run.last().copied().unwrap_or(0)
            && run[size - 1] - run[0] <= arguments.cluster_window
    })
}

/// `matchesFilter`: the match, then the inversion. A missing field is an error in the reference's
/// non-lenient engine, and `--missing-values-evaluate-as-failing` is what turns it into a match.
fn matches(
    context: &Context,
    expression: &MatchExp,
    invert: bool,
    missing_as_failing: bool,
) -> bool {
    let matched = match expression.expression.evaluate(context) {
        Ok(Value::Bool(value)) => value,
        Ok(_) => false,
        Err(_) => missing_as_failing,
    };
    matched != invert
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

    fn record(start: i32, is_snp: bool, info: &[(&str, &str)], filters: Option<&[&str]>) -> Record {
        Record {
            contig: "chr1".to_string(),
            start,
            stop: start,
            is_snp,
            filters: filters.map(|names| names.iter().map(|n| n.to_string()).collect()),
            info: info
                .iter()
                .map(|(key, value)| {
                    (
                        key.to_string(),
                        gatk_engine::jexl::Value::Str(value.to_string()),
                    )
                })
                .collect(),
            genotypes: Vec::new(),
        }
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
        );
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
        );
        assert_eq!(rendered_filters(&invalidated[0]), ".");
    }

    #[test]
    fn a_genotype_without_gq_reads_it_as_minus_one_not_missing() {
        let mut records = vec![record(100, true, &[], None)];
        records[0].genotypes.push(GenotypeFields {
            fields: Context::new(),
            filters: Vec::new(),
            called: true,
        });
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
        );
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
        );
        // Insertion order is OldFilter then LowQD; the file says otherwise.
        assert_eq!(
            kept[0].filters,
            Some(vec!["OldFilter".to_string(), "LowQD".to_string()])
        );
        assert_eq!(rendered_filters(&kept[0]), "LowQD;OldFilter");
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
                record.stop = start + length;
                let scanned = features.iter().any(|(from, to)| {
                    record.start <= to + extension && from - extension <= record.stop
                });
                assert_eq!(
                    mask.overlaps(&record, extension),
                    scanned,
                    "{start} {length}"
                );
                let elsewhere = Record {
                    contig: "2".to_string(),
                    ..record
                };
                assert!(!mask.overlaps(&elsewhere, extension));
            }
        }
    }

    fn clustered_by_scan(records: &[Record], index: usize, arguments: &Arguments) -> bool {
        let current = &records[index];
        if arguments.cluster_window < 1 || !current.is_snp {
            return false;
        }
        let mut sorted: Vec<i32> = records
            .iter()
            .filter(|other| {
                other.is_snp
                    && other.contig == current.contig
                    && other.start >= current.start - arguments.cluster_window
                    && other.start <= current.start + arguments.cluster_window
            })
            .map(|other| other.start)
            .collect();
        if (sorted.len() as i32) < arguments.cluster_size {
            return false;
        }
        sorted.sort_unstable();
        let size = arguments.cluster_size as usize;
        sorted.windows(size).any(|run| {
            run[0] <= current.start
                && current.start <= run[size - 1]
                && run[size - 1] - run[0] <= arguments.cluster_window
        })
    }

    #[test]
    fn the_cluster_index_answers_as_the_scan_did() {
        // Three contigs, unsorted, with repeated starts, indels, and runs that sit exactly on the
        // window's edges and exactly at the cluster size.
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
            records.push(one);
        }
        for start in [1000, 1010, 1020, 2000, 2010, 2011] {
            records.push(record(start, true, &[], None));
        }
        for window in [1, 5, 10, 30] {
            for size in [1, 2, 3, 4] {
                let arguments = Arguments {
                    cluster_size: size,
                    cluster_window: window,
                    ..Arguments::default()
                };
                let clusters = ClusterIndex::new(&records, &arguments);
                for index in 0..records.len() {
                    assert_eq!(
                        are_clustered_snps(&records, &clusters, index, &arguments),
                        clustered_by_scan(&records, index, &arguments),
                        "window {window}, size {size}, record {index}"
                    );
                }
                // An allele-specific split put in a record's place, as the runner does it.
                let mut replaced = records.clone();
                for index in (0..records.len()).step_by(7) {
                    let saved = replaced[index].clone();
                    replaced[index].is_snp = !saved.is_snp;
                    assert_eq!(
                        are_clustered_snps(&replaced, &clusters, index, &arguments),
                        clustered_by_scan(&replaced, index, &arguments),
                        "split, window {window}, size {size}, record {index}"
                    );
                    replaced[index] = saved;
                }
            }
        }
    }

    #[test]
    fn the_cluster_test_ignores_indels_and_a_narrow_window() {
        let records = vec![
            record(1000, true, &[], None),
            record(1005, false, &[], None),
            record(1010, true, &[], None),
            record(1015, true, &[], None),
            record(9000, true, &[], None),
        ];
        let wide = Arguments {
            cluster_size: 3,
            cluster_window: 20,
            ..Arguments::default()
        };
        let kept = filter_records(&records, &[], &[], &Mask::default(), &wide);
        let rendered: Vec<String> = kept.iter().map(rendered_filters).collect();
        assert_eq!(
            rendered,
            vec!["SnpCluster", "PASS", "SnpCluster", "SnpCluster", "PASS"]
        );

        let narrow = Arguments {
            cluster_window: 5,
            ..wide
        };
        let kept = filter_records(&records, &[], &[], &Mask::default(), &narrow);
        assert!(kept.iter().all(|one| rendered_filters(one) == "PASS"));
    }
}
