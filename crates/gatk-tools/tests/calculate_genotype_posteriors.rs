//! Conformance for `CalculateGenotypePosteriors` against GATK 4.6.2.0, compared as the prior and
//! every recalled genotype of every site of every run.
//!
//! Golden from `tools/readfilter-conformance/CalculateGenotypePosteriorsDump.java`.
//!
//! Only the population-prior half is ported. No pedigree is passed in the measured runs, so
//! `FamilyLikelihoods` never runs; it is a second algorithm and gets its own brick.
//!
//! # What this suite is for
//!
//!  * **MLEAC being preferred over AC**, and a panel with no MLEAC falling through to it;
//!  * **the reference count being AN minus the alternates**;
//!  * **the flat-prior fallback**, and the ten-sample rule that leads to it;
//!  * **the reference samples entering as chromosomes, and only where the panel is silent**;
//!  * **the SNP pseudocount being chosen by allele length**;
//!  * **and the genotypes being recalled from the posteriors**.

use gatk_corpus as corpus;
use gatk_tools::calculate_genotype_posteriors::{
    apply, calculate_posterior_probs, dirichlet_multinomial, get_dirichlet_prior, gls_to_pls,
    record_from_vc, Allele, Genotype, Options, Record, Refused,
};
use std::collections::BTreeMap;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/calculate_genotype_posteriors.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn section(text: &str, kind: &str, name: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {kind}/{name}")),
    )
}

fn info(column: &str) -> BTreeMap<String, String> {
    column
        .split(';')
        .filter_map(|part| part.split_once('='))
        .map(|(key, value)| (key.to_string(), value.to_string()))
        .collect()
}

fn alleles(reference: &str, alternates: &str) -> Vec<Allele> {
    let mut out = vec![Allele {
        bases: reference.to_string(),
        is_ref: true,
    }];
    for alternate in alternates.split(',') {
        out.push(Allele {
            bases: alternate.to_string(),
            is_ref: false,
        });
    }
    out
}

/// The records of a VCF the golden carries, genotypes included when there are any.
fn records(vcf: &str) -> Vec<Record> {
    let mut samples: Vec<String> = Vec::new();
    let mut out = Vec::new();
    for line in vcf.lines() {
        if line.starts_with("#CHROM") {
            samples = line.split('\t').skip(9).map(str::to_string).collect();
            continue;
        }
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let alleles = alleles(columns[3], columns[4]);
        let mut genotypes = Vec::new();
        if columns.len() > 8 {
            let keys: Vec<&str> = columns[8].split(':').collect();
            for (index, sample) in samples.iter().enumerate() {
                let values: Vec<&str> = columns[9 + index].split(':').collect();
                let get = |key: &str| {
                    keys.iter()
                        .position(|name| *name == key)
                        .map(|position| values[position])
                };
                genotypes.push(Genotype {
                    sample: sample.clone(),
                    alleles: get("GT")
                        .expect("a GT")
                        .split(['/', '|'])
                        .map(|value| value.parse().expect("an allele index"))
                        .collect(),
                    filtered: false,
                    depth: get("DP").map(|value| value.parse().expect("a depth")),
                    gq: get("GQ").map(|value| value.parse().expect("a GQ")),
                    likelihoods: get("PL").map(|value| {
                        value
                            .split(',')
                            .map(|part| part.parse().expect("a likelihood"))
                            .collect()
                    }),
                    posteriors: None,
                });
            }
        }
        out.push(Record {
            id: columns[2].to_string(),
            start: columns[1].parse().expect("a position"),
            alleles,
            attributes: info(columns[7]),
            genotypes,
        });
    }
    out
}

/// One sample's column: the recalled `GT`, the `GQ` and the `PP`.
type Called = (Vec<usize>, Option<i32>, Option<Vec<i32>>);

/// What one run wrote at one site: the `PG`, and every sample's column.
#[derive(Debug, PartialEq)]
struct Row {
    prior: Option<Vec<i32>>,
    genotypes: Vec<Called>,
}

fn measured(text: &str, label: &str) -> Vec<Row> {
    let body = section(text, "out", label);
    let mut samples = 0;
    let mut out = Vec::new();
    for line in body.lines() {
        if line.starts_with("#CHROM") {
            samples = line.split('\t').skip(9).count();
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let columns: Vec<&str> = line.split('\t').collect();
        let attributes = info(columns[7]);
        let keys: Vec<&str> = columns[8].split(':').collect();
        let mut genotypes = Vec::new();
        for index in 0..samples {
            let values: Vec<&str> = columns[9 + index].split(':').collect();
            let get = |key: &str| {
                keys.iter()
                    .position(|name| *name == key)
                    .map(|position| values[position])
            };
            genotypes.push((
                get("GT")
                    .expect("a GT")
                    .split(['/', '|'])
                    .map(|value| value.parse().expect("an allele index"))
                    .collect::<Vec<usize>>(),
                get("GQ").map(|value| value.parse().expect("a GQ")),
                get("PP").map(|value| {
                    value
                        .split(',')
                        .map(|part| part.parse().expect("a posterior"))
                        .collect::<Vec<i32>>()
                }),
            ));
        }
        out.push(Row {
            prior: attributes.get("PG").map(|value| {
                value
                    .split(',')
                    .map(|part| part.parse().expect("a prior"))
                    .collect()
            }),
            genotypes,
        });
    }
    out
}

/// The panel with every MLEAC stripped, which is what the dump wrote as `ac-only.vcf`.
fn panel_without_mleac(panel: &str) -> String {
    panel
        .lines()
        .filter(|line| !line.starts_with("##INFO=<ID=MLEAC"))
        .map(|line| {
            let mut kept = line.to_string();
            for part in line.split('\t').nth(7).unwrap_or("").split(';') {
                if part.starts_with("MLEAC=") {
                    kept = kept.replace(&format!(";{part}"), "");
                }
            }
            kept
        })
        .collect::<Vec<String>>()
        .join("\n")
}

/// label, resources, reference samples, options, skip.
fn runs(
    panel: &[Record],
    ac_only: &[Record],
) -> Vec<(&'static str, Vec<Record>, i32, Options, bool)> {
    let default = Options::default();
    vec![
        ("no-panel", vec![], 0, default, false),
        ("panel", panel.to_vec(), 0, default, false),
        ("ref-samples", vec![], 1000, default, false),
        ("panel-and-ref", panel.to_vec(), 1000, default, false),
        (
            "default-to-ac",
            panel.to_vec(),
            0,
            Options {
                use_mleac: false,
                ..default
            },
            false,
        ),
        (
            "ignore-input",
            panel.to_vec(),
            0,
            Options {
                use_input_samples_allele_counts: false,
                ..default
            },
            false,
        ),
        (
            "discovered-off",
            panel.to_vec(),
            1000,
            Options {
                ignore_input_samples_for_missing_resources: true,
                ..default
            },
            false,
        ),
        (
            "flat-indels",
            panel.to_vec(),
            0,
            Options {
                use_flat_priors_for_indels: true,
                ..default
            },
            false,
        ),
        (
            "priors",
            panel.to_vec(),
            0,
            Options {
                snp_prior_dirichlet: 0.01,
                indel_prior_dirichlet: 0.0001,
                ..default
            },
            false,
        ),
        ("panel-ac-only", ac_only.to_vec(), 0, default, false),
    ]
}

fn produced(input: &[Record], resources: &[Record], num_ref: i32, options: &Options) -> Vec<Row> {
    input
        .iter()
        .map(|record| {
            let posteriors =
                apply(record, resources, num_ref, options, false).expect("population priors");
            Row {
                prior: posteriors.prior,
                genotypes: posteriors
                    .genotypes
                    .into_iter()
                    .map(|called| (called.alleles, called.gq, called.posteriors))
                    .collect(),
            }
        })
        .collect()
}

#[test]
fn every_prior_and_recalled_genotype_matches_the_golden() {
    let text = golden();
    let input = records(&section(&text, "vcf", "input"));
    let panel = records(&section(&text, "vcf", "panel"));
    let ac_only = records(&panel_without_mleac(&section(&text, "vcf", "panel")));

    let mut compared = 0;
    for (label, resources, num_ref, options, _) in runs(&panel, &ac_only) {
        assert_eq!(
            produced(&input, &resources, num_ref, &options),
            measured(&text, label),
            "{label}"
        );
        compared += 1;
    }
    assert_eq!(compared, 10, "the runs that applied population priors");
}

/// The same panel, read two ways: MLEAC=20 gives one prior and AC=200 another, and a panel with no
/// MLEAC at all falls through to AC and matches the second exactly.
#[test]
fn mleac_is_preferred_and_ac_is_the_fallback() {
    let text = golden();
    let panel = records(&section(&text, "vcf", "panel"));
    assert_eq!(
        panel[0].attributes.get("MLEAC").map(String::as_str),
        Some("20")
    );
    assert_eq!(
        panel[0].attributes.get("AC").map(String::as_str),
        Some("200")
    );

    let with_mleac = measured(&text, "panel")[0].prior.clone().expect("a prior");
    let with_ac = measured(&text, "default-to-ac")[0]
        .prior
        .clone()
        .expect("a prior");
    let no_mleac = measured(&text, "panel-ac-only")[0]
        .prior
        .clone()
        .expect("a prior");
    assert_ne!(with_mleac, with_ac);
    assert_eq!(with_ac, no_mleac, "no MLEAC is the same as preferring AC");

    // 20 alternate chromosomes out of 2000, plus the input's own three of each.
    assert_eq!(
        gls_to_pls(&get_dirichlet_prior(
            &[1980.0 + 3.0 + 1e-3, 20.0 + 3.0 + 1e-3],
            2,
            false
        )),
        with_mleac
    );
    // And 200 out of 2000.
    assert_eq!(
        gls_to_pls(&get_dirichlet_prior(
            &[1800.0 + 3.0 + 1e-3, 200.0 + 3.0 + 1e-3],
            2,
            false
        )),
        with_ac
    );
}

/// Nothing supplies counts, so the prior is 1.0 everywhere and PP comes out equal to PL.
#[test]
fn a_site_nothing_covers_gets_a_flat_prior() {
    let text = golden();
    let input = records(&section(&text, "vcf", "input"));
    for row in measured(&text, "no-panel") {
        if let Some(prior) = &row.prior {
            assert!(prior.iter().all(|value| *value == 0), "{prior:?}");
        }
    }
    // The last site is absent from the panel, so even the panel run is flat there.
    let panel_rows = measured(&text, "panel");
    let absent = panel_rows.last().expect("the absent site");
    assert!(absent
        .prior
        .as_ref()
        .expect("a prior")
        .iter()
        .all(|v| *v == 0));

    // Three samples is below the ten the rule asks for.
    assert_eq!(input[0].genotypes.len(), 3);
    // And the PP equals the PL wherever the prior is flat.
    let no_panel = measured(&text, "no-panel");
    for (row, record) in no_panel.iter().zip(&input) {
        for (called, genotype) in row.genotypes.iter().zip(&record.genotypes) {
            if let (Some(posteriors), Some(likelihoods)) = (&called.2, &genotype.likelihoods) {
                assert_eq!(posteriors, likelihoods);
            }
        }
    }
}

/// The count is of samples and what enters the prior is chromosomes, and it only applies where the
/// panel is silent.
#[test]
fn the_reference_samples_are_doubled_and_only_used_where_the_panel_is_silent() {
    let text = golden();
    let with_ref = measured(&text, "ref-samples")[0]
        .prior
        .clone()
        .expect("a prior");
    // 2 * 1000 reference chromosomes, plus the input's own three of each.
    assert_eq!(
        gls_to_pls(&get_dirichlet_prior(
            &[2000.0 + 3.0 + 1e-3, 3.0 + 1e-3],
            2,
            false
        )),
        with_ref
    );

    // With the panel, the first five sites take the panel's prior and only the sixth takes the
    // padding.
    let both = measured(&text, "panel-and-ref");
    let panel_only = measured(&text, "panel");
    for index in 0..4 {
        assert_eq!(both[index].prior, panel_only[index].prior, "site {index}");
    }
    assert_eq!(both.last().expect("the absent site").prior, Some(with_ref));
}

/// An allele the same length as the reference takes the SNP pseudocount and every other allele the
/// indel one, so one site can mix them.
#[test]
fn the_pseudocount_is_chosen_by_allele_length() {
    let text = golden();
    let input = records(&section(&text, "vcf", "input"));
    let mixed = input
        .iter()
        .find(|record| record.id == "mixed")
        .expect("the mixed site");
    assert_eq!(mixed.reference().bases, "AT");
    assert_eq!(
        mixed.alleles[1].bases, "GT",
        "the same length as the reference"
    );
    assert_eq!(mixed.alleles[2].bases, "A", "shorter");

    // At the mixed site the panel's counts are in the hundreds, so the pseudocounts cannot be
    // seen there. The rule is asserted where nothing else is: with no counts at all, an alternate
    // of the reference's length takes the SNP pseudocount and a shorter one the indel one, and
    // making the two differ makes the two priors differ.
    let apart = Options {
        snp_prior_dirichlet: 1.0,
        indel_prior_dirichlet: 0.5,
        ..Options::default()
    };
    // No genotypes, so the prior is the whole of the answer, and one assumed reference sample so
    // that it is not the flat one.
    let same_length = Record {
        alleles: alleles("AT", "GT"),
        genotypes: vec![],
        ..mixed.clone()
    };
    let shorter = Record {
        alleles: alleles("AT", "A"),
        genotypes: vec![],
        ..mixed.clone()
    };
    let of = |record: &Record| {
        apply(record, &[], 1, &apart, false)
            .expect("population priors")
            .prior
    };
    assert_ne!(of(&same_length), of(&shorter));
    // And with the two pseudocounts equal they agree again.
    let together = Options {
        snp_prior_dirichlet: 1.0,
        indel_prior_dirichlet: 1.0,
        ..Options::default()
    };
    let of = |record: &Record| {
        apply(record, &[], 1, &together, false)
            .expect("population priors")
            .prior
    };
    assert_eq!(of(&same_length), of(&shorter));
}

/// A panel that writes a deletion with more padding than the input still counts towards it:
/// both are remapped onto the longer reference (`remapAlleles`), as at 20:10006819 in GATK's
/// testDefaultsWithPanel, so the prior is the one a panel written with the input's padding gives.
#[test]
fn a_panel_deletion_with_more_padding_is_remapped_onto_the_input() {
    let text = golden();
    let template = records(&section(&text, "vcf", "input"))
        .into_iter()
        .next()
        .expect("a record");
    let input = Record {
        alleles: alleles("AAAAC", "A"),
        attributes: BTreeMap::new(),
        genotypes: vec![],
        ..template.clone()
    };
    let panel = |reference: &str, alternates: &str, mleac: &str, an: &str| Record {
        alleles: alleles(reference, alternates),
        attributes: BTreeMap::from([
            ("MLEAC".to_string(), mleac.to_string()),
            ("AN".to_string(), an.to_string()),
        ]),
        genotypes: vec![],
        ..template.clone()
    };
    // The padded panel's AAAACAAAC is the input's deletion; its reference count is 5070 - 3986.
    let padded = panel("AAAACAAACAAAC", "A,AAAAC,AAAACAAAC", "24,14,3948", "5070");
    let plain = panel("AAAAC", "A", "3948", "5032");
    let of = |resource: &Record| {
        apply(
            &input,
            std::slice::from_ref(resource),
            0,
            &Options::default(),
            false,
        )
        .expect("population priors")
        .prior
    };
    assert_eq!(of(&padded), of(&plain));
}

/// A genotype can change, and its GQ is recomputed from the posteriors rather than kept.
#[test]
fn the_genotypes_are_recalled_from_the_posteriors() {
    let text = golden();
    let input = records(&section(&text, "vcf", "input"));
    let strong = measured(&text, "discovered-off");
    let mut changed = 0;
    for (row, record) in strong.iter().zip(&input) {
        for (called, genotype) in row.genotypes.iter().zip(&record.genotypes) {
            if called.0 != genotype.alleles {
                changed += 1;
            }
        }
    }
    assert!(changed > 0, "a strong reference prior recalls a genotype");

    // And a GQ moved with it.
    let flat = measured(&text, "no-panel");
    assert_ne!(flat[0].genotypes[0].1, strong[0].genotypes[0].1);
}

/// The Dirichlet-multinomial itself, on the two-allele shape the priors are built from.
#[test]
fn the_dirichlet_multinomial_is_the_reference_formula() {
    // Equal counts make the heterozygote the most likely genotype, which is what a small symmetric
    // prior looks like.
    let prior = get_dirichlet_prior(&[3.001, 3.001], 2, false);
    assert!(prior[1] > prior[0] && prior[1] > prior[2]);
    assert_eq!(prior[0], prior[2]);

    // A flat prior is literally 1.0, not a normalised probability.
    assert_eq!(
        get_dirichlet_prior(&[3.0, 3.0], 2, true),
        vec![1.0, 1.0, 1.0]
    );

    // And the three genotypes of a biallelic site sum to one in probability space.
    let total: f64 = prior.iter().map(|value| 10f64.powf(*value)).sum();
    assert!((total - 1.0).abs() < 1e-9, "{total}");

    // The formula, spelled out for one genotype.
    assert!((dirichlet_multinomial(&[3.001, 3.001], &[1, 1]) - prior[1]).abs() < 1e-12);
}

/// `makeGenotypeCall`: a hom-ref best guess with a GQ above `SUM_GL_THRESH_NOCALL` is a no-call.
/// A BP-resolution site whose PLs are all zero is one (HaplotypeCaller t=3 row 191).
#[test]
fn an_uninformative_hom_ref_is_a_no_call() {
    let record = Record {
        id: ".".to_string(),
        start: 2190,
        alleles: alleles("T", "<NON_REF>"),
        attributes: BTreeMap::new(),
        genotypes: vec![Genotype {
            sample: "s".to_string(),
            alleles: vec![0, 0],
            filtered: false,
            gq: Some(0),
            depth: Some(4),
            likelihoods: Some(vec![0, 0, 0]),
            posteriors: None,
        }],
    };
    let options = Options {
        indel_prior_dirichlet: 1.25e-4,
        ignore_input_samples_for_missing_resources: true,
        ..Options::default()
    };
    let called = &calculate_posterior_probs(&record, &[], 0, &options)
        .expect("counts")
        .genotypes[0];
    let no_call = gatk_tools::calculate_genotype_posteriors::NO_CALL;
    assert_eq!(called.alleles, vec![no_call, no_call]);
    assert_eq!(called.posteriors, Some(vec![0, 0, 0]));
}

/// GATK 4.7.0.0 on the 1000 Genomes phase 1 callset, whose multiallelic records carry one AC:
/// `Variant does not contain the same number of MLE allele counts as alternate alleles for record
/// at chr20:367522`.
#[test]
fn a_resource_with_one_count_for_two_alternates_is_refused() {
    let allele = |bases: &str, is_ref| Allele {
        bases: bases.to_string(),
        is_ref,
    };
    let record = Record {
        id: ".".to_string(),
        start: 367522,
        alleles: vec![allele("C", true), allele("G", false), allele("T", false)],
        attributes: [
            ("AC".to_string(), "3".to_string()),
            ("AN".to_string(), "10".to_string()),
        ]
        .into(),
        genotypes: Vec::new(),
    };
    let refusal = calculate_posterior_probs(
        &record,
        std::slice::from_ref(&record),
        0,
        &Options::default(),
    )
    .expect_err("one count for two alternates");
    assert_eq!(
        refusal.message("chr20"),
        "Variant does not contain the same number of MLE allele counts as alternate alleles for \
         record at chr20:367522"
    );
}

/// What a callset's record may carry for counts, and the exception of what it may not, as GATK
/// 4.7.0.0 answers it: HaplotypeCaller in the hc-resources golden, and CalculateGenotypePosteriors
/// asked the same.
#[test]
fn a_callsets_counts_are_read_or_refused_as_gatk_does() {
    let user = "org.broadinstitute.hellbender.exceptions.UserException: Variant does not contain \
                the same number of MLE allele counts as alternate alleles for record at chr20:100";
    let number = |text| format!("java.lang.NumberFormatException: For input string: \"{text}\"");
    let cast = |class| {
        format!(
            "java.lang.ClassCastException: class {class} cannot be cast to class \
             java.lang.String ({class} and java.lang.String are in module java.base of loader \
             'bootstrap')"
        )
    };
    let codec = |info: &str, alternates: &str| {
        let vcf = format!(
            "##fileformat=VCFv4.2\n##INFO=<ID=AC,Number=A,Type=Integer,Description=\"\">\n\
             ##INFO=<ID=AN,Number=1,Type=Integer,Description=\"\">\n\
             ##contig=<ID=chr20,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr20\t100\t.\tA\t{alternates}\t.\t.\t{info}\n"
        );
        let file = htsjdk_vcf::reader::read_vcf(&vcf).expect("a callset");
        gatk_tools::calculate_genotype_posteriors::record_from_vc(&file.records[0])
    };
    // The counts the record adds: of the reference, and of G.
    for (info, alternates, expected) in [
        ("AC=4,2;AN=40", "G,T", Ok((34, 4))),
        ("AC=4;AN=40", "G", Ok((36, 4))),
        ("MLEAC=5;AC=4;AN=40", "G", Ok((35, 5))),
        ("AC=4;AN=0", "G", Ok((0, 4))),
        ("AC=4;AN", "G", Ok((0, 4))),
        ("AC=4", "G", Ok((0, 4))),
        ("AN=40", "G", Ok((40, 0))),
        ("AF=0.1", "G", Ok((0, 0))),
        (".", "G", Ok((0, 0))),
        ("AC=4;AN=40", "G,T", Err(user.to_string())),
        ("AC=4,2;AN=40", "G", Err(user.to_string())),
        ("AC=4;AN=40", ".", Err(user.to_string())),
        ("MLEAC=4,2;AC=4;AN=40", "G", Err(user.to_string())),
        ("AC=.;AN=40", "G", Err(number("."))),
        ("AC;AN=40", "G", Err(number("."))),
        ("AC=4,.;AN=40", "G,T", Err(number("."))),
        ("AC=4.0;AN=40", "G", Err(number("4.0"))),
        ("AC=4;AN=.", "G", Err(number("."))),
        ("AC=4;AN=40,41", "G", Err(cast("java.util.ArrayList"))),
        (
            "MLEAC;AC=4;AN=40",
            "G",
            Err(
                "java.lang.IllegalArgumentException: VCF does not have properly formatted \
                 MLEAC or AC."
                    .to_string(),
            ),
        ),
    ] {
        let record = codec(info, alternates).expect("a record");
        let mut counts = BTreeMap::new();
        let added = gatk_tools::calculate_genotype_posteriors::add_allele_counts(
            &mut counts,
            &record,
            &record.alleles,
            false,
        );
        let count = |index: usize| counts[&record.alleles[index]];
        assert_eq!(
            added
                .map(|()| (count(0), count(1)))
                .map_err(|refusal| format!("{}: {}", refusal.class(), refusal.message("chr20"))),
            expected,
            "{info} for {alternates}"
        );
    }
}

/// GATK 4.7.0.0 on a supporting record of the same start and another reference base: an
/// `IllegalStateException`, the callset's reference named first.
#[test]
fn a_resource_whose_reference_disagrees_is_refused() {
    let record = |reference: &str| Record {
        id: ".".to_string(),
        start: 100,
        alleles: [(reference, true), ("G", false)]
            .map(|(bases, is_ref)| Allele {
                bases: bases.to_string(),
                is_ref,
            })
            .into(),
        attributes: BTreeMap::new(),
        genotypes: Vec::new(),
    };
    let refusal = calculate_posterior_probs(&record("A"), &[record("C")], 0, &Options::default())
        .expect_err("two references");
    assert_eq!(
        refusal.message("chr20"),
        "The provided variant file(s) have inconsistent references for the same position(s) at \
         chr20:100, C* vs. A*"
    );
}

/// The two genotypes of one record as they are written, with their PL, and the record's `PG`; or
/// what refuses the record.
fn posteriors(columns: &str) -> Result<(Vec<String>, Vec<i32>), String> {
    let text = format!(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n\
         1\t5\t.\t{}\n",
        columns.replace(' ', "\t")
    );
    let file = gatk_engine::feature_reader::read_vcf(&text).expect("a VCF");
    let mut vc = file.records[0].clone();
    let called = record_from_vc(&vc)
        .and_then(|record| calculate_posterior_probs(&record, &[], 10, &Options::default()))
        .map_err(|refusal: Refused| format!("{}: {}", refusal.class(), refusal.message("1")))?;
    called.write_into(&mut vc);
    let written = |genotype: &htsjdk_vcf::variant::Genotype| {
        let alleles: Vec<String> = (genotype.alleles.iter())
            .map(|allele| allele.display_string())
            .collect();
        format!("{} {:?}", alleles.join("/"), genotype.pl)
    };
    Ok((
        vc.genotypes.iter().map(written).collect(),
        called.prior.unwrap_or_default(),
    ))
}

/// Genotypes that are not two alleles with a likelihood for each pair, and counts that are none.
/// GATK 4.7.0.0 was run on the haploid ones.
#[test]
fn an_odd_genotype_is_called_or_refused_as_gatk_does() {
    for (columns, expected) in [
        // Three values under one allele are a diploid's.
        (
            "A G . . . GT:PL 1:90,60,0 0/1:90,0,90",
            ["G/G Some([90, 60, 0])", "A/G Some([90, 0, 90])"],
        ),
        // A `PP` without a `PL` is called at its own ploidy.
        (
            "A G . . . GT:PP 0:0,90,120 0/1:90,0,90",
            ["A None", "A/G None"],
        ),
        // The best genotype holds `<NON_REF>`.
        (
            "A G,<NON_REF> . . . GT:PL 0/1:90,90,90,90,90,0 0/1:90,0,90,90,90,90",
            [
                "A/A Some([0, 0, 0, 0, 0, 0])",
                "A/G Some([90, 0, 90, 90, 90, 90])",
            ],
        ),
        // Without data a hom-ref and a no-call lose their fields; half a no-call keeps them.
        (
            "A G . . . GT:DP:GQ:PL 0/0:0:0:0,30,60 ./0:0:0:0,30,60",
            ["A/A None", "A/A Some([0, 30, 60])"],
        ),
    ] {
        let (genotypes, _) = posteriors(columns).expect(columns);
        assert_eq!(genotypes, expected, "{columns}");
    }
    let ploidy = "java.lang.IllegalStateException: Genotype posteriors not yet implemented for \
                  ploidy != 2";
    let number = |text| format!("java.lang.NumberFormatException: For input string: \"{text}\"");
    for (columns, expected) in [
        ("A G . . . GT:PL 0:0,10 1:10,0", ploidy.to_string()),
        (
            "A G . . . GT:PL 0/0/1:9,0,9,9 0/0:0,9,9",
            ploidy.to_string(),
        ),
        (
            "A G . . . GT:PL 0:0,10 0/1:10,0,10",
            "java.lang.IllegalStateException: Likelihoods not of correct size: expected 3, \
             observed 2"
                .to_string(),
        ),
        ("A G . . MLEAC=. GT ./. ./.", number(".")),
        ("A G . . AC=x GT ./. ./.", number("x")),
        ("A G . . AN=. GT ./. ./.", number(".")),
        ("A G . . AN=1.5 GT ./. ./.", number("1.5")),
    ] {
        assert_eq!(posteriors(columns), Err(expected), "{columns}");
    }
    // The alleles of a filtered genotype are not counted.
    let prior = |columns| posteriors(columns).expect(columns).1;
    assert_eq!(
        prior("A G . . . GT:FT 1/1:q 1/1:q"),
        prior("A G . . . GT ./. ./.")
    );
    assert_ne!(
        prior("A G . . . GT:FT 1/1:PASS 1/1:PASS"),
        prior("A G . . . GT:FT 1/1:q 1/1:q")
    );
}
