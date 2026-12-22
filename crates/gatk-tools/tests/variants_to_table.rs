//! Conformance for `VariantsToTable` against GATK 4.6.2.0, compared as every line of every table.
//!
//! Golden from `tools/readfilter-conformance/VariantsToTableDump.java`.
//!
//! # What this suite is for
//!
//!  * **the wildcard sorts the values**, not the keys, and renders a list as Java prints one;
//!  * **`-ASF` leaves the space behind**, so a split column reads ` 5`;
//!  * **splitting spreads a value only when its length matches**;
//!  * **and a missing field is the string `NA`**.

use gatk_corpus as corpus;
use gatk_tools::variants_to_table::{extract_fields, header, Arguments, CountTypes, Refusal, Row};
use htsjdk_vcf::reader::read_vcf;
use htsjdk_vcf::variant::VariantContext;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/variants_to_table.txt.gz"),
    )
}

fn rows<'a>(text: &'a str, kind: &str) -> Vec<Vec<&'a str>> {
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| line.strip_prefix(kind).and_then(|r| r.strip_prefix('\t')))
        .map(|rest| rest.splitn(2, '\t').collect())
        .collect()
}

fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut characters = text.chars();
    while let Some(character) = characters.next() {
        if character != '\\' {
            out.push(character);
            continue;
        }
        match characters.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('\\') => out.push('\\'),
            Some(other) => {
                out.push('\\');
                out.push(other);
            }
            None => out.push('\\'),
        }
    }
    out
}

/// The header's declarations: which INFO and FORMAT fields exist, in order, and which are `R`.
struct Declarations {
    info: Vec<String>,
    format: Vec<String>,
    per_allele: CountTypes,
}

fn declarations(whole: &str) -> Declarations {
    let mut info = Vec::new();
    let mut format = Vec::new();
    let mut per_allele = CountTypes::default();
    for line in whole.lines() {
        let kind = if line.starts_with("##INFO=<") {
            "INFO"
        } else if line.starts_with("##FORMAT=<") {
            "FORMAT"
        } else {
            continue;
        };
        let id = line
            .split_once("ID=")
            .and_then(|(_, rest)| rest.split(',').next())
            .expect("an ID")
            .to_string();
        let r_type = line.contains("Number=R,");
        if kind == "INFO" {
            per_allele.info.insert(id.clone(), r_type);
            info.push(id);
        } else {
            per_allele.format.insert(id.clone(), r_type);
            format.push(id);
        }
    }
    Declarations {
        info,
        format,
        per_allele,
    }
}

fn input(text: &str) -> (Vec<String>, Vec<VariantContext>, Declarations) {
    let whole = unescape(rows(text, "input").first().expect("an input")[1]);
    let declared = declarations(&whole);
    let file = read_vcf(&whole).expect("a VCF");
    (file.header.samples, file.records, declared)
}

/// The rows of one record, each as its line.
fn extracted(
    record: &VariantContext,
    samples: &[usize],
    arguments: &Arguments,
    counts: &CountTypes,
) -> Result<Vec<String>, Refusal> {
    let mut rows = vec![Row::default(); 3];
    extract_fields(record, samples, arguments, counts, &mut rows)?;
    let line = |row: &Row| row.cells().collect::<Vec<_>>().join("\t");
    Ok(rows.iter().map(line).collect())
}

fn names(values: &[&str]) -> Vec<String> {
    values.iter().map(|value| value.to_string()).collect()
}

/// The arguments of each run, plus whether it asks for genotype columns at all.
fn setup(run: &str, declared: &Declarations) -> Arguments {
    let base = Arguments::default;
    match run {
        // No field at all takes the mandatory columns, then the header's INFO, then its FORMAT
        // with GT first.
        "no-fields" => {
            let mut fields = names(&["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]);
            fields.extend(declared.info.clone());
            let mut genotype_fields: Vec<String> = Vec::new();
            for field in &declared.format {
                if field == "GT" {
                    genotype_fields.insert(0, field.clone());
                } else {
                    genotype_fields.push(field.clone());
                }
            }
            Arguments {
                fields,
                genotype_fields,
                ..base()
            }
        }
        "mandatory" => Arguments {
            fields: names(&["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"]),
            ..base()
        },
        "derived" => Arguments {
            fields: names(&[
                "TYPE",
                "EVENTLENGTH",
                "TRANSITION",
                "HET",
                "HOM-REF",
                "HOM-VAR",
                "NO-CALL",
                "NSAMPLES",
                "NCALLED",
                "MULTI-ALLELIC",
            ]),
            ..base()
        },
        "info" => Arguments {
            fields: names(&["POS", "DP", "AC"]),
            ..base()
        },
        "missing" => Arguments {
            fields: names(&["POS", "ZZ"]),
            ..base()
        },
        "wildcard" => Arguments {
            fields: names(&["POS", "AS_*"]),
            ..base()
        },
        "genotype" => Arguments {
            fields: names(&["POS"]),
            genotype_fields: names(&["GT", "GQ"]),
            ..base()
        },
        "genotype-filter" => Arguments {
            fields: names(&["POS"]),
            genotype_fields: names(&["FT"]),
            ..base()
        },
        "genotype-depths" => Arguments {
            fields: names(&["POS"]),
            genotype_fields: names(&["AD"]),
            ..base()
        },
        "show-filtered" => Arguments {
            fields: names(&["POS", "FILTER"]),
            show_filtered: true,
            ..base()
        },
        "split" => Arguments {
            fields: names(&["POS", "ALT", "AC", "AS_SB"]),
            split_multi_allelic: true,
            ..base()
        },
        "split-allele-specific" => Arguments {
            fields: names(&["POS", "ALT"]),
            allele_specific_fields: names(&["AS_SB", "AS_QD"]),
            split_multi_allelic: true,
            ..base()
        },
        "allele-specific-unsplit" => Arguments {
            fields: names(&["POS"]),
            allele_specific_fields: names(&["AS_SB"]),
            ..base()
        },
        "split-genotype-depths" => Arguments {
            fields: names(&["POS"]),
            allele_specific_genotype_fields: names(&["AD"]),
            split_multi_allelic: true,
            ..base()
        },
        other => panic!("no setup for {other}"),
    }
}

const RUNS: [&str; 14] = [
    "no-fields",
    "mandatory",
    "derived",
    "info",
    "missing",
    "wildcard",
    "genotype",
    "genotype-filter",
    "genotype-depths",
    "show-filtered",
    "split",
    "split-allele-specific",
    "allele-specific-unsplit",
    "split-genotype-depths",
];

fn table(text: &str, run: &str) -> Vec<String> {
    rows(text, "line")
        .into_iter()
        .filter(|row| row[0] == run)
        .map(|row| unescape(row[1]))
        .collect()
}

/// One whole run, header line included.
fn produced(
    records: &[VariantContext],
    samples: &[String],
    declared: &Declarations,
    run: &str,
) -> Vec<String> {
    let arguments = setup(run, declared);
    // Asking for no genotype field empties the sample list, so the columns are site columns alone.
    let samples: Vec<String> = if arguments.genotype_fields.is_empty()
        && arguments.allele_specific_genotype_fields.is_empty()
    {
        Vec::new()
    } else {
        samples.to_vec()
    };

    let mut lines = vec![header(&samples, &arguments).join("\t")];
    for record in records {
        if !arguments.show_filtered && record.is_filtered() {
            continue;
        }
        let samples: Vec<usize> = (0..samples.len()).collect();
        lines.extend(
            extracted(record, &samples, &arguments, &declared.per_allele)
                .expect("no missing field"),
        );
    }
    lines
}

#[test]
fn every_table_is_the_reference_s() {
    let text = golden();
    let (samples, records, declared) = input(&text);
    for run in RUNS {
        assert_eq!(
            produced(&records, &samples, &declared, run),
            table(&text, run),
            "table/{run}"
        );
    }
}

/// The wildcard's order is its values', and its rendering is Java's.
#[test]
fn the_wildcard_sorts_the_values_and_prints_a_list_as_java_does() {
    let text = golden();
    let (samples, records, declared) = input(&text);
    let ours = produced(&records, &samples, &declared, "wildcard");
    // AS_QD comes before AS_SB because `2` sorts before `[`, not because Q sorts before S.
    assert_eq!(ours[1], "100\t20.0,[10, 5]");
    assert_eq!(ours, table(&text, "wildcard"));
}

/// The space Java leaves in a list survives into the cell.
#[test]
fn an_allele_specific_field_keeps_the_space() {
    let text = golden();
    let (samples, records, declared) = input(&text);
    let split = produced(&records, &samples, &declared, "split-allele-specific");
    assert!(split[1].ends_with("\t 5\t20.0"), "{}", split[1]);
    let unsplit = produced(&records, &samples, &declared, "allele-specific-unsplit");
    assert_eq!(unsplit[1], "100\t10, 5");
}

/// A list of the wrong length is repeated whole rather than spread.
#[test]
fn splitting_spreads_only_a_list_of_the_right_length() {
    let text = golden();
    let (samples, records, declared) = input(&text);
    let ours = produced(&records, &samples, &declared, "split");
    // The multi-allelic record's two rows: AC is Number=A and splits, AS_SB is Number=R and does
    // not, so it lands whole in both.
    assert_eq!(ours[2], "200\tC\t1\t10,5,3");
    assert_eq!(ours[3], "200\tG\t2\t10,5,3");
}

/// The missing field, and the record whose FILTER column was a dot.
#[test]
fn a_missing_field_is_na_and_an_unfiltered_record_is_pass() {
    let text = golden();
    let (samples, records, declared) = input(&text);
    let missing = produced(&records, &samples, &declared, "missing");
    assert!(missing[1..].iter().all(|line| line.ends_with("\tNA")));

    let filtered = produced(&records, &samples, &declared, "show-filtered");
    assert_eq!(filtered[1], "100\tPASS");
    // The filtered record is only there because the flag is.
    assert!(filtered.iter().any(|line| line == "300\tLowQD"));
    let without = produced(&records, &samples, &declared, "mandatory");
    assert!(!without.iter().any(|line| line.starts_with("chr1\t300")));
}

const CALLS: &str = "##fileformat=VCFv4.2
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"x\">
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"x\">
##FORMAT=<ID=FT,Number=.,Type=String,Description=\"x\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tzed\tann
chr1\t10\t.\tA\tC\t30.5\tq10;a5;zz\tDB;AC=1;UN=3,4\tGT:AD:GQ:PL:FT\t1|0:03,4:.:10,0,20:q10\t./1:.:12:.:PASS
chr1\t20\t.\tAT\tA,<DEL>,*\t.\t.\tAC=1,2,3;DB=0\tGT:AD\t0/1:1,2,3,4\t2/3:0,0,1,1
chr1\t30\t.\tA\t.\t0\tPASS\tEND=40\tGT\t0/0\t0
";

/// The lines of [`CALLS`] under these fields, its samples in the order of their names.
fn called(arguments: &Arguments) -> Vec<Result<Vec<String>, Refusal>> {
    let file = read_vcf(CALLS).expect("a VCF");
    let counts = declarations(CALLS).per_allele;
    let line = |record| extracted(record, &[1, 0], arguments, &counts);
    file.records.iter().map(line).collect()
}

/// `-ASGF GT` with `-SMA` is the reference's `NullPointerException` (`GT` is not an extended
/// attribute), measured on fuzz run 49776438188; `-ASGF AD` keeps its own rule and `GT` without
/// the split prints the alleles as a list.
#[test]
fn an_inline_genotype_field_split_as_allele_specific_is_the_reference_s_npe() {
    let run = |field: &str, split: bool| {
        called(&Arguments {
            allele_specific_genotype_fields: names(&[field]),
            split_multi_allelic: split,
            ..Arguments::default()
        })
        .remove(0)
    };
    for field in ["GT", "FT", "GQ", "PL"] {
        assert_eq!(
            run(field, true),
            Err(Refusal::EXTENDED_ATTRIBUTE),
            "{field}"
        );
    }
    // No DP in the FORMAT: `hasDP()` is false and the cell is NA.
    assert_eq!(run("DP", true), Ok(names(&["NA\tNA"])));
    assert_eq!(run("AD", true), Ok(names(&["NA\t3,4"])));
    assert_eq!(run("AD", false), Ok(names(&["NA\t3,4"])));
    assert_eq!(run("GT", false), Ok(names(&["[., C]\t[C, A*]"])));
    assert_eq!(run("PL", false), Ok(names(&["NA\t[10, 0, 20]"])));
    // `ann` passes, so its filters are null where the record has the field.
    assert_eq!(run("FT", false), Err(Refusal::ANY_ATTRIBUTE));
}

/// Every line below is GATK 4.7.0.0's own for the same records: a flag is `true`, a missing QUAL
/// is `-10.0`, the filters are in their set's order, a genotype is its own sample's whatever the
/// order of the columns, and a phased one keeps its bar.
#[test]
fn the_records_are_read_as_the_reference_reads_them() {
    let lines = |fields: &[&str], genotype_fields: &[&str]| -> Vec<String> {
        called(&Arguments {
            fields: names(fields),
            genotype_fields: names(genotype_fields),
            ..Arguments::default()
        })
        .into_iter()
        .map(|rows| rows.expect("no refusal").join("\n"))
        .collect()
    };
    assert_eq!(
        lines(&["QUAL", "FILTER", "DB", "UN", "VAR", "SAMPLE_NAME"], &[]),
        [
            "30.5\tzz,q10,a5\ttrue\t3,4\t1\tzed",
            "-10.0\tPASS\tNA\tNA\t2\tzed",
            "0.0\tPASS\tNA\tNA\t0\tzed",
        ]
    );
    assert_eq!(
        lines(&["ALT", "TYPE", "EVENTLENGTH", "NCALLED"], &[]),
        [
            "C\tSNP\t0\t2",
            "A,<DEL>,*\tMIXED\t-2\t2",
            ".\tNO_VARIATION\t0\t2"
        ]
    );
    // A `.` value is no attribute at all, nor is the FT of a genotype that passes.
    assert_eq!(
        lines(&[], &["GT", "GQ", "AD", "FT"]),
        [
            "./C\t12\tNA\tNA\tC|A\tNA\t3,4\tq10",
            "/*\tNA\t0,0,1,1\tNA\tAT/A\tNA\t1,2,3,4\tNA",
            "A\tNA\tNA\tNA\tA/A\tNA\tNA\tNA",
        ]
    );
}

/// `--split-multi-allelic` writes a row for each alternate, so none for a record without one.
#[test]
fn a_record_with_no_alternate_splits_into_no_row() {
    let lines = called(&Arguments {
        fields: names(&["POS", "AC"]),
        split_multi_allelic: true,
        ..Arguments::default()
    });
    assert_eq!(lines[1], Ok(names(&["20\t1", "20\t2", "20\t3"])));
    assert_eq!(lines[2], Ok(Vec::new()));
}
