//! LeftAlignAndTrimVariants `--split-multi-allelics` over Mutect2-shaped records, whose genotypes
//! carry FORMAT AF and so go through `splitSomaticVariantContextToBiallelics`.
//!
//! `tests/data/laatv_somatic/som.gatk-4.7.0.0.vcf` is GATK 4.7.0.0's output on `som.vcf` (pinned
//! oracle image), without its `##GATKCommandLine`, `##source` and `##reference` lines. The input
//! covers: a two-alternate record with an allele-specific filter on one alternate; three
//! alternates, one with two filters, on a PASS record; a biallelic record; and a three-base indel
//! with RPA (Number=R) and STR, trimmed after the split.

fn data(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/laatv_somatic")
        .join(name)
        .to_string_lossy()
        .to_string()
}

fn run(input: &str, output: &std::path::Path) -> gatk_cli::Outcome {
    gatk_cli::run(&[
        "LeftAlignAndTrimVariants".to_string(),
        "-R".to_string(),
        data("ref.fasta"),
        "-V".to_string(),
        data(input),
        "-O".to_string(),
        output.to_string_lossy().to_string(),
        "--split-multi-allelics".to_string(),
        "--create-output-variant-index".to_string(),
        "false".to_string(),
    ])
}

#[test]
fn somatic_records_split_as_gatk_splits_them() {
    let dir = std::env::temp_dir().join("gatk-cli-laatv-somatic");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let output = dir.join("out.vcf");
    let outcome = run("som.vcf", &output);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    let written: String = std::fs::read_to_string(&output)
        .expect("the output")
        .lines()
        .filter(|line| {
            !line.starts_with("##GATKCommandLine")
                && !line.starts_with("##source")
                && !line.starts_with("##reference")
        })
        .map(|line| format!("{line}\n"))
        .collect();
    let expected = std::fs::read_to_string(data("som.gatk-4.7.0.0.vcf")).expect("the golden");
    assert_eq!(written, expected);
}

/// No `AS_SB_TABLE`: `new IndexRange(1, 0)` is GATK's refusal, at exit three.
#[test]
fn a_somatic_record_without_as_sb_table_is_refused_as_gatk_refuses_it() {
    let dir = std::env::temp_dir().join("gatk-cli-laatv-somatic-nosb");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let outcome = run("som_nosb.vcf", &dir.join("out.vcf"));
    assert_eq!(outcome.status, 3);
    assert!(
        outcome
            .stderr
            .contains("java.lang.IllegalArgumentException: the range size cannot be negative"),
        "{}",
        outcome.stderr
    );
}
