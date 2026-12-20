//! EvaluateInfoFieldConcordance drops filtered and symbolic-or-SV records on both sides, and pairs
//! two records at one locus only when they share the reference and eval holds truth's first
//! alternate.
//!
//! `tests/data/evaluate_info_field_concordance_filters/summary.gatk-4.7.0.0.table` is GATK
//! 4.7.0.0's table (pinned oracle image) for `eval.vcf` against `truth.vcf`. Of six sites only the
//! one at 100 counts: 200 has another alternate, 300 is an insertion of 160 bases, 400 is filtered
//! in truth, 500 in eval, and 600 is symbolic. The port counted five of them before.

fn data(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/evaluate_info_field_concordance_filters")
        .join(name)
        .to_string_lossy()
        .to_string()
}

#[test]
fn only_unfiltered_non_sv_matching_records_count() {
    let dir = std::env::temp_dir().join("gatk-cli-eifc-filters");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let summary = dir.join("summary.table");
    let args: Vec<String> = [
        "EvaluateInfoFieldConcordance",
        "--evaluation",
        &data("eval.vcf"),
        "--truth",
        &data("truth.vcf"),
        "--eval-info-key",
        "QD",
        "--truth-info-key",
        "QD",
        "--summary",
        &summary.to_string_lossy(),
    ]
    .map(String::from)
    .to_vec();
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert_eq!(
        std::fs::read_to_string(&summary).expect("the summary"),
        std::fs::read_to_string(data("summary.gatk-4.7.0.0.table")).expect("GATK's summary")
    );
}
