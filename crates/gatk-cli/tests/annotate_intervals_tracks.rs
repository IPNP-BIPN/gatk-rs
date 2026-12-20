//! AnnotateIntervals with `--mappability-track` and `--segmental-duplication-track`.
//!
//! `tests/data/annotate_intervals_tracks/both.gatk-4.7.0.0.tsv` is GATK 4.7.0.0's table (pinned
//! oracle image) for four intervals over `map.bed` (scored, one feature unscored) and `segdup.bed`
//! (unscored, two touching features). The `.idx` files are GATK's `IndexFeatureFile` output. The
//! segmental-duplication feature `5-10` inside `1-12` counts four bases, not five: GATK's overlap
//! drops each feature's last base.

fn data(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/annotate_intervals_tracks")
        .join(name)
        .to_string_lossy()
        .to_string()
}

#[test]
fn both_tracks_annotate_as_gatk_does() {
    let dir = std::env::temp_dir().join("gatk-cli-annotate-intervals-tracks");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let output = dir.join("out.tsv");
    let mut args: Vec<String> = ["AnnotateIntervals", "-R"].map(String::from).to_vec();
    args.push(data("ref.fasta"));
    for interval in ["chr1:1-12", "chr1:13-25", "chr1:26-60", "chr1:61-200"] {
        args.extend(["-L".to_string(), interval.to_string()]);
    }
    args.extend([
        "--interval-merging-rule".to_string(),
        "OVERLAPPING_ONLY".to_string(),
        "--mappability-track".to_string(),
        data("map.bed"),
        "--segmental-duplication-track".to_string(),
        data("segdup.bed"),
        "-O".to_string(),
        output.to_string_lossy().to_string(),
    ]);
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert_eq!(
        std::fs::read_to_string(&output).expect("the output"),
        std::fs::read_to_string(data("both.gatk-4.7.0.0.tsv")).expect("the golden")
    );
}
