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

/// A line `BEDCodec` refuses ends the run; it is not a feature less.
#[test]
fn a_track_with_a_malformed_line_is_refused() {
    let dir = std::env::temp_dir().join("gatk-cli-annotate-intervals-malformed-track");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let track = dir.join("map.bed").to_string_lossy().to_string();
    let text = std::fs::read_to_string(data("map.bed")).expect("the track");
    std::fs::write(&track, text.replace("\t40\t", "\t4x\t")).expect("the spoilt track");
    std::fs::copy(data("map.bed.idx"), format!("{track}.idx")).expect("its index");
    let args = [
        "AnnotateIntervals",
        "-R",
        &data("ref.fasta"),
        "-L",
        "chr1:1-12",
        "--interval-merging-rule",
        "OVERLAPPING_ONLY",
        "--mappability-track",
        &track,
        "-O",
        &dir.join("out.tsv").to_string_lossy(),
    ]
    .map(str::to_string);
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 3, "{}", outcome.stderr);
    let refusal = "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing \
                   LineIteratorImpl(SynchronousLineReader) just after record at: chr1:21-30, \
                   for input source: ";
    assert!(outcome.stderr.contains(refusal), "{}", outcome.stderr);
    let cause = "\nCaused by: java.lang.NumberFormatException: For input string: ";
    assert!(outcome.stderr.contains(cause), "{}", outcome.stderr);
}

/// A track is a `FeatureInput<BEDFeature>`: a file that another codec claims is refused by its type.
#[test]
fn a_track_that_is_no_bed_is_refused() {
    let track = std::env::temp_dir().join("gatk-cli-annotate-intervals-track.interval_list");
    let text = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\nchr1\t5\t10\t+\t.\n";
    std::fs::write(&track, text).expect("the track");
    let track = track.to_string_lossy();
    let args = [
        "AnnotateIntervals",
        "-R",
        &data("ref.fasta"),
        "-L",
        "chr1:1-12",
        "--interval-merging-rule",
        "OVERLAPPING_ONLY",
        "--segmental-duplication-track",
        &track,
        "-O",
        &format!("{track}.tsv"),
    ]
    .map(str::to_string);
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 2, "{}", outcome.stderr);
    let refusal = "is of the wrong type. It should contain Features of type BEDFeature, but \
                   instead contains Features of type(s): [Interval]";
    assert!(outcome.stderr.contains(refusal), "{}", outcome.stderr);
}

/// Each feature of a track is placed on the dictionary, whether an interval asks for it or not.
#[test]
fn a_track_with_a_feature_that_has_no_place_is_refused() {
    let dir = std::env::temp_dir().join("gatk-cli-annotate-intervals-no-place");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let text = std::fs::read_to_string(data("map.bed")).expect("the track");
    for (spoilt, refusal) in [
        (
            text.replace("chr1\t40\t45", "chr1\t40\t39"),
            "Parameters to GenomeLocParser are incorrect:The stop position 39 is less than start \
             41 in contig chr1",
        ),
        (
            text.replace("chr1\t40", "chr9\t40"),
            "Contig chr9 given as location, but this contig isn't present in the Fasta sequence \
             dictionary",
        ),
    ] {
        let track = dir.join("map.bed").to_string_lossy().to_string();
        std::fs::write(&track, spoilt).expect("the spoilt track");
        std::fs::copy(data("map.bed.idx"), format!("{track}.idx")).expect("its index");
        let mut args = vec!["AnnotateIntervals".to_string(), "-R".to_string()];
        args.push(data("ref.fasta"));
        args.extend(["-L", "chr1:1-12", "--interval-merging-rule"].map(String::from));
        args.extend(["OVERLAPPING_ONLY", "--mappability-track", &track, "-O"].map(String::from));
        args.push(dir.join("out.tsv").to_string_lossy().to_string());
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 2, "{}", outcome.stderr);
        let refusal = format!("Badly formed genome unclippedLoc: {refusal}");
        assert!(outcome.stderr.contains(&refusal), "{}", outcome.stderr);
    }
}
