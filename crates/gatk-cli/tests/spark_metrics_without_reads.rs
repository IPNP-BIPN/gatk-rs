//! The Spark metrics tools whose reads are optional to the parser, run with none: GATK lets the
//! command line through and `getReads` fails on the null header, where a tool that requires its
//! reads is refused by the parser. Found by the differential fuzzer.

fn run(args: &[&str]) -> gatk_cli::Outcome {
    gatk_cli::run(&args.iter().map(|arg| arg.to_string()).collect::<Vec<_>>())
}

#[test]
fn optional_reads_fail_on_the_null_header() {
    for tool in [
        "MeanQualityByCycleSpark",
        "QualityScoreDistributionSpark",
        "CollectBaseDistributionByCycleSpark",
    ] {
        let ran = run(&[tool, "--output", "never-written.txt"]);
        assert_eq!(ran.status, 3, "{tool}: {}", ran.stderr);
        assert!(
            ran.stderr
                .contains("java.lang.IllegalArgumentException: Null object is not allowed here."),
            "{tool}: {}",
            ran.stderr
        );
    }
}

#[test]
fn required_reads_are_still_refused_by_the_parser() {
    let ran = run(&["CountReadsSpark"]);
    assert!(
        ran.stderr.contains("Argument 'input' is required"),
        "{}",
        ran.stderr
    );
}
