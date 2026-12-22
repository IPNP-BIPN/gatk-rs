//! MarkDuplicatesSpark and CompareDuplicatesSpark on reads whose summary is easy to get wrong.
//! Every expected answer was measured in gatk-rs-oracle:4.7.0.0.

const HEADER: &str =
    "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@RG\tID:g1\tSM:s\tLB:l1\n";

/// The names and flags `MarkDuplicatesSpark` writes for these reads.
fn marked(case: &str, reads: &str, more: &[&str]) -> Vec<(String, u16)> {
    let dir = scratch(case);
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    std::fs::write(path("in.sam"), format!("{HEADER}{reads}")).expect("the input");
    let (input, output) = (path("in.sam"), path("out.sam"));
    let mut args = vec!["MarkDuplicatesSpark", "-I", &input, "-O", &output];
    args.extend(more);
    let args: Vec<String> = args.into_iter().map(str::to_string).collect();
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
    let written = std::fs::read_to_string(&output).expect("the output");
    let _ = std::fs::remove_dir_all(&dir);
    written
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let mut fields = line.split('\t');
            let name = fields.next().expect("a name").to_string();
            (
                name,
                fields.next().expect("flags").parse().expect("a number"),
            )
        })
        .collect()
}

fn scratch(case: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-marks-{case}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

fn names(answers: &[(&str, u16)]) -> Vec<(String, u16)> {
    answers.iter().map(|(n, f)| (n.to_string(), *f)).collect()
}

#[test]
fn a_mate_with_no_place_is_unmapped_whatever_its_flag() {
    let reads = "a\t65\tchr1\t1000\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n\
                 b\t65\tchr1\t1000\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:g1\n";
    assert_eq!(marked("mate", reads, &[]), names(&[("a", 65), ("b", 1089)]));
}

#[test]
fn a_read_with_no_place_is_unmapped_whatever_its_flag() {
    // Neither asked for its read group nor counted as a third primary of its name.
    let reads = "p\t65\tchr1\t1000\t60\t10M\t=\t1200\t210\tACGTACGTAC\t??????????\tRG:Z:g1\n\
                 p\t145\tchr1\t1200\t60\t10M\t=\t1000\t-210\tACGTACGTAC\t??????????\tRG:Z:g1\n\
                 p\t65\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t??????????\n";
    let expected = names(&[("p", 65), ("p", 145), ("p", 65)]);
    assert_eq!(marked("read", reads, &[]), expected);
}

#[test]
fn the_flow_quality_sum_sees_the_flow_tags() {
    let flow = "RG:Z:g1\ttp:B:c,0,0,0,0,0,0,0,0,0,0";
    let reads = format!(
        "plainbest\t0\tchr1\t1000\t60\t10M\t*\t0\t0\tAAAACCCCGG\t/III/III/I\t{flow}\n\
         flowbest\t0\tchr1\t1000\t60\t10M\t*\t0\t0\tAAAACCCCGG\t5555555555\t{flow}\n"
    );
    let strategy = [
        "--flow-quality-sum-strategy",
        "true",
        "--single-end-reads-end-position-significant",
        "true",
    ];
    let expected = names(&[("flowbest", 0), ("plainbest", 1024)]);
    assert_eq!(marked("flow", &reads, &strategy), expected);
}

#[test]
fn a_name_longer_than_a_byte_can_count_is_compared_whole() {
    let dir = scratch("name");
    let input = dir.join("in.sam").to_string_lossy().to_string();
    // 200 bytes of the file, more of the text they are read into.
    let mut sam = HEADER.as_bytes().to_vec();
    sam.extend([0xC3; 200]);
    sam.extend(b"\t1024\tchr1\t1000\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n");
    std::fs::write(&input, sam).expect("the input");
    let args = ["CompareDuplicatesSpark", "-I", &input, "-I2", &input].map(str::to_string);
    let outcome = gatk_cli::run(&args);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert!(outcome.stdout.contains("EQUAL: 1\n"), "{}", outcome.stdout);
}

/// GATK reads SAM text as leniently as it is told, `SILENT` unless told, and Disq guesses at the
/// first record of a BAM alone: the reads after one with no place are not lost.
#[test]
fn a_sam_input_keeps_every_read_whatever_comes_first() {
    let dir = scratch("sam");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let reads = "x\t65\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n\
                 y\t0\tchr1\t1000\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n";
    std::fs::write(path("in.sam"), format!("{HEADER}{reads}")).expect("the input");
    for tool in ["CountReadsSpark", "CountReads"] {
        let (input, output) = (path("in.sam"), path("count"));
        let filter = "--disable-tool-default-read-filters";
        let args = [tool, "-I", &input, "-O", &output, filter].map(str::to_string);
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 0, "{tool}: {}", outcome.stderr);
        let count = std::fs::read_to_string(&output).expect("the count");
        assert_eq!(count.trim(), "2", "{tool}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
