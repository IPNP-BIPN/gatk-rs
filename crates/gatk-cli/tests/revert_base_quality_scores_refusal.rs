//! `RevertBaseQualityScores` refusing a read part way through a BAM output.
//!
//! GATK 4.7.0.0 closes its writer on the way out of the failed traversal (`GATKTool.doWork` runs
//! `closeTool`), so the BAM holds the header and the reads before the refused one, reverted, and
//! the `.bai` is written. Measured on this input with the arm64 oracle image: exit 2, the message
//! below, `out.bam` holding `r1` and `r2` with their `OQ` as qualities, and `out.bai`.

/// Four reads on `chr1`; `r3` has no `OQ`, so the run stops there.
const INPUT: &str = "@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:chr1\tLN:100000
@RG\tID:rg1\tSM:s1
r1\t0\tchr1\t1001\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\t55555555555555555555\tRG:Z:rg1\tOQ:Z:IIIIIIIIIIIIIIIIIIII
r2\t0\tchr1\t2001\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\t55555555555555555555\tRG:Z:rg1\tOQ:Z:IIIIIIIIIIIIIIIIIIII
r3\t0\tchr1\t3001\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\t55555555555555555555\tRG:Z:rg1
r4\t0\tchr1\t4001\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\t55555555555555555555\tRG:Z:rg1\tOQ:Z:IIIIIIIIIIIIIIIIIIII
";

#[test]
fn a_bam_output_keeps_the_reads_before_the_refusal() {
    let dir = std::env::temp_dir().join("gatk-cli-revert-bqs-refusal");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    std::fs::write(path("in.sam"), INPUT).expect("the input");
    let args: Vec<String> = [
        "RevertBaseQualityScores",
        "-I",
        &path("in.sam"),
        "-O",
        &path("out.bam"),
        "--create-output-bam-index",
    ]
    .iter()
    .map(|arg| arg.to_string())
    .collect();
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 2, "{}", outcome.stderr);
    assert!(
        outcome.stderr.contains(
            "A USER ERROR has occurred: RevertQualityScores can only be applied to SAM/BAM files \
             with original quality scores, caused by read: r3"
        ),
        "{}",
        outcome.stderr
    );
    let bytes = std::fs::read(path("out.bam")).expect("the partial BAM is left");
    let raw = htsjdk_bgzf::read::decompress_all(&bytes).expect("a BGZF file");
    let reads: Vec<(String, Vec<u8>)> = htsjdk_bam::reader::BamReader::new(&raw)
        .expect("a BAM")
        .map(|record| {
            let record = record.expect("a record");
            (record.read_name, record.base_qualities)
        })
        .collect();
    // `I` is Phred+33 for 40: each read's `OQ`, now its qualities.
    let reverted = vec![40u8; 20];
    assert_eq!(
        reads,
        vec![
            ("r1".to_string(), reverted.clone()),
            ("r2".to_string(), reverted)
        ]
    );
    assert!(
        std::path::Path::new(&path("out.bai")).exists(),
        "the index of the reads written"
    );
}
