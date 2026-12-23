//! A Spark tool writes the header `GATKSparkTool.createHeaderMerger` makes of its one input: `@RG`
//! and `@PG` in the order of their ids, `GO` set to `none`. Measured in gatk-rs-oracle:4.7.0.0.

const SAM: &str = "@HD\tVN:1.5\tSO:coordinate\tGO:query
@SQ\tSN:chr2\tLN:1000
@SQ\tSN:chr1\tLN:2000
@RG\tID:z\tSM:s1
@RG\tID:a\tSM:s1
@PG\tID:samtools\tPN:samtools
@PG\tID:bwa\tPN:bwa\tPP:samtools
@CO\tsecond
@CO\tfirst
r0\t0\tchr2\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:z
";

#[test]
fn a_spark_tool_writes_its_input_s_header_merged() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-merged-header-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    std::fs::write(path("in.sam"), SAM).expect("the input");
    for tool in ["PrintReadsSpark", "SortSamSpark"] {
        let (input, output) = (path("in.sam"), path("out.sam"));
        let args = [tool, "-I", &input, "-O", &output].map(str::to_string);
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 0, "{tool}: {}", outcome.stderr);
        let written = std::fs::read_to_string(&output).expect("the output");
        let header: Vec<&str> = written.lines().filter(|l| l.starts_with('@')).collect();
        assert_eq!(
            header,
            [
                "@HD\tVN:1.6\tGO:none\tSO:coordinate",
                "@SQ\tSN:chr2\tLN:1000",
                "@SQ\tSN:chr1\tLN:2000",
                "@RG\tID:a\tSM:s1",
                "@RG\tID:z\tSM:s1",
                "@PG\tID:bwa\tPN:bwa\tPP:samtools",
                "@PG\tID:samtools\tPN:samtools",
                "@CO\tsecond",
                "@CO\tfirst",
            ],
            "{tool}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
