//! RevertSamSpark with an output map naming a read group the header does not: `headerMap.get(id)`
//! is null and GATK's writer fails on it, in a Spark task when the output is sharded and on the
//! driver when it is not, after the CRAM reference check. Found by the differential fuzzer (run
//! 49776438188); every case below measured in gatk-rs-oracle:4.7.0.0.

#[test]
fn a_group_only_the_map_names_fails_on_its_null_header() {
    let dir = std::env::temp_dir().join("gatk-cli-revert-sam-spark-unknown-group");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("reads.sam");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\n\
         r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\n",
    )
    .unwrap();
    let sort_order = "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSortOrder()\" because \"header\" is null";
    for (case, (extension, sharded, thrown)) in [
        ("bam", "true", "org.apache.spark.SparkException: Job aborted."),
        ("bam", "false", sort_order),
        ("txt", "false", sort_order),
        (
            "sam",
            "false",
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMFileHeader.getAttributes()\" because \"this.mFileHeader\" is null",
        ),
        ("cram", "false", "A reference is required for CRAM input"),
    ]
    .into_iter()
    .enumerate()
    {
        let out = dir.join(format!("case{case}"));
        std::fs::create_dir_all(&out).unwrap();
        let map = out.join("map.tsv");
        std::fs::write(
            &map,
            format!(
                "READ_GROUP_ID\tOUTPUT\nrg1\t{}\nrg2\t{}\n",
                out.join("rg1.bam").display(),
                out.join(format!("rg2.{extension}")).display()
            ),
        )
        .unwrap();
        let args = [
            "RevertSamSpark".to_string(),
            "--input".to_string(),
            sam.display().to_string(),
            "--output-by-readgroup".to_string(),
            "true".to_string(),
            "--output-map".to_string(),
            map.display().to_string(),
            "--sharded-output".to_string(),
            sharded.to_string(),
        ];
        let ran = gatk_cli::run(&args);
        assert_eq!(ran.status, if extension == "cram" { 2 } else { 3 }, "{}", ran.stderr);
        assert!(ran.stderr.contains(thrown), "{extension}: {}", ran.stderr);
    }
}
