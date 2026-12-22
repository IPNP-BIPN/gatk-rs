//! FixVcfHeader writing a BCF: `INDEX_ON_THE_FLY` leaves a Tribble index beside it, and a bare key
//! the input never declared stays the Boolean the codec read, which the String line FixVcfHeader
//! invents for it makes `BCF2Writer` refuse (fuzzer cases, GATK 4.7.0.0).

fn run(input: &str, output: &std::path::Path) -> gatk_cli::Outcome {
    let args = [
        "FixVcfHeader",
        "--INPUT",
        input,
        "--OUTPUT",
        output.to_str().unwrap(),
    ];
    gatk_cli::run(&args.map(String::from))
}

fn vcf(dir: &std::path::Path, body: &str) -> String {
    let path = dir.join("in.vcf");
    std::fs::write(
        &path,
        format!(
            "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##contig=<ID=chr1,length=2000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n{body}"
        ),
    )
    .unwrap();
    path.to_str().unwrap().to_string()
}

#[test]
fn a_bcf_output_is_indexed_and_an_undeclared_flag_is_refused() {
    let dir = std::env::temp_dir().join(format!("fix-vcf-header-bcf-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();

    let declared = vcf(&dir, "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n");
    let out = dir.join("ok.bcf");
    assert_eq!(run(&declared, &out).status, 0);
    assert!(dir.join("ok.bcf.idx").exists(), "the Tribble index");

    let flag = vcf(&dir, "chr1\t100\t.\tA\tG\t50\tPASS\tFLAGX\tGT\t0/1\n");
    let refused = run(&flag, &dir.join("flag.bcf"));
    assert_eq!(refused.status, 3, "{}", refused.stderr);
    assert!(
        refused
            .stderr
            .contains("class java.lang.Boolean cannot be cast to class java.lang.String"),
        "{}",
        refused.stderr
    );
    std::fs::remove_dir_all(&dir).unwrap();
}
