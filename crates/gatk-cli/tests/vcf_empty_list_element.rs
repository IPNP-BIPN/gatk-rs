//! Every GATK writer of VCF puts `.` where an INFO list element is empty (VCF 4.5 section 1;
//! `docs/known-limits.md` section 5), whichever way the tool writes: streamed, whole or by Spark.
//! A key declared `Number=1` is no list, so its commas stay, and a Picard tool keeps its input's.

const VCF: &str = "##fileformat=VCFv4.2
##INFO=<ID=AS_MQ,Number=A,Type=Float,Description=\"mapping quality\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">
##INFO=<ID=t0,Number=1,Type=String,Description=\"base qualities\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tC,G\t50\tPASS\tAS_MQ=57.52,;DP=9;t0=,7@9
chr1\t200\t.\tA\tC,G\t50\tPASS\tDP=9;AS_MQ=,60.00
";

#[test]
fn an_empty_element_is_written_as_a_dot_by_every_kind_of_writer() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-empty-element-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let sequence = "A".repeat(1000);
    std::fs::write(path("ref.fasta"), format!(">chr1\n{sequence}\n")).expect("the reference");
    std::fs::write(path("ref.fasta.fai"), "chr1\t1000\t6\t1000\t1001\n").expect("its index");
    std::fs::write(path("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("its dict");
    std::fs::write(path("in.vcf"), VCF).expect("the input");

    let filled = ["AS_MQ=57.52,.;DP=9;t0=,7@9", "AS_MQ=.,60.00;DP=9"];
    let kept = ["AS_MQ=57.52,;DP=9;t0=,7@9", "AS_MQ=,60.00;DP=9"];
    let gatk = [
        "SelectVariants",
        "VariantFiltration",
        "LeftAlignAndTrimVariants",
        "PrintVariantsSpark",
    ];
    for tool in gatk.into_iter().chain(["SortVcf"]) {
        let (input, reference, output) = (path("in.vcf"), path("ref.fasta"), path("out.vcf"));
        let args = if tool == "SortVcf" {
            vec![tool, "-I", &input, "-O", &output, "--CREATE_INDEX", "false"]
        } else {
            vec![tool, "-V", &input, "-R", &reference, "-O", &output]
        };
        let args: Vec<String> = args.into_iter().map(str::to_string).collect();
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 0, "{tool}: {}", outcome.stderr);
        let written = std::fs::read_to_string(&output).expect("the output");
        let info: Vec<&str> = written
            .lines()
            .filter(|line| !line.starts_with('#'))
            .filter_map(|line| line.split('\t').nth(7))
            .collect();
        assert_eq!(
            info,
            if tool == "SortVcf" { kept } else { filled },
            "{tool}"
        );
        std::fs::remove_file(&output).expect("one output at a time");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
