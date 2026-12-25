//! `ApplyVQSR` copies the genotypes through as the file had them, and reads the recal file as the
//! traversal reaches it.
//!
//! `ApplyVQSR.apply` sets INFO and FILTER only, and the reference's writer copies an unparsed
//! genotype block as text: `05` stays `05`, and neither an FT missing from the header nor a sample
//! with too many keys is refused. The expected lines are GATK 4.7.0.0's, measured on these inputs.

const RECAL: &str = "##fileformat=VCFv4.2
##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">
##INFO=<ID=NEGATIVE_TRAIN_SITE,Number=0,Type=Flag,Description=\"n\">
##INFO=<ID=POSITIVE_TRAIN_SITE,Number=0,Type=Flag,Description=\"p\">
##INFO=<ID=VQSLOD,Number=1,Type=Float,Description=\"v\">
##INFO=<ID=culprit,Number=1,Type=String,Description=\"c\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t10\t.\tA\tC\t.\t.\tEND=10;VQSLOD=8.5;culprit=QD
chr1\t20\t.\tA\tG\t.\t.\tEND=20;NEGATIVE_TRAIN_SITE;VQSLOD=-3.9295;culprit=DP
chr1\t30\t.\tC\tT\t.\t.\tEND=30;POSITIVE_TRAIN_SITE;VQSLOD=1.25;culprit=MQ
";

const TRANCHES: &str = "# Variant quality score tranches file
# Version number 5
targetTruthSensitivity,numKnown,numNovel,knownTiTv,novelTiTv,minVQSLod,filterName,model,accessibleTruthSites,callsAtTruthSites,truthSensitivity
90.00,10,1,2.3467,1.1875,7.7851,VQSRTrancheSNP0.00to90.00,SNP,100,90,0.9000
99.00,20,2,2.3504,1.9044,2.9977,VQSRTrancheSNP90.00to99.00,SNP,100,99,0.9900
100.00,30,3,2.3504,1.9044,-5.0,VQSRTrancheSNP99.00to100.00,SNP,100,100,1.0000
";

const INPUT: &str = "##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:GQ:DP\t0/1:05:3\t./.:.:.
chr1\t20\t.\tA\tG\t50\t.\tDP=5\tGT:GQ:DP\t0/1:99:3:7\t0|1
chr1\t30\t.\tC\tT\t50\t.\tDP=5\tGT:GQ:FT\t0/1:07:LowGQ\t0/1:99:.
";

const WRITTEN: [&str; 3] = [
    "chr1\t10\t.\tA\tC\t50\tPASS\tDP=5;VQSLOD=8.50;culprit=QD\tGT:GQ:DP\t0/1:05:3\t./.:.:.",
    "chr1\t20\t.\tA\tG\t50\tVQSRTrancheSNP99.00to100.00\tDP=5;NEGATIVE_TRAIN_SITE;VQSLOD=-3.930e+00;culprit=DP\tGT:GQ:DP\t0/1:99:3:7\t0|1",
    "chr1\t30\t.\tC\tT\t50\tVQSRTrancheSNP99.00to100.00\tDP=5;POSITIVE_TRAIN_SITE;VQSLOD=1.25;culprit=MQ\tGT:GQ:FT\t0/1:07:LowGQ\t0/1:99:.",
];

#[test]
fn the_genotypes_are_copied_through() {
    let dir = std::env::temp_dir().join("gatk-cli-apply-vqsr-lazy");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    // Named `.vcf` so the port's IndexFeatureFile picks the codec; the reference reads the content.
    std::fs::write(path("in.recal.vcf"), RECAL).expect("the recal file");
    std::fs::write(path("in.tranches"), TRANCHES).expect("the tranches");
    std::fs::write(path("in.vcf"), INPUT).expect("the input");
    let indexed = gatk_cli::run(&[
        "IndexFeatureFile".to_string(),
        "-I".to_string(),
        path("in.recal.vcf"),
    ]);
    assert_eq!(indexed.status, 0, "{}", indexed.stderr);
    let args: Vec<String> = [
        "ApplyVQSR",
        "-V",
        &path("in.vcf"),
        "--recal-file",
        &path("in.recal.vcf"),
        "--tranches-file",
        &path("in.tranches"),
        "--truth-sensitivity-filter-level",
        "99.0",
        "-mode",
        "SNP",
        "-O",
        &path("out.vcf"),
    ]
    .iter()
    .map(|arg| arg.to_string())
    .collect();
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    let written: Vec<String> = std::fs::read_to_string(path("out.vcf"))
        .expect("the output")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect();
    assert_eq!(written, WRITTEN);
}
