//! `VariantFiltration` with site expressions only leaves the genotypes as the file had them.
//!
//! The reference's `filter` rebuilds the genotypes only for a genotype expression or
//! `--set-filtered-genotype-to-no-call`, and its writer copies an unparsed block as text: `05`
//! stays `05`, the FORMAT order stays the input's, and neither an FT missing from the header nor
//! a sample with too many keys is refused. The expected lines are GATK 4.7.0.0's, measured.

const INPUT: &str = "##fileformat=VCFv4.2
##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"x\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"x\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t10\t.\tA\tC\t50\t.\tExcessHet=60.0;DP=5\tGT:GQ:DP:PL\t0/1:05:3:10,0,20\t./.:.:.:.
chr1\t20\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:DP\t0/1:99:3\t0|1
chr1\t30\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:FT\t0/1:07:LowGQ\t0/1:99:.
";

const WRITTEN: [&str; 3] = [
    "chr1\t10\t.\tA\tC\t50\tExcessHet\tDP=5;ExcessHet=60.0\tGT:GQ:DP:PL\t0/1:05:3:10,0,20\t./.:.:.:.",
    "chr1\t20\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:GQ:DP\t0/1:99:3\t0|1",
    "chr1\t30\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:GQ:FT\t0/1:07:LowGQ\t0/1:99:.",
];

fn filtered(case: &str, extra: &[&str]) -> Vec<String> {
    let dir = std::env::temp_dir().join(format!("gatk-cli-variant-filtration-lazy-{case}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let input = dir.join("in.vcf").to_string_lossy().to_string();
    std::fs::write(&input, INPUT).expect("the input");
    let indexed = gatk_cli::run(&[
        "IndexFeatureFile".to_string(),
        "-I".to_string(),
        input.clone(),
    ]);
    assert_eq!(indexed.status, 0, "{}", indexed.stderr);
    let output = dir.join("out.vcf").to_string_lossy().to_string();
    let mut args: Vec<String> = [
        "VariantFiltration",
        "--filter-expression",
        "ExcessHet > 54.69",
        "--filter-name",
        "ExcessHet",
        "-V",
        &input,
        "-O",
        &output,
    ]
    .iter()
    .map(|arg| arg.to_string())
    .collect();
    args.extend(extra.iter().map(|arg| arg.to_string()));
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    std::fs::read_to_string(&output)
        .expect("the output")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

#[test]
fn site_expressions_copy_the_genotypes_through() {
    assert_eq!(filtered("whole", &[]), WRITTEN);
}

#[test]
fn an_interval_reaches_only_its_records() {
    assert_eq!(filtered("interval", &["-L", "chr1:15-25"]), WRITTEN[1..2]);
}
