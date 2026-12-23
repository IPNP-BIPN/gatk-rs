//! `CalculateGenotypePosteriors` takes a supporting record at the driving record's contig AND
//! start: `featureContext.getValues(supportVariants)` queries the driving record's own locus, then
//! keeps the same start. Two contigs, a record at position 100 on each, and supporting records at
//! position 100 of the second contig only (or elsewhere): only chr2:100 gets the priors.
//!
//! The expected records are GATK 4.7.0.0's, run on these same inputs (indexed with
//! `IndexFeatureFile`, which GATK requires of a supporting callset).

const HEADER: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">\n\
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n\
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">\n\
##contig=<ID=chr1,length=1000>\n\
##contig=<ID=chr2,length=1000>\n";

fn run(dir: &std::path::Path, supporting_at: &str) -> Vec<String> {
    let driving = dir.join("in.vcf");
    std::fs::write(
        &driving,
        format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             chr1\t100\t.\tA\tG\t50\t.\t.\tGT:PL\t0/1:30,0,30\n\
             chr2\t100\t.\tA\tG\t50\t.\t.\tGT:PL\t0/1:30,0,30\n"
        ),
    )
    .unwrap();
    let support = dir.join("support.vcf");
    std::fs::write(
        &support,
        format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             {supporting_at}\t.\tA\tG\t50\t.\tAC=900;AN=1000\n"
        ),
    )
    .unwrap();
    let index = [
        "IndexFeatureFile".into(),
        "-I".into(),
        support.display().to_string(),
    ];
    assert_eq!(gatk_cli::run(&index).status, 0);
    let output = dir.join("out.vcf");
    let ran = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(["CalculateGenotypePosteriors", "-V"])
        .arg(&driving)
        .arg("--supporting-callsets")
        .arg(&support)
        .arg("-O")
        .arg(&output)
        .args([
            "--add-output-vcf-command-line",
            "false",
            "--create-output-variant-index",
            "false",
        ])
        .output()
        .unwrap();
    assert!(
        ran.status.success(),
        "{}",
        String::from_utf8_lossy(&ran.stderr)
    );
    std::fs::read_to_string(&output)
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("cgp-contigs-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

const NO_PRIOR: &str = "AC=1;AF=0.500;AN=2;PG=0,0,0\tGT:GQ:PL:PP\t0/1:30:30,0,30:30,0,30";
const PRIOR: &str = "AC=1;AF=0.500;AN=2;PG=19,6,0\tGT:GQ:PL:PP\t0/1:24:30,0,30:42,0,24";

#[test]
fn a_supporting_record_on_another_contig_at_the_same_start_is_not_used() {
    assert_eq!(
        run(&scratch("same-start"), "chr2\t100"),
        [
            format!("chr1\t100\t.\tA\tG\t50\t.\t{NO_PRIOR}"),
            format!("chr2\t100\t.\tA\tG\t50\t.\t{PRIOR}"),
        ]
    );
}

#[test]
fn a_supporting_record_elsewhere_is_used_by_neither() {
    assert_eq!(
        run(&scratch("elsewhere"), "chr2\t500"),
        [
            format!("chr1\t100\t.\tA\tG\t50\t.\t{NO_PRIOR}"),
            format!("chr2\t100\t.\tA\tG\t50\t.\t{NO_PRIOR}"),
        ]
    );
}
