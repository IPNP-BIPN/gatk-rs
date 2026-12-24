//! `GenotypeGVCFs --input-is-somatic` on one site with four alternates, the record GATK 4.7.0.0
//! wrote for it (gatk-rs-oracle:4.7.0.0, the same input on MT:73 of b37).
//!
//! G fails the TLOD threshold, and `--max-alternate-alleles 2` then cuts C, T and AG to two.
//! GATK ranks them by the scores of the record's alleles at their positions in the kept list, so it
//! keeps T and AG and drops C, whose TLOD is the highest: broadinstitute/gatk#9645. The port keeps
//! the same calls until that fix ships.
//!
//! It gives the record no rsID with `--dbsnp`: `regenotypeSomaticVC` does not annotate.

fn scratch() -> std::path::PathBuf {
    let dir = std::env::temp_dir().join("gatk-cli-genotype-gvcfs-somatic");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

#[test]
fn the_max_alternate_cut_keeps_what_gatk_4_7_keeps() {
    let dir = scratch();
    std::fs::write(dir.join("reference.fasta"), ">chr1\nACGTACGTACGTACGTACGT\n").expect("fasta");
    std::fs::write(dir.join("reference.fasta.fai"), "chr1\t20\t6\t20\t21\n").expect("index");
    std::fs::write(
        dir.join("reference.dict"),
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:20\n",
    )
    .expect("dictionary");
    let input = dir.join("four_alts.g.vcf");
    std::fs::write(
        &input,
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n\
         ##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fractions\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=TLOD,Number=A,Type=Float,Description=\"Tumor LOD\">\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
         ##contig=<ID=chr1,length=20>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
         chr1\t1\t.\tA\tG,C,T,AG,<NON_REF>\t.\tPASS\tDP=100\tGT:AD:AF:DP:TLOD\t\
         ./.:40,5,25,10,20,0:0.050,0.250,0.100,0.200,0.00:100:1.00,30.00,10.00,20.00,-1.00\n",
    )
    .expect("the input");
    let dbsnp = dir.join("dbsnp.vcf").to_string_lossy().into_owned();
    std::fs::write(
        &dbsnp,
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=20>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t1\trs1\tA\tT\t.\t.\t.\n",
    )
    .expect("the known sites");
    let index = ["IndexFeatureFile", "-I", &dbsnp].map(String::from);
    assert_eq!(gatk_cli::run(&index).status, 0);
    let output = dir.join("out.vcf");
    let args = [
        "GenotypeGVCFs",
        "-V",
        &input.to_string_lossy(),
        "-O",
        &output.to_string_lossy(),
        "-R",
        &dir.join("reference.fasta").to_string_lossy(),
        "--input-is-somatic",
        "true",
        "--max-alternate-alleles",
        "2",
    ]
    .map(String::from);
    for args in [
        args.to_vec(),
        [&args[..], &["--dbsnp".into(), dbsnp]].concat(),
    ] {
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 0, "{}", outcome.stderr);
        let written = std::fs::read_to_string(&output).expect("the output");
        let records: Vec<&str> = written.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(
            records,
            ["chr1\t1\t.\tA\tT,AG\t.\tPASS\tDP=100\tGT:AD:AF:DP:TLOD\t0/./1/2:40,10,20:0.100,0.200:100:10.00,20.00"]
        );
    }
}
