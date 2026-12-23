//! `FilterMutectCalls` over one call at a time.
//!
//! A call whose strands are deeper than sixty-one reads (htsjdk-rs#314): the strand artifact
//! filter weighs each strand with `CombinatoricsUtils.binomialCoefficientLog`, which jmath refused
//! past n = 61 until htsjdk-rs#314 took the gcd-splitting arm Commons Math takes there. Jmath's log
//! answers 67 and up through doubles, so the refusal was a strand of 62 to 66 reads: this call has
//! 64 on each. The run was refused; it must be accepted.

fn scratch(case: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-filter-mutect-calls-{case}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

const HEADER: &str = "##fileformat=VCFv4.2\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n\
##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fractions\">\n\
##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"Allele-specific forward/reverse read counts\">\n\
##INFO=<ID=ECNT,Number=1,Type=Integer,Description=\"Events in haplotype\">\n\
##INFO=<ID=ECNTH,Number=A,Type=Integer,Description=\"Events in best haplotype\">\n\
##INFO=<ID=CONTQ,Number=1,Type=Integer,Description=\"Phred-scaled qualities that alt allele are not due to contamination\">\n\
##INFO=<ID=GERMQ,Number=1,Type=Integer,Description=\"Phred-scaled quality that alt alleles are not germline variants\">\n\
##INFO=<ID=SEQQ,Number=1,Type=Integer,Description=\"Phred-scaled quality that alt alleles are not sequencing errors\">\n\
##INFO=<ID=STRANDQ,Number=1,Type=Integer,Description=\"Phred-scaled quality of strand bias artifact\">\n\
##INFO=<ID=MBQ,Number=R,Type=Integer,Description=\"Median base quality\">\n\
##INFO=<ID=MFRL,Number=R,Type=Integer,Description=\"Median fragment length\">\n\
##INFO=<ID=MMQ,Number=R,Type=Integer,Description=\"Median mapping quality\">\n\
##INFO=<ID=MPOS,Number=A,Type=Integer,Description=\"Median distance from end of read\">\n\
##INFO=<ID=NALOD,Number=A,Type=Float,Description=\"Normal artifact log odds\">\n\
##INFO=<ID=NLOD,Number=A,Type=Float,Description=\"Normal log odds\">\n\
##INFO=<ID=POPAF,Number=A,Type=Float,Description=\"Population allele frequency\">\n\
##INFO=<ID=TLOD,Number=A,Type=Float,Description=\"Tumor log odds\">\n\
##contig=<ID=chr1,length=1000>\n\
##normal_sample=normal\n\
##tumor_sample=tumor\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\tnormal\n";

const DEEP: &str = "chr1\t100\t.\tA\tC\t.\t.\tAS_SB_TABLE=43,42|21,22;ECNT=1;MBQ=30,30;MFRL=300,300;MMQ=60,60;MPOS=20;NALOD=2.0;NLOD=5.0;POPAF=6.0;TLOD=30.0\tGT:AD:AF\t0/1:85,43:0.336\t0/0:99,1:0.010\n";

/// The one record `FilterMutectCalls` writes for `call`.
fn filtered(case: &str, call: &str) -> String {
    let dir = scratch(case);
    let bases: String = (0..1000).map(|index| b"ACGT"[index % 4] as char).collect();
    let mut fasta = String::from(">chr1\n");
    for line in bases.as_bytes().chunks(60) {
        fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(dir.join("reference.fasta.fai"), "chr1\t1000\t6\t60\t61\n").expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
    )
    .expect("the dictionary");
    let calls = dir.join("calls.vcf");
    std::fs::write(&calls, format!("{HEADER}{call}")).expect("the calls");
    std::fs::write(
        dir.join("calls.vcf.stats"),
        "statistic\tvalue\ncallable\t1000000.0\n",
    )
    .expect("the stats");
    let output = dir.join("filtered.vcf");

    let path = |path: std::path::PathBuf| path.to_string_lossy().to_string();
    let run = gatk_cli::run(&[
        "FilterMutectCalls".to_string(),
        "-R".to_string(),
        path(dir.join("reference.fasta")),
        "-V".to_string(),
        path(calls),
        "-O".to_string(),
        path(output.clone()),
    ]);
    assert_eq!(run.status, 0, "{}", run.stderr);
    let filtered = std::fs::read_to_string(&output).expect("the filtered calls");
    let record = filtered.lines().find(|line| !line.starts_with('#'));
    record.expect("the call is written").to_string()
}

#[test]
fn a_call_deeper_than_sixty_one_reads_a_strand_is_filtered() {
    let record = filtered("deep-strand", DEEP);
    assert!(record.contains("AS_FilterStatus="), "{record}");
}

/// `ECNTH` holds one count per alternate, and `ClusteredEventsFilter` compares the largest.
#[test]
fn the_events_of_any_alternates_haplotype_are_counted() {
    let call = |counts: &str| {
        format!(
            "chr1\t100\t.\tA\tC,G\t.\t.\tECNT=1;ECNTH={counts};MBQ=30,30,30;MFRL=300,300,300;\
             MMQ=60,60,60;MPOS=20,20;POPAF=6.0,6.0;TLOD=30.0,20.0\tGT:AD:AF\t\
             0/1/2:85,43,30:0.27,0.19\t0/0:99,0,0:0.010,0.010\n"
        )
    };
    let record = filtered("quiet-haplotypes", &call("1,2"));
    assert!(!record.contains("clustered_events"), "{record}");
    let record = filtered("busy-haplotype", &call("1,9"));
    assert!(record.contains("clustered_events"), "{record}");
}
