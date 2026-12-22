//! `VariantEval` and `AlleleFrequencyQC` given reads (`--input`).
//!
//! `VariantEval.getPluginDescriptors()` answers an empty list, so the read-filter descriptor is
//! never registered, and `MultiVariantWalker.traverse` dies on it in `makeReadFilter()` as soon as
//! the tool has reads. GATK 4.7.0.0 exits 3 with that `NullPointerException` on any `--input`
//! (CI fuzz run 49776438188), and without one it writes the report.

const NPE: &str = "java.lang.NullPointerException: Cannot invoke \
    \"org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor.\
    getMergedCountingReadFilter(htsjdk.samtools.SAMFileHeader)\" because \"readFilterPlugin\" is null";

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir()
        .join("gatk-cli-variant-eval-reads")
        .join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let fasta = format!(">chr1\n{}\n", "A".repeat(60));
    std::fs::write(dir.join("ref.fasta"), &fasta).expect("the reference");
    std::fs::write(dir.join("ref.fasta.fai"), "chr1\t60\t6\t60\t61\n").expect("the index");
    std::fs::write(dir.join("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:60\n")
        .expect("the dictionary");
    std::fs::write(
        dir.join("eval.vcf"),
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##contig=<ID=chr1,length=60>\n\
         ##sampleAlias=NA12878\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n\
         chr1\t10\t.\tA\tC\t100\tPASS\t.\tGT\t0/1\n",
    )
    .expect("the evals");
    // A header and no read: the NPE comes before the first one is asked for.
    let mut header = htsjdk_bam::header::SamHeader::default();
    header
        .sequences
        .push(htsjdk_bam::header::SequenceRecord::new("chr1", 60));
    let bam = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("the header")
        .finish()
        .expect("the BAM");
    std::fs::write(dir.join("reads.bam"), bam).expect("the reads");
    dir
}

fn run(tool: &str, dir: &std::path::Path, reads: bool) -> gatk_cli::Outcome {
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let mut args = vec![
        tool.to_string(),
        "--eval".to_string(),
        path("eval.vcf"),
        "--reference".to_string(),
        path("ref.fasta"),
        "--output".to_string(),
        path("out.txt"),
    ];
    if reads {
        args.extend(["--input".to_string(), path("reads.bam")]);
    }
    gatk_cli::run(&args)
}

#[test]
fn reads_reach_the_null_read_filter_descriptor() {
    for tool in ["VariantEval", "AlleleFrequencyQC"] {
        let dir = scratch(tool);
        let outcome = run(tool, &dir, true);
        assert_eq!(outcome.status, 3, "{tool}: {}", outcome.stderr);
        assert!(outcome.stderr.contains(NPE), "{tool}: {}", outcome.stderr);
        assert!(!dir.join("out.txt").exists(), "{tool}");
    }
}

#[test]
fn without_reads_the_report_is_written() {
    let dir = scratch("no-reads");
    let outcome = run("VariantEval", &dir, false);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert!(dir.join("out.txt").exists());
}
