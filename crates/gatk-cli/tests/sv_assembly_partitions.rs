//! The assembly tools group the contigs' alignments by name over as many partitions as the BAM was
//! read in, and the first partition that fails names the contig refused. The names are GATK
//! 4.7.0.0's own over this BAM of 2,771 bytes, whose filter leaves no primary line.

#[test]
fn the_contig_refused_is_the_first_partitions() {
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let out = std::env::temp_dir().join(format!("sv-assembly-partitions-{}", std::process::id()));
    for (size, block, contig) in [("1", "rdd_23_83", "dup"), ("0", "rdd_23_0", "cpxFour")] {
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(["SvDiscoverFromLocalAssemblyContigAlignmentsSpark", "-I"])
            .arg(data.join("sv_assembly_partitions/contigs.bam"))
            .arg("-R")
            .arg(data.join("calibrate_dragstr_parallel/reference.fasta"))
            .arg("-O")
            .arg(&out)
            .args(["--disable-sequence-dictionary-validation", "true"])
            .args(["--disable-tool-default-read-filters", "true"])
            .args(["--inverted-read-filter", "PrimaryLineReadFilter"])
            .args(["--bam-partition-size", size])
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(3), "{log}");
        let refusal = format!("no primary alignment for read {contig}");
        assert!(log.contains(&refusal) && log.contains(block), "{log}");
    }
}
