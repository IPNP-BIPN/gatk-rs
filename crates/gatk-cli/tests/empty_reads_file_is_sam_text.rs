//! htsjdk picks a reads format by content, not by name: a 0-byte `.bam` has no BAM magic, so it is
//! SAM text with no header and no reads. GATK's CountReads answers 0 on it (checked against
//! GATK 4.7.0.0), and a walker with a reference refuses the empty dictionary against it.

fn run(dir: &std::path::Path, arguments: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .current_dir(dir)
        .args(arguments)
        .output()
        .unwrap()
}

#[test]
fn an_empty_bam_is_read_as_sam_text_with_no_reads() {
    let dir = std::env::temp_dir().join(format!("empty-reads-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("empty.bam"), b"").unwrap();
    std::fs::write(dir.join("ref.fasta"), b">1\nACGTACGTAC\n").unwrap();
    std::fs::write(dir.join("ref.fasta.fai"), b"1\t10\t3\t10\t11\n").unwrap();
    std::fs::write(dir.join("ref.dict"), b"@HD\tVN:1.6\n@SQ\tSN:1\tLN:10\n").unwrap();

    let counted = run(&dir, &["CountReads", "--input", "empty.bam"]);
    let stderr = String::from_utf8_lossy(&counted.stderr);
    assert_eq!(counted.status.code(), Some(0), "{stderr}");
    assert_eq!(
        String::from_utf8_lossy(&counted.stdout).trim(),
        "Tool returned:\n0"
    );

    let refused = run(
        &dir,
        &[
            "CollectF1R2Counts",
            "-R",
            "ref.fasta",
            "-I",
            "empty.bam",
            "-O",
            "f1r2.tar.gz",
        ],
    );
    let stderr = String::from_utf8_lossy(&refused.stderr);
    assert!(
        stderr.contains("Input files reference and reads have incompatible contigs: No overlapping contigs found."),
        "{stderr}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
