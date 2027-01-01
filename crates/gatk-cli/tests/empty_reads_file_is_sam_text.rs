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

/// A Spark tool's reads come from Disq, which goes by extension: an empty `.sam` is SAM text as
/// above, an empty `.bam` is htsjdk's EOF and an empty `.cram` its CRAM header refusal, both
/// unwrapped (RevertSamSparkIntegrationTest#testSanitizeAndDeduplicateRecords, on GATK 4.7.0.0).
#[test]
fn a_spark_tool_reads_an_empty_file_by_its_extension() {
    let dir = std::env::temp_dir().join(format!("empty-spark-reads-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("ref.fasta"), b">1\nACGTACGTAC\n").unwrap();
    std::fs::write(dir.join("ref.fasta.fai"), b"1\t10\t3\t10\t11\n").unwrap();
    std::fs::write(dir.join("ref.dict"), b"@HD\tVN:1.6\n@SQ\tSN:1\tLN:10\n").unwrap();
    for (extension, status, message) in [
        ("sam", 2, "Input files reference and reads have incompatible contigs: No overlapping contigs found."),
        ("bam", 3, "htsjdk.samtools.util.RuntimeEOFException: Premature EOF. Expected 4 but only received 0; BinaryCodec in readmode; streamed file (filename not available)"),
        ("cram", 3, "java.lang.RuntimeException: Input does not have a valid CRAM header."),
    ] {
        let input = format!("in.{extension}");
        std::fs::write(dir.join(&input), b"").unwrap();
        let output = format!("out.{extension}");
        let run = run(&dir, &["RevertSamSpark", "--input", &input, "-O", &output, "-R", "ref.fasta"]);
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(status), "{extension}: {stderr}");
        assert!(stderr.contains(message), "{extension}: {stderr}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A `.dict` that names no contig leaves the reference without a dictionary: what each engine says
/// of it (all on GATK 4.7.0.0).
#[test]
fn a_reference_whose_dictionary_is_empty_has_none() {
    let dir = std::env::temp_dir().join(format!("empty-dictionary-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("ref.fasta"), b">1\nACGTACGTAC\n").unwrap();
    std::fs::write(dir.join("ref.fasta.fai"), b"1\t10\t3\t10\t11\n").unwrap();
    std::fs::write(dir.join("ref.dict"), b"").unwrap();
    std::fs::write(dir.join("in.sam"), b"@HD\tVN:1.6\n@SQ\tSN:1\tLN:10\n").unwrap();
    let undetected = "java.lang.IllegalArgumentException: Something went wrong with sequence \
                      dictionary detection, check that reference has a valid sequence dictionary";
    let unchecked = "--disable-sequence-dictionary-validation";
    for (tool, more, status, message) in [
        ("CountReads", &[][..], 3, undetected),
        ("CountReads", &[unchecked], 0, ""),
        (
            "CountReads",
            &["-L", "1"],
            2,
            "We require a sequence dictionary from a reference",
        ),
        (
            "CountReadsSpark",
            &[],
            2,
            "Fasta dict file for reference ref.fasta does not exist.",
        ),
    ] {
        let run = run(
            &dir,
            &[&[tool, "-R", "ref.fasta", "-I", "in.sam"], more].concat(),
        );
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(status), "{tool} {more:?}: {stderr}");
        assert!(stderr.contains(message), "{tool} {more:?}: {stderr}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
