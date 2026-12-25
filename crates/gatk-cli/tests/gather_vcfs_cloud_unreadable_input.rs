//! GatherVcfsCloud checks every input with `IOUtil.assertFileIsReadable(Path)` before it opens one:
//! htsjdk's `SAMException`, not a user error, naming the input as `Path.toUri` prints it.

#[test]
fn a_missing_input_is_htsjdks_exception_with_the_path_as_a_uri() {
    let dir = std::env::temp_dir().join(format!("gvc-unreadable-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .current_dir(&dir)
        .args([
            "GatherVcfsCloud",
            "--input",
            "[a b].vcf.gz",
            "--output",
            "out.vcf.gz",
        ])
        .args(["--gather-type", "BLOCK"])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert_eq!(run.status.code(), Some(3), "{stderr}");
    let uri = format!(
        "file://{}/%5Ba%20b%5D.vcf.gz",
        dir.canonicalize().unwrap().display()
    );
    assert!(
        stderr.contains(&format!(
            "htsjdk.samtools.SAMException: Cannot read non-existent file: {uri}"
        )) || stderr.contains(&format!(
            "Cannot read non-existent file: file://{}/%5Ba%20b%5D.vcf.gz",
            dir.display()
        )),
        "{stderr}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// A conventional gather decodes each record and writes it again: the header sorted, the version
/// the writer's, and `9.0` as `9`. The lines are GATK 4.7.0.0's.
#[test]
fn a_conventional_gather_writes_its_records_anew() {
    let dir = std::env::temp_dir().join(format!("gvc-anew-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let info = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n";
    let input = format!(
        "##fileformat=VCFv4.1\n##zeta=1\n##contig=<ID=20,length=63025520>\n{info}##alpha=2\n{info}\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n20\t10\t.\tA\tC\t9.0\t.\tDP=3\n"
    );
    std::fs::write(dir.join("in.vcf"), input).unwrap();
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .current_dir(&dir)
        .args(["GatherVcfsCloud", "-I", "in.vcf", "-O", "out.vcf"])
        .output()
        .unwrap();
    assert!(run.status.success());
    let expected = format!(
        "##fileformat=VCFv4.2\n{info}##alpha=2\n##contig=<ID=20,length=63025520>\n##zeta=1\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n20\t10\t.\tA\tC\t9\t.\tDP=3\n"
    );
    assert_eq!(
        std::fs::read_to_string(dir.join("out.vcf")).unwrap(),
        expected
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The dictionaries are compared before anything is written, a contig the first file does not declare
/// has no place in the order, and genotypes no one looks at are copied. The answers are GATK 4.7.0.0's;
/// an `AssertionError` is caught by nothing, and the JVM ends with 1.
#[test]
fn the_shards_are_checked_as_gatk_checks_them() {
    let dir = std::env::temp_dir().join(format!("gvc-checks-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let shard = |name: &str, length: &str, record: &str| {
        let text = format!(
            "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             ##contig=<ID=20{length}>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n\
             {record}\n"
        );
        std::fs::write(dir.join(name), text).unwrap();
    };
    shard(
        "first.vcf",
        ",length=900",
        "20\t10\t.\tA\tC\t9\t.\t.\tGT\t0/1",
    );
    shard(
        "other.vcf",
        ",length=901",
        "20\t20\t.\tA\tC\t9\t.\t.\tGT\t0/1",
    );
    shard(
        "unknown.vcf",
        ",length=900",
        "21\t20\t.\tA\tC\t9\t.\t.\tGT\t0/1",
    );
    shard("genotype.vcf", "", "20\t20\t.\tA\tC\t9\t.\t.\tGT\t0/z");
    let run = |more: &[&str]| {
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .current_dir(&dir)
            .args(["GatherVcfsCloud", "-O", "out.vcf", "-I", "first.vcf", "-I"])
            .args(more)
            .output()
            .unwrap();
        let told = String::from_utf8_lossy(&run.stderr).into_owned();
        (run.status.code(), told)
    };
    let (status, told) = run(&["other.vcf"]);
    let expected =
        "Exception in thread \"main\" java.lang.AssertionError: SAM dictionaries are not \
                    the same: SAMSequenceRecord(name=20,length=901,";
    assert!(status == Some(1) && told.contains(expected), "{told}");
    let (status, told) = run(&["unknown.vcf"]);
    let expected = "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\"";
    assert!(status == Some(3) && told.contains(expected), "{told}");
    assert!(!dir.join("out.vcf").exists());
    for more in [
        &["other.vcf", "--ignore-safety-checks"][..],
        &["unknown.vcf", "--disable-contig-ordering-check"],
        &["genotype.vcf"],
    ] {
        let (status, told) = run(more);
        assert_eq!(status, Some(0), "{told}");
    }
    let written = std::fs::read_to_string(dir.join("out.vcf")).unwrap();
    assert!(written.ends_with("\tGT\t0/z\n"), "{written}");
    let _ = std::fs::remove_dir_all(&dir);
}
