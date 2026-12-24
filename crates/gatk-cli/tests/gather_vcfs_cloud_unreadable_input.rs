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
