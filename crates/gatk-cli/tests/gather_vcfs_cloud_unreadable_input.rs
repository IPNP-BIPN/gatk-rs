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
