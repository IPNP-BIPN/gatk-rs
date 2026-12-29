//! `gatk <PicardTool>` reaches a Picard implementation for every Picard tool GATK 4.7.0.0 bundles:
//! the port's own for the tools `picard::work` runs, picard-rs's binary for the rest.
//!
//! The list is `src/picard_tools.txt`, taken from the reference jar's `--list`; a bundled tool that
//! ends in "this port does not carry yet" fails here. picard-rs itself is stood in for by scripts
//! named after the tools, which record their arguments and the compression level they were given,
//! and exit with the status asked. They are Perl's: a shell drops a variable with a dot in its name.

#![cfg(unix)]

use std::os::unix::fs::PermissionsExt;

fn args(list: &[&str]) -> Vec<String> {
    list.iter().map(|arg| (*arg).to_string()).collect()
}

#[test]
fn every_bundled_picard_tool_is_dispatched() {
    let bundled: Vec<&str> = gatk_cli::picard::bundled().collect();
    assert_eq!(bundled.len(), 121, "GATK 4.7.0.0 bundles 121 Picard tools");
    let own = bundled
        .iter()
        .filter(|name| gatk_cli::picard::work(name).is_some())
        .count();
    assert_eq!(own, 17);

    let bin = std::env::temp_dir().join(format!("picard-dispatch-{}", std::process::id()));
    std::fs::create_dir_all(&bin).unwrap();
    for name in &bundled {
        let script = bin.join(name);
        std::fs::write(
            &script,
            format!(
                "#!/usr/bin/perl\nopen F, '>', '{}/{name}.args';\n\
                 print F \"@ARGV $ENV{{'samjdk.compression_level'}}\";\n\
                 exit($ENV{{FAKE_STATUS}} // 0);\n",
                bin.display()
            ),
        )
        .unwrap();
        std::fs::set_permissions(&script, std::fs::Permissions::from_mode(0o755)).unwrap();
    }
    // The only test in this binary that touches the environment, so nothing races it.
    std::env::set_var("PICARD_RS_BIN", &bin);

    for name in bundled
        .iter()
        .filter(|name| gatk_cli::picard::work(name).is_none())
    {
        let outcome = gatk_cli::run(&args(&[name, "--INPUT", "in.bam", "-O", "out.bam"]));
        assert_eq!(outcome.status, 0, "{name}: {}", outcome.stderr);
        let seen = std::fs::read_to_string(bin.join(format!("{name}.args"))).unwrap();
        assert_eq!(seen, "--INPUT in.bam -O out.bam 2", "{name}");
    }

    // Refused before the binary is started, however it is written.
    let tool = "CollectInsertSizeMetrics";
    let record = bin.join(format!("{tool}.args"));
    std::fs::remove_file(&record).unwrap();
    let refused = [
        vec![tool, "--MINIMUM_PCT", "NaN"],
        vec![tool, "MINIMUM_PCT=-NaN"],
    ];
    for words in refused {
        let outcome = gatk_cli::run(&args(&words));
        assert_eq!(outcome.status, 3, "{}", outcome.stderr);
        assert!(outcome.stderr.contains("is given NaN"));
        assert!(!record.exists());
    }

    std::env::set_var("FAKE_STATUS", "1");
    let failed = gatk_cli::run(&args(&["MarkDuplicates", "--INPUT", "in.bam"]));
    assert_eq!(
        failed.status, 4,
        "a Picard tool's non-zero status is PicardNonZeroExitException's"
    );
    std::env::remove_var("FAKE_STATUS");

    std::fs::remove_file(bin.join("SortSam")).unwrap();
    std::env::set_var("PATH", "/nonexistent");
    let missing = gatk_cli::run(&args(&["SortSam", "--INPUT", "in.bam"]));
    assert_eq!(missing.status, 2);
    assert!(
        missing.stderr.contains("picard-rs's `SortSam` binary"),
        "{}",
        missing.stderr
    );

    std::fs::remove_dir_all(&bin).unwrap();
}

#[test]
fn a_compression_level_outside_deflaters_range_is_refused_before_the_work() {
    for level in ["-1", "10"] {
        let outcome = gatk_cli::run(&args(&[
            "AddCommentsToBam",
            "--INPUT",
            "missing.bam",
            "--OUTPUT",
            "out.bam",
            "--COMMENT",
            "c",
            "--COMPRESSION_LEVEL",
            level,
        ]));
        assert_eq!(outcome.status, 3, "{}", outcome.stderr);
        assert!(
            outcome.stderr.contains(&format!(
                "java.lang.IllegalArgumentException: Invalid compression level: {level}"
            )),
            "{}",
            outcome.stderr
        );
    }
}
