//! CalibrateDragstrModel with `--parallel` and `--threads`: the output is the sequential run's.
//!
//! The inputs are the ones `tools/readfilter-conformance/CalibrateDragstrModelDump.java` writes
//! (an 18 kb reference of repeats, its reads and its STR table). `table.gatk-4.7.0.0.txt` and
//! `sites.gatk-4.7.0.0.tsv` are GATK 4.7.0.0's sequential output with `--force-estimation true`
//! (pinned oracle image), without the `# commandLine` line. GATK's own parallel run writes the
//! same table and the same sites in an order set by the host's core count; the port writes the
//! sequential order whatever the threads and shards.

fn data(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/calibrate_dragstr_parallel")
        .join(name)
        .to_string_lossy()
        .to_string()
}

fn run(case: &str, extra: &[&str]) -> (String, String) {
    let dir = std::env::temp_dir().join(format!("gatk-cli-dragstr-parallel-{case}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let table = dir.join("table.txt");
    let sites = dir.join("sites.tsv");
    let mut args: Vec<String> = vec![
        "CalibrateDragstrModel".into(),
        "-R".into(),
        data("reference.fasta"),
    ];
    args.extend([
        "-I".into(),
        data("reads.bam"),
        "--str-table-path".into(),
        data("table.zip"),
    ]);
    args.extend(["-O".into(), table.to_string_lossy().to_string()]);
    args.extend([
        "--debug-sites-output".into(),
        sites.to_string_lossy().to_string(),
    ]);
    args.extend(["--force-estimation".into(), "true".into()]);
    args.extend(extra.iter().map(|arg| arg.to_string()));
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
    let table: String = std::fs::read_to_string(&table)
        .expect("the table")
        .lines()
        .filter(|line| !line.starts_with("# commandLine"))
        .map(|line| format!("{line}\n"))
        .collect();
    (table, std::fs::read_to_string(&sites).expect("the sites"))
}

#[test]
fn every_thread_and_shard_count_writes_gatks_sequential_output() {
    let table = std::fs::read_to_string(data("table.gatk-4.7.0.0.txt")).expect("the golden");
    let sites = std::fs::read_to_string(data("sites.gatk-4.7.0.0.tsv")).expect("the golden");
    for (case, extra) in [
        ("sequential", &[][..]),
        (
            "four-threads",
            &[
                "--parallel",
                "true",
                "--threads",
                "4",
                "--shard-size",
                "100",
            ][..],
        ),
        (
            "two-threads",
            &["--threads", "2", "--shard-size", "250"][..],
        ),
        (
            "default-threads",
            &["--parallel", "true", "--shard-size", "137"][..],
        ),
    ] {
        let (written_table, written_sites) = run(case, extra);
        assert_eq!(written_table, table, "{case}");
        assert_eq!(written_sites, sites, "{case}");
    }
}
