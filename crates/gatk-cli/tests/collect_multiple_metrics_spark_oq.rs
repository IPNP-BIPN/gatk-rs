//! CollectMultipleMetricsSpark's quality yield collector is built from a fresh
//! `QualityYieldMetricsArgumentCollection`, whose `useOriginalQualities` is true: an `OQ` tag
//! wins over the read's qualities.

#[test]
fn the_quality_yield_collector_reads_the_original_qualities() {
    let dir = std::env::temp_dir().join(format!("cmms-oq-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let sam = dir.join("in.sam");
    // Qualities all '#' (2), originals all 'I' (40): with OQ every base is Q20 and Q30.
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n\
         r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\t####\tOQ:Z:IIII\n",
    )
    .unwrap();
    let base = dir.join("m");
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(["CollectMultipleMetricsSpark", "-I"])
        .arg(&sam)
        .arg("-O")
        .arg(&base)
        .args([
            "--collectors",
            "CollectQualityYieldMetrics",
            "--verbosity",
            "ERROR",
        ])
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let text = std::fs::read_to_string(dir.join("m.qualityYieldMetrics.txt")).unwrap();
    let mut lines = text
        .lines()
        .skip_while(|line| !line.starts_with("TOTAL_READS"));
    let header: Vec<_> = lines.next().unwrap().split('\t').collect();
    let row: Vec<_> = lines.next().unwrap().split('\t').collect();
    let column = |name: &str| row[header.iter().position(|h| *h == name).unwrap()];
    assert_eq!(column("Q20_BASES"), "4");
    assert_eq!(column("Q30_BASES"), "4");
    let _ = std::fs::remove_dir_all(&dir);
}
