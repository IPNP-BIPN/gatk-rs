//! `PileupSpark --num-reducers` is `lines.coalesce(numReducers)` before `saveAsTextFile`: it lowers
//! the number of part files, with `--shuffle` or without, and never raises it. The counts are GATK
//! 4.7.0.0's own over this BAM, read in three splits of 2000 bytes.

#[test]
fn num_reducers_caps_the_part_files() {
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/calibrate_dragstr_parallel");
    let out = std::env::temp_dir().join(format!("pileup-spark-parts-{}", std::process::id()));
    for (arguments, parts) in [
        (&[][..], 3),
        (&["--num-reducers", "1"], 1),
        (&["--num-reducers", "2"], 2),
        (&["--num-reducers", "9"], 3),
        (&["--shuffle", "--num-reducers", "1"], 1),
    ] {
        let _ = std::fs::remove_dir_all(&out);
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(["PileupSpark", "--bam-partition-size", "2000", "-I"])
            .arg(data.join("reads.bam"))
            .arg("-R")
            .arg(data.join("reference.fasta"))
            .arg("-O")
            .arg(&out)
            .args(arguments)
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let written = std::fs::read_dir(&out)
            .unwrap()
            .filter(|entry| {
                let name = entry.as_ref().unwrap().file_name();
                name.to_string_lossy().starts_with("part-")
            })
            .count();
        assert_eq!(written, parts, "{arguments:?}");
    }
    let _ = std::fs::remove_dir_all(&out);
}
