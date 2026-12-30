//! Runs where one side of a bound, a cut file or a filter of the header decides the answer, against
//! `EdgesDump`: each holds a line of the port that no array and no replayed test looks at.

mod dumped;

use rayon::prelude::*;
use std::path::Path;

#[test]
fn each_edge_is_answered_as_gatk_does() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/edges.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let input = root.join("in");
    let (cases, runs) = dumped::read(&golden, &input);
    assert!(runs.len() >= 1478, "{} runs", runs.len());
    let left: std::collections::HashMap<_, _> = (golden.lines())
        .filter_map(|row| row.strip_prefix("left ")?.split_once('\t'))
        .collect();
    assert!(left.len() >= 532, "{left:?}");

    let wrong: Vec<String> = (runs.par_iter().enumerate())
        .filter_map(|(at, (case, expected))| {
            let out = root.join(format!("out{at}"));
            std::fs::create_dir_all(&out).expect("a folder");
            let words = cases[case].split(' ').map(|word| {
                word.replace("{I}", input.to_str().expect("a path"))
                    .replace("{O}", out.join("o").to_str().expect("a path"))
            });
            let arguments: Vec<String> = words.collect();
            let root = root.to_str()?;
            dumped::differs(case, &arguments, expected, &out, root).or_else(|| {
                let (ours, theirs) = (dumped::written(&out, root), left.get(case)?);
                (ours != *theirs).then(|| format!("{case}: left {ours} for {theirs}"))
            })
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// Where the writer refuses a call and a later region fails too, the job ends by the call: GATK
/// 4.7.0.0 logs it first, says nothing of the region, and ends with the job's own words.
#[test]
fn a_call_that_cannot_be_written_ends_a_spark_job_before_a_later_region() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/edges.txt.gz");
    let dir = tempfile::tempdir().expect("a folder");
    let input = dir.path().join("in");
    dumped::read(&gatk_corpus::read_golden(&data), &input);
    let path = |name: &str| input.join(name).to_string_lossy().into_owned();
    let line = "HaplotypeCallerSpark -L chr1:1001-2100 --create-output-variant-index false \
                --spark-master local[1] -ERC BP_RESOLUTION -AX DepthPerAlleleBySample";
    for engine in ["PairHMM", "FlowBased"] {
        let ended = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(line.split_whitespace())
            .args(["--likelihood-calculation-engine", engine])
            .args(["-R", &path("whole.fasta"), "-I", &path("gaps.bam")])
            .args(["-O", &path("o.vcf")])
            .output()
            .expect("a run");
        let stderr = String::from_utf8_lossy(&ended.stderr);
        assert_eq!(ended.status.code(), Some(3), "{stderr}");
        let mut errors = stderr.lines().filter(|line| line.contains("Exception"));
        let first = errors.next().unwrap_or_default();
        let key = "java.lang.IllegalStateException: Key AD found in VariantContext field FORMAT";
        assert!(first.starts_with(key), "{engine}: {stderr}");
        assert!(!stderr.contains("must be flow based"), "{stderr}");
        let last = errors.next_back().unwrap_or_default();
        assert_eq!(
            last, "org.apache.spark.SparkException: Job aborted.",
            "{engine}: {stderr}"
        );
    }
}
