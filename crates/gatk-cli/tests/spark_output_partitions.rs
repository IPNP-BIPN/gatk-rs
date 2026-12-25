//! What Spark tools that sort nothing write of a BAM that Spark reads in several partitions,
//! against `SparkOutputPartitionsDump`. The files are compared as what they inflate to, and the
//! indexes as the reads they point at.

use rayon::prelude::*;
use std::collections::BTreeMap;
use std::path::Path;

const DIR: &str = "spark-output-partitions-dump";

type Files = Vec<(String, Vec<u8>)>;

fn unescaped(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

#[test]
fn each_partition_is_written_apart() {
    let data =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/spark_output_partitions.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().join(DIR);
    std::fs::create_dir_all(root.join("in")).expect("a folder");
    let mut runs = Vec::new();
    let mut errors = BTreeMap::new();
    let mut outputs: BTreeMap<&str, Files> = BTreeMap::new();
    let file = |text: &str| {
        let (name, bytes) = text.split_once('=').expect("a file");
        (name.to_string(), gatk_corpus::decode_base64(bytes))
    };
    for row in golden.lines().filter(|row| !row.starts_with('#')) {
        let (kind, row) = row.split_once(' ').expect("a row");
        if kind == "file" {
            let (name, bytes) = file(row);
            std::fs::write(root.join("in").join(name), bytes).expect("a file");
            continue;
        }
        let (label, rest) = row.split_once('\t').expect("a label");
        match kind {
            "run" => runs.push((label, unescaped(rest))),
            "out" => outputs.entry(label).or_default().push(file(rest)),
            _ => drop(errors.insert(label, rest.split_once(':').expect("a class").1)),
        }
    }
    assert!(runs.len() >= 40, "{} runs", runs.len());

    let wrong: Vec<String> = (runs.par_iter())
        .filter_map(|(label, argv)| {
            let argv = argv.replace(DIR, root.to_str().expect("a path"));
            let arguments: Vec<String> = argv.split('\t').map(str::to_string).collect();
            let folder = root.join("out").join(label);
            std::fs::create_dir_all(&folder).expect("a folder");
            if let Some(message) = errors.get(label) {
                // The task's own exception is in Spark's log, which a process alone shows.
                let gatk = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"));
                let ended = { gatk }.args(&arguments).output().expect("a run");
                let printed = String::from_utf8_lossy(&ended.stderr);
                let same = ended.status.code() == Some(3) && printed.contains(&unescaped(message));
                return (!same)
                    .then(|| format!("{label}: {} {printed}\n  GATK {message}", ended.status));
            }
            let ended = gatk_cli::run(&arguments);
            if ended.status != 0 {
                return Some(format!("{label}: {} {}", ended.status, ended.stderr));
            }
            let mut ours = Files::new();
            for at in [folder.clone(), folder.join("out.bam")] {
                for entry in std::fs::read_dir(&at).into_iter().flatten().flatten() {
                    let path = entry.path();
                    if path.is_file() {
                        let name = path.strip_prefix(&folder).expect("a name");
                        let bytes = std::fs::read(&path).expect("a file");
                        ours.push((name.to_string_lossy().to_string(), bytes));
                    }
                }
            }
            ours.sort();
            let ours = gatk_corpus::by_content(&ours);
            let theirs = gatk_corpus::by_content(&outputs[label]);
            let names = |files: &Files| -> Vec<String> {
                files.iter().map(|(name, _)| name.clone()).collect()
            };
            if names(&ours) != names(&theirs) {
                let (ours, theirs) = (names(&ours), names(&theirs));
                return Some(format!("{label}: {ours:?}\n  GATK {theirs:?}"));
            }
            let differ = ours
                .iter()
                .zip(&theirs)
                .find(|(ours, theirs)| ours != theirs);
            differ.map(|((name, ours), (_, theirs))| {
                let text = |bytes: &[u8]| -> String {
                    String::from_utf8_lossy(&bytes[..bytes.len().min(400)]).to_string()
                };
                let sizes = (ours.len(), theirs.len());
                match name.ends_with("i") {
                    true => format!("{label} {name}:\n  {}\n  {}", text(ours), text(theirs)),
                    false => format!("{label} {name}: {sizes:?} bytes"),
                }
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
