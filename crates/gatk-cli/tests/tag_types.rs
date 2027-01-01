//! What the tools that copy or read a tag do when its type is not the one they expect, against
//! `TagTypesDump`.

use std::path::Path;

/// What stands for the address GATK writes of an array, which no run repeats.
const ADDRESS: &str = "<address>";

/// A run, the files it reads, which follow it but for the reference, and what it wrote.
type Run<'a> = (Vec<&'a str>, Vec<(&'a str, &'a str)>, Vec<&'a str>);

#[test]
fn a_tag_of_another_type_is_read_as_gatk_reads_it() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/tag_types.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let root = root.to_str().expect("a path");
    std::fs::create_dir(format!("{root}/in")).expect("a folder");
    let mut runs: Vec<Run> = Vec::new();
    let write = |(name, bytes): (&str, &str)| {
        let bytes = gatk_corpus::decode_base64(bytes);
        std::fs::write(format!("{root}/in/{name}"), bytes).expect("a file");
    };
    for row in golden.lines() {
        let (kind, rest) = row.split_once(' ').expect("a kind");
        match (kind, runs.last_mut()) {
            ("run", _) => runs.push((rest.split('\t').collect(), Vec::new(), Vec::new())),
            ("file", None) => write(rest.split_once('=').expect("a file")),
            ("file", Some(run)) => run.1.push(rest.split_once('=').expect("a file")),
            (_, run) => run.expect("a run").2.push(rest),
        }
    }
    assert!(runs.len() >= 180, "{} runs", runs.len());

    let mut wrong = Vec::new();
    for (run, files, expected) in &runs {
        let [label, line, answer] = run[..] else {
            panic!("{run:?}")
        };
        files.iter().copied().for_each(write);
        let output = format!("{root}/out.sam");
        let _ = std::fs::remove_file(&output);
        let line = line
            .replace("{I}", &format!("{root}/in"))
            .replace("{O}/o.sam", &output);
        let ended = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(line.split(' '))
            .output()
            .expect("a run");
        let exit = ended.status.code().unwrap_or(-1);
        let stderr = String::from_utf8_lossy(&ended.stderr);
        let written = std::fs::read_to_string(&output).unwrap_or_default();
        let written: Vec<&str> = (written.lines()).filter(|l| !l.starts_with('@')).collect();
        // Where GATK writes an address the port refuses, in its own name.
        let addressed = answer.contains(ADDRESS) || expected.iter().any(|l| l.contains(ADDRESS));
        let same = if addressed {
            exit == 3 && stderr.contains("gatk_rs::PortLimitation: ")
        } else if answer == "ok" {
            exit == 0 && written == *expected
        } else {
            let answer = answer.replacen(':', ": ", 1);
            exit == 3 && stderr.contains(answer.trim_end())
        };
        if !same {
            wrong.push(format!(
                "{label}: {exit}\n  GATK {answer} {expected:?}\n  port {written:?} {stderr}"
            ));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
