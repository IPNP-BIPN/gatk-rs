//! What the tools say of a damaged file that goes with their input, an index, a recalibration table
//! or DRAGstr parameters, against `SideFilesDump`.

mod dumped;

use rayon::prelude::*;
use std::path::Path;

#[test]
fn a_damaged_side_file_ends_a_tool_as_gatk_does() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/side_files.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let input = root.join("in");
    let (tools, runs) = dumped::read(&golden, &input);
    assert!(runs.len() >= 500, "{} runs", runs.len());

    let root_name = root.to_str().expect("a path");
    let refused = std::sync::Mutex::new(Vec::new());
    let wrong: Vec<String> = (runs.par_iter().enumerate())
        .filter_map(|(at, (label, expected))| {
            let (tool, damage) = label.split_once(' ').expect("a tool and a damage");
            let out = root.join(format!("out{at}"));
            std::fs::create_dir_all(&out).expect("a folder");
            let (_, line) = tools[tool].split_once(' ').expect("a kind and a line");
            let name = tool.split('/').next().expect("a name");
            let workspace = root.join(format!("ws{at}"));
            let line = format!("{name} {line}");
            let mut lines = line.split(" && ").map(|line| -> Vec<String> {
                let words = line.split(' ').map(|word| {
                    word.replace("{D}", input.join(damage).to_str().expect("a path"))
                        .replace("{I}", input.to_str().expect("a path"))
                        .replace("{W}", workspace.to_str().expect("a path"))
                        .replace("{O}", out.join("o").to_str().expect("a path"))
                });
                words.collect()
            });
            let mut arguments = lines.next().expect("a line");
            if let Some(next) = lines.next() {
                // What the first line refuses is the run's answer.
                let first = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
                    .args(&arguments)
                    .output()
                    .expect("a run");
                if first.status.success() {
                    arguments = next;
                } else if workspace.exists() {
                    std::fs::remove_dir_all(&workspace).expect("the workspace gone");
                }
            }
            let wrong = dumped::differs(label, &arguments, expected, &out, root_name)?;
            // Where GATK reads the index as one of fewer records and says nothing, the port refuses
            // it. The import refuses any index that does not lead to its lines, in one sentence.
            let silent = (expected.starts_with("ok ")
                || *expected == "endless"
                || name == "GenomicsDBImport")
                && wrong.contains("gatk_rs::PortLimitation:");
            if silent && wrong.contains("This message is the port's own") {
                refused.lock().expect("a list").push(label.to_string());
                return None;
            }
            Some(wrong)
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
    let mut refused = refused.into_inner().expect("a list");
    refused.sort();
    println!(
        "{} refused where GATK says nothing:\n{}",
        refused.len(),
        refused.join("\n")
    );
}
