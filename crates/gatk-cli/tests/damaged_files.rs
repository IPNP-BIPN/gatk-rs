//! What the tools say of a BAM or of a block compressed VCF that is cut or altered, against
//! `DamagedFilesDump`.

mod dumped;

use rayon::prelude::*;
use std::path::Path;

#[test]
fn a_damaged_file_ends_a_tool_as_gatk_does() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/damaged_files.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let input = root.join("in");
    let (tools, runs) = dumped::read(&golden, &input);
    assert!(runs.len() >= 550, "{} runs", runs.len());
    let copy = |from: String, to: String| {
        std::fs::copy(input.join(from), input.join(to)).expect("a copy");
    };
    let damages = runs.iter().filter_map(|(label, _)| label.split_once(' '));
    for (_, damage) in damages.filter(|(tool, _)| *tool == "CountVariants") {
        match damage.strip_suffix("-bare") {
            Some(indexed) => copy(format!("{indexed}.vcf.gz"), format!("{damage}.vcf.gz")),
            None if damage == "whole" => {}
            None => copy("whole.vcf.gz.tbi".into(), format!("{damage}.vcf.gz.tbi")),
        }
    }

    let root_name = root.to_str().expect("a path");
    let refused = std::sync::Mutex::new(Vec::new());
    let wrong: Vec<String> = (runs.par_iter().enumerate())
        .filter_map(|(at, (label, expected))| {
            let (tool, damage) = label.split_once(' ').expect("a tool and a damage");
            let out = root.join(format!("out{at}"));
            std::fs::create_dir_all(&out).expect("a folder");
            let path = |name: String| input.join(name).to_str().expect("a path").to_string();
            let line = tools[tool];
            let whole = if line.contains("{B}") {
                "whole.bam"
            } else {
                "whole.vcf.gz"
            };
            let name = tool.split('/').next().expect("a name");
            let mut arguments = vec![name.to_string()];
            arguments.extend(line.split(' ').map(|word| {
                word.replace("{B}", &path(format!("{damage}.bam")))
                    .replace("{V}", &path(format!("{damage}.vcf.gz")))
                    .replace("{G}", &path(whole.to_string()))
                    .replace("{F}", out.to_str().expect("a path"))
                    .replace("{O}", out.join("o").to_str().expect("a path"))
            }));
            let wrong = dumped::differs(label, &arguments, expected, &out, root_name)?;
            // Where GATK leaves out the rest of a file and says nothing, the port refuses it.
            let silent = expected.starts_with("ok ") && wrong.contains("gatk_rs::PortLimitation:");
            if silent && wrong.contains("leaves out the rest without a message") {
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
