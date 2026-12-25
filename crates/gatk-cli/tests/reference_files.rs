//! What each tool that reads a reference says of one that is absent, cut, or not what its index or
//! its dictionary says, against `ReferenceFilesDump`.

mod dumped;

use rayon::prelude::*;
use std::path::Path;

/// The names of the damaged references whose file is not `ref.fasta`.
fn file_of(reference: &str) -> &'static str {
    match reference {
        "extension" => "ref.text",
        "blocks" | "blocks-no-gzi" | "gzip" => "ref.fasta.gz",
        _ => "ref.fasta",
    }
}

#[test]
fn a_damaged_reference_ends_a_tool_as_gatk_does() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/reference_files.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let input = root.join("in");
    std::fs::create_dir_all(input.join("folder/ref.fasta")).expect("a folder");
    let (tools, runs) = dumped::read(&golden, &input);
    assert!(runs.len() >= 890, "{} runs", runs.len());

    let root_name = root.to_str().expect("a path");
    let wrong: Vec<String> = (runs.par_iter().enumerate())
        .filter_map(|(at, (label, expected))| {
            let words: Vec<&str> = label.split(' ').collect();
            let [tool, reference, inputs] = words[..] else {
                panic!("{label}")
            };
            let out = root.join(format!("out{at}"));
            std::fs::create_dir_all(&out).expect("a folder");
            let path = |name: String| input.join(name).to_str().expect("a path").to_string();
            let mut arguments = vec![tool.to_string()];
            arguments.extend(tools[tool].split(' ').map(|word| {
                word.replace("{R}", &path(format!("{reference}/{}", file_of(reference))))
                    .replace("{B}", &path(format!("{inputs}.bam")))
                    .replace("{V}", &path(format!("{inputs}.vcf")))
                    .replace("{L}", &path("list.interval_list".to_string()))
                    .replace("{P}", &path("pileup.pileup".to_string()))
                    .replace("{O}", out.join("o").to_str().expect("a path"))
            }));
            if inputs != "same" {
                arguments.extend(
                    ["--disable-sequence-dictionary-validation", "true"].map(str::to_string),
                );
            }
            dumped::differs(label, &arguments, expected, &out, root_name)
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
