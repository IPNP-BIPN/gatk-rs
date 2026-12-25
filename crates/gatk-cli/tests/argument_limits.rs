//! What each tool says of a numeric argument at the edge of what it takes, or past it, against
//! `ArgumentLimitsDump`.

mod dumped;

use rayon::prelude::*;
use std::path::Path;

#[test]
fn an_argument_past_its_limits_ends_a_tool_as_gatk_does() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/argument_limits.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let input = root.join("in");
    let (tools, runs) = dumped::read(&golden, &input);
    assert!(runs.len() >= 3800, "{} runs", runs.len());

    let root_name = root.to_str().expect("a path");
    let wrong: Vec<String> = (runs.par_iter().enumerate())
        .filter_map(|(at, (label, expected))| {
            let words: Vec<&str> = label.split(' ').collect();
            let [tool, argument, value] = words[..] else {
                panic!("{label}")
            };
            let out = root.join(format!("out{at}"));
            std::fs::create_dir_all(&out).expect("a folder");
            let path = |name: &str| input.join(name).to_str().expect("a path").to_string();
            let mut arguments: Vec<String> = (tools[tool].split(' '))
                .map(|word| {
                    word.replace("{R}", &path("good/ref.fasta"))
                        .replace("{B}", &path("same.bam"))
                        .replace("{V}", &path("same.vcf"))
                        .replace("{L}", &path("list.interval_list"))
                        .replace("{P}", &path("pileup.pileup"))
                        .replace("{D}", &path("deep"))
                        .replace("{O}", out.join("o").to_str().expect("a path"))
                })
                .collect();
            arguments.extend([format!("--{argument}"), value.to_string()]);
            let wrong = dumped::differs(label, &arguments, expected, &out, root_name);
            std::fs::remove_dir_all(&out).expect("the folder");
            wrong
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
