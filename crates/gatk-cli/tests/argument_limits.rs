//! What each tool says of a numeric argument at the edge of what it takes, or past it, against
//! `ArgumentLimitsDump`.

mod dumped;

use rayon::prelude::*;
use std::path::Path;

#[test]
fn an_argument_past_its_limits_ends_a_tool_as_gatk_does() {
    held("argument_limits.txt.gz", 3800);
}

/// The same of tools that read the covering arrays' fixtures (`FixtureLimitsDump`).
#[test]
fn an_argument_past_its_limits_ends_a_tool_of_the_fixtures_as_gatk_does() {
    held("fixture_limits.txt.gz", 2001);
}

fn held(golden: &str, floor: usize) {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let golden = gatk_corpus::read_golden(&data.join(golden));
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().canonicalize().expect("a folder");
    let input = root.join("in");
    let (tools, runs) = dumped::read(&golden, &input);
    assert!(runs.len() >= floor, "{} runs", runs.len());
    // A tool whose every run is refused has a line at fault, and says nothing of its arguments.
    for tool in tools.keys() {
        let own = |(label, answer): &&(&str, &str)| {
            label.split(' ').next() == Some(tool) && answer.starts_with("ok ")
        };
        assert!(runs.iter().any(|run| own(&run)), "{tool} never succeeds");
    }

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
                        .replace("{F}", input.to_str().expect("a path"))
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
