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
    assert!(runs.len() >= 1085, "{} runs", runs.len());
    let left: std::collections::HashMap<_, _> = (golden.lines())
        .filter_map(|row| row.strip_prefix("left ")?.split_once('\t'))
        .collect();
    assert!(left.len() >= 254, "{left:?}");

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
