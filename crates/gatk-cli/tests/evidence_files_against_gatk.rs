//! The structural-variant evidence tools against GATK 4.7.0.0, command line by command line.
//!
//! Golden from `tools/argument-conformance/EvidenceFilesDump.java`: each case is a line of
//! `tools/argument-conformance/evidence_files/cases.txt` over the files beside it, which this test
//! reads too, with the refusal it threw, what it printed and every file it left, refused or not. A
//! later case may read what an earlier one wrote.

use std::collections::BTreeMap;
use std::path::Path;

use gatk_corpus as corpus;
use gatk_tools::main_entry::{self, Failure};

fn unescape(field: &str) -> String {
    field
        .replace("\\\\", "\0")
        .replace("\\t", "\t")
        .replace("\\n", "\n")
        .replace('\0', "\\")
}

/// The files of `out`, whatever left them.
fn written() -> BTreeMap<String, Vec<u8>> {
    let files = std::fs::read_dir("out").expect("the outputs");
    files
        .map(|file| file.expect("an output"))
        .map(|file| {
            let name = file.file_name().into_string().expect("a name");
            (name, std::fs::read(file.path()).expect("a file"))
        })
        .collect()
}

/// `from` and all it holds, in name order, so an index is never older than its file.
fn copy(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).expect("a scratch directory");
    let mut entries: Vec<_> = (std::fs::read_dir(from).expect("the inputs"))
        .map(|entry| entry.expect("an input").path())
        .collect();
    entries.sort();
    for entry in entries {
        let to = to.join(entry.file_name().expect("a name"));
        if entry.is_dir() {
            copy(&entry, &to);
        } else {
            std::fs::copy(&entry, to).expect("a copy");
        }
    }
}

/// What a case left in GATK: its file's name and content.
type Left = BTreeMap<String, Vec<u8>>;

#[test]
fn every_case_is_the_reference_s_answer() {
    let here = Path::new(env!("CARGO_MANIFEST_DIR"));
    let golden = corpus::read_golden(&here.join("tests/data/evidence_files.txt.gz"));

    // The dump's working directory. This is the only test in this binary, so moving the process
    // into it races nothing.
    let root = std::env::temp_dir().join(format!("gatk-cli-evidence-files-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    copy(
        &here.join("../../tools/argument-conformance/evidence_files"),
        &root,
    );
    std::fs::create_dir_all(root.join("out")).expect("the outputs' directory");
    std::env::set_current_dir(&root).expect("the scratch directory");
    let ours = std::env::current_dir().expect("the scratch directory");
    let ours = ours.display().to_string();

    let mut theirs = "";
    let mut cases: Vec<(&str, Vec<String>)> = Vec::new();
    let mut fields: BTreeMap<(&str, &str), String> = BTreeMap::new();
    let mut left: BTreeMap<&str, Left> = BTreeMap::new();
    for line in golden.lines().filter(|line| !line.starts_with('#')) {
        let (kind, rest) = line.split_once('\t').expect("a kind");
        if kind == "cwd" {
            theirs = rest;
            continue;
        }
        let (case, rest) = rest.split_once('\t').expect("a case");
        match kind {
            "argv" => cases.push((case, rest.split('\t').map(str::to_string).collect())),
            "error" | "kind" | "printed" => {
                fields.insert((kind, case), unescape(rest));
            }
            _ => {
                let (file, content) = rest.split_once('\t').expect("a file");
                let content = match kind {
                    "text" => unescape(content).into_bytes(),
                    _ => (0..content.len() / 2)
                        .map(|at| u8::from_str_radix(&content[2 * at..2 * at + 2], 16))
                        .collect::<Result<_, _>>()
                        .expect("hexadecimal"),
                };
                left.entry(case)
                    .or_default()
                    .insert(file.to_string(), content);
            }
        }
    }

    let mut wrong = Vec::new();
    let mut before = written();
    for (case, argv) in &cases {
        let run = gatk_cli::run(argv);
        let (status, refusal) = match fields.get(&("error", case)) {
            Some(error) => {
                let (class, message) = error.split_once(':').expect("class:message");
                let message = message.replace(theirs, &ours);
                // The dump catches what `Main` does not: an `Error` ends GATK's process with 1.
                let status = match class {
                    "java.lang.AssertionError" => 1,
                    _ => main_entry::exit_status(Failure::Other),
                };
                if fields[&("kind", *case)] == "user" {
                    (main_entry::exit_status(Failure::User), message)
                } else if message == "null" {
                    // `Throwable.toString`, which leaves out a message there is none of.
                    (status, format!("{class}\n"))
                } else {
                    (status, format!("{class}: {message}"))
                }
            }
            None => (0, String::new()),
        };
        if run.status != status || !run.stderr.contains(&refusal) {
            wrong.push(format!(
                "{case}: exit {} for {status}, expected {refusal}\n{}",
                run.status, run.stderr
            ));
        }
        // `println!` goes past the test: the run that prints is made again as a process.
        if let Some(printed) = fields.get(&("printed", case)) {
            let again = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
                .args(argv)
                .output()
                .expect("the port");
            let shown = String::from_utf8_lossy(&again.stdout).into_owned();
            // Past what `Main` says of a tool that returned.
            if !shown.starts_with(printed) {
                wrong.push(format!("{case}: prints {shown:?}\n  expected {printed:?}"));
            }
        }
        let after = written();
        let changed: Left = (after.iter())
            .filter(|(name, content)| before.get(*name) != Some(*content))
            .map(|(name, content)| (name.clone(), content.clone()))
            .collect();
        let expected = left.remove(case).unwrap_or_default();
        for name in expected.keys().chain(changed.keys()) {
            let (theirs, ours) = (expected.get(name), changed.get(name));
            // `IndexFeatureFile` deflates an index with its own library, whatever it is told: what
            // is in the blocks is compared.
            if name.ends_with(".tbi") && case.starts_with("index.") {
                let inside = |content: Option<&Vec<u8>>| {
                    content.map(|content| gatk_engine::bgzf::decompress_all(content).expect("BGZF"))
                };
                if inside(theirs) == inside(ours) {
                    continue;
                }
            }
            if theirs != ours {
                let shown = |content: Option<&Vec<u8>>| match content {
                    Some(content) => {
                        let start = &content[..content.len().min(300)];
                        let text = String::from_utf8_lossy(start).into_owned();
                        format!("{} bytes, {text:?}", content.len())
                    }
                    None => "not written, or as it was".to_string(),
                };
                wrong.push(format!(
                    "{case}: {name}\n  expected {}\n  produced {}",
                    shown(theirs),
                    shown(ours)
                ));
            }
        }
        before = after;
    }
    let _ = std::fs::remove_dir_all(&root);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
