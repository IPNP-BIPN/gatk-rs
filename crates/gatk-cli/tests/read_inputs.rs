//! Reads and reads files at the edges of the formats, against GATK 4.7.0.0.
//!
//! Golden from `tools/argument-conformance/ReadInputsDump.java`: each case is one command line over
//! the files of `tools/argument-conformance/read_inputs`, which this test reads too, with the
//! refusal it threw or the text it left. The golden carries the command line, so a case added to
//! `cases.txt` needs nothing here.

use gatk_corpus as corpus;
use gatk_tools::main_entry::{self, Failure};

/// The golden's rows of one kind, split on tabs after the kind, each field unescaped.
fn rows(text: &str, kind: &str) -> Vec<Vec<String>> {
    text.lines()
        .filter_map(|line| line.strip_prefix(kind)?.strip_prefix('\t'))
        .map(|rest| rest.split('\t').map(unescape).collect())
        .collect()
}

fn unescape(field: &str) -> String {
    let mut chars = field.chars();
    std::iter::from_fn(|| match chars.next()? {
        '\\' => chars.next().map(|escaped| match escaped {
            't' => '\t',
            'n' => '\n',
            backslash => backslash,
        }),
        plain => Some(plain),
    })
    .collect()
}

/// What the binary prints of the invalid reads that LENIENT lets through. They go to stderr as they
/// are read, which a run in this process cannot take back.
fn warned(argv: &[String]) -> Vec<String> {
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(argv)
        .output()
        .expect("the binary runs");
    let starts = [
        "Ignoring SAM validation error",
        "Error parsing text SAM file.",
        "Line: ",
    ];
    String::from_utf8_lossy(&run.stderr)
        .lines()
        .filter(|line| starts.iter().any(|start| line.starts_with(start)))
        .map(str::to_string)
        .collect()
}

/// What a BAM holds past its header: the bytes of each record in hexadecimal, on a line of its own.
fn records(compressed: &[u8]) -> String {
    let bam = gatk_engine::bgzf::decompress_all(compressed).expect("a BAM");
    let int = |at: usize| u32::from_le_bytes(std::array::from_fn(|byte| bam[at + byte])) as usize;
    let mut at = 8 + int(4);
    let references = int(at);
    at += 4;
    for _ in 0..references {
        at += 8 + int(at);
    }
    let mut records = Vec::new();
    while at < bam.len() {
        let record = &bam[at + 4..at + 4 + int(at)];
        at += 4 + record.len();
        records.push(
            record
                .iter()
                .map(|byte| format!("{byte:02x}"))
                .collect::<String>(),
        );
    }
    records.join("\n")
}

#[test]
fn every_case_is_the_reference_s_answer() {
    let here = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let text = corpus::read_golden(&here.join("tests/data/read_inputs.txt.gz"));

    // The dump's working directory, its inputs included. This is the only test in this binary, so
    // moving the process into it races nothing.
    let root = std::env::temp_dir().join(format!("gatk-cli-read-inputs-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(root.join("inputs")).expect("a scratch directory");
    for entry in std::fs::read_dir(here.join("../../tools/argument-conformance/read_inputs"))
        .expect("the inputs")
    {
        let entry = entry.expect("an input");
        std::fs::copy(entry.path(), root.join("inputs").join(entry.file_name())).expect("a copy");
    }
    std::env::set_current_dir(&root).expect("the scratch directory");

    // A message naming a file by its absolute path names the dump's directory; ours is this one.
    let theirs = rows(&text, "cwd").remove(0).remove(0);
    let ours = std::env::current_dir()
        .expect("the scratch directory")
        .display()
        .to_string();

    let (errors, kinds, lines, warnings) = (
        rows(&text, "error"),
        rows(&text, "kind"),
        rows(&text, "line"),
        rows(&text, "warned"),
    );
    let mut wrong = Vec::new();
    for row in rows(&text, "argv") {
        let (case, argv) = row.split_first().expect("a case");
        let dir = format!("read-inputs/{case}");
        std::fs::create_dir_all(&dir).expect("the case's directory");
        let run = gatk_cli::run(argv);
        let (status, printed) = match errors.iter().find(|error| error[0] == *case) {
            Some(error) => {
                let (class, message) = error[1].split_once(':').expect("class:message");
                let message = message.replace(&theirs, &ours);
                let kind = &kinds.iter().find(|kind| kind[0] == *case).expect("a kind")[1];
                // `mainEntry`'s status for each handler, and what `handleNonUserException` prints.
                match kind.as_str() {
                    "commandline" => (main_entry::exit_status(Failure::CommandLine), message),
                    "user" => (main_entry::exit_status(Failure::User), message),
                    // `Throwable.toString`, which leaves out a message there is none of.
                    _ if message == "null" => (
                        main_entry::exit_status(Failure::Other),
                        format!("{class}\n"),
                    ),
                    _ => (
                        main_entry::exit_status(Failure::Other),
                        format!("{class}: {message}"),
                    ),
                }
            }
            None => (0, String::new()),
        };
        if run.status != status || !run.stderr.contains(&printed) {
            wrong.push(format!(
                "{case}: exit {} for {status}, expected {printed}\n{}",
                run.status, run.stderr
            ));
            continue;
        }
        if argv.iter().any(|argument| argument == "LENIENT") {
            let printed = warned(argv);
            let expected: Vec<String> = warnings
                .iter()
                .filter(|line| line[0] == *case)
                .map(|line| line[1].replace(&theirs, &ours))
                .collect();
            let mut each = 0..printed.len().max(expected.len());
            if let Some(at) = each.find(|at| printed.get(*at) != expected.get(*at)) {
                let (printed, expected) = (printed.get(at), expected.get(at));
                wrong.push(format!(
                    "{case}: warning {at} is {printed:?} for {expected:?}"
                ));
            }
        }
        let mut files: Vec<&str> = lines
            .iter()
            .filter(|line| line[0] == *case)
            .map(|line| line[1].as_str())
            .collect();
        files.dedup();
        for file in files {
            let expected: Vec<&str> = lines
                .iter()
                .filter(|line| line[0] == *case && line[1] == file)
                .map(|line| line[2].as_str())
                .collect();
            let bytes = std::fs::read(format!("{dir}/{file}")).unwrap_or_default();
            let produced = match file.ends_with(".bam") {
                true => records(&bytes),
                false => bytes.iter().map(|byte| char::from(*byte)).collect(),
            };
            let produced: Vec<&str> = produced
                .split('\n')
                .filter(|line| !line.starts_with("@PG") && !line.starts_with("##"))
                .collect();
            if let Some(at) = (0..expected.len().max(produced.len()))
                .find(|&at| expected.get(at) != produced.get(at))
            {
                wrong.push(format!(
                    "{case}: {file} line {at}\n  expected {:?}\n  produced {:?}",
                    expected.get(at),
                    produced.get(at)
                ));
            }
        }
    }
    let _ = std::fs::remove_dir_all(&root);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
