//! What the tests of a dump of command lines share: its files, and each run held to GATK's.

use std::collections::HashMap;
use std::path::Path;

pub fn unescaped(text: &str) -> String {
    let mut out = String::new();
    let mut letters = text.chars();
    while let Some(letter) = letters.next() {
        out.push(match (letter, letter == '\\') {
            (_, true) => match letters.next() {
                Some('n') => '\n',
                Some('t') => '\t',
                Some('r') => '\r',
                other => other.expect("an escape"),
            },
            _ => letter,
        });
    }
    out
}

/// What the dump digests of the text outputs: their lines but for the headers'.
pub fn written(out: &Path, root: &str) -> String {
    // The part files of a folder are files beside it.
    let listed = |folder: &Path| -> Vec<_> {
        let entries = std::fs::read_dir(folder).expect("a folder");
        entries
            .map(|entry| entry.expect("an entry").path())
            .collect()
    };
    let name = |path: &Path| {
        path.file_name()
            .expect("a name")
            .to_string_lossy()
            .into_owned()
    };
    for folder in listed(out).into_iter().filter(|path| path.is_dir()) {
        for part in listed(&folder) {
            let beside = format!("{}-{}", name(&folder), name(&part));
            std::fs::rename(&part, out.join(beside)).expect("a move");
        }
        std::fs::remove_dir(&folder).expect("an empty folder");
    }
    let mut files: Vec<_> = (std::fs::read_dir(out).expect("a folder"))
        .map(|file| file.expect("a file").path())
        .collect();
    files.sort();
    let mut all = Vec::new();
    for file in files {
        let extension = file
            .extension()
            .map(|text| text.to_string_lossy().to_string());
        let dated = file.to_string_lossy().ends_with(".tar.gz");
        if dated || matches!(extension.as_deref(), Some("bai" | "idx" | "zip" | "pdf")) {
            continue;
        }
        all.extend_from_slice(file.file_name().expect("a name").as_encoded_bytes());
        all.push(b'\n');
        let mut text = std::fs::read(&file).expect("an output");
        let mut binary = matches!(
            extension.as_deref(),
            Some("bam" | "cram" | "tbi" | "sbi" | "index")
        );
        if extension.as_deref() == Some("cram") {
            // Without the file's name, that the definition of the file has for an id.
            text = text[26..].to_vec();
        }
        if extension.as_deref() == Some("sbi") {
            // Without the length of the compressed file and the offsets in it.
            text = text[12..68].to_vec();
        }
        if matches!(extension.as_deref(), Some("bam" | "gz" | "tbi")) {
            let rest;
            (text, rest) = inflated(&text);
            // A file that is not read to its end is no text.
            binary |= !rest.is_empty();
            text.extend_from_slice(&rest);
        }
        if binary {
            // Past the text of a BAM's header, which holds the command line.
            let from = match text.get(4..8) {
                Some(length) if extension.as_deref() == Some("bam") && text[0] == b'B' => {
                    8 + u32::from_le_bytes(length.try_into().expect("four bytes")) as usize
                }
                _ => 0,
            };
            all.extend_from_slice(&text[from..]);
            continue;
        }
        let text = text.strip_suffix(b"\n").unwrap_or(&text);
        for line in text
            .split(|byte| *byte == b'\n')
            .filter(|_| !text.is_empty())
        {
            if !["##", "@", "#:GATK", "# Started on: "]
                .iter()
                .any(|head| line.starts_with(head.as_bytes()))
            {
                // Each run here has a folder of its own, for the one all the dump's share.
                let line = String::from_utf8_lossy(line)
                    .replace(out.to_str().expect("a path"), "<dir>/out")
                    .replace(root, "<dir>");
                all.extend_from_slice(line.as_bytes());
                all.push(b'\n');
            }
        }
    }
    match all.is_empty() {
        true => "-".to_string(),
        false => gatk_tools::gather_bam_files::md5_of_reader(&all[..]).expect("a digest"),
    }
}

/// What the blocks of a file hold, up to one that does not read, and the file from there on.
fn inflated(file: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let (mut all, mut rest) = (Vec::new(), file);
    while let Some(header) = rest.get(..18) {
        let size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        let Some(block) = rest.get(..size) else {
            break;
        };
        let mut reader = htsjdk_bgzf::read::BgzfReader::new(block);
        reader.set_check_crcs(true);
        let from = all.len();
        if std::io::Read::read_to_end(&mut reader, &mut all).is_err() {
            all.truncate(from);
            break;
        }
        rest = &rest[size..];
    }
    (all, rest.to_vec())
}

/// A golden's command lines by tool, and its runs, its files written under `input`.
pub fn read<'a>(
    golden: &'a str,
    input: &Path,
) -> (HashMap<&'a str, &'a str>, Vec<(&'a str, &'a str)>) {
    let (mut tools, mut runs) = (HashMap::new(), Vec::new());
    for row in golden.lines() {
        let (kind, rest) = row.split_once(' ').unwrap_or((row, ""));
        match kind {
            "file" => {
                let (name, bytes) = rest.split_once('=').expect("a file");
                let path = input.join(name);
                std::fs::create_dir_all(path.parent().expect("a folder")).expect("a folder");
                std::fs::write(path, gatk_corpus::decode_base64(bytes)).expect("a file");
            }
            "copy" => {
                let (name, of) = rest.split_once('=').expect("a copy");
                let path = input.join(name);
                std::fs::create_dir_all(path.parent().expect("a folder")).expect("a folder");
                std::fs::copy(input.join(of), path).expect("a copy");
            }
            "tool" => {
                let (name, line) = rest.split_once('\t').expect("a tool");
                tools.insert(name, line);
            }
            "run" => runs.push(rest.split_once('\t').expect("a run")),
            _ => {}
        }
    }
    (tools, runs)
}

/// How a run differs from what GATK `expected`, in a process of its own: the tools of one share
/// GATK's random generator.
pub fn differs(
    label: &str,
    arguments: &[String],
    expected: &str,
    out: &Path,
    root: &str,
) -> Option<String> {
    let ended = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments)
        .output()
        .expect("a run");
    let exit = ended.status.code().unwrap_or(-1);
    let stderr = String::from_utf8_lossy(&ended.stderr);
    if let Some(answer) = expected.strip_prefix("ok ") {
        let (digest, returned) = answer.split_once(' ').unwrap_or((answer, "null"));
        let stdout = String::from_utf8_lossy(&ended.stdout);
        // An index of a file in several blocks holds where each is once deflated.
        if label.contains(" max-variants-per-shard ") {
            for file in std::fs::read_dir(out).expect("a folder") {
                let file = file.expect("a file").path();
                if file.extension().is_some_and(|text| text == "tbi") {
                    std::fs::write(file, "").expect("an empty index");
                }
            }
        }
        let ours = written(out, root);
        let same = returned == "null"
            || stdout.contains(&format!(
                "Tool returned:\n{}\n",
                returned.replace("<out>", out.to_str().expect("a path"))
            ));
        return (exit != 0 || ours != *digest || !same)
            .then(|| format!("{label}: {exit} {ours} for {digest} {returned}\n{stdout}{stderr}"));
    }
    // GATK does not end: the port refuses the run.
    if expected == "endless" {
        return Some(format!("{label}: {exit} for no end\n  port {stderr}"));
    }
    let (class, message) = expected.split_once(':').expect("a class");
    // Each run here has a folder of its own, for the one all the dump's share.
    let message = unescaped(message)
        .replace("<dir>/out/", &format!("{}/", out.display()))
        .replace("<dir>", root);
    let status = match class {
        _ if class.starts_with("org.broadinstitute.barclay.argparser.CommandLine") => 1,
        _ if class.contains("UserException") => 2,
        // No handler of `mainEntry` takes an error: Java ends on it.
        "java.lang.StackOverflowError" => 1,
        // Its message is no part of what GATK prints: the tool has said what is wrong.
        "org.broadinstitute.hellbender.exceptions.PicardNonZeroExitException" => {
            return (exit != 4)
                .then(|| format!("{label}: {exit} for 4\n  GATK {class}\n  port {stderr}"));
        }
        _ => 3,
    };
    // Java prints an exception without a message by its class alone.
    let message = match message.as_str() {
        "null" => class.to_string(),
        // What Spark says of a failed task names the host, and where its Java stood.
        _ => match message.split_once(" executor driver): ") {
            Some((_, cause)) => cause.lines().next().unwrap_or_default().to_string(),
            None => message,
        },
    };
    // The executor's own line, over what the run ends with.
    let in_a_task = expected.contains(" executor driver): ");
    let logged = !in_a_task || stderr.contains("ERROR Executor - Exception in task ");
    // The job that writes ends with no word of its cause, which only the log has.
    let last = |start| stderr.lines().rfind(|line: &&str| line.contains(start));
    let aborted = last("SparkException: ").is_some_and(|line| line.ends_with("Job aborted."));
    // The callers fail as the writer pulls their calls: it logs what was thrown, then the executor
    // does. GATK's own log has that order in each of these runs.
    let of_a_caller = ["HaplotypeCallerSpark", "ReadsPipelineSpark"].contains(&&*arguments[0]);
    let error = |line: &&str| line.contains("Exception") || line.starts_with("ERROR");
    let late = stderr
        .lines()
        .find(error)
        .is_some_and(|line| line.starts_with("ERROR"));
    let logged = logged && !(of_a_caller && message == "Job aborted." && late);
    let named = logged && !(in_a_task && aborted) && (status != 3 || stderr.contains(class));
    (exit != status || !named || !stderr.contains(message.trim_end())).then(|| {
        format!("{label}: {exit} for {status}\n  GATK {class}: {message}\n  port {stderr}")
    })
}
