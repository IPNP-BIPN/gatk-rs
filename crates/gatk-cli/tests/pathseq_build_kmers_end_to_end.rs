//! `PathSeqBuildKmers` replayed against GATK 4.7.0.0 over each FASTA of its golden: the file it
//! writes, byte for byte, or how it refuses.
//!
//! Golden from `tools/readfilter-conformance/PathSeqBuildKmersDump.java`, whose runs carry their
//! files: the FASTA first, then the index, the block index and the dictionary beside it.

use gatk_corpus as corpus;

/// What the port refuses in words of its own.
const PORT_LIMITS: [&str; 0] = [];

#[test]
fn every_reference_is_read_or_refused_as_the_reference_does() {
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/pathseq_kmers.txt.gz"),
    );
    let root = std::env::temp_dir().join(format!("gatk-rs-pathseq-kmers-{}", std::process::id()));
    let rows = |label: &str| -> Vec<(String, Vec<u8>)> {
        let prefix = format!("file\t{label}\t");
        let files = golden.lines().filter_map(|line| line.strip_prefix(&prefix));
        files
            .map(|row| {
                let (name, bytes) = row.split_once('=').expect("a file row");
                (name.to_string(), corpus::decode_base64(bytes))
            })
            .collect()
    };
    let (mut runs, mut written, mut wrong) = (0, 0, Vec::new());
    for line in golden.lines() {
        let Some((kind @ ("set" | "refused"), rest)) = line.split_once('\t') else {
            continue;
        };
        let (label, expected) = rest.split_once('=').expect("a result row");
        let directory = root.join(label);
        std::fs::create_dir_all(&directory).unwrap();
        let files = rows(label);
        for (name, bytes) in &files {
            std::fs::write(directory.join(name), bytes).unwrap();
        }
        let output = directory.join("out.hss");
        let spacing = if label.starts_with("wide") {
            "5000"
        } else {
            "1"
        };
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .arg("PathSeqBuildKmers")
            .arg("--reference")
            .arg(directory.join(&files[0].0))
            .arg("--output")
            .arg(&output)
            .args(["--kmer-size", "5", "--kmer-spacing", spacing])
            .output()
            .expect("the port runs");
        runs += 1;
        let said =
            String::from_utf8_lossy(&run.stderr).replace(directory.to_str().unwrap(), "<dir>");
        let same = if kind == "set" {
            written += 1;
            run.status.success()
                && std::fs::read(&output).is_ok_and(|it| it == corpus::decode_base64(expected))
        } else if PORT_LIMITS.contains(&label) {
            run.status.code() == Some(3) && said.contains("PortLimitation") && !output.exists()
        } else {
            let (class, message) = expected.split_once(':').expect("a class and a message");
            let line = match message {
                "null" => class.to_string(),
                message => format!("{class}: {}", message.replace("\\t", "\t")),
            };
            run.status.code() == Some(3) && said.contains(&line) && !output.exists()
        };
        if !same {
            wrong.push(format!(
                "{label}: {:?} {}\n    expected {}",
                run.status.code(),
                said.lines()
                    .find(|line| line.contains("xception") || line.contains("Limitation"))
                    .unwrap_or(""),
                &expected[..expected.len().min(200)]
            ));
        }
    }
    let _ = std::fs::remove_dir_all(&root);
    println!("{runs} runs, {written} of them wrote a set");
    assert!(
        wrong.is_empty(),
        "{} of {runs}:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
    assert!(written > 20, "the golden's runs over files of their own");
}
