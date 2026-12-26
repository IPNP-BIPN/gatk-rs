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
            // `Main` has a status of its own for want of memory.
            let status = if class.ends_with("OutOfMemoryError") {
                137
            } else {
                3
            };
            run.status.code() == Some(status) && said.contains(&line) && !output.exists()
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

/// The block of `file` without its last eight bytes and header, damaged as `kind` says, and closed
/// again: only the size in its header follows.
fn damaged(file: &[u8], kind: &str, n: usize) -> Vec<u8> {
    let size = usize::from(u16::from_le_bytes([file[16], file[17]])) + 1;
    let mut data = file[18..size - 8].to_vec();
    match kind {
        "bit" => data[n / 8] ^= 1 << (n % 8),
        "cut" => data.truncate(n),
        _ => {}
    }
    let length = u16::try_from(data.len() + 25).expect("a block's size");
    [&file[..16], &length.to_le_bytes(), &data, &file[size - 8..]].concat()
}

#[test]
fn a_damaged_block_is_read_or_refused_as_the_reference_does() {
    use rayon::prelude::*;
    use sha2::{Digest, Sha256};
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/pathseq_kmers.txt.gz"),
    );
    let root = tempfile::tempdir().expect("a folder");
    let blocks: std::collections::HashMap<&str, Vec<u8>> = (golden.lines())
        .filter_map(|line| line.strip_prefix("block\t")?.split_once('='))
        .map(|(name, bytes)| (name, corpus::decode_base64(bytes)))
        .collect();
    let rows: Vec<&str> = (golden.lines())
        .filter(|line| {
            ["bit\t", "cut\t", "made\t"]
                .iter()
                .any(|kind| line.starts_with(kind))
        })
        .collect();
    let wrong: Vec<String> = (rows.par_iter())
        .filter_map(|row| {
            let (label, expected) = row.split_once('=')?;
            let fields: Vec<&str> = label.split('\t').collect();
            let [kind, name, how, n] = fields[..] else {
                panic!("{label}")
            };
            let block = &blocks[name];
            let directory = root.path().join(label.replace('\t', "-"));
            std::fs::create_dir_all(&directory).unwrap();
            let fasta = directory.join("host.fasta.gz");
            std::fs::write(&fasta, damaged(block, kind, n.parse().unwrap())).unwrap();
            if how == "indexed" {
                let size = usize::from(u16::from_le_bytes([block[16], block[17]])) + 1;
                let text = u32::from_le_bytes(block[size - 4..size].try_into().unwrap());
                let fai = format!("c\t{0}\t3\t{0}\t{1}\n", text - 4, text - 3);
                std::fs::write(directory.join("host.fasta.gz.fai"), fai).unwrap();
                std::fs::write(directory.join("host.fasta.gz.gzi"), [0; 8]).unwrap();
            }
            let output = directory.join("out.hss");
            let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
                .args(["PathSeqBuildKmers", "--kmer-size", "5", "--reference"])
                .arg(&fasta)
                .arg("--output")
                .arg(&output)
                .output()
                .expect("the port runs");
            let said =
                String::from_utf8_lossy(&run.stderr).replace(directory.to_str().unwrap(), "<dir>");
            let port = match std::fs::read(&output) {
                Ok(set) if run.status.success() => (Sha256::digest(set)[..8].iter())
                    .map(|byte| format!("{byte:02x}"))
                    .collect(),
                _ => said.lines().last().unwrap_or_default().to_string(),
            };
            let same = match expected.split_once(':') {
                None => port == expected,
                Some((class, message)) => {
                    let line = match message {
                        "null" => class.to_string(),
                        message => format!("{class}: {}", message.replace("\\t", "\t")),
                    };
                    run.status.code() == Some(3) && said.contains(&line) && !output.exists()
                }
            };
            let _ = std::fs::remove_dir_all(&directory);
            (!same).then(|| format!("{label}\n  GATK {expected}\n  port {port}"))
        })
        .collect();
    assert!(rows.len() > 5000, "{} rows", rows.len());
    let first = wrong[..wrong.len().min(400)].join("\n");
    assert!(
        wrong.is_empty(),
        "{} of {}:\n{first}",
        wrong.len(),
        rows.len()
    );
}
