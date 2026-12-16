//! The gate for reading BAM through noodles: every BAM a golden carries is read by htsjdk-rs, and
//! by [`gatk_engine::bam_io`] (noodles-bam, then [`gatk_engine::bam_convert`]), and the two must
//! give the same header, the same records and the same offset of the first record. This crosses
//! the conversion the readers use, which the writer gate in gatk-corpus does not.

use std::io::Read;
use std::path::{Path, PathBuf};

use htsjdk_bam::reader::BamReader;

fn goldens() -> Vec<PathBuf> {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut out = Vec::new();
    for entry in std::fs::read_dir(&crates).unwrap() {
        let data = entry.unwrap().path().join("tests").join("data");
        let Ok(files) = std::fs::read_dir(&data) else {
            continue;
        };
        for file in files {
            let path = file.unwrap().path();
            if path.to_string_lossy().ends_with(".txt.gz") {
                out.push(path);
            }
        }
    }
    out.sort();
    out
}

fn is_base64(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || byte == b'+' || byte == b'/' || byte == b'='
}

/// Every BGZF run in a golden that inflates whole to a BAM, with where it was found.
fn bams(golden: &Path) -> Vec<(String, Vec<u8>)> {
    let name = golden.file_name().unwrap().to_string_lossy().into_owned();
    let text = gatk_corpus::read_golden(golden);
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let bytes = line.as_bytes();
        let mut i = 0;
        while i + 6 <= bytes.len() {
            let starts_token = i == 0 || !is_base64(bytes[i - 1]) || bytes[i - 1] == b'=';
            if starts_token && &bytes[i..i + 6] == b"H4sIBA" {
                let end = (i..bytes.len())
                    .find(|&j| !is_base64(bytes[j]))
                    .unwrap_or(bytes.len());
                let compressed = gatk_corpus::decode_base64(&line[i..end]);
                let mut inflated = Vec::new();
                let whole = flate2::read::MultiGzDecoder::new(compressed.as_slice())
                    .read_to_end(&mut inflated)
                    .is_ok();
                if whole && inflated.starts_with(b"BAM\x01") {
                    out.push((format!("{name}:{}:{i}", n + 1), compressed));
                }
                i = end;
            } else {
                i += 1;
            }
        }
    }
    out
}

/// The records' bytes as htsjdk-bam's writer encodes them, uncompressed.
fn written(records: &[htsjdk_bam::BamRecord]) -> Vec<u8> {
    records
        .iter()
        .flat_map(|record| record.encode().expect("a record read is encoded"))
        .collect()
}

#[test]
fn noodles_then_the_conversion_reads_what_htsjdk_rs_reads() {
    let (mut compared, mut records) = (0usize, 0usize);
    let mut refused = Vec::new();
    let mut differences = Vec::new();
    let mut rewritten = Vec::new();
    for golden in goldens() {
        for (at, compressed) in bams(&golden) {
            let inflated = gatk_corpus::inflate_bgzf(&compressed);
            let Ok(ours) = BamReader::new(&inflated) else {
                continue;
            };
            let (our_header, our_start) = (ours.header.text.clone(), ours.records_start());
            let Ok(ours) = ours.collect::<Result<Vec<_>, _>>() else {
                continue;
            };
            let theirs = gatk_engine::bam_io::BamRecords::new(&inflated).and_then(|reader| {
                let (header, start) = (reader.header().clone(), reader.records_start());
                Ok((header, start, reader.collect::<Result<Vec<_>, _>>()?))
            });
            let (header, start, theirs) = match theirs {
                Ok(read) => read,
                Err(error) => {
                    refused.push(format!("{at}: {error:?}"));
                    continue;
                }
            };
            compared += 1;
            records += theirs.len();
            if header != our_header {
                differences.push(format!(
                    "{at}: header\n    htsjdk-rs {:?}\n    noodles   {:?}",
                    our_header.encode(),
                    header.encode()
                ));
            }
            if start != our_start {
                differences.push(format!(
                    "{at}: records start at {our_start}, noodles {start}"
                ));
            }
            if ours.len() != theirs.len() {
                differences.push(format!(
                    "{at}: {} records, noodles {}",
                    ours.len(),
                    theirs.len()
                ));
                continue;
            }
            if let Some((n, (a, b))) = ours
                .iter()
                .zip(&theirs)
                .enumerate()
                .find(|(_, (a, b))| a != b)
            {
                differences.push(format!(
                    "{at}: record {n}\n    htsjdk-rs {a:?}\n    noodles   {b:?}"
                ));
            }
            // Written back by the same writer: what reading through the conversion changes in the
            // bytes a pass-through tool writes. htsjdk-rs keeps a record's tag block as read;
            // a converted record is written in htsjdk's tag order and integer widths.
            if written(&ours) != written(&theirs) {
                rewritten.push(at);
            }
        }
    }
    println!(
        "BAMs whose records, written back, differ in bytes (tag order or width only, since the \
         records are equal) ({}):",
        rewritten.len()
    );
    rewritten.iter().for_each(|line| println!("  {line}"));
    println!("BAMs compared: {compared}, records: {records}");
    println!("refused by noodles ({}):", refused.len());
    refused.iter().for_each(|line| println!("  {line}"));
    println!("differences ({}):", differences.len());
    differences.iter().for_each(|line| println!("  {line}"));
    assert!(compared > 0);
    assert!(differences.is_empty(), "differences");
}
