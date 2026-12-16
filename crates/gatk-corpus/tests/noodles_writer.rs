//! The gate for moving BAM writing onto noodles-bam: every BAM a golden carries is read and written
//! again by htsjdk-rs and by noodles, and the two outputs must hold the same bytes once inflated.
//!
//! The header and the records are compared apart, because htsjdk's `SAMFileWriterImpl` stamps the
//! sort order and the current version onto the header it writes (GATK behaviour, kept on top of
//! noodles), while the records must match byte for byte. Each difference is printed with the first
//! record and field it touches; the test fails on a record difference that is not listed in
//! `KNOWN` with its reason.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

use htsjdk_bam::reader::BamReader;
use htsjdk_bam::writer::BamWriter;
use noodles::bam;
use noodles::sam::alignment::io::Write as _;

/// What noodles-bam 0.100 refuses to write and htsjdk writes, with the rule each breaks. Both are
/// divergences gatk-rs takes (htsjdk-rs decision 0056; Benjamin, 2026-12-16): it refuses such a
/// record by name, as noodles does, where GATK writes it. docs/known-limits.md lists the goldens.
const KNOWN_REFUSALS: &[(&str, &str)] = &[
    (
        "read length-sequence length mismatch",
        "SAM spec 1.4 (CIGAR): the read bases the CIGAR consumes must equal SEQ's length; fixtures \
         malformed on purpose, which htsjdk writes",
    ),
    (
        "invalid reference sequence ID",
        "SAM spec 4.2 (refID): -1 <= refID < n_ref; ConvertHeaderlessShard's records name \
         references its empty header lacks",
    ),
];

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

/// Every BGZF run in a golden that inflates to a BAM, with where it was found.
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

/// Where the records start in an inflated BAM: after the magic, the text and the dictionary.
fn records_start(inflated: &[u8]) -> usize {
    let word = |at: usize| i32::from_le_bytes(inflated[at..at + 4].try_into().unwrap()) as usize;
    let mut at = 8 + word(4);
    let references = word(at);
    at += 4;
    for _ in 0..references {
        at += 4 + word(at) + 4;
    }
    at
}

/// Each record's bytes, block size included.
fn records(region: &[u8]) -> Vec<&[u8]> {
    let mut out = Vec::new();
    let mut at = 0;
    while at + 4 <= region.len() {
        let size = u32::from_le_bytes(region[at..at + 4].try_into().unwrap()) as usize;
        let end = (at + 4 + size).min(region.len());
        out.push(&region[at..end]);
        at = end;
    }
    out
}

fn htsjdk_rewrite(inflated: &[u8]) -> Result<Vec<u8>, String> {
    let reader = BamReader::new(inflated).map_err(|e| format!("{e:?}"))?;
    let header = reader.header.text.clone();
    let records: Vec<_> = reader
        .collect::<Result<_, _>>()
        .map_err(|e| format!("{e:?}"))?;
    // The JDK deflater port panics in a debug build on one golden (`gkl-deflate` trees.rs:542,
    // subtract with overflow); only the inflated bytes are compared, so another deflater does.
    let mut writer =
        BamWriter::with_compression(Vec::new(), &header, 1, htsjdk_bgzf::Deflater::Gkl)
            .map_err(|e| e.to_string())?;
    for record in &records {
        writer.write(record).map_err(|e| format!("{e:?}"))?;
    }
    Ok(gatk_corpus::inflate_bgzf(
        &writer.finish().map_err(|e| e.to_string())?,
    ))
}

fn noodles_rewrite(compressed: &[u8]) -> Result<Vec<u8>, String> {
    let mut reader = bam::io::Reader::new(compressed);
    let header = reader.read_header().map_err(|e| e.to_string())?;
    let records: Vec<_> = reader
        .record_bufs(&header)
        .collect::<Result<_, _>>()
        .map_err(|e| e.to_string())?;
    let mut writer = bam::io::Writer::new(Vec::new());
    writer.write_header(&header).map_err(|e| e.to_string())?;
    for record in &records {
        writer
            .write_alignment_record(&header, record)
            .map_err(|e| e.to_string())?;
    }
    let mut bytes = writer.into_inner().finish().map_err(|e| e.to_string())?;
    bytes.flush().ok();
    Ok(gatk_corpus::inflate_bgzf(&bytes))
}

/// The first byte where two records differ, named by the BAM record layout (SAM spec 4.2).
fn field_at(offset: usize, record: &[u8]) -> &'static str {
    let l_read_name = record.get(12).copied().unwrap_or(0) as usize;
    let n_cigar = u16::from_le_bytes([record[16], record[17]]) as usize;
    let l_seq = u32::from_le_bytes(record[20..24].try_into().unwrap()) as usize;
    let name_end = 36 + l_read_name;
    let cigar_end = name_end + 4 * n_cigar;
    let seq_end = cigar_end + l_seq.div_ceil(2);
    let qual_end = seq_end + l_seq;
    match offset {
        0..4 => "block_size",
        4..8 => "refID",
        8..12 => "pos",
        12 => "l_read_name",
        13 => "mapq",
        14..16 => "bin",
        16..18 => "n_cigar_op",
        18..20 => "flag",
        20..24 => "l_seq",
        24..28 => "next_refID",
        28..32 => "next_pos",
        32..36 => "tlen",
        o if o < name_end => "read_name",
        o if o < cigar_end => "cigar",
        o if o < seq_end => "seq",
        o if o < qual_end => "qual",
        _ => "tags",
    }
}

#[test]
fn noodles_writes_the_records_htsjdk_rs_writes() {
    let mut written = 0usize;
    let mut header_differences = Vec::new();
    let mut record_differences = Vec::new();
    let mut bin_differences = Vec::new();
    let mut refused = Vec::new();
    for golden in goldens() {
        for (at, compressed) in bams(&golden) {
            let inflated = gatk_corpus::inflate_bgzf(&compressed);
            let (ours, theirs) = match (htsjdk_rewrite(&inflated), noodles_rewrite(&compressed)) {
                (Ok(ours), Ok(theirs)) => (ours, theirs),
                (ours, theirs) => {
                    refused.push(format!(
                        "{at}: htsjdk-rs {:?}, noodles {:?}",
                        ours.err(),
                        theirs.err()
                    ));
                    continue;
                }
            };
            written += 1;
            let (o, t) = (records_start(&ours), records_start(&theirs));
            if ours[..o] != theirs[..t] {
                let text = |b: &[u8]| String::from_utf8_lossy(&b[12.min(b.len())..]).into_owned();
                let (a, b) = (text(&ours[..o]), text(&theirs[..t]));
                let line = a.lines().zip(b.lines()).find(|(x, y)| x != y);
                header_differences.push(format!("{at}: first differing line {line:?}"));
            }
            let (ro, rt) = (records(&ours[o..]), records(&theirs[t..]));
            if ro.len() != rt.len() {
                record_differences.push(format!(
                    "{at}: {} records, noodles {}",
                    ro.len(),
                    rt.len()
                ));
                continue;
            }
            // The bin field apart: htsjdk writes 0 for a read with no alignment start and on a
            // reference longer than 2^29, where noodles computes `reg2bin`. Every other byte of
            // every record must match.
            let without_bin = |r: &[u8]| [&r[..14.min(r.len())], &r[16.min(r.len())..]].concat();
            if ro.iter().zip(&rt).any(|(a, b)| a[14..16] != b[14..16]) {
                bin_differences.push(at.clone());
            }
            if let Some((n, (a, b))) = ro
                .iter()
                .zip(&rt)
                .enumerate()
                .find(|(_, (a, b))| without_bin(a) != without_bin(b))
            {
                let offset = a
                    .iter()
                    .zip(b.iter())
                    .position(|(x, y)| x != y)
                    .unwrap_or(a.len().min(b.len()));
                record_differences.push(format!(
                    "{at}: record {n} differs first in {} (byte {offset}); htsjdk-rs {:?}, noodles {:?}",
                    field_at(offset, a),
                    &a[offset.saturating_sub(4)..(offset + 8).min(a.len())],
                    &b[offset.saturating_sub(4)..(offset + 8).min(b.len())],
                ));
            }
        }
    }
    println!("BAMs rewritten by both: {written}");
    println!("refused by one or both ({}):", refused.len());
    refused.iter().for_each(|line| println!("  {line}"));
    println!("header differences ({}):", header_differences.len());
    header_differences
        .iter()
        .for_each(|line| println!("  {line}"));
    println!(
        "BAMs whose bin field differs, and nothing else ({}):",
        bin_differences.len()
    );
    println!("record differences ({}):", record_differences.len());
    record_differences
        .iter()
        .for_each(|line| println!("  {line}"));
    let unknown_refusals: Vec<_> = refused
        .iter()
        .filter(|line| !KNOWN_REFUSALS.iter().any(|(why, _)| line.contains(why)))
        .collect();
    assert!(written > 0, "no BAM found in the goldens");
    assert!(header_differences.is_empty(), "header differences");
    assert!(record_differences.is_empty(), "record differences");
    assert!(
        unknown_refusals.is_empty(),
        "refusals not in KNOWN_REFUSALS: {unknown_refusals:?}"
    );
}
