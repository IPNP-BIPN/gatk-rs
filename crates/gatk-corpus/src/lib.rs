//! The conformance corpus, as it travels in every golden of this programme.
//!
//! One parser, used by every crate's tests. Two parsers would be two corpora: a golden says which
//! records the reference judged, and a second reading of those rows is a second set of records
//! that can differ in exactly the ways the goldens exist to catch.
//!
//! # The format
//!
//! A golden is gzipped text, one row per line, columns separated by tabs, the first column naming
//! the kind of row. The corpus rows are written by `ReadFilterDump.printCorpus` in
//! `tools/readfilter-conformance/ReadFilterDump.java`, which the other dumps call; this file
//! reads four kinds and ignores every other row, so a golden can carry its corpus and its
//! answers (`filter` rows and the like) side by side:
//!
//! ```text
//! sq      <index> <name> <length>
//! rg      <id> LB=<v> SM=<v> PL=<v> PU=<v> FO=<v>
//! record  <i> <name>|<flags>|<ref index>|<start>|<mapq>|<cigar>|<mate ref index>|<mate start>|
//!             <insert size>|<bases>|<quals>
//! tag     <i> <two-letter tag> <bytes|text> <value>
//! ```
//!
//! (The `record` row is one line; it is broken above only to fit.) The surprises:
//!
//! - `sq` rows are taken in file order and their index column is not read: the dump writes them
//!   in dictionary order, so the order is the index.
//! - `rg` rows carry exactly those five attributes, each printed through its Java getter, so an
//!   absent one is the text `null`. Any other read-group attribute never reaches the port.
//! - `record` rows are fields, not SAM text (see `records`), the qualities as comma-separated
//!   decimals and an empty column for none; `<i>` must count up from 0.
//! - `tag` rows come after their record and are applied once every record is read. Only two
//!   types travel: a `byte[]` as `bytes` (signed decimals), and everything else as `text`, its
//!   `String.valueOf`. So an integer tag arrives here as the string of its digits, not as an
//!   integer.
//!
//! # Reading this file without reading Rust
//!
//! - `&str` is a borrowed string, `&std::path::Path` a borrowed path; the caller keeps both.
//! - `.unwrap()` and `.expect("..")` take the value out of a `Result` or `Option`, and panic
//!   (abort the test with that message) when there is none. In a test reader of goldens the harness
//!   wrote, a row that does not parse is a broken golden, so a panic is the intended answer.
//! - `let Some(x) = y else { ... };` binds `x` when `y` holds a value and otherwise runs the block,
//!   which must leave (here, `continue`).
//! - `splitn(n, '\t')` splits into at most `n` pieces, the last keeping any further tabs.
//! - `..BamRecord::default()` fills every field not named from the default record.

use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
use htsjdk_bam::record::BamRecord;

/// Read and decompress a gzipped golden.
///
/// Every crate's tests call this for their own goldens, but the missing-file hint names the
/// `readfilters` suite whatever the file is; for any other golden it points at the wrong suite.
pub fn read_golden(path: &std::path::Path) -> String {
    use std::io::Read;
    let file = std::fs::File::open(path).unwrap_or_else(|e| {
        panic!(
            "{}: {e}. Regenerate with tools/conformance/run_suite.py --suites readfilters",
            path.display()
        )
    });
    let mut text = String::new();
    flate2::read::GzDecoder::new(file)
        .read_to_string(&mut text)
        .expect("the golden is not valid gzip");
    text
}

/// Decode a base64 field of a golden, standard alphabet, `=` padded.
///
/// Some fixtures are binary: the `ReadsDataSource` golden carries the BAM it queried and that
/// BAM's `.bai`, so the port reads the bytes the reference read rather than a file rebuilt to
/// match a description of them. Written out rather than pulled in, because a dependency to undo
/// `java.util.Base64` in a test is a dependency to audit for the life of the programme.
pub fn decode_base64(text: &str) -> Vec<u8> {
    fn value(byte: u8) -> Option<u32> {
        match byte {
            b'A'..=b'Z' => Some((byte - b'A') as u32),
            b'a'..=b'z' => Some((byte - b'a') as u32 + 26),
            b'0'..=b'9' => Some((byte - b'0') as u32 + 52),
            b'+' => Some(62),
            b'/' => Some(63),
            _ => None,
        }
    }

    // Six bits a character into `accumulator`; each time eight are available, the top eight of
    // the unread bits are one output byte. `<<` on a `u32` silently drops bits shifted past the
    // top, and `as u8` keeps only the low eight bits of what it is given, so the older bits
    // still sitting in `accumulator` never reach the output. Bits left over at the end (the
    // padding's) are dropped, which is what `=` means.
    let mut out = Vec::with_capacity(text.len() / 4 * 3);
    let mut accumulator = 0u32;
    let mut bits = 0u32;
    for byte in text.bytes() {
        let Some(value) = value(byte) else {
            continue; // padding and whitespace
        };
        // Any byte outside the alphabet is skipped, not refused, so this is more lenient than a
        // strict base64 decoder; it only ever reads text the harness itself encoded.
        accumulator = (accumulator << 6) | value;
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((accumulator >> bits) as u8);
        }
    }
    out
}

/// The header the reference judged the corpus against.
///
/// It travels in the golden because the resolved filters read the library, sample, platform and
/// contig lengths out of it: a port given a different header would be answering a different
/// question and could agree by accident.
///
/// Only `sq` and `rg` rows are read (module note). The result is a `SamHeader::new()` with those
/// filled in, so its `@HD` is the fresh header's and it has no programs or comments.
pub fn header(text: &str) -> SamHeader {
    let mut header = SamHeader::new();
    for line in text.lines() {
        let parts: Vec<&str> = line.split('\t').collect();
        match parts[0] {
            // `parts[1]`, the index, is skipped: the row order is the dictionary order.
            "sq" => header
                .sequences
                .push(SequenceRecord::new(parts[2], parts[3].parse().unwrap())),
            "rg" => {
                let mut group = ReadGroup::new(parts[1]);
                for field in &parts[2..] {
                    let (key, value) = field.split_once('=').expect("an @RG field is KEY=value");
                    // "null" is how the dump prints an absent attribute; setting it would make the
                    // port match on a string the reference never had.
                    if value != "null" {
                        group.attributes.set(key, value);
                    }
                }
                header.read_groups.push(group);
            }
            _ => {}
        }
    }
    header
}

/// The corpus, in the order the reference judged it.
///
/// **How**: two passes. The first builds a `BamRecord` from each `record` row's eleven
/// `|`-separated fields; the second attaches each `tag` row to the record its index names.
/// Fields the row does not carry (tags aside) keep `BamRecord::default()`'s values.
///
/// A read name or bases column containing `|` would break the eleven-field split, and the
/// assertion would say so rather than misread the row.
pub fn records(text: &str) -> Vec<BamRecord> {
    let mut records = Vec::new();
    for line in text.lines() {
        // Kind, index, then the fields as one piece. `parts` is an iterator: each `.next()` takes
        // the following piece, `None` when there is none.
        let mut parts = line.splitn(3, '\t');
        if parts.next() != Some("record") {
            continue;
        }
        let index: usize = parts
            .next()
            .expect("a record row has an index")
            .parse()
            .unwrap();
        let fields: Vec<&str> = parts
            .next()
            .expect("a record row has fields")
            .split('|')
            .collect();
        assert_eq!(
            fields.len(),
            11,
            "record {index} has {} fields",
            fields.len()
        );

        // Fields rather than a SAM line, because the corpus contains a record whose flags say
        // mapped while its reference is absent, which is one of the three criteria of
        // GATKRead.isUnmapped and exactly what htsjdk's reader refuses to parse
        // ("RNAME is not specified but flags indicate mapped"). Routing the corpus through SAM
        // text would drop the case the filter most needs.
        let mut record = BamRecord {
            read_name: fields[0].to_string(),
            flags: fields[1].parse().unwrap(),
            reference_index: fields[2].parse().unwrap(),
            alignment_start: fields[3].parse().unwrap(),
            mapping_quality: fields[4].parse().unwrap(),
            mate_reference_index: fields[6].parse().unwrap(),
            mate_alignment_start: fields[7].parse().unwrap(),
            inferred_insert_size: fields[8].parse().unwrap(),
            read_bases: fields[9].as_bytes().to_vec(),
            // `"".split(',')` yields one empty piece, which would not parse as a number, so a
            // record with no qualities is matched first.
            base_qualities: if fields[10].is_empty() {
                Vec::new()
            } else {
                fields[10].split(',').map(|q| q.parse().unwrap()).collect()
            },
            ..BamRecord::default()
        };
        // `getCigarString()` prints `*` for no CIGAR, which stays the default empty one.
        if fields[5] != "*" {
            record.cigar = htsjdk_bam::text_parse::parse_cigar(fields[5])
                .unwrap_or_else(|e| panic!("record {index} cigar does not parse: {e:?}"));
        }

        assert_eq!(
            records.len(),
            index,
            "records are out of order in the golden"
        );
        records.push(record);
    }

    // Tags travel on their own rows: an OA value ends with a semicolon, so any in-line separator
    // would collide with the data it carries. The type travels with them because `tp` is a byte
    // array, and printing one as text would carry its identity hash into the corpus.
    for line in text.lines() {
        // At most five pieces, so a value containing a tab stays whole.
        let mut parts = line.splitn(5, '\t');
        if parts.next() != Some("tag") {
            continue;
        }
        let index: usize = parts.next().unwrap().parse().unwrap();
        let name = parts.next().expect("a tag row has a name").as_bytes();
        let kind = parts.next().expect("a tag row has a type");
        let value = parts.next().expect("a tag row has a value");
        let parsed = match kind {
            "bytes" => htsjdk_bam::tag::TagValue::ByteArray {
                values: value
                    .split(',')
                    .filter(|v| !v.is_empty())
                    .map(|v| v.parse().expect("a signed byte"))
                    .collect(),
                unsigned: false,
            },
            // `text`: whatever the Java value's type was, it arrives as a string here.
            _ => htsjdk_bam::tag::TagValue::Str(value.to_string()),
        };
        records[index]
            .tags
            .insert(htsjdk_bam::Tag::new(&[name[0], name[1]]), parsed);
    }
    assert!(!records.is_empty(), "the golden carries no records");
    records
}

/// What a BGZF file (BAM, `.vcf.gz`) holds, whatever deflater wrote it: its blocks inflated and
/// joined. flate2 inflates, so the judge is not the writer it judges.
pub fn inflate_bgzf(bytes: &[u8]) -> Vec<u8> {
    use std::io::Read;
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(bytes)
        .read_to_end(&mut out)
        .expect("a BGZF stream");
    out
}

/// The 28-byte empty block the SAM specification ends every BGZF file with.
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// A golden compares what the file holds, not how it is stored (htsjdk-rs decision 0055): `ours`
/// must end with the end-of-file block and inflate to what `expected` inflates to, a BAM's `bin`
/// fields aside ([`without_bins`]).
pub fn assert_same_bgzf_content(label: &str, ours: &[u8], expected: &[u8]) {
    assert!(
        ours.ends_with(&BGZF_EOF),
        "{label}: no BGZF end-of-file block"
    );
    let (ours, expected) = (
        without_bins(inflate_bgzf(ours)),
        without_bins(inflate_bgzf(expected)),
    );
    assert!(
        !expected.is_empty(),
        "{label}: the golden inflates to nothing"
    );
    assert_eq!(
        ours.len(),
        expected.len(),
        "{label}: inflated length differs"
    );
    if let Some(at) = ours.iter().zip(&expected).position(|(a, b)| a != b) {
        panic!("{label}: first inflated byte difference at offset {at}");
    }
}

/// A run GATK finishes and gatk-rs refuses (htsjdk-rs decision 0056, docs/known-limits.md): GATK
/// writes a record whose CIGAR and SEQ lengths differ, which the SAM specification forbids. The
/// refusal must name the read and the rule.
pub fn assert_refused_by_the_spec(label: &str, message: &str, read: &str) {
    assert!(
        message.contains(&format!("Read {read}:"))
            && message.contains("SAM specification (1.4, CIGAR)"),
        "{label}: the refusal names neither the read {read} nor the rule: {message}"
    );
}

/// Where a BAM's records start in its inflated bytes: after the magic, the text and the
/// reference dictionary (SAM spec 4.2). `None` when the bytes are not a whole BAM header.
fn bam_records_start(inflated: &[u8]) -> Option<usize> {
    if !inflated.starts_with(b"BAM\x01") {
        return None;
    }
    let word = |at: usize| -> Option<usize> {
        let bytes = inflated.get(at..at.checked_add(4)?)?;
        usize::try_from(i32::from_le_bytes(bytes.try_into().ok()?)).ok()
    };
    let mut at = 8usize.checked_add(word(4)?)?;
    let references = word(at)?;
    at += 4;
    for _ in 0..references {
        at = at.checked_add(4 + word(at)? + 4)?;
    }
    (at <= inflated.len()).then_some(at)
}

/// Inflated BAM bytes with every record's `bin` field zeroed: the bin is derived from the position
/// and the CIGAR (SAM spec 4.2.1), and writers disagree on it for a read with no position and on a
/// reference longer than 2^29 (IPNP-BIPN/gatk-rs#1727). Anything that is not a BAM is left as it is.
pub fn without_bins(mut inflated: Vec<u8>) -> Vec<u8> {
    let Some(mut at) = bam_records_start(&inflated) else {
        return inflated;
    };
    while at + 4 <= inflated.len() {
        let size = u32::from_le_bytes(inflated[at..at + 4].try_into().unwrap()) as usize;
        if size >= 32 && at + 16 <= inflated.len() {
            inflated[at + 14..at + 16].fill(0);
        }
        at = at.saturating_add(4 + size);
    }
    inflated
}

/// Each record's bytes, its block size included; a record cut short is what is left.
fn bam_records(region: &[u8]) -> Vec<&[u8]> {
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

/// A BAM golden compared by what it holds (htsjdk-rs decision 0056): `ours` ends with the BGZF
/// end-of-file block and, inflated, holds the same header and the same records as `expected`,
/// each record's `bin` field aside. The bin is derived from the position and the CIGAR (SAM spec
/// 4.2.1), and writers disagree on it for a read with no position and on a reference longer than
/// 2^29 (IPNP-BIPN/gatk-rs#1727). An `expected` that is not gzip is compared byte for byte.
pub fn assert_same_bam(label: &str, ours: &[u8], expected: &[u8]) {
    if !expected.starts_with(&[0x1f, 0x8b]) {
        assert!(ours == expected, "{label}: the output differs");
        return;
    }
    assert!(
        ours.ends_with(&BGZF_EOF),
        "{label}: no BGZF end-of-file block"
    );
    let (ours, expected) = (inflate_bgzf(ours), inflate_bgzf(expected));
    let (Some(o), Some(e)) = (bam_records_start(&ours), bam_records_start(&expected)) else {
        panic!("{label}: not a whole BAM header");
    };
    if ours[..o] != expected[..e] {
        let text = |b: &[u8]| String::from_utf8_lossy(&b[8..]).into_owned();
        let (a, b) = (text(&ours[..o]), text(&expected[..e]));
        let line = a.lines().zip(b.lines()).find(|(x, y)| x != y);
        panic!("{label}: the header differs, first at {line:?}");
    }
    let (ours, expected) = (bam_records(&ours[o..]), bam_records(&expected[e..]));
    assert_eq!(ours.len(), expected.len(), "{label}: number of records");
    let without_bin = |r: &[u8]| [&r[..14.min(r.len())], &r[16.min(r.len())..]].concat();
    for (n, (a, b)) in ours.iter().zip(&expected).enumerate() {
        if without_bin(a) != without_bin(b) {
            let at = a.iter().zip(b.iter()).position(|(x, y)| x != y);
            panic!("{label}: record {n} differs, first at byte {at:?}");
        }
    }
}

/// Where each data block of a BGZF file starts in its inflated text, the end address of the last
/// data block and the file's end both mapping to the text's length.
fn inflated_starts(bgzf: &[u8]) -> std::collections::HashMap<u64, u64> {
    use std::io::BufRead;
    let mut reader = noodles::bgzf::io::Reader::new(bgzf);
    let mut starts = std::collections::HashMap::new();
    let mut text = 0u64;
    loop {
        let length = reader.fill_buf().expect("a BGZF stream").len();
        if length == 0 {
            break;
        }
        starts.insert(reader.virtual_position().compressed(), text);
        text += length as u64;
        reader.consume(length);
        // Where this block ends, which is also where the terminator starts.
        starts.insert(reader.position(), text);
    }
    starts.insert(reader.virtual_position().compressed(), text);
    starts.insert(reader.position(), text);
    starts.insert(bgzf.len() as u64, text);
    starts
}

/// A tabix index as what it points at: every virtual offset resolved to a position in the text of
/// the file it indexes, so two indexes of the same text deflated differently compare equal
/// (htsjdk-rs decision 0055). `indexed` is the BGZF file the index was built over.
pub fn tabix_content(tbi: &[u8], indexed: &[u8]) -> String {
    let index = noodles::tabix::io::Reader::new(tbi)
        .read_index()
        .expect("a tabix index");
    binning_content(&index, indexed)
}

/// [`tabix_content`] for a BAM's `.bai`.
pub fn bai_content(bai: &[u8], bam: &[u8]) -> String {
    let index = noodles::bam::bai::io::Reader::new(bai)
        .read_index()
        .expect("a BAI index");
    binning_content(&index, bam)
}

/// [`tabix_content`] for a Disq `.sbi`: its record offsets resolved, the BAM's length left out
/// because it is a property of the deflate bytes.
pub fn sbi_content(sbi: &[u8], bam: &[u8]) -> String {
    let starts = inflated_starts(bam);
    let word = |at: usize| u64::from_le_bytes(sbi[at..at + 8].try_into().expect("an SBI field"));
    assert_eq!(&sbi[..4], b"SBI\x01", "an SBI magic");
    // magic, file length, md5 (16), uuid (16), records, granularity, then the offsets.
    let (records, granularity, count) = (word(44), word(52), word(60) as usize);
    let offsets: Vec<String> = (0..count)
        .map(|n| {
            resolve(
                &starts,
                noodles::bgzf::VirtualPosition::from(word(68 + 8 * n)),
            )
        })
        .collect();
    format!(
        "md5 {:?} uuid {:?} records {records} granularity {granularity} offsets {}",
        &sbi[12..28],
        &sbi[28..44],
        offsets.join(" ")
    )
}

fn resolve(
    starts: &std::collections::HashMap<u64, u64>,
    position: noodles::bgzf::VirtualPosition,
) -> String {
    let start = starts
        .get(&position.compressed())
        .unwrap_or_else(|| panic!("{position:?} is not a block start of the indexed file"));
    (start + u64::from(position.uncompressed())).to_string()
}

fn binning_content(index: &noodles::tabix::Index, indexed: &[u8]) -> String {
    use noodles::csi::{binning_index::ReferenceSequence as _, BinningIndex as _};
    use std::fmt::Write;
    let starts = inflated_starts(indexed);
    let at = |position| resolve(&starts, position);
    let mut out = format!("{:?}\n", index.header());
    for (n, reference) in index.reference_sequences().iter().enumerate() {
        let mut bins: Vec<_> = reference.bins().iter().collect();
        bins.sort_by_key(|(id, _)| **id);
        for (id, bin) in bins {
            let chunks: Vec<String> = bin
                .chunks()
                .iter()
                .map(|chunk| format!("{}-{}", at(chunk.start()), at(chunk.end())))
                .collect();
            writeln!(out, "{n} bin {id}: {}", chunks.join(" ")).unwrap();
        }
        let linear: Vec<String> = reference.index().iter().map(|p| at(*p)).collect();
        writeln!(out, "{n} linear: {}", linear.join(" ")).unwrap();
        if let Some(metadata) = reference.metadata() {
            writeln!(
                out,
                "{n} metadata: {}-{} mapped {} unmapped {}",
                at(metadata.start_position()),
                at(metadata.end_position()),
                metadata.mapped_record_count(),
                metadata.unmapped_record_count()
            )
            .unwrap();
        }
    }
    writeln!(out, "unplaced {:?}", index.unplaced_unmapped_record_count()).unwrap();
    out
}

/// Output files as what they hold (htsjdk-rs decision 0055): a BGZF file (`.bam`, `.gz`, `.bgz`)
/// by its inflated bytes (a BAM's `bin` fields aside), a `.bai`, `.tbi` or `.sbi` by what it points at in the file it indexes
/// (`x.bam.bai` or `x.bai` beside `x.bam`). Every other file is left as it is.
pub fn by_content(files: &[(String, Vec<u8>)]) -> Vec<(String, Vec<u8>)> {
    let bytes = |name: &str| {
        files
            .iter()
            .find(|(other, _)| other == name)
            .map(|(_, bytes)| bytes.as_slice())
    };
    let is_bgzf = |bytes: &[u8]| bytes.starts_with(&[0x1f, 0x8b, 0x08, 0x04]);
    files
        .iter()
        .map(|(name, content)| {
            let indexed = |extension: &str| {
                let stem = name.strip_suffix(extension)?;
                bytes(stem).or_else(|| bytes(&format!("{stem}.bam")))
            };
            let judged = if let Some(bam) = indexed(".bai") {
                bai_content(content, bam).into_bytes()
            } else if let Some(gz) = indexed(".tbi") {
                tabix_content(content, gz).into_bytes()
            } else if let Some(bam) = indexed(".sbi") {
                sbi_content(content, bam).into_bytes()
            } else if is_bgzf(content) {
                without_bins(inflate_bgzf(content))
            } else {
                content.clone()
            };
            (name.clone(), judged)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bam_is_judged_by_its_records_with_the_bin_aside() {
        use flate2::Compression;
        use std::io::Write;
        let bgzf = |payload: &[u8], level| {
            // The BGZF extra field (`BC`), so that `by_content` takes it for BGZF; BSIZE is not read.
            let mut e = flate2::GzBuilder::new()
                .extra(vec![b'B', b'C', 2, 0, 0, 0])
                .write(Vec::new(), Compression::new(level));
            e.write_all(payload).unwrap();
            let mut out = e.finish().unwrap();
            out.extend_from_slice(&BGZF_EOF);
            out
        };
        let text = b"@HD\tVN:1.6\n";
        let mut bam = b"BAM\x01".to_vec();
        bam.extend_from_slice(&(text.len() as i32).to_le_bytes());
        bam.extend_from_slice(text);
        bam.extend_from_slice(&0i32.to_le_bytes());
        let mut record = 32i32.to_le_bytes().to_vec();
        record.extend_from_slice(&[0; 32]);
        record[12] = 1; // l_read_name, the NUL alone
        let mut other_bin = record.clone();
        other_bin[14] = 0x48; // bin 72 rather than 0
        let mut other_flag = record.clone();
        other_flag[18] = 4; // unmapped
        let file = |r: &[u8], level| bgzf(&[&bam[..], r].concat(), level);
        assert_same_bam("bin", &file(&record, 1), &file(&other_bin, 9));
        let caught = std::panic::catch_unwind(|| {
            assert_same_bam("flag", &file(&record, 1), &file(&other_flag, 1))
        });
        assert!(caught.is_err());
        // The inflated-content judges set the bin aside too, and only the bin.
        assert_same_bgzf_content("bin", &file(&record, 1), &file(&other_bin, 9));
        let caught = std::panic::catch_unwind(|| {
            assert_same_bgzf_content("flag", &file(&record, 1), &file(&other_flag, 1))
        });
        assert!(caught.is_err());
        let judged = |r: &[u8]| by_content(&[("x.bam".to_string(), file(r, 6))]);
        assert_eq!(judged(&record), judged(&other_bin));
        assert_ne!(judged(&record), judged(&other_flag));
    }

    #[test]
    fn content_ignores_how_the_blocks_were_deflated() {
        use flate2::{write::GzEncoder, Compression};
        use std::io::Write;
        // Two single-member gzip streams of the same payload at different levels: other bytes,
        // the same content. Then a payload that differs.
        let member = |payload: &[u8], level| {
            let mut e = GzEncoder::new(Vec::new(), Compression::new(level));
            e.write_all(payload).unwrap();
            let mut out = e.finish().unwrap();
            out.extend_from_slice(&BGZF_EOF);
            out
        };
        let payload = b"BAM\x01header and records, header and records";
        let (fast, best) = (member(payload, 1), member(payload, 9));
        assert_ne!(fast, best);
        assert_same_bgzf_content("same", &fast, &best);
        let other = member(b"BAM\x01header and records, header and recordz", 9);
        let caught = std::panic::catch_unwind(|| assert_same_bgzf_content("other", &other, &best));
        assert!(caught.is_err());
    }
}
