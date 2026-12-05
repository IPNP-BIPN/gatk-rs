//! `VCFCodec.decodeLoc` and `BEDCodec.decodeLoc`: where a feature is, and nothing else about it.
//!
//! Tribble reads a feature file twice over: once for the whole record, and once for its LOCUS
//! alone. The second is what an index is built from and what a walker's traversal is decided by,
//! and it is much less than the first: a contig, a start and a stop, taken off the line without
//! parsing an allele or a genotype.
//!
//! # The stop is not the position
//!
//! For a VCF it is `END` where the INFO field carries one, and `POS + len(REF) - 1` otherwise.
//! That is the span a query matches, which is why `-L chr1:605-606` reaches a record whose
//! position it does not contain. For a BED it is the interval's own end, and the START is
//! one-based where the file's is zero-based.
//!
//! # A line that cannot be read is skipped, not refused
//!
//! A header, a blank line, a `track` line, a row with too few columns and a position that is not a
//! number all produce no feature and no error. The codec's own `decodeLoc` returns null for them
//! and Tribble asks for the next line.
//!
//! # Where this belongs
//!
//! In htsjdk, and it is here. `VCFCodec` and `BEDCodec` are `htsjdk.tribble`'s, and htsjdk-rs's
//! own list of classes a ported call site reaches would have this as a row if anything had named
//! it. Two tools reach it now -- `IndexFeatureFile`, which indexes the features, and
//! `CountVariants`, which counts them -- which is the shape that row exists to catch.
//!
//! Ported from `htsjdk.tribble.readers.LineIteratorImpl` as driven by
//! `htsjdk.variant.vcf.VCFCodec.decodeLoc` and `htsjdk.tribble.bed.BEDCodec.decodeLoc`.

use htsjdk_tribble::index_write::Feature;

/// The codecs this port knows, which is what decides whether a file can be indexed at all.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Codec {
    Vcf,
    Bed,
}

/// `VCFCodec.VCF4_MAGIC_HEADER`, which `canDecode` compares the file's first bytes with.
pub const VCF4_MAGIC_HEADER: &str = "##fileformat=VCFv4";

/// `FeatureManager.getCodecForFile`, for the two formats this port reads.
///
/// `VCFCodec.canDecode` reads the file's first bytes, plain or through BGZF, whatever it is called,
/// so a VCF named `.recal` is one. `BEDCodec.canDecode` reads the name alone.
pub fn codec_for(path: &str) -> Option<Codec> {
    match file_head(path) {
        Some(head) => codec_of(&head, path),
        // A file that cannot be read is the caller's own refusal to give, so it is judged by name.
        None => codec_by_name(path),
    }
}

/// [`codec_for`] for a file whose first bytes, decompressed, are already in hand.
// shortcut: a VCF named `.bed` takes the VCF codec where GATK refuses it as claimed by two
// codecs, upgrade if that refusal is ever needed.
pub fn codec_of(head: &[u8], file_name: &str) -> Option<Codec> {
    if head.starts_with(VCF4_MAGIC_HEADER.as_bytes()) {
        Some(Codec::Vcf)
    } else if codec_by_name(file_name) == Some(Codec::Bed) {
        Some(Codec::Bed)
    } else {
        None
    }
}

/// `BEDCodec.canDecode`: `IOUtil.hasBlockCompressedExtension` stripped, then `.bed` ignoring case.
fn is_bed_name(file_name: &str) -> bool {
    let lower = file_name.to_lowercase();
    let stripped = [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .find_map(|extension| lower.strip_suffix(extension))
        .unwrap_or(&lower);
    stripped.ends_with(".bed")
}

fn codec_by_name(file_name: &str) -> Option<Codec> {
    let stripped = file_name
        .strip_suffix(".gz")
        .or_else(|| file_name.strip_suffix(".bgz"))
        .unwrap_or(file_name);
    // `BCF2Codec`'s records are the ones the port reads a BCF into and renders as VCF text, so
    // its features are the VCF codec's; only an index of the file needs its own offsets.
    if stripped.ends_with(".vcf") || file_name.ends_with(".bcf") {
        Some(Codec::Vcf)
    } else if is_bed_name(file_name) {
        Some(Codec::Bed)
    } else {
        None
    }
}

/// The magic line's length of the file's text, decompressed when it is gzip or block compressed.
fn file_head(path: &str) -> Option<Vec<u8>> {
    use std::io::{BufRead, BufReader, Read};
    let mut file = BufReader::new(std::fs::File::open(path).ok()?);
    let compressed = crate::read_walker_refusal::is_block_compressed(file.fill_buf().ok()?);
    let limit = VCF4_MAGIC_HEADER.len() as u64;
    let mut head = Vec::new();
    if compressed {
        // `canDecodeFile` tries a plain stream, then a `GZIPInputStream`, then a
        // `BlockCompressedInputStream`. The gzip stream reads through every member, an empty first
        // BGZF block included, and BGZF is gzip, so a multi-member gzip decoder answers all three.
        flate2::read::MultiGzDecoder::new(file)
            .take(limit)
            .read_to_end(&mut head)
            .ok()?;
    } else {
        file.take(limit).read_to_end(&mut head).ok()?;
    }
    Some(head)
}

/// Every feature of the file with the byte offset its line starts at, which is what the creators
/// index against.
pub fn features(text: &str, codec: Codec) -> Vec<(Feature, i64)> {
    let mut found = Vec::new();
    let mut offset: i64 = 0;
    for line in text.split_inclusive('\n') {
        let start_of_line = offset;
        offset += line.len() as i64;
        if let Some(feature) = feature_of_line(line, codec) {
            found.push((feature, start_of_line));
        }
    }
    found
}

/// The feature one line of the file holds, or `None` for a line `decodeLoc` skips.
pub fn feature_of_line(line: &str, codec: Codec) -> Option<Feature> {
    let trimmed = line.trim_end_matches(['\n', '\r']);
    if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track") {
        return None;
    }
    // The first eight columns are all either codec reads, so the rest are never split.
    let mut columns: [&str; 8] = [""; 8];
    let mut count = 0;
    for column in trimmed.split('\t').take(8) {
        columns[count] = column;
        count += 1;
    }
    match codec {
        Codec::Vcf => {
            if count < 8 {
                return None;
            }
            let start: i32 = columns[1].parse().ok()?;
            // `VariantContext.getEnd()`: the reference allele's span, or END when it is given.
            let end = end_attribute(columns[7]).unwrap_or(start + columns[3].len() as i32 - 1);
            Some(Feature {
                contig: columns[0].to_string(),
                start,
                end,
            })
        }
        Codec::Bed => {
            if count < 3 {
                return None;
            }
            let start: i32 = columns[1].parse().ok()?;
            let end: i32 = columns[2].parse().ok()?;
            // BEDCodec turns a half-open zero-based interval into a closed one-based one.
            Some(Feature {
                contig: columns[0].to_string(),
                start: start + 1,
                end,
            })
        }
    }
}

fn end_attribute(info: &str) -> Option<i32> {
    // The first field that is `END=`, found without splitting every field of a long INFO.
    let mut from = 0;
    let field = loop {
        let at = from + info[from..].find("END=")?;
        if at == 0 || info.as_bytes()[at - 1] == b';' {
            break &info[at + 4..];
        }
        from = at + 4;
    };
    field.split(';').next()?.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn end_is_the_first_field_named_end() {
        assert_eq!(end_attribute("END=10"), Some(10));
        assert_eq!(end_attribute("AC=1;END=20;DP=3"), Some(20));
        assert_eq!(end_attribute("XEND=5;END=7"), Some(7));
        assert_eq!(end_attribute("XEND=5"), None);
        assert_eq!(end_attribute("END=x;END=7"), None);
        assert_eq!(end_attribute("."), None);
    }

    /// A `.vcf.gz` whose first BGZF block is empty: the GZIPInputStream `canDecodeFile` tries reads
    /// through it to the magic line, where `BlockCompressedInputStream.read` answers the end.
    #[test]
    fn the_magic_line_is_found_past_a_leading_empty_block() {
        use std::io::Write;
        let mut writer = htsjdk_bgzf::BgzfWriter::new(Vec::new());
        writer.write_all(b"##fileformat=VCFv4.2\n").unwrap();
        let mut bytes = htsjdk_bgzf::EMPTY_GZIP_BLOCK.to_vec();
        bytes.extend(writer.into_inner().unwrap());
        let directory = tempfile::tempdir().unwrap();
        // Named so that only the bytes can say it is a VCF.
        let path = directory.path().join("sites.recal");
        std::fs::write(&path, bytes).unwrap();
        assert_eq!(codec_for(path.to_str().unwrap()), Some(Codec::Vcf));
    }

    /// `canDecodeFile` tries a plain `GZIPInputStream` as well as BGZF, and `BEDCodec` reads the
    /// name past a block-compressed extension without its case.
    #[test]
    fn a_gzip_stream_with_the_magic_line_is_a_vcf_and_a_bed_is_one_by_name() {
        use std::io::Write;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("calls.recal");
        let file = std::fs::File::create(&path).unwrap();
        let mut gzip = flate2::write::GzEncoder::new(file, flate2::Compression::default());
        gzip.write_all(b"##fileformat=VCFv4.2\n").unwrap();
        gzip.finish().unwrap();
        assert_eq!(codec_for(path.to_str().unwrap()), Some(Codec::Vcf));
        assert_eq!(codec_for("/no/such/notes.BED.gzip"), Some(Codec::Bed));
    }
}
