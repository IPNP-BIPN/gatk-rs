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

/// Whether `VCF3Codec` is the codec of the file at `path`.
pub fn is_vcf3(path: &str) -> bool {
    file_head(path).is_some_and(|head| gatk_engine::vcf3::can_decode(&head))
}

/// `FeatureManager.getCodecForFile`, for the two formats this port reads.
///
/// `VCFCodec.canDecode` reads the file's first bytes, plain or through BGZF, whatever it is called,
/// so a VCF named `.recal` is one. `BEDCodec.canDecode` reads the name alone.
pub fn codec_for(path: &str) -> Option<Codec> {
    // `BCF2Codec.canDecode`: the file's own first bytes, never inflated, are `BCF` and major
    // version two. Its records are the ones the port reads a BCF into and renders as VCF text.
    let mut magic = [0u8; 4];
    if std::fs::File::open(path)
        .and_then(|mut file| std::io::Read::read_exact(&mut file, &mut magic))
        .is_ok()
        && &magic == b"BCF\x02"
    {
        return Some(Codec::Vcf);
    }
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
    if head.starts_with(VCF4_MAGIC_HEADER.as_bytes()) || gatk_engine::vcf3::can_decode(head) {
        Some(Codec::Vcf)
    } else if codec_by_name(file_name) == Some(Codec::Bed) {
        Some(Codec::Bed)
    } else {
        None
    }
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
    } else if htsjdk_tribble::bed::can_decode(file_name) {
        Some(Codec::Bed)
    } else {
        None
    }
}

/// The magic line's length of the file's text, decompressed when it is block compressed.
fn file_head(path: &str) -> Option<Vec<u8>> {
    use std::io::{BufRead, BufReader, Read};
    let mut file = BufReader::new(std::fs::File::open(path).ok()?);
    let compressed = crate::read_walker_refusal::is_block_compressed(file.fill_buf().ok()?);
    let limit = VCF4_MAGIC_HEADER.len() as u64;
    let mut head = Vec::new();
    if compressed {
        gatk_engine::bgzf::Reader::new(file)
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
    features_by(text, |line| feature_of_line(line, codec))
}

/// [`features`] with the line's decoding handed in.
pub fn features_by(text: &str, decode: impl Fn(&str) -> Option<Feature>) -> Vec<(Feature, i64)> {
    let mut found = Vec::new();
    let mut offset: i64 = 0;
    for line in text.split_inclusive('\n') {
        let start_of_line = offset;
        offset += line.len() as i64;
        if let Some(feature) = decode(line) {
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
        // Its fields part at a tab or at a run of spaces, which the shared codec knows.
        Codec::Bed => {
            use htsjdk_tribble::bed::{decode, StartOffset};
            let feature = decode(trimmed, StartOffset::One).ok()??;
            Some(Feature {
                contig: feature.contig,
                start: feature.start,
                end: feature.end,
            })
        }
    }
}

fn end_attribute(info: &str) -> Option<i32> {
    info.split(';')
        .find_map(|field| field.strip_prefix("END="))
        .and_then(|value| value.parse().ok())
}

/// `VCFHeader.checkForDeprecatedGenotypeLikelihoodsKey`: a header that declares `GL` and no `PL`
/// declares `PL` last, the key htsjdk holds a genotype's likelihoods under.
///
/// Here and not in htsjdk-rs's reader, where decision 0056 stops new work.
///
/// shortcut: a malformed record of a text read whole is then said to be one line further; count the
/// added line out of the message if a refusal is ever compared to the line number.
pub fn declare_pl(mut text: String) -> String {
    let (mut end, mut gl, mut pl) = (0, false, false);
    for line in text
        .split_inclusive('\n')
        .take_while(|line| line.starts_with("##"))
    {
        end += line.len();
        gl |= line.starts_with("##FORMAT=<ID=GL,");
        pl |= line.starts_with("##FORMAT=<ID=PL,");
    }
    if gl && !pl {
        text.insert_str(
            end,
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled \
             likelihoods for genotypes as defined in the VCF specification\">\n",
        );
    }
    text
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_bed_line_parts_at_a_run_of_spaces_too() {
        let feature = super::feature_of_line("20  10022000    10026000    2", super::Codec::Bed);
        let feature = feature.expect("a feature");
        assert_eq!(
            (feature.contig.as_str(), feature.start, feature.end),
            ("20", 10_022_001, 10_026_000)
        );
    }

    /// `BCF2Codec.canDecode` reads the raw magic: an uncompressed BCF 2.x is claimed whatever its
    /// name, and a BCF 1 is not.
    #[test]
    fn a_bcf_is_claimed_by_its_magic() {
        let dir = std::env::temp_dir().join(format!("feature-codec-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str, bytes: &[u8]| {
            let path = dir.join(name);
            std::fs::write(&path, bytes).unwrap();
            path.to_string_lossy().into_owned()
        };
        assert_eq!(
            super::codec_for(&file("p.bcf", b"BCF\x02\x01")),
            Some(super::Codec::Vcf)
        );
        assert_eq!(
            super::codec_for(&file("p.txt", b"BCF\x02\x02")),
            Some(super::Codec::Vcf)
        );
        assert_eq!(super::codec_for(&file("old.txt", b"BCF\x01\x00")), None);
        std::fs::remove_dir_all(&dir).ok();
    }
}
