//! How htsjdk's `AbstractFeatureReader.getFeatureReader` opens a feature file: by its NAME.
//!
//! The codec is chosen from the file's first bytes (`AbstractVCFCodec.canDecodeFile` reads them
//! plain, through gzip and through BGZF), but whether the reader then inflates the file is decided
//! by `IOUtil.hasBlockCompressedExtension` alone:
//!
//!  * a block-compressed name with a `.tbi` beside it is `TabixFeatureReader`, which reads BGZF and
//!    nothing else;
//!  * a block-compressed name without one is `TribbleIndexedFeatureReader` through a
//!    `GZIPInputStream`, which reads any gzip stream, BGZF included;
//!  * any other name is read as it is, so a bgzipped VCF named `sites.vcf` reaches the codec as
//!    binary and its header is refused.
//!
//! The header is read when the reader is built, so a file the reader cannot read is refused before
//! `FeatureDataSource` asks whether it has an index.
//!
//! Ported from `htsjdk.tribble.AbstractFeatureReader.getFeatureReader` and `isTabix`,
//! `TribbleIndexedFeatureReader.readHeader` and `loadIndex`, and the `MissingIndex` check of
//! `org.broadinstitute.hellbender.engine.FeatureDataSource`.

use std::path::Path;

/// `IOUtil.hasBlockCompressedExtension`: `FileExtensions.BLOCK_COMPRESSED`, ignoring case.
pub fn has_block_compressed_extension(path: &str) -> bool {
    let lower = path.to_lowercase();
    [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|extension| lower.ends_with(extension))
}

/// `AbstractFeatureReader.isTabix`: a block-compressed name with `<name>.tbi` beside it.
pub fn is_tabix(path: &str) -> bool {
    has_block_compressed_extension(path) && Path::new(&format!("{path}.tbi")).exists()
}

/// Why the reader the name chose cannot read the file's header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Unreadable {
    /// A plain name over gzip bytes: the VCF codec reads binary and finds no header line.
    CompressedUnderPlainName,
    /// A block-compressed name with no `.tbi` over bytes that are not gzip: `GZIPInputStream`.
    NotGzip,
    /// A block-compressed name with a `.tbi` over bytes that are not BGZF: `TabixFeatureReader`.
    NotBlockCompressed,
}

/// Whether the reader `path`'s name chooses inflates the file whose first bytes are `head`, or why
/// it cannot read it. Codec-neutral: a plain name is read as it is whatever the bytes hold, and
/// only a VCF reader refuses binary there (see [`vcf_header_unreadable`]).
pub fn inflates(path: &str, head: &[u8]) -> Result<bool, Unreadable> {
    if !has_block_compressed_extension(path) {
        return Ok(false);
    }
    if is_tabix(path) {
        // `BlockCompressedInputStream`: every block carries the `BC` extra subfield.
        let bgzf = head.len() >= 14 && head[..4] == [0x1f, 0x8b, 8, 4] && &head[12..14] == b"BC";
        return if bgzf {
            Ok(true)
        } else {
            Err(Unreadable::NotBlockCompressed)
        };
    }
    // `GZIPInputStream.readHeader`: the magic, then deflate as the method.
    if head.starts_with(&[0x1f, 0x8b, 8]) {
        Ok(true)
    } else {
        Err(Unreadable::NotGzip)
    }
}

/// `VCFCodec.readActualHeader` over a file read as it is: a first line that does not start with
/// `#` is refused, and gzip bytes never do.
pub fn vcf_header_unreadable(path: &str, head: &[u8]) -> bool {
    !has_block_compressed_extension(path) && head.starts_with(&[0x1f, 0x8b])
}

/// [`inflates`] for a reader handing the file to the VCF codec: a plain name over gzip bytes is
/// [`Unreadable::CompressedUnderPlainName`] too.
pub fn vcf_inflates(path: &str, head: &[u8]) -> Result<bool, Unreadable> {
    if vcf_header_unreadable(path, head) {
        return Err(Unreadable::CompressedUnderPlainName);
    }
    inflates(path, head)
}

/// `AbstractFeatureReader.hasIndex()`: the tabix reader always has its `.tbi`, and the Tribble
/// reader loads `<name>.idx`, or `<name>.idx.gz`, when either is there.
pub fn has_index(path: &str) -> bool {
    is_tabix(path)
        || Path::new(&format!("{path}.idx")).exists()
        || Path::new(&format!("{path}.idx.gz")).exists()
}

/// `FeatureDataSource`'s refusal of a block-compressed name with no index, or `None`.
/// `feature_input` is `FeatureInput.toString()`: `name:absolute path`, or the path alone when the
/// input has no name.
pub fn missing_index(path: &str, feature_input: &str) -> Option<String> {
    (has_block_compressed_extension(path) && !has_index(path)).then(|| {
        format!(
            "An index is required but was not found for file {feature_input}. Support for \
             unindexed block-compressed files has been temporarily disabled. Try running \
             IndexFeatureFile on the input."
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const BGZF_HEAD: [u8; 16] = [
        0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
    ];
    const GZIP_HEAD: [u8; 10] = [0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];

    #[test]
    fn the_name_decides_and_the_tabix_reader_wants_bgzf() {
        let dir =
            std::env::temp_dir().join(format!("gatk-engine-feature-file-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let at = |name: &str| dir.join(name).to_string_lossy().to_string();
        // No block-compressed name: read as it is, and only the VCF codec refuses gzip bytes.
        assert_eq!(inflates(&at("a.vcf"), &BGZF_HEAD), Ok(false));
        assert_eq!(
            vcf_inflates(&at("a.vcf"), &GZIP_HEAD),
            Err(Unreadable::CompressedUnderPlainName)
        );
        assert_eq!(vcf_inflates(&at("a.vcf"), b"##fileformat"), Ok(false));
        // A name without a `.tbi`: any gzip stream, case ignored.
        assert_eq!(vcf_inflates(&at("a.VCF.GZ"), &GZIP_HEAD), Ok(true));
        assert_eq!(inflates(&at("a.vcf.bgz"), &BGZF_HEAD), Ok(true));
        assert_eq!(
            inflates(&at("a.vcf.gz"), b"##fileformat"),
            Err(Unreadable::NotGzip)
        );
        // With a `.tbi`: BGZF only.
        std::fs::write(at("t.vcf.gz.tbi"), b"").unwrap();
        assert_eq!(inflates(&at("t.vcf.gz"), &BGZF_HEAD), Ok(true));
        assert_eq!(
            inflates(&at("t.vcf.gz"), &GZIP_HEAD),
            Err(Unreadable::NotBlockCompressed)
        );
        assert!(has_index(&at("t.vcf.gz")));
        // `.idx` beside a `.gz` name is an index too, so nothing is refused.
        assert!(missing_index(&at("i.vcf.gz"), "x").is_some());
        std::fs::write(at("i.vcf.gz.idx"), b"").unwrap();
        assert!(missing_index(&at("i.vcf.gz"), "x").is_none());
        assert!(missing_index(&at("plain.vcf"), "x").is_none());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
