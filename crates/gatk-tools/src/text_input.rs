//! How GATK opens a text file that may be gzipped.

use std::io::{Read, Result};
use std::path::Path;

/// `IOUtils.makeReaderMaybeGzipped(path)`, which `TableReader` and `XReadLines` read through: the
/// file inflated when its name ends in `.gz`.
pub fn read_text(path: impl AsRef<Path>) -> Result<String> {
    let path = path.as_ref();
    text(path, path.to_string_lossy().ends_with(".gz"))
}

/// `BucketUtils.openFile(path)`: the file inflated when `IOUtil.hasBlockCompressedExtension`.
pub fn open_file(path: &str) -> Result<String> {
    let lower = path.to_ascii_lowercase();
    let zipped = [".gz", ".gzip", ".bgz", ".bgzf"]
        .iter()
        .any(|extension| lower.ends_with(extension));
    text(Path::new(path), zipped)
}

/// What is not UTF-8 is replaced, as Java's reader does.
fn text(path: &Path, zipped: bool) -> Result<String> {
    let mut bytes = std::fs::read(path)?;
    if zipped {
        let mut inflated = Vec::new();
        flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_end(&mut inflated)?;
        bytes = inflated;
    }
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_table_is_inflated_by_its_name() {
        let gzip = |text: &[u8]| {
            let mut out = Vec::new();
            let mut encoder = flate2::write::GzEncoder::new(&mut out, Default::default());
            std::io::Write::write_all(&mut encoder, text).unwrap();
            encoder.finish().unwrap();
            out
        };
        let path = |name: &str| {
            std::env::temp_dir().join(format!("gatk-rs-tsv-{}-{name}", std::process::id()))
        };
        // Two members, as a BGZF file has: `GZIPInputStream` reads on.
        std::fs::write(path("t.gz"), [gzip(b"a\tb\n"), gzip(b"1\t\xff\n")].concat()).unwrap();
        std::fs::write(path("t.tsv"), b"a\tb\n").unwrap();
        std::fs::write(path("plain.gz"), b"a\tb\n").unwrap();
        assert_eq!(read_text(path("t.gz")).unwrap(), "a\tb\n1\t\u{fffd}\n");
        assert_eq!(read_text(path("t.tsv")).unwrap(), "a\tb\n");
        assert!(read_text(path("plain.gz")).is_err());
        std::fs::copy(path("t.gz"), path("t.BGZ")).unwrap();
        assert_eq!(
            open_file(path("t.BGZ").to_str().unwrap()).unwrap(),
            read_text(path("t.gz")).unwrap()
        );
        for name in ["t.gz", "t.tsv", "plain.gz", "t.BGZ"] {
            std::fs::remove_file(path(name)).unwrap();
        }
    }
}
