//! A feature file read as Tribble's reader reads it: inflated when its NAME says it is block
//! compressed, as it is otherwise, and refused when the bytes do not fit the reader the name chose.
//! The choice is [`gatk_engine::feature_file`]'s; this is the inflating half and the two wrappers
//! a refusal reaches the user in: `FeatureDataSource`'s and `VCFFileReader`'s.

use gatk_engine::feature_file::{self, Unreadable};
use gatk_tools::main_entry::Thrown;
use std::io::{BufRead, BufReader, Read};

/// `GATKException`, which is not a user error.
const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";

/// Why the file could not be read.
pub(crate) enum Refused {
    /// The reader the name chose cannot read the header.
    Header(Unreadable),
    /// The file stops inflating, or does not inflate to UTF-8 where that is asked for.
    Inflate,
}

/// `FeatureDataSource.getTribbleFeatureReader`'s wrapper around a header the reader cannot read:
/// the path as the command line gave it.
pub(crate) fn not_initialized(input: &str) -> Thrown {
    Thrown::non_user(
        GATK_EXCEPTION,
        format!("Error initializing feature reader for path {input}"),
    )
}

/// `VCFFileReader`'s refusal of the same header, which nothing wraps: htsjdk's own
/// `MalformedFeatureFile`, naming the file by the URI the reader was given.
pub(crate) fn malformed_header(path: &str, why: Unreadable) -> Thrown {
    let absolute = crate::runners::java_absolute_path(path);
    let cause = match why {
        Unreadable::CompressedUnderPlainName => "Your input file has a malformed header: We never \
             saw the required CHROM header line (starting with one #) for the input VCF file"
            .to_string(),
        Unreadable::NotGzip => "Not in GZIP format".to_string(),
        // `BlockCompressedInputStream`'s `FileTruncatedException` over a first block it cannot read.
        Unreadable::NotBlockCompressed => format!("Premature end of file: {absolute}"),
    };
    Thrown::non_user(
        "htsjdk.tribble.TribbleException$MalformedFeatureFile",
        format!("Unable to parse header with error: {cause}, for input source: file://{absolute}"),
    )
}

/// The reader's choice for a file handed to the VCF codec, or to another one.
fn inflates(path: &str, vcf: bool, head: &[u8]) -> Result<bool, Unreadable> {
    if vcf {
        feature_file::vcf_inflates(path, head)
    } else {
        feature_file::inflates(path, head)
    }
}

/// The bytes the codec reads, and whether they were inflated.
pub(crate) fn bytes(path: &str, vcf: bool, bytes: Vec<u8>) -> Result<(Vec<u8>, bool), Refused> {
    if !inflates(path, vcf, &bytes).map_err(Refused::Header)? {
        return Ok((bytes, false));
    }
    // BGZF (a gzip header with extra fields) through the reader the port always used for it, and
    // any other gzip stream through a decoder that reads every member, as `GZIPInputStream` does.
    let inflated = if bytes.get(3) == Some(&4) {
        htsjdk_bgzf::read::decompress_all(&bytes).map_err(|_| Refused::Inflate)?
    } else {
        let mut inflated = Vec::new();
        flate2::read::MultiGzDecoder::new(bytes.as_slice())
            .read_to_end(&mut inflated)
            .map_err(|_| Refused::Inflate)?;
        inflated
    };
    Ok((inflated, true))
}

/// [`bytes`] as text: an inflated file is UTF-8 or refused, a plain one is read lossily.
pub(crate) fn text(path: &str, vcf: bool, raw: Vec<u8>) -> Result<String, Refused> {
    match bytes(path, vcf, raw)? {
        (inflated, true) => String::from_utf8(inflated).map_err(|_| Refused::Inflate),
        (plain, false) => Ok(String::from_utf8_lossy(&plain).into_owned()),
    }
}

/// A reader of the file's lines, and whether it inflates.
pub(crate) type Lines = (Box<dyn BufRead>, bool);

/// [`bytes`] a line at a time.
pub(crate) fn lines(
    path: &str,
    vcf: bool,
    mut file: BufReader<std::fs::File>,
) -> std::io::Result<Result<Lines, Refused>> {
    let head = file.fill_buf()?;
    let inflate = match inflates(path, vcf, head) {
        Ok(inflate) => inflate,
        Err(why) => return Ok(Err(Refused::Header(why))),
    };
    let bgzf = head.get(3) == Some(&4);
    Ok(Ok(match (inflate, bgzf) {
        (false, _) => (Box::new(file), false),
        (true, true) => (
            Box::new(BufReader::new(htsjdk_bgzf::read::BgzfReader::new(file))),
            true,
        ),
        (true, false) => (
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file))),
            true,
        ),
    }))
}
