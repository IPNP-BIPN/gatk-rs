//! `ConvertCountsToDepthFile`, ported from
//! `org.broadinstitute.hellbender.tools.sv.ConvertCountsToDepthFile`, `SimpleCountCodec` and the
//! block-compressed branch of `FeatureOutputStream` (GATK 4.7.0.0, which adds the tool).
//!
//! A `.counts.tsv` rewritten as a one-sample `.rd.txt`: every `SimpleCount` becomes a
//! `DepthEvidence` with one count, written by `DepthEvidenceCodec`, so a count `1 100` comes out
//! `0 100`.
//!
//! # The tool's own sample refusal cannot be reached
//!
//! (The string literal below is split to fit 100 columns; the Java has it on one line.)
//!
//! ```java
//! if(sampleName == null)
//! {
//!     sampleName = header.getSampleName();
//!
//!     if (sampleName == null)
//!     {
//!         throw new UserException.BadInput(
//!             "Sample name is not provided and the input file header does not contain "
//!             + "sample name." +
//! ```
//!
//! The header is `SimpleCountCodec.readActualHeader`'s `SimpleSampleLocatableMetadata`, whose
//! constructor already refuses a null sample (`Utils.nonEmpty`) while the feature reader is being
//! opened. So a read group with no `SM` is refused before `onTraversalStart`, wrapped twice, and
//! `--sample-name` cannot rescue it; [`header_error_chain`] is that wrapping.
//!
//! # The name decides the format
//!
//! `FeatureOutputCodecFinder.find` picks the codec by the output's name and `FeatureOutputStream`
//! compresses when the name has a block-compressed extension, at `--compression-level`, with a
//! tabix index beside it built over the counts header's dictionary. A plain name ignores the level.
//!
//! # Reading this file without reading Rust
//!
//! - `Result<T, E>` is "a value or an error"; `?` hands the error to the caller, and
//!   `.map_err(BlockError::Deflate)` wraps it in this file's error type first.
//! - `Result<Counts, Result<HeaderError, String>>` nests two: the inner one tells a header refusal
//!   (`Ok`) from a bad record line (`Err`).
//! - `lines.by_ref()` lets the first loop consume the header lines and leaves the rest of the same
//!   iterator for the second loop.
//! - `match (a, b, c, d) { (Some(..), ..) => .., _ => .. }` tests four optional fields at once.
//! - `x << 16` builds a BGZF virtual file offset: the block's byte address in the high bits and
//!   the offset within the uncompressed block (zero here) in the low sixteen.
//! - `use std::io::Write;` brings the `write_all` method into scope; Rust methods of a trait are
//!   only callable once the trait is imported.

use crate::condense_depth_evidence::{self as depth, DepthEvidence};
use crate::feature_output_stream::BlockCompressedFeatures;
use crate::print_read_counts::{read_sample_name, PrintError, SimpleCount};
use crate::sv_feature_codecs::{self as codecs, Encoding};
use htsjdk_bam::header::{SamHeader, SequenceRecord};
use htsjdk_tribble::tabix::{TabixFormat, ZERO_BASED};

/// `SimpleCountCollection`'s column line, which ends the header.
pub const COLUMN_HEADER: &str = "CONTIG\tSTART\tEND\tCOUNT";

/// `DepthEvidenceCodec.getTabixFormat()`.
pub const DEPTH_TABIX: TabixFormat = TabixFormat::new(ZERO_BASED, 1, 2, 3, b'#', 1);

/// What `SimpleCountCodec.readActualHeader` refuses, before the tool runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HeaderError {
    /// `UserException.MalformedFile` with no file named, so the message says `Unknown file`.
    Malformed(&'static str),
    /// `MetadataUtils.fromHeader`'s sample refusals.
    Sample(PrintError),
}

impl HeaderError {
    /// The class of the innermost exception.
    pub fn java_class(&self) -> &'static str {
        match self {
            HeaderError::Malformed(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile"
            }
            HeaderError::Sample(_) => "java.lang.IllegalArgumentException",
        }
    }

    /// The innermost exception's message.
    pub fn message(&self) -> String {
        match self {
            HeaderError::Malformed(problem) => format!("Unknown file is malformed: {problem}"),
            HeaderError::Sample(error) => error.message(),
        }
    }
}

/// The two wrappers a header refusal picks up on its way out of `FeatureDataSource`, outermost
/// first, the codec's own exception last.
pub fn header_error_chain(path: &str, inner: &HeaderError) -> Vec<(String, String)> {
    vec![
        (
            "org.broadinstitute.hellbender.exceptions.GATKException".to_string(),
            format!("Error initializing feature reader for path {path}"),
        ),
        (
            "htsjdk.tribble.TribbleException$MalformedFeatureFile".to_string(),
            format!(
                "Unable to parse header with error: {}, for input source: {path}",
                inner.message()
            ),
        ),
        (inner.java_class().to_string(), inner.message()),
    ]
}

/// A `.counts.tsv` as the codec reads it: the SAM header, its one sample, and the records.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Counts {
    /// The `@` lines, parsed; its dictionary is what the tabix index is built over.
    pub header: SamHeader,
    /// The read group's `SM`.
    pub sample: String,
    /// The count lines, in file order.
    pub records: Vec<SimpleCount>,
    /// The record `decode` refused, if one did, which ends the records before it.
    pub refused: Option<Refused>,
}

/// What `SimpleCountCodec.decode` throws for a line, as `Main` reports it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refused {
    pub java_class: &'static str,
    pub message: String,
    /// `MalformedFile` is a `UserException`; the JVM's own exceptions are not.
    pub user: bool,
}

/// `decode` on one record line: the interval's three fields, its validation, then the count, the
/// order Java evaluates `new SimpleCount(new SimpleInterval(..), parseInt(split[3]))` in.
fn decode(line: &str) -> Result<SimpleCount, Refused> {
    // `line.split("\t")`: a line without a tab is one field, and trailing empty fields are dropped.
    let mut fields: Vec<&str> = line.split('\t').collect();
    if line.contains('\t') {
        while fields.last() == Some(&"") {
            fields.pop();
        }
    }
    // `split[index]`: a missing field is the JVM's own array exception, which the codec's
    // `catch (NumberFormatException e)` does not catch, so it is not a `UserException`.
    let field = |index: usize| {
        fields.get(index).copied().ok_or_else(|| Refused {
            java_class: "java.lang.ArrayIndexOutOfBoundsException",
            message: format!("Index {index} out of bounds for length {}", fields.len()),
            user: false,
        })
    };
    // `Integer.parseInt(split[index])`, whose `NumberFormatException` the codec turns into
    // `MalformedFile`, quoting the whole line rather than the field.
    let number = |index: usize| -> Result<i32, Refused> {
        field(index)?.parse().map_err(|_| Refused {
            java_class: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
            message: format!(
                "Unknown file is malformed: Line = {line} is not formatted correctly."
            ),
            user: true,
        })
    };
    // `new SimpleInterval(split[0], start, end)` validates before the count is parsed, so an
    // invalid interval is refused even when the count would not parse.
    let contig = field(0)?;
    let (start, end) = (number(1)?, number(2)?);
    if start <= 0 || end < start {
        return Err(Refused {
            java_class: "java.lang.IllegalArgumentException",
            message: format!("Invalid interval. Contig:{contig} start:{start} end:{end}"),
            user: false,
        });
    }
    Ok(SimpleCount {
        contig: contig.to_string(),
        start,
        end,
        count: number(3)?,
    })
}

/// `SimpleCountCodec.readActualHeader`, then `decode` over every other line.
///
/// `Err` is a header the codec refuses; a record `decode` refuses ends the records instead, in
/// [`Counts::refused`].
pub fn read_counts(text: &str) -> Result<Counts, HeaderError> {
    let mut lines = text.lines();
    let mut sam = String::new();
    // `readActualHeader`'s loop: every leading `@` line is the SAM header; the first other line
    // must be the column header, and there must have been at least one `@` line before it.
    // `by_ref()` borrows the iterator, so the record loop below resumes after the column header.
    for line in lines.by_ref() {
        if line.starts_with('@') {
            sam.push_str(line);
            sam.push('\n');
            continue;
        }
        if sam.is_empty() {
            return Err(HeaderError::Malformed(
                "SAM header lines must be at the beginning of the file.",
            ));
        }
        if !line.starts_with(COLUMN_HEADER) {
            return Err(HeaderError::Malformed(
                "File does not have a column header.",
            ));
        }
        break;
    }
    let header = htsjdk_bam::reader::parse_header_text(&sam);
    // `new SimpleSampleMetadata(readSampleName(header))`, whose `Utils.nonEmpty` is the refusal a
    // read group with no SM reaches.
    let sample = match read_sample_name(&header) {
        Ok(Some(sample)) if !sample.is_empty() => sample,
        Ok(_) => return Err(HeaderError::Sample(PrintError::NullSampleName)),
        Err(error) => return Err(HeaderError::Sample(error)),
    };
    let mut records = Vec::new();
    for line in lines {
        // `decode` returns null for a comment or a repeated column header, which Tribble skips.
        if line.starts_with('@') || line.starts_with(COLUMN_HEADER) {
            continue;
        }
        match decode(line) {
            Ok(record) => records.push(record),
            Err(refused) => {
                // Tribble's iterator decodes one record ahead, so the record before the refused
                // line is never handed to the tool either.
                records.pop();
                return Ok(Counts {
                    header,
                    sample,
                    records,
                    refused: Some(refused),
                });
            }
        }
    }
    Ok(Counts {
        header,
        sample,
        records,
        refused: None,
    })
}

/// What `onTraversalStart` refuses about the output's name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OutputError {
    /// `FeatureOutputCodecFinder.find`, naming the path as given.
    NoOutputCodec { path: String },
    /// The tool's own `BadInput`, naming the path by `getURIString()`.
    WrongOutputType { uri: String },
}

/// Both are `UserException`s, so the run ends at status two with the decorated message.
impl OutputError {
    /// The exception class the reference throws.
    pub fn java_class(&self) -> &'static str {
        match self {
            OutputError::NoOutputCodec { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException"
            }
            OutputError::WrongOutputType { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
            }
        }
    }

    /// The message, the tool's own being
    ///
    /// ```java
    /// throw new UserException.BadInput(
    ///         outputFilePath.getURIString() + " is not a valid format for " +
    ///         DepthEvidence.class.getSimpleName());
    /// ```
    pub fn message(&self) -> String {
        match self {
            OutputError::NoOutputCodec { path } => codecs::no_output_codec(path),
            OutputError::WrongOutputType { uri } => {
                format!("Bad input: {uri} is not a valid format for DepthEvidence")
            }
        }
    }
}

/// The finder's refusal and then the tool's; `Ok` is how the depth evidence will be laid out.
pub fn check_output(path: &str, uri: &str) -> Result<Encoding, OutputError> {
    match codecs::find(path) {
        Some(codec) if codec.feature_type == "DepthEvidence" => Ok(codec.encoding),
        Some(_) => Err(OutputError::WrongOutputType {
            uri: uri.to_string(),
        }),
        None => Err(OutputError::NoOutputCodec {
            path: path.to_string(),
        }),
    }
}

/// `apply`: one count, one sample, the same closed interval.
///
/// ```java
/// final DepthEvidence depthEvidence = new DepthEvidence(
///         feature.getContig(),
///         feature.getStart(),
///         feature.getEnd(),
///         new int[] {feature.getCount()});
/// ```
pub fn to_depth(count: &SimpleCount) -> DepthEvidence {
    DepthEvidence {
        contig: count.contig.clone(),
        start: count.start,
        end: count.end,
        counts: vec![count.count],
    }
}

/// The text output: `makeSink`'s header line, then `DepthEvidenceCodec.encode` per record.
pub fn write_text(sample: &str, records: &[DepthEvidence]) -> String {
    depth::write(&[sample.to_string()], records)
}

pub use crate::feature_output_stream::BlockError;

/// The block-compressed output and its `.tbi`, as `FeatureOutputStream` writes them: the data at
/// the tool's `--compression-level`, the index at the static default (`index_level`).
pub fn write_block_compressed(
    sample: &str,
    records: &[DepthEvidence],
    dictionary: &[SequenceRecord],
    level: u32,
    index_level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(Vec<u8>, Vec<u8>), BlockError> {
    let text = write_text(sample, records);
    let mut lines = text.lines();
    let mut out =
        BlockCompressedFeatures::new(Vec::new(), DEPTH_TABIX, dictionary, level, deflater);
    out.write_header(lines.next().unwrap_or_default())?;
    for (record, line) in records.iter().zip(lines) {
        out.write(&record.contig, record.start, record.end, line)?;
    }
    out.finish(index_level, deflater)
}
