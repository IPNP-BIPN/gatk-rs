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
//! ```java
//! if (sampleName == null) { sampleName = header.getSampleName();
//!     if (sampleName == null) throw new UserException.BadInput("Sample name is not provided ...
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

use std::io;

use crate::condense_depth_evidence::DepthEvidence;
use crate::print_read_counts::{read_sample_name, PrintError, COLUMN_HEADER};
use crate::sv_feature_codecs::{self as codecs, Encoding};
use htsjdk_bam::header::SamHeader;

/// What `SimpleCountCodec.readActualHeader` refuses, before the tool runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HeaderError {
    /// `UserException.MalformedFile` with no file named, so the message says `Unknown file`.
    Malformed(&'static str),
    /// `MetadataUtils.fromHeader`'s sample refusals.
    Sample(PrintError),
    /// The file could not be read to the header's end.
    Unreadable(String),
}

/// What the line iterator throws when the file underneath fails.
const READ_FAILURE: &str = "htsjdk.samtools.util.RuntimeIOException";

impl HeaderError {
    pub fn java_class(&self) -> &'static str {
        match self {
            HeaderError::Malformed(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile"
            }
            HeaderError::Sample(_) => "java.lang.IllegalArgumentException",
            HeaderError::Unreadable(_) => READ_FAILURE,
        }
    }

    pub fn message(&self) -> String {
        match self {
            HeaderError::Malformed(problem) => format!("Unknown file is malformed: {problem}"),
            HeaderError::Sample(error) => error.message(),
            HeaderError::Unreadable(problem) => problem.clone(),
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

/// `SimpleCountCodec.canDecode`.
pub fn can_decode(path: &str) -> bool {
    path.ends_with(".counts.tsv") || path.ends_with(".counts.tsv.gz")
}

/// What `SimpleCountCodec.decode` throws for a line, as `Main` reports it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Refused {
    pub java_class: &'static str,
    pub message: String,
}

/// `SimpleCountCodec.decode`: `None` for a line of the header.
pub fn decode_line(line: &str) -> Result<Option<DepthEvidence>, Refused> {
    if line.starts_with('@') || line.starts_with(COLUMN_HEADER) {
        return Ok(None);
    }
    decode(line).map(Some)
}

/// `decode` on one record line, as the one-sample `DepthEvidence` the tool's `apply` makes of it: the
/// interval's three fields, its validation, then the count, the order Java evaluates
/// `new SimpleCount(new SimpleInterval(..), parseInt(split[3]))` in.
fn decode(line: &str) -> Result<DepthEvidence, Refused> {
    // `line.split("\t")`: a line without a tab is one field, and trailing empty fields are dropped.
    let mut fields: Vec<&str> = line.split('\t').collect();
    if line.contains('\t') {
        while fields.last() == Some(&"") {
            fields.pop();
        }
    }
    let field = |index: usize| {
        fields.get(index).copied().ok_or_else(|| Refused {
            java_class: "java.lang.ArrayIndexOutOfBoundsException",
            message: format!("Index {index} out of bounds for length {}", fields.len()),
        })
    };
    let number = |index: usize| -> Result<i32, Refused> {
        field(index)?.parse().map_err(|_| Refused {
            java_class: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
            message: format!(
                "Unknown file is malformed: Line = {line} is not formatted correctly."
            ),
        })
    };
    let contig = field(0)?;
    let (start, end) = (number(1)?, number(2)?);
    if start <= 0 || end < start {
        return Err(Refused {
            java_class: "java.lang.IllegalArgumentException",
            message: format!("Invalid interval. Contig:{contig} start:{start} end:{end}"),
        });
    }
    let count = number(3)?;
    if count < 0 {
        return Err(Refused {
            java_class: "java.lang.IllegalArgumentException",
            message: format!(
                "Can't construct SimpleCount with negative count at {contig}:{start}-{end}."
            ),
        });
    }
    Ok(DepthEvidence {
        contig: contig.to_string(),
        start,
        end,
        counts: vec![count],
    })
}

/// A `.counts.tsv` as the codec reads it: the SAM header and its one sample, then the counts, each
/// read when it is asked for.
///
/// `next_line` puts the file's next line in its argument, or answers that there is none.
pub struct Counts<L> {
    pub header: SamHeader,
    pub sample: String,
    next_line: L,
    line: String,
}

/// `SimpleCountCodec.readActualHeader`; the lines after it are left to [`Counts`].
pub fn read_counts<L: FnMut(&mut String) -> io::Result<bool>>(
    mut next_line: L,
) -> Result<Counts<L>, HeaderError> {
    let (mut sam, mut line) = (String::new(), String::new());
    while next_line(&mut line).map_err(|error| HeaderError::Unreadable(error.to_string()))? {
        if line.starts_with('@') {
            sam.push_str(&line);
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
    Ok(Counts {
        header,
        sample,
        next_line,
        line,
    })
}

impl<L: FnMut(&mut String) -> io::Result<bool>> Iterator for Counts<L> {
    type Item = Result<DepthEvidence, Refused>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            match (self.next_line)(&mut self.line) {
                Ok(true) => {}
                Ok(false) => return None,
                Err(error) => {
                    return Some(Err(Refused {
                        java_class: READ_FAILURE,
                        message: error.to_string(),
                    }))
                }
            }
            if let Some(count) = decode_line(&self.line).transpose() {
                return Some(count);
            }
        }
    }
}

/// What `onTraversalStart` refuses about the output's name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OutputError {
    /// `FeatureOutputCodecFinder.find`, naming the path as given.
    NoOutputCodec { path: String },
    /// The tool's own `BadInput`, naming the path by `getURIString()`.
    WrongOutputType { uri: String },
}

impl OutputError {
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
