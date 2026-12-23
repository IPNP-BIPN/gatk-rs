//! `PrintReadCounts`, ported from `org.broadinstitute.hellbender.tools.sv.PrintReadCounts`
//! and the two codecs it accepts, `DepthEvidenceCodec` and `SimpleCountCodec` (GATK 4.6.2.0).
//!
//! A depth-evidence file, or a counts file, rewritten as one counts file per sample for the CNV
//! callers. The walk is a plain `FeatureWalker`; what is here is the two headers it can be handed,
//! the header it builds in return, and what the files on disk look like when the run does not
//! finish.
//!
//! # The two inputs disagree about what a header is
//!
//! An `.rd.txt` header is one line of column names, so `DepthEvidenceCodec.readActualHeader` can
//! name the samples but hands back a null dictionary:
//!
//! ```java
//! return new SVFeaturesHeader(DepthEvidence.class.getSimpleName(), "unknown", null,
//!                             headerCols.subList(3, headerCols.size()));
//! ```
//!
//! so the run needs `--sequence-dictionary` and refuses without one through a message that
//! misspells the argument it is asking for. A `.counts.tsv` carries a whole SAM header instead,
//! which names both its dictionary and, through its read groups, its one sample, and there
//! `--sequence-dictionary` is never consulted.
//!
//! # The output header is built, not copied
//!
//! Either way the output is a fresh `SAMFileHeader` over the dictionary plus one read group whose
//! ID is always `GATKCopyNumber`, then the column line. So a counts file fed back in loses its
//! `@PG`, its `@CO` and its read group's own ID, and keeps only its dictionary, its sample name and
//! its records. The two paths add the read group and the dictionary in opposite orders, which
//! makes no difference: `SAMTextHeaderCodec` writes `@HD`, then `@SQ`, then `@RG`, whatever order
//! they arrived in.
//!
//! # The coordinates change base and the records do not
//!
//! `DepthEvidenceCodec.decode` adds one to the start it reads, and the tool writes `getStart()`
//! rather than re-encoding, so a bin written `0 100` comes out `1 100`. A `.counts.tsv` is already
//! one-based, and `SimpleCountCodec.encode` gives back exactly what was read.
//!
//! # A run that does not finish leaves half a header
//!
//! Every writer is a `BufferedWriter` over a `FileWriter`, and `SAMTextHeaderCodec.encode` flushes
//! when it is done. The tool's own writes, the column line and every record, do not. So a crash
//! partway through leaves the `@HD`, `@SQ` and `@RG` lines on disk and nothing else, the column
//! line included. [`JavaWriter`] carries the 8192-character buffer that decides this. The
//! `FileWriter` underneath adds a second 8192-byte stage inside its `StreamEncoder`, which no case
//! measured so far reaches and which is not modelled here.
//!
//! # Nothing checks that the sample names are distinct
//!
//! Two identical column names in an `.rd.txt` header produce two writers over one path, and the
//! output file list names that path twice. Both `FileWriter`s truncate on open and each keeps its
//! own offset, so the second writer's header lands over the first's and, the two being the same
//! length, the surviving file is the second writer's throughout. [`Outputs`] opens the path twice
//! for the same reason.

use crate::condense_depth_evidence::DepthEvidence;
use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
use std::fmt::Write as _;
use std::io::{self, Write};

/// `MetadataUtils.GATK_CNV_READ_GROUP_ID`, which every output header carries whatever the input
/// read group was called.
pub const CNV_READ_GROUP_ID: &str = "GATKCopyNumber";

/// The line the tool writes itself, rather than through any codec.
pub const COLUMN_HEADER: &str = "CONTIG\tSTART\tEND\tCOUNT";

/// `BufferedWriter.defaultCharBufferSize`.
pub const BUFFER_CHARS: usize = 8192;

/// What the run refuses, and what refuses it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PrintError {
    /// `onTraversalStart` with an `.rd.txt` header and no `--sequence-dictionary`. The message
    /// misspells the argument.
    NoDictionary,
    /// `MetadataUtils.readSampleName` with no read groups at all.
    NoReadGroups,
    /// `MetadataUtils.readSampleName` with read groups naming more than one sample.
    ManySampleNames(Vec<String>),
    /// `Utils.nonEmpty` on the null `readSampleName` gave back, which is what a read group with no
    /// `SM` produces. `readSampleName`'s own "does not contain a sample name" is unreachable from
    /// a header that has read groups: a lone null survives `distinct` and the emptiness test.
    NullSampleName,
    /// `FeatureWalker.initializeDrivingFeatures` on any other feature type.
    WrongFeatureType { path: String },
    /// A record with fewer counts than the header has samples, which is not a checked failure.
    IndexOutOfBounds { index: usize, length: usize },
    /// The tool's own words for a file it could not open, write or close.
    Output(String),
}

impl PrintError {
    pub fn java_class(&self) -> &'static str {
        match self {
            PrintError::NoDictionary
            | PrintError::Output(_)
            | PrintError::WrongFeatureType { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException"
            }
            PrintError::NoReadGroups
            | PrintError::ManySampleNames(_)
            | PrintError::NullSampleName => "java.lang.IllegalArgumentException",
            PrintError::IndexOutOfBounds { .. } => "java.lang.ArrayIndexOutOfBoundsException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            // The reference misspells "dictionary" here, and the two spaces are its own.
            PrintError::NoDictionary => {
                "No dictionary available.  Supply one with --sequence-dictonary.".to_string()
            }
            PrintError::Output(message) => message.clone(),
            // `Utils.nonEmpty(collection, message)` prefixes its own words, measured by
            // ConvertCountsToDepthFileDump's no-read-groups run.
            PrintError::NoReadGroups => {
                "The collection is empty: The input header does not contain any read groups.  \
                 Cannot determine a sample name."
                    .to_string()
            }
            // StringUtils.join renders a null element as nothing at all.
            PrintError::ManySampleNames(names) => format!(
                "The input header contains more than one unique sample name: {}",
                names.join(", ")
            ),
            PrintError::NullSampleName => {
                "The string is null: string must not be null or empty".to_string()
            }
            PrintError::WrongFeatureType { path } => {
                format!("File {path} contains features of the wrong type.")
            }
            PrintError::IndexOutOfBounds { index, length } => {
                format!("Index {index} out of bounds for length {length}")
            }
        }
    }
}

/// `MetadataUtils.readSampleName`.
///
/// The distinct list is built from `SAMReadGroupRecord::getSample`, which is nullable, so a read
/// group with no `SM` contributes a null that survives both `distinct` and the emptiness test and
/// is handed back as the sample name.
pub fn read_sample_name(header: &SamHeader) -> Result<Option<String>, PrintError> {
    if header.read_groups.is_empty() {
        return Err(PrintError::NoReadGroups);
    }
    let mut distinct: Vec<Option<String>> = Vec::new();
    for group in &header.read_groups {
        let sample = group.attributes.get("SM").map(str::to_string);
        if !distinct.contains(&sample) {
            distinct.push(sample);
        }
    }
    if distinct.len() > 1 {
        return Err(PrintError::ManySampleNames(
            distinct
                .into_iter()
                .map(|name| name.unwrap_or_default())
                .collect(),
        ));
    }
    Ok(distinct.into_iter().next().flatten())
}

/// `createWriter`'s filename: raw concatenation, so a prefix that does not end in a separator
/// glues onto the sample name.
pub fn output_name(prefix: &str, sample: &str) -> String {
    format!("{prefix}{sample}.counts.tsv")
}

/// The header every output carries: the dictionary, and one read group whose ID is fixed.
pub fn output_header(sample: &str, sequences: &[SequenceRecord]) -> SamHeader {
    let mut header = SamHeader::new();
    header.sequences = sequences.to_vec();
    let mut group = ReadGroup::new(CNV_READ_GROUP_ID);
    group.attributes.set("SM", sample);
    header.read_groups.push(group);
    header
}

/// A `BufferedWriter` over a `FileWriter`: 8192 characters held back, and a flush that only
/// `SAMTextHeaderCodec` and `close` ever call. What one that is dropped still holds is lost, as it
/// is when the tool stops half way.
struct JavaWriter<W: Write> {
    out: W,
    buffer: String,
    /// The characters in `buffer`.
    held: usize,
}

impl<W: Write> JavaWriter<W> {
    fn new(out: W) -> Self {
        JavaWriter {
            out,
            buffer: String::new(),
            held: 0,
        }
    }

    fn write(&mut self, text: &str) -> io::Result<()> {
        let characters = text.chars().count();
        if self.held + characters < BUFFER_CHARS {
            self.buffer.push_str(text);
            self.held += characters;
            return Ok(());
        }
        for character in text.chars() {
            self.buffer.push(character);
            self.held += 1;
            if self.held == BUFFER_CHARS {
                self.flush()?;
            }
        }
        Ok(())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.out.write_all(self.buffer.as_bytes())?;
        self.buffer.clear();
        self.held = 0;
        Ok(())
    }
}

/// The files of one run, a sample's each, whose names may repeat.
pub struct Outputs<W: Write> {
    files: Vec<(String, JavaWriter<W>)>,
    line: String,
}

/// The tool's words for an `IOException` of a file it writes.
fn unwritten(message: String) -> impl FnOnce(io::Error) -> PrintError {
    move |_| PrintError::Output(message)
}

impl<W: Write> Outputs<W> {
    /// `onTraversalStart`: every sample's file with its header, and `--output-file-list`, written
    /// and closed before a single record is. `open` is `new FileWriter(path)`, which truncates.
    pub fn create(
        samples: Vec<String>,
        sequences: &[SequenceRecord],
        output_prefix: &str,
        list_path: Option<&str>,
        mut open: impl FnMut(&str) -> io::Result<W>,
    ) -> Result<Self, PrintError> {
        let list_failure =
            |path: &str| unwritten(format!("Can't open list of output files {path}"));
        let mut list = match list_path {
            Some(path) => Some((
                path,
                JavaWriter::new(open(path).map_err(list_failure(path))?),
            )),
            None => None,
        };
        let mut create = |sample: String| {
            let name = output_name(output_prefix, &sample);
            if let Some((path, list)) = &mut list {
                list.write(&format!("{sample}\t{name}\n"))
                    .map_err(unwritten(format!(
                        "Can't write to list of output files {path}"
                    )))?;
            }
            let file = open(&name).map_err(unwritten(format!("Can't open {name} for output.")))?;
            let mut file = JavaWriter::new(file);
            // SAMTextHeaderCodec.encode flushes when it is done, which is why a crash still leaves
            // the header on disk.
            file.write(&output_header(&sample, sequences).encode())
                .and_then(|()| file.flush())
                .map_err(unwritten(format!("Can't write header to {name}")))?;
            // The reference's own "writer".
            file.write(&format!("{COLUMN_HEADER}\n"))
                .map_err(unwritten(format!("Can't writer column header to {name}")))?;
            Ok((sample, file))
        };
        let files: Result<Vec<_>, PrintError> = samples.into_iter().map(&mut create).collect();
        // The try-with-resources closes the list whether or not every file could be opened.
        if let Some((path, mut list)) = list {
            list.flush().map_err(list_failure(path))?;
        }
        Ok(Outputs {
            files: files?,
            line: String::new(),
        })
    }

    /// `apply`: the interval as the feature holds it, one-based, and each sample's own count.
    pub fn write(&mut self, record: &DepthEvidence) -> Result<(), PrintError> {
        self.line.clear();
        // A `String` never refuses a write.
        let _ = write!(
            self.line,
            "{}\t{}\t{}\t",
            record.contig, record.start, record.end
        );
        let interval = self.line.len();
        for (index, (sample, file)) in self.files.iter_mut().enumerate() {
            let Some(count) = record.counts.get(index) else {
                return Err(PrintError::IndexOutOfBounds {
                    index,
                    length: record.counts.len(),
                });
            };
            self.line.truncate(interval);
            let _ = writeln!(self.line, "{count}");
            file.write(&self.line).map_err(unwritten(format!(
                "Can't write to output file for sample {sample}"
            )))?;
        }
        Ok(())
    }

    /// `onTraversalSuccess`, which a refusal never reaches, so the buffers die with it.
    pub fn close(self) -> Result<(), PrintError> {
        for (sample, mut file) in self.files {
            file.flush().map_err(unwritten(format!(
                "Failed to close output file for sample {sample}"
            )))?;
        }
        Ok(())
    }
}
