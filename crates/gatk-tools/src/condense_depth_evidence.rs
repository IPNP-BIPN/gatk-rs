//! `CondenseDepthEvidence`, ported from
//! `org.broadinstitute.hellbender.tools.sv.CondenseDepthEvidence` and `DepthEvidenceCodec`
//! (GATK 4.6.2.0).
//!
//! Adjacent depth-evidence bins merged.
//!
//! # The maximum is not a maximum
//!
//! ```java
//! final int intervalLength = accumulator.getLengthOnReference();
//! if ( !isAdjacent(accumulator, feature) || intervalLength >= maxIntervalLength ) { ... }
//! ```
//!
//! The length tested is the one ALREADY accumulated, before the next bin is added, so the check
//! fires one bin late and the interval that is written is longer than the limit. With hundred-base
//! bins, a maximum of 150 and a maximum of 200 produce the same file: intervals of exactly 200.
//!
//! # The minimum drops records rather than merging them
//!
//! A run shorter than the minimum is not written at all, and the same test is applied again to the
//! last accumulator, so a trailing short interval disappears too. Nothing says so in the output.
//!
//! # The file is zero-based on disk and one-based inside
//!
//! `DepthEvidenceCodec.decode` adds one to the start it reads, and `encode` subtracts it again, so
//! a bin written `0 100` is the closed interval 1..=100 and is a hundred bases long.

use gatk_engine::feature_reader::{place_after, unread};

/// One bin, as the tool holds it: one-based and closed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DepthEvidence {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub counts: Vec<i32>,
}

impl DepthEvidence {
    /// `getLengthOnReference()`.
    pub fn length(&self) -> i32 {
        self.end - self.start + 1
    }
}

/// The arguments, with the tool's own defaults.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Arguments {
    pub max_interval_length: i32,
    pub min_interval_length: i32,
}

impl Default for Arguments {
    fn default() -> Self {
        Arguments {
            max_interval_length: 1000,
            min_interval_length: 0,
        }
    }
}

/// What the run refuses, both before a record is read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CondenseError {
    MinimumAboveMaximum,
    /// No codec answers for the output's name, which `FeatureOutputCodecFinder.find` refuses.
    NoOutputCodec {
        path: String,
    },
    /// The output's extension implies another feature type, which the message names.
    WrongOutputType {
        path: String,
        found: String,
    },
    /// `MathUtils.addToArrayInPlace`, over two adjacent bins with different numbers of counts.
    CountMismatch,
}

impl CondenseError {
    pub fn java_class(&self) -> &'static str {
        match self {
            CondenseError::CountMismatch => "java.lang.IllegalArgumentException",
            _ => "org.broadinstitute.hellbender.exceptions.UserException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            CondenseError::MinimumAboveMaximum => {
                "Minimum interval length exceeds maximum interval length.".to_string()
            }
            CondenseError::NoOutputCodec { path } => {
                crate::sv_feature_codecs::no_output_codec(path)
            }
            CondenseError::WrongOutputType { path, found } => format!(
                "Output file {path} implies Feature subtype {found}, but this tool expects to \
                 write DepthEvidence."
            ),
            CondenseError::CountMismatch => "Arrays must have same length".to_string(),
        }
    }
}

/// `onTraversalStart`'s first check.
pub fn check_lengths(arguments: &Arguments) -> Result<(), CondenseError> {
    if arguments.min_interval_length > arguments.max_interval_length {
        return Err(CondenseError::MinimumAboveMaximum);
    }
    Ok(())
}

/// `onTraversalStart`'s second check, which is the finder's refusal and then the tool's.
pub fn check_output(path: &str) -> Result<(), CondenseError> {
    match crate::sv_feature_codecs::find(path) {
        Some(codec) if codec.feature_type == "DepthEvidence" => Ok(()),
        Some(codec) => Err(CondenseError::WrongOutputType {
            path: path.to_string(),
            found: codec.feature_type.to_string(),
        }),
        None => Err(CondenseError::NoOutputCodec {
            path: path.to_string(),
        }),
    }
}

/// `isAdjacent`.
fn adjacent(left: &DepthEvidence, right: &DepthEvidence) -> bool {
    left.contig == right.contig && left.end + 1 == right.start
}

/// The bin being accumulated, which the next one joins or sends to the sink.
///
/// The counts are summed as Java ints, so a sum past `i32::MAX` wraps, and two adjacent bins with
/// different numbers of counts are refused where they meet rather than widened.
pub struct Condenser {
    arguments: Arguments,
    held: Option<DepthEvidence>,
}

impl Condenser {
    pub fn new(arguments: Arguments) -> Self {
        Condenser {
            arguments,
            held: None,
        }
    }

    /// `apply`: the bin this record sends to the sink, if any.
    pub fn apply(&mut self, record: DepthEvidence) -> Result<Option<DepthEvidence>, CondenseError> {
        if let Some(held) = &mut self.held {
            // The length of what is already held, tested BEFORE this record joins it.
            if adjacent(held, &record) && held.length() < self.arguments.max_interval_length {
                if held.counts.len() != record.counts.len() {
                    return Err(CondenseError::CountMismatch);
                }
                for (sum, count) in held.counts.iter_mut().zip(&record.counts) {
                    *sum = sum.wrapping_add(*count);
                }
                held.end = record.end;
                return Ok(None);
            }
        }
        let written = self.finish();
        self.held = Some(record);
        Ok(written)
    }

    /// `onTraversalSuccess`: the last bin, unless it is too short.
    pub fn finish(&mut self) -> Option<DepthEvidence> {
        self.held
            .take()
            .filter(|held| held.length() >= self.arguments.min_interval_length)
    }
}

/// [`Condenser`] over every record: the records the sink was handed.
pub fn condense(
    records: &[DepthEvidence],
    arguments: &Arguments,
) -> Result<Vec<DepthEvidence>, CondenseError> {
    let mut condenser = Condenser::new(*arguments);
    let mut written = Vec::new();
    for record in records {
        written.extend(condenser.apply(record.clone())?);
    }
    written.extend(condenser.finish());
    Ok(written)
}

/// An `.rd.txt` as its reader hands it over.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Depths {
    /// The header's columns after the third.
    pub samples: Vec<String>,
    pub records: Vec<DepthEvidence>,
    /// The class and the message of the line that ends the records, if one does.
    pub refused: Option<(&'static str, String)>,
}

/// `DepthEvidenceCodec.readActualHeader` and then `decode` over every other line, up to one it
/// refuses. `source` is the name the reader's refusal gives the file. `None` is a header the codec
/// refuses.
///
/// The header is the FIRST line whatever it holds, its columns after the third being the samples.
/// Only a later line beginning `#Chr` is skipped; any other line is a record.
pub fn read(text: &str, source: &str) -> Option<Depths> {
    let mut lines = text.lines();
    let columns: Vec<&str> = lines.next()?.split('\t').collect();
    let samples = columns.get(3..)?.iter().map(|name| name.to_string());
    let mut depths = Depths {
        samples: samples.collect(),
        records: Vec::new(),
        refused: None,
    };
    for line in lines.filter(|line| !line.starts_with("#Chr")) {
        match decode(line) {
            Ok(record) => depths.records.push(record),
            Err((class, message)) => {
                let last = (depths.records.last())
                    .map(|bin| (bin.contig.as_str(), bin.start.into(), bin.end.into()));
                let place = place_after(last);
                depths.refused = Some(unread(Some(source), line, class, &message, &place));
                // The iterator reads one record ahead, so the one before the refused line is never
                // handed over either.
                depths.records.pop();
                break;
            }
        }
    }
    Some(depths)
}

/// `DepthEvidenceCodec.decode`. A number is `Integer.parseUnsignedInt`'s, so a value up to
/// `2^32 - 1` is read and wraps to a negative int.
fn decode(line: &str) -> Result<DepthEvidence, (&'static str, String)> {
    let columns: Vec<&str> = line.split('\t').collect();
    if columns.len() < 3 {
        return Err((
            "java.lang.IllegalArgumentException",
            format!("Expected at least 3 columns but found {}", columns.len()),
        ));
    }
    let unsigned = |field: &str| match field.parse::<u32>() {
        Ok(value) => Ok(value as i32),
        Err(_) => Err((
            "java.lang.NumberFormatException",
            format!("For input string: \"{field}\""),
        )),
    };
    Ok(DepthEvidence {
        contig: columns[0].to_string(),
        // Zero-based on disk, one-based here.
        start: unsigned(columns[1])?.wrapping_add(1),
        end: unsigned(columns[2])?,
        counts: columns[3..]
            .iter()
            .map(|count| unsigned(count))
            .collect::<Result<_, _>>()?,
    })
}

/// `DepthEvidenceCodec.encode` plus the header the sink writes first.
pub fn write(samples: &[String], records: &[DepthEvidence]) -> String {
    let mut out = String::from("#Chr\tStart\tEnd");
    for sample in samples {
        out.push('\t');
        out.push_str(sample);
    }
    out.push('\n');
    for record in records {
        out.push_str(&format!(
            "{}\t{}\t{}",
            record.contig,
            record.start - 1,
            record.end
        ));
        for count in &record.counts {
            out.push('\t');
            out.push_str(&count.to_string());
        }
        out.push('\n');
    }
    out
}
