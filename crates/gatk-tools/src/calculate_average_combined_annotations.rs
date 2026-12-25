//! `CalculateAverageCombinedAnnotations`, ported from
//! `org.broadinstitute.hellbender.tools.CalculateAverageCombinedAnnotations` (GATK 4.6.2.0).
//!
//! Annotations that GenomicsDB summed across samples, divided by the number of samples that were
//! called het or hom-var.
//!
//! # The divisor is two of three counts, read as doubles
//!
//! ```java
//! List<String> genotypeCounts = variant.getAttributeAsStringList(RAW_GENOTYPE_COUNT_KEY, "");
//! double counter = Double.parseDouble(genotypeCounts.get(1)) + Double.parseDouble(genotypeCounts.get(2));
//! ```
//!
//! `RAW_GT_COUNT` is hom-ref, het, hom-var, and the first is ignored. The two that count are
//! parsed as doubles, so a non-integral count divides as written.
//!
//! # A divisor of zero writes the record through untouched
//!
//! Not a zero average, not a missing value: the record is added exactly as it arrived, so a run
//! can produce a file where some records carry `AVERAGE_` fields and others carry none.
//!
//! # The header gains a line per REQUESTED annotation
//!
//! Whether any record carries it or not, and whether the input declared it or not. A run asking
//! for an annotation the file never mentions still declares `AVERAGE_` for it. A line the input has
//! under that ID already stays, whatever it says.
//!
//! # What is no number stops the run
//!
//! A count or an annotation that `Double.parseDouble` refuses, a list where one value was wanted and
//! a `RAW_GT_COUNT` of fewer than three counts each end it with Java's own exception.

use crate::variant_recalibrator_model::java_parse_double;
use htsjdk_vcf::attributes::parse_vcf_double;
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};
use htsjdk_vcf::variant::{Value, VariantContext};
use std::collections::BTreeMap;

/// `GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY`.
pub const RAW_GENOTYPE_COUNT_KEY: &str = "RAW_GT_COUNT";

/// What the run refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AverageError {
    /// A record with no `RAW_GT_COUNT`, which names the site.
    MissingCounts { contig: String, start: i64 },
    /// What Java throws, by its class and its message.
    Java(&'static str, String),
    /// No annotation given at all. The parser refuses first, so this is unreachable from a
    /// command line and kept because it is the tool's own.
    NoAnnotations,
}

impl AverageError {
    pub fn java_class(&self) -> &'static str {
        match self {
            AverageError::Java(class, _) => class,
            _ => "org.broadinstitute.hellbender.exceptions.UserException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            AverageError::MissingCounts { contig, start } => {
                format!("Need annotation {RAW_GENOTYPE_COUNT_KEY} at site {contig}:{start}")
            }
            AverageError::Java(_, message) => message.clone(),
            AverageError::NoAnnotations => {
                "--summed-annotation-to-divide must be provided.".to_string()
            }
        }
    }
}

/// The INFO line one requested annotation adds, which quotes the source twice.
pub fn average_header_line(annotation: &str) -> HeaderLine {
    HeaderLine::Compound {
        key: "INFO".to_string(),
        id: format!("AVERAGE_{annotation}"),
        number: Cardinality::Fixed(1),
        line_type: LineType::Float,
        description: format!(
            "Average of {annotation} annotation across samples. See {annotation} header line for \
             more information."
        ),
        extra: Vec::new(),
    }
}

/// `onTraversalStart`: the header the writer gets.
pub fn header_with_averages(
    header: &VcfHeader,
    annotations: &[String],
) -> Result<VcfHeader, AverageError> {
    if annotations.is_empty() {
        return Err(AverageError::NoAnnotations);
    }
    let mut out = header.clone();
    for annotation in annotations {
        if !out.has_info_line(&format!("AVERAGE_{annotation}")) {
            out.lines.push(average_header_line(annotation));
        }
    }
    Ok(out)
}

/// `getAttributeAsStringList(key, "")`, for the one key this tool reads.
fn counts(record: &VariantContext) -> Option<Vec<String>> {
    record
        .attributes
        .iter()
        .find(|(key, _)| key == RAW_GENOTYPE_COUNT_KEY)
        .map(|(_, value)| match value {
            Value::List(values) => values.iter().map(render).collect(),
            other => vec![render(other)],
        })
}

fn render(value: &Value) -> String {
    match value {
        Value::Int(number) => number.to_string(),
        Value::Double(number) => number.to_string(),
        Value::Str(text) => text.clone(),
        Value::Bool(flag) => flag.to_string(),
        Value::Missing => ".".to_string(),
        Value::List(values) => values.iter().map(render).collect::<Vec<String>>().join(","),
    }
}

/// `Double.parseDouble`.
fn parse_double(text: &str) -> Result<f64, AverageError> {
    java_parse_double(text).ok_or_else(|| {
        let message = match text.trim() {
            "" => "empty String".to_string(),
            text => format!("For input string: \"{text}\""),
        };
        AverageError::Java("java.lang.NumberFormatException", message)
    })
}

/// `getAttributeAsDouble(annot, 0)` of an attribute that is there: `VCFUtils.parseVcfDouble` takes
/// the format's own spellings of no number and of infinity too.
fn as_double(value: &Value) -> Result<f64, AverageError> {
    let cast = |class: &str, module: &str| {
        let message = format!(
            "class {class} cannot be cast to class java.lang.String ({class} and java.lang.String \
             are in module {module} of loader 'bootstrap')"
        );
        Err(AverageError::Java("java.lang.ClassCastException", message))
    };
    match value {
        Value::Double(number) => Ok(*number),
        Value::Int(number) => Ok(*number as f64),
        Value::Bool(_) => cast("java.lang.Boolean", "java.base"),
        Value::List(_) => cast("java.util.ArrayList", "java.base"),
        value => {
            let text = render(value);
            parse_vcf_double(&text).or_else(|_| parse_double(&text))
        }
    }
}

/// `apply` for one record: the record the writer is handed.
pub fn apply(
    record: VariantContext,
    annotations: &[String],
) -> Result<VariantContext, AverageError> {
    let counts = counts(&record).ok_or_else(|| AverageError::MissingCounts {
        contig: record.contig.clone(),
        start: record.start,
    })?;
    // `getAttributeAsStringList(key, "")` has the default for a missing count.
    let count = |index: usize| match counts.get(index).map(String::as_str) {
        Some(".") => parse_double(""),
        Some(text) => parse_double(text),
        None => Err(AverageError::Java(
            "java.lang.IndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", counts.len()),
        )),
    };
    let divisor = count(1)? + count(2)?;
    let mut averages = BTreeMap::new();
    if divisor > 0.0 {
        for (name, value) in &record.attributes {
            if annotations.contains(name) {
                let average = Value::Double(as_double(value)? / divisor);
                averages.insert(format!("AVERAGE_{name}"), average);
            }
        }
    }
    let mut out = record;
    out.attributes
        .retain(|(name, _)| !averages.contains_key(name));
    out.attributes.extend(averages);
    Ok(out)
}
