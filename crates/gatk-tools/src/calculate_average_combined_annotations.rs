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
//! for an annotation the file never mentions still declares `AVERAGE_` for it.

use gatk_engine::variant_getters::{attribute, java_double};
use htsjdk_vcf::attributes::{as_double, as_string_list, AttributeError};
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};
use htsjdk_vcf::variant::{Value, VariantContext};

/// `GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY`.
pub const RAW_GENOTYPE_COUNT_KEY: &str = "RAW_GT_COUNT";

/// What the run refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AverageError {
    /// A record with no `RAW_GT_COUNT`, which names the site.
    MissingCounts { contig: String, start: i64 },
    /// No annotation given at all. The parser refuses first, so this is unreachable from a
    /// command line and kept because it is the tool's own.
    NoAnnotations,
    /// `genotypeCounts.get(index)` of a `RAW_GT_COUNT` with fewer than three counts.
    TooFewCounts { index: usize, length: usize },
    /// A count, or an annotation to divide, that is no number.
    NotANumber(AttributeError),
}

impl AverageError {
    pub fn java_class(&self) -> &'static str {
        match self {
            AverageError::TooFewCounts { .. } => "java.lang.IndexOutOfBoundsException",
            AverageError::NotANumber(error) => error.class(),
            _ => "org.broadinstitute.hellbender.exceptions.UserException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            AverageError::MissingCounts { contig, start } => {
                format!("Need annotation {RAW_GENOTYPE_COUNT_KEY} at site {contig}:{start}")
            }
            AverageError::NoAnnotations => {
                "--summed-annotation-to-divide must be provided.".to_string()
            }
            AverageError::TooFewCounts { index, length } => {
                format!("Index {index} out of bounds for length {length}")
            }
            AverageError::NotANumber(error) => error.message(),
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
        out.lines.push(average_header_line(annotation));
    }
    Ok(out)
}

/// `apply` for one record: the record the writer is handed.
pub fn apply(
    record: &VariantContext,
    annotations: &[String],
) -> Result<VariantContext, AverageError> {
    let counts =
        attribute(record, RAW_GENOTYPE_COUNT_KEY).ok_or_else(|| AverageError::MissingCounts {
            contig: record.contig.clone(),
            start: record.start,
        })?;
    let counts = as_string_list(Some(counts), "");
    let count = |index: usize| {
        let text = counts.get(index).ok_or(AverageError::TooFewCounts {
            index,
            length: counts.len(),
        })?;
        java_double(text).map_err(AverageError::NotANumber)
    };
    let divisor = count(1)? + count(2)?;
    if divisor <= 0.0 {
        // `if (counter > 0)`, and the else branch adds the variant as it stands.
        return Ok(record.clone());
    }
    let mut out = record.clone();
    for annotation in annotations {
        if let Some(value) = attribute(record, annotation) {
            let value = as_double(Some(value), 0.0).map_err(AverageError::NotANumber)?;
            out.attributes.push((
                format!("AVERAGE_{annotation}"),
                Value::Double(value / divisor),
            ));
        }
    }
    Ok(out)
}
