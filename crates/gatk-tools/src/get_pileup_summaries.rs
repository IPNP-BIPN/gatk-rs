//! Ported from `org.broadinstitute.hellbender.tools.walkers.contamination.GetPileupSummaries`
//! (GATK 4.6.2.0).
//!
//! The tool that writes what [`crate::calculate_contamination`] reads. Both ends of that chain are
//! now pinned by goldens, which is worth more than either alone: a table this tool writes is a
//! table that tool can read, and both agree with the reference.
//!
//! # Eleven filters, and one of them is far stricter than anything else here
//!
//! `getDefaultReadFilters` returns eleven, replacing the walker's two. Ten are library filters; the
//! eleventh is `MappingQualityReadFilter` at **50**, which is well above the 10 or 20 the rest of
//! the port meets. A read at 30 is wellformed, mapped, primary and useless to this tool.
//!
//! # Only the first variant at a locus, and only if it is a biallelic SNP in range
//!
//! `featureContext.getValues(variants).get(0)`: the first record, whatever else overlaps. It has to
//! be biallelic AND a SNP AND have an allele frequency strictly inside the bounds, which are
//! exclusive at both ends -- a site at exactly the default 0.01 is not summarised.
//!
//! # The two refusals happen at opposite ends of the run
//!
//! A population VCF whose HEADER has no `AF` is refused in `onTraversalStart`, before a read is
//! touched. A VCF whose header declares `AF` but whose records never carry one is refused in
//! `onTraversalSuccess`, after the whole traversal has run and produced an empty table. Same
//! exception class, and a port that checked both at the start would refuse a run the reference
//! completes.

use gatk_engine::pileup_summary::{self, PileupSummary};
use gatk_engine::variant_getters::attribute;
use gatk_readfilter::{self as filters, with_header, Parameterized};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::attributes::{as_double, AttributeError};
use htsjdk_vcf::variant::VariantContext;

/// `DEFAULT_MIN_POPULATION_AF`.
pub const DEFAULT_MIN_POPULATION_AF: f64 = 0.01;
/// `DEFAULT_MAX_POPULATION_AF`.
pub const DEFAULT_MAX_POPULATION_AF: f64 = 0.2;
/// `DEFAULT_MINIMUM_MAPPING_QUALITY`, which is this tool's own and not the library's.
pub const DEFAULT_MINIMUM_MAPPING_QUALITY: i32 = 50;

/// The eleven filters `getDefaultReadFilters` returns, in its order.
pub const DEFAULT_READ_FILTERS: [&str; 11] = [
    "MappingQualityReadFilter",
    "MappingQualityAvailableReadFilter",
    "MappingQualityNotZeroReadFilter",
    "MappedReadFilter",
    "PrimaryLineReadFilter",
    "NotDuplicateReadFilter",
    "PassesVendorQualityCheckReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter",
    "MateOnSameContigOrNoMappedMateReadFilter",
    "GoodCigarReadFilter",
    "WellformedReadFilter",
];

/// The conjunction those eleven names make.
pub fn default_read_filter(read: &BamRecord, header: &SamHeader) -> bool {
    Parameterized::MappingQuality {
        min: DEFAULT_MINIMUM_MAPPING_QUALITY,
        max: None,
    }
    .test(read)
        && filters::mapping_quality_available(read)
        && filters::mapping_quality_not_zero(read)
        && filters::mapped(read)
        && filters::primary_line(read)
        && filters::not_duplicate(read)
        && filters::passes_vendor_quality_check(read)
        && filters::non_zero_reference_length_alignment(read)
        && filters::mate_on_same_contig_or_no_mapped_mate(read)
        && filters::good_cigar(read)
        && with_header::wellformed(read, header)
}

/// What the tool refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SummariesError {
    /// `onTraversalStart`: the header declares no `AF`.
    HeaderWithoutAlleleFrequency,
    /// `apply`: an `AF` that is not one number.
    NotANumber(AttributeError),
    /// `onTraversalSuccess`: no record carried one.
    NoRecordWithAlleleFrequency,
}

impl SummariesError {
    /// The exception class: `UserException.BadInput` but for what the accessor throws.
    pub fn java_class(&self) -> &'static str {
        match self {
            SummariesError::NotANumber(error) => error.class(),
            _ => "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        }
    }

    /// The message, with the `Bad input: ` prefix the exception adds.
    pub fn message(&self) -> String {
        match self {
            SummariesError::HeaderWithoutAlleleFrequency => {
                "Bad input: Population vcf does not have an allele frequency (AF) info field in \
                 its header."
                    .to_string()
            }
            SummariesError::NotANumber(error) => error.message(),
            SummariesError::NoRecordWithAlleleFrequency => {
                "Bad input: No variants in population vcf had an allele frequency (AF) field."
                    .to_string()
            }
        }
    }
}

/// `getAttributeAsDouble(AF, ...)` for this tool, or nothing without the key.
fn allele_frequency(variant: &VariantContext) -> Result<Option<f64>, AttributeError> {
    (attribute(variant, "AF").map(|value| as_double(Some(value), -1.0))).transpose()
}

/// `isBiallelic() && isSNP()`.
fn is_biallelic_snp(variant: &VariantContext) -> bool {
    variant.alleles.len() == 2
        && crate::remove_nearby_indels::variant_type(variant)
            == crate::remove_nearby_indels::VariantType::Snp
}

/// `doWork`: the table, or the refusal.
///
/// `sites` is what the traversal produced: the variants overlapping each locus, in order, with the
/// base counts of the filtered pileup at it. `header_declares_allele_frequency` is the check
/// `onTraversalStart` makes against the VCF header.
pub fn run(
    sites: &[(Vec<VariantContext>, [i32; 4])],
    header_declares_allele_frequency: bool,
    sample: &str,
    minimum: f64,
    maximum: f64,
) -> Result<String, SummariesError> {
    let mut summaries = Summaries::default();
    for (variants, base_counts) in sites {
        // `getValues(variants)` empty is a locus with no record, which returns before anything
        // else is looked at.
        if let Some(variant) = variants.first() {
            summaries.add(variant, *base_counts, minimum, maximum);
        }
    }
    summaries.finish(header_declares_allele_frequency, sample)
}

/// [`run`] a locus at a time: what `apply` keeps of each, and the checks after the traversal.
#[derive(Debug, Default)]
pub struct Summaries {
    rows: Vec<PileupSummary>,
    saw_with: bool,
    saw_without: bool,
    /// The first `AF` that is not one number, which ends GATK's run at its locus.
    refused: Option<AttributeError>,
}

impl Summaries {
    /// `apply` at a locus whose first overlapping record is `variant`: its row, where the site is
    /// summarised. `base_counts` is `ReadPileup.getBaseCounts()` over the reads that survived the
    /// filters.
    pub fn add(
        &mut self,
        variant: &VariantContext,
        base_counts: [i32; 4],
        minimum: f64,
        maximum: f64,
    ) {
        if self.refused.is_some() || !is_biallelic_snp(variant) {
            return;
        }
        // The two flags are set by `alleleFrequencyInRange`, which is only reached for a biallelic
        // SNP: a triallelic record with no AF sets neither.
        let frequency = match allele_frequency(variant) {
            Ok(Some(frequency)) => frequency,
            Ok(None) => {
                self.saw_without = true;
                return;
            }
            Err(error) => {
                self.refused = Some(error);
                return;
            }
        };
        self.saw_with = true;
        // The bounds are strict at both ends, so a site at exactly either one is excluded.
        if minimum < frequency && frequency < maximum {
            self.rows.extend(PileupSummary::from_base_counts(
                &variant.contig,
                variant.start as i32,
                frequency,
                variant.alleles[0].base_string().as_bytes()[0],
                variant.alleles[1].base_string().as_bytes()[0],
                base_counts,
            ));
        }
    }

    /// The table, or the refusal: the header's check first, then the records'.
    pub fn finish(
        self,
        header_declares_allele_frequency: bool,
        sample: &str,
    ) -> Result<String, SummariesError> {
        if !header_declares_allele_frequency {
            return Err(SummariesError::HeaderWithoutAlleleFrequency);
        }
        if let Some(error) = self.refused {
            return Err(SummariesError::NotANumber(error));
        }
        // The second check, after the traversal rather than before it.
        if self.saw_without && !self.saw_with {
            return Err(SummariesError::NoRecordWithAlleleFrequency);
        }
        Ok(pileup_summary::write_to_file(sample, &self.rows))
    }
}
