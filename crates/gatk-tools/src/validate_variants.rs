//! `ValidateVariants`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.variantutils.ValidateVariants` (GATK 4.6.2.0).
//!
//! The tool writes nothing. Its whole output is whether it threw and what it said, so the message
//! is the only thing there is to be identical about.
//!
//! # Excluding one type puts REF back in the set
//!
//! `ALL` is the default and the one value that does not go through the concrete set. Excluding
//! anything at all builds `CONCRETE_TYPES` (`REF`, `IDS`, `ALLELES`, `CHR_COUNTS`) and removes the
//! exclusions from it, so `--validation-type-to-exclude ALLELES` on a run with no reference is a
//! `MissingReference` refusal: the argument that turns one check off turns another on.
//!
//! # What `ALL` actually checks
//!
//! Two things without a reference, four with one and a dbSNP file. The reference-base check needs a
//! reference and the ID check needs the dbSNP IDs, so a plain run tests less than the name says.
//!
//! # `--validate-GVCF` is three checks, not two
//!
//! The `<NON_REF>` allele in every record, the records being ordered, and the file covering the
//! whole reference. The last counts every uncovered locus and names the first gap, so a two-record
//! GVCF over a 1900-base reference is refused for the 1898 loci it does not describe. It runs at
//! the end of the traversal, so the per-record checks fire first.

/// The checks, as `ValidationType` names them.
///
/// `ALL` is a constant of the enum like the other four and is accepted by
/// `--validation-type-to-exclude`, where it means "exclude everything": the concrete set with
/// `ALL` removed from it is empty, so the run validates nothing at all.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ValidationType {
    All,
    Ref,
    Ids,
    Alleles,
    ChrCounts,
}

impl ValidationType {
    /// The constant's own name, which is the spelling a command line uses.
    pub fn parse(name: &str) -> Option<ValidationType> {
        match name {
            "ALL" => Some(ValidationType::All),
            "REF" => Some(ValidationType::Ref),
            "IDS" => Some(ValidationType::Ids),
            "ALLELES" => Some(ValidationType::Alleles),
            "CHR_COUNTS" => Some(ValidationType::ChrCounts),
            _ => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            ValidationType::All => "ALL",
            ValidationType::Ref => "REF",
            ValidationType::Ids => "IDS",
            ValidationType::Alleles => "ALLELES",
            ValidationType::ChrCounts => "CHR_COUNTS",
        }
    }
}

/// `CONCRETE_TYPES`, in the enum's own order, which is what an exclusion is subtracted from.
pub const CONCRETE_TYPES: [ValidationType; 4] = [
    ValidationType::Ref,
    ValidationType::Ids,
    ValidationType::Alleles,
    ValidationType::ChrCounts,
];

/// The arguments that decide which checks run.
#[derive(Debug, Clone, Default)]
pub struct Arguments {
    pub types_to_exclude: Vec<ValidationType>,
    pub do_not_validate_filtered_records: bool,
    pub warn_on_errors: bool,
    pub validate_gvcf: bool,
    pub has_reference: bool,
}

/// One sample's call: its alleles by index, and whether its own `FT` filters it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Call {
    pub alleles: Vec<Option<usize>>,
    pub filtered: bool,
}

/// As much of a record as the validator reads.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub contig: String,
    pub start: i32,
    pub reference: String,
    pub alternates: Vec<String>,
    /// The ID column split at `;`, empty for `.`.
    pub ids: Vec<String>,
    /// Empty for `.` or `PASS`.
    pub filters: Vec<String>,
    /// The `AC` entries as the record writes them, one per alternate.
    pub allele_counts: Vec<String>,
    /// The `AN` entry, where the record has one.
    pub allele_number: Option<String>,
    /// How many values `AF` carries, zero where the record has none.
    pub allele_frequency_values: usize,
    /// One call per sample.
    ///
    /// Or what the reader says of a sample column it cannot parse, which the first check that
    /// reads the calls fails with: `apply` catches the `TribbleException` of either.
    pub genotypes: Result<Vec<Call>, String>,
    /// The QUAL column, which the GVCF messages print as `%.2f`.
    pub qual: Option<f64>,
    /// The type name the messages carry, which `determineType` decides.
    pub variant_type: String,
    /// Every INFO field, in the SORTED order the message prints them in.
    pub attributes: Vec<(String, String)>,
}

/// What the tool refuses with, each carrying the reference's own words.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ValidationError {
    /// `REF` asked for with no reference, before any record is read.
    MissingReference,
    /// One of the strict checks, which names the input file and the type that was asked for.
    Strict {
        input: String,
        kind: ValidationType,
        detail: String,
    },
    /// A GVCF record without `<NON_REF>`.
    MissingNonRef { record: String },
    /// A GVCF record behind one already traversed.
    OutOfOrder { record: String },
    /// The gaps a GVCF leaves, counted at the end of the traversal.
    NotCovering { loci: i64, first_gap: String },
    /// An `AN` or `AC` that is no integer, whose exception the tool neither words nor warns about.
    NotAnInteger { value: String },
}

impl ValidationError {
    pub fn message(&self) -> String {
        match self {
            ValidationError::MissingReference => {
                "Validation type REF was selected but no reference was provided.  A reference is \
                 specified with the -R command line argument."
                    .to_string()
            }
            ValidationError::Strict {
                input,
                kind,
                detail,
            } => {
                format!(
                    "Input {input} fails strict validation of type {}: {detail}",
                    kind.name()
                )
            }
            ValidationError::MissingNonRef { record } => format!(
                "In a GVCF all records must contain a <NON_REF> allele. Offending record: {record}"
            ),
            // The reference's own grammar, "must ordered", is kept.
            ValidationError::OutOfOrder { record } => format!(
                "In a GVCF all records must ordered. Record: {record} covers a position previously \
                 traversed."
            ),
            ValidationError::NotCovering { loci, first_gap } => format!(
                "A GVCF must cover the entire region. Found {loci} loci with no VariantContext \
                 covering it. The first uncovered segment is:{first_gap}"
            ),
            ValidationError::NotAnInteger { value } => format!("For input string: \"{value}\""),
        }
    }

    pub fn java_class(&self) -> &'static str {
        match self {
            ValidationError::MissingReference => {
                "org.broadinstitute.hellbender.exceptions.UserException$MissingReference"
            }
            ValidationError::Strict { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$FailsStrictValidation"
            }
            ValidationError::NotCovering { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$ValidationFailure"
            }
            ValidationError::NotAnInteger { .. } => "java.lang.NumberFormatException",
            _ => "org.broadinstitute.hellbender.exceptions.UserException",
        }
    }
}

/// The checks a run makes, which is `ALL` unless something was excluded.
///
/// Returns the refusal `ALL` cannot make: asking for `REF` with no reference is decided here,
/// before any record is read, and it is reached by excluding anything at all.
pub fn types_to_apply(arguments: &Arguments) -> Result<Vec<ValidationType>, ValidationError> {
    // `--validate-GVCF` EXCLUDES the allele check, whatever the command line asked for: a GVCF's
    // `<NON_REF>` is never called, so the check would fail on every record. The exclusion is added
    // to the list rather than applied to the result, which is what makes a plain `--validate-GVCF`
    // run take the concrete branch below instead of the `ALL` branch above, and therefore what
    // makes it refuse when there is no reference.
    let mut excluded = arguments.types_to_exclude.clone();
    if arguments.validate_gvcf && !excluded.contains(&ValidationType::Alleles) {
        excluded.push(ValidationType::Alleles);
    }
    // Excluding `ALL` excludes everything, and the concrete exclusions beside it are redundant
    // rather than additive: the reference warns about them and returns an empty list.
    if excluded.contains(&ValidationType::All) {
        return Ok(Vec::new());
    }
    let arguments = &Arguments {
        types_to_exclude: excluded,
        ..arguments.clone()
    };
    if arguments.types_to_exclude.is_empty() {
        // `ALL` on its own, whose checks depend on what the run has: see `validate_record`.
        return Ok(vec![ValidationType::All]);
    }
    let types: Vec<ValidationType> = CONCRETE_TYPES
        .iter()
        .filter(|kind| !arguments.types_to_exclude.contains(kind))
        .copied()
        .collect();
    if types.contains(&ValidationType::Ref) && !arguments.has_reference {
        return Err(ValidationError::MissingReference);
    }
    Ok(types)
}

/// One record against the checks the run makes.
///
/// `reference_base` is what the reference holds at the record's start, where the run has one, and
/// `rs_ids` the IDs of the dbSNP records overlapping it, which is empty without `--dbsnp`.
pub fn validate_record(
    record: &Record,
    input: &str,
    types: &[ValidationType],
    reference_base: Option<&str>,
    rs_ids: &[String],
    arguments: &Arguments,
) -> Result<(), ValidationError> {
    if arguments.do_not_validate_filtered_records && !record.filters.is_empty() {
        return Ok(());
    }

    if arguments.validate_gvcf && !record.alternates.iter().any(|alt| alt == "<NON_REF>") {
        return Err(ValidationError::MissingNonRef {
            record: rendered(record),
        });
    }

    for kind in types {
        let strict = |detail: String| ValidationError::Strict {
            input: input.to_string(),
            kind: *kind,
            detail,
        };
        // `applyValidationType`: `ALL` is the concrete checks in an order that depends on whether
        // there is a reference, and an empty ID set skips the ID check in every branch.
        let checks: &[ValidationType] = match (kind, reference_base.is_some()) {
            (ValidationType::All, true) => &CONCRETE_TYPES,
            (ValidationType::All, false) => &[
                ValidationType::Alleles,
                ValidationType::ChrCounts,
                ValidationType::Ids,
            ],
            _ => std::slice::from_ref(kind),
        };
        for check in checks {
            check_one(record, *check, reference_base, rs_ids).map_err(|refused| match refused {
                Refused::Tribble(detail) => strict(detail),
                Refused::NotAnInteger(value) => ValidationError::NotAnInteger { value },
            })?;
        }
    }
    Ok(())
}

/// What a check ends with: the message of the `TribbleException` the tool reports, or the text
/// `Integer.parseInt` threw on.
enum Refused {
    Tribble(String),
    NotAnInteger(String),
}

impl From<String> for Refused {
    fn from(message: String) -> Refused {
        Refused::Tribble(message)
    }
}

/// `Integer.parseInt` of a declared count.
fn declared_count(text: &str) -> Result<i32, Refused> {
    let refused = |_| Refused::NotAnInteger(text.to_string());
    text.parse().map_err(refused)
}

/// One concrete check, as the `VariantContext.validate*` method of that type, failing with its
/// message.
fn check_one(
    record: &Record,
    kind: ValidationType,
    reference_base: Option<&str>,
    rs_ids: &[String],
) -> Result<(), Refused> {
    match kind {
        ValidationType::Ref => {
            if let Some(observed) = reference_base {
                if !observed.eq_ignore_ascii_case(&record.reference) {
                    return Err(format!(
                        "the REF allele is incorrect for the record at position {}:{}, fasta \
                             says {observed} vs. VCF says {}",
                        record.contig, record.start, record.reference
                    )
                    .into());
                }
            }
        }
        ValidationType::Alleles => {
            // The check is about the GENOTYPES rather than the ALT column: an alternate no
            // sample calls is the failure. SYMBOLIC alleles are excluded from both sides,
            // because a GVCF's `<NON_REF>` is expected never to be called, so the check is
            // about the plain alternates alone.
            let symbolic = |index: usize| {
                index > 0
                    && crate::extract_variant_annotations::is_symbolic(
                        &record.alternates[index - 1],
                    )
            };
            let genotypes = record.genotypes.as_ref().map_err(String::clone)?;
            let observed: Vec<usize> = genotypes
                .iter()
                .flat_map(|call| &call.alleles)
                .flatten()
                .copied()
                .filter(|index| !symbolic(*index))
                .collect();
            let unused = (1..record.alternates.len() + 1)
                .filter(|index| !symbolic(*index))
                .any(|index| !observed.contains(&index));
            if !genotypes.is_empty() && unused {
                return Err(format!(
                    "one or more of the ALT allele(s) for the record at position {}:{} are not \
                         observed at all in the sample genotypes",
                    record.contig, record.start
                )
                .into());
            }
        }
        ValidationType::ChrCounts => {
            // `validateAttributeIsExpectedSize`, on AC and AF, before the genotypes are asked
            // about: one value per alternate, or one where there is none.
            let expected = record.alternates.len().max(1);
            for (key, size) in [
                ("AC", record.allele_counts.len()),
                ("AF", record.allele_frequency_values),
            ] {
                if size != 0 && size != expected {
                    return Err(format!(
                        "the {key} tag has the incorrect number of records at position {}:{}, \
                         {size} vs. {expected}",
                        record.contig, record.start
                    )
                    .into());
                }
            }
            let genotypes = record.genotypes.as_ref().map_err(String::clone)?;
            if genotypes.is_empty() {
                return Ok(());
            }
            // `getCalledChrCount`, which passes over a filtered genotype.
            let counted = genotypes.iter().filter(|call| !call.filtered);
            let called: Vec<usize> = (counted.flat_map(|call| &call.alleles))
                .flatten()
                .copied()
                .collect();
            if let Some(declared) = &record.allele_number {
                let declared = declared_count(declared)?;
                let counted = called.len() as i32;
                if declared != counted {
                    return Err(format!(
                        "the Allele Number (AN) tag is incorrect for the record at position \
                             {}:{}, {declared} vs. {counted}",
                        record.contig, record.start
                    )
                    .into());
                }
            }
            for (index, declared) in record.allele_counts.iter().enumerate() {
                let declared = declared_count(declared)?;
                let counted = called.iter().filter(|allele| **allele == index + 1).count() as i32;
                if declared != counted {
                    return Err(format!(
                        "the Allele Count (AC) tag is incorrect for the record at position \
                             {}:{}, {declared} vs. {counted}",
                        record.contig, record.start
                    )
                    .into());
                }
            }
        }
        // `validateRSIDs`: only an `rs` ID is looked up.
        ValidationType::Ids => {
            if let Some(id) = record
                .ids
                .iter()
                .find(|id| !rs_ids.is_empty() && id.starts_with("rs") && !rs_ids.contains(id))
            {
                return Err(format!(
                    "the rsID {id} for the record at position {}:{} is not in dbSNP",
                    record.contig, record.start
                )
                .into());
            }
        }
        ValidationType::All => {}
    }
    Ok(())
}

/// `validateVariantsOrder`: the previous start, reset at a contig change.
#[derive(Debug, Default)]
pub struct OrderCheck {
    previous_contig: Option<String>,
    previous_start: i32,
}

impl OrderCheck {
    pub fn new() -> OrderCheck {
        OrderCheck {
            previous_contig: None,
            previous_start: -1,
        }
    }

    pub fn check(&mut self, record: &Record) -> Result<(), ValidationError> {
        if self.previous_contig.as_deref() != Some(record.contig.as_str()) {
            self.previous_contig = Some(record.contig.clone());
            self.previous_start = -1;
        }
        if self.previous_start > -1 && record.start < self.previous_start {
            return Err(ValidationError::OutOfOrder {
                record: rendered(record),
            });
        }
        self.previous_start = record.start;
        Ok(())
    }
}

/// `toStringWithoutGenotypes`, which the two GVCF messages quote whole.
///
/// `String.format("[VC %s @ %s Q%s of type=%s alleles=%s attr=%s filters=%s", ...)`, and the
/// format string has no closing bracket: the message ends after the filters, mid-structure. The
/// source is `Unknown` for a file the walker opened, the position collapses to one number when the
/// record spans one base (its end being `END` where it has one), the quality is `%.2f`, the alleles
/// are SORTED with the reference first and the attributes are a sorted `key=value` map.
fn rendered(record: &Record) -> String {
    let mut alleles: Vec<String> = record.alternates.clone();
    alleles.sort();
    let alleles = std::iter::once(format!("{}*", record.reference))
        .chain(alleles)
        .collect::<Vec<_>>()
        .join(", ");
    // A value with several entries is a `List`, which prints as `[a, b]`.
    let attributes = record
        .attributes
        .iter()
        .map(|(key, value)| match value.contains(',') {
            true => format!(
                "{key}=[{}]",
                value.split(',').collect::<Vec<_>>().join(", ")
            ),
            false => format!("{key}={value}"),
        })
        .collect::<Vec<_>>()
        .join(", ");
    // `getEnd()`, which is the `END` attribute where there is one.
    let end = record
        .attributes
        .iter()
        .find(|(key, _)| key == "END")
        .and_then(|(_, value)| value.parse().ok())
        .unwrap_or(record.start + record.reference.len() as i32 - 1);
    let position = if end == record.start {
        format!("{}:{}", record.contig, record.start)
    } else {
        format!("{}:{}-{end}", record.contig, record.start)
    };
    let quality = match record.qual {
        Some(qual) => gatk_engine::java_format::format_decimals(qual, 2),
        None => ".".to_string(),
    };
    format!(
        "[VC Unknown @ {position} Q{quality} of type={} alleles=[{alleles}] attr={{{attributes}}} filters={}",
        record.variant_type,
        record.filters.join(",")
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a record of two calls, `0/1` and the `0/1` its own `FT` filters, is refused with.
    fn refused(
        alternates: &[&str],
        ac: &[&str],
        an: Option<&str>,
        excluded: &[ValidationType],
    ) -> Option<ValidationError> {
        let call = |filtered| Call {
            alleles: vec![Some(0), Some(1)],
            filtered,
        };
        let record = Record {
            contig: "chr20".to_string(),
            start: 100,
            reference: "A".to_string(),
            alternates: alternates.iter().map(|alt| alt.to_string()).collect(),
            ids: Vec::new(),
            filters: Vec::new(),
            allele_counts: ac.iter().map(|count| count.to_string()).collect(),
            allele_number: an.map(str::to_string),
            allele_frequency_values: 0,
            genotypes: Ok(vec![call(false), call(true)]),
            qual: None,
            variant_type: String::new(),
            attributes: Vec::new(),
        };
        let arguments = Arguments {
            types_to_exclude: excluded.to_vec(),
            has_reference: true,
            ..Arguments::default()
        };
        let types = types_to_apply(&arguments).unwrap();
        validate_record(&record, "in.vcf", &types, None, &[], &arguments).err()
    }

    fn refusal(
        alternates: &[&str],
        ac: &[&str],
        an: Option<&str>,
        excluded: &[ValidationType],
    ) -> String {
        refused(alternates, ac, an, excluded).unwrap().message()
    }

    /// GATK 4.7.0.0's words for each: how many values AC has, then AN, then each AC.
    #[test]
    fn chromosome_counts_are_checked_in_htsjdks_order() {
        let concrete = &[ValidationType::Alleles];
        assert_eq!(
            refusal(&["T", "<NON_REF>"], &["5"], Some("9"), concrete),
            "Input in.vcf fails strict validation of type CHR_COUNTS: the AC tag has the incorrect \
             number of records at position chr20:100, 1 vs. 2"
        );
        assert_eq!(
            refusal(&["T"], &["5"], Some("9"), &[]),
            "Input in.vcf fails strict validation of type ALL: the Allele Number (AN) tag is \
             incorrect for the record at position chr20:100, 9 vs. 2"
        );
        assert_eq!(
            refusal(&["T"], &["5"], Some("2"), concrete),
            "Input in.vcf fails strict validation of type CHR_COUNTS: the Allele Count (AC) tag is \
             incorrect for the record at position chr20:100, 5 vs. 1"
        );
    }

    /// htsjdk 5.0.0's `getCalledChrCount` leaves out a genotype its `FT` filters.
    #[test]
    fn a_filtered_call_is_not_counted() {
        assert_eq!(refused(&["T"], &["1"], Some("2"), &[]), None);
        assert_eq!(
            refusal(&["T"], &["2"], Some("4"), &[]),
            "Input in.vcf fails strict validation of type ALL: the Allele Number (AN) tag is \
             incorrect for the record at position chr20:100, 4 vs. 2"
        );
    }

    /// `Integer.parseInt`, which nothing in the tool catches: `AN` first, then each `AC`.
    #[test]
    fn a_count_that_is_no_integer_is_not_a_failed_validation() {
        for (ac, an, value) in [("1", ".", "."), ("x", "2", "x"), ("5", "2.0", "2.0")] {
            let error = refused(&["T"], &[ac], Some(an), &[]).unwrap();
            assert_eq!(error.java_class(), "java.lang.NumberFormatException");
            assert_eq!(error.message(), format!("For input string: \"{value}\""));
        }
    }
}
