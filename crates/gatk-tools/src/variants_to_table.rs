//! `VariantsToTable`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.variantutils.VariantsToTable` (GATK 4.6.2.0).
//!
//! A VCF in, a tab-separated table out, where almost no column is a copy of the file.
//!
//! # Two cells carry Java's rendering rather than the file's
//!
//! `-F AS_*` is a wildcard over the INFO keys, and what it collects into is a `TreeSet<String>` of
//! the **values**. So the order is the values' order and not the keys': a record whose `AS_QD` is
//! `20.0` and whose `AS_SB` is a list comes out `20.0,[10, 5]`, the AS_QD first because `2` sorts
//! before `[`, and the list rendered as Java prints a `List`, brackets and space included.
//!
//! `-ASF` then strips the brackets and splits on the comma without trimming, so the second entry of
//! `[10, 5]` is **` 5`**, a leading space and all, and that is what lands in the cell. The same
//! field read with `-F` gives `10, 5`. Both are reproduced: a port that trimmed would produce a
//! tidier table than the reference does.
//!
//! # What the defaults do
//!
//! No field at all means every field the header declares: the mandatory columns except INFO, then
//! every INFO line, then every FORMAT line with `GT` forced to the front. And asking for no
//! genotype field empties the sample list, so `-F CHROM` produces one column rather than one per
//! sample.
//!
//! # Splitting
//!
//! `--split-multi-allelic` produces one row per alternate, and `addFieldValue` spreads a value
//! across those rows **only when it is a list of exactly the right length**. A `Number=R` field has
//! one entry too many, so it lands whole in every row; a `Number=A` field is split. `-ASF` is what
//! makes an R-type field split properly, by dropping its first entry, which is the reference's.
//!
//! `-ASGF AD` is special-cased to `<reference depth>,<alternate depth>` per row, which no other
//! field is.

use std::collections::{BTreeSet, HashMap};
use std::fmt::Write;

use gatk_annotation::pedigree::{genotype_type, GenotypeType};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::genotypes_context::GenotypeError;
use htsjdk_vcf::variant::{Genotype, Value, VariantContext};

use crate::remove_nearby_indels::{variant_type, VariantType};

/// The arguments that decide the shape of the table.
#[derive(Debug, Clone, Default)]
pub struct Arguments {
    pub fields: Vec<String>,
    pub genotype_fields: Vec<String>,
    pub allele_specific_fields: Vec<String>,
    pub allele_specific_genotype_fields: Vec<String>,
    pub split_multi_allelic: bool,
    pub show_filtered: bool,
    pub moltenize: bool,
    pub error_if_missing_data: bool,
}

/// The site columns that look at a record's genotypes; `NSAMPLES`, their count, needs no parse.
const OVER_GENOTYPES: [&str; 7] = [
    "HET",
    "HOM-REF",
    "HOM-VAR",
    "NO-CALL",
    "VAR",
    "NCALLED",
    "SAMPLE_NAME",
];

/// Why a record produces no rows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// `--error-if-missing-data` on a field the record lacks.
    Missing { field: String },
    /// A genotype block that does not parse, met by the first column that looks into it.
    Genotypes(GenotypeError),
    /// A `NullPointerException`, by the message the JVM gives it.
    NullPointer(&'static str),
}

impl Refusal {
    /// `-ASGF` with `--split-multi-allelic` on a field htsjdk keeps INLINE (`GT`, `GQ`, `DP`, `PL`,
    /// `FT`): `hasAnyAttribute` says yes and `getExtendedAttribute` returns null.
    pub const EXTENDED_ATTRIBUTE: Refusal = Refusal::NullPointer("Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)\" is null");
    /// `-ASGF FT` on a genotype that passes: `hasAnyAttribute` says yes for `FT` always.
    pub const ANY_ATTRIBUTE: Refusal = Refusal::NullPointer("Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getAnyAttribute(String)\" is null");
    /// `-ASF` with `--split-multi-allelic` on a field the header does not declare.
    pub const INFO_LINE: Refusal = Refusal::NullPointer("Cannot invoke \"htsjdk.variant.vcf.VCFInfoHeaderLine.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.getInfoHeaderLine(String)\" is null");
    /// The same for `-ASGF`.
    pub const FORMAT_LINE: Refusal = Refusal::NullPointer("Cannot invoke \"htsjdk.variant.vcf.VCFFormatHeaderLine.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.getFormatHeaderLine(String)\" is null");
    /// `SAMPLE_NAME` in a file with no samples.
    pub const FIRST_GENOTYPE: Refusal = Refusal::NullPointer("Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getSampleName()\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getGenotype(int)\" is null");
}

/// The fields the header declares, and whether each one's count is `R`, which is the only thing
/// `-ASF` and `-ASGF` treat differently.
#[derive(Debug, Clone, Default)]
pub struct CountTypes {
    pub info: HashMap<String, bool>,
    pub format: HashMap<String, bool>,
}

const MISSING_DATA: &str = "NA";

/// One row of the table: its cells end to end, and where each one ends.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Row {
    text: String,
    ends: Vec<usize>,
}

impl Row {
    pub fn cells(&self) -> impl Iterator<Item = &str> {
        let starts = std::iter::once(0).chain(self.ends.iter().copied());
        starts
            .zip(&self.ends)
            .map(|(start, end)| &self.text[start..*end])
    }

    fn cell(&mut self, write: impl FnOnce(&mut String)) {
        write(&mut self.text);
        self.ends.push(self.text.len());
    }
}

/// `extractFields`: the rows one record produces, in place of the ones `rows` held.
///
/// `samples` is where the record keeps the genotype of each sample the table has columns for: the
/// columns are in the names' order and the genotypes in the file's.
pub fn extract_fields(
    vc: &VariantContext,
    samples: &[usize],
    arguments: &Arguments,
    counts: &CountTypes,
    rows: &mut Vec<Row>,
) -> Result<(), Refusal> {
    let split = arguments.split_multi_allelic;
    let count = if split {
        vc.alternate_alleles().len()
    } else {
        1
    };
    rows.resize_with(count, Row::default);
    for row in rows.iter_mut() {
        row.text.clear();
        row.ends.clear();
    }

    for field in &arguments.fields {
        if split && field == "ALT" {
            let alternates = vc.alternate_alleles();
            add_list(rows, alternates.len(), |out, i| {
                push_allele(out, &alternates[i])
            });
            continue;
        }
        if OVER_GENOTYPES.contains(&field.as_str()) {
            vc.genotypes.try_get().map_err(Refusal::Genotypes)?;
        }
        if getter(rows, vc, field)? {
        } else if let Some(value) = attribute(vc, field) {
            add_value(rows, value);
        } else if let Some(prefix) = field.strip_suffix('*') {
            // A `TreeSet<String>` of the VALUES, so the order is theirs and not the keys'.
            let matched: BTreeSet<String> = vc
                .attributes
                .iter()
                .filter(|(key, _)| key.starts_with(prefix))
                .map(|(_, value)| java_string(value))
                .collect();
            if matched.is_empty() {
                add(rows, |out| out.push_str(MISSING_DATA));
            } else {
                add(rows, |out| push_joined(out, &matched, ","));
            }
        } else {
            missing(rows, field, arguments)?;
        }
    }

    for field in &arguments.allele_specific_fields {
        let Some(value) = attribute(vc, field) else {
            missing(rows, field, arguments)?;
            continue;
        };
        // `getAttributeAsString` then `replace("[","").replace("]","")`, with no trim: the space
        // after the comma survives into the cell.
        let text = java_string(value).replace(['[', ']'], "");
        if split {
            let per_allele = counts.info.get(field).ok_or(Refusal::INFO_LINE)?;
            add_allele_specific(rows, &text, *per_allele);
        } else {
            add(rows, |out| out.push_str(&text));
        }
    }

    if samples.is_empty() {
        return Ok(());
    }
    // Only here: a field missing above is reported with the genotypes still as the file wrote them.
    let genotypes: &[Genotype] = vc.genotypes.try_get().map_err(Refusal::Genotypes)?;
    for genotype in samples.iter().map(|sample| &genotypes[*sample]) {
        for field in &arguments.genotype_fields {
            if !add_genotype_field(rows, genotype, field) {
                missing(rows, field, arguments)?;
            }
        }
        for field in &arguments.allele_specific_genotype_fields {
            if !has_any_attribute(genotype, field) {
                missing(rows, field, arguments)?;
                continue;
            }
            match (field.as_str(), &genotype.ad) {
                // The one field with its own rule: the reference depth is repeated beside each
                // alternate's.
                ("AD", Some(depths)) if split => {
                    add_list(rows, depths.len().saturating_sub(1), |out, i| {
                        let _ = write!(out, "{},{}", depths[0], depths[i + 1]);
                    });
                }
                ("AD", Some(depths)) => add(rows, |out| push_joined(out, depths, ",")),
                ("GT" | "GQ" | "DP" | "PL" | "FT", _) if split => {
                    return Err(Refusal::EXTENDED_ATTRIBUTE)
                }
                ("GT", _) => add(rows, |out| {
                    out.push('[');
                    for (at, allele) in genotype.alleles.iter().enumerate() {
                        if at > 0 {
                            out.push_str(", ");
                        }
                        push_allele(out, allele);
                    }
                    out.push(']');
                }),
                ("PL", _) => add(rows, |out| {
                    out.push('[');
                    push_joined(out, genotype.pl.iter().flatten(), ", ");
                    out.push(']');
                }),
                ("FT", _) if genotype.filters.is_none() => return Err(Refusal::ANY_ATTRIBUTE),
                _ => match genotype.get(field) {
                    Some(value) if split => {
                        let per_allele = counts.format.get(field).ok_or(Refusal::FORMAT_LINE)?;
                        add_allele_specific(rows, &java_string(value), *per_allele);
                    }
                    Some(value) => add(rows, |out| push_java_string(out, value)),
                    None => {
                        add_genotype_field(rows, genotype, field);
                    }
                },
            }
        }
    }
    Ok(())
}

/// `addFieldValue` of a value that is no list: every row gets it.
fn add(rows: &mut [Row], write: impl Fn(&mut String)) {
    for row in rows {
        row.cell(&write);
    }
}

/// `addFieldValue` of a list: one of exactly the right length is spread, any other is repeated.
fn add_list(rows: &mut [Row], length: usize, write: impl Fn(&mut String, usize)) {
    if rows.len() > 1 && length == rows.len() {
        for (at, row) in rows.iter_mut().enumerate() {
            row.cell(|out| write(out, at));
        }
        return;
    }
    add(rows, |out| {
        for at in 0..length {
            if at > 0 {
                out.push(',');
            }
            write(out, at);
        }
    });
}

fn add_value(rows: &mut [Row], value: &Value) {
    match value {
        Value::List(items) => add_list(rows, items.len(), |out, at| {
            push_java_string(out, &items[at])
        }),
        value => add(rows, |out| push_java_string(out, value)),
    }
}

/// `addAlleleSpecificFieldValue` of a text split on its commas, less the trailing empty strings
/// Java drops. An R-type field drops the reference's entry, which is what makes the rest line up
/// with the alternates.
fn add_allele_specific(rows: &mut [Row], text: &str, per_allele: bool) {
    let mut parts: Vec<&str> = text.split(',').collect();
    while !text.is_empty() && parts.last() == Some(&"") {
        parts.pop();
    }
    let parts = parts.get(usize::from(per_allele)..).unwrap_or_default();
    add_list(rows, parts.len(), |out, at| out.push_str(parts[at]));
}

fn missing(rows: &mut [Row], field: &str, arguments: &Arguments) -> Result<(), Refusal> {
    if arguments.error_if_missing_data {
        return Err(Refusal::Missing {
            field: field.to_string(),
        });
    }
    add(rows, |out| out.push_str(MISSING_DATA));
    Ok(())
}

fn attribute<'a>(vc: &'a VariantContext, field: &str) -> Option<&'a Value> {
    vc.attributes
        .iter()
        .find(|(name, _)| name == field)
        .map(|(_, value)| value)
}

/// `Object.toString` of an attribute, which for a list is `[a, b]`.
fn push_java_string(out: &mut String, value: &Value) {
    match value {
        Value::Missing => out.push('.'),
        Value::Int(value) => {
            let _ = write!(out, "{value}");
        }
        Value::Double(value) => {
            out.push_str(&gatk_engine::tsv_table::java_double_to_string(*value));
        }
        Value::Bool(value) => {
            let _ = write!(out, "{value}");
        }
        Value::Str(text) => out.push_str(text),
        Value::List(items) => {
            out.push('[');
            for (at, item) in items.iter().enumerate() {
                if at > 0 {
                    out.push_str(", ");
                }
                push_java_string(out, item);
            }
            out.push(']');
        }
    }
}

fn java_string(value: &Value) -> String {
    let mut out = String::new();
    push_java_string(&mut out, value);
    out
}

/// `Allele.toString`.
fn push_allele(out: &mut String, allele: &Allele) {
    if allele.is_no_call() {
        out.push('.');
    }
    out.push_str(&allele.display_string());
    if allele.is_reference() {
        out.push('*');
    }
}

fn push_joined<T: std::fmt::Display>(
    out: &mut String,
    items: impl IntoIterator<Item = T>,
    separator: &str,
) {
    for (at, item) in items.into_iter().enumerate() {
        if at > 0 {
            out.push_str(separator);
        }
        let _ = write!(out, "{item}");
    }
}

/// `Genotype.hasAnyAttribute`, which says yes for `FT` always.
fn has_any_attribute(genotype: &Genotype, key: &str) -> bool {
    match key {
        "GT" => genotype.is_available(),
        "GQ" => genotype.gq.is_some(),
        "DP" => genotype.dp.is_some(),
        "AD" => genotype.ad.is_some(),
        "PL" => genotype.pl.is_some(),
        "FT" => true,
        key => genotype.get(key).is_some(),
    }
}

/// `getAnyAttribute` as `-GF` writes it; `false` for one that is absent or null, and an `FT` is
/// null for a genotype that passes.
fn add_genotype_field(rows: &mut [Row], genotype: &Genotype, key: &str) -> bool {
    match key {
        // `getGenotypeString(true)` writes the BASES rather than the indices, in the file's order.
        "GT" if genotype.is_available() => add(rows, |out| {
            for (at, allele) in genotype.alleles.iter().enumerate() {
                if at > 0 {
                    out.push(if genotype.phased { '|' } else { '/' });
                }
                out.push_str(&allele.base_string());
            }
        }),
        "GT" => return false,
        "GQ" | "DP" => match if key == "GQ" {
            genotype.gq
        } else {
            genotype.dp
        } {
            Some(value) => add(rows, |out| {
                let _ = write!(out, "{value}");
            }),
            None => return false,
        },
        "AD" | "PL" => match if key == "AD" {
            &genotype.ad
        } else {
            &genotype.pl
        } {
            Some(values) => add_list(rows, values.len(), |out, at| {
                let _ = write!(out, "{}", values[at]);
            }),
            None => return false,
        },
        "FT" => match &genotype.filters {
            Some(filters) => add(rows, |out| out.push_str(filters)),
            None => return false,
        },
        key => match genotype.get(key) {
            Some(value) => add_value(rows, value),
            None => return false,
        },
    }
    true
}

/// The columns computed from the record rather than read off it; `false` for any other name.
fn getter(rows: &mut [Row], vc: &VariantContext, field: &str) -> Result<bool, Refusal> {
    let genotypes = |rows: &mut [Row], kinds: &[GenotypeType]| {
        let count = vc
            .genotypes
            .iter()
            .filter(|genotype| kinds.contains(&genotype_type(genotype)))
            .count();
        add(rows, |out| push_joined(out, [count], ""));
    };
    match field {
        "CHROM" => add(rows, |out| out.push_str(&vc.contig)),
        "POS" => add(rows, |out| push_joined(out, [vc.start], "")),
        "REF" => add(rows, |out| out.push_str(&vc.reference().display_string())),
        "ALT" => add(rows, |out| {
            if vc.alternate_alleles().is_empty() {
                out.push('.');
            }
            for (at, allele) in vc.alternate_alleles().iter().enumerate() {
                if at > 0 {
                    out.push(',');
                }
                push_allele(out, allele);
            }
        }),
        "ID" => add(rows, |out| out.push_str(&vc.id)),
        // `Double.toString` of the phred score: an integer quality is written with a `.0`, and a
        // missing one, whose log10 error is 1, is `-10.0`.
        "QUAL" => {
            let qual = gatk_engine::tsv_table::java_double_to_string(vc.phred_scaled_qual());
            add(rows, |out| out.push_str(&qual));
        }
        // `PASS` for a record whose column said `.`, which is not what the file holds.
        "FILTER" => match vc.filters.as_deref() {
            None | Some([]) => add(rows, |out| out.push_str("PASS")),
            Some(filters) => {
                let filters = filters_in_set_order(filters);
                add(rows, |out| push_joined(out, &filters, ","));
            }
        },
        "TYPE" => add(rows, |out| {
            out.push_str(match variant_type(vc) {
                VariantType::NoVariation => "NO_VARIATION",
                VariantType::Snp => "SNP",
                VariantType::Mnp => "MNP",
                VariantType::Indel => "INDEL",
                VariantType::Symbolic => "SYMBOLIC",
                VariantType::Mixed => "MIXED",
            })
        }),
        "EVENTLENGTH" => {
            // `Allele.length()`, which is 0 for a symbolic allele.
            let length = |allele: &Allele| match allele.is_symbolic() {
                true => 0,
                false => allele.len() as i32,
            };
            let mut longest = 0i32;
            for alternate in vc.alternate_alleles() {
                let change = length(alternate) - length(vc.reference());
                if change.abs() > longest.abs() {
                    longest = change;
                }
            }
            add(rows, |out| push_joined(out, [longest], ""));
        }
        "TRANSITION" => {
            let transition = match vc.alternate_alleles() {
                [alternate] if variant_type(vc) == VariantType::Snp => {
                    let bases = (vc.reference().display_string(), alternate.display_string());
                    match (&*bases.0, &*bases.1) {
                        ("A", "G") | ("G", "A") | ("C", "T") | ("T", "C") => "1",
                        _ => "0",
                    }
                }
                _ => "-1",
            };
            add(rows, |out| out.push_str(transition));
        }
        "HET" => genotypes(rows, &[GenotypeType::Het]),
        "HOM-REF" => genotypes(rows, &[GenotypeType::HomRef]),
        "HOM-VAR" => genotypes(rows, &[GenotypeType::HomVar]),
        "NO-CALL" => genotypes(rows, &[GenotypeType::NoCall]),
        "VAR" => genotypes(rows, &[GenotypeType::Het, GenotypeType::HomVar]),
        "NSAMPLES" => add(rows, |out| push_joined(out, [vc.genotypes.len()], "")),
        // `getNSamples() - getNoCallCount()`, so a genotype with no `GT` is called.
        "NCALLED" => genotypes(
            rows,
            &[
                GenotypeType::Unavailable,
                GenotypeType::HomRef,
                GenotypeType::Het,
                GenotypeType::HomVar,
                GenotypeType::Mixed,
            ],
        ),
        "MULTI-ALLELIC" => add(rows, |out| {
            push_joined(out, [vc.alternate_alleles().len() > 1], "");
        }),
        "SAMPLE_NAME" => {
            let first = vc.genotypes.first().ok_or(Refusal::FIRST_GENOTYPE)?;
            add(rows, |out| out.push_str(&first.sample_name));
        }
        _ => return Ok(false),
    }
    Ok(true)
}

/// `VariantContext.getFilters()`, a `HashSet`, in its own order.
///
/// shortcut: the file's order when a bucket holds eight or more filters, which `hash_set_order`
/// does not lay out.
pub fn filters_in_set_order(filters: &[String]) -> Vec<String> {
    gatk_engine::java_hash::hash_set_order(filters).unwrap_or_else(|_| filters.to_vec())
}

/// The header line, and the sample-qualified genotype columns under it.
pub fn header(samples: &[String], arguments: &Arguments) -> Vec<String> {
    if arguments.moltenize {
        return vec![
            "RecordID".to_string(),
            "Sample".to_string(),
            "Variable".to_string(),
            "Value".to_string(),
        ];
    }
    let mut fields = arguments.fields.clone();
    fields.extend(arguments.allele_specific_fields.clone());
    for sample in samples {
        // A space in a sample name is legal and wrecks an R data frame, so it becomes an
        // underscore here and nowhere else.
        let name = sample.replace(' ', "_");
        for field in arguments
            .genotype_fields
            .iter()
            .chain(arguments.allele_specific_genotype_fields.iter())
        {
            fields.push(format!("{name}.{field}"));
        }
    }
    fields
}
