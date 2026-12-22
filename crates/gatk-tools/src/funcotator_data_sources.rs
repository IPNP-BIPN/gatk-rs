//! Funcotator's data sources beside GENCODE: the fields each declares and what it finds for a
//! variant.
//!
//! Ported from `org.broadinstitute.hellbender.tools.funcotator` (GATK 4.7.0.0):
//! `DataSourceFuncotationFactory`, which they share, and `dataSources.vcf.VcfFuncotationFactory`.

use crate::funcotator_engine::{
    java_string_compare, put, table, Allele, EngineError, Funcotation, TableFuncotation,
};
use gatk_engine::java_hash::JavaHashMap;
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType};
use htsjdk_vcf::variant::{Value, VariantContext};

/// What every one of them has: `DataSourceFuncotationFactory`.
pub struct Source {
    pub name: String,
    pub version: String,
    /// The supported fields and their defaults.
    pub fields: Vec<(String, String)>,
    /// `annotationOverrideMap`: the user's overrides of those fields.
    pub overrides: Vec<(String, String)>,
}

impl Source {
    pub fn new(
        name: &str,
        version: &str,
        fields: Vec<(String, String)>,
        overrides: &[(String, String)],
    ) -> Source {
        let supported = |key: &String| fields.iter().any(|(field, _)| field == key);
        let overrides = overrides.iter().filter(|(key, _)| supported(key)).cloned();
        Source {
            name: name.to_string(),
            version: version.to_string(),
            overrides: overrides.collect(),
            fields,
        }
    }

    /// `getInfoString`.
    pub fn info_string(&self) -> String {
        format!("{} {}", self.name, self.version)
    }

    /// `createFuncotations`' end: the overrides over what was found, or the defaults, which no
    /// override reaches.
    pub fn finish(&self, mut found: Vec<Funcotation>, alternates: &[Allele]) -> Vec<Funcotation> {
        if found.is_empty() {
            return (alternates.iter())
                .map(|alternate| table(&self.fields, alternate, &self.name))
                .collect();
        }
        for funcotation in &mut found {
            if let Funcotation::Table(TableFuncotation { fields, .. }) = funcotation {
                for (key, value) in &self.overrides {
                    put(fields, key, value.clone());
                }
            }
        }
        found
    }
}

/// An INFO value as its `toString()` prints it.
pub fn value_text(value: &Value) -> String {
    match value {
        Value::Bool(flag) => flag.to_string(),
        Value::List(_) => format!("[{}]", elements(value).join(", ")),
        other => other.format().unwrap_or_default(),
    }
}

/// Each element of a list, as its `toString()` prints it.
fn elements(value: &Value) -> Vec<String> {
    match value {
        Value::List(items) => items.iter().map(value_text).collect(),
        other => vec![value_text(other)],
    }
}

/// The names in the order of `new HashSet<>(names)`.
fn in_set_order(names: &[String]) -> Vec<String> {
    JavaHashMap::copy_of(names.iter()).keys().cloned().collect()
}

/// `VcfFuncotationFactory`: the records of a VCF at the variant, by allele.
pub struct VcfSource {
    pub source: Source,
    /// Each declared INFO field and the count it was declared with.
    counts: Vec<(String, Cardinality)>,
}

impl VcfSource {
    /// `populateSupportedFieldNamesFromVcfFile`: the INFO fields by name, then the record's own ID
    /// and FILTER.
    pub fn new(
        name: &str,
        version: &str,
        header: &[HeaderLine],
        overrides: &[(String, String)],
    ) -> VcfSource {
        let mut fields: Vec<(String, String)> = Vec::new();
        let mut counts: Vec<(String, Cardinality)> = Vec::new();
        for line in header {
            let HeaderLine::Compound {
                key,
                id,
                number,
                line_type,
                ..
            } = line
            else {
                continue;
            };
            // The first line of a repeated field is the one kept.
            if key == "INFO" && !counts.iter().any(|(known, _)| known == id) {
                counts.push((id.clone(), *number));
                let absent = match line_type {
                    LineType::Flag => "false",
                    _ => "",
                };
                fields.push((format!("{name}_{id}"), absent.to_string()));
            }
        }
        fields.sort_by(|(a, _), (b, _)| java_string_compare(a, b));
        for own in ["ID", "FILTER"] {
            put(&mut fields, &format!("{name}_{own}"), String::new());
        }
        VcfSource {
            source: Source::new(name, version, fields, overrides),
            counts,
        }
    }

    /// `createFuncotationsOnVariant`, over the records its query returned: each alternate of
    /// `variant` with the records that have it, their values joined by `|`.
    pub fn funcotations(
        &self,
        variant: &VariantContext,
        records: &[&VariantContext],
    ) -> Result<Vec<Funcotation>, EngineError> {
        if records.is_empty() {
            return Ok(Vec::new());
        }
        let name = &self.source.name;
        let mut found: Vec<Option<Vec<(String, String)>>> =
            vec![None; variant.alternate_alleles().len()];
        for record in records {
            let matches = crate::variant_overlap::match_alleles_and_start(variant, record)
                .map_err(|message| EngineError {
                    class: "java.lang.IllegalArgumentException",
                    message,
                })?;
            for (slot, matched) in found.iter_mut().zip(matches) {
                let Some(matched) = matched else { continue };
                let by_allele = record.alleles.len() != 2 || variant.alleles.len() != 2;
                let mut fields = self.source.fields.clone();
                for (key, value) in &record.attributes {
                    let text = self.value(key, value, by_allele.then_some(matched))?;
                    put(&mut fields, &format!("{name}_{key}"), text);
                }
                self.all_declared(&fields)?;
                put(&mut fields, &format!("{name}_ID"), record.id.clone());
                let filters = in_set_order(record.filters.as_deref().unwrap_or_default());
                put(&mut fields, &format!("{name}_FILTER"), filters.join(";"));
                match slot {
                    None => *slot = Some(fields),
                    Some(before) => {
                        for ((_, value), (_, other)) in before.iter_mut().zip(fields) {
                            *value = format!("{value}|{other}");
                        }
                    }
                }
            }
        }
        let alternates = variant.alternate_alleles().iter();
        Ok(alternates
            .zip(found)
            .map(|(alternate, fields)| {
                let alternate = Allele(alternate.display_string());
                table(
                    &fields.unwrap_or(self.source.fields.clone()),
                    &alternate,
                    name,
                )
            })
            .collect())
    }

    /// `populateAnnotationMap`: a value as text, a list by its declared count where either record
    /// has several alternates, `matched` being the data source's.
    fn value(
        &self,
        key: &str,
        value: &Value,
        matched: Option<usize>,
    ) -> Result<String, EngineError> {
        if !matches!(value, Value::List(_)) {
            return Ok(value_text(value));
        }
        let Some((_, count)) = self.counts.iter().find(|(id, _)| id == key) else {
            return Err(EngineError {
                class: "java.lang.NullPointerException",
                message: "Cannot invoke \"htsjdk.variant.vcf.VCFInfoHeaderLine.getCountType()\" \
                          because the return value of \"org.broadinstitute.hellbender.tools.\
                          funcotator.metadata.FuncotationMetadata.retrieveHeaderInfo(String)\" is \
                          null"
                    .to_string(),
            });
        };
        let items = elements(value);
        let at = |index: usize| {
            items.get(index).ok_or_else(|| EngineError {
                class: "java.lang.ArrayIndexOutOfBoundsException",
                message: format!("Index {index} out of bounds for length {}", items.len()),
            })
        };
        match (matched, count) {
            (Some(index), Cardinality::A) => at(index).cloned(),
            (Some(index), Cardinality::R) => Ok(format!("{},{}", at(0)?, at(index + 1)?)),
            _ => Ok(items.join(",")),
        }
    }

    /// `TableFuncotation`'s check that every field was declared.
    fn all_declared(&self, fields: &[(String, String)]) -> Result<(), EngineError> {
        let extra = &fields[self.source.fields.len()..];
        if extra.is_empty() {
            return Ok(());
        }
        let names: Vec<String> = fields.iter().map(|(field, _)| field.clone()).collect();
        let undeclared: Vec<String> = (in_set_order(&names).into_iter())
            .filter(|name| extra.iter().any(|(field, _)| field == name))
            .collect();
        Err(EngineError {
            class: "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
            message: format!(
                "Bad input: Metadata was not valid for the given field names.  Unmatched fields: {}",
                undeclared.join(", ")
            ),
        })
    }
}
