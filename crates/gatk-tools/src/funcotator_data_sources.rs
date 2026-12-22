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

/// `getInfoHeaderLines`: each INFO field's name, count and type, as its first line has them.
pub fn info_lines(header: &[HeaderLine]) -> Vec<(&str, Cardinality, LineType)> {
    let mut out: Vec<(&str, Cardinality, LineType)> = Vec::new();
    for line in header {
        if let HeaderLine::Compound {
            key,
            id,
            number,
            line_type,
            ..
        } = line
        {
            if key == "INFO" && !out.iter().any(|(known, ..)| known == id) {
                out.push((id, *number, *line_type));
            }
        }
    }
    out
}

/// `CustomMafFuncotationCreator.createCustomMafDbSnpFields`: how dbSNP validated the variant, from
/// each of its funcotations among these.
pub fn dbsnp_validation(funcotations: &[Funcotation]) -> Vec<Funcotation> {
    const THOUSAND_GENOMES: [&str; 7] = [
        "KGVAL",
        "KGPROD",
        "KGPilot1",
        "KGPilot123",
        "KGPilot3",
        "KGPhase1",
        "KGPhase3",
    ];
    let of_dbsnp = |f: &&Funcotation| f.data_source_name().starts_with("dbSNP");
    (funcotations.iter().filter(of_dbsnp))
        .map(|f| {
            let holds = |field: &&str| {
                let value = f.field(&format!("dbSNP_{field}")).unwrap_or_default();
                value.to_lowercase().contains("true")
            };
            let mut by = Vec::new();
            by.extend(holds(&"VLD").then_some("byFrequency"));
            by.extend(
                (THOUSAND_GENOMES.iter().any(|field| holds(field))).then_some("by1000genomes"),
            );
            let status = ("custom_dbsnp_val_status".to_string(), by.join(";"));
            table(&[status], &f.alt_allele(), "MAF_DBSNP_OUTPUT")
        })
        .collect()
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
        let lines = info_lines(header);
        let default = |line_type| {
            if line_type == LineType::Flag {
                "false"
            } else {
                ""
            }
        };
        let mut fields: Vec<(String, String)> = (lines.iter())
            .map(|(id, _, line_type)| (format!("{name}_{id}"), default(*line_type).to_string()))
            .collect();
        fields.sort_by(|(a, _), (b, _)| java_string_compare(a, b));
        for own in ["ID", "FILTER"] {
            put(&mut fields, &format!("{name}_{own}"), String::new());
        }
        VcfSource {
            source: Source::new(name, version, fields, overrides),
            counts: (lines.iter())
                .map(|(id, count, _)| (id.to_string(), *count))
                .collect(),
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

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">\n\
        ##INFO=<ID=AD,Number=R,Type=Integer,Description=\"a\">\n\
        ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"a\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

    fn records(lines: &str) -> htsjdk_vcf::reader::VcfFile {
        htsjdk_vcf::reader::read_vcf(&format!("{HEADER}{lines}")).unwrap()
    }

    /// The values `source` finds in `lines` for each alternate of `variant`.
    fn found(source: &VcfSource, variant: &str, lines: &str) -> Result<Vec<String>, String> {
        let (variant, lines) = (records(variant), records(lines));
        let records: Vec<&VariantContext> = lines.records.iter().collect();
        let found = (source.funcotations(&variant.records[0], &records)).map_err(|e| e.message)?;
        let alternates: Vec<Allele> = (variant.records[0].alternate_alleles().iter())
            .map(|alternate| Allele(alternate.display_string()))
            .collect();
        let values = |f: &Funcotation| {
            let names = f.field_names();
            let values: Vec<String> = names.iter().map(|name| f.field(name).unwrap()).collect();
            values.join(" ")
        };
        let found = source.source.finish(found, &alternates);
        Ok(found.iter().map(values).collect())
    }

    #[test]
    fn a_vcf_answers_for_each_alternate() {
        let header = records("").header.lines;
        let overrides = [
            ("X_AF".to_string(), "mine".to_string()),
            ("AF".to_string(), "another's".to_string()),
        ];
        let source = VcfSource::new("X", "1", &header, &[]);
        let fields: Vec<&str> = (source.source.fields.iter().map(|(field, _)| &**field)).collect();
        assert_eq!(fields, ["X_AD", "X_AF", "X_DB", "X_ID", "X_FILTER"]);

        // An `A` value is the matched allele's and an `R` value the reference's and its own; a
        // second record adds its own, and an alternate without a match keeps the defaults.
        let variant = "1\t100\t.\tG\tC,T\t.\t.\t.\n";
        let first = "1\t100\trs1\tG\tA,T\t.\tPASS\tAF=0.1,0.2;AD=7,8,9;DB\n";
        let second = "1\t100\t.\tG\tT\t.\tlow\tAF=0.3\n";
        assert_eq!(
            found(&source, variant, &format!("{first}{second}")).unwrap(),
            ["  false  ", "7,9| 0.2|0.3 true|false rs1|. |low"]
        );
        // Two records of one alternate each: a list is given whole.
        let variant = "1\t100\t.\tG\tT\t.\t.\t.\n";
        assert_eq!(
            found(&source, variant, "1\t100\t.\tG\tT\t.\t.\tAD=7,8\n").unwrap(),
            ["7,8  false . "]
        );
        // Nothing over the variant leaves the defaults, which no override reaches.
        let source = VcfSource::new("X", "1", &header, &overrides);
        assert_eq!(found(&source, variant, "").unwrap(), ["  false  "]);
        assert_eq!(
            found(&source, variant, second).unwrap(),
            [" mine false . low"]
        );
        assert_eq!(
            found(&source, variant, "1\t100\t.\tG\tT\t.\t.\tZZ=1;AF=1\n").unwrap_err(),
            "Bad input: Metadata was not valid for the given field names.  Unmatched fields: X_ZZ"
        );
    }

    #[test]
    fn dbsnp_s_validation_is_told_once_a_kind() {
        let field = |key: &str, value: &str| (key.to_string(), value.to_string());
        let alternate = Allele("T".to_string());
        let fields = [
            field("dbSNP_KGPhase1", "true"),
            field("dbSNP_KGPhase3", "false|true"),
            field("dbSNP_VLD", "true"),
        ];
        let status = |source: &str| {
            let found = dbsnp_validation(&[table(&fields, &alternate, source)]);
            found
                .first()
                .and_then(|f| f.field("custom_dbsnp_val_status"))
        };
        assert_eq!(
            status("dbSNP").as_deref(),
            Some("byFrequency;by1000genomes")
        );
        assert_eq!(status("ClinVar"), None);
    }
}
