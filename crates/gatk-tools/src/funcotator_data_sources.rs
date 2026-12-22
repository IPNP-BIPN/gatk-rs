//! Funcotator's data sources beside GENCODE: the fields each declares and what it finds for a
//! variant.
//!
//! Ported from `org.broadinstitute.hellbender.tools.funcotator` (GATK 4.7.0.0):
//! `DataSourceFuncotationFactory`, which they share, `dataSources.vcf.VcfFuncotationFactory`,
//! `dataSources.xsv`'s `SimpleKeyXsvFuncotationFactory` and `LocatableXsvFuncotationFactory`, the
//! last with `utils.codecs.xsvLocatableTable.XsvLocatableTableCodec`, and
//! `dataSources.cosmic.CosmicFuncotationFactory`.

use crate::funcotator::transcript_id_without_version_number;
use crate::funcotator_engine::{
    java_string_compare, put, table, Allele, EngineError, Funcotation, TableFuncotation, Variant,
};
use crate::sqlite_rows::{self, Value as Column};
use crate::sv_breakpoints::java_lines;
use gatk_engine::java_hash::JavaHashMap;
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType};
use htsjdk_vcf::variant::{Value, VariantContext};
use regex::Regex;
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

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

/// `Utils.split`: the pieces `delimiter` parts, less the empty ones at the end.
pub(crate) fn split(text: &str, delimiter: &str) -> Vec<String> {
    if text.is_empty() {
        return vec![String::new()];
    }
    let mut pieces: Vec<String> = if delimiter.is_empty() {
        text.chars().map(String::from).collect()
    } else {
        text.split(delimiter).map(String::from).collect()
    };
    while pieces.last().is_some_and(String::is_empty) {
        pieces.pop();
    }
    pieces
}

/// A regular expression's `\s`.
const BLANK: [char; 6] = [' ', '\t', '\n', '\u{b}', '\u{c}', '\r'];

/// `ArrayList.remove(int)`.
fn remove(items: &mut Vec<String>, index: i32) -> Result<String, EngineError> {
    match usize::try_from(index) {
        Ok(at) if at < items.len() => Ok(items.remove(at)),
        _ => Err(EngineError {
            class: "java.lang.IndexOutOfBoundsException",
            message: format!("Index {index} out of bounds for length {}", items.len()),
        }),
    }
}

fn malformed(message: String) -> EngineError {
    EngineError {
        class: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
        message: format!("Unknown file is malformed: {message}"),
    }
}

/// `SimpleKeyXsvFuncotationFactory`: a table with a row of values a gene or a transcript.
pub struct KeyedTable {
    pub source: Source,
    names: Vec<String>,
    of_transcripts: bool,
    rows: HashMap<String, Vec<String>>,
}

impl KeyedTable {
    /// The table in `text`, the file at `uri` that a checked config of these `properties` names.
    pub fn new(
        properties: &BTreeMap<String, String>,
        uri: &str,
        text: &str,
        overrides: &[(String, String)],
    ) -> Result<KeyedTable, EngineError> {
        let (name, delimiter) = (&properties["name"], &properties["xsv_delimiter"]);
        let key_column = properties["xsv_key_column"].parse().unwrap_or_default();
        let of_transcripts = properties["xsv_key"] == "TRANSCRIPT_ID";
        let permissive = properties["xsv_permissive_cols"].eq_ignore_ascii_case("true");

        let mut lines = java_lines(text).into_iter();
        let mut names: Vec<String> = (split(lines.next().unwrap_or_default(), delimiter).iter())
            .map(|column| format!("{name}_{}", column.trim_matches(BLANK).replace(' ', "_")))
            .collect();
        if names.len() < 2 {
            return Err(malformed(format!(
                "Data Source is badly formatted ({uri}) - contains too few columns ({})!  Is the \
                 delimiter specified incorrectly?",
                names.len()
            )));
        }
        remove(&mut names, key_column)?;

        let mut rows = HashMap::new();
        let (mut number, mut empty) = (2, false);
        for line in lines {
            // An empty line is one too many only when another follows it.
            if line.is_empty() && !empty {
                empty = true;
                continue;
            }
            if empty {
                return Err(malformed(format!(
                    "File contains an empty line ({number}).  All lines must have data."
                )));
            }
            let mut row = split(line, delimiter);
            let mut key = remove(&mut row, key_column)?;
            if of_transcripts {
                key = transcript_id_without_version_number(&key);
            }
            let (found, wanted) = (row.len(), names.len());
            if found != wanted && !permissive {
                return Err(malformed(format!(
                    "Data Source is badly formatted ({uri}) - row {number} does not contain the \
                     same number of columns as header ({found} != {wanted})!"
                )));
            }
            if found > wanted {
                row.pop();
            } else {
                row.resize(wanted, String::new());
            }
            rows.insert(key, row);
            number += 1;
        }

        let mut fields = Vec::new();
        for column in &names {
            put(&mut fields, column, String::new());
        }
        Ok(KeyedTable {
            source: Source::new(name, &properties["version"], fields, overrides),
            names,
            of_transcripts,
            rows,
        })
    }

    /// `createFuncotationsOnVariant`, for the genes or transcripts of the GENCODE `funcotations`.
    pub fn funcotations(
        &self,
        alternates: &[Allele],
        funcotations: &[Funcotation],
    ) -> Result<Vec<Funcotation>, EngineError> {
        let mut out = Vec::new();
        for funcotation in funcotations {
            let Funcotation::Gencode(gencode) = funcotation else {
                continue;
            };
            let transcript = || gencode.annotation_transcript.as_deref();
            let key = if self.of_transcripts {
                transcript().map(transcript_id_without_version_number)
            } else {
                gencode.hugo_symbol.clone()
            };
            let mut fields = self.source.fields.clone();
            if let Some(row) = key.and_then(|key| self.rows.get(&key)) {
                // A row of two columns too many has lost one of them.
                if row.len() != self.names.len() {
                    return Err(EngineError {
                        class: "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                        message: "Bad input: Field names and Field values are of different \
                                  lengths!  This must not be!"
                            .to_string(),
                    });
                }
                for (column, value) in self.names.iter().zip(row) {
                    put(&mut fields, column, value.clone());
                }
            }
            let name = &self.source.name;
            out.extend((alternates.iter()).map(|alternate| table(&fields, alternate, name)));
        }
        Ok(out)
    }
}

/// `String.split(regex)`: the pieces between the matches, less the empty ones at the end, and the
/// whole text without a match.
fn split_at_matches(text: &str, delimiter: &Regex) -> Vec<String> {
    let (mut pieces, mut from) = (Vec::new(), 0);
    // A match of nothing parts nothing before the first character.
    for found in delimiter.find_iter(text).filter(|found| found.end() > 0) {
        pieces.push(text[from..found.start()].to_string());
        from = found.end();
    }
    if from == 0 {
        return vec![text.to_string()];
    }
    pieces.push(text[from..].to_string());
    while pieces.last().is_some_and(String::is_empty) {
        pieces.pop();
    }
    pieces
}

/// `LocatableXsvFuncotationFactory`: a table with a row of values a stretch of the genome.
pub struct LocatedTable {
    pub source: Source,
    /// Each contig's rows, in the file's order, which is by start or it could not be indexed.
    rows: HashMap<String, Vec<LocatedRow>>,
    /// What the first malformed row is refused with.
    // shortcut: at the first query, where GATK refuses it once a query reads its block; no index is
    // made over such a row, and GATK asks for one.
    refused: Option<EngineError>,
}

struct LocatedRow {
    start: i32,
    /// The furthest end of its contig's rows up to this one.
    reach: i32,
    values: Vec<String>,
}

impl LocatedTable {
    /// The table in `text`, the file that a checked config of these `properties` names. `None` for a
    /// header the codec does not take.
    // shortcut: a delimiter is a regular expression, and one that only Java compiles is not taken.
    pub fn new(
        properties: &BTreeMap<String, String>,
        text: &str,
        overrides: &[(String, String)],
    ) -> Option<LocatedTable> {
        let given = &properties["name"];
        let name = given.trim_matches(BLANK);
        let prefix = match name {
            "" => String::new(),
            name => format!("{name}_"),
        };
        let delimiter = match &*properties["xsv_delimiter"] {
            "\\t" => "\t",
            other => other,
        };
        let delimiter = Regex::new(delimiter).ok()?;
        let comment = if text.starts_with("@HD\tVN:") {
            '@'
        } else {
            '#'
        };
        let lines = java_lines(text).into_iter().zip(1..);
        let mut lines = lines.filter(|(line, _)| !line.starts_with(comment));
        let header: Vec<String> = (split_at_matches(lines.next()?.0, &delimiter).iter())
            .map(|column| format!("{prefix}{column}"))
            .collect();
        if (1..header.len()).any(|at| header[..at].contains(&header[at])) {
            return None;
        }
        // A column's index, or its name where that is a number with a sign.
        let column = |key: &str| {
            let value = &properties[key];
            if value.bytes().all(|digit| digit.is_ascii_digit()) {
                return value.parse().ok().filter(|at| *at < header.len());
            }
            let name = format!("{prefix}{value}");
            header.iter().position(|column| *column == name)
        };
        let contig = column("contig_column")?;
        let (start, end) = (column("start_column")?, column("end_column")?);
        if contig == start || contig == end {
            return None;
        }

        let is_value = |at: &usize| ![contig, start, end].contains(at);
        let read = |line: &str, number: i32| {
            let mut row = split_at_matches(line, &delimiter);
            if row.is_empty() {
                return Err(EngineError {
                    class: "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                    message: format!(
                        "Bad input: XSV file has a line with no delimiter at line number: {number}"
                    ),
                });
            }
            row.resize(header.len(), String::new());
            let position = |at: usize| {
                row[at].parse::<i32>().map_err(|_| {
                    malformed(format!(
                        "Could not convert value (For input string: \"{}\") from input file into a \
                         number for Data Source: {name}",
                        row[at]
                    ))
                })
            };
            let (from, to) = (position(start)?, position(end)?);
            // The factory's name keeps its blanks, and the rows of another name are not its own.
            let values = (0..row.len())
                .filter(is_value)
                .map(|at| match given == name {
                    true => row[at].clone(),
                    false => String::new(),
                });
            Ok((row[contig].clone(), from, to, values.collect::<Vec<_>>()))
        };
        let mut rows: HashMap<String, Vec<LocatedRow>> = HashMap::new();
        let mut refused = None;
        for (line, number) in lines {
            match read(line, number) {
                Ok((contig, start, end, values)) => {
                    let rows = rows.entry(contig).or_default();
                    let reach = rows
                        .last()
                        .map_or(end, |last: &LocatedRow| last.reach.max(end));
                    rows.push(LocatedRow {
                        start,
                        reach,
                        values,
                    });
                }
                Err(error) => {
                    refused = Some(error);
                    break;
                }
            }
        }
        let fields = (0..header.len()).filter(is_value);
        let fields = fields.map(|at| (header[at].clone(), String::new()));
        Some(LocatedTable {
            source: Source::new(given, &properties["version"], fields.collect(), overrides),
            rows,
            refused,
        })
    }

    /// `createFuncotationsOnVariant`, over the first row its query returns.
    pub fn funcotations(
        &self,
        contig: &str,
        start: i32,
        end: i32,
        alternates: &[Allele],
    ) -> Result<Vec<Funcotation>, EngineError> {
        if let Some(error) = &self.refused {
            return Err(error.clone());
        }
        // The first row that ends late enough, unless it begins too late.
        let first = self.rows.get(contig).and_then(|rows| {
            let at = rows.partition_point(|row| row.reach < start);
            rows.get(at).filter(|row| row.start <= end)
        });
        let Some(row) = first else {
            return Ok(Vec::new());
        };
        let names = self.source.fields.iter().map(|(name, _)| name.clone());
        let fields: Vec<(String, String)> = names.zip(row.values.iter().cloned()).collect();
        Ok((alternates.iter())
            .map(|alternate| table(&fields, alternate, &self.source.name))
            .collect())
    }
}

/// `GENOME_POSITION_REGEX`, matched whole.
static GENOME_POSITION: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^([0-9]+):([0-9]+)-([0-9]+)$").expect("a pattern"));

/// `PROTEIN_POSITION_REGEX`, matched whole.
static PROTEIN_POSITION: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^[pP]\.\(?[A-Z]([0-9]+)\)?[A-Z]?_?(?:[A-Z]?([0-9]+)?.*)?$").expect("a pattern")
});

/// `CosmicFuncotationFactory`: how often COSMIC has each protein change at a variant.
pub struct Cosmic {
    pub source: Source,
    path: PathBuf,
    /// The database, from the first query on.
    table: Option<sqlite_rows::Table>,
    /// The gene last asked for, with its mutations.
    last: Option<(String, Vec<Mutation>)>,
}

/// A row of COSMIC's: the protein change, and where it is on the genome and in the protein.
struct Mutation {
    change: String,
    genome: Option<(String, i32, i32)>,
    protein: Option<(i32, i32)>,
}

fn overlap(a: (i32, i32), b: (i32, i32)) -> bool {
    a.0 <= b.1 && b.0 <= a.1
}

/// `parseProteinString`: none for what does not say where it is, or says nowhere.
fn protein_position(change: &str) -> Option<(i32, i32)> {
    let found = PROTEIN_POSITION.captures(change)?;
    let start = found[1].parse().ok()?;
    let end = match found.get(2) {
        Some(end) => end.as_str().parse().ok()?,
        None => start,
    };
    (start > 0 && start <= end).then_some((start, end))
}

impl Cosmic {
    pub fn new(version: &str, path: &Path, overrides: &[(String, String)]) -> Cosmic {
        let field = ("Cosmic_overlapping_mutations".to_string(), String::new());
        Cosmic {
            source: Source::new("Cosmic", version, vec![field], overrides),
            path: path.to_path_buf(),
            table: None,
            last: None,
        }
    }

    /// `createFuncotationsOnVariant`: the changes of the genes of the GENCODE `funcotations` that are
    /// at the variant on the genome, or at what it changes in the protein.
    pub fn funcotations(
        &mut self,
        variant: &Variant,
        funcotations: &[Funcotation],
    ) -> Result<Vec<Funcotation>, EngineError> {
        let mut counts: Vec<(String, i32)> = Vec::new();
        for funcotation in funcotations {
            let Funcotation::Gencode(gencode) = funcotation else {
                continue;
            };
            let protein = gencode.protein_change.as_deref().and_then(protein_position);
            let here = (variant.start, variant.end);
            for mutation in self.mutations(gencode.hugo_symbol.as_deref().unwrap_or("null"))? {
                let on_genome = mutation
                    .genome
                    .as_ref()
                    .is_some_and(|(contig, start, end)| {
                        *contig == variant.contig && overlap(here, (*start, *end))
                    });
                let in_protein =
                    (protein.zip(mutation.protein)).is_some_and(|(a, b)| overlap(a, b));
                if !(on_genome || in_protein) || mutation.change.is_empty() {
                    continue;
                }
                match counts.iter_mut().find(|(seen, _)| *seen == mutation.change) {
                    Some((_, count)) => *count += 1,
                    None => counts.push((mutation.change.clone(), 1)),
                }
            }
        }
        let counts: Vec<String> = (counts.iter())
            .map(|(change, count)| format!("{change}({count})"))
            .collect();
        let fields = [(self.source.fields[0].0.clone(), counts.join("|"))];
        Ok((variant.alternates.iter())
            .map(|alternate| table(&fields, alternate, "Cosmic"))
            .collect())
    }

    /// The mutations of a gene, in the database's order.
    fn mutations(&mut self, gene: &str) -> Result<&[Mutation], EngineError> {
        if self.last.as_ref().is_none_or(|(last, _)| last != gene) {
            self.last = Some((gene.to_string(), self.queried(gene)?));
        }
        Ok(&self.last.as_ref().expect("just set").1)
    }

    fn queried(&mut self, gene: &str) -> Result<Vec<Mutation>, EngineError> {
        const POSITION: &str = "Mutation genome position";
        let refused = |message: String| EngineError {
            class: "org.broadinstitute.hellbender.exceptions.GATKException",
            message,
        };
        let unread = |_| refused(format!("Unable to query the database for geneName: {gene}"));
        if self.table.is_none() {
            let opened = sqlite_rows::Table::open(&self.path, "Cosmic", "Gene name");
            self.table = Some(opened.map_err(unread)?);
        }
        let table = self.table.as_mut().expect("just opened");
        let (change, position) = (table.column("Mutation AA"), table.column(POSITION));
        let mut mutations = Vec::new();
        for record in table.records(gene).map_err(unread)? {
            // `ResultSet.getString`.
            let text = |column: usize| {
                Ok(match sqlite_rows::value(&record, column).map_err(unread)? {
                    Column::Text(text) => Some(text),
                    Column::Integer(number) => Some(number.to_string()),
                    Column::Null => None,
                })
            };
            let position = position.ok_or_else(|| {
                refused(format!(
                    "Cannot get Genome Position from column: {POSITION}"
                ))
            })?;
            let position = text(position)?.ok_or_else(|| EngineError {
                class: "java.lang.NullPointerException",
                message:
                    "Cannot invoke \"java.lang.CharSequence.length()\" because \"this.text\" is \
                          null"
                        .to_string(),
            })?;
            let mut genome = None;
            if let Some(found) = GENOME_POSITION.captures(&position) {
                let number = |text: &str| {
                    text.parse::<i32>().map_err(|_| EngineError {
                        class: "java.lang.NumberFormatException",
                        message: format!("For input string: \"{text}\""),
                    })
                };
                let (start, end) = (number(&found[2])?, number(&found[3])?);
                if start > 0 && start <= end {
                    genome = Some((format!("chr{}", &found[1]), start, end));
                }
            }
            let change = change.ok_or_else(|| {
                refused(format!("Cannot get protein change from column: {POSITION}"))
            })?;
            let change = text(change)?.unwrap_or_default();
            mutations.push(Mutation {
                genome,
                protein: protein_position(&change),
                change,
            });
        }
        Ok(mutations)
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
    fn a_keyed_table_has_a_row_a_gene() {
        let config = |delimiter: &str, key: &str, permissive: &str| {
            let pairs = [
                ("name", "X"),
                ("version", "1"),
                ("xsv_delimiter", delimiter),
                ("xsv_key_column", "1"),
                ("xsv_key", key),
                ("xsv_permissive_cols", permissive),
            ];
            BTreeMap::from(pairs.map(|(key, value)| (key.to_string(), value.to_string())))
        };
        let read = |properties: &BTreeMap<String, String>, text: &str| {
            KeyedTable::new(properties, "file:///t", text, &[]).map_err(|error| error.message)
        };
        let gene = |hugo: &str, transcript: &str| {
            let mut gene = crate::funcotator_engine::GencodeFuncotation::empty();
            gene.hugo_symbol = Some(hugo.to_string());
            gene.annotation_transcript = Some(transcript.to_string());
            Funcotation::Gencode(Box::new(gene))
        };
        let alternates = [Allele("T".to_string())];
        let values = |table: &KeyedTable, gene: Funcotation| -> Result<String, String> {
            let found = table.funcotations(&alternates, &[gene]);
            let found = found.map_err(|error| error.message)?;
            let names = found[0].field_names();
            let values: Vec<String> = (names.iter())
                .map(|name| format!("{name}={}", found[0].field(name).unwrap()))
                .collect();
            Ok(values.join(" "))
        };

        // The last row of a gene wins, short rows are filled, and one column too many goes.
        let text = " A b \tgene\tC\n1\tG1\t2\n3\tG1\n4\tG2\t5\t6\n7\tG3\t8\t9\t10\n\n";
        let table = read(&config("\t", "GENE_NAME", " true"), text);
        assert_eq!(
            table.err().unwrap(),
            "Unknown file is malformed: Data Source is badly formatted (file:///t) - row 3 does not \
             contain the same number of columns as header (1 != 2)!"
        );
        let table = read(&config("\t", "GENE_NAME", "TRUE"), text).unwrap();
        assert_eq!(values(&table, gene("G1", "")).unwrap(), "X_A_b=3 X_C=");
        assert_eq!(values(&table, gene("G2", "")).unwrap(), "X_A_b=4 X_C=5");
        assert_eq!(values(&table, gene("G4", "")).unwrap(), "X_A_b= X_C=");
        assert_eq!(
            values(&table, gene("G3", "")).unwrap_err(),
            "Bad input: Field names and Field values are of different lengths!  This must not be!"
        );

        // A transcript is known without its version on either side.
        let text = "a,id\n1,ENST1.4\n";
        let table = read(&config(",", "TRANSCRIPT_ID", "false"), text).unwrap();
        assert_eq!(values(&table, gene("", "ENST1.7")).unwrap(), "X_a=1");

        let refused = |text: &str| {
            read(&config(",", "GENE_NAME", "false"), text)
                .err()
                .unwrap()
        };
        assert_eq!(
            refused("a\tid\n"),
            "Unknown file is malformed: Data Source is badly formatted (file:///t) - contains too \
             few columns (1)!  Is the delimiter specified incorrectly?"
        );
        assert_eq!(
            refused("a,id\n1,G\n\n2,H\n"),
            "Unknown file is malformed: File contains an empty line (3).  All lines must have data."
        );
        assert_eq!(refused("a,id\n1\n"), "Index 1 out of bounds for length 1");
    }

    #[test]
    fn a_located_table_answers_with_its_first_row() {
        let config = |name: &str, delimiter: &str| {
            let pairs = [
                ("name", name),
                ("version", "1"),
                ("xsv_delimiter", delimiter),
                ("contig_column", "1"),
                ("start_column", "2"),
                ("end_column", "2"),
            ];
            BTreeMap::from(pairs.map(|(key, value)| (key.to_string(), value.to_string())))
        };
        let overrides = [("X_b".to_string(), "mine".to_string())];
        let alternates = [Allele("T".to_string())];
        let at = |table: &LocatedTable, contig: &str, start: i32, end: i32| {
            let found = table.funcotations(contig, start, end, &alternates);
            let found = table
                .source
                .finish(found.map_err(|e| e.message)?, &alternates);
            let names = found[0].field_names();
            let values = names.iter().map(|name| (found[0].field(name)).unwrap());
            Ok::<_, String>((names.join(" "), values.collect::<Vec<_>>().join(" ")))
        };
        let text =
            "# made by hand\na\tCHR\tpos\tb\n1\t7\t10\tx\n2\t7\t10\n#3\t7\t11\n4\t7\t30\ty\tz\n";
        let table = LocatedTable::new(&config("X", "\\t"), text, &[]).unwrap();
        assert_eq!(
            at(&table, "7", 5, 10).unwrap(),
            ("X_a X_b".into(), "1 x".into())
        );
        assert_eq!(at(&table, "7", 11, 40).unwrap().1, "4 y");
        assert_eq!(at(&table, "7", 11, 29).unwrap().1, " ");
        assert_eq!(at(&table, "chr7", 10, 10).unwrap().1, " ");
        // An override needs a row.
        let table = LocatedTable::new(&config("X", "\t"), text, &overrides).unwrap();
        assert_eq!(at(&table, "7", 10, 10).unwrap().1, "1 mine");
        assert_eq!(at(&table, "7", 11, 29).unwrap().1, " ");
        // The rows of a name with a blank behind it are of another one.
        let table = LocatedTable::new(&config("X ", "\t"), text, &[]).unwrap();
        assert_eq!(
            at(&table, "7", 10, 10).unwrap(),
            ("X_a X_b".into(), " ".into())
        );

        // The delimiter is a regular expression, and `|` one that parts every character.
        let table = LocatedTable::new(&config("X", "|"), "aCpb\n1789\n", &[]).unwrap();
        assert_eq!(
            at(&table, "7", 8, 8).unwrap(),
            ("X_a X_b".into(), "1 9".into())
        );

        assert!(LocatedTable::new(&config("X", ","), text, &[]).is_none());
        let table = LocatedTable::new(&config("X", "\t"), "a\tc\tp\n1\t2\n", &[]).unwrap();
        assert_eq!(
            at(&table, "9", 1, 1).unwrap_err(),
            "Unknown file is malformed: Could not convert value (For input string: \"\") from \
             input file into a number for Data Source: X"
        );
        let table = LocatedTable::new(&config("X", "\t"), "a\tc\tp\n\t\t\n", &[]).unwrap();
        assert_eq!(
            at(&table, "9", 1, 1).unwrap_err(),
            "Bad input: XSV file has a line with no delimiter at line number: 2"
        );
    }

    #[test]
    fn cosmic_counts_the_changes_at_a_variant() {
        let path = crate::sqlite_rows::tests::cosmic("source");
        let mut cosmic = Cosmic::new("83", &path, &[]);
        let mut found = |gene: &str, change: Option<&str>, contig: &str, start: i32| {
            let mut gencode = crate::funcotator_engine::GencodeFuncotation::empty();
            gencode.hugo_symbol = Some(gene.to_string());
            gencode.protein_change = change.map(str::to_string);
            let variant = Variant {
                contig: contig.to_string(),
                start,
                end: start,
                reference: Allele("A".to_string()),
                alternates: vec![Allele("T".to_string())],
            };
            let gencode = [Funcotation::Gencode(Box::new(gencode))];
            let found = cosmic.funcotations(&variant, &gencode);
            found.map(|found| found[0].field("Cosmic_overlapping_mutations").unwrap())
        };
        // By the genome alone, by the protein alone, and by either; the row without a change and the
        // one whose positions run backwards count for nothing on the genome.
        let at = |place| found("BRAF", None, "chr7", place).unwrap();
        assert_eq!(
            [140453136, 6, 9].map(at),
            ["p.V600_K601>E(1)", "p.V600E(1)", ""]
        );
        assert_eq!(found("BRAF", None, "7", 6).unwrap(), "");
        assert_eq!(
            found("BRAF", Some("p.K601N"), "chr1", 1).unwrap(),
            "p.V600_K601>E(1)"
        );
        assert_eq!(
            found("BRAF", Some("p.V600K"), "chr7", 5).unwrap(),
            "p.V600_K601>E(1)|p.(V600E)(1)|p.V600E(2)"
        );
        assert_eq!(
            found("KRAS", Some("p.G12D"), "chr12", 1).unwrap(),
            "p.G12V(20)"
        );
        assert_eq!(found("Unknown", None, "chr7", 5).unwrap(), "");
        // A row without a position is one GATK trips over.
        assert!(found("NULL", None, "chr7", 5).is_err());
        std::fs::remove_file(&path).unwrap();

        let mut cosmic = Cosmic::new("83", &path, &[]);
        assert_eq!(
            cosmic.mutations("TP53").err().unwrap().message,
            "Unable to query the database for geneName: TP53"
        );
        assert_eq!(protein_position("p.(E746_A750del)"), Some((746, 750)));
        assert_eq!(protein_position("p.?"), None);
        assert_eq!(protein_position("p.A9_A3dup"), None);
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
