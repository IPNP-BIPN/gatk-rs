//! The files `GenomicsDBImport` writes into a workspace, as `org.genomicsdb` 1.5 writes them.
//!
//! The reference hands every record to a native library as a VCF stream: htsjdk's `VCFEncoder`,
//! with QUAL at two decimals and the sample column as the raw text it read,
//! writes the `VariantContext`, a fork of htslib parses it, `VCF2Binary` turns it into a cell,
//! `LoaderArrayWriter` puts the cells in column-major order and TileDB writes them as compressed
//! tiles. Nothing in those files depends on the run but the names of the fragments and of the
//! metadata files, which hold a random UUID, a thread id and the wall clock. Two runs of the
//! reference differ in those names and in the `Date` of the command line in `vcfheader.vcf`, and
//! in no other byte.
//!
//! Each conversion below is therefore the composition of those stages, and each is named after
//! the stage it stands for. What the stream cannot carry, or what makes the native code throw, is
//! returned as a reason rather than guessed at, and the runner refuses with it.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType};
use htsjdk_vcf::variant::{Value, VariantContext};

use crate::variant_recalibrator_model::java_parse_double;

/// What the reference does that this port does not carry, in a sentence.
pub type Reason = String;

/// `TILEDB_EMPTY_INT32`, the cell value of a fixed-length field the record does not have.
const NULL_INT32: i32 = i32::MAX;
/// `TILEDB_EMPTY_FLOAT32`.
const NULL_FLOAT32: u32 = 0x7f7f_ffff;
/// `TILEDB_EMPTY_CHAR`.
const NULL_CHAR: u8 = 0x7f;
/// `bcf_int32_missing`, what a `.` inside a vector decodes to.
const BCF_INT32_MISSING: i32 = i32::MIN;
const BCF_INT32_VECTOR_END: i32 = i32::MIN + 1;
/// `bcf_float_missing`.
const BCF_FLOAT_MISSING: u32 = 0x7f80_0001;
const BCF_FLOAT_VECTOR_END: u32 = 0x7f80_0002;

/// What the reference says of a record its native loader fails on, which is all it says: the
/// importer's own message is on stderr. The reason of a cell that is refused for that.
pub const NATIVE_FAILURE: &str = "Exception during chromosome interval import.";
/// `TILEDB_VAR_NUM`, the cell value count of a variable-length attribute.
const VAR_NUM: i32 = i32::MAX;
/// `GenomicsDBImportConfig`'s default, which `GenomicsDBImport` does not change.
const CELLS_PER_TILE: usize = 1000;

// ---------------------------------------------------------------------------------------------
// vidmap.json and callset.json
// ---------------------------------------------------------------------------------------------

/// `GenomicsDBVidMapProto.GenomicsDBFieldInfo`, holding only what a reference run can set.
#[derive(Debug, Clone, PartialEq)]
pub struct Field {
    pub name: String,
    pub types: Vec<String>,
    pub classes: Vec<String>,
    pub lengths: Vec<String>,
    pub delimiters: Vec<String>,
    pub combine: Option<String>,
    pub disable_remap: bool,
}

/// `GenomicsDBVidMapProto.Chromosome`.
#[derive(Debug, Clone, PartialEq)]
pub struct Contig {
    pub name: String,
    pub length: i64,
    pub offset: i64,
}

/// `GenomicsDBVidMapProto.VidMappingPB`.
#[derive(Debug, Clone, PartialEq)]
pub struct VidMap {
    pub fields: Vec<Field>,
    pub contigs: Vec<Contig>,
}

const HISTOGRAM_FIELDS: [&str; 3] = [
    "AS_RAW_BaseQRankSum",
    "AS_RAW_MQRankSum",
    "AS_RAW_ReadPosRankSum",
];
const TWO_DIM_FLOAT_FIELDS: [&str; 1] = ["AS_RAW_MQ"];
const TWO_DIM_INT_FIELDS: [&str; 3] = ["AS_SB_TABLE", "AS_QUALapprox", "AS_VarDP"];

/// A `##FILTER` line in either of the two shapes it has: built in code, or read from a file.
fn filter_id(line: &HeaderLine) -> Option<&str> {
    match line {
        HeaderLine::Filter { id, .. } => Some(id),
        HeaderLine::Structured { key, fields } if key == "FILTER" => fields
            .iter()
            .find(|(field, _)| field == "ID")
            .map(|(_, value)| value.as_str()),
        _ => None,
    }
}

fn line_type_name(line_type: LineType) -> &'static str {
    match line_type {
        LineType::Integer => "Integer",
        LineType::Float => "Float",
        LineType::String => "String",
        LineType::Character => "Character",
        LineType::Flag => "Flag",
    }
}

/// `VidMapExtensions.getVcfHeaderLength`.
fn header_length(number: &Cardinality, line_type: LineType) -> String {
    match number {
        Cardinality::Unbounded => "VAR".to_string(),
        Cardinality::A => "A".to_string(),
        Cardinality::R => "R".to_string(),
        Cardinality::G => "G".to_string(),
        // Weird Flag fields - Number=0 in the VCF header.
        Cardinality::Fixed(0) if line_type == LineType::Flag => "1".to_string(),
        Cardinality::Fixed(count) => count.to_string(),
    }
}

/// `VidMapExtensions.generateVidMapFromMergedHeader`, then
/// `GATKGenomicsDBUtils.updateImportProtobufVidMapping`, which is what the file ends up holding.
pub fn vid_map(lines: &[HeaderLine]) -> Result<VidMap, Reason> {
    let mut fields = vec![Field {
        name: "ID".to_string(),
        types: vec!["char".to_string()],
        classes: Vec::new(),
        lengths: vec!["var".to_string()],
        delimiters: Vec::new(),
        combine: None,
        disable_remap: false,
    }];
    // `checkForDuplicateVcfFieldNames`: per name, per class, the type, the length and the entry.
    let mut seen: HashMap<String, Vec<(String, String, String, usize)>> = HashMap::new();
    let mut contigs = Vec::new();
    let mut offset = 0i64;

    for line in lines {
        match line {
            HeaderLine::Compound {
                key,
                id,
                number,
                line_type,
                ..
            } if key == "FORMAT" => {
                if *line_type == LineType::Character {
                    return Err(format!(
                        "FORMAT field {id} has type Character, which GenomicsDB's vid map does \
                         not name."
                    ));
                }
                let is_gt = id == "GT";
                let genomicsdb_type = if is_gt {
                    "int".to_string()
                } else {
                    line_type_name(*line_type).to_string()
                };
                let length = if is_gt {
                    "PP".to_string()
                } else if *line_type == LineType::String {
                    "var".to_string()
                } else {
                    header_length(number, *line_type)
                };
                if !duplicate_check(
                    id,
                    "FORMAT",
                    &genomicsdb_type,
                    &length,
                    &mut fields,
                    &mut seen,
                )? {
                    fields.push(Field {
                        name: id.clone(),
                        types: vec![genomicsdb_type],
                        classes: vec!["FORMAT".to_string()],
                        lengths: vec![length],
                        delimiters: Vec::new(),
                        combine: None,
                        disable_remap: false,
                    });
                }
            }
            HeaderLine::Compound {
                key,
                id,
                number,
                line_type,
                ..
            } if key == "INFO" => {
                if *line_type == LineType::Character {
                    return Err(format!(
                        "INFO field {id} has type Character, which GenomicsDB's vid map does not \
                         name."
                    ));
                }
                let length = if *line_type == LineType::String {
                    "var".to_string()
                } else {
                    header_length(number, *line_type)
                };
                let type_name = line_type_name(*line_type);
                if duplicate_check(id, "INFO", type_name, &length, &mut fields, &mut seen)? {
                    continue;
                }
                let name = id.as_str();
                let mut field = Field {
                    name: name.to_string(),
                    types: Vec::new(),
                    classes: vec!["INFO".to_string()],
                    lengths: Vec::new(),
                    delimiters: Vec::new(),
                    combine: None,
                    disable_remap: false,
                };
                if HISTOGRAM_FIELDS.contains(&name) {
                    set_allele_specific(&mut field, &["float", "int"], "histogram_sum");
                } else if TWO_DIM_FLOAT_FIELDS.contains(&name) {
                    set_allele_specific(&mut field, &["float"], "element_wise_sum");
                } else if TWO_DIM_INT_FIELDS.contains(&name) {
                    set_allele_specific(&mut field, &["int"], "element_wise_sum");
                } else {
                    field.types.push(type_name.to_string());
                    field.lengths.push(length);
                }
                fields.push(field);
            }
            line if filter_id(line).is_some() => {
                let id = filter_id(line).expect("just tested");
                if !duplicate_check(id, "FILTER", "Integer", "1", &mut fields, &mut seen)? {
                    fields.push(Field {
                        name: id.to_string(),
                        types: vec!["Integer".to_string()],
                        classes: vec!["FILTER".to_string()],
                        lengths: vec!["1".to_string()],
                        delimiters: Vec::new(),
                        combine: None,
                        disable_remap: false,
                    });
                }
            }
            HeaderLine::Contig { fields: pairs, .. } => {
                let name = pairs
                    .iter()
                    .find(|(key, _)| key == "ID")
                    .map(|(_, value)| value.clone())
                    .unwrap_or_default();
                let length = pairs
                    .iter()
                    .find(|(key, _)| key == "length")
                    .and_then(|(_, value)| value.parse::<i64>().ok())
                    .ok_or_else(|| {
                        format!(
                            "##contig line {name} has no length, which GenomicsDB would lay out \
                             from a length this port has not measured."
                        )
                    })?;
                contigs.push(Contig {
                    name,
                    length,
                    offset,
                });
                offset += length;
            }
            _ => {}
        }
    }

    let mut vid = VidMap { fields, contigs };
    vid.update();
    Ok(vid)
}

fn set_allele_specific(field: &mut Field, types: &[&str], operation: &str) {
    field.lengths = vec!["R".to_string(), "var".to_string()];
    field.delimiters = vec!["|".to_string(), ",".to_string()];
    field.types = types.iter().map(|name| name.to_string()).collect();
    field.combine = Some(operation.to_string());
}

/// `checkForDuplicateVcfFieldNames`. True when no new entry is to be made.
fn duplicate_check(
    name: &str,
    class: &str,
    genomicsdb_type: &str,
    length: &str,
    fields: &mut [Field],
    seen: &mut HashMap<String, Vec<(String, String, String, usize)>>,
) -> Result<bool, Reason> {
    let lines = seen.entry(name.to_string()).or_default();
    if lines.iter().any(|(seen_class, ..)| seen_class == class) {
        return Ok(true);
    }
    if let Some((_, other_type, other_length, entry)) = lines.first().cloned() {
        if other_type == genomicsdb_type && other_length == length {
            fields[entry].classes.push(class.to_string());
            lines.push((
                class.to_string(),
                genomicsdb_type.to_string(),
                length.to_string(),
                entry,
            ));
            return Ok(true);
        }
        return Err(format!(
            "header lines of different classes share the name {name} with different types or \
             lengths, which GenomicsDB renames with a vcf_name this port does not carry."
        ));
    }
    lines.push((
        class.to_string(),
        genomicsdb_type.to_string(),
        length.to_string(),
        fields.len(),
    ));
    Ok(false)
}

/// Gson's `toJson` of a string, with the HTML-safe escapes on as `JsonFormat` leaves them.
fn json_string(text: &str) -> String {
    let mut out = String::with_capacity(text.len() + 2);
    out.push('"');
    for character in text.chars() {
        match character {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\t' => out.push_str("\\t"),
            '\u{8}' => out.push_str("\\b"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\u{c}' => out.push_str("\\f"),
            '<' | '>' | '&' | '=' | '\'' | '\u{2028}' | '\u{2029}' => {
                out.push_str(&format!("\\u{:04x}", character as u32))
            }
            control if (control as u32) < 0x20 => {
                out.push_str(&format!("\\u{:04x}", control as u32))
            }
            other => out.push(other),
        }
    }
    out.push('"');
    out
}

fn json_string_list(items: &[String]) -> String {
    let rendered: Vec<String> = items.iter().map(|item| json_string(item)).collect();
    format!("[{}]", rendered.join(", "))
}

impl VidMap {
    /// `GATKGenomicsDBUtils.updateImportProtobufVidMapping`.
    fn update(&mut self) {
        let fields = &mut self.fields;
        let combine = |fields: &mut Vec<Field>, name: &str, operation: &str| {
            if let Some(field) = fields.iter_mut().find(|field| field.name == name) {
                field.combine = Some(operation.to_string());
            }
        };
        combine(fields, "RAW_MQandDP", "element_wise_sum");
        if let Some(field) = fields.iter_mut().find(|field| field.name == "AS_RAW_MQ") {
            set_allele_specific(field, &["float"], "element_wise_sum");
        }
        combine(fields, "MQ_DP", "sum");
        combine(fields, "QUALapprox", "sum");
        combine(fields, "VarDP", "sum");
        combine(fields, "RAW_GT_COUNT", "element_wise_sum");
        if let Some(field) = fields
            .iter_mut()
            .find(|field| field.name == "AS_QUALapprox")
        {
            set_allele_specific(field, &["int"], "element_wise_sum");
        }
        for name in ["AS_RAW_MQ", "AS_SB_TABLE"] {
            if let Some(field) = fields.iter_mut().find(|field| field.name == name) {
                field.disable_remap = true;
            }
        }
        combine(fields, "TREE_SCORE", "sum");
        combine(fields, "HAPCOMP", "element_wise_sum");
        combine(fields, "HAPDOM", "element_wise_sum");
        combine(fields, "ASSEMBLED_HAPS", "sum");
        combine(fields, "FILTERED_HAPS", "sum");
    }

    /// `JsonFormat.parser().merge` of a `vidmap.json`, then `updateImportProtobufVidMapping`. What
    /// the reference's own files do not hold is an error, whatever protobuf would make of it.
    pub fn from_json(text: &str) -> Result<VidMap, Reason> {
        use serde_json::{Map, Value as Json};
        fn members<'j>(json: &'j Json, known: &[&str]) -> Result<&'j Map<String, Json>, Reason> {
            let map = json.as_object().ok_or("an entry is not an object")?;
            match map.keys().find(|key| !known.contains(&key.as_str())) {
                Some(key) => Err(format!("it has a member {key}")),
                None => Ok(map),
            }
        }
        /// A string, or a number where the reference writes one as a string.
        fn text_of(json: &Json) -> Result<String, Reason> {
            match json {
                Json::String(text) => Ok(text.clone()),
                Json::Number(number) => Ok(number.to_string()),
                other => Err(format!("{other} is where a string should be")),
            }
        }
        let texts = |map: &Map<String, Json>, key: &str| -> Result<Vec<String>, Reason> {
            let items = map.get(key).map(|items| items.as_array().ok_or(key));
            let items = items.transpose()?.into_iter().flatten();
            items.map(text_of).collect()
        };
        let named = |map: &Map<String, Json>| text_of(map.get("name").ok_or("it has no name")?);
        let json: Json = serde_json::from_str(text).map_err(|error| error.to_string())?;
        let top = members(&json, &["fields", "contigs"])?;
        let list = |key: &str| top.get(key).and_then(Json::as_array).into_iter().flatten();

        let mut fields = Vec::new();
        for entry in list("fields") {
            let known = [
                "name",
                "type",
                "vcf_field_class",
                "length",
                "vcf_delimiter",
                "VCF_field_combine_operation",
                "disable_remap_missing_with_non_ref",
            ];
            let field = members(entry, &known)?;
            let lengths = field.get("length").and_then(Json::as_array);
            let lengths = lengths.into_iter().flatten().map(|length| {
                let length = members(length, &["variable_length_descriptor"])?;
                text_of(length.values().next().ok_or("a length is empty")?)
            });
            let disabled = field.get("disable_remap_missing_with_non_ref");
            fields.push(Field {
                name: named(field)?,
                types: texts(field, "type")?,
                classes: texts(field, "vcf_field_class")?,
                lengths: lengths.collect::<Result<_, _>>()?,
                delimiters: texts(field, "vcf_delimiter")?,
                combine: (field.get("VCF_field_combine_operation").map(text_of)).transpose()?,
                disable_remap: disabled.and_then(Json::as_bool).unwrap_or(false),
            });
        }
        let mut contigs = Vec::new();
        for entry in list("contigs") {
            let contig = members(entry, &["name", "length", "tiledb_column_offset"])?;
            // Protobuf leaves out a zero only for a field without presence, which these are not.
            let number = |key: &str| -> Result<i64, Reason> {
                let text = text_of(
                    contig
                        .get(key)
                        .ok_or_else(|| format!("a contig has no {key}"))?,
                )?;
                text.parse()
                    .map_err(|_| format!("a contig has the {key} {text}"))
            };
            contigs.push(Contig {
                name: named(contig)?,
                length: number("length")?,
                offset: number("tiledb_column_offset")?,
            });
        }
        let mut vid = VidMap { fields, contigs };
        vid.update();
        Ok(vid)
    }

    /// `regenerateVidUsingContigList`: the contigs kept, in their order, one after another.
    pub fn retain_contigs(&mut self, keep: impl Fn(&str) -> bool) {
        self.contigs.retain(|contig| keep(&contig.name));
        let mut offset = 0;
        for contig in &mut self.contigs {
            contig.offset = offset;
            offset += contig.length;
        }
    }

    /// `coalesceContigsIntoNumPartitions`: the first and last column of each array. An array is
    /// closed by the contig that brings it to its share of the columns, so there can be fewer
    /// arrays than asked for, or one more, empty, after the last contig.
    pub fn coalesce(&self, arrays: i64) -> Vec<(i64, i64)> {
        let columns = self
            .contigs
            .last()
            .map_or(0, |contig| contig.offset + contig.length);
        let share = (columns + 1) / arrays;
        let (mut begin, mut held, mut bounds) = (0, 0, Vec::new());
        for contig in &self.contigs {
            held += contig.length;
            if held >= share {
                let next = contig.offset + contig.length;
                bounds.push((begin, next - 1));
                (begin, held) = (next, 0);
            }
        }
        bounds.push((begin, columns));
        bounds
    }

    /// `JsonFormat.printer().print`, in the field order of the message's descriptor.
    pub fn to_json(&self) -> String {
        let mut entries = Vec::with_capacity(self.fields.len());
        for field in &self.fields {
            let mut members = vec![format!("    \"name\": {}", json_string(&field.name))];
            members.push(format!("    \"type\": {}", json_string_list(&field.types)));
            if !field.classes.is_empty() {
                members.push(format!(
                    "    \"vcf_field_class\": {}",
                    json_string_list(&field.classes)
                ));
            }
            let lengths: Vec<String> = field
                .lengths
                .iter()
                .map(|length| {
                    format!(
                        "{{\n      \"variable_length_descriptor\": {}\n    }}",
                        json_string(length)
                    )
                })
                .collect();
            members.push(format!("    \"length\": [{}]", lengths.join(", ")));
            if !field.delimiters.is_empty() {
                members.push(format!(
                    "    \"vcf_delimiter\": {}",
                    json_string_list(&field.delimiters)
                ));
            }
            if let Some(combine) = &field.combine {
                members.push(format!(
                    "    \"VCF_field_combine_operation\": {}",
                    json_string(combine)
                ));
            }
            if field.disable_remap {
                members.push("    \"disable_remap_missing_with_non_ref\": true".to_string());
            }
            entries.push(format!("{{\n{}\n  }}", members.join(",\n")));
        }
        let contigs: Vec<String> = self
            .contigs
            .iter()
            .map(|contig| {
                format!(
                    "{{\n    \"name\": {},\n    \"length\": \"{}\",\n    \
                     \"tiledb_column_offset\": \"{}\"\n  }}",
                    json_string(&contig.name),
                    contig.length,
                    contig.offset
                )
            })
            .collect();
        format!(
            "{{\n  \"fields\": [{}],\n  \"contigs\": [{}]\n}}",
            entries.join(", "),
            contigs.join(", ")
        )
    }
}

/// A row of a workspace: its sample's name and the stream it came from, which is the file itself
/// under `--bypass-feature-reader`.
pub struct Callset {
    pub sample: String,
    pub row: i64,
    pub stream: String,
}

/// `GenomicsDBCallsetsMapProto`.
pub fn callset_json(callsets: &[Callset]) -> String {
    let entry = |callset: &Callset| {
        format!(
            "{{\n    \"sample_name\": {},\n    \"row_idx\": \"{}\",\n    \
             \"idx_in_file\": \"0\",\n    \"stream_name\": {}\n  }}",
            json_string(&callset.sample),
            callset.row,
            json_string(&callset.stream)
        )
    };
    let entries: Vec<String> = callsets.iter().map(entry).collect();
    format!("{{\n  \"callsets\": [{}]\n}}", entries.join(", "))
}

/// The rows of a workspace's `callset.json`, in the file's order, which is the order a further import
/// writes them back in.
pub fn callsets_of(text: &str) -> Option<Vec<Callset>> {
    use serde_json::Value;
    let json: Value = serde_json::from_str(text).ok()?;
    let entries = json.as_object().filter(|top| top.len() == 1)?;
    let read = |entry: &Value| {
        let entry = entry.as_object().filter(|entry| entry.len() == 4)?;
        // A number where the reference writes one as a string is as good.
        let number = |key: &str| match entry.get(key)? {
            Value::String(text) => text.parse().ok(),
            number => number.as_i64(),
        };
        // The library reads every stream by its first sample.
        (number("idx_in_file")? == 0).then_some(())?;
        Some(Callset {
            sample: entry.get("sample_name")?.as_str()?.to_string(),
            row: number("row_idx")?,
            stream: entry.get("stream_name")?.as_str()?.to_string(),
        })
    };
    let callsets: Vec<_> = (entries.get("callsets")?.as_array()?.iter())
        .map(read)
        .collect::<Option<_>>()?;
    let mut rows: Vec<i64> = callsets.iter().map(|callset| callset.row).collect();
    rows.sort_unstable();
    rows.into_iter()
        .eq(0..callsets.len() as i64)
        .then_some(callsets)
}

/// `genomicsdb_column_bounds.json`, as RapidJSON's pretty writer leaves it.
pub fn column_bounds_json(begin: i64, end: i64) -> String {
    format!("{{\n    \"min_column\": {begin},\n    \"max_column\": {end}\n}}")
}

/// `genomicsdb_meta_<uuid>.json`.
pub fn row_bounds_json(lower: i64, upper: i64) -> String {
    format!("{{\n    \"lb_row_idx\": {lower},\n    \"max_valid_row_idx_in_array\": {upper}\n}}")
}

// ---------------------------------------------------------------------------------------------
// __array_schema.tdb
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq)]
enum CellType {
    Int32,
    Int64,
    Float32,
    Char,
}

impl CellType {
    fn code(self) -> u8 {
        match self {
            CellType::Int32 => 0,
            CellType::Int64 => 1,
            CellType::Float32 => 2,
            CellType::Char => 4,
        }
    }
}

#[derive(Debug, Clone)]
enum Source {
    End,
    Ref,
    Alt,
    Id,
    Qual,
    Filter,
    Info {
        vcf_name: String,
        /// The multi-D layout's delimiters are all `|` then `,`; the element types and which one
        /// this attribute is.
        multi_d: Option<(Vec<CellType>, usize)>,
        /// Whether a query adds it up, and so a stream of several samples shares it out.
        summed: bool,
    },
    Format {
        vcf_name: String,
    },
}

#[derive(Debug, Clone)]
struct Attribute {
    name: String,
    cell_type: CellType,
    /// `None` is `TILEDB_VAR_NUM`.
    values: Option<i32>,
    source: Source,
}

impl Attribute {
    fn is_var(&self) -> bool {
        self.values.is_none()
    }
}

/// `VidMapper`'s field table as it stands after `flatten_field`, reduced to what the schema and
/// the cells read: the attributes in `build_tiledb_array_schema`'s order, and the global field
/// index the `FILTER` attribute stores.
#[derive(Debug, Clone)]
pub struct Schema {
    attributes: Vec<Attribute>,
    filter_index: HashMap<String, i32>,
    info: HashMap<String, (LineType, Cardinality)>,
    format: HashMap<String, (LineType, Cardinality)>,
    filters: Vec<String>,
}

fn genomicsdb_cell_type(name: &str) -> Result<CellType, Reason> {
    match name {
        "int" | "Integer" => Ok(CellType::Int32),
        "float" | "Float" => Ok(CellType::Float32),
        "char" | "String" | "Flag" => Ok(CellType::Char),
        other => Err(format!(
            "vid field type {other} is not one this port lays out."
        )),
    }
}

fn fixed_length(lengths: &[String]) -> Option<i32> {
    if lengths.len() == 1 {
        lengths[0].parse::<i32>().ok()
    } else {
        None
    }
}

impl Schema {
    /// `VidMapper::parse_infofields_from_vidmap` then `build_tiledb_array_schema`.
    pub fn new(vid: &VidMap, lines: &[HeaderLine]) -> Result<Self, Reason> {
        let mut info = HashMap::new();
        let mut format = HashMap::new();
        let mut filters = Vec::new();
        for line in lines {
            match line {
                HeaderLine::Compound {
                    key,
                    id,
                    number,
                    line_type,
                    ..
                } => {
                    let table = if key == "INFO" {
                        &mut info
                    } else if key == "FORMAT" {
                        &mut format
                    } else {
                        continue;
                    };
                    table.entry(id.clone()).or_insert((*line_type, *number));
                }
                line => filters.extend(filter_id(line).map(str::to_string)),
            }
        }

        // The global index counts what `flatten_field` inserts after each field.
        let mut filter_index = HashMap::new();
        let mut next_index = 0i32;
        let mut info_attributes = Vec::new();
        let mut format_attributes = Vec::new();
        for field in &vid.fields {
            let index = next_index;
            next_index += 1;
            let is_info = field.classes.iter().any(|class| class == "INFO");
            let is_format = field.classes.iter().any(|class| class == "FORMAT");
            let is_filter = field.classes.iter().any(|class| class == "FILTER");
            let both = is_info && is_format;
            if both {
                next_index += 1;
            }
            if is_filter {
                filter_index.insert(field.name.clone(), index);
            }
            let tuple = field.types.len();
            if tuple > 1 {
                next_index += (tuple as i32) * if both { 2 } else { 1 };
            }
            if field.name == "END" {
                continue;
            }
            let two_dimensional = field.lengths.len() > 1;
            if two_dimensional && is_format {
                return Err(format!(
                    "the multi-D field {} is also a FORMAT field, which this port has not \
                     measured.",
                    field.name
                ));
            }
            let element_types: Vec<CellType> = field
                .types
                .iter()
                .map(|name| genomicsdb_cell_type(name))
                .collect::<Result<_, _>>()?;
            let (cell_type, values) = if two_dimensional {
                (CellType::Char, None)
            } else {
                (element_types[0], fixed_length(&field.lengths))
            };
            if values == Some(0) {
                return Err(format!(
                    "field {} declares Number=0 without being a Flag, which is a zero-length \
                     attribute this port has not measured.",
                    field.name
                ));
            }
            if is_info {
                let summed =
                    crate::genomicsdb_query::is_summed(&field.name, field.combine.as_deref())?;
                if tuple > 1 {
                    for element in 0..tuple {
                        info_attributes.push(Attribute {
                            name: format!("{}_tuple_element_{element}", field.name),
                            cell_type,
                            values,
                            source: Source::Info {
                                vcf_name: field.name.clone(),
                                multi_d: Some((element_types.clone(), element)),
                                summed,
                            },
                        });
                    }
                } else {
                    info_attributes.push(Attribute {
                        name: field.name.clone(),
                        cell_type,
                        values,
                        source: Source::Info {
                            vcf_name: field.name.clone(),
                            multi_d: two_dimensional.then(|| (element_types.clone(), 0)),
                            summed,
                        },
                    });
                }
            }
            if is_format {
                format_attributes.push(Attribute {
                    name: if is_info {
                        format!("{}_FORMAT", field.name)
                    } else {
                        field.name.clone()
                    },
                    cell_type,
                    values,
                    source: Source::Format {
                        vcf_name: field.name.clone(),
                    },
                });
            }
        }

        let mandatory = |name: &str, cell_type, values, source| Attribute {
            name: name.to_string(),
            cell_type,
            values,
            source,
        };
        let mut attributes = vec![
            mandatory("END", CellType::Int64, Some(1), Source::End),
            mandatory("REF", CellType::Char, None, Source::Ref),
            mandatory("ALT", CellType::Char, None, Source::Alt),
            mandatory("ID", CellType::Char, None, Source::Id),
            mandatory("QUAL", CellType::Float32, Some(1), Source::Qual),
            mandatory("FILTER", CellType::Int32, None, Source::Filter),
        ];
        attributes.extend(info_attributes);
        attributes.extend(format_attributes);
        Ok(Schema {
            attributes,
            filter_index,
            info,
            format,
            filters,
        })
    }

    /// Whether `stored` is an array's `__array_schema.tdb` of this schema, wherever the array is.
    pub fn is_that_of(&self, stored: &[u8]) -> bool {
        // The version and an empty workspace, then the path by its length.
        let length = |at: usize| Some(i32::from_le_bytes(*stored.get(at..)?.first_chunk()?));
        let rest = length(8).and_then(|length| stored.get(12 + usize::try_from(length).ok()?..));
        length(4) == Some(0) && rest == Some(&self.serialize("")[12..])
    }

    /// `ArraySchema::serialize`. `array_path` is the array's absolute directory.
    pub fn serialize(&self, array_path: &str) -> Vec<u8> {
        let mut out = Vec::new();
        // The version tag, the empty array_workspace_, then the name.
        out.extend_from_slice(&0xffff_fffdu32.to_le_bytes());
        out.extend_from_slice(&0i32.to_le_bytes());
        out.extend_from_slice(&(array_path.len() as i32).to_le_bytes());
        out.extend_from_slice(array_path.as_bytes());
        // Sparse, row-major tiles, column-major cells.
        out.extend_from_slice(&[0, 0, 1]);
        out.extend_from_slice(&(CELLS_PER_TILE as i64).to_le_bytes());
        out.extend_from_slice(&(self.attributes.len() as i32).to_le_bytes());
        for attribute in &self.attributes {
            out.extend_from_slice(&(attribute.name.len() as i32).to_le_bytes());
            out.extend_from_slice(attribute.name.as_bytes());
        }
        out.extend_from_slice(&2i32.to_le_bytes());
        for dimension in ["samples", "position"] {
            out.extend_from_slice(&(dimension.len() as i32).to_le_bytes());
            out.extend_from_slice(dimension.as_bytes());
        }
        out.extend_from_slice(&32i32.to_le_bytes());
        for _ in 0..2 {
            out.extend_from_slice(&0i64.to_le_bytes());
            out.extend_from_slice(&(i64::MAX - 1).to_le_bytes());
        }
        // No tile extents: the array is sparse.
        out.extend_from_slice(&0i32.to_le_bytes());
        for attribute in &self.attributes {
            out.push(attribute.cell_type.code());
        }
        out.push(CellType::Int64.code());
        for attribute in &self.attributes {
            out.extend_from_slice(&attribute.values.unwrap_or(VAR_NUM).to_le_bytes());
        }
        // Gzip for every attribute, gzip over a delta filter for the coordinates; the offsets of
        // a variable-length attribute likewise.
        out.extend(std::iter::repeat_n(1u8, self.attributes.len()));
        out.push(0x11);
        out.extend(std::iter::repeat_n(0xffu8, self.attributes.len() + 1));
        for attribute in &self.attributes {
            out.push(if attribute.is_var() { 0x11 } else { 0 });
        }
        for attribute in &self.attributes {
            out.push(if attribute.is_var() { 0xff } else { 0 });
        }
        out
    }
}

// ---------------------------------------------------------------------------------------------
// VariantContext -> VCF stream -> VCF2Binary
// ---------------------------------------------------------------------------------------------

/// What the VCF stream holds for one field, as `bcf_get_*_values` hands it back.
#[derive(Debug, Clone, PartialEq)]
enum Encoded {
    /// `encodeType(0, ...)`, or a key the record does not carry.
    Absent,
    Ints(Vec<i32>),
    /// The bits, since a missing float is a signalling NaN that must survive.
    Floats(Vec<u32>),
    Text(String),
    Flag,
}

/// `VariantContext.decodeOne`, with the file's own spelling of the value.
enum Decoded {
    Int(i32),
    Float(f64),
    Text(String),
    True,
}

/// `hts_str2int` of an INFO value: the number its text starts with, a sign alone being zero, and
/// `None` for a text that starts with none or for one that 64 bits do not hold.
fn info_integer(text: &str) -> Option<i64> {
    let digits = text.strip_prefix(['-', '+']).unwrap_or(text);
    let length = digits.bytes().take_while(u8::is_ascii_digit).count();
    let signed = text.len() - digits.len();
    match (signed, length) {
        (0, 0) => None,
        (_, 0) => Some(0),
        _ => text[..signed + length].parse().ok(),
    }
}

/// `strtod` of an INFO value: the number its text starts with, or `Ok(None)` where it starts with
/// none, which is a missing one.
fn info_float(field: &str, text: &str) -> Result<Option<f64>, Reason> {
    let read = |bits| f64::from(f32::from_bits(bits));
    let whole = (strtod_plain(text).map(read)).or_else(|| java_parse_double(text));
    if whole.is_some() {
        return Ok(whole);
    }
    let unsigned = text.strip_prefix(['-', '+']).unwrap_or(text);
    let start = unsigned.get(..3).unwrap_or(unsigned).to_ascii_lowercase();
    // shortcut: a cut hexadecimal number and a nan with a payload, port when a file has one.
    if start.starts_with("0x") || start == "nan" || start == "inf" {
        return Err(format!(
            "field {field} holds \"{text}\" where the header says Float."
        ));
    }
    let plain = |byte: &u8| byte.is_ascii_digit() || b".+-eE".contains(byte);
    let longest = text.bytes().take_while(plain).count();
    let first = |length| strtod_plain(&text[..length]).map(read);
    Ok((1..=longest).rev().find_map(first))
}

fn decode_one(field: &str, text: &str, line_type: LineType) -> Result<Option<Decoded>, Reason> {
    if text == "." {
        return Ok(None);
    }
    match line_type {
        LineType::Integer => Ok(info_integer(text).map(|value| Decoded::Int(value as i32))),
        LineType::Float => Ok(info_float(field, text)?.map(Decoded::Float)),
        LineType::Flag => {
            if text.eq_ignore_ascii_case("true") || text == "1" {
                Ok(Some(Decoded::True))
            } else {
                Err(format!("Flag field {field} holds \"{text}\"."))
            }
        }
        LineType::String | LineType::Character => Ok(Some(Decoded::Text(text.to_string()))),
    }
}

/// What `VCF2Binary` holds a numeric field's length to: `G` and `.` are not checked, and the
/// stream carries as many values as the record does, so a mismatch reaches the native check.
fn check_count(
    field: &str,
    held: usize,
    number: &Cardinality,
    vc: &VariantContext,
) -> Result<(), Reason> {
    let expected = match number {
        Cardinality::Fixed(count) => (*count).max(0) as usize,
        Cardinality::A => vc.alleles.len().saturating_sub(1),
        Cardinality::R => vc.alleles.len(),
        Cardinality::G | Cardinality::Unbounded => return Ok(()),
    };
    if held != expected {
        eprintln!(
            "ERROR GenomicsDBImport - Mismatch in field length and field length descriptor: at \
             {}:{}, field {field} has {held} elements; expected {expected}",
            vc.contig, vc.start
        );
        return Err(NATIVE_FAILURE.to_string());
    }
    Ok(())
}

/// `VCFEncoder`'s text as htslib reads it: as many values as the record holds, each in its place,
/// and a list of strings joined back with its commas, a missing one as the `.` it was.
fn encode_decoded(
    field: &str,
    values: Vec<Option<Decoded>>,
    line_type: LineType,
    number: &Cardinality,
    vc: &VariantContext,
) -> Result<Encoded, Reason> {
    match line_type {
        LineType::String | LineType::Character => {
            let strings: Vec<String> = values
                .into_iter()
                .map(|value| match value {
                    Some(Decoded::Text(text)) => text,
                    _ => ".".to_string(),
                })
                .collect();
            let text = strings.join(",");
            Ok(if text.is_empty() {
                Encoded::Absent
            } else {
                Encoded::Text(text)
            })
        }
        LineType::Flag => Ok(if values.is_empty() {
            Encoded::Absent
        } else {
            Encoded::Flag
        }),
        LineType::Integer | LineType::Float => {
            check_count(field, values.len(), number, vc)?;
            Ok(if line_type == LineType::Integer {
                let ints: Vec<i32> = values
                    .iter()
                    .map(|value| match value {
                        Some(Decoded::Int(value)) => *value,
                        _ => BCF_INT32_MISSING,
                    })
                    .collect();
                if ints.is_empty() || ints == [BCF_INT32_MISSING] {
                    Encoded::Absent
                } else {
                    Encoded::Ints(ints)
                }
            } else {
                let floats: Vec<u32> = values
                    .iter()
                    .map(|value| match value {
                        Some(Decoded::Float(value)) => (*value as f32).to_bits(),
                        _ => BCF_FLOAT_MISSING,
                    })
                    .collect();
                if floats.is_empty() || floats == [BCF_FLOAT_MISSING] {
                    Encoded::Absent
                } else {
                    Encoded::Floats(floats)
                }
            })
        }
    }
}

/// `VariantContext.decodeInfo` and the `GenericSiteWriter`.
fn encode_site(
    field: &str,
    raw: Option<&Value>,
    line_type: LineType,
    number: &Cardinality,
    vc: &VariantContext,
) -> Result<Encoded, Reason> {
    let Some(raw) = raw else {
        return Ok(Encoded::Absent);
    };
    let is_string = matches!(line_type, LineType::String | LineType::Character);
    // One value that an int does not hold, or that BCF reserves, and the library's field is of
    // longs, which the importer does not find.
    let texts = match raw {
        Value::List(items) => items.as_slice(),
        one => std::slice::from_ref(one),
    };
    let beyond = |value: &Value| {
        let Value::Str(text) = value else {
            return false;
        };
        let held = i64::from(i32::MIN + 8)..=i64::from(i32::MAX);
        info_integer(text).is_some_and(|value| !held.contains(&value))
    };
    if line_type == LineType::Integer && texts.iter().any(beyond) {
        return Ok(Encoded::Absent);
    }
    let (values, was_list) = match raw {
        // A string keeps the `.`, and an empty value is read as one.
        Value::Missing if is_string => return Ok(Encoded::Text(".".to_string())),
        Value::Str(text) if is_string && text == "." => return Ok(Encoded::Text(".".to_string())),
        Value::Missing => return Ok(Encoded::Absent),
        Value::Bool(true) => (vec![Some(Decoded::True)], false),
        Value::Str(text) => (vec![decode_one(field, text, line_type)?], false),
        Value::List(items) => {
            let mut decoded = Vec::with_capacity(items.len());
            for item in items {
                match item {
                    Value::Str(text) => decoded.push(decode_one(field, text, line_type)?),
                    Value::Missing => decoded.push(None),
                    other => {
                        return Err(format!(
                            "field {field} holds the unexpected value {other:?}."
                        ))
                    }
                }
            }
            (decoded, true)
        }
        other => {
            return Err(format!(
                "field {field} holds the unexpected value {other:?}."
            ))
        }
    };
    if !was_list && values[0].is_none() {
        return Ok(Encoded::Absent);
    }
    encode_decoded(field, values, line_type, number, vc)
}

/// A record's FORMAT and sample columns as its line has them, which is what the library reads: the
/// reference's encoder copies the text of genotypes nothing has looked at.
struct SampleColumns<'l> {
    format: &'l str,
    samples: Vec<&'l str>,
}

/// One field of one sample: `None` where the column ends before it.
type FieldText<'l> = Option<&'l str>;

impl<'l> SampleColumns<'l> {
    /// `columns` are the FORMAT column and those after it, none for a file of sites.
    fn new(columns: Option<&'l str>) -> SampleColumns<'l> {
        let mut columns = columns.into_iter().flat_map(|columns| columns.split('\t'));
        SampleColumns {
            format: columns.next().unwrap_or("."),
            samples: columns.collect(),
        }
    }

    /// Each sample's text of `key`, or `None` when the record's FORMAT does not name it.
    fn field(&self, key: &str) -> Option<Vec<FieldText<'l>>> {
        let at = self.format.split(':').position(|name| name == key)?;
        let of = |sample: &&'l str| sample.split(':').nth(at);
        Some(self.samples.iter().map(of).collect())
    }

    /// `vcf_parse_format` then `bcf_get_format_values` for the first sample, which is the one a
    /// stream's cells are of whatever its name (`idx_in_file` is 0): the arrays are as long as the
    /// longest of any sample's.
    fn encode(
        &self,
        field: &str,
        line_type: LineType,
        number: &Cardinality,
        vc: &VariantContext,
    ) -> Result<Encoded, Reason> {
        let Some(texts) = self.field(field) else {
            return Ok(Encoded::Absent);
        };
        let Some(&first) = texts.first() else {
            return Ok(Encoded::Absent);
        };
        if matches!(line_type, LineType::String | LineType::Character) {
            if texts.iter().flatten().all(|text| text.is_empty()) {
                return Ok(Encoded::Absent);
            }
            return Ok(Encoded::Text(first.unwrap_or(".").to_string()));
        }
        let held = |text: &&str| text.split(',').count();
        // Dropped by all of them, it is one missing value for each.
        let longest = texts.iter().flatten().map(held).max().unwrap_or(1);
        // `num_values == 1`, over every sample.
        let lone = longest * texts.len() == 1;
        let items = first.unwrap_or(".").split(',');
        let missing = |item: &str| item == "." || item.is_empty();
        let unread = |item: &str| self.dropped(vc, &format!("\"{item}\" in its {field}"));
        // A shorter array is ended, and a variable-length one is cut there.
        let padding = match number {
            Cardinality::Fixed(_) => longest,
            _ => 0,
        };
        Ok(match line_type {
            LineType::Integer => {
                let mut values = Vec::with_capacity(longest);
                for item in items {
                    values.push(if missing(item) {
                        BCF_INT32_MISSING
                    } else {
                        plain_integer(item).ok_or_else(|| unread(item))?
                    });
                }
                if lone && values == [BCF_INT32_MISSING] {
                    return Ok(Encoded::Absent);
                }
                check_count(field, longest, number, vc)?;
                values.resize(values.len().max(padding), BCF_INT32_VECTOR_END);
                Encoded::Ints(values)
            }
            LineType::Float => {
                let mut values = Vec::with_capacity(longest);
                for item in items {
                    values.push(if missing(item) {
                        BCF_FLOAT_MISSING
                    } else {
                        strtod_plain(item).ok_or_else(|| unread(item))?
                    });
                }
                if lone && values == [BCF_FLOAT_MISSING] {
                    return Ok(Encoded::Absent);
                }
                check_count(field, longest, number, vc)?;
                values.resize(values.len().max(padding), BCF_FLOAT_VECTOR_END);
                Encoded::Floats(values)
            }
            _ => return Err(format!("FORMAT field {field} is a Flag.")),
        })
    }

    /// What htslib makes of a sample column it cannot parse: the reference's import goes on without
    /// the record and answers that all went well.
    fn dropped(&self, vc: &VariantContext, what: &str) -> Reason {
        format!(
            "the record at {}:{} has {what}, for which the reference leaves the record out of the \
             workspace and says nothing.",
            vc.contig, vc.start
        )
    }

    /// The first sample's GT, as `is_GT_field` has it in `convert_field_to_tiledb`: allele, then
    /// phase and allele for each further one.
    fn genotype(&self, vc: &VariantContext) -> Result<Vec<u8>, Reason> {
        let Some(texts) = self.field("GT").filter(|texts| !texts.is_empty()) else {
            return Ok(Vec::new());
        };
        if texts.iter().all(Option::is_none) {
            return Err(format!(
                "the record at {}:{} has a GT in its FORMAT and in no sample, which the \
                 reference's native reader fails on.",
                vc.contig, vc.start
            ));
        }
        let Some(text) = texts[0] else {
            // The missing value an array is filled with, taken as an allele.
            return Ok(((BCF_INT32_MISSING >> 1) - 1).to_le_bytes().to_vec());
        };
        let mut out = Vec::new();
        for (index, allele) in text.split(['/', '|']).enumerate() {
            let value = if allele == "." {
                Some(-1)
            } else {
                plain_integer(allele).filter(|value| (0..=127).contains(value))
            };
            let value = value.ok_or_else(|| {
                format!(
                    "the record at {}:{} has the GT \"{text}\", which the reference's native \
                     reader fails on.",
                    vc.contig, vc.start
                )
            })?;
            if index > 0 {
                let before = allele.as_ptr() as usize - text.as_ptr() as usize - 1;
                out.extend_from_slice(&i32::from(text.as_bytes()[before] == b'|').to_le_bytes());
            }
            out.extend_from_slice(&i32::to_le_bytes(value));
        }
        Ok(out)
    }
}

/// `hts_str2int` of a text that is a decimal number and nothing else. One out of an int's range
/// less the values BCF reserves is missing, which htslib warns of.
fn plain_integer(text: &str) -> Option<i32> {
    let digits = text.strip_prefix(['-', '+']).unwrap_or(text);
    let plain = !digits.is_empty() && digits.bytes().all(|byte| byte.is_ascii_digit());
    let value = |value: i32| (value >= i32::MIN + 8).then_some(value);
    plain.then(|| {
        let held = text.parse::<i32>().ok().and_then(value);
        held.unwrap_or(BCF_INT32_MISSING)
    })
}

/// The bits of the float that `strtod` of a decimal number, an infinity or `nan` becomes.
fn strtod_plain(text: &str) -> Option<u32> {
    let unsigned = text.strip_prefix(['-', '+']).unwrap_or(text);
    let named = ["inf", "infinity"]
        .iter()
        .any(|name| unsigned.eq_ignore_ascii_case(name));
    if unsigned.eq_ignore_ascii_case("nan") {
        return Some(0x7fc0_0000 | u32::from(text.starts_with('-')) << 31);
    }
    if !named && !is_plain_number(text) {
        return None;
    }
    text.parse::<f64>()
        .ok()
        .map(|value| (value as f32).to_bits())
}

/// `divide_up_among_samples`: a stream of `samples` samples gives each cell its share of an INFO
/// field that a query adds up. The cells are of the first sample, which has what is left over.
fn shared_out(value: i32, samples: usize) -> i32 {
    let samples = samples as i32;
    value / samples + i32::from(value % samples > 0)
}

/// [`shared_out`] for a float's bits, of which a missing one is quieted.
fn shared_out_float(bits: u32, samples: usize) -> u32 {
    let value = f32::from_bits(bits);
    if value.is_nan() {
        return bits | 0x0040_0000;
    }
    (value / samples as f32).to_bits()
}

/// `strtoll(text, &endptr, 0)` narrowed to an int, for what a well-formed annotation can hold.
fn strtol_base_zero(text: &str) -> i32 {
    let bytes = text.as_bytes();
    let mut position = 0;
    while position < bytes.len() && bytes[position].is_ascii_whitespace() {
        position += 1;
    }
    let negative = position < bytes.len() && bytes[position] == b'-';
    if position < bytes.len() && (bytes[position] == b'-' || bytes[position] == b'+') {
        position += 1;
    }
    let mut radix = 10i64;
    if position + 1 < bytes.len()
        && bytes[position] == b'0'
        && (bytes[position + 1] == b'x' || bytes[position + 1] == b'X')
        && position + 2 < bytes.len()
        && bytes[position + 2].is_ascii_hexdigit()
    {
        radix = 16;
        position += 2;
    } else if position < bytes.len() && bytes[position] == b'0' {
        radix = 8;
    }
    let mut value = 0i64;
    while position < bytes.len() {
        let digit = match (bytes[position] as char).to_digit(radix as u32) {
            Some(digit) => digit as i64,
            None => break,
        };
        value = value.saturating_mul(radix).saturating_add(digit);
        position += 1;
    }
    (if negative { -value } else { value }) as i32
}

/// The characters of a decimal number and no others.
fn is_plain_number(text: &str) -> bool {
    let plain =
        |byte: u8| byte.is_ascii_digit() || matches!(byte, b'.' | b'-' | b'+' | b'e' | b'E');
    !text.is_empty() && text.bytes().all(plain)
}

/// `strtof`, for the decimal forms an annotation holds. `None` for what is not plainly one, which
/// glibc reads by rules this port has not carried.
fn strtof_plain(text: &str) -> Option<f32> {
    if is_plain_number(text) {
        text.parse::<f32>().ok()
    } else {
        None
    }
}

/// `GenomicsDBMultiDVectorField::parse_and_store_numeric` over `|` then `,`. One buffer per tuple
/// element, those `shared` answers true for shared out among `samples` samples.
fn parse_multi_d(
    field: &str,
    text: &str,
    types: &[CellType],
    samples: usize,
    shared: impl Fn(usize) -> bool,
) -> Result<Vec<Vec<u8>>, Reason> {
    let tuple = types.len();
    let mut data: Vec<Vec<u8>> = vec![Vec::new(); tuple];
    let mut offsets: Vec<Vec<u64>> = vec![vec![0]; tuple];
    let mut read_in_row = vec![0usize; tuple];
    let mut most_in_row = 0usize;
    let mut element_in_tuple = 0usize;

    let bytes = text.as_bytes();
    let mut begin = 0usize;
    let mut position = 0usize;
    while position <= bytes.len() {
        let separator = if position == bytes.len() {
            Some(b'\0')
        } else if bytes[position] == b'|' || bytes[position] == b',' {
            Some(bytes[position])
        } else {
            None
        };
        if let Some(separator) = separator {
            let element = &text[begin..position];
            let is_missing = element.is_empty() || element.eq_ignore_ascii_case("nan");
            match types[element_in_tuple] {
                CellType::Int32 => {
                    let value = if is_missing {
                        BCF_INT32_MISSING
                    } else {
                        strtol_base_zero(element)
                    };
                    let value = if samples > 1 && shared(element_in_tuple) {
                        // `m_divisor` is unsigned, so a missing value is shared out as a large one.
                        let (value, samples) = (value as u32, samples as u32);
                        (value / samples + u32::from(value % samples > 0)) as i32
                    } else {
                        value
                    };
                    data[element_in_tuple].extend_from_slice(&value.to_le_bytes());
                }
                CellType::Float32 => {
                    let bits = if is_missing {
                        BCF_FLOAT_MISSING
                    } else {
                        strtof_plain(element)
                            .ok_or_else(|| {
                                format!(
                                    "the multi-D field {field} holds \"{element}\", which strtof \
                                     reads by rules this port does not carry."
                                )
                            })?
                            .to_bits()
                    };
                    let bits = if samples > 1 && shared(element_in_tuple) {
                        shared_out_float(bits, samples)
                    } else {
                        bits
                    };
                    data[element_in_tuple].extend_from_slice(&bits.to_le_bytes());
                }
                _ => {
                    return Err(format!(
                        "multi-D field {field} has an unexpected element type."
                    ))
                }
            }
            read_in_row[element_in_tuple] += 1;
            most_in_row = most_in_row.max(read_in_row[element_in_tuple]);
            if separator == b',' {
                element_in_tuple = (element_in_tuple + 1) % tuple;
            } else {
                for (index, cell_type) in types.iter().enumerate() {
                    for _ in read_in_row[index]..most_in_row {
                        match cell_type {
                            CellType::Int32 => {
                                data[index].extend_from_slice(&BCF_INT32_MISSING.to_le_bytes())
                            }
                            _ => data[index].extend_from_slice(&BCF_FLOAT_MISSING.to_le_bytes()),
                        }
                    }
                    let last = *offsets[index].last().expect("starts with the zero offset");
                    offsets[index].push(last + (most_in_row * 4) as u64);
                }
                element_in_tuple = 0;
                read_in_row = vec![0; tuple];
                most_in_row = 0;
            }
            begin = position + 1;
        }
        position += 1;
    }

    Ok((0..tuple)
        .map(|index| {
            let mut out = Vec::with_capacity(data[index].len() + 16 + offsets[index].len() * 8);
            out.extend_from_slice(&(data[index].len() as u64).to_le_bytes());
            out.extend_from_slice(&data[index]);
            out.extend_from_slice(&((offsets[index].len() - 1) as u64).to_le_bytes());
            for offset in &offsets[index] {
                out.extend_from_slice(&offset.to_le_bytes());
            }
            out
        })
        .collect())
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum VariantType {
    Indel,
    SpanningDeletion,
    NonRef,
    Other,
}

/// htslib's `bcf_set_variant_type`, in the fork GenomicsDB builds, for the three types read here.
fn variant_type(reference: &[u8], alternate: &[u8]) -> VariantType {
    if alternate == b"*" {
        return VariantType::SpanningDeletion;
    }
    if reference.len() == 1 && alternate.len() == 1 {
        return VariantType::Other;
    }
    if alternate.first() == Some(&b'<') {
        if alternate.starts_with(b"<NON_REF>") {
            return VariantType::NonRef;
        }
        return VariantType::Other;
    }
    let mut common = 0;
    while common < reference.len()
        && common < alternate.len()
        && reference[common].eq_ignore_ascii_case(&alternate[common])
    {
        common += 1;
    }
    let reference_left = reference.len() - common;
    let alternate_left = alternate.len() - common;
    if alternate_left > 0 && reference_left == 0 {
        if alternate[common] == b']' || alternate[common] == b'[' {
            return VariantType::Other;
        }
        return VariantType::Indel;
    }
    if reference_left > 0 && alternate_left == 0 {
        return VariantType::Indel;
    }
    if reference_left == 0 && alternate_left == 0 {
        return VariantType::Other;
    }
    let mut reference_end = reference.len() - 1;
    let mut alternate_end = alternate.len() - 1;
    while reference_end > common
        && alternate_end > common
        && reference[reference_end].eq_ignore_ascii_case(&alternate[alternate_end])
    {
        reference_end -= 1;
        alternate_end -= 1;
    }
    let bases_match = reference[reference_end].eq_ignore_ascii_case(&alternate[alternate_end]);
    if alternate_end == common {
        if reference_end == common {
            return VariantType::Other;
        }
        return if bases_match {
            VariantType::Indel
        } else {
            VariantType::Other
        };
    }
    if reference_end == common {
        return if bases_match {
            VariantType::Indel
        } else {
            VariantType::Other
        };
    }
    VariantType::Other
}

/// One cell in `VCF2Binary`'s layout. `attributes[0]`, the `END`, is written from `end` when the
/// cell goes to disk, since the copy at the end of an interval swaps the two.
#[derive(Debug, Clone)]
pub struct Cell {
    row: i64,
    column: i64,
    end: i64,
    /// As a [`Packer`] left them, shared with the copy at the interval's end.
    attributes: Arc<[u8]>,
}

/// Lays a cell's attributes out in one allocation: where each ends, as a `u32`, then their bytes.
pub struct Packer {
    packed: Vec<u8>,
    /// How many bytes the ends take, and how many of them are written.
    ends: usize,
    written: usize,
}

impl Packer {
    pub fn new(schema: &Schema) -> Packer {
        let ends = 4 * schema.attributes.len();
        Packer {
            packed: vec![0; ends],
            ends,
            written: 0,
        }
    }

    /// Leaves an unfinished cell.
    fn start(&mut self) {
        self.packed.truncate(self.ends);
        self.written = 0;
    }

    fn push(&mut self, bytes: &[u8]) {
        self.packed.extend_from_slice(bytes);
        let end = (self.packed.len() - self.ends) as u32;
        self.packed[self.written..self.written + 4].copy_from_slice(&end.to_le_bytes());
        self.written += 4;
    }
}

/// A plain reference block line, `CHROM POS . REF <NON_REF> . . END=n GT:DP:GQ:MIN_DP:PL
/// 0/0:dp:gq:min_dp:a,b,c` with one sample, as HaplotypeCaller writes nearly every line: its cell
/// made from the line's text, attribute by attribute as [`Schema::cell`] makes it of the decoded
/// record, without decoding it.
pub struct PlainCells {
    slots: Vec<PlainSlot>,
}

enum PlainSlot {
    Bytes(Vec<u8>),
    Ref,
    /// DP, GQ, PL and MIN_DP, whose cell value is the line's integers.
    Format(PlainValue),
}

#[derive(Clone, Copy)]
enum PlainValue {
    Dp,
    Gq,
    MinDp,
    Pl,
}

impl Cell {
    /// The cell's last column.
    pub fn end(&self) -> i64 {
        self.end
    }

    /// Where each of its `count` attributes ends among their bytes.
    fn ends(&self, count: usize) -> impl Iterator<Item = u32> + '_ {
        let (ends, _) = self.attributes[..4 * count].as_chunks();
        ends.iter().copied().map(u32::from_le_bytes)
    }

    /// The bytes of the attribute `at` of `count`.
    fn attribute(&self, at: usize, count: usize) -> &[u8] {
        let (ends, bytes) = self.attributes.split_at(4 * count);
        let (ends, _) = ends.as_chunks();
        let end = |at: usize| u32::from_le_bytes(ends[at]) as usize;
        &bytes[at.checked_sub(1).map_or(0, end)..end(at)]
    }
}

impl PlainCells {
    /// The cell of `line`, a record on `contig`; `None` for a line that is not plain, or one whose
    /// cell the decoded record's path must make (and refuse).
    pub fn cell(
        &self,
        packer: &mut Packer,
        line: &str,
        contig: &str,
        row: i64,
        contig_offset: i64,
    ) -> Option<Cell> {
        // One to nine digits, as the plain grammar of a GenotypeGVCFs input has them.
        let number = |text: &str| {
            ((1..=9).contains(&text.len()) && text.bytes().all(|b| b.is_ascii_digit()))
                .then(|| text.parse::<i64>().ok())
                .flatten()
        };
        let mut fields = line.split('\t');
        let [chrom, pos, id, reference, alternate, qual, filter, info, format, sample] =
            std::array::from_fn(|_| fields.next().unwrap_or(""));
        if fields.next().is_some()
            || chrom != contig
            || id != "."
            || reference.is_empty()
            || !reference.bytes().all(|base| b"ACGTN".contains(&base))
            || alternate != "<NON_REF>"
            || qual != "."
            || filter != "."
            || format != "GT:DP:GQ:MIN_DP:PL"
        {
            return None;
        }
        let start = number(pos)?;
        let end = number(info.strip_prefix("END=")?)?;
        let mut values = sample.strip_prefix("0/0:")?.split(':');
        let [dp, gq, min_dp, pl] = std::array::from_fn(|_| values.next().unwrap_or(""));
        let mut likelihoods = pl.split(',');
        let pl: [&str; 3] = std::array::from_fn(|_| likelihoods.next().unwrap_or(""));
        if values.next().is_some() || likelihoods.next().is_some() {
            return None;
        }
        let dp = number(dp)? as i32;
        let gq = number(gq)? as i32;
        let min_dp = number(min_dp)? as i32;
        let pl = [
            number(pl[0])? as i32,
            number(pl[1])? as i32,
            number(pl[2])? as i32,
        ];
        let column = contig_offset + start - 1;
        let end = contig_offset + end - 1;
        if end < column {
            return None;
        }
        packer.start();
        for slot in &self.slots {
            match slot {
                PlainSlot::Bytes(bytes) => packer.push(bytes),
                PlainSlot::Ref => packer.push(reference.as_bytes()),
                PlainSlot::Format(PlainValue::Dp) => packer.push(&dp.to_le_bytes()),
                PlainSlot::Format(PlainValue::Gq) => packer.push(&gq.to_le_bytes()),
                PlainSlot::Format(PlainValue::MinDp) => packer.push(&min_dp.to_le_bytes()),
                PlainSlot::Format(PlainValue::Pl) => {
                    packer.push(pl.map(i32::to_le_bytes).as_flattened());
                }
            }
        }
        Some(Cell {
            row,
            column,
            end,
            attributes: Arc::from(&packer.packed[..]),
        })
    }
}

impl Schema {
    /// How a plain reference block line's cell is made, or `None` when such a record would be
    /// refused or carries an attribute this does not make (an INFO END besides the cell's own).
    pub fn plain_cells(&self) -> Option<PlainCells> {
        use htsjdk_vcf::allele::Allele;
        let reference = Allele::from_str("A", true).ok()?;
        let alleles = vec![reference, Allele::from_str("<NON_REF>", false).ok()?];
        let mut template = VariantContext::new("plain", 1, alleles);
        template
            .attributes
            .push(("END".to_string(), Value::Str("1".to_string())));
        let columns = Some("GT:DP:GQ:MIN_DP:PL\t0/0:1:1:1:0,1,2");
        // Every check the decoded record's path makes of a plain record, none of which looks at
        // its values, passes.
        self.cell(&mut Packer::new(self), &template, columns, 0, 0)
            .ok()?;
        let mut slots = Vec::with_capacity(self.attributes.len());
        for attribute in &self.attributes {
            let bytes = self
                .attribute_bytes(
                    attribute,
                    &template,
                    &SampleColumns::new(columns),
                    "A",
                    &["<NON_REF>".to_string()],
                )
                .ok()?;
            let value = match &attribute.source {
                Source::Info { vcf_name, .. } if vcf_name == "END" => return None,
                Source::Ref => {
                    slots.push(PlainSlot::Ref);
                    continue;
                }
                Source::Format { vcf_name } => match vcf_name.as_str() {
                    "DP" => Some((PlainValue::Dp, &[1i32][..])),
                    "GQ" => Some((PlainValue::Gq, &[1][..])),
                    "PL" => Some((PlainValue::Pl, &[0, 1, 2][..])),
                    "MIN_DP" => Some((PlainValue::MinDp, &[1][..])),
                    _ => None,
                },
                // END, ALT, ID, QUAL, FILTER and the INFO a plain line lacks are the same for
                // every plain line.
                _ => None,
            };
            slots.push(match value {
                None => PlainSlot::Bytes(bytes),
                Some((value, numbers)) => {
                    // A header may declare one as something else than integers.
                    let integers = numbers.iter().flat_map(|value| value.to_le_bytes());
                    if !integers.eq(bytes) {
                        return None;
                    }
                    PlainSlot::Format(value)
                }
            });
        }
        Some(PlainCells { slots })
    }

    /// What TileDB's consolidation reads: the cells of every fragment of `array`, each as it is
    /// stored, handed to `each` in the array's order. The fragments read, whose place the
    /// consolidated one takes.
    pub fn stored_cells(
        &self,
        array: &Path,
        mut each: impl FnMut(Cell),
    ) -> Result<Vec<PathBuf>, Reason> {
        let names: Vec<&str> = (self.attributes.iter())
            .map(|attribute| attribute.name.as_str())
            .collect();
        let mut packer = Packer::new(self);
        crate::genomicsdb_query::stored_cells(array, &names, |cell| {
            packer.start();
            for (at, attribute) in self.attributes.iter().enumerate() {
                let is_end = matches!(attribute.source, Source::End);
                packer.push(if is_end { &[] } else { cell.attribute(at) });
            }
            each(Cell {
                row: cell.row,
                column: cell.column,
                end: cell.end,
                attributes: Arc::from(&packer.packed[..]),
            });
        })
    }

    /// `VCF2Binary::convert_VCF_to_binary_for_callset` for the first sample of a stream. `columns`
    /// is the text of the record's FORMAT and sample columns; the genotypes of `vc` are not read.
    pub fn cell(
        &self,
        packer: &mut Packer,
        vc: &VariantContext,
        columns: Option<&str>,
        row: i64,
        contig_offset: i64,
    ) -> Result<Cell, Reason> {
        // What `VCFEncoder` refuses before anything is written.
        for (key, _) in &vc.attributes {
            if !self.info.contains_key(key) {
                return Err(format!(
                    "the record at {}:{} carries INFO field {key}, which the merged header does \
                     not declare and which the reference's VCF encoder fails on.",
                    vc.contig, vc.start
                ));
            }
        }
        let samples = SampleColumns::new(columns);
        self.check_format_keys(vc, &samples)?;

        let column = contig_offset + vc.start - 1;
        let reference = vc
            .alleles
            .first()
            .map(|allele| allele.display_string())
            .unwrap_or_default();
        let alternates: Vec<String> = vc.alleles[1.min(vc.alleles.len())..]
            .iter()
            .map(|allele| allele.display_string())
            .collect();

        let end_attribute = vc
            .attributes
            .iter()
            .rev()
            .find(|(key, _)| key == "END")
            .map(|(_, value)| value);
        let end = match end_attribute {
            Some(Value::Str(text)) => {
                let end: i64 = text.parse().map_err(|_| {
                    format!(
                        "the record at {}:{} has END={text}, which the reference fails on.",
                        vc.contig, vc.start
                    )
                })?;
                contig_offset + end - 1
            }
            Some(Value::Missing) | None => {
                // `m_treat_deletions_as_intervals`.
                let mut end = column;
                for alternate in &alternates {
                    let kind = variant_type(reference.as_bytes(), alternate.as_bytes());
                    if matches!(kind, VariantType::Indel | VariantType::SpanningDeletion)
                        && reference.len() > alternate.len()
                    {
                        end = column + reference.len() as i64 - 1;
                        break;
                    }
                }
                end
            }
            Some(_) => {
                return Err(format!(
                    "the record at {}:{} has an END that is no integer, which the reference fails \
                     on.",
                    vc.contig, vc.start
                ))
            }
        };
        if end < column {
            return Err(format!(
                "the record at {}:{} has an END before its start, which breaks an assertion of \
                 the native loader.",
                vc.contig, vc.start
            ));
        }

        packer.start();
        for attribute in &self.attributes {
            packer.push(&self.attribute_bytes(attribute, vc, &samples, &reference, &alternates)?);
        }
        Ok(Cell {
            row,
            column,
            end,
            attributes: Arc::from(&packer.packed[..]),
        })
    }

    fn check_format_keys(
        &self,
        vc: &VariantContext,
        samples: &SampleColumns,
    ) -> Result<(), Reason> {
        let named = samples.format.split(':').count();
        if (samples.samples.iter()).any(|sample| sample.split(':').count() > named) {
            return Err(samples.dropped(vc, "more values than its FORMAT has keys"));
        }
        for key in samples.format.split(':').filter(|key| *key != ".") {
            if !self.format.contains_key(key) {
                let what = format!("FORMAT field {key}, which the merged header does not declare");
                return Err(samples.dropped(vc, &what));
            }
        }
        if let Some((declared, _)) = self.format.get("GT") {
            if *declared != LineType::String {
                return Err(
                    "FORMAT field GT is not declared a String, which htslib refuses to read back."
                        .to_string(),
                );
            }
        }
        Ok(())
    }

    fn attribute_bytes(
        &self,
        attribute: &Attribute,
        vc: &VariantContext,
        samples: &SampleColumns,
        reference: &str,
        alternates: &[String],
    ) -> Result<Vec<u8>, Reason> {
        match &attribute.source {
            // Filled in as the cell is written.
            Source::End => Ok(Vec::new()),
            Source::Ref => Ok(reference.as_bytes().to_vec()),
            Source::Alt => {
                let mut out = Vec::new();
                for (index, alternate) in alternates.iter().enumerate() {
                    if index > 0 {
                        out.push(b'|');
                    }
                    if variant_type(reference.as_bytes(), alternate.as_bytes())
                        == VariantType::NonRef
                    {
                        out.push(b'&');
                    } else {
                        out.extend_from_slice(alternate.as_bytes());
                    }
                }
                Ok(out)
            }
            Source::Id => Ok(if vc.id == "." {
                Vec::new()
            } else {
                vc.id.as_bytes().to_vec()
            }),
            Source::Qual => Ok(if vc.has_log10_p_error() {
                // `VCFEncoder.formatQualValue`, two decimals, then what htslib reads back.
                let text = htsjdk_vcf::encoder::format_qual_value(vc.phred_scaled_qual());
                let qual = text
                    .parse::<f64>()
                    .map_err(|_| format!("the QUAL {text} is not one htslib reads as a number."))?;
                (qual as f32).to_bits().to_le_bytes().to_vec()
            } else {
                NULL_FLOAT32.to_le_bytes().to_vec()
            }),
            Source::Filter => self.filter_bytes(vc),
            Source::Info {
                vcf_name,
                multi_d,
                summed,
            } => {
                let (line_type, number) = self
                    .info
                    .get(vcf_name)
                    .ok_or_else(|| format!("INFO field {vcf_name} has no header line."))?;
                let raw = vc
                    .attributes
                    .iter()
                    .rev()
                    .find(|(key, _)| key == vcf_name)
                    .map(|(_, value)| value);
                // The multi-D text is the record's own, whatever type its header line gives it.
                let line_type = match multi_d {
                    Some(_) => LineType::String,
                    None => *line_type,
                };
                let mut encoded = encode_site(vcf_name, raw, line_type, number, vc)?;
                let count = samples.samples.len();
                if *summed && count > 1 {
                    match &mut encoded {
                        Encoded::Ints(values) => {
                            (values.iter_mut()).for_each(|value| *value = shared_out(*value, count))
                        }
                        Encoded::Floats(values) => (values.iter_mut())
                            .for_each(|bits| *bits = shared_out_float(*bits, count)),
                        _ => {}
                    }
                }
                match multi_d {
                    Some((types, element)) => match encoded {
                        Encoded::Text(text) => {
                            // Of a histogram's pairs, the counts and not the values.
                            let shared = |at: usize| *summed && (types.len() == 1 || at == 1);
                            let mut parsed = parse_multi_d(vcf_name, &text, types, count, shared)?;
                            Ok(parsed.swap_remove(*element))
                        }
                        _ => Ok(Vec::new()),
                    },
                    None => cell_bytes(vcf_name, encoded, line_type, number, attribute),
                }
            }
            Source::Format { vcf_name } => {
                let (line_type, number) = self
                    .format
                    .get(vcf_name)
                    .ok_or_else(|| format!("FORMAT field {vcf_name} has no header line."))?;
                if vcf_name == "GT" {
                    return samples.genotype(vc);
                }
                let encoded = samples.encode(vcf_name, *line_type, number, vc)?;
                cell_bytes(vcf_name, encoded, *line_type, number, attribute)
            }
        }
    }

    /// The filters of the text, in the order given, as the local-to-global index the cell stores.
    fn filter_bytes(&self, vc: &VariantContext) -> Result<Vec<u8>, Reason> {
        let names: Vec<String> = match &vc.filters {
            None => Vec::new(),
            Some(filters) if filters.is_empty() => vec!["PASS".to_string()],
            Some(filters) => filters.clone(),
        };
        let mut out = Vec::with_capacity(names.len() * 4);
        for name in names {
            if !self.filters.contains(&name) && name != "PASS" {
                return Err(format!(
                    "the record at {}:{} carries filter {name}, which the merged header does not \
                     declare and which the reference's VCF encoder fails on.",
                    vc.contig, vc.start
                ));
            }
            // `PASS` with no header line of its own has no global index.
            let index = self.filter_index.get(&name).copied().unwrap_or(-1);
            out.extend_from_slice(&index.to_le_bytes());
        }
        Ok(out)
    }
}

/// The rest of `convert_field_to_tiledb`: a missing fixed field is that many nulls, a missing
/// variable one is empty, and strings stop at a NUL.
fn cell_bytes(
    field: &str,
    encoded: Encoded,
    line_type: LineType,
    number: &Cardinality,
    attribute: &Attribute,
) -> Result<Vec<u8>, Reason> {
    let is_string = matches!(line_type, LineType::String | LineType::Character);
    let header_fixed = match number {
        Cardinality::Fixed(count) if !is_string => Some(if line_type == LineType::Flag {
            1
        } else {
            *count
        }),
        _ => None,
    };
    let out = if encoded == Encoded::Absent {
        match header_fixed {
            Some(count) => {
                let mut out = Vec::new();
                for _ in 0..count {
                    match line_type {
                        LineType::Integer => out.extend_from_slice(&NULL_INT32.to_le_bytes()),
                        LineType::Float => out.extend_from_slice(&NULL_FLOAT32.to_le_bytes()),
                        _ => out.push(NULL_CHAR),
                    }
                }
                out
            }
            None => Vec::new(),
        }
    } else {
        match encoded {
            Encoded::Ints(values) => values
                .iter()
                .flat_map(|value| value.to_le_bytes())
                .collect(),
            Encoded::Floats(values) => values
                .iter()
                .flat_map(|value| value.to_le_bytes())
                .collect(),
            Encoded::Text(text) => {
                let bytes = text.as_bytes();
                let length = bytes
                    .iter()
                    .position(|byte| *byte == 0)
                    .unwrap_or(bytes.len());
                bytes[..length].to_vec()
            }
            Encoded::Flag => vec![1],
            Encoded::Absent => Vec::new(),
        }
    };
    if let Some(values) = attribute.values {
        let size = match attribute.cell_type {
            CellType::Int32 | CellType::Float32 => 4,
            CellType::Int64 => 8,
            CellType::Char => 1,
        };
        if out.len() != values as usize * size {
            return Err(format!(
                "field {field} does not fill its fixed-length attribute, which the native \
                 conversion refuses with a length mismatch."
            ));
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// LoaderArrayWriter
// ---------------------------------------------------------------------------------------------

/// `VCF2TileDBLoader::produce_cells_in_column_major_order` over the rows of a batch, then
/// `LoaderArrayWriter::operate` and `finish`: each cell handed to `write` in the order TileDB is
/// handed them, as soon as it is final.
///
/// Each of `rows` is a row's cells in stream order, read one at a time; each cell knows its row.
pub fn load<'r>(
    mut rows: Vec<Box<dyn Iterator<Item = Result<Cell, Reason>> + 'r>>,
    row_count: usize,
    partition_begin: i64,
    write: &mut dyn FnMut(Cell) -> Result<(), Reason>,
) -> Result<(), Reason> {
    use std::cmp::Reverse;
    let mut loader = Loader {
        partition_begin,
        crossed: false,
        last_end: vec![-1; row_count],
        copies: vec![None; row_count],
        pending: BTreeMap::new(),
        write,
    };
    // Each row's next cell, and the least of them on top.
    let mut next: Vec<Option<Cell>> = Vec::with_capacity(rows.len());
    let mut heads = std::collections::BinaryHeap::new();
    for (index, row) in rows.iter_mut().enumerate() {
        let cell = row.next().transpose()?;
        if let Some(cell) = &cell {
            heads.push(Reverse((cell.column, cell.row, index)));
        }
        next.push(cell);
    }
    let mut previous: Option<(i64, i64)> = None;
    while let Some(Reverse((column, row, index))) = heads.pop() {
        if let Some(last) = previous {
            if (column, row) <= last {
                return Err(format!(
                    "two records of a sample share a position or are out of order at column \
                     {column}, which the native loader fails on with \"Incorrect cell order \
                     found\"."
                ));
            }
        }
        previous = Some((column, row));
        let cell = next[index].take().expect("a head is a held cell");
        next[index] = rows[index].next().transpose()?;
        if let Some(following) = &next[index] {
            heads.push(Reverse((following.column, following.row, index)));
        }
        loader.operate(cell)?;
    }
    loader.finish()
}

struct Pending {
    /// The swapped value once this is the copy at an interval's end.
    other_end: i64,
    cell: Cell,
}

struct Loader<'w> {
    partition_begin: i64,
    crossed: bool,
    last_end: Vec<i64>,
    copies: Vec<Option<Cell>>,
    /// `m_cell_wrapper_pq`, by column then row.
    pending: BTreeMap<(i64, i64), Pending>,
    write: &'w mut dyn FnMut(Cell) -> Result<(), Reason>,
}

impl Loader<'_> {
    /// `handle_intervals_spanning_partition_begin`, whose copies stand until the first cell past
    /// the partition's begin.
    fn handle_spanning(&mut self, cell: Option<&Cell>) -> Result<(), Reason> {
        let (begin, end) = match cell {
            Some(cell) => (cell.column, cell.end),
            None => (i64::MAX - 1, i64::MAX - 1),
        };
        if begin > self.partition_begin {
            if !self.crossed {
                self.crossed = true;
                let mut copies = Vec::new();
                for row in 0..self.last_end.len() {
                    if self.last_end[row] >= 0 {
                        if let Some(copy) = self.copies[row].take() {
                            copies.push(copy);
                        }
                    }
                    self.last_end[row] = -1;
                }
                copies.sort_by_key(|copy| (copy.column, copy.row));
                for copy in copies {
                    self.operate(copy)?;
                }
            }
            return Ok(());
        }
        let cell = cell.expect("the sentinel is always past the partition's begin");
        let row = cell.row as usize;
        if end >= self.partition_begin {
            self.last_end[row] = end;
            self.copies[row] = Some(cell.clone());
        } else {
            self.last_end[row] = -1;
        }
        Ok(())
    }

    fn operate(&mut self, cell: Cell) -> Result<(), Reason> {
        if !self.crossed {
            self.handle_spanning(Some(&cell))?;
            if !self.crossed {
                return Ok(());
            }
        }
        let row = cell.row;
        let begin = cell.column;
        // Everything less than (row+1, begin-1) goes to disk.
        while let Some((&key, _)) = self.pending.first_key_value() {
            if key < (begin - 1, row + 1) {
                self.write_top()?;
            } else {
                break;
            }
        }
        if self.last_end[row as usize] >= begin {
            let key = self
                .pending
                .keys()
                .find(|(_, pending_row)| *pending_row == row)
                .copied()
                .ok_or_else(|| format!("no pending cell for row {row} at column {begin}."))?;
            let pending = self.pending.remove(&key).expect("the key was just found");
            // Always the copy at an interval's end: its begin cell already went to disk.
            if pending.other_end >= key.0 {
                return Err(format!(
                    "two cells in incorrect order at row {row}, column {begin}, which the native \
                     loader fails on."
                ));
            }
            let truncated = begin - 1;
            if truncated != pending.other_end {
                let mut copy = pending.cell;
                copy.column = truncated;
                copy.end = pending.other_end;
                (self.write)(copy)?;
            }
        }
        let end = cell.end;
        if self
            .pending
            .insert(
                (begin, row),
                Pending {
                    other_end: end,
                    cell,
                },
            )
            .is_some()
        {
            return Err(format!(
                "two cells at row {row}, column {begin}, which the native loader orders by a \
                 heap this port does not reproduce."
            ));
        }
        self.last_end[row as usize] = end;
        Ok(())
    }

    /// `write_top_element_to_disk`.
    fn write_top(&mut self) -> Result<(), Reason> {
        let ((column, row), pending) = self
            .pending
            .pop_first()
            .expect("only called with something pending");
        let mut cell = pending.cell;
        cell.column = column;
        cell.end = pending.other_end;
        (self.write)(cell.clone())?;
        if pending.other_end > column {
            self.pending.insert(
                (pending.other_end, row),
                Pending {
                    other_end: column,
                    cell,
                },
            );
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<(), Reason> {
        if !self.crossed {
            self.handle_spanning(None)?;
        }
        while !self.pending.is_empty() {
            self.write_top()?;
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// TileDB's WriteState and BookKeeping
// ---------------------------------------------------------------------------------------------

/// TileDB's `CodecGzip`: `deflateInit` at the default level, one `deflate(Z_FINISH)`.
///
/// zlib-rs through its zlib API. Its streams differ from the C zlib the reference links, so the
/// tile files and the offsets into them differ too; what they inflate to is the same, and that is
/// what the conformance compares.
fn zlib_deflate(data: &[u8], window_bits: i32) -> Vec<u8> {
    use libz_rs_sys::*;

    /// One stream per thread and window, reset between tiles: `deflateReset` leaves it as
    /// `deflateInit2_` does, without its few hundred kilobytes allocated and freed per tile.
    struct Stream(Box<std::mem::MaybeUninit<z_stream>>);
    impl Drop for Stream {
        fn drop(&mut self) {
            // SAFETY: the stream was initialised by `deflateInit2_` and is ended once.
            unsafe { deflateEnd(self.0.as_mut_ptr()) };
        }
    }
    thread_local! {
        static STREAMS: std::cell::RefCell<Vec<(i32, Stream)>> = const { std::cell::RefCell::new(Vec::new()) };
    }
    STREAMS.with(|streams| {
        let mut streams = streams.borrow_mut();
        let at = match streams.iter().position(|(bits, _)| *bits == window_bits) {
            Some(at) => at,
            None => {
                // SAFETY: a zeroed z_stream with null allocators is what `deflateInit2_`
                // documents as the start state; it is boxed so that it never moves.
                let mut stream = Box::new(std::mem::MaybeUninit::<z_stream>::zeroed());
                let status = unsafe {
                    deflateInit2_(
                        stream.as_mut_ptr(),
                        Z_DEFAULT_COMPRESSION,
                        Z_DEFLATED,
                        window_bits,
                        8,
                        Z_DEFAULT_STRATEGY,
                        zlibVersion(),
                        std::mem::size_of::<z_stream>() as i32,
                    )
                };
                assert_eq!(status, Z_OK, "deflateInit2_ takes these constant arguments");
                streams.push((window_bits, Stream(stream)));
                streams.len() - 1
            }
        };
        // SAFETY: `deflateInit2_` initialised it.
        let stream = unsafe { streams[at].1 .0.assume_init_mut() };
        // SAFETY: every pointer passed outlives the calls, and the bound leaves room for the
        // whole of the output so `deflate` finishes in one call.
        unsafe {
            assert_eq!(deflateReset(stream), Z_OK, "an initialised stream resets");
            let bound = deflateBound(stream, data.len() as uLong) as usize + 64;
            let mut out = vec![0u8; bound];
            stream.next_in = data.as_ptr() as *mut Bytef;
            stream.avail_in = data.len() as uInt;
            stream.next_out = out.as_mut_ptr();
            stream.avail_out = bound as uInt;
            let status = deflate(stream, Z_FINISH);
            assert_eq!(status, Z_STREAM_END, "the output buffer holds the bound");
            out.truncate(stream.total_out as usize);
            out
        }
    })
}

/// [`zlib_deflate`] of a tile's column, or the answer a thread kept: the attributes no cell of a tile
/// has give the bytes they gave for the tile before, and those always set together share their
/// offsets.
fn deflate_column(data: &[u8]) -> Vec<u8> {
    /// More than a tile has columns.
    const KEPT: usize = 64;
    thread_local! {
        /// Columns and their compressed bytes, the last used at the back.
        static LAST: std::cell::RefCell<std::collections::VecDeque<(Vec<u8>, Vec<u8>)>> =
            const { std::cell::RefCell::new(std::collections::VecDeque::new()) };
    }
    LAST.with_borrow_mut(|last| {
        let column = match last.iter().position(|(raw, _)| raw == data) {
            Some(at) => last.remove(at).expect("just found"),
            None => {
                let (mut raw, _) = (last.len() == KEPT)
                    .then(|| last.pop_front())
                    .flatten()
                    .unwrap_or_default();
                raw.clear();
                raw.extend_from_slice(data);
                (raw, zlib_deflate(data, 15))
            }
        };
        let file = column.1.clone();
        last.push_back(column);
        file
    })
}

/// A gzip stream (windowBits 15 + 16, the default level) deflated a megabyte at a time.
struct Gzip {
    stream: Box<std::mem::MaybeUninit<libz_rs_sys::z_stream>>,
    pending: Vec<u8>,
    out: Vec<u8>,
}

impl Gzip {
    fn new() -> Gzip {
        use libz_rs_sys::*;
        let mut stream = Box::new(std::mem::MaybeUninit::<z_stream>::zeroed());
        // SAFETY: a zeroed z_stream with null allocators is what `deflateInit2_` documents as the
        // start state; it is boxed so that it never moves.
        let status = unsafe {
            deflateInit2_(
                stream.as_mut_ptr(),
                Z_DEFAULT_COMPRESSION,
                Z_DEFLATED,
                15 + 16,
                8,
                Z_DEFAULT_STRATEGY,
                zlibVersion(),
                std::mem::size_of::<z_stream>() as i32,
            )
        };
        assert_eq!(status, Z_OK, "deflateInit2_ takes these constant arguments");
        Gzip {
            stream,
            pending: Vec::with_capacity(1 << 20),
            out: Vec::new(),
        }
    }

    fn extend_from_slice(&mut self, bytes: &[u8]) {
        self.pending.extend_from_slice(bytes);
        if self.pending.len() >= 1 << 20 {
            self.deflate(libz_rs_sys::Z_NO_FLUSH);
        }
    }

    fn deflate(&mut self, flush: i32) {
        use libz_rs_sys::*;
        // SAFETY: `deflateInit2_` initialised the stream; `pending` and the spare room of `out`
        // outlive each call, and `out` grows until deflate has taken all of `pending` (and, for
        // Z_FINISH, ended the stream).
        unsafe {
            let stream = self.stream.assume_init_mut();
            stream.next_in = self.pending.as_ptr() as *mut Bytef;
            stream.avail_in = self.pending.len() as uInt;
            loop {
                self.out.reserve(1 << 16);
                let room = self.out.capacity() - self.out.len();
                stream.next_out = self.out.as_mut_ptr().add(self.out.len());
                stream.avail_out = room as uInt;
                let status = deflate(stream, flush);
                let written = room - stream.avail_out as usize;
                self.out.set_len(self.out.len() + written);
                if flush == Z_FINISH {
                    if status == Z_STREAM_END {
                        break;
                    }
                    assert_eq!(status, Z_OK, "deflate makes progress");
                } else if stream.avail_in == 0 && stream.avail_out != 0 {
                    break;
                }
            }
        }
        self.pending.clear();
    }

    fn finish(mut self) -> Vec<u8> {
        self.deflate(libz_rs_sys::Z_FINISH);
        std::mem::take(&mut self.out)
    }
}

impl Drop for Gzip {
    fn drop(&mut self) {
        // SAFETY: the stream was initialised by `deflateInit2_` and is ended once.
        unsafe { libz_rs_sys::deflateEnd(self.stream.as_mut_ptr()) };
    }
}

/// A whole tile, for any thread to [`encode`](Schema::encode).
pub struct Tile {
    cells: Vec<Cell>,
    /// How long each attribute is before it.
    positions: Vec<i64>,
}

/// The cells gathered into tiles, in the order they come.
pub struct Tiles {
    cells: Vec<Cell>,
    positions: Vec<i64>,
}

impl Tiles {
    pub fn new(schema: &Schema) -> Tiles {
        Tiles {
            cells: Vec::new(),
            positions: vec![0; schema.attributes.len()],
        }
    }

    /// Takes a cell in; the tile it fills, if it does.
    pub fn push(&mut self, cell: Cell) -> Option<Tile> {
        self.cells.push(cell);
        (self.cells.len() == CELLS_PER_TILE)
            .then(|| self.rest())
            .flatten()
    }

    /// The cells since the last tile, the fragment's last one.
    pub fn rest(&mut self) -> Option<Tile> {
        let cells = std::mem::take(&mut self.cells);
        if cells.is_empty() {
            return None;
        }
        self.cells.reserve_exact(CELLS_PER_TILE);
        let positions = self.positions.clone();
        for cell in &cells {
            let mut start = 0;
            let ends = cell.ends(self.positions.len());
            for (position, end) in self.positions.iter_mut().zip(ends) {
                *position += i64::from(end - start);
                start = end;
            }
        }
        Some(Tile { cells, positions })
    }
}

/// A tile compressed.
pub struct EncodedTile {
    /// Its MBR, then its first and last coordinates.
    mbr: [i64; 4],
    bounds: [i64; 4],
    cells: usize,
    /// Each attribute's part, then the coordinates'.
    columns: Vec<EncodedColumn>,
}

/// One tile of an attribute compressed: its data file's bytes, and for a variable-length
/// attribute the size of its data and that data compressed, if any.
struct EncodedColumn {
    file: Vec<u8>,
    var: Option<(usize, Option<Vec<u8>>)>,
}

impl Schema {
    /// `tile` as TileDB compresses it. Offsets and coordinates go through its delta filter first,
    /// each stream starting from zero.
    pub fn encode(&self, tile: &Tile) -> EncodedTile {
        let count = self.attributes.len();
        let cells = &tile.cells;
        let mut columns = Vec::with_capacity(count + 1);
        let (mut data, mut offsets) = (Vec::new(), Vec::new());
        for (at, attribute) in self.attributes.iter().enumerate() {
            data.clear();
            if attribute.is_var() {
                offsets.clear();
                // Each offset as its distance from the one before, the first from zero.
                let (mut offset, mut last) = (tile.positions[at], 0);
                for cell in cells {
                    offsets.extend_from_slice(&(offset - last).to_le_bytes());
                    let bytes = cell.attribute(at, count);
                    data.extend_from_slice(bytes);
                    last = offset;
                    offset += bytes.len() as i64;
                }
                let var = (!data.is_empty()).then(|| deflate_column(&data));
                columns.push(EncodedColumn {
                    file: deflate_column(&offsets),
                    var: Some((data.len(), var)),
                });
            } else {
                for cell in cells {
                    if matches!(attribute.source, Source::End) {
                        data.extend_from_slice(&cell.end.to_le_bytes());
                    } else {
                        data.extend_from_slice(cell.attribute(at, count));
                    }
                }
                columns.push(EncodedColumn {
                    file: deflate_column(&data),
                    var: None,
                });
            }
        }
        // The coordinates, a row and a column each, as their distances from the cell before.
        data.clear();
        let (mut row, mut column) = (0, 0);
        for cell in cells {
            data.extend_from_slice(&(cell.row - row).to_le_bytes());
            data.extend_from_slice(&(cell.column - column).to_le_bytes());
            (row, column) = (cell.row, cell.column);
        }
        columns.push(EncodedColumn {
            file: deflate_column(&data),
            var: None,
        });
        let rows = cells.iter().map(|cell| cell.row);
        let positions = cells.iter().map(|cell| cell.column);
        let (first, last) = (&cells[0], &cells[cells.len() - 1]);
        EncodedTile {
            mbr: [
                rows.clone().min().unwrap_or(0),
                rows.max().unwrap_or(0),
                positions.clone().min().unwrap_or(0),
                positions.max().unwrap_or(0),
            ],
            bounds: [first.row, first.column, last.row, last.column],
            cells: cells.len(),
            columns,
        }
    }
}

/// `WriteState` and `BookKeeping` for one fragment, written to `directory` a tile at a time: only
/// the book-keeping is held. Nothing is created when no tile comes, since TileDB then leaves no
/// fragment behind.
pub struct FragmentWriter<'s> {
    schema: &'s Schema,
    directory: PathBuf,
    tiles: i64,
    /// Each tile's MBR and its first and last coordinates.
    mbrs: Vec<u8>,
    bounds: Vec<u8>,
    /// Per attribute: its files once opened, and the sizes of what is in them.
    files: Vec<AttributeFiles>,
    coordinates: AttributeFiles,
    last_tile_cells: i64,
}

#[derive(Default)]
struct AttributeFiles {
    file: Option<std::io::BufWriter<std::fs::File>>,
    var_file: Option<std::io::BufWriter<std::fs::File>>,
    /// Per tile, the compressed size in the file, then in the var file, then the var data's size:
    /// the book-keeping's offsets and sizes, held as `u32`s since they are kept for the whole run.
    tile_sizes: Vec<u32>,
    var_tile_sizes: Vec<u32>,
    var_sizes: Vec<u32>,
}

/// A tile's size as the book-keeping holds it until the end.
fn tile_size(length: usize) -> Result<u32, Reason> {
    u32::try_from(length)
        .map_err(|_| "a tile is past 4 GiB, which this port does not lay out.".to_string())
}

fn append(
    file: &mut Option<std::io::BufWriter<std::fs::File>>,
    path: impl FnOnce() -> PathBuf,
    bytes: &[u8],
) -> Result<(), Reason> {
    use std::io::Write;
    if file.is_none() {
        let path = path();
        let opened = std::fs::File::create(&path)
            .map_err(|error| format!("Creating {} failed ({error}).", path.display()))?;
        *file = Some(std::io::BufWriter::with_capacity(64 << 10, opened));
    }
    file.as_mut()
        .expect("just opened")
        .write_all(bytes)
        .map_err(|error| format!("Writing the fragment failed ({error})."))
}

impl<'s> FragmentWriter<'s> {
    pub fn new(schema: &'s Schema, directory: PathBuf) -> FragmentWriter<'s> {
        FragmentWriter {
            schema,
            directory,
            tiles: 0,
            mbrs: Vec::new(),
            bounds: Vec::new(),
            files: (0..schema.attributes.len())
                .map(|_| AttributeFiles::default())
                .collect(),
            coordinates: AttributeFiles::default(),
            last_tile_cells: 0,
        }
    }

    /// Writes the fragment's next tile.
    pub fn append(&mut self, tile: EncodedTile) -> Result<(), Reason> {
        if self.tiles == 0 {
            std::fs::create_dir_all(&self.directory)
                .map_err(|error| format!("Creating the fragment failed ({error})."))?;
        }
        self.tiles += 1;
        self.last_tile_cells = tile.cells as i64;
        let put = |out: &mut Vec<u8>, values: [i64; 4]| {
            out.extend_from_slice(values.map(i64::to_le_bytes).as_flattened());
        };
        put(&mut self.mbrs, tile.mbr);
        put(&mut self.bounds, tile.bounds);
        let directory = &self.directory;
        let names = (self.schema.attributes.iter()).map(|attribute| attribute.name.as_str());
        let files = self
            .files
            .iter_mut()
            .chain(std::iter::once(&mut self.coordinates));
        for ((column, files), name) in tile
            .columns
            .iter()
            .zip(files)
            .zip(names.chain(["__coords"]))
        {
            if let Some((length, var)) = &column.var {
                files.var_sizes.push(tile_size(*length)?);
                let mut var_size = 0;
                if let Some(var) = var {
                    append(
                        &mut files.var_file,
                        || directory.join(format!("{name}_var.tdb")),
                        var,
                    )?;
                    var_size = var.len();
                }
                files.var_tile_sizes.push(tile_size(var_size)?);
            }
            append(
                &mut files.file,
                || directory.join(format!("{name}.tdb")),
                &column.file,
            )?;
            files.tile_sizes.push(tile_size(column.file.len())?);
        }
        Ok(())
    }

    /// The book-keeping; whether a fragment was written.
    pub fn finish(mut self) -> Result<bool, Reason> {
        use std::io::Write;
        if self.tiles == 0 {
            return Ok(false);
        }
        let put = |out: &mut Gzip, value: i64| out.extend_from_slice(&value.to_le_bytes());
        // Deflated as it is made: as long as the run, it was the run's peak held whole.
        let mut book_keeping = Gzip::new();
        // The domain.
        book_keeping.extend_from_slice(&32u64.to_le_bytes());
        for _ in 0..2 {
            put(&mut book_keeping, 0);
            put(&mut book_keeping, i64::MAX - 1);
        }
        // The MBRs, then the bounding coordinates.
        put(&mut book_keeping, self.tiles);
        book_keeping.extend_from_slice(&std::mem::take(&mut self.mbrs));
        put(&mut book_keeping, self.tiles);
        book_keeping.extend_from_slice(&std::mem::take(&mut self.bounds));
        // Offsets are the sizes summed from zero.
        let offsets = |out: &mut Gzip, sizes: &[u32]| {
            put(out, sizes.len() as i64);
            let mut offset = 0i64;
            for size in sizes {
                put(out, offset);
                offset += i64::from(*size);
            }
        };
        let list = |out: &mut Gzip, sizes: &[u32]| {
            put(out, sizes.len() as i64);
            for size in sizes {
                put(out, i64::from(*size));
            }
        };
        for files in self
            .files
            .iter_mut()
            .chain(std::iter::once(&mut self.coordinates))
        {
            offsets(&mut book_keeping, &std::mem::take(&mut files.tile_sizes));
        }
        // A fixed-length attribute has an empty list in both sections, not no list.
        for files in &mut self.files {
            offsets(
                &mut book_keeping,
                &std::mem::take(&mut files.var_tile_sizes),
            );
        }
        for files in &mut self.files {
            list(&mut book_keeping, &std::mem::take(&mut files.var_sizes));
        }
        // `last_tile_cell_num_`, with a full last tile recorded as itself.
        put(&mut book_keeping, self.last_tile_cells);
        let flush = |file: &mut Option<std::io::BufWriter<std::fs::File>>| {
            file.as_mut().map_or(Ok(()), |file| {
                file.flush()
                    .map_err(|error| format!("Writing the fragment failed ({error})."))
            })
        };
        for (index, attribute) in self.schema.attributes.iter().enumerate() {
            let files = &mut self.files[index];
            // A file no tile wrote to is there, empty.
            append(
                &mut files.file,
                || self.directory.join(format!("{}.tdb", attribute.name)),
                &[],
            )?;
            flush(&mut files.file)?;
            if attribute.is_var() {
                append(
                    &mut files.var_file,
                    || self.directory.join(format!("{}_var.tdb", attribute.name)),
                    &[],
                )?;
                flush(&mut files.var_file)?;
            }
        }
        flush(&mut self.coordinates.file)?;
        // windowBits 15 + 16 is the gzip wrapper with a zero time and the OS byte of the build.
        let mut gzipped = book_keeping.finish();
        gzipped[9] = 3;
        let write = |name: &str, bytes: &[u8]| {
            std::fs::write(self.directory.join(name), bytes)
                .map_err(|error| format!("Writing the fragment failed ({error})."))
        };
        write("__book_keeping.tdb.gz", &gzipped)?;
        write("__tiledb_fragment.tdb", &[])?;
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cohort GVCF's header as HaplotypeCaller writes it with the allele-specific annotations.
    fn gvcf_header() -> String {
        let mut text =
            String::from("##fileformat=VCFv4.2\n##FILTER=<ID=LowQual,Description=\"d\">\n");
        for (id, number, kind) in [
            ("AD", "R", "Integer"),
            ("DP", "1", "Integer"),
            ("GQ", "1", "Integer"),
            ("GT", "1", "String"),
            ("MIN_DP", "1", "Integer"),
            ("PGT", "1", "String"),
            ("PID", "1", "String"),
            ("PL", "G", "Integer"),
            ("PS", "1", "Integer"),
            ("SB", "4", "Integer"),
        ] {
            text.push_str(&format!(
                "##FORMAT=<ID={id},Number={number},Type={kind},Description=\"d\">\n"
            ));
        }
        for (id, number, kind) in [
            ("AS_InbreedingCoeff", "A", "Float"),
            ("AS_QD", "A", "Float"),
            ("AS_RAW_BaseQRankSum", "1", "String"),
            ("AS_RAW_MQ", "1", "String"),
            ("AS_RAW_MQRankSum", "1", "String"),
            ("AS_RAW_ReadPosRankSum", "1", "String"),
            ("AS_SB_TABLE", "1", "String"),
            ("BaseQRankSum", "1", "Float"),
            ("DP", "1", "Integer"),
            ("END", "1", "Integer"),
            ("ExcessHet", "1", "Float"),
            ("InbreedingCoeff", "1", "Float"),
            ("MLEAC", "A", "Integer"),
            ("MLEAF", "A", "Float"),
            ("MQRankSum", "1", "Float"),
            ("RAW_MQandDP", "2", "Integer"),
            ("ReadPosRankSum", "1", "Float"),
        ] {
            text.push_str(&format!(
                "##INFO=<ID={id},Number={number},Type={kind},Description=\"d\">\n"
            ));
        }
        text.push_str("##contig=<ID=chr20,length=64444167>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");
        text
    }

    /// The columns of a line from FORMAT on.
    fn columns(line: &str) -> Option<&str> {
        line.splitn(9, '\t').nth(8)
    }

    #[test]
    fn contigs_are_merged_into_arrays_as_the_library_does() {
        let vid = |lengths: &[(&str, i64)]| {
            let contigs = lengths.iter().map(|(name, length)| Contig {
                name: name.to_string(),
                length: *length,
                offset: 0,
            });
            let mut vid = VidMap {
                fields: Vec::new(),
                contigs: contigs.collect(),
            };
            vid.retain_contigs(|name| name != "unused");
            vid
        };
        let two = vid(&[("chr20", 64444167), ("unused", 7), ("chr21", 46709983)]);
        assert_eq!(two.contigs[1].offset, 64444167);
        assert_eq!(two.coalesce(1), [(0, 111154150)]);
        assert_eq!(two.coalesce(2), [(0, 64444166), (64444167, 111154150)]);
        // Each contig fills an array, and a last one is left with nothing.
        let three = vid(&[("a", 100), ("b", 100), ("c", 100)]);
        let arrays = [(0, 99), (100, 199), (200, 299), (300, 300)];
        assert_eq!(three.coalesce(3), arrays);
    }

    /// Columns that come back soon, late or changed by a byte.
    #[test]
    fn a_kept_column_is_the_one_compressed() {
        let column = |k: usize| vec![(k % 251) as u8; 100 + k % 90];
        for k in (0..70).chain([69, 69, 3, 10, 10]).chain(0..70) {
            assert_eq!(
                deflate_column(&column(k)),
                zlib_deflate(&column(k), 15),
                "{k}"
            );
        }
        let mut changed = column(69);
        changed[99] ^= 1;
        assert_eq!(deflate_column(&changed), zlib_deflate(&changed, 15));
        assert_eq!(deflate_column(&[]), zlib_deflate(&[], 15));
    }

    /// A plain line's cell made from its text is the decoded record's cell; a line the plain path
    /// leaves goes to the decoder. Each case is a one-character change to a plain line.
    #[test]
    fn a_plain_lines_cell_is_its_decoded_records_cell() {
        let header = gvcf_header();
        let file = htsjdk_vcf::reader::read_vcf(&header).expect("the header");
        let vid = vid_map(&file.header.lines).expect("a vid map");
        let schema = Schema::new(&vid, &file.header.lines).expect("a schema");
        let plain = schema.plain_cells().expect("plain lines have cells");
        let mut packer = Packer::new(&schema);
        let line = "chr20\t60013\t.\tC\t<NON_REF>\t.\t.\tEND=60051\tGT:DP:GQ:MIN_DP:PL\t0/0:5:12:4:0,12,129";
        let mut lines = vec![line.to_string()];
        for (at, _) in line.char_indices() {
            for replacement in [
                "",
                "0",
                "1",
                "9",
                ".",
                ",",
                ":",
                "\t",
                "a",
                "N",
                "-",
                "|",
                "999999999",
            ] {
                lines.push(format!("{}{replacement}{}", &line[..at], &line[at + 1..]));
            }
        }
        let mut taken = 0;
        for line in &lines {
            let Some(fast) = plain.cell(&mut packer, line, "chr20", 3, 1000) else {
                continue;
            };
            taken += 1;
            let decoded = htsjdk_vcf::reader::read_vcf(&format!("{header}{line}\n"))
                .unwrap_or_else(|failure| panic!("{line}: {}", failure.error.message()));
            let slow = schema
                .cell(&mut packer, &decoded.records[0], columns(line), 3, 1000)
                .unwrap_or_else(|reason| panic!("{line}: {reason}"));
            assert_eq!(
                (fast.row, fast.column, fast.end, &*fast.attributes),
                (slow.row, slow.column, slow.end, &*slow.attributes),
                "{line}"
            );
        }
        assert!(taken > 40, "{taken}");
    }

    /// Every plain line of a real GVCF (`GATK_RS_GVCF`, block compressed) has its decoded
    /// record's cell.
    #[test]
    #[ignore]
    fn every_plain_line_of_a_gvcf_has_its_decoded_records_cell() {
        use std::io::BufRead;
        let path = std::env::var("GATK_RS_GVCF").expect("GATK_RS_GVCF");
        let file = std::fs::File::open(path).expect("the GVCF");
        let reader = std::io::BufReader::new(htsjdk_bgzf::read::BgzfReader::new(file));
        let mut header = String::new();
        let mut lines = reader.lines();
        for line in lines.by_ref() {
            let line = line.expect("a line");
            header.push_str(&line);
            header.push('\n');
            if line.starts_with("#CHROM") {
                break;
            }
        }
        let file = htsjdk_vcf::reader::read_vcf(&header).expect("the header");
        let vid = vid_map(&file.header.lines).expect("a vid map");
        let schema = Schema::new(&vid, &file.header.lines).expect("a schema");
        let plain = schema.plain_cells().expect("plain lines have cells");
        let mut packer = Packer::new(&schema);
        let header_record = &file.header;
        let info_types = htsjdk_vcf::record_parse::InfoTypes::new(header_record);
        let (mut taken, mut all) = (0, 0);
        for (number, line) in lines.enumerate() {
            let line = line.expect("a line");
            all += 1;
            let contig = line.split('\t').next().unwrap_or("");
            let Some(fast) = plain.cell(&mut packer, &line, contig, 0, 0) else {
                continue;
            };
            taken += 1;
            let decoded = htsjdk_vcf::record_parse::decode_line_with(
                &line,
                header_record,
                &info_types,
                number,
                file.codec_version,
            )
            .expect("a record")
            .expect("a record line");
            let slow = schema
                .cell(&mut packer, &decoded.variant, columns(&line), 0, 0)
                .expect("a cell");
            assert_eq!(
                (fast.column, fast.end, &*fast.attributes),
                (slow.column, slow.end, &*slow.attributes),
                "{line}"
            );
        }
        eprintln!("{taken} plain lines of {all}");
    }

    #[test]
    fn a_tuple_field_keeps_each_row_the_same_length() {
        let parsed = parse_multi_d(
            "AS_RAW_BaseQRankSum",
            "|0.5,1,1.5|",
            &[CellType::Float32, CellType::Int32],
            1,
            |_| false,
        )
        .unwrap();
        // Empty, then a row of two pairs' worth, then empty, each empty row holding one missing.
        let floats = &parsed[0];
        assert_eq!(u64::from_le_bytes(floats[0..8].try_into().unwrap()), 16);
        assert_eq!(
            u32::from_le_bytes(floats[8..12].try_into().unwrap()),
            BCF_FLOAT_MISSING
        );
    }

    #[test]
    fn a_comma_list_is_joined_back_with_its_commas() {
        let vc = VariantContext::new(
            "chr1",
            1,
            vec![htsjdk_vcf::allele::Allele::from_str("A", true).unwrap()],
        );
        let encoded = encode_site(
            "AS_SB_TABLE",
            Some(&Value::List(vec![
                Value::Str("1".into()),
                Value::Str("2|3".into()),
                Value::Str("4".into()),
            ])),
            LineType::String,
            &Cardinality::Fixed(1),
            &vc,
        )
        .unwrap();
        assert_eq!(encoded, Encoded::Text("1,2|3,4".to_string()));
    }

    #[test]
    fn a_whole_int_is_kept_where_a_query_adds_nothing_up() {
        let whole = parse_multi_d("X", "7|9", &[CellType::Int32], 3, |_| false).unwrap();
        assert_eq!(
            whole[0][8..16],
            [7i32.to_le_bytes(), 9i32.to_le_bytes()].concat()
        );
        let shares = parse_multi_d("X", "7|9", &[CellType::Int32], 3, |_| true).unwrap();
        assert_eq!(
            shares[0][8..16],
            [3i32.to_le_bytes(), 3i32.to_le_bytes()].concat()
        );
    }

    #[test]
    fn a_text_this_port_does_not_read_is_refused_by_its_words() {
        assert_eq!(strtof_plain("1e2"), Some(100.0));
        assert_eq!(strtof_plain("inf"), None);
        for text in ["0x1", "nan(1)", "infinite"] {
            assert!(info_float("X", text).is_err(), "{text}");
        }
        assert_eq!(info_float("X", "1.5é"), Ok(Some(1.5)));
        let vc = VariantContext::new("chr1", 5, Vec::new());
        let columns = SampleColumns::new(Some("GT:XI\t0/1:x"));
        let refused = columns.encode("XI", LineType::Integer, &Cardinality::Unbounded, &vc);
        let words = "the record at chr1:5 has \"x\" in its XI, for which the reference leaves the \
                     record out of the workspace and says nothing.";
        assert_eq!(refused, Err(words.to_string()));
    }

    #[test]
    fn a_stored_schema_is_known_whatever_its_path() {
        let file = htsjdk_vcf::reader::read_vcf(&gvcf_header()).expect("a header");
        let vid = vid_map(&file.header.lines).expect("a vid map");
        let schema = Schema::new(&vid, &file.header.lines).expect("a schema");
        let stored = schema.serialize("/some/where");
        assert!(schema.is_that_of(&stored));
        assert!(!schema.is_that_of(&stored[..stored.len() - 1]));
        assert!(!schema.is_that_of(&[]));
        let mut of_a_workspace = stored;
        of_a_workspace[4] = 1;
        assert!(!schema.is_that_of(&of_a_workspace));
    }

    #[test]
    fn the_variant_types_are_htslibs() {
        assert_eq!(variant_type(b"AT", b"A"), VariantType::Indel);
        assert_eq!(variant_type(b"A", b"*"), VariantType::SpanningDeletion);
        assert_eq!(variant_type(b"A", b"<NON_REF>"), VariantType::NonRef);
        assert_eq!(variant_type(b"AT", b"CG"), VariantType::Other);
    }
}
