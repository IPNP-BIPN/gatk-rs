//! A GenomicsDB workspace read back as GATK 4.7.0.0 reads it: `GenomicsDBFeatureReader` over
//! `GenomicsDBQueryStream` with the VCF codec, which is GenomicsDB 1.5.5's
//! `GenomicsDBBCFGenerator` writing VCF text through htslib.
//!
//! The text is the composition of three native stages, each named after the code it stands for:
//! `VariantQueryProcessor::scan_and_operate` cuts the cells of an array into gVCF intervals,
//! `BroadCombinedGVCFOperator::operate` merges the calls of an interval into one record, and
//! htslib's `vcf_format` prints it. Where the native code leans on `std::unordered_set` or
//! `std::unordered_map`, the iteration order of libstdc++ (GCC 7) is reproduced, since it decides
//! the order of IDs and of the histogram annotations. What this port has not measured is refused
//! with a reason rather than guessed at.

use std::collections::VecDeque;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use serde_json::Value as Json;

use crate::gvcf_blocks::ReferenceBase;

/// What the reference does that this port does not carry, in a sentence.
pub type Reason = String;

const NULL_INT32: i32 = i32::MAX;
const NULL_FLOAT32: u32 = 0x7f7f_ffff;
const NULL_CHAR: u8 = 0x7f;
const INT32_MISSING: i32 = i32::MIN;
const INT32_VECTOR_END: i32 = i32::MIN + 1;
const INT64_MISSING: i64 = i64::MIN;
const INT64_VECTOR_END: i64 = i64::MIN + 1;
const FLOAT_MISSING: u32 = 0x7f80_0001;
const FLOAT_VECTOR_END: u32 = 0x7f80_0002;
const STR_MISSING: u8 = 0x07;
const STR_VECTOR_END: u8 = 0;

/// `GenomicsDBExportConfiguration` as `GATKGenomicsDBUtils.createExportConfiguration` fills it.
#[derive(Debug, Clone, Copy)]
pub struct ExportOptions {
    pub produce_gt: bool,
    pub max_diploid_alt_alleles: u32,
    pub max_genotype_count: u32,
    /// `Some(samples)`: a record whose line
    /// [`is_plain_reference_block`](crate::reference_confidence_merger::is_plain_reference_block)
    /// takes for that many samples is not written, for a reader that would pass over it.
    pub drop_plain_reference_blocks: Option<usize>,
}

// ---------------------------------------------------------------------------------------------
// The vid mapper
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq)]
enum Elem {
    Int,
    Float,
    Char,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Len {
    Fixed(usize),
    Var,
    A,
    R,
    G,
    P,
    PP,
}

impl Len {
    fn allele_dependent(self) -> bool {
        matches!(self, Len::A | Len::R | Len::G)
    }

    fn ploidy(self, elements: usize) -> usize {
        if self == Len::PP {
            elements.div_ceil(2)
        } else {
            elements
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Op {
    None,
    Unknown,
    Sum,
    Mean,
    Median,
    Dp,
    Concatenate,
    ElementWiseSum,
    HistogramSum,
    MoveToFormat,
}

impl Op {
    fn is_sum(self) -> bool {
        matches!(
            self,
            Op::Sum | Op::Dp | Op::ElementWiseSum | Op::HistogramSum
        )
    }
}

/// A `FieldInfo` of the flattened table `VidMapper` builds from `vidmap.json`.
#[derive(Debug, Clone)]
struct VidField {
    name: String,
    vcf_name: String,
    info: bool,
    format: bool,
    filter: bool,
    types: Vec<Elem>,
    lengths: Vec<Len>,
    delimiters: Vec<u8>,
    op: Op,
    remap_missing_with_non_ref: bool,
    parent: Option<usize>,
    tuple_index: usize,
}

impl VidField {
    fn elem(&self) -> Elem {
        self.types[0]
    }

    fn len(&self) -> Len {
        self.lengths[0]
    }

    fn two_dimensional(&self) -> bool {
        self.lengths.len() > 1
    }

    fn multi(&self) -> bool {
        self.types.len() > 1 || self.two_dimensional()
    }

    fn delimiter(&self, dimension: usize) -> u8 {
        self.delimiters
            .get(dimension)
            .copied()
            .unwrap_or(if dimension == 0 { b'|' } else { b',' })
    }
}

/// The `KnownVariantFieldsEnum` values the operator distinguishes.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Known {
    End,
    Ref,
    Alt,
    Id,
    Qual,
    Filter,
    Dp,
    DpFormat,
    MinDp,
    Gq,
    Pl,
    Gt,
    Other,
    None,
}

fn known(name: &str) -> Known {
    match name {
        "END" => Known::End,
        "REF" => Known::Ref,
        "ALT" => Known::Alt,
        "ID" => Known::Id,
        "QUAL" => Known::Qual,
        "FILTER" => Known::Filter,
        "DP" => Known::Dp,
        "DP_FORMAT" => Known::DpFormat,
        "MIN_DP" => Known::MinDp,
        "GQ" => Known::Gq,
        "PL" => Known::Pl,
        "GT" => Known::Gt,
        "BaseQRankSum" | "ClippingRankSum" | "MQRankSum" | "ReadPosRankSum" | "MQ" | "RAW_MQ"
        | "MQ0" | "SB" | "AD" | "AF" | "AN" | "AC" | "PS" | "PGT" | "PID" | "ExcessHet" => {
            Known::Other
        }
        _ => Known::None,
    }
}

/// `KnownFieldInfo`'s combine operation for a known field without one in the JSON.
fn known_op(name: &str) -> Op {
    match name {
        "BaseQRankSum" | "ClippingRankSum" | "MQRankSum" | "ReadPosRankSum" | "MQ" | "MQ0"
        | "ExcessHet" => Op::Median,
        "RAW_MQ" => Op::Sum,
        "DP" => Op::Dp,
        _ => Op::Unknown,
    }
}

/// `is_VCF_field_combine_operation_sum` of a field whose combine operation in the JSON is `combine`.
pub(crate) fn is_summed(name: &str, combine: Option<&str>) -> Result<bool, Reason> {
    Ok(combine.map_or(Ok(known_op(name)), parse_op)?.is_sum())
}

/// `KnownFieldInfo`'s length for a known field without one in the JSON.
fn known_len(name: &str) -> Len {
    match name {
        "AD" => Len::R,
        "PL" => Len::G,
        "GT" => Len::PP,
        "AF" | "AC" | "MLEAC" | "MLEAF" => Len::A,
        "SB" => Len::Fixed(4),
        "PGT" | "PID" | "REF" | "ALT" | "ID" | "FILTER" => Len::Var,
        _ => Len::Fixed(1),
    }
}

fn json_i64(value: &Json) -> Option<i64> {
    match value {
        Json::Number(number) => number.as_i64(),
        Json::String(text) => text.parse().ok(),
        _ => None,
    }
}

fn parse_elem(name: &str) -> Result<Elem, Reason> {
    match name {
        "int" | "Integer" => Ok(Elem::Int),
        "float" | "Float" => Ok(Elem::Float),
        "char" | "String" | "Flag" => Ok(Elem::Char),
        other => Err(format!(
            "the vid map has a field of type {other}, which this port's GenomicsDB reader does not read."
        )),
    }
}

fn parse_len(value: &Json) -> Result<Len, Reason> {
    let text = match value {
        Json::Object(map) => map
            .get("variable_length_descriptor")
            .and_then(Json::as_str)
            .map(str::to_string)
            .or_else(|| {
                map.get("fixed_length")
                    .and_then(json_i64)
                    .map(|n| n.to_string())
            }),
        Json::String(text) => Some(text.clone()),
        Json::Number(number) => Some(number.to_string()),
        _ => None,
    };
    match text.as_deref() {
        // `var` is what the importer gives a String, `VAR` a `Number=.` of any other type.
        Some("var" | "VAR") => Ok(Len::Var),
        Some("A") => Ok(Len::A),
        Some("R") => Ok(Len::R),
        Some("G") => Ok(Len::G),
        Some("P") => Ok(Len::P),
        Some("PP") => Ok(Len::PP),
        Some(other) => other.parse().map(Len::Fixed).map_err(|_| {
            format!("the vid map has a length {other}, which this port's GenomicsDB reader does not read.")
        }),
        None => Err("the vid map has a length this port's GenomicsDB reader does not read.".to_string()),
    }
}

fn parse_op(name: &str) -> Result<Op, Reason> {
    match name {
        "none" => Ok(Op::None),
        "sum" => Ok(Op::Sum),
        "mean" => Ok(Op::Mean),
        "median" => Ok(Op::Median),
        "move_to_FORMAT" => Ok(Op::MoveToFormat),
        "element_wise_sum" | "elementwise_sum" => Ok(Op::ElementWiseSum),
        "concatenate" => Ok(Op::Concatenate),
        "histogram_sum" => Ok(Op::HistogramSum),
        other => Err(format!(
            "the vid map combines a field with {other}, which this port's GenomicsDB reader does not read."
        )),
    }
}

/// `VidMapper::parse_vidmap_json` with `flatten_field` and `add_mandatory_fields`.
fn vid_fields(json: &Json) -> Result<Vec<VidField>, Reason> {
    let mut fields: Vec<VidField> = Vec::new();
    let entries = json
        .get("fields")
        .and_then(Json::as_array)
        .ok_or("the workspace's vidmap.json has no fields.")?;
    for entry in entries {
        let name = entry
            .get("name")
            .and_then(Json::as_str)
            .ok_or("the workspace's vidmap.json has a field without a name.")?
            .to_string();
        let classes: Vec<&str> = entry
            .get("vcf_field_class")
            .and_then(Json::as_array)
            .map(|classes| classes.iter().filter_map(Json::as_str).collect())
            .unwrap_or_default();
        let types = match entry.get("type") {
            Some(Json::Array(types)) => types
                .iter()
                .map(|t| parse_elem(t.as_str().unwrap_or("")))
                .collect::<Result<Vec<_>, _>>()?,
            Some(Json::String(text)) => vec![parse_elem(text)?],
            _ => return Err(format!("vid field {name} has no type this port reads.")),
        };
        let lengths = match entry.get("length") {
            Some(Json::Array(items)) => {
                items.iter().map(parse_len).collect::<Result<Vec<_>, _>>()?
            }
            Some(other) => vec![parse_len(other)?],
            None => vec![known_len(&name)],
        };
        let delimiters = match entry.get("vcf_delimiter") {
            Some(Json::Array(items)) => items
                .iter()
                .filter_map(|item| item.as_str().and_then(|text| text.bytes().next()))
                .collect(),
            Some(Json::String(text)) => text.bytes().take(1).collect(),
            _ => Vec::new(),
        };
        let op = match entry
            .get("VCF_field_combine_operation")
            .and_then(Json::as_str)
        {
            Some(text) => parse_op(text)?,
            None => known_op(&name),
        };
        let vcf_name = entry
            .get("vcf_name")
            .and_then(Json::as_str)
            .map(str::to_string)
            .unwrap_or_else(|| name.clone());
        let original = VidField {
            name,
            vcf_name,
            info: classes.contains(&"INFO"),
            format: classes.contains(&"FORMAT"),
            filter: classes.contains(&"FILTER"),
            types,
            lengths,
            delimiters,
            op,
            remap_missing_with_non_ref: !entry
                .get("disable_remap_missing_with_non_ref")
                .and_then(Json::as_bool)
                .unwrap_or(false),
            parent: None,
            tuple_index: 0,
        };
        let original_index = fields.len();
        let both = original.info && original.format;
        fields.push(original.clone());
        let mut format_index = original_index;
        if both {
            fields[original_index].format = false;
            let mut copy = original.clone();
            copy.name.push_str("_FORMAT");
            copy.info = false;
            copy.op = Op::Unknown;
            format_index = fields.len();
            fields.push(copy);
        }
        if original.types.len() > 1 {
            for parent in std::iter::once(original_index).chain(both.then_some(format_index)) {
                for (element, &kind) in original.types.iter().enumerate() {
                    let mut copy = fields[parent].clone();
                    copy.name = format!("{}_tuple_element_{element}", fields[parent].name);
                    copy.types = vec![kind];
                    copy.parent = Some(parent);
                    copy.tuple_index = element;
                    fields.push(copy);
                }
            }
        }
    }
    for (name, elem, len) in [
        ("END", Elem::Int, Len::Fixed(1)),
        ("REF", Elem::Char, Len::Var),
        ("ALT", Elem::Char, Len::Var),
        ("QUAL", Elem::Float, Len::Fixed(1)),
        ("FILTER", Elem::Int, Len::Var),
    ] {
        if !fields.iter().any(|field| field.name == name) {
            fields.push(VidField {
                name: name.to_string(),
                vcf_name: name.to_string(),
                info: false,
                format: false,
                filter: false,
                types: vec![elem],
                lengths: vec![len],
                delimiters: Vec::new(),
                op: Op::Unknown,
                remap_missing_with_non_ref: true,
                parent: None,
                tuple_index: 0,
            });
        }
    }
    Ok(fields)
}

// ---------------------------------------------------------------------------------------------
// The workspace and its arrays
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct WorkspaceContig {
    name: String,
    length: i64,
    offset: i64,
}

/// What one array directory holds of one contig: the whole of the array when `GenomicsDBImport`
/// named it `contig$start$end`, one contig of several under `--merge-contigs-into-num-partitions`.
#[derive(Debug, Clone)]
pub struct ArrayDir {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    path: PathBuf,
}

impl ArrayDir {
    pub fn path(&self) -> &Path {
        &self.path
    }
}

/// `GenomicsDBUtils.getArrayColumnBounds`: the array's `genomicsdb_column_bounds.json`.
pub fn column_bounds(array: &Path) -> Option<(i64, i64)> {
    let path = array.join("genomicsdb_meta_dir/genomicsdb_column_bounds.json");
    let bounds: Json = serde_json::from_str(&fs::read_to_string(path).ok()?).ok()?;
    let column = |key: &str| bounds.get(key).and_then(json_i64);
    Some((column("min_column")?, column("max_column")?))
}

/// What `createExportConfiguration` points the native library at.
#[derive(Debug)]
pub struct Workspace {
    fields: Vec<VidField>,
    contigs: Vec<WorkspaceContig>,
    samples: Vec<String>,
    header_lines: Vec<String>,
    arrays: Vec<ArrayDir>,
}

impl Workspace {
    /// The workspace at `path`: its vid map, callsets, merged header and arrays, the arrays in
    /// `ChrArrayFolderComparator` order.
    pub fn open(path: &Path) -> Result<Workspace, Reason> {
        let read_json = |name: &str| -> Result<Json, Reason> {
            let text = fs::read_to_string(path.join(name))
                .map_err(|_| format!("the workspace has no readable {name}."))?;
            serde_json::from_str(&text).map_err(|_| format!("the workspace's {name} is not JSON."))
        };
        let vid = read_json("vidmap.json")?;
        let fields = vid_fields(&vid)?;
        let mut contigs = Vec::new();
        for contig in vid
            .get("contigs")
            .and_then(Json::as_array)
            .into_iter()
            .flatten()
        {
            let name = contig.get("name").and_then(Json::as_str);
            let length = contig.get("length").and_then(json_i64);
            let offset = contig.get("tiledb_column_offset").and_then(json_i64);
            match (name, length, offset) {
                (Some(name), Some(length), Some(offset)) => contigs.push(WorkspaceContig {
                    name: name.to_string(),
                    length,
                    offset,
                }),
                _ => {
                    return Err(
                        "the workspace's vidmap.json has a contig this port does not read.".into(),
                    )
                }
            }
        }

        let callsets = read_json("callset.json")?;
        let mut rows: Vec<(i64, String)> = Vec::new();
        for callset in callsets
            .get("callsets")
            .and_then(Json::as_array)
            .ok_or("the workspace's callset.json has no callsets.")?
        {
            let name = callset.get("sample_name").and_then(Json::as_str);
            let row = callset.get("row_idx").and_then(json_i64);
            match (name, row) {
                (Some(name), Some(row)) => rows.push((row, name.to_string())),
                _ => {
                    return Err(
                        "the workspace's callset.json has a callset this port does not read."
                            .into(),
                    )
                }
            }
        }
        rows.sort();
        if rows
            .iter()
            .enumerate()
            .any(|(index, (row, _))| *row != index as i64)
        {
            return Err(
                "the workspace's callsets do not fill rows 0 to n-1, which this port's GenomicsDB \
                 reader has not measured."
                    .into(),
            );
        }
        let samples = rows.into_iter().map(|(_, name)| name).collect();

        let header = fs::read_to_string(path.join("vcfheader.vcf"))
            .map_err(|_| "the workspace has no readable vcfheader.vcf.".to_string())?;
        let header_lines = header
            .lines()
            .filter(|line| line.starts_with("##"))
            .map(str::to_string)
            .collect();

        let mut arrays = Vec::new();
        let entries =
            fs::read_dir(path).map_err(|_| "the workspace cannot be listed.".to_string())?;
        for entry in entries.flatten() {
            let array_path = entry.path();
            if !array_path.join("__array_schema.tdb").is_file() {
                continue;
            }
            let name = entry.file_name().to_string_lossy().to_string();
            let mut parts = name.rsplitn(3, '$');
            let end = parts.next().and_then(|text| text.parse::<i64>().ok());
            let start = parts.next().and_then(|text| text.parse::<i64>().ok());
            let contig = parts.next();
            match (contig, start, end) {
                (Some(contig), Some(start), Some(end)) => arrays.push((
                    (contig.to_string(), start),
                    ArrayDir {
                        contig: contig.to_string(),
                        start,
                        end,
                        path: array_path,
                    },
                )),
                _ => {
                    // `checkVidIfContigStartsWithinColumnBounds`.
                    let (min, max) = column_bounds(&array_path).ok_or_else(|| {
                        format!("the workspace's array {name} has no column bounds.")
                    })?;
                    for contig in contigs
                        .iter()
                        .filter(|contig| min <= contig.offset && contig.offset < max)
                    {
                        arrays.push((
                            (String::new(), min),
                            ArrayDir {
                                contig: contig.name.clone(),
                                start: 1,
                                end: contig.length,
                                path: array_path.clone(),
                            },
                        ));
                    }
                }
            }
        }
        // `ChrArrayFolderComparator`, for which an array of merged contigs is on no contig.
        arrays.sort_by(|(a, _), (b, _)| a.cmp(b));
        let arrays = arrays.into_iter().map(|(_, array)| array).collect();
        Ok(Workspace {
            fields,
            contigs,
            samples,
            header_lines,
            arrays,
        })
    }

    pub fn arrays(&self) -> &[ArrayDir] {
        &self.arrays
    }

    fn contig(&self, name: &str) -> Result<&WorkspaceContig, Reason> {
        self.contigs
            .iter()
            .find(|contig| contig.name == name)
            .ok_or_else(|| format!("contig {name} is not in the workspace's vid map."))
    }

    fn field(&self, name: &str) -> Option<usize> {
        self.fields.iter().position(|field| field.name == name)
    }

    /// The text of one `GenomicsDBQueryStream` over `array`, from contig position `begin` to
    /// `end`, both 1-based and inclusive: the header when `header` is set, then the records.
    pub fn stream(
        &self,
        array: &ArrayDir,
        begin: i64,
        end: i64,
        options: &ExportOptions,
        reference: &mut dyn ReferenceBase,
        out: &mut String,
    ) -> Result<(), Reason> {
        self.stream_with(array, begin, end, options, reference, out, &mut |_| Ok(()))
    }

    /// [`stream`](Self::stream), with `flush` handed `out` whenever it holds a megabyte or more
    /// of whole records, to take them away; `out` is never read back, so what is taken is final.
    /// The cells are read a tile at a time, never the whole array.
    #[allow(clippy::too_many_arguments)]
    pub fn stream_with(
        &self,
        array: &ArrayDir,
        begin: i64,
        end: i64,
        options: &ExportOptions,
        reference: &mut dyn ReferenceBase,
        out: &mut String,
        flush: &mut dyn FnMut(&mut String) -> Result<(), Reason>,
    ) -> Result<(), Reason> {
        let (schema, capacity) = read_schema(&array.path.join("__array_schema.tdb"))?;
        let config = QueryConfig::new(self, &schema)?;
        let contig = self.contig(&array.contig)?;
        let column_begin = contig.offset + begin - 1;
        let fragments = fragments(&array.path)?;
        let starts = piece_starts(&fragments, schema.len(), column_begin, None)?;
        let mut cells = Cells::open(&fragments, &schema, &config, &starts[0], capacity)?;
        let column_end = contig.offset + end.min(contig.length) - 1;
        let mut operator = Operator::new(self, &config, options, contig, reference);
        scan(
            &config,
            &mut cells,
            self.samples.len(),
            column_begin,
            column_end,
            &mut operator,
            out,
            flush,
        )
    }

    /// [`stream_with`](Self::stream_with) on `threads` threads, each with a reference of its own:
    /// the same text, a megabyte or so of it handed over at a time.
    ///
    /// The array is cut at tiles into pieces. Each is scanned from the calls over its first column,
    /// which GenomicsDB finds for a query that begins there; when they are not the calls the piece
    /// before it leaves, the piece is scanned again from those. How many pieces there were, and how
    /// many of them were scanned again.
    #[allow(clippy::too_many_arguments)]
    pub fn stream_on<R: ReferenceBase + Send>(
        &self,
        threads: usize,
        array: &ArrayDir,
        begin: i64,
        end: i64,
        options: &ExportOptions,
        reference: impl Fn() -> Result<R, Reason> + Sync,
        flush: &mut dyn FnMut(&mut String) -> Result<(), Reason>,
    ) -> Result<(usize, usize), Reason> {
        // A piece also reads on until it has seen every sample.
        let piece = (16 * self.samples.len()).max(16_384);
        let mut own = reference()?;
        let (schema, capacity) = read_schema(&array.path.join("__array_schema.tdb"))?;
        let config = QueryConfig::new(self, &schema)?;
        let contig = self.contig(&array.contig)?;
        let column_begin = contig.offset + begin - 1;
        let column_end = contig.offset + end.min(contig.length) - 1;
        let fragments = fragments(&array.path)?;
        // The other fragments' cells between two cuts of the first count for the piece too.
        let tiles = (piece / fragments.len().max(1)).div_ceil(capacity as usize);
        let every = (threads > 1).then_some((tiles.max(1), column_end));
        let starts = piece_starts(&fragments, schema.len(), column_begin, every)?;
        let rows = self.samples.len();
        if starts.len() < 2 {
            let mut cells = Cells::open(&fragments, &schema, &config, &starts[0], capacity)?;
            let mut operator = Operator::new(self, &config, options, contig, &mut own);
            let mut out = String::new();
            scan(
                &config,
                &mut cells,
                rows,
                column_begin,
                column_end,
                &mut operator,
                &mut out,
                flush,
            )?;
            return Ok((1, 0));
        }
        let cuts: Vec<_> = starts.iter().map(|_| OnceLock::new()).collect();
        // The first column of a piece, but the first's: `None` for one with no place to cut at,
        // which the piece before it takes in.
        let cut = |number: usize| -> Result<Option<i64>, Reason> {
            let made =
                cuts[number].get_or_init(|| cut_column(&fragments[0], &schema, &starts[number][0]));
            made.clone()
        };
        let span = |number: usize| -> Result<Option<(i64, i64)>, Reason> {
            let first = match number {
                0 => Some(column_begin),
                _ => cut(number)?.filter(|first| *first <= column_end),
            };
            let Some(first) = first else { return Ok(None) };
            for later in number + 1..starts.len() {
                if let Some(next) = cut(later)? {
                    return Ok(Some((first, column_end.min(next - 1))));
                }
            }
            Ok(Some((first, column_end)))
        };
        // The files and the references the pieces before are done with.
        let (readers, references) = (Mutex::new(Vec::new()), Mutex::new(Vec::new()));
        let cells_from = |number: usize| -> Result<Cells, Reason> {
            let left = readers.lock().expect("a push").pop();
            let start = &starts[number];
            match left {
                Some(cells) => {
                    let mut cells: Cells = cells;
                    cells.seek(start, capacity)?;
                    Ok(cells)
                }
                None => Cells::open(&fragments, &schema, &config, start, capacity),
            }
        };
        let work = |number: usize| -> Result<Option<Piece>, Reason> {
            let Some((first, last)) = span(number)? else {
                return Ok(None);
            };
            let mut cells = cells_from(number)?;
            let mut spare = Vec::new();
            let start = match number {
                0 => Some(start_of_query(
                    &config, &mut cells, rows, first, &mut spare,
                )?),
                _ => start_of_piece(&config, &mut cells, rows, first, piece, &mut spare)?,
            };
            let Some(start) = start else {
                return Err("a sample has no cell for long.".into());
            };
            let left = references.lock().expect("a push").pop();
            let mut bases = left.map_or_else(&reference, Ok)?;
            let mut operator = Operator::new(self, &config, options, contig, &mut bases);
            let mut before = start.calls.clone();
            operator.handle_deletions(&mut before, first);
            let from = first + i64::from(number == 0);
            let mut text = String::new();
            let after = scan_from(
                &config,
                &mut cells,
                start,
                from,
                last,
                &mut operator,
                &mut spare,
                &mut text,
                &mut |_| Ok(()),
            )?;
            readers.lock().expect("a push").push(cells);
            references.lock().expect("a push").push(bases);
            Ok(Some(Piece {
                before,
                text,
                after,
            }))
        };
        // The calls the pieces so far leave, over the next one's first column.
        let mut standing: Vec<Call> = Vec::new();
        let (mut number, mut again) = (0, 0);
        crate::in_order::each_in_order(threads, 0..starts.len(), work, |made| {
            let at = number;
            number += 1;
            let mut operator = Operator::new(self, &config, options, contig, &mut own);
            if let Ok(None) = made {
                return Ok(());
            }
            let Some((first, last)) = span(at)? else {
                return Ok(());
            };
            // What makes these calls spanning deletions is the same whenever it is done.
            operator.handle_deletions(&mut standing, first);
            match made {
                Ok(Some(mut made)) if at == 0 || same_calls(&made.before, &standing) => {
                    standing = made.after;
                    flush(&mut made.text)
                }
                _ => {
                    again += 1;
                    let mut cells = cells_from(at)?;
                    let mut spare = Vec::new();
                    let start = match at {
                        0 => start_of_query(&config, &mut cells, rows, first, &mut spare)?,
                        _ => Start {
                            calls: std::mem::take(&mut standing),
                            current: first,
                            ahead: VecDeque::new(),
                        },
                    };
                    let from = first + i64::from(at == 0);
                    standing = scan_from(
                        &config,
                        &mut cells,
                        start,
                        from,
                        last,
                        &mut operator,
                        &mut spare,
                        &mut String::new(),
                        flush,
                    )?;
                    readers.lock().expect("a push").push(cells);
                    Ok(())
                }
            }
        })?;
        Ok((number, again))
    }

    /// The header `BroadCombinedGVCFOperator`'s constructor leaves in the template, as htslib
    /// prints it, `#CHROM` line included.
    pub fn header(&self) -> Result<String, Reason> {
        let array = self.arrays.first().ok_or("the workspace has no arrays.")?;
        let (schema, _) = read_schema(&array.path.join("__array_schema.tdb"))?;
        let config = QueryConfig::new(self, &schema)?;
        let mut lines: Vec<String> = Vec::new();
        let fileformat = self
            .header_lines
            .iter()
            .find(|line| line.starts_with("##fileformat="))
            .cloned()
            .unwrap_or_else(|| "##fileformat=VCFv4.2".to_string());
        lines.push(fileformat);
        lines.push("##FILTER=<ID=PASS,Description=\"All filters passed\">".to_string());
        for line in &self.header_lines {
            if line.starts_with("##fileformat=") || header_id(line) == Some(("FILTER", "PASS")) {
                continue;
            }
            lines.push(line.clone());
        }
        for slot in &config.slots {
            let field = &self.fields[slot.vid];
            if config.info_vector(slot) && !matches!(field.op, Op::None | Op::Unknown) {
                self.add_if_missing(&mut lines, &field.vcf_name, "INFO");
            }
            if config.format_vector(slot) {
                if field.format || field.op == Op::MoveToFormat {
                    self.add_if_missing(&mut lines, &field.vcf_name, "FORMAT");
                } else {
                    self.add_if_missing(&mut lines, "DP", "INFO");
                }
            }
        }
        if config.slots.iter().any(|slot| slot.known == Known::Filter) {
            for field in self.fields.iter().filter(|field| field.filter) {
                self.add_if_missing(&mut lines, &field.vcf_name, "FILTER");
            }
        }
        for contig in &self.contigs {
            if !lines
                .iter()
                .any(|line| header_id(line) == Some(("contig", &contig.name)))
            {
                lines.push(format!(
                    "##contig=<ID={},length={}>",
                    contig.name, contig.length
                ));
            }
        }
        let mut text = String::new();
        for line in lines {
            text.push_str(&line);
            text.push('\n');
        }
        text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for sample in &self.samples {
            text.push('\t');
            text.push_str(sample);
        }
        text.push('\n');
        Ok(text)
    }

    /// `VCFAdapter::add_field_to_hdr_if_missing`.
    fn add_if_missing(&self, lines: &mut Vec<String>, name: &str, kind: &str) {
        let field = self.fields.iter().find(|field| {
            field.vcf_name == name
                && match kind {
                    "INFO" => field.info,
                    "FORMAT" => field.format,
                    _ => field.filter,
                }
                && field.parent.is_none()
        });
        let multi = field.is_some_and(VidField::multi);
        let existing = lines
            .iter()
            .position(|line| header_id(line) == Some((kind, name)));
        let mut description = None;
        if let Some(index) = existing {
            if !multi {
                return;
            }
            description = header_description(&lines[index]);
            lines.remove(index);
        }
        let mut line = format!("##{kind}=<ID={name}");
        if kind != "FILTER" {
            if kind == "FORMAT" && name == "GT" {
                line.push_str(",Number=1,Type=String,Description=\"Genotype\"");
            } else if let Some(field) = field {
                let flag = false;
                let number = if flag || multi {
                    "1".to_string()
                } else {
                    match field.len() {
                        Len::Fixed(count) => count.to_string(),
                        Len::Var | Len::P | Len::PP => ".".to_string(),
                        Len::A => "A".to_string(),
                        Len::R => "R".to_string(),
                        Len::G => "G".to_string(),
                    }
                };
                let kind_name = if multi {
                    "String"
                } else {
                    match field.elem() {
                        Elem::Int => "Integer",
                        Elem::Float => "Float",
                        Elem::Char => "String",
                    }
                };
                line.push_str(&format!(",Number={number},Type={kind_name}"));
            }
        }
        match description {
            Some(description) if !description.is_empty() => {
                line.push_str(",Description=");
                line.push_str(&description);
            }
            _ => line.push_str(&format!(",Description=\"{name}\"")),
        }
        line.push('>');
        lines.push(line);
    }
}

/// The key and `ID` of a structured header line.
fn header_id(line: &str) -> Option<(&str, &str)> {
    let rest = line.strip_prefix("##")?;
    let (key, value) = rest.split_once("=<ID=")?;
    let id = value.split([',', '>']).next()?;
    Some((key, id))
}

/// The `Description` value of a header line, quotes included, as htslib keeps it.
fn header_description(line: &str) -> Option<String> {
    let start = line.find(",Description=")? + ",Description=".len();
    let rest = &line[start..];
    if let Some(quoted) = rest.strip_prefix('"') {
        let mut escaped = false;
        for (index, byte) in quoted.bytes().enumerate() {
            match byte {
                b'\\' if !escaped => escaped = true,
                b'"' if !escaped => return Some(rest[..index + 2].to_string()),
                _ => escaped = false,
            }
        }
        None
    } else {
        rest.split([',', '>']).next().map(str::to_string)
    }
}

// ---------------------------------------------------------------------------------------------
// TileDB: the array schema and the fragments
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct SchemaAttribute {
    name: String,
    cell_type: u8,
    values: i32,
}

struct ByteReader<'a> {
    bytes: &'a [u8],
    position: usize,
}

impl ByteReader<'_> {
    fn take(&mut self, count: usize) -> Result<&[u8], Reason> {
        let slice = self
            .bytes
            .get(self.position..self.position + count)
            .ok_or("an array schema is shorter than TileDB writes it.")?;
        self.position += count;
        Ok(slice)
    }

    fn i32(&mut self) -> Result<i32, Reason> {
        Ok(i32::from_le_bytes(
            self.take(4)?.try_into().expect("four bytes"),
        ))
    }

    fn string(&mut self) -> Result<String, Reason> {
        let length = self.i32()?.max(0) as usize;
        Ok(String::from_utf8_lossy(self.take(length)?).to_string())
    }
}

/// `ArraySchema::deserialize`, keeping the attributes and the tile capacity.
fn read_schema(path: &Path) -> Result<(Vec<SchemaAttribute>, u64), Reason> {
    let bytes = fs::read(path).map_err(|_| "an array has no readable schema.".to_string())?;
    let mut reader = ByteReader {
        bytes: &bytes,
        position: 0,
    };
    if reader.take(4)? != 0xffff_fffdu32.to_le_bytes() {
        return Err(
            "an array schema has a version this port's GenomicsDB reader does not read.".into(),
        );
    }
    reader.string()?;
    reader.string()?;
    reader.take(3)?;
    let capacity = u64::from_le_bytes(reader.take(8)?.try_into().expect("eight bytes"));
    if capacity == 0 {
        return Err("an array schema gives its tiles no capacity.".into());
    }
    let count = reader.i32()?.max(0) as usize;
    let names = (0..count)
        .map(|_| reader.string())
        .collect::<Result<Vec<_>, _>>()?;
    let dimensions = reader.i32()?.max(0) as usize;
    for _ in 0..dimensions {
        reader.string()?;
    }
    let domain = reader.i32()?.max(0) as usize;
    reader.take(domain)?;
    let extents = reader.i32()?.max(0) as usize;
    reader.take(extents)?;
    let types = reader.take(count + 1)?.to_vec();
    let values = (0..count)
        .map(|_| reader.i32())
        .collect::<Result<Vec<_>, _>>()?;
    let compression = reader.take(count + 1)?.to_vec();
    if compression[..count].iter().any(|code| *code != 1) || compression[count] != 0x11 {
        return Err(
            "an array is compressed other than as GenomicsDBImport writes it, which this port's \
             GenomicsDB reader does not read."
                .into(),
        );
    }
    let attributes = names
        .into_iter()
        .zip(types)
        .zip(values)
        .map(|((name, cell_type), values)| SchemaAttribute {
            name,
            cell_type,
            values,
        })
        .collect();
    Ok((attributes, capacity))
}

/// Where tile `tile` starts in each attribute's file, then in the coordinates', and in each
/// variable-length attribute's data file (zero for a fixed-length one).
struct TileStart {
    tile: u64,
    offsets: Vec<u64>,
    var_offsets: Vec<u64>,
}

fn book_i64(input: &mut impl std::io::Read) -> Result<i64, Reason> {
    let mut bytes = [0u8; 8];
    input
        .read_exact(&mut bytes)
        .map_err(|_| "an array's book-keeping is shorter than TileDB writes it.".to_string())?;
    Ok(i64::from_le_bytes(bytes))
}

fn book_skip(input: &mut impl std::io::Read, count: i64) -> Result<(), Reason> {
    let count = count.max(0) as u64;
    let skipped = std::io::copy(
        &mut std::io::Read::take(&mut *input, count),
        &mut std::io::sink(),
    )
    .map_err(|_| "an array's book-keeping cannot be read.".to_string())?;
    if skipped < count {
        return Err("an array's book-keeping is shorter than TileDB writes it.".into());
    }
    Ok(())
}

/// Where the tiles of a fragment that `pick` picks start, from its book-keeping
/// (`BookKeeping::load`'s layout). `pick` is given the first and the last column of each tile, or
/// nothing when there is one, and answers in order.
fn tile_starts(
    fragment: &Path,
    attributes: usize,
    pick: impl FnOnce(&[(i64, i64)]) -> Vec<usize>,
) -> Result<Vec<TileStart>, Reason> {
    let path = fragment.join("__book_keeping.tdb.gz");
    let file = fs::File::open(&path).map_err(|_| format!("{} cannot be read.", path.display()))?;
    // Streamed: a whole contig's book-keeping is a quarter gigabyte inflated.
    let mut input =
        std::io::BufReader::with_capacity(1 << 16, flate2::read::MultiGzDecoder::new(file));
    let input = &mut input;
    let domain = book_i64(input)?;
    book_skip(input, domain)?;
    let tiles = book_i64(input)?;
    book_skip(input, tiles.saturating_mul(32))?;
    let mut columns = Vec::new();
    if book_i64(input)? == tiles && tiles > 1 {
        for _ in 0..tiles {
            let mut bounds = [0i64; 4];
            for bound in &mut bounds {
                *bound = book_i64(input)?;
            }
            // Cells are in column order, so a tile's first cell has its first column and its last
            // cell its last.
            columns.push((bounds[1], bounds[3]));
        }
    }
    let picked = pick(&columns);
    let mut starts: Vec<TileStart> = (picked.iter())
        .map(|tile| TileStart {
            tile: *tile as u64,
            offsets: vec![0; attributes + 1],
            var_offsets: vec![0; attributes],
        })
        .collect();
    if picked.iter().all(|tile| *tile == 0) {
        return Ok(starts);
    }
    for list in 0..=2 * attributes {
        let count = book_i64(input)?;
        // A fixed-length attribute has no list of a data file.
        if list > attributes && count == 0 {
            continue;
        }
        if count != tiles {
            return Err("an array's book-keeping does not list every tile.".into());
        }
        // Where the list is read to, and what it said last: a tile can be picked twice.
        let (mut at, mut offset) = (0, 0);
        for (tile, start) in picked.iter().zip(&mut starts) {
            let tile = *tile as i64;
            if tile >= at {
                book_skip(input, (tile - at) * 8)?;
                offset = u64::try_from(book_i64(input)?)
                    .map_err(|_| "an array's book-keeping has a negative offset.".to_string())?;
                at = tile + 1;
            }
            match list.checked_sub(attributes + 1) {
                Some(var) => start.var_offsets[var] = offset,
                None => start.offsets[list] = offset,
            }
        }
        book_skip(input, (tiles - at) * 8)?;
    }
    Ok(starts)
}

/// Where the pieces of a query start in each of an array's fragments, a list a piece.
///
/// The first piece starts at the first tile whose last cell is at or past column `begin`: the cells
/// before it are all before `begin`, which a query never looks at, so it need not inflate them.
/// With `every`, a number of tiles and a last column, a piece starts at every so many tiles of the
/// first fragment after it, up to that column, and in the other fragments at the tile that holds
/// that one's first column or the next one they have.
fn piece_starts(
    fragments: &[PathBuf],
    attributes: usize,
    begin: i64,
    every: Option<(usize, i64)>,
) -> Result<Vec<Vec<TileStart>>, Reason> {
    let first_at = |tiles: &[(i64, i64)], column: i64| {
        let at = tiles.partition_point(|(_, last)| *last < column);
        at.min(tiles.len().saturating_sub(1))
    };
    let mut columns = vec![begin];
    let mut starts = vec![Vec::new()];
    for (number, fragment) in fragments.iter().enumerate() {
        let made = tile_starts(fragment, attributes, |tiles| {
            if number > 0 {
                return (columns.iter().map(|column| first_at(tiles, *column))).collect();
            }
            let mut picked = vec![first_at(tiles, begin)];
            if let Some((every, end)) = every {
                let later = tiles.iter().enumerate().skip(picked[0] + every);
                for (at, (first, _)) in later.step_by(every).take_while(|(_, tile)| tile.0 <= end) {
                    picked.push(at);
                    columns.push(*first);
                }
            }
            picked
        })?;
        starts.resize_with(columns.len(), Vec::new);
        for (piece, start) in starts.iter_mut().zip(made) {
            piece.push(start);
        }
    }
    Ok(starts)
}

/// The array's fragments, one of each import batch, the one of the most cells first.
fn fragments(array: &Path) -> Result<Vec<PathBuf>, Reason> {
    let mut fragments: Vec<PathBuf> = fs::read_dir(array)
        .map_err(|_| "an array cannot be listed.".to_string())?
        .flatten()
        .map(|entry| entry.path())
        .filter(|path| path.join("__tiledb_fragment.tdb").is_file())
        .collect();
    fragments.sort_by_cached_key(|path| {
        let cells = fs::metadata(path.join("__coords.tdb")).map_or(0, |file| file.len());
        (std::cmp::Reverse(cells), path.clone())
    });
    Ok(fragments)
}

/// A cell as its fragment stores it.
pub struct StoredCell<'f> {
    pub row: i64,
    pub column: i64,
    pub end: i64,
    fragment: &'f Fragment,
}

impl StoredCell<'_> {
    /// The bytes of the attribute of that place in the array's schema.
    pub fn attribute(&self, at: usize) -> &[u8] {
        self.fragment.raw(at)
    }
}

/// Every cell of the array's fragments handed to `each`, in the array's order. `attributes` are the
/// names its schema must have. The fragments read.
pub fn stored_cells(
    array: &Path,
    attributes: &[&str],
    mut each: impl FnMut(StoredCell),
) -> Result<Vec<PathBuf>, Reason> {
    let (schema, capacity) = read_schema(&array.join("__array_schema.tdb"))?;
    if !schema
        .iter()
        .map(|attribute| attribute.name.as_str())
        .eq(attributes.iter().copied())
    {
        return Err("an array has other attributes than the workspace's vid map gives it.".into());
    }
    let paths = fragments(array)?;
    let starts = paths
        .iter()
        .map(|path| tile_starts(path, schema.len(), |_| vec![0]))
        .collect::<Result<Vec<_>, _>>()?;
    let starts: Vec<TileStart> = starts.into_iter().flatten().collect();
    let mut cells = Fragments::open(&paths, &schema, &starts, capacity)?;
    while let Some((column, row, fragment)) = cells.head()? {
        let (end, _) = fragment.advance(|_| true)?;
        each(StoredCell {
            row,
            column,
            end,
            fragment,
        });
    }
    Ok(paths)
}

/// The first column after the tile's first one where a sample's record begins, if there is one in
/// the tile: every cell of that column is in this tile or a later one, and a query is at that
/// column between two records.
fn cut_column(
    fragment: &Path,
    schema: &[SchemaAttribute],
    start: &TileStart,
) -> Result<Option<i64>, Reason> {
    let tile = |name: &str, offset: u64| -> Result<Vec<u8>, Reason> {
        let mut tiles = TileFile::open(&fragment.join(format!("{name}.tdb")), SEEKING_CHUNK)?;
        tiles.seek(offset);
        let mut tile = Vec::new();
        tiles.next_tile_into(&mut tile)?;
        Ok(tile)
    };
    let coordinates = delta_decode(&tile("__coords", start.offsets[schema.len()])?, 2);
    // END is the first attribute, or the config refused the array.
    let ends = tile(&schema[0].name, start.offsets[0])?;
    let columns = coordinates
        .as_chunks::<2>()
        .0
        .iter()
        .map(|[_, column]| *column);
    let first = columns.clone().next().unwrap_or(i64::MAX);
    Ok(columns
        .zip(ends.as_chunks::<8>().0)
        .find(|(column, end)| *column > first && *column <= i64::from_le_bytes(**end))
        .map(|(column, _)| column))
}

/// libdeflate's decompressor, which inflates a whole zlib stream at once.
struct Inflater(std::ptr::NonNull<libdeflate_sys::libdeflate_decompressor>);

impl Inflater {
    fn new() -> Result<Inflater, Reason> {
        // SAFETY: allocates a decompressor, or answers null.
        let decompressor = unsafe { libdeflate_sys::libdeflate_alloc_decompressor() };
        std::ptr::NonNull::new(decompressor)
            .map(Inflater)
            .ok_or_else(|| "a decompressor cannot be allocated.".to_string())
    }

    /// One zlib stream from the front of `data`, appended to `out`: the bytes it used, or `None`,
    /// `out` as it was, when `data` does not hold the whole stream, which libdeflate cannot tell
    /// from a stream that is not zlib.
    fn inflate_one(&mut self, data: &[u8], out: &mut Vec<u8>) -> Result<Option<usize>, Reason> {
        use libdeflate_sys::*;
        const SUCCESS: libdeflate_result = libdeflate_result_LIBDEFLATE_SUCCESS;
        const INSUFFICIENT_SPACE: libdeflate_result =
            libdeflate_result_LIBDEFLATE_INSUFFICIENT_SPACE;
        let mut room = (data.len() * 4).clamp(1 << 16, 1 << 20);
        loop {
            out.reserve(room);
            let spare = out.capacity() - out.len();
            let (mut used, mut written) = (0usize, 0usize);
            // SAFETY: `data` is readable for its length, and `out` has `spare` bytes of spare
            // capacity after its length, of which libdeflate writes at most `spare`.
            let result = unsafe {
                libdeflate_zlib_decompress_ex(
                    self.0.as_ptr(),
                    data.as_ptr().cast(),
                    data.len(),
                    out.as_mut_ptr().add(out.len()).cast(),
                    spare,
                    &mut used,
                    &mut written,
                )
            };
            match result {
                SUCCESS => {
                    // SAFETY: libdeflate wrote `written` bytes there.
                    unsafe { out.set_len(out.len() + written) };
                    return Ok(Some(used));
                }
                INSUFFICIENT_SPACE => room = spare * 2,
                _ => return Ok(None),
            }
        }
    }
}

// SAFETY: a decompressor is memory of its own, tied to no thread, and is only used through `&mut`.
unsafe impl Send for Inflater {}

impl Drop for Inflater {
    fn drop(&mut self) {
        // SAFETY: allocated by `libdeflate_alloc_decompressor`, freed once.
        unsafe { libdeflate_sys::libdeflate_free_decompressor(self.0.as_ptr()) }
    }
}

/// How much of a file is read at a time by who does not read it from its first tile.
const SEEKING_CHUNK: usize = 16 << 10;

/// A TileDB file's tiles, each its own zlib stream, inflated one at a time as they are reached:
/// the file is read a quarter megabyte at a time, since a query holds every attribute open.
struct TileFile {
    path: PathBuf,
    /// How much is read at a time.
    chunk: usize,
    /// Where the next read starts, or `None` past the file's end. The file is open only while it is
    /// read: the fragments of an array have more files than a process may hold open.
    next: Option<u64>,
    compressed: Vec<u8>,
    at: usize,
    inflater: Inflater,
}

impl TileFile {
    fn open(path: &Path, chunk: usize) -> Result<TileFile, Reason> {
        fs::File::open(path).map_err(|_| format!("{} cannot be read.", path.display()))?;
        Ok(TileFile {
            path: path.to_path_buf(),
            chunk,
            next: Some(0),
            compressed: Vec::new(),
            at: 0,
            inflater: Inflater::new()?,
        })
    }

    /// From the tile at `offset` in the file on.
    fn seek(&mut self, offset: u64) {
        self.next = Some(offset);
        self.compressed.clear();
        self.at = 0;
    }

    #[cfg(test)]
    fn next_tile(&mut self) -> Result<Option<Vec<u8>>, Reason> {
        let mut tile = Vec::new();
        Ok(self.next_tile_into(&mut tile)?.then_some(tile))
    }

    /// The next tile appended to `out`, or `false` past the last.
    fn next_tile_into(&mut self, out: &mut Vec<u8>) -> Result<bool, Reason> {
        use std::os::unix::fs::FileExt;
        let corrupt = || "an array tile is not a zlib stream.".to_string();
        loop {
            if self.at < self.compressed.len() {
                let data = &self.compressed[self.at..];
                if let Some(used) = self.inflater.inflate_one(data, out)? {
                    self.at += used;
                    return Ok(true);
                }
                // No tile GenomicsDBImport writes comes near this, compressed.
                if data.len() >= 64 << 20 {
                    return Err(corrupt());
                }
            }
            let Some(next) = self.next else {
                // What is left is a tile cut short, which the whole read refused too.
                return if self.at < self.compressed.len() {
                    Err(corrupt())
                } else {
                    Ok(false)
                };
            };
            self.compressed.drain(..self.at);
            self.at = 0;
            let had = self.compressed.len();
            self.compressed.resize(had + self.chunk.max(had), 0);
            let read = fs::File::open(&self.path)
                .and_then(|file| file.read_at(&mut self.compressed[had..], next))
                .map_err(|_| format!("{} cannot be read.", self.path.display()))?;
            self.compressed.truncate(had + read);
            self.next = (read > 0).then(|| next + read as u64);
        }
    }
}

/// A TileDB file's inflated bytes as one sequence, held from the first byte still wanted.
struct Bytes {
    tiles: TileFile,
    window: Vec<u8>,
    /// Where `window[0]` is in the sequence.
    base: u64,
    done: bool,
}

impl Bytes {
    fn open(path: &Path, chunk: usize) -> Result<Bytes, Reason> {
        Ok(Bytes {
            tiles: TileFile::open(path, chunk)?,
            window: Vec::new(),
            base: 0,
            done: false,
        })
    }

    /// Bytes `start..end` of the sequence, or `None` when it ends before `end` or `start` was
    /// already let go of; everything before `start` is let go of.
    fn range(&mut self, start: u64, end: u64) -> Result<Option<&[u8]>, Reason> {
        if start < self.base || end < start {
            return Ok(None);
        }
        let drop = (start - self.base) as usize;
        if drop >= (1 << 20) && drop * 2 >= self.window.len() {
            // `start` can lie past the window when the cells before it were skipped unread:
            // whole tiles are let go of until it is held.
            while self.base + (self.window.len() as u64) < start {
                self.base += self.window.len() as u64;
                self.window.clear();
                if !self.fill()? {
                    return Ok(None);
                }
            }
            self.window.drain(..(start - self.base) as usize);
            self.base = start;
        }
        while self.base + (self.window.len() as u64) < end {
            if !self.fill()? {
                return Ok(None);
            }
        }
        let from = (start - self.base) as usize;
        Ok(Some(&self.window[from..(end - self.base) as usize]))
    }

    /// From the tile at `offset` in the file on, which is byte `base` of the sequence.
    fn seek(&mut self, offset: u64, base: u64) {
        self.tiles.seek(offset);
        self.window.clear();
        self.base = base;
        self.done = false;
    }

    /// The length of the whole sequence, every tile read.
    fn total(&mut self) -> Result<u64, Reason> {
        while self.fill()? {}
        Ok(self.base + self.window.len() as u64)
    }

    fn fill(&mut self) -> Result<bool, Reason> {
        if self.done {
            return Ok(false);
        }
        let more = self.tiles.next_tile_into(&mut self.window)?;
        self.done = !more;
        Ok(more)
    }
}

/// A file of delta-coded integers, `stride` interleaved sequences, each tile coded on its own.
struct Ints {
    tiles: TileFile,
    stride: usize,
    values: Vec<i64>,
    at: usize,
    tile: Vec<u8>,
}

impl Ints {
    fn open(path: &Path, stride: usize, chunk: usize) -> Result<Ints, Reason> {
        Ok(Ints {
            tiles: TileFile::open(path, chunk)?,
            stride,
            values: Vec::new(),
            at: 0,
            tile: Vec::new(),
        })
    }

    /// From the tile at `offset` in the file on.
    fn seek(&mut self, offset: u64) {
        self.tiles.seek(offset);
        self.values.clear();
        self.at = 0;
    }

    fn next(&mut self) -> Result<Option<i64>, Reason> {
        while self.at == self.values.len() {
            self.tile.clear();
            if !self.tiles.next_tile_into(&mut self.tile)? {
                return Ok(None);
            }
            self.values = delta_decode(&self.tile, self.stride);
            self.at = 0;
        }
        self.at += 1;
        Ok(Some(self.values[self.at - 1]))
    }
}

/// One attribute's cells, in cell order.
enum Column {
    Fixed {
        bytes: Bytes,
        width: u64,
    },
    Var {
        offsets: Ints,
        next: Option<i64>,
        bytes: Bytes,
    },
}

/// The cells of an array in TileDB's column-major order: its fragments', one of each import batch,
/// merged. No two hold the same cell, since a batch has rows of its own.
struct Cells<'a> {
    config: &'a QueryConfig,
    fragments: Fragments,
}

/// An array's fragments, read together a cell at a time.
struct Fragments {
    fragments: Vec<Fragment>,
    /// The next cell of each fragment, the least of them on top.
    heads: std::collections::BinaryHeap<std::cmp::Reverse<(i64, i64, usize)>>,
    /// The fragments whose next cell is not in `heads` yet.
    unread: Vec<usize>,
}

impl<'a> Cells<'a> {
    fn open(
        paths: &[PathBuf],
        schema: &[SchemaAttribute],
        config: &'a QueryConfig,
        starts: &[TileStart],
        capacity: u64,
    ) -> Result<Cells<'a>, Reason> {
        let fragments = Fragments::open(paths, schema, starts, capacity)?;
        Ok(Cells { config, fragments })
    }

    fn seek(&mut self, starts: &[TileStart], capacity: u64) -> Result<(), Reason> {
        self.fragments.seek(starts, capacity)
    }

    /// [`Fragment::next`] of the fragment whose next cell comes first.
    fn next(
        &mut self,
        decode: &dyn Fn(i64, i64) -> bool,
        spare: &mut Vec<Vec<Option<Data>>>,
    ) -> Result<Option<Cell>, Reason> {
        let Some((column, row, fragment)) = self.fragments.head()? else {
            return Ok(None);
        };
        fragment
            .next(self.config, column, row, decode, spare)
            .map(Some)
    }
}

impl Fragments {
    /// The cells from `starts` on, one of each fragment, when the fragments' tiles hold `capacity`
    /// cells each but their last.
    fn open(
        paths: &[PathBuf],
        schema: &[SchemaAttribute],
        starts: &[TileStart],
        capacity: u64,
    ) -> Result<Fragments, Reason> {
        // Every fragment holds a chunk of each of its files, so many of them hold less of each.
        let whole = starts.iter().all(|start| start.tile == 0);
        let most = if whole { 256 << 10 } else { SEEKING_CHUNK };
        let chunk = ((256 << 10) / paths.len().max(1)).clamp(4 << 10, most);
        let fragments = paths
            .iter()
            .map(|path| Fragment::open(path, schema, chunk))
            .collect::<Result<Vec<_>, _>>()?;
        let mut cells = Fragments {
            fragments,
            heads: std::collections::BinaryHeap::new(),
            unread: Vec::new(),
        };
        cells.seek(starts, capacity)?;
        Ok(cells)
    }

    /// Every fragment from its tile of `starts` on: the cells before it are never handed back.
    fn seek(&mut self, starts: &[TileStart], capacity: u64) -> Result<(), Reason> {
        self.heads.clear();
        self.unread = (0..self.fragments.len()).collect();
        for (fragment, start) in self.fragments.iter_mut().zip(starts) {
            fragment.seek(start, capacity)?;
        }
        Ok(())
    }

    /// The column and row of the next cell, and the fragment that then reads it.
    fn head(&mut self) -> Result<Option<(i64, i64, &mut Fragment)>, Reason> {
        while let Some(index) = self.unread.pop() {
            if let Some((column, row)) = self.fragments[index].head()? {
                self.heads.push(std::cmp::Reverse((column, row, index)));
            }
        }
        let Some(std::cmp::Reverse((column, row, index))) = self.heads.pop() else {
            return Ok(None);
        };
        self.unread.push(index);
        Ok(Some((column, row, &mut self.fragments[index])))
    }
}

/// The cells of one fragment, in TileDB's column-major order, read a tile at a time.
///
/// What [`Fragment::next`] hands back is what the whole read held, cell for cell; a cell's fields
/// are decoded only when asked for, which an END copy past the first pass never is.
struct Fragment {
    names: Vec<String>,
    coordinates: Ints,
    columns: Vec<Column>,
    index: u64,
    /// This cell's bytes in each column's sequence, kept from one cell to the next.
    ranges: Vec<(u64, u64)>,
}

impl Fragment {
    /// The fragment's files, at no cell yet: [`seek`](Self::seek) comes first.
    fn open(fragment: &Path, schema: &[SchemaAttribute], chunk: usize) -> Result<Fragment, Reason> {
        let coordinates = Ints::open(&fragment.join("__coords.tdb"), 2, chunk)?;
        let mut columns = Vec::with_capacity(schema.len());
        for attribute in schema {
            let size: u64 = match attribute.cell_type {
                0 | 2 => 4,
                1 => 8,
                4 => 1,
                _ => {
                    return Err(format!(
                        "attribute {} has a TileDB type this port's GenomicsDB reader does not \
                         read.",
                        attribute.name
                    ))
                }
            };
            let file = fragment.join(format!("{}.tdb", attribute.name));
            columns.push(if attribute.values == i32::MAX {
                let data = fragment.join(format!("{}_var.tdb", attribute.name));
                Column::Var {
                    offsets: Ints::open(&file, 1, chunk)?,
                    next: None,
                    bytes: Bytes::open(&data, chunk)?,
                }
            } else {
                Column::Fixed {
                    bytes: Bytes::open(&file, chunk)?,
                    width: (size * attribute.values.max(0) as u64).max(1),
                }
            });
        }
        Ok(Fragment {
            names: schema
                .iter()
                .map(|attribute| attribute.name.clone())
                .collect(),
            coordinates,
            columns,
            index: 0,
            ranges: Vec::new(),
        })
    }

    /// Every file from tile `start.tile` on: the cells before it are never handed back.
    fn seek(&mut self, start: &TileStart, capacity: u64) -> Result<(), Reason> {
        let index = start.tile * capacity;
        self.index = index;
        self.coordinates.seek(start.offsets[self.columns.len()]);
        for (at, column) in self.columns.iter_mut().enumerate() {
            match column {
                Column::Fixed { bytes, width } => {
                    bytes.seek(start.offsets[at], index * *width);
                }
                Column::Var {
                    offsets,
                    next,
                    bytes,
                } => {
                    offsets.seek(start.offsets[at]);
                    *next = offsets.next()?;
                    // Offsets are into the whole data, so the tile's first is where it starts.
                    let base = match *next {
                        _ if start.tile == 0 => 0,
                        Some(offset) => offset.max(0),
                        None => {
                            return Err(format!(
                                "attribute {} does not have a value for every cell.",
                                self.names[at]
                            ))
                        }
                    };
                    bytes.seek(start.var_offsets[at], base as u64);
                }
            }
        }
        Ok(())
    }

    /// Column `at`'s bytes of this cell into its window.
    fn fetch(&mut self, at: usize) -> Result<(), Reason> {
        let (start, end) = self.ranges[at];
        let found = match &mut self.columns[at] {
            Column::Fixed { bytes, .. } | Column::Var { bytes, .. } => {
                bytes.range(start, end)?.is_some()
            }
        };
        if found {
            return Ok(());
        }
        Err(match &self.columns[at] {
            Column::Fixed { .. } => self.short(at),
            Column::Var { .. } => {
                "an array's variable-length offsets run past its data.".to_string()
            }
        })
    }

    fn short(&self, at: usize) -> Reason {
        format!(
            "attribute {} does not have a value for every cell.",
            self.names[at]
        )
    }

    /// The column and row of the next cell, which [`next`](Self::next) then reads.
    fn head(&mut self) -> Result<Option<(i64, i64)>, Reason> {
        let Some(row) = self.coordinates.next()? else {
            return self.finish().map(|()| None);
        };
        let column = (self.coordinates.next()?).ok_or("an array's coordinates are cut short.")?;
        Ok(Some((column, row)))
    }

    /// The next cell's bytes brought into every column's window when `wanted` says so of its END,
    /// which it hands back with that answer.
    fn advance(&mut self, wanted: impl FnOnce(i64) -> bool) -> Result<(i64, bool), Reason> {
        let index = self.index;
        self.index += 1;
        // Each attribute advanced once, so that the bytes of every column are this cell's.
        self.ranges.clear();
        for at in 0..self.columns.len() {
            let (start, end) = match &mut self.columns[at] {
                Column::Fixed { width, .. } => (index * *width, (index + 1) * *width),
                Column::Var {
                    offsets,
                    next,
                    bytes,
                } => {
                    let Some(start) = *next else {
                        return Err(format!(
                            "attribute {} does not have a value for every cell.",
                            self.names[at]
                        ));
                    };
                    *next = offsets.next()?;
                    let end = match *next {
                        Some(end) => end,
                        None => bytes.total()? as i64,
                    };
                    if start < 0 || end < 0 {
                        return Err(
                            "an array's variable-length offsets run past its data.".to_string()
                        );
                    }
                    (start as u64, end as u64)
                }
            };
            self.ranges.push((start, end));
        }
        // END is the first attribute (the config refuses an array where it is not), and whether
        // the other fields are read hangs on it. A cell that is not decoded is never looked at,
        // so its bytes are not fetched, its offsets only kept in order; every attribute's length
        // is still held to the cell count once the cells end.
        self.fetch(0)?;
        let end = {
            let (Column::Fixed { bytes, .. } | Column::Var { bytes, .. }) = &self.columns[0];
            let (start, _) = self.ranges[0];
            let at = (start - bytes.base) as usize;
            i64::from_le_bytes(
                bytes
                    .window
                    .get(at..at + 8)
                    .ok_or("an END value is short.")?
                    .try_into()
                    .expect("8 bytes"),
            )
        };
        let wanted = wanted(end);
        for at in 1..self.ranges.len() {
            if wanted {
                self.fetch(at)?;
            } else if self.ranges[at].1 < self.ranges[at].0 {
                return Err("an array's variable-length offsets run past its data.".to_string());
            }
        }
        Ok((end, wanted))
    }

    /// The bytes of attribute `at` of the cell [`advance`](Self::advance) brought in.
    fn raw(&self, at: usize) -> &[u8] {
        let (Column::Fixed { bytes, .. } | Column::Var { bytes, .. }) = &self.columns[at];
        let (start, end) = self.ranges[at];
        &bytes.window[(start - bytes.base) as usize..(end - bytes.base) as usize]
    }

    /// The cell at `column` and `row`, its fields decoded when `decode` says so of its column and
    /// END, into one of `spare`'s field lists when there is one, whose buffers it reuses.
    fn next(
        &mut self,
        config: &QueryConfig,
        column: i64,
        row: i64,
        decode: &dyn Fn(i64, i64) -> bool,
        spare: &mut Vec<Vec<Option<Data>>>,
    ) -> Result<Cell, Reason> {
        let (end, decoding) = self.advance(|end| decode(column, end))?;
        let mut fields = Vec::new();
        if decoding {
            fields = spare.pop().unwrap_or_default();
            fields.resize_with(config.slots.len(), || None);
            for (slot_index, slot) in config.slots.iter().enumerate() {
                if slot.known == Known::End {
                    fields[slot_index] = None;
                } else {
                    field_data_into(
                        slot,
                        &config.fields[slot.vid],
                        self.raw(slot_index),
                        &mut fields[slot_index],
                    )?;
                }
            }
        }
        if row < 0 {
            return Err("a cell has a negative row.".into());
        }
        Ok(Cell {
            row: row as usize,
            column,
            end,
            fields,
        })
    }

    /// Past the last cell: every attribute must have ended there too.
    fn finish(&mut self) -> Result<(), Reason> {
        for at in 0..self.columns.len() {
            let ended = match &mut self.columns[at] {
                Column::Fixed { bytes, width } => bytes.total()? / *width == self.index,
                Column::Var { next, .. } => next.is_none(),
            };
            if !ended {
                return Err(self.short(at));
            }
        }
        Ok(())
    }
}

/// A tile of TileDB's delta filter undone.
fn delta_decode(tile: &[u8], stride: usize) -> Vec<i64> {
    let mut previous = vec![0i64; stride];
    tile.as_chunks::<8>()
        .0
        .iter()
        .enumerate()
        .map(|(index, chunk)| {
            let slot = index % stride;
            let value = previous[slot].wrapping_add(i64::from_le_bytes(*chunk));
            previous[slot] = value;
            value
        })
        .collect()
}

#[derive(Debug, Clone, PartialEq)]
enum Data {
    Int(Vec<i32>),
    /// The bits, since the missing values are NaNs that must survive.
    Float(Vec<u32>),
    Str(Vec<u8>),
    Alt(Vec<String>),
    /// A multi-D field's entries along its first dimension, each the bytes of its elements.
    Multi(Vec<Vec<u8>>),
}

impl Data {
    fn length(&self) -> usize {
        match self {
            Data::Int(values) => values.len(),
            Data::Float(values) => values.len(),
            Data::Str(values) => values.len(),
            Data::Alt(values) => values.len(),
            Data::Multi(values) => values.len(),
        }
    }
}

#[derive(Debug, Clone)]
struct Cell {
    row: usize,
    column: i64,
    end: i64,
    fields: Vec<Option<Data>>,
}

/// `GenomicsDBMultiDVectorIdx` over the bytes `[size][data][#entries][offsets]`.
fn parse_multi(bytes: &[u8]) -> Option<Vec<Vec<u8>>> {
    let read = |at: usize| -> Option<u64> {
        Some(u64::from_le_bytes(bytes.get(at..at + 8)?.try_into().ok()?))
    };
    let size = read(0)? as usize;
    let entries = read(8 + size)? as usize;
    let offsets: Vec<usize> = (0..=entries)
        .map(|index| read(16 + size + index * 8).map(|value| value as usize))
        .collect::<Option<_>>()?;
    offsets
        .windows(2)
        .map(|pair| bytes.get(8 + pair[0]..8 + pair[1]).map(<[u8]>::to_vec))
        .collect()
}

/// `VariantFieldBase::copy_data_from_tile` for one attribute of one cell: `None` when every
/// element is TileDB's null or there is none.
/// [`field_data`] into `into`, into the buffer it already holds when that is of the same kind.
fn field_data_into(
    slot: &Slot,
    field: &VidField,
    bytes: &[u8],
    into: &mut Option<Data>,
) -> Result<(), Reason> {
    if slot.known != Known::Alt && !field.two_dimensional() && field.parent.is_none() {
        let chunks = bytes.as_chunks::<4>().0;
        match (field.elem(), &mut *into) {
            (Elem::Int, Some(Data::Int(values))) => {
                if chunks
                    .iter()
                    .all(|chunk| i32::from_le_bytes(*chunk) == NULL_INT32)
                {
                    *into = None;
                } else {
                    values.clear();
                    values.extend(chunks.iter().map(|chunk| i32::from_le_bytes(*chunk)));
                }
                return Ok(());
            }
            (Elem::Float, Some(Data::Float(values))) => {
                if chunks
                    .iter()
                    .all(|chunk| u32::from_le_bytes(*chunk) == NULL_FLOAT32)
                {
                    *into = None;
                } else {
                    values.clear();
                    values.extend(chunks.iter().map(|chunk| u32::from_le_bytes(*chunk)));
                }
                return Ok(());
            }
            (Elem::Char, Some(Data::Str(values))) => {
                if bytes.iter().all(|value| *value == NULL_CHAR) {
                    *into = None;
                } else {
                    values.clear();
                    values.extend_from_slice(bytes);
                }
                return Ok(());
            }
            _ => {}
        }
    }
    *into = field_data(slot, field, bytes)?;
    Ok(())
}

fn field_data(slot: &Slot, field: &VidField, bytes: &[u8]) -> Result<Option<Data>, Reason> {
    if slot.known == Known::Alt {
        let text = String::from_utf8_lossy(bytes);
        let text = text.split('\0').next().unwrap_or("");
        return Ok(Some(Data::Alt(
            text.split('|')
                .filter(|token| !token.is_empty())
                .map(str::to_string)
                .collect(),
        )));
    }
    if field.two_dimensional() || field.parent.is_some() {
        if bytes.is_empty() || bytes.iter().all(|byte| *byte == 0xff) {
            return Ok(None);
        }
        return parse_multi(bytes)
            .map(|entries| Some(Data::Multi(entries)))
            .ok_or_else(|| {
                format!(
                    "field {} holds a multi-D value this port cannot read.",
                    field.name
                )
            });
    }
    let data = match field.elem() {
        // A null value is found before anything is allocated for it.
        Elem::Int => {
            let chunks = bytes.as_chunks::<4>().0;
            if chunks
                .iter()
                .all(|chunk| i32::from_le_bytes(*chunk) == NULL_INT32)
            {
                return Ok(None);
            }
            Data::Int(
                chunks
                    .iter()
                    .map(|chunk| i32::from_le_bytes(*chunk))
                    .collect(),
            )
        }
        Elem::Float => {
            let chunks = bytes.as_chunks::<4>().0;
            if chunks
                .iter()
                .all(|chunk| u32::from_le_bytes(*chunk) == NULL_FLOAT32)
            {
                return Ok(None);
            }
            Data::Float(
                chunks
                    .iter()
                    .map(|chunk| u32::from_le_bytes(*chunk))
                    .collect(),
            )
        }
        Elem::Char => {
            if bytes.iter().all(|value| *value == NULL_CHAR) {
                return Ok(None);
            }
            Data::Str(bytes.to_vec())
        }
    };
    Ok(Some(data))
}

// ---------------------------------------------------------------------------------------------
// VariantQueryConfig
// ---------------------------------------------------------------------------------------------

/// A queried attribute, in schema order: `VariantQueryConfig`'s query index is its position.
#[derive(Debug, Clone)]
struct Slot {
    vid: usize,
    known: Known,
}

struct QueryConfig {
    fields: Vec<VidField>,
    slots: Vec<Slot>,
    ref_slot: usize,
    alt_slot: usize,
    id_slot: Option<usize>,
    gt_slot: Option<usize>,
    pl_slot: Option<usize>,
}

impl QueryConfig {
    fn new(workspace: &Workspace, schema: &[SchemaAttribute]) -> Result<QueryConfig, Reason> {
        let mut slots = Vec::with_capacity(schema.len());
        for attribute in schema {
            let vid = workspace.field(&attribute.name).ok_or_else(|| {
                format!(
                    "attribute {} is not in the workspace's vid map.",
                    attribute.name
                )
            })?;
            slots.push(Slot {
                vid,
                known: known(&attribute.name),
            });
        }
        let find = |wanted: Known| slots.iter().position(|slot| slot.known == wanted);
        if find(Known::End) != Some(0) {
            return Err("an array's first attribute is not END.".into());
        }
        let config = QueryConfig {
            fields: workspace.fields.clone(),
            ref_slot: find(Known::Ref).ok_or("an array has no REF attribute.")?,
            alt_slot: find(Known::Alt).ok_or("an array has no ALT attribute.")?,
            id_slot: find(Known::Id),
            gt_slot: find(Known::Gt),
            pl_slot: find(Known::Pl),
            slots,
        };
        for slot in &config.slots {
            let field = &config.fields[slot.vid];
            if config.info_vector(slot)
                && field.len().allele_dependent()
                && matches!(field.op, Op::Sum | Op::Mean | Op::Median | Op::Concatenate)
            {
                return Err(format!(
                    "INFO field {} is allele-dependent and combined by {:?}, which this port's \
                     GenomicsDB reader has not measured.",
                    field.name, field.op
                ));
            }
            if slot.known == Known::Qual && field.op != Op::Unknown {
                return Err("the vid map combines QUAL, which this port's GenomicsDB reader has not measured.".into());
            }
            if config.format_vector(slot) && field.multi() {
                return Err(format!(
                    "FORMAT field {} is multi-D, which this port's GenomicsDB reader has not measured.",
                    field.name
                ));
            }
        }
        Ok(config)
    }

    fn field(&self, slot: usize) -> &VidField {
        &self.fields[self.slots[slot].vid]
    }

    /// `add_to_INFO_vector` in the operator's constructor.
    fn info_vector(&self, slot: &Slot) -> bool {
        let field = &self.fields[slot.vid];
        field.info
            && slot.known != Known::End
            && !(slot.known == Known::Dp && field.op == Op::Dp)
            && field.op != Op::MoveToFormat
    }

    /// `add_to_FORMAT_vector` in the operator's constructor, for a query that is not sites-only.
    fn format_vector(&self, slot: &Slot) -> bool {
        let field = &self.fields[slot.vid];
        field.format
            || (field.info
                && ((slot.known == Known::Dp && field.op == Op::Dp)
                    || field.op == Op::MoveToFormat))
    }
}

// ---------------------------------------------------------------------------------------------
// scan_and_operate
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, Default, PartialEq)]
struct Call {
    valid: bool,
    begin: i64,
    end: i64,
    deletion_or_mnv: bool,
    reference_block: bool,
    fields: Vec<Option<Data>>,
}

fn is_non_ref(allele: &str) -> bool {
    allele == "&" || allele == "<NON_REF>"
}

/// `VariantUtils::is_symbolic_allele`.
fn is_symbolic(allele: &str) -> bool {
    is_non_ref(allele)
        || allele == "*"
        || (allele.starts_with('<') && allele.ends_with('>') && !allele.is_empty())
        || allele.contains('[')
        || allele.contains(']')
}

fn is_deletion(reference: &str, allele: &str) -> bool {
    reference.len() > 1
        && (allele == "*" || (!is_symbolic(allele) && allele.len() < reference.len()))
}

fn is_mnv(reference: &str, allele: &str) -> bool {
    reference.len() > 1
        && !is_symbolic(allele)
        && allele.len() == reference.len()
        && reference
            .bytes()
            .zip(allele.bytes())
            .filter(|(a, b)| a != b)
            .count()
            > 1
}

fn str_of(data: &Option<Data>) -> &str {
    match data {
        Some(Data::Str(bytes)) => std::str::from_utf8(bytes).unwrap_or(""),
        _ => "",
    }
}

fn alts_of(data: &Option<Data>) -> &[String] {
    match data {
        Some(Data::Alt(alleles)) => alleles,
        _ => &[],
    }
}

/// `gt_fill_row`: the call of `cell`'s row from that cell.
fn fill_row(config: &QueryConfig, call: &mut Call, cell: Cell) {
    call.valid = true;
    let (begin, end) = if cell.column > cell.end {
        (cell.end, cell.column)
    } else {
        (cell.column, cell.end)
    };
    call.begin = begin;
    call.end = end;
    call.fields = cell.fields;
    let reference = str_of(&call.fields[config.ref_slot]);
    let alts = alts_of(&call.fields[config.alt_slot]);
    let deletion = reference.len() > 1 && alts.iter().any(|alt| is_deletion(reference, alt));
    let mnv = reference.len() > 1 && alts.iter().any(|alt| is_mnv(reference, alt));
    call.deletion_or_mnv = deletion || mnv;
    call.reference_block = reference.len() == 1 && alts.len() == 1 && is_non_ref(&alts[0]);
}

/// `handle_gvcf_ranges`.
#[allow(clippy::too_many_arguments)]
fn handle_ranges(
    calls: &mut [Call],
    current: &mut i64,
    next: i64,
    deletions: &mut usize,
    operator: &mut Operator,
    out: &mut String,
) -> Result<(), Reason> {
    while calls.iter().any(|call| call.valid) && *current < next {
        let top = calls
            .iter()
            .filter(|call| call.valid)
            .map(|call| call.end)
            .min()
            .expect("a valid call");
        let mut end = if top < next - 1 { top } else { next - 1 };
        if *deletions > 0 {
            end = *current;
        }
        operator.operate(calls, *current, end, out)?;
        for call in calls
            .iter_mut()
            .filter(|call| call.valid && call.end == end)
        {
            if call.deletion_or_mnv {
                *deletions -= 1;
            }
            call.valid = false;
        }
        *current = end + 1;
    }
    Ok(())
}

/// Where a scan starts: the calls over column `current`, or -1 when there is none, and the cells
/// read to find them, from that column on.
struct Start {
    calls: Vec<Call>,
    current: i64,
    ahead: VecDeque<Cell>,
}

/// A piece of a query: the calls it started from, its text, and the calls that go on after it.
struct Piece {
    before: Vec<Call>,
    text: String,
    after: Vec<Call>,
}

/// Whether two scans are at the same calls.
fn same_calls(one: &[Call], other: &[Call]) -> bool {
    one.len() == other.len()
        && (one.iter().zip(other)).all(|(one, other)| match (one.valid, other.valid) {
            (true, true) => one == other,
            (one, other) => one == other,
        })
}

/// `scan_and_operate` over one queried column interval, with spanning deletions handled.
#[allow(clippy::too_many_arguments)]
fn scan(
    config: &QueryConfig,
    cells: &mut Cells,
    rows: usize,
    begin: i64,
    end: i64,
    operator: &mut Operator,
    out: &mut String,
    flush: &mut dyn FnMut(&mut String) -> Result<(), Reason>,
) -> Result<(), Reason> {
    let mut spare = Vec::new();
    let start = start_of_query(config, cells, rows, begin, &mut spare)?;
    scan_from(
        config,
        cells,
        start,
        begin + 1,
        end,
        operator,
        &mut spare,
        out,
        flush,
    )
    .map(drop)
}

/// A cell whose row is one of the workspace's.
fn checked(cell: Cell, rows: usize) -> Result<Cell, Reason> {
    if cell.row >= rows {
        return Err("a cell's row is not one of the workspace's callsets.".into());
    }
    Ok(cell)
}

/// `gt_get_column`: the first cell at or after `begin` in each row.
///
/// The cells come a tile at a time. This pass reads ahead only until every row has been seen, after
/// which the whole read's pass only skipped; the cells it read ahead are the main pass's first.
fn start_of_query(
    config: &QueryConfig,
    cells: &mut Cells,
    rows: usize,
    begin: i64,
    spare: &mut Vec<Vec<Option<Data>>>,
) -> Result<Start, Reason> {
    let mut start = calls_over(config, cells, rows, begin, usize::MAX, true, spare)?
        .expect("as many cells as it takes");
    if !start.calls.iter().any(|call| call.valid) {
        start.current = -1;
    }
    Ok(start)
}

/// The calls that go on over `begin`, a column where a record begins: that one is still to be
/// scanned. `None` when it takes more than `most` cells to see every row.
fn start_of_piece(
    config: &QueryConfig,
    cells: &mut Cells,
    rows: usize,
    begin: i64,
    most: usize,
    spare: &mut Vec<Vec<Option<Data>>>,
) -> Result<Option<Start>, Reason> {
    calls_over(config, cells, rows, begin, most, false, spare)
}

/// The calls over `begin`, those that begin there too when `begun`, from the first cell from there
/// on in each row, an END copy for a call that goes on. `None` past `most` cells.
fn calls_over(
    config: &QueryConfig,
    cells: &mut Cells,
    rows: usize,
    begin: i64,
    most: usize,
    begun: bool,
    spare: &mut Vec<Vec<Option<Data>>>,
) -> Result<Option<Start>, Reason> {
    // A cell before `begin` is never looked at; one after it is, and an END copy only here.
    let first_pass = |column: i64, _: i64| column >= begin;
    let mut start = Start {
        calls: vec![Call::default(); rows],
        current: begin,
        ahead: VecDeque::new(),
    };
    let mut seen = vec![false; rows];
    let mut unseen = rows;
    while unseen > 0 {
        let Some(cell) = cells.next(&first_pass, spare)? else {
            break;
        };
        let cell = checked(cell, rows)?;
        if cell.column < begin {
            continue;
        }
        if !seen[cell.row] {
            seen[cell.row] = true;
            unseen -= 1;
            if cell.column > cell.end || (begun && cell.column == begin) {
                fill_row(config, &mut start.calls[cell.row], cell.clone());
            }
        }
        start.ahead.push_back(cell);
        if start.ahead.len() > most {
            return Ok(None);
        }
    }
    Ok(Some(start))
}

/// The records from `start` to column `end`, of the cells from column `from` on; the calls that go
/// on after it.
#[allow(clippy::too_many_arguments)]
fn scan_from(
    config: &QueryConfig,
    cells: &mut Cells,
    start: Start,
    from: i64,
    end: i64,
    operator: &mut Operator,
    spare: &mut Vec<Vec<Option<Data>>>,
    out: &mut String,
    flush: &mut dyn FnMut(&mut String) -> Result<(), Reason>,
) -> Result<Vec<Call>, Reason> {
    let Start {
        mut calls,
        mut current,
        mut ahead,
    } = start;
    let rows = calls.len();
    let main_pass = |column: i64, cell_end: i64| column >= from && column <= cell_end;
    let mut deletions = calls
        .iter()
        .filter(|call| call.valid && call.deletion_or_mnv)
        .count();
    // The cells from `from`: those read ahead, then the rest of the array. `spare` holds the field
    // lists of calls a later cell replaced, for the next cells to decode into.
    while ahead.front().is_some_and(|cell| cell.column < from) {
        ahead.pop_front();
    }
    let mut next_cell = |ahead: &mut VecDeque<Cell>,
                         spare: &mut Vec<Vec<Option<Data>>>|
     -> Result<Option<Cell>, Reason> {
        if let Some(cell) = ahead.pop_front() {
            return Ok(Some(cell));
        }
        loop {
            let Some(cell) = cells.next(&main_pass, spare)? else {
                return Ok(None);
            };
            let cell = checked(cell, rows)?;
            if cell.column >= from {
                return Ok(Some(cell));
            }
        }
    };
    if current < 0 {
        if let Some(cell) = next_cell(&mut ahead, spare)? {
            current = cell.column;
            ahead.push_front(cell);
        }
    }
    while let Some(cell) = next_cell(&mut ahead, spare)? {
        if cell.column > cell.end {
            continue;
        }
        if cell.column > end {
            break;
        }
        if cell.column != current {
            handle_ranges(
                &mut calls,
                &mut current,
                cell.column,
                &mut deletions,
                operator,
                out,
            )?;
            if out.len() >= 1 << 20 {
                flush(out)?;
            }
            current = cell.column;
        }
        let call = &mut calls[cell.row];
        if call.valid && call.end >= cell.column {
            if !call.deletion_or_mnv && !call.reference_block {
                return Err(format!(
                    "the workspace has overlapping variants in one sample around column {}, which \
                     the native query stops on.",
                    cell.column
                ));
            }
            if call.deletion_or_mnv {
                deletions -= 1;
            }
        }
        let fields = std::mem::take(&mut call.fields);
        if !fields.is_empty() {
            spare.push(fields);
        }
        *call = Call::default();
        fill_row(config, call, cell);
        if call.deletion_or_mnv {
            deletions += 1;
        }
    }
    let next = if end == i64::MAX { end } else { end + 1 };
    handle_ranges(
        &mut calls,
        &mut current,
        next,
        &mut deletions,
        operator,
        out,
    )?;
    flush(out)?;
    Ok(calls)
}

// ---------------------------------------------------------------------------------------------
// Allele remapping
// ---------------------------------------------------------------------------------------------

/// `CombineAllelesLUT` for one call: input allele to merged allele and back.
#[derive(Debug, Clone, Default)]
struct Lut {
    to_merged: Vec<Option<usize>>,
    to_input: Vec<Option<usize>>,
}

impl Lut {
    fn add(&mut self, input: usize, merged: usize) {
        if self.to_merged.len() <= input {
            self.to_merged.resize(input + 1, None);
        }
        if self.to_input.len() <= merged {
            self.to_input.resize(merged + 1, None);
        }
        self.to_merged[input] = Some(merged);
        self.to_input[merged] = Some(input);
    }

    fn merged(&self, input: usize) -> Option<usize> {
        self.to_merged.get(input).copied().flatten()
    }

    fn input(&self, merged: usize) -> Option<usize> {
        self.to_input.get(merged).copied().flatten()
    }
}

/// `KnownFieldInfo::get_number_of_genotypes`.
fn genotype_count(num_alt: usize, ploidy: usize) -> u128 {
    match ploidy {
        1 => num_alt as u128 + 1,
        2 => (num_alt as u128 + 1) * (num_alt as u128 + 2) / 2,
        _ => binomial(ploidy + num_alt, num_alt),
    }
}

fn binomial(n: usize, k: usize) -> u128 {
    let k = k.min(n.saturating_sub(k));
    let mut result: u128 = 1;
    for i in 0..k {
        result = result.saturating_mul((n - i) as u128) / (i as u128 + 1);
    }
    result
}

/// `VariantOperations::get_genotype_index` of sorted allele indices.
fn genotype_index(alleles: &[usize]) -> u128 {
    alleles
        .iter()
        .enumerate()
        .map(|(i, allele)| {
            if *allele == 0 {
                0
            } else {
                binomial(i + allele, i + 1)
            }
        })
        .sum()
}

/// `VariantFieldHandler::remap_vector_data`: an `A`, `R` or `G` vector in the merged allele
/// order of `lut`, a merged allele the input lacks read from its `<NON_REF>` when `non_ref`.
fn remap_vector(
    data: &Data,
    lut: &Lut,
    merged_alleles: usize,
    non_ref: bool,
    ploidy: usize,
    len: Len,
) -> Data {
    let input_non_ref = if non_ref {
        lut.input(merged_alleles - 1)
    } else {
        None
    };
    let map = |merged: usize| lut.input(merged).or(input_non_ref);
    let pick = |source: Option<usize>| -> Option<usize> { source };
    let indices: Vec<Option<usize>> = match len {
        Len::G => {
            if ploidy == 0 {
                // The remap writes nothing: the resized copy of the input stays.
                return resize(data, 1);
            }
            gatk_engine::genotype_index::canonical_genotypes(ploidy, merged_alleles)
                .iter()
                .map(|genotype| {
                    let mut input = Vec::with_capacity(ploidy);
                    for &allele in genotype {
                        input.push(map(allele)?);
                    }
                    input.sort_unstable();
                    usize::try_from(genotype_index(&input)).ok()
                })
                .collect()
        }
        Len::A => (1..merged_alleles)
            .map(|merged| pick(map(merged)).map(|input| input - 1))
            .collect(),
        _ => (0..merged_alleles).map(map).collect(),
    };
    match data {
        Data::Int(values) => Data::Int(
            indices
                .iter()
                .map(|index| {
                    index
                        .and_then(|i| values.get(i).copied())
                        .unwrap_or(INT32_MISSING)
                })
                .collect(),
        ),
        Data::Float(values) => Data::Float(
            indices
                .iter()
                .map(|index| {
                    index
                        .and_then(|i| values.get(i).copied())
                        .unwrap_or(FLOAT_MISSING)
                })
                .collect(),
        ),
        other => other.clone(),
    }
}

fn resize(data: &Data, length: usize) -> Data {
    match data {
        Data::Int(values) => {
            let mut values = values.clone();
            values.resize(length, 0);
            Data::Int(values)
        }
        Data::Float(values) => {
            let mut values = values.clone();
            values.resize(length, 0);
            Data::Float(values)
        }
        other => other.clone(),
    }
}

/// `remap_allele_specific_annotations`: a multi-D field's entries in the merged allele order.
fn remap_multi(
    entries: &[Vec<u8>],
    lut: &Lut,
    merged_alleles: usize,
    non_ref: bool,
    len: Len,
) -> Vec<Vec<u8>> {
    let input_non_ref = if non_ref {
        lut.input(merged_alleles - 1)
    } else {
        None
    };
    let alt_only = len == Len::A;
    let alleles: Vec<usize> = if alt_only {
        (1..merged_alleles).collect()
    } else {
        (0..merged_alleles).collect()
    };
    alleles
        .into_iter()
        .map(|merged| {
            lut.input(merged)
                .or(input_non_ref)
                .map(|input| {
                    if alt_only {
                        input.wrapping_sub(1)
                    } else {
                        input
                    }
                })
                .and_then(|input| entries.get(input).cloned())
                .unwrap_or_default()
        })
        .collect()
}

/// `VariantOperations::remap_GT_field`.
fn remap_gt(
    input: &[i32],
    lut: &Lut,
    merged_alleles: usize,
    non_ref: bool,
    phased: bool,
) -> Vec<i32> {
    let step = if phased { 2 } else { 1 };
    let mut out = input.to_vec();
    for index in (0..input.len()).step_by(step) {
        let value = input[index];
        if value == NULL_INT32 || value == -1 || value == INT32_MISSING || value < 0 {
            continue;
        }
        out[index] = match lut.merged(value as usize) {
            Some(merged) => merged as i32,
            None if non_ref => merged_alleles as i32 - 1,
            None => -1,
        };
    }
    out
}

// ---------------------------------------------------------------------------------------------
// BroadCombinedGVCFOperator
// ---------------------------------------------------------------------------------------------

fn int_valid(value: i32) -> bool {
    value != INT32_MISSING && value != INT32_VECTOR_END
}

fn float_valid(bits: u32) -> bool {
    bits != FLOAT_MISSING && bits != FLOAT_VECTOR_END
}

/// An INFO value as `bcf_update_info` stores it.
enum InfoValue {
    Ints(Vec<i64>),
    Floats(Vec<u32>),
    Text(String),
}

/// A FORMAT column as `bcf_update_format` stores it: values per sample.
enum FormatValue {
    Gt(Vec<i32>),
    Ints(Vec<i32>),
    Floats(Vec<u32>),
    Text(Vec<u8>),
}

struct Operator<'a> {
    config: &'a QueryConfig,
    options: ExportOptions,
    contig: &'a WorkspaceContig,
    reference: &'a mut dyn ReferenceBase,
    info_slots: Vec<usize>,
    /// (bin slot, count slot, parent field) in `std::unordered_map` iteration order.
    histograms: Vec<(usize, usize, usize)>,
    format_slots: Vec<usize>,
    dp_info_slot: Option<usize>,
    /// Whether the header declares INFO `DP`, which is computed for every record: `bcf_update_info`
    /// refuses an undeclared key, and its answer is not read.
    declares_info_dp: bool,
    allele_slots: Vec<usize>,
    /// Each call's allele table, kept from one record to the next for its capacity.
    luts: Vec<Lut>,
    /// The records [`Operator::takes_plain_reference_block`] took.
    #[cfg(test)]
    plain_taken: usize,
}

impl<'a> Operator<'a> {
    fn new(
        workspace: &Workspace,
        config: &'a QueryConfig,
        options: &ExportOptions,
        contig: &'a WorkspaceContig,
        reference: &'a mut dyn ReferenceBase,
    ) -> Operator<'a> {
        let mut info_slots = Vec::new();
        let mut format_slots = Vec::new();
        let mut dp_info_slot = None;
        let mut parents: Vec<(usize, [usize; 2])> = Vec::new();
        for (index, slot) in config.slots.iter().enumerate() {
            let field = &config.fields[slot.vid];
            if config.info_vector(slot) {
                match field.op {
                    Op::None | Op::Unknown => {}
                    Op::HistogramSum => {
                        info_slots.push(index);
                        let parent = field.parent.unwrap_or(slot.vid);
                        let at = match parents.iter().position(|(key, _)| *key == parent) {
                            Some(at) => at,
                            None => {
                                parents.push((parent, [0, 0]));
                                parents.len() - 1
                            }
                        };
                        parents[at].1[field.tuple_index.min(1)] = index;
                    }
                    _ => info_slots.push(index),
                }
            }
            if config.format_vector(slot) {
                if field.format || field.op == Op::MoveToFormat {
                    format_slots.push(index);
                } else {
                    dp_info_slot = Some(index);
                }
            }
        }
        let order = unordered_order(
            &parents
                .iter()
                .map(|(key, _)| *key as u64)
                .collect::<Vec<_>>(),
        )
        .unwrap_or_else(|_| (0..parents.len()).collect());
        let histograms = order
            .into_iter()
            .map(|at| (parents[at].1[0], parents[at].1[1], parents[at].0))
            .collect();
        let allele_slots = (0..config.slots.len())
            .filter(|index| config.field(*index).len().allele_dependent())
            .collect();
        // The field is added to a header that lacks it only where it is queried.
        let declares_info_dp = dp_info_slot.is_some()
            || (workspace.header_lines.iter()).any(|line| header_id(line) == Some(("INFO", "DP")))
            || (info_slots.iter()).any(|slot| config.field(*slot).vcf_name == "DP");
        Operator {
            config,
            options: *options,
            contig,
            reference,
            declares_info_dp,
            info_slots,
            histograms,
            format_slots,
            dp_info_slot,
            allele_slots,
            luts: Vec::new(),
            #[cfg(test)]
            plain_taken: 0,
        }
    }

    /// Whether the record of `calls` from `begin` to `end`, a reference block alone whose merged
    /// REF is `merged_ref`, is one whose line
    /// [`is_plain_reference_block`](crate::reference_confidence_merger::is_plain_reference_block)
    /// takes for `samples` samples, decided on the calls' fields before anything is assembled.
    /// It takes only lines the grammar takes: one it leaves is written, and the grammar asked.
    ///
    /// Such a line is `CHROM POS . REF <NON_REF> . . END=n GT:GQ:MIN_DP:PL:DP` (INFO `.` when the
    /// block is one base), every sample `0/0` or `0` with one GQ, MIN_DP and DP each and a PL per
    /// genotype, every number of one to nine digits.
    fn takes_plain_reference_block(
        &self,
        calls: &[Call],
        begin: i64,
        end: i64,
        merged_ref: &str,
        samples: usize,
    ) -> bool {
        let config = self.config;
        let number = |value: i64| (0..=999_999_999).contains(&value);
        let name = self.contig.name.as_bytes();
        if !self.options.produce_gt
            || samples == 0
            || calls.len() != samples
            || self.options.max_diploid_alt_alleles == 0
            || calls.iter().any(|call| !call.valid)
            || name.is_empty()
            || name[0] == b'#'
            || name.iter().any(|byte| *byte == b'\t' || *byte == b'\n')
            || begin < self.contig.offset
            || !number(begin - self.contig.offset + 1)
            || (end > begin && !number(end - self.contig.offset + 1))
            || merged_ref.len() != 1
            || !b"ACGTN".contains(&merged_ref.as_bytes()[0])
        {
            return false;
        }
        let none = |slot: usize| calls.iter().all(|call| call.fields[slot].is_none());
        // No ID, no INFO but END, no histogram.
        if !config.id_slot.is_none_or(none)
            || !self.info_slots.iter().all(|slot| none(*slot))
            || !self
                .histograms
                .iter()
                .all(|(bin, count, _)| none(*bin) || none(*count))
        {
            return false;
        }
        // The FORMAT columns written: GT first, then GQ, MIN_DP and PL in that order, and DP.
        let mut inserted = Vec::with_capacity(3);
        let (mut gt, mut gq, mut min_dp, mut pl, mut dp) = (None, None, None, None, None);
        for slot in self.format_slots.iter().copied().chain(self.dp_info_slot) {
            if none(slot) {
                continue;
            }
            let field = config.field(slot);
            match config.slots[slot].known {
                Known::Gt if field.vcf_name == "GT" => gt = Some((slot, field.len() == Len::PP)),
                Known::Gq | Known::MinDp | Known::Pl => {
                    let known = config.slots[slot].known;
                    inserted.push((known, field.vcf_name.as_str()));
                    match known {
                        Known::Gq => gq = Some(slot),
                        Known::MinDp => min_dp = Some(slot),
                        _ => pl = Some(slot),
                    }
                }
                Known::DpFormat => dp = Some(slot),
                // Summed into nothing a reference block writes, when integers: other values
                // would be a column of their own.
                Known::Dp
                    if calls
                        .iter()
                        .all(|call| matches!(call.fields[slot], None | Some(Data::Int(_)))) => {}
                _ => return false,
            }
        }
        let (Some((gt, phased)), Some(gq), Some(min_dp), Some(pl), Some(dp)) =
            (gt, gq, min_dp, pl, dp)
        else {
            return false;
        };
        if inserted
            != [
                (Known::Gq, "GQ"),
                (Known::MinDp, "MIN_DP"),
                (Known::Pl, "PL"),
            ]
        {
            return false;
        }
        let one = |call: &Call, slot: usize| match &call.fields[slot] {
            Some(Data::Int(values)) if values.len() == 1 && number(values[0] as i64) => {
                Some(values[0])
            }
            _ => None,
        };
        calls.iter().all(|call| {
            let ploidy = match &call.fields[gt] {
                Some(Data::Int(values)) => match (values.as_slice(), phased) {
                    ([0], _) => 1,
                    ([0, 0], false) | ([0, 0, 0], true) => 2,
                    _ => return false,
                },
                _ => return false,
            };
            let (Some(quality), Some(_), Some(_)) =
                (one(call, gq), one(call, min_dp), one(call, dp))
            else {
                return false;
            };
            match &call.fields[pl] {
                // A GQ and first PL of zero make the GT a no-call.
                Some(Data::Int(values)) => {
                    values.len() == ploidy + 1
                        && values.iter().all(|value| number(*value as i64))
                        && !(quality == 0 && values[0] == 0)
                }
                _ => false,
            }
        })
    }

    fn gt_phased(&self) -> bool {
        self.config
            .gt_slot
            .is_some_and(|slot| self.config.field(slot).len() == Len::PP)
    }

    fn ploidy_of(&self, call: &Call) -> usize {
        match self
            .config
            .gt_slot
            .and_then(|slot| call.fields[slot].as_ref())
        {
            Some(gt) => self
                .config
                .field(self.config.gt_slot.expect("GT"))
                .len()
                .ploidy(gt.length()),
            None => 0,
        }
    }

    /// `BroadCombinedGVCFOperator::handle_deletions`: a deletion begun before this position
    /// becomes `*` (and `<NON_REF>`), its INFO fields dropped.
    fn handle_deletions(&self, calls: &mut [Call], begin: i64) {
        let config = self.config;
        for call in calls.iter_mut() {
            if !(call.valid && call.deletion_or_mnv && begin > call.begin) {
                continue;
            }
            for slot in &self.info_slots {
                call.fields[*slot] = None;
            }
            let alts = alts_of(&call.fields[config.alt_slot]).to_vec();
            if alts.first().map(String::as_str) == Some("*")
                && (alts.len() == 1 || (alts.len() == 2 && is_non_ref(&alts[1])))
            {
                continue;
            }
            let reference = str_of(&call.fields[config.ref_slot]).to_string();
            let ploidy = self.ploidy_of(call);
            let mut lut = Lut::default();
            lut.add(0, 0);
            let pl: Option<Vec<i32>> =
                match config.pl_slot.and_then(|slot| call.fields[slot].as_ref()) {
                    Some(Data::Int(values)) => Some(values.clone()),
                    _ => None,
                };
            let mut lowest: Option<usize> = None;
            let mut lowest_pl = i32::MAX;
            let mut has_non_ref = false;
            for (i, alt) in alts.iter().enumerate() {
                let allele = i + 1;
                if is_deletion(&reference, alt) || is_mnv(&reference, alt) {
                    if lowest.is_none() {
                        lowest = Some(allele);
                    }
                    if let Some(pl) = &pl {
                        let index = genotype_index(&vec![allele; ploidy]);
                        if let Some(value) = usize::try_from(index).ok().and_then(|i| pl.get(i)) {
                            if *value < lowest_pl {
                                lowest_pl = *value;
                                lowest = Some(allele);
                            }
                        }
                    }
                } else if is_non_ref(alt) {
                    lut.add(allele, 2);
                    has_non_ref = true;
                }
            }
            let Some(lowest) = lowest else { continue };
            lut.add(lowest, 1);
            let reduced_alts: Vec<String> = if has_non_ref {
                vec!["*".to_string(), "&".to_string()]
            } else {
                vec!["*".to_string()]
            };
            let reduced = reduced_alts.len() + 1;
            call.fields[config.ref_slot] = Some(Data::Str(b"N".to_vec()));
            call.fields[config.alt_slot] = Some(Data::Alt(reduced_alts));
            for slot in &self.allele_slots {
                let field = config.field(*slot);
                let Some(data) = call.fields[*slot].take() else {
                    continue;
                };
                call.fields[*slot] = Some(match &data {
                    Data::Multi(entries) => Data::Multi(remap_multi(
                        entries,
                        &lut,
                        reduced,
                        has_non_ref,
                        field.len(),
                    )),
                    _ => remap_vector(&data, &lut, reduced, has_non_ref, ploidy, field.len()),
                });
            }
            if let Some(slot) = config.gt_slot {
                if let Some(Data::Int(gt)) = &call.fields[slot] {
                    let remapped = remap_gt(gt, &lut, reduced, has_non_ref, self.gt_phased());
                    call.fields[slot] = Some(Data::Int(remapped));
                }
            }
        }
    }

    fn operate(
        &mut self,
        calls: &mut [Call],
        begin: i64,
        end: i64,
        out: &mut String,
    ) -> Result<(), Reason> {
        let config = self.config;
        self.handle_deletions(calls, begin);

        // SingleVariantOperatorBase::operate: the merged REF and ALT alleles.
        let mut merged_ref = String::from("N");
        for call in calls
            .iter()
            .filter(|call| call.valid && call.begin >= begin)
        {
            let current = str_of(&call.fields[config.ref_slot]);
            if current.len() > merged_ref.len() {
                if merged_ref.starts_with('N') {
                    merged_ref = current.to_string();
                } else {
                    merged_ref.push_str(&current[merged_ref.len()..]);
                }
            } else if merged_ref.starts_with('N') && !current.starts_with('N') {
                merged_ref = current.to_string();
            }
        }
        let mut merged_alts: Vec<String> = Vec::new();
        let mut luts = std::mem::take(&mut self.luts);
        luts.resize_with(calls.len(), Lut::default);
        for lut in &mut luts {
            lut.to_merged.clear();
            lut.to_input.clear();
        }
        let mut input_non_ref: Vec<Option<usize>> = vec![None; calls.len()];
        let mut non_ref_exists = false;
        for (index, call) in calls.iter().enumerate().filter(|(_, call)| call.valid) {
            let reference = str_of(&call.fields[config.ref_slot]);
            luts[index].add(0, 0);
            for (i, allele) in alts_of(&call.fields[config.alt_slot]).iter().enumerate() {
                let input = i + 1;
                if is_non_ref(allele) {
                    input_non_ref[index] = Some(input);
                    non_ref_exists = true;
                    continue;
                }
                let mut allele = allele.clone();
                if reference.len() < merged_ref.len() && !is_symbolic(&allele) {
                    allele.push_str(&merged_ref[reference.len()..]);
                }
                match merged_alts.iter().position(|seen| *seen == allele) {
                    Some(position) => luts[index].add(input, position + 1),
                    None => {
                        merged_alts.push(allele);
                        luts[index].add(input, merged_alts.len());
                    }
                }
            }
        }
        if non_ref_exists {
            merged_alts.push("<NON_REF>".to_string());
            for (index, input) in input_non_ref.iter().enumerate() {
                if let Some(input) = input {
                    luts[index].add(*input, merged_alts.len());
                }
            }
        }
        let reference_block_only =
            merged_ref.len() == 1 && merged_alts.len() == 1 && merged_alts[0] == "<NON_REF>";
        if let Some(samples) = self.options.drop_plain_reference_blocks {
            if reference_block_only
                && self.takes_plain_reference_block(calls, begin, end, &merged_ref, samples)
            {
                #[cfg(test)]
                {
                    self.plain_taken += 1;
                }
                self.luts = luts;
                return Ok(());
            }
        }
        let remapping = !reference_block_only;
        let merged_alleles = merged_alts.len() + 1;
        let too_many_alts = merged_alts.len() > self.options.max_diploid_alt_alleles as usize;

        // GA4GHOperator::operate: GT and the allele-dependent fields in the merged order.
        let width = config.slots.len();
        let mut remapped: Vec<Option<Option<Data>>> = if remapping {
            vec![None; calls.len() * width]
        } else {
            Vec::new()
        };
        let mut ploidy = vec![0usize; calls.len()];
        if remapping {
            if let Some(slot) = config.gt_slot {
                let non_ref = non_ref_exists && config.field(slot).remap_missing_with_non_ref;
                for (index, call) in calls.iter().enumerate().filter(|(_, call)| call.valid) {
                    if let Some(Data::Int(gt)) = &call.fields[slot] {
                        remapped[index * width + slot] = Some(Some(Data::Int(remap_gt(
                            gt,
                            &luts[index],
                            merged_alleles,
                            non_ref,
                            self.gt_phased(),
                        ))));
                        ploidy[index] = config.field(slot).len().ploidy(gt.len());
                    }
                }
            }
            for slot in &self.allele_slots {
                let field = config.field(*slot);
                if field.info && field.op.is_sum() {
                    continue;
                }
                if field.len() == Len::G && too_many_alts {
                    continue;
                }
                for (index, call) in calls.iter().enumerate().filter(|(_, call)| call.valid) {
                    remapped[index * width + *slot] = Some(self.remap_field(
                        call.fields[*slot].as_ref(),
                        field,
                        &luts[index],
                        merged_alleles,
                        non_ref_exists,
                        ploidy[index],
                    ));
                }
            }
        }
        // A field is overlaid only when remapping and allele dependent or GT.
        let value = |index: usize, slot: usize| -> Option<&Data> {
            match remapped.get(index * width + slot) {
                Some(Some(data)) => data.as_ref(),
                _ => calls[index].fields[slot].as_ref(),
            }
        };
        let mut rows: Vec<Option<&Data>> = Vec::with_capacity(calls.len());

        // The record.
        let line_start = out.len();
        out.push_str(&self.contig.name);
        out.push('\t');
        let position = begin - self.contig.offset + 1;
        push_integer(position, out);
        out.push('\t');
        let mut ids = Vec::new();
        if let Some(slot) = config.id_slot {
            for call in calls.iter().filter(|call| call.valid) {
                if let Some(Data::Str(bytes)) = &call.fields[slot] {
                    let text = String::from_utf8_lossy(bytes).to_string();
                    for id in text.split(';').filter(|id| !id.is_empty()) {
                        if !ids.iter().any(|seen| seen == id) {
                            ids.push(id.to_string());
                        }
                    }
                }
            }
        }
        if ids.is_empty() {
            out.push('.');
        } else {
            let codes: Vec<u64> = ids.iter().map(|id| hash_bytes(id.as_bytes())).collect();
            let order = unordered_order(&codes)?;
            let ordered: Vec<&str> = order.iter().map(|at| ids[*at].as_str()).collect();
            out.push_str(&ordered.join(";"));
        }
        out.push('\t');
        if merged_ref == "N" {
            let base = self.reference.base(&self.contig.name, position);
            let base = if b"ACGTacgt".contains(&base) {
                base.to_ascii_uppercase()
            } else {
                b'N'
            };
            merged_ref = (base as char).to_string();
        }
        out.push_str(&merged_ref);
        out.push('\t');
        if merged_alts.is_empty() {
            out.push('.');
        }
        for (i, alt) in merged_alts.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(alt);
        }
        out.push_str("\t.\t.\t");

        // INFO.
        let mut info: Vec<(&str, InfoValue)> = Vec::new();
        if end > begin {
            info.push(("END", InfoValue::Ints(vec![end - self.contig.offset + 1])));
        }
        for slot in &self.info_slots {
            let field = config.field(*slot);
            if field.len() == Len::G && too_many_alts {
                continue;
            }
            rows.clear();
            rows.extend(
                calls
                    .iter()
                    .enumerate()
                    .filter(|(_, call)| call.valid)
                    .map(|(index, _)| value(index, *slot)),
            );
            let value = match field.op {
                Op::Sum | Op::Mean => sum_or_mean(&rows, field),
                Op::Median => median(&rows),
                Op::Concatenate => concatenate(&rows),
                Op::ElementWiseSum => {
                    let remap = remapping && field.len().allele_dependent();
                    if remap && field.len() == Len::G && too_many_alts {
                        None
                    } else {
                        let inputs: Vec<Option<Data>> = calls
                            .iter()
                            .enumerate()
                            .filter(|(_, call)| call.valid)
                            .map(|(index, call)| {
                                if remap {
                                    self.remap_field(
                                        call.fields[*slot].as_ref(),
                                        field,
                                        &luts[index],
                                        merged_alleles,
                                        non_ref_exists,
                                        ploidy[index],
                                    )
                                } else {
                                    call.fields[*slot].clone()
                                }
                            })
                            .collect();
                        if field.two_dimensional() {
                            element_wise_sum_2d(&inputs, field)
                        } else {
                            element_wise_sum(&inputs)
                        }
                    }
                }
                _ => None,
            };
            if let Some(value) = value {
                info.push((&field.vcf_name, value));
            }
        }
        for (bin_slot, count_slot, parent) in &self.histograms {
            let remap = remapping && config.field(*bin_slot).len().allele_dependent();
            let mut sums: Vec<Vec<(f64, HistogramCount)>> = Vec::new();
            let mut found = false;
            for (index, call) in calls.iter().enumerate().filter(|(_, call)| call.valid) {
                let get = |slot: usize| {
                    if remap {
                        self.remap_field(
                            call.fields[slot].as_ref(),
                            config.field(slot),
                            &luts[index],
                            merged_alleles,
                            non_ref_exists,
                            ploidy[index],
                        )
                    } else {
                        call.fields[slot].clone()
                    }
                };
                let (Some(Data::Multi(bins)), Some(Data::Multi(counts))) =
                    (get(*bin_slot), get(*count_slot))
                else {
                    continue;
                };
                found = true;
                if bins.len() > sums.len() {
                    sums.resize(bins.len(), Vec::new());
                }
                let bin_elem = config.field(*bin_slot).elem();
                let count_elem = config.field(*count_slot).elem();
                for (entry, (bin_bytes, count_bytes)) in bins.iter().zip(counts.iter()).enumerate()
                {
                    for (bin, count) in bin_bytes
                        .as_chunks::<4>()
                        .0
                        .iter()
                        .zip(count_bytes.as_chunks::<4>().0)
                    {
                        let bin = u32::from_le_bytes(*bin);
                        let count = u32::from_le_bytes(*count);
                        let (Some(bin), Some(count)) = (
                            element_value(bin, bin_elem),
                            element_value(count, count_elem),
                        ) else {
                            continue;
                        };
                        let count = match count_elem {
                            Elem::Float => HistogramCount::Float(count as f32),
                            _ => HistogramCount::Int(count as i64),
                        };
                        let map = &mut sums[entry];
                        match map.binary_search_by(|(key, _)| {
                            key.partial_cmp(&bin).unwrap_or(std::cmp::Ordering::Less)
                        }) {
                            Ok(at) => map[at].1 = map[at].1.add(count),
                            Err(at) => map.insert(at, (bin, count)),
                        }
                    }
                }
            }
            if !found {
                continue;
            }
            let parent_field = &config.fields[*parent];
            let bin_float = config.field(*bin_slot).elem() == Elem::Float;
            let mut text = String::new();
            for (entry, map) in sums.iter().enumerate() {
                if entry > 0 {
                    text.push(parent_field.delimiter(0) as char);
                }
                for (i, (bin, count)) in map.iter().enumerate() {
                    if i > 0 {
                        text.push(parent_field.delimiter(1) as char);
                    }
                    if bin_float {
                        text.push_str(&format!("{:.3}", *bin as f32 as f64));
                    } else {
                        push_integer(*bin as i64, &mut text);
                    }
                    text.push(parent_field.delimiter(1) as char);
                    text.push_str(&count.text());
                }
            }
            info.push((&parent_field.vcf_name, InfoValue::Text(text)));
        }

        // FORMAT.
        let mut format: Vec<(&str, FormatValue)> = Vec::new();
        let samples = calls.len();
        let mut gq_zero: Vec<usize> = Vec::new();
        let mut pl_zero: Vec<usize> = Vec::new();
        let mut min_dp: Option<Vec<i32>> = None;
        let mut dp_format: Option<Vec<i32>> = None;
        let mut dp_info: Option<Vec<i32>> = None;
        for slot in self.format_slots.iter().copied().chain(self.dp_info_slot) {
            let field = config.field(slot);
            if field.len() == Len::G && too_many_alts {
                continue;
            }
            let known = config.slots[slot].known;
            rows.clear();
            rows.extend(calls.iter().enumerate().map(|(index, call)| {
                if call.valid {
                    value(index, slot)
                } else {
                    None
                }
            }));
            let Some(column) = collect_and_extend(&rows, known == Known::Gt) else {
                continue;
            };
            let per_sample = column_length(&column) / samples.max(1);
            let mut insert = true;
            let column = match (known, column) {
                (Known::Gt, FormatValue::Ints(values)) => {
                    let ploidy = field.len().ploidy(per_sample);
                    let phased = field.len() == Len::PP;
                    let mut encoded = Vec::with_capacity(ploidy * samples);
                    for sample in values.chunks(per_sample.max(1)) {
                        encode_gt(sample, phased, self.options.produce_gt, &mut encoded);
                    }
                    FormatValue::Gt(encoded)
                }
                (Known::Gq, FormatValue::Ints(values)) => {
                    gq_zero = (0..samples)
                        .filter(|i| values.get(*i) == Some(&0))
                        .collect();
                    FormatValue::Ints(values)
                }
                (Known::MinDp, FormatValue::Ints(values)) => {
                    min_dp = Some(values[..samples.min(values.len())].to_vec());
                    FormatValue::Ints(values)
                }
                (Known::DpFormat, FormatValue::Ints(values)) => {
                    dp_format = Some(values[..samples.min(values.len())].to_vec());
                    insert = false;
                    FormatValue::Ints(values)
                }
                (Known::Dp, FormatValue::Ints(values)) => {
                    dp_info = Some(values[..samples.min(values.len())].to_vec());
                    insert = false;
                    FormatValue::Ints(values)
                }
                (Known::Pl, FormatValue::Ints(values)) => {
                    pl_zero = (0..samples)
                        .filter(|i| values.get(i * per_sample) == Some(&0))
                        .collect();
                    FormatValue::Ints(values)
                }
                (_, column) => column,
            };
            if insert {
                let key = field.vcf_name.as_str();
                if known == Known::Gt {
                    format.insert(0, (key, column));
                } else {
                    format.push((key, column));
                }
            }
        }
        if self.options.produce_gt && !gq_zero.is_empty() && !pl_zero.is_empty() {
            if let Some((_, FormatValue::Gt(gt))) = format.first_mut() {
                let ploidy = gt.len() / samples.max(1);
                for sample in gq_zero.iter().filter(|sample| pl_zero.contains(sample)) {
                    for value in gt[sample * ploidy..(sample + 1) * ploidy].iter_mut() {
                        if *value == INT32_VECTOR_END {
                            break;
                        }
                        *value = 0;
                    }
                }
            }
        }
        if dp_info.is_some() || dp_format.is_some() {
            let mut sum: i64 = 0;
            let mut any_format = false;
            let mut format_values = vec![INT32_MISSING; samples];
            for (j, slot) in format_values.iter_mut().enumerate() {
                let mut info_value = dp_info.as_ref().map_or(INT32_MISSING, |values| values[j]);
                let format_value = dp_format.as_ref().map_or(INT32_MISSING, |values| values[j]);
                if !int_valid(info_value) {
                    info_value = match min_dp.as_ref().map(|values| values[j]) {
                        Some(value) if int_valid(value) => value,
                        _ => format_value,
                    };
                }
                *slot = format_value;
                any_format |= int_valid(format_value);
                if int_valid(info_value) {
                    sum += info_value as i64;
                }
            }
            if any_format {
                format.push(("DP", FormatValue::Ints(format_values)));
            }
            if sum > 0 && !reference_block_only && self.declares_info_dp {
                info.push(("DP", InfoValue::Ints(vec![sum])));
            }
        }

        if info.is_empty() {
            out.push('.');
        }
        for (index, (key, value)) in info.iter().enumerate() {
            if index > 0 {
                out.push(';');
            }
            out.push_str(key);
            out.push('=');
            match value {
                InfoValue::Ints(values) => push_ints64(values, out),
                InfoValue::Floats(values) => push_floats(values, out),
                InfoValue::Text(text) => out.push_str(text),
            }
        }
        if !format.is_empty() {
            out.push('\t');
            for (index, (key, _)) in format.iter().enumerate() {
                if index > 0 {
                    out.push(':');
                }
                out.push_str(key);
            }
            for sample in 0..samples {
                out.push('\t');
                for (index, (_, column)) in format.iter().enumerate() {
                    if index > 0 {
                        out.push(':');
                    }
                    let per_sample = column_length(column) / samples.max(1);
                    let range = sample * per_sample..(sample + 1) * per_sample;
                    match column {
                        FormatValue::Gt(values) => push_gt(&values[range], out),
                        FormatValue::Ints(values) => {
                            push_ints(&values[range], out);
                        }
                        FormatValue::Floats(values) => push_floats(&values[range], out),
                        FormatValue::Text(values) => push_text(&values[range], out),
                    }
                }
            }
        } else if samples > 0 {
            out.push_str("\t.");
            for _ in 0..samples {
                out.push_str("\t.");
            }
        }
        if let Some(samples) = self.options.drop_plain_reference_blocks {
            if crate::reference_confidence_merger::is_plain_reference_block(
                &out[line_start..],
                samples,
            ) {
                out.truncate(line_start);
            } else {
                out.push('\n');
            }
        } else {
            out.push('\n');
        }
        self.luts = luts;
        Ok(())
    }

    /// `GA4GHOperator::remap_if_needed`.
    fn remap_field(
        &self,
        data: Option<&Data>,
        field: &VidField,
        lut: &Lut,
        merged_alleles: usize,
        non_ref_exists: bool,
        ploidy: usize,
    ) -> Option<Data> {
        let data = data?;
        let num_alt = merged_alleles - 1;
        if field.len() == Len::G
            && genotype_count(num_alt, ploidy) > self.options.max_genotype_count as u128
        {
            return None;
        }
        let non_ref = non_ref_exists && field.remap_missing_with_non_ref;
        Some(match data {
            Data::Multi(entries) => Data::Multi(remap_multi(
                entries,
                lut,
                merged_alleles,
                non_ref,
                field.len(),
            )),
            _ => remap_vector(data, lut, merged_alleles, non_ref, ploidy, field.len()),
        })
    }
}

#[derive(Debug, Clone, Copy)]
enum HistogramCount {
    Int(i64),
    Float(f32),
}

impl HistogramCount {
    fn add(self, other: HistogramCount) -> HistogramCount {
        match (self, other) {
            (HistogramCount::Int(a), HistogramCount::Int(b)) => HistogramCount::Int(a + b),
            (HistogramCount::Float(a), HistogramCount::Float(b)) => HistogramCount::Float(a + b),
            (a, _) => a,
        }
    }

    fn text(self) -> String {
        match self {
            HistogramCount::Int(value) => value.to_string(),
            HistogramCount::Float(value) => format!("{:.3}", value as f64),
        }
    }
}

/// A valid element of a multi-D field's bytes as a number.
fn element_value(bits: u32, elem: Elem) -> Option<f64> {
    match elem {
        Elem::Float => float_valid(bits).then(|| f32::from_bits(bits) as f64),
        _ => {
            let value = bits as i32;
            int_valid(value).then_some(value as f64)
        }
    }
}

/// `get_valid_sum` and `get_valid_mean` over the first element of each call's field.
fn sum_or_mean(rows: &[Option<&Data>], field: &VidField) -> Option<InfoValue> {
    let mut count = 0usize;
    match field.elem() {
        Elem::Int => {
            let mut sum: i64 = 0;
            for data in rows.iter().flatten() {
                if let Data::Int(values) = data {
                    if let Some(value) = values.first().filter(|value| int_valid(**value)) {
                        sum += *value as i64;
                        count += 1;
                    }
                }
            }
            if count == 0 {
                return None;
            }
            Some(InfoValue::Ints(vec![if field.op == Op::Mean {
                (sum / count as i64) as i32 as i64
            } else {
                sum
            }]))
        }
        Elem::Float => {
            let mut sum: f32 = 0.0;
            for data in rows.iter().flatten() {
                if let Data::Float(values) = data {
                    if let Some(value) = values.first().filter(|value| float_valid(**value)) {
                        sum += f32::from_bits(*value);
                        count += 1;
                    }
                }
            }
            if count == 0 {
                return None;
            }
            let value = if field.op == Op::Mean {
                sum / count as f32
            } else {
                sum
            };
            Some(InfoValue::Floats(vec![value.to_bits()]))
        }
        Elem::Char => None,
    }
}

/// `get_valid_median`: `std::nth_element` at the middle of the valid first elements, which is
/// the order statistic of that rank.
fn median(rows: &[Option<&Data>]) -> Option<InfoValue> {
    let mut ints: Vec<i32> = Vec::new();
    let mut floats = Vec::new();
    for data in rows.iter().flatten() {
        match data {
            Data::Int(values) => ints.extend(values.first().filter(|value| int_valid(**value))),
            Data::Float(values) => floats.extend(
                values
                    .first()
                    .filter(|value| float_valid(**value))
                    .map(|bits| f32::from_bits(*bits)),
            ),
            _ => {}
        }
    }
    if !ints.is_empty() {
        ints.sort_unstable();
        return Some(InfoValue::Ints(vec![ints[ints.len() / 2] as i64]));
    }
    if !floats.is_empty() {
        floats.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        return Some(InfoValue::Floats(vec![floats[floats.len() / 2].to_bits()]));
    }
    None
}

fn concatenate(rows: &[Option<&Data>]) -> Option<InfoValue> {
    let mut ints = Vec::new();
    let mut floats = Vec::new();
    let mut text = Vec::new();
    for data in rows.iter().flatten() {
        match data {
            Data::Int(values) => ints.extend(values.iter().map(|value| *value as i64)),
            Data::Float(values) => floats.extend(values),
            Data::Str(bytes) => text.extend(bytes),
            _ => {}
        }
    }
    if !ints.is_empty() {
        Some(InfoValue::Ints(ints))
    } else if !floats.is_empty() {
        Some(InfoValue::Floats(floats))
    } else if !text.is_empty() {
        Some(InfoValue::Text(String::from_utf8_lossy(&text).to_string()))
    } else {
        None
    }
}

/// `compute_valid_element_wise_sum` over the calls of a 1-D field.
fn element_wise_sum(inputs: &[Option<Data>]) -> Option<InfoValue> {
    let mut ints: Vec<i64> = Vec::new();
    let mut floats: Vec<u32> = Vec::new();
    let mut is_float = false;
    for data in inputs.iter().flatten() {
        match data {
            Data::Int(values) => {
                let previous = ints.len();
                if values.len() > ints.len() {
                    ints.resize(values.len(), INT64_MISSING);
                }
                for (i, value) in values.iter().enumerate() {
                    let old = ints[i];
                    let new_valid = int_valid(*value);
                    ints[i] = if i < previous {
                        let old_valid = old != INT64_MISSING && old != INT64_VECTOR_END;
                        match (old_valid, new_valid) {
                            (true, true) => old + *value as i64,
                            (_, true) => *value as i64,
                            _ => old,
                        }
                    } else if *value == INT32_MISSING {
                        INT64_MISSING
                    } else if *value == INT32_VECTOR_END {
                        INT64_VECTOR_END
                    } else {
                        *value as i64
                    };
                }
            }
            Data::Float(values) => {
                is_float = true;
                let previous = floats.len();
                if values.len() > floats.len() {
                    floats.resize(values.len(), FLOAT_MISSING);
                }
                for (i, value) in values.iter().enumerate() {
                    let old = floats[i];
                    floats[i] = if i < previous {
                        match (float_valid(old), float_valid(*value)) {
                            (true, true) => {
                                (f32::from_bits(old) + f32::from_bits(*value)).to_bits()
                            }
                            (_, true) => *value,
                            _ => old,
                        }
                    } else {
                        *value
                    };
                }
            }
            _ => {}
        }
    }
    if is_float {
        (!floats.is_empty()).then_some(InfoValue::Floats(floats))
    } else {
        (!ints.is_empty()).then_some(InfoValue::Ints(ints))
    }
}

/// `compute_valid_element_wise_sum_2D_vector` then `stringify_2D_vector`.
fn element_wise_sum_2d(inputs: &[Option<Data>], field: &VidField) -> Option<InfoValue> {
    let float = field.elem() == Elem::Float;
    let mut sums: Vec<Vec<Option<f64>>> = Vec::new();
    let mut valid = false;
    for data in inputs.iter().flatten() {
        let Data::Multi(entries) = data else { continue };
        if entries.len() > sums.len() {
            sums.resize(entries.len(), Vec::new());
        }
        for (entry, bytes) in entries.iter().enumerate() {
            let values: Vec<u32> = bytes
                .as_chunks::<4>()
                .0
                .iter()
                .map(|chunk| u32::from_le_bytes(*chunk))
                .collect();
            if values.len() > sums[entry].len() {
                sums[entry].resize(values.len(), None);
            }
            for (i, bits) in values.iter().enumerate() {
                let Some(new) = element_value(*bits, field.elem()) else {
                    continue;
                };
                valid = true;
                sums[entry][i] = Some(match sums[entry][i] {
                    Some(old) if float => (old as f32 + new as f32) as f64,
                    Some(old) => old + new,
                    None => new,
                });
            }
        }
    }
    if !valid {
        return None;
    }
    let mut text = String::new();
    for (entry, values) in sums.iter().enumerate() {
        if entry > 0 {
            text.push(field.delimiter(0) as char);
        }
        for (i, value) in values.iter().enumerate() {
            if i > 0 {
                text.push(field.delimiter(1) as char);
            }
            if let Some(value) = value {
                if float {
                    text.push_str(&format!("{:.3}", *value as f32 as f64));
                } else {
                    text.push_str(&format!("{}", *value as i64));
                }
            }
        }
    }
    Some(InfoValue::Text(text))
}

fn column_length(column: &FormatValue) -> usize {
    match column {
        FormatValue::Gt(values) | FormatValue::Ints(values) => values.len(),
        FormatValue::Floats(values) => values.len(),
        FormatValue::Text(values) => values.len(),
    }
}

/// `collect_and_extend_fields` with VCF output's vector-end padding: `None` when no call has
/// the field.
fn collect_and_extend(values: &[Option<&Data>], gt: bool) -> Option<FormatValue> {
    let width = values.iter().flatten().map(|data| data.length()).max()?;
    let kind = values.iter().flatten().next()?;
    Some(match kind {
        Data::Float(_) => {
            let mut out = Vec::with_capacity(width * values.len());
            for value in values {
                let start = out.len();
                if let Some(Data::Float(items)) = value {
                    out.extend_from_slice(items);
                }
                if out.len() == start {
                    out.push(FLOAT_MISSING);
                }
                out.resize(start + width, FLOAT_VECTOR_END);
            }
            FormatValue::Floats(out)
        }
        Data::Str(_) => {
            let mut out = Vec::with_capacity(width * values.len());
            for value in values {
                let start = out.len();
                if let Some(Data::Str(items)) = value {
                    out.extend_from_slice(items);
                }
                if out.len() == start {
                    out.push(STR_MISSING);
                }
                out.resize(start + width, STR_VECTOR_END);
            }
            FormatValue::Text(out)
        }
        _ => {
            let mut out = Vec::with_capacity(width * values.len());
            for value in values {
                let start = out.len();
                if let Some(Data::Int(items)) = value {
                    out.extend_from_slice(items);
                }
                if out.len() == start {
                    out.push(if gt { INT32_VECTOR_END } else { INT32_MISSING });
                }
                out.resize(start + width, INT32_VECTOR_END);
            }
            FormatValue::Ints(out)
        }
    })
}

/// `encode_GT_vector` for one sample: htslib's genotype encoding, phase stored between alleles
/// when the length is `PP`.
fn encode_gt(sample: &[i32], phased_ploidy: bool, produce: bool, out: &mut Vec<i32>) {
    let element = |value: i32, is_phased: bool, with_phase: bool| -> i32 {
        if !int_valid(value) {
            return value;
        }
        // TileDB's null, the largest int, wraps to a no-call as it does in htslib's
        // `bcf_gt_unphased`.
        let allele = value.wrapping_add(1) << 1;
        match (produce, with_phase && is_phased) {
            (true, true) => allele | 1,
            (true, false) => allele,
            (false, true) => 1,
            (false, false) => 0,
        }
    };
    if sample.is_empty() {
        return;
    }
    out.push(element(sample[0], false, false));
    if phased_ploidy {
        let mut k = 2;
        while k < sample.len() {
            out.push(element(sample[k], sample[k - 1] > 0, true));
            k += 2;
        }
    } else {
        for value in &sample[1..] {
            out.push(element(*value, false, false));
        }
    }
}

// ---------------------------------------------------------------------------------------------
// htslib's vcf_format
// ---------------------------------------------------------------------------------------------

fn push_ints(values: &[i32], out: &mut String) {
    if values.is_empty() {
        out.push('.');
        return;
    }
    for (j, value) in values.iter().enumerate() {
        if *value == INT32_VECTOR_END {
            break;
        }
        if j > 0 {
            out.push(',');
        }
        if *value == INT32_MISSING {
            out.push('.');
        } else {
            push_integer(*value as i64, out);
        }
    }
}

/// `value` in decimal, as `to_string` writes it, with no allocation.
fn push_integer(value: i64, out: &mut String) {
    out.push_str(itoa::Buffer::new().format(value));
}

fn push_ints64(values: &[i64], out: &mut String) {
    for (j, value) in values.iter().enumerate() {
        if *value == INT64_VECTOR_END {
            break;
        }
        if j > 0 {
            out.push(',');
        }
        if *value == INT64_MISSING {
            out.push('.');
        } else {
            push_integer(*value, out);
        }
    }
}

fn push_floats(values: &[u32], out: &mut String) {
    if values.is_empty() {
        out.push('.');
        return;
    }
    for (j, bits) in values.iter().enumerate() {
        if *bits == FLOAT_VECTOR_END {
            break;
        }
        if j > 0 {
            out.push(',');
        }
        if *bits == FLOAT_MISSING {
            out.push('.');
        } else {
            kputd(f32::from_bits(*bits) as f64, out);
        }
    }
}

fn push_text(values: &[u8], out: &mut String) {
    if values.is_empty() {
        out.push('.');
        return;
    }
    for byte in values {
        if *byte == STR_VECTOR_END {
            break;
        }
        out.push(if *byte == STR_MISSING {
            '.'
        } else {
            *byte as char
        });
    }
}

/// `bcf_format_gt`.
fn push_gt(values: &[i32], out: &mut String) {
    let mut written = 0;
    for value in values {
        if *value == INT32_VECTOR_END {
            break;
        }
        if written > 0 {
            out.push(if value & 1 == 1 { '|' } else { '/' });
        }
        if value >> 1 == 0 {
            out.push('.');
        } else {
            push_integer(((value >> 1) - 1) as i64, out);
        }
        written += 1;
    }
    if written == 0 {
        out.push('.');
    }
}

/// htslib's `kputd`: six significant digits, trailing zeros culled, `%#g` outside
/// [0.0001, 999999].
fn kputd(d: f64, out: &mut String) {
    if d == 0.0 {
        out.push_str(if d.is_sign_negative() { "-0" } else { "0" });
        return;
    }
    let mut d = d;
    if d < 0.0 {
        out.push('-');
        d = -d;
    }
    if !(0.0001..=999_999.0).contains(&d) {
        out.push_str(&format_sharp_g(d));
        return;
    }
    let mut i = (d * 10_000_000_000.0) as u64;
    i += if d < 0.001 {
        5
    } else if d < 0.01 {
        50
    } else if d < 0.1 {
        500
    } else if d < 1.0 {
        5000
    } else if d < 10.0 {
        50_000
    } else if d < 100.0 {
        500_000
    } else if d < 1000.0 {
        5_000_000
    } else if d < 10_000.0 {
        50_000_000
    } else if d < 100_000.0 {
        500_000_000
    } else {
        5_000_000_000
    };
    // buf[0..21], cp walking down from 20.
    let mut buf = [0u8; 21];
    let mut cp = 20usize;
    loop {
        cp -= 1;
        buf[cp] = b'0' + (i % 10) as u8;
        i /= 10;
        if i < 1 {
            break;
        }
    }
    buf[20] = 0;
    let mut p = 20 - cp;
    let mut ep;
    if p <= 10 {
        buf[cp + 6] = 0;
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        cp -= 1;
        let mut xp = cp;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            p -= 1;
            xp += 1;
        }
        buf[xp] = b'.';
        buf[cp + 7] = 0;
        ep = cp + 6;
    }
    while buf[ep] == b'0' && ep > cp {
        ep -= 1;
    }
    let z = ep + 1;
    while ep > cp {
        if buf[ep] == b'.' {
            if buf[z - 1] == b'.' {
                buf[z] = b'0';
                buf[z + 1] = 0;
            } else {
                buf[z] = 0;
            }
            break;
        }
        ep -= 1;
    }
    let length = buf[cp..]
        .iter()
        .position(|byte| *byte == 0)
        .unwrap_or(21 - cp);
    out.push_str(std::str::from_utf8(&buf[cp..cp + length]).unwrap_or(""));
}

/// C's `%#g` of a positive finite double.
fn format_sharp_g(d: f64) -> String {
    if d.is_nan() {
        return "nan".to_string();
    }
    if d.is_infinite() {
        return "inf".to_string();
    }
    let scientific = format!("{d:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("an exponent");
    let exponent: i32 = exponent.parse().expect("a decimal exponent");
    if (-4..6).contains(&exponent) {
        let decimals = (5 - exponent) as usize;
        format!("{d:.decimals$}")
    } else {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!("{mantissa}e{sign}{:02}", exponent.abs())
    }
}

// ---------------------------------------------------------------------------------------------
// libstdc++'s unordered containers
// ---------------------------------------------------------------------------------------------

/// `std::_Hash_bytes` (64-bit MurmurHash2) with `std::hash<std::string>`'s seed.
fn hash_bytes(bytes: &[u8]) -> u64 {
    const MUL: u64 = (0xc6a4_a793u64 << 32) + 0x5bd1_e995;
    let shift_mix = |v: u64| v ^ (v >> 47);
    let mut hash = 0xc70f_6907u64 ^ (bytes.len() as u64).wrapping_mul(MUL);
    let aligned = bytes.len() & !7;
    for chunk in bytes[..aligned].as_chunks::<8>().0 {
        let data = shift_mix(u64::from_le_bytes(*chunk).wrapping_mul(MUL)).wrapping_mul(MUL);
        hash ^= data;
        hash = hash.wrapping_mul(MUL);
    }
    if bytes.len() & 7 != 0 {
        let mut data = 0u64;
        for byte in bytes[aligned..].iter().rev() {
            data = (data << 8) + *byte as u64;
        }
        hash ^= data;
        hash = hash.wrapping_mul(MUL);
    }
    hash = shift_mix(hash).wrapping_mul(MUL);
    shift_mix(hash)
}

/// `_Prime_rehash_policy::_M_next_bkt` (GCC 7): the bucket count and the next resize.
fn next_bucket_count(n: u64) -> Result<(u64, u64), Reason> {
    const FAST: [u64; 14] = [2, 2, 2, 3, 5, 5, 7, 7, 11, 11, 11, 11, 13, 13];
    // shortcut: libstdc++'s __prime_list only as far as 199, which holds 199 keys; a set larger
    // than that would need the rest of the list.
    const PRIMES: [u64; 31] = [
        17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 103, 109, 113,
        127, 137, 139, 149, 157, 167, 179, 193, 199,
    ];
    if n < FAST.len() as u64 {
        return Ok((FAST[n as usize], FAST[n as usize]));
    }
    PRIMES
        .iter()
        .find(|prime| **prime >= n)
        .map(|prime| (*prime, *prime))
        .ok_or_else(|| {
            "a record merges more IDs or histograms than this port orders as libstdc++ does."
                .to_string()
        })
}

/// The iteration order of a libstdc++ `unordered_set` (or map) after inserting keys with these
/// distinct hash codes in this order: indices into `codes`.
fn unordered_order(codes: &[u64]) -> Result<Vec<usize>, Reason> {
    const NONE: usize = usize::MAX;
    const HEAD: usize = usize::MAX - 1;
    let mut next = vec![NONE; codes.len()];
    let mut head = NONE;
    let mut buckets: Vec<usize> = vec![NONE];
    let mut bucket_count = 1u64;
    let mut next_resize = 0u64;
    let link_after = |next: &mut Vec<usize>, head: &mut usize, before: usize, node: usize| {
        if before == HEAD {
            next[node] = *head;
            *head = node;
        } else {
            next[node] = next[before];
            next[before] = node;
        }
    };
    for (node, code) in codes.iter().enumerate() {
        let elements = node as u64;
        if elements + 1 > next_resize {
            let minimum = (elements + 1) as f64;
            if minimum >= bucket_count as f64 {
                let (count, resize) = next_bucket_count((elements + 2).max(bucket_count * 2))?;
                next_resize = resize;
                // _M_rehash_aux for unique keys.
                let mut new_buckets = vec![NONE; count as usize];
                let mut p = head;
                head = NONE;
                let mut begin_bucket = 0usize;
                while p != NONE {
                    let following = next[p];
                    let bucket = (codes[p] % count) as usize;
                    if new_buckets[bucket] == NONE {
                        next[p] = head;
                        head = p;
                        new_buckets[bucket] = HEAD;
                        if next[p] != NONE {
                            new_buckets[begin_bucket] = p;
                        }
                        begin_bucket = bucket;
                    } else {
                        let before = new_buckets[bucket];
                        link_after(&mut next, &mut head, before, p);
                    }
                    p = following;
                }
                buckets = new_buckets;
                bucket_count = count;
            } else {
                next_resize = bucket_count;
            }
        }
        // _M_insert_bucket_begin.
        let bucket = (code % bucket_count) as usize;
        if buckets[bucket] != NONE {
            let before = buckets[bucket];
            link_after(&mut next, &mut head, before, node);
        } else {
            next[node] = head;
            head = node;
            if next[node] != NONE {
                buckets[(codes[next[node]] % bucket_count) as usize] = node;
            }
            buckets[bucket] = HEAD;
        }
    }
    let mut order = Vec::with_capacity(codes.len());
    let mut p = head;
    while p != NONE {
        order.push(p);
        p = next[p];
    }
    Ok(order)
}

/// `--genomicsdb-use-bcf-codec`: the streamed records as GATK writes them once `BCF2Codec`, and not
/// `VCFCodec`, has decoded them.
///
/// `VCFCodec` keeps an INFO value as the text GenomicsDB printed and writes a genotype column
/// back as it came in. `BCF2Codec` decodes typed values, so `VCFEncoder` re-encodes the record:
/// a Float is a `Double` printed by `formatVCFDouble`, QUAL goes through `formatQualValue`, the
/// FORMAT keys are `GT` then the others sorted, a key no sample sets is dropped, and each sample's
/// trailing missing values are trimmed. A list of numbers loses its missing ones
/// (`decodeTypedValue`), and AD and PL all that follows their first (`decodeIntArray`). `header` is
/// the workspace's header text.
///
/// shortcut: the floats are read back from htslib's six significant digits rather than from the
/// float32 cells, so a value within 1e-6 of a rounding boundary of `formatVCFDouble` could print
/// differently; stream the raw bits if a measurement ever shows one.
pub fn as_bcf2_decoded(header: &str, records: &str) -> String {
    let typed = |kind: &str, of: &str| -> std::collections::HashSet<String> {
        header
            .lines()
            .filter_map(|line| line.strip_prefix(&format!("##{kind}=<ID=")))
            .filter(|rest| rest.contains(&format!(",Type={of},")))
            .filter_map(|rest| rest.split(',').next().map(str::to_string))
            .collect()
    };
    let (info_floats, format_floats) = (typed("INFO", "Float"), typed("FORMAT", "Float"));
    let (info_integers, format_integers) = (typed("INFO", "Integer"), typed("FORMAT", "Integer"));
    let pruned = |key: &str, value: &str| -> String {
        let items = value.split(',');
        let kept: Vec<&str> = if matches!(key, "AD" | "PL") {
            items.take_while(|item| *item != ".").collect()
        } else {
            items.filter(|item| *item != ".").collect()
        };
        match kept[..] {
            [] => ".".to_string(),
            _ => kept.join(","),
        }
    };
    let float = |value: &str| -> String {
        value
            .split(',')
            .map(|item| match item.parse::<f32>() {
                Ok(v) if item != "." => htsjdk_vcf::variant::format_vcf_double(f64::from(v)),
                _ => item.to_string(),
            })
            .collect::<Vec<_>>()
            .join(",")
    };
    let missing = |value: &str| value.chars().all(|c| c == '.' || c == ',');
    let mut out = String::with_capacity(records.len());
    for line in records.lines() {
        let mut columns: Vec<String> = line.split('\t').map(str::to_string).collect();
        if columns.len() < 8 {
            out.push_str(line);
            out.push('\n');
            continue;
        }
        if let Ok(qual) = columns[5].parse::<f32>() {
            columns[5] = htsjdk_vcf::encoder::format_qual_value(f64::from(qual));
        }
        if columns[7] != "." {
            columns[7] = columns[7]
                .split(';')
                .map(|entry| match entry.split_once('=') {
                    Some((key, value)) if info_floats.contains(key) => {
                        format!("{key}={}", float(&pruned(key, value)))
                    }
                    Some((key, value)) if info_integers.contains(key) => {
                        format!("{key}={}", pruned(key, value))
                    }
                    _ => entry.to_string(),
                })
                .collect::<Vec<_>>()
                .join(";");
        }
        if columns.len() > 9 {
            let keys: Vec<String> = columns[8].split(':').map(str::to_string).collect();
            let samples: Vec<Vec<String>> = columns[9..]
                .iter()
                .map(|sample| {
                    let mut values: Vec<String> = sample.split(':').map(str::to_string).collect();
                    values.resize(keys.len(), ".".to_string());
                    for (key, value) in keys.iter().zip(&mut values) {
                        if format_floats.contains(key) || format_integers.contains(key) {
                            *value = pruned(key, value);
                        }
                    }
                    values
                })
                .collect();
            // `calcVCFGenotypeKeys`: what any sample sets, sorted, with GT in front.
            let mut kept: Vec<usize> = (0..keys.len())
                .filter(|&k| keys[k] != "GT" && samples.iter().any(|s| !missing(&s[k])))
                .collect();
            kept.sort_by(|&a, &b| keys[a].cmp(&keys[b]));
            if let Some(gt) = keys.iter().position(|key| key == "GT") {
                kept.insert(0, gt);
            }
            columns[8] = kept
                .iter()
                .map(|&k| keys[k].as_str())
                .collect::<Vec<_>>()
                .join(":");
            for (column, values) in columns[9..].iter_mut().zip(&samples) {
                let mut fields: Vec<String> = kept
                    .iter()
                    .map(|&k| {
                        if format_floats.contains(&keys[k]) && !missing(&values[k]) {
                            float(&values[k])
                        } else {
                            values[k].clone()
                        }
                    })
                    .collect();
                while fields.len() > 1 && fields.last().is_some_and(|f| missing(f)) {
                    fields.pop();
                }
                *column = fields.join(":");
            }
        }
        out.push_str(&columns.join("\t"));
        out.push('\n');
    }
    out
}

#[cfg(test)]
mod tests {
    /// Two records of the fixture workspace, as GATK 4.7.0.0's SelectVariants writes them under
    /// each codec: the VCF codec's text in, the BCF codec's out.
    #[test]
    fn the_bcf_codec_re_encodes_floats_and_the_genotype_columns() {
        let header = r#"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block">
##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles">
##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phasing set (typically the position of the first variant in the set)">
##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes, for each ALT allele, in the same order as listed">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">
##INFO=<ID=AS_InbreedingCoeff,Number=A,Type=Float,Description="Allele-specific inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation">
##INFO=<ID=AS_QD,Number=A,Type=Float,Description="Allele-specific Variant Confidence/Quality by Depth">
##INFO=<ID=AS_RAW_BaseQRankSum,Number=1,Type=String,Description="raw data for allele specific rank sum test of base qualities">
##INFO=<ID=AS_RAW_MQ,Number=1,Type=String,Description="Allele-specfic raw data for RMS Mapping Quality">
##INFO=<ID=AS_RAW_MQRankSum,Number=1,Type=String,Description="Allele-specfic raw data for Mapping Quality Rank Sum">
##INFO=<ID=AS_RAW_ReadPosRankSum,Number=1,Type=String,Description="allele specific raw data for rank sum test of read position bias">
##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description="Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.">
##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth; some reads may have been filtered">
##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">
##INFO=<ID=ExcessHet,Number=1,Type=Float,Description="Phred-scaled p-value for exact test of excess heterozygosity">
##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description="Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation">
##INFO=<ID=MLEAC,Number=A,Type=Integer,Description="Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed">
##INFO=<ID=MLEAF,Number=A,Type=Float,Description="Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed">
##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities">
##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description="Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.">
##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias">
"#;
        let vcf_codec = r#"chr1	90	.	A	<NON_REF>	.	.	END=99	GT:GQ:MIN_DP:PL:DP	./.:45:18:0,45,675:19	./.:30:18:0,30,450:19	.:90:20:0,90:20
chr1	100	rs100	GGCT	GT,G,<NON_REF>	.	.	AS_RAW_BaseQRankSum=|-0.500,1||;AS_RAW_MQ=39600.000|36000.000||0.000;AS_RAW_MQRankSum=|0.000,1||;AS_RAW_ReadPosRankSum=|1.300,1||;AS_SB_TABLE=6,5|5,5||0,0;BaseQRankSum=0.842;DP=48;ExcessHet=3.0103;MQRankSum=0;RAW_MQandDP=108000,30;ReadPosRankSum=1.253	GT:AD:GQ:MIN_DP:PL:SB:DP	./.:11,10,0,0:99:.:230,0,260,263,290,553,263,290,553,553:6,5,5,5:21	./.:.:30:18:0,30,450,30,450,450,30,450,450,450:.:19	.:0,0,8,0:99:.:300,320,0,320:.:8
"#;
        let bcf_codec = r#"chr1	90	.	A	<NON_REF>	.	.	END=99	GT:DP:GQ:MIN_DP:PL	./.:19:45:18:0,45,675	./.:19:30:18:0,30,450	.:20:90:20:0,90
chr1	100	rs100	GGCT	GT,G,<NON_REF>	.	.	AS_RAW_BaseQRankSum=|-0.500,1||;AS_RAW_MQ=39600.000|36000.000||0.000;AS_RAW_MQRankSum=|0.000,1||;AS_RAW_ReadPosRankSum=|1.300,1||;AS_SB_TABLE=6,5|5,5||0,0;BaseQRankSum=0.842;DP=48;ExcessHet=3.01;MQRankSum=0.00;RAW_MQandDP=108000,30;ReadPosRankSum=1.25	GT:AD:DP:GQ:MIN_DP:PL:SB	./.:11,10,0,0:21:99:.:230,0,260,263,290,553,263,290,553,553:6,5,5,5	./.:.:19:30:18:0,30,450,30,450,450,30,450,450,450	.:0,0,8,0:8:99:.:300,320,0,320
"#;
        assert_eq!(super::as_bcf2_decoded(header, vcf_codec), bcf_codec);
        // A sample without the last allele of its record, and one without the middle one.
        let records =
            "1\t9\t.\tC\tG,T\t.\t.\tRAW_MQandDP=1,.\tGT:AD:SB\t0/1:9,1,.:1,.,3,4\t0/2:9,.,1:.\n";
        assert_eq!(
            super::as_bcf2_decoded(header, records),
            "1\t9\t.\tC\tG,T\t.\t.\tRAW_MQandDP=1\tGT:AD:SB\t0/1:9,1:1,3,4\t0/2:9\n"
        );
    }

    use super::*;

    #[test]
    fn an_integer_is_written_as_to_string_writes_it() {
        for value in [
            0,
            7,
            -7,
            10,
            1_234_567,
            i64::from(i32::MIN),
            i64::MIN,
            i64::MAX,
        ] {
            let mut out = String::from("x");
            push_integer(value, &mut out);
            assert_eq!(out, format!("x{value}"));
        }
    }

    /// Tiles read a few bytes at a time, so that every tile is cut by a read, come back as the
    /// whole file inflated tile by tile would; the bytes past them are let go of and still
    /// served in order; a tile cut short at the end of the file is refused.
    #[test]
    fn tiles_read_in_pieces_are_the_whole_files_tiles() {
        use libz_rs_sys::*;
        let tiles: Vec<Vec<u8>> = (0..40u32)
            .map(|tile| {
                (0..(100_000 + tile * 37))
                    .map(|i| (i * 7 + i / 13 + tile) as u8)
                    .collect()
            })
            .collect();
        let mut file = Vec::new();
        let mut starts = Vec::new();
        for tile in &tiles {
            starts.push(file.len() as u64);
            let mut size = compressBound(tile.len() as uLong);
            let mut compressed = vec![0u8; size as usize];
            // SAFETY: `compressed` holds `size` bytes and `tile` its length.
            let status = unsafe {
                compress2(
                    compressed.as_mut_ptr(),
                    &mut size,
                    tile.as_ptr(),
                    tile.len() as uLong,
                    6,
                )
            };
            assert_eq!(status, Z_OK);
            file.extend_from_slice(&compressed[..size as usize]);
        }
        let dir = std::env::temp_dir().join(format!("gatk-tools-tiles-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("a.tdb");
        std::fs::write(&path, &file).unwrap();
        for chunk in [7, 4096, 1 << 20] {
            let mut reader = TileFile::open(&path, chunk).unwrap();
            let mut read = Vec::new();
            while let Some(tile) = reader.next_tile().unwrap() {
                read.push(tile);
            }
            assert_eq!(read, tiles, "chunk {chunk}");
        }
        let whole: Vec<u8> = tiles.concat();
        // Between two reads the file is not held open, so one moved away is missed at the next.
        let mut reader = TileFile::open(&path, 7).unwrap();
        assert!(reader.next_tile().unwrap().is_some());
        let away = dir.join("b.tdb");
        std::fs::rename(&path, &away).unwrap();
        let missed =
            std::iter::from_fn(|| reader.next_tile().transpose()).any(|tile| tile.is_err());
        assert!(missed);
        std::fs::rename(&away, &path).unwrap();
        let mut bytes = Bytes::open(&path, 1000).unwrap();
        let mut at = 0u64;
        while at + 50 <= whole.len() as u64 {
            let got = bytes
                .range(at, at + 50)
                .unwrap()
                .expect("in range")
                .to_vec();
            assert_eq!(got, whole[at as usize..at as usize + 50]);
            at += 41;
        }
        // The front was let go of once a megabyte had been read past.
        assert!(bytes.range(0, 1).unwrap().is_none());
        assert_eq!(bytes.total().unwrap(), whole.len() as u64);
        // A read that jumps tiles ahead of the window, as one past skipped cells does.
        let mut bytes = Bytes::open(&path, 256 << 10).unwrap();
        for at in [0u64, 10, 1_500_000, 1_500_001, 3_900_000] {
            let got = bytes
                .range(at, at + 50)
                .unwrap()
                .expect("in range")
                .to_vec();
            assert_eq!(got, whole[at as usize..at as usize + 50], "at {at}");
        }
        assert!(bytes.range(5_000_000, 5_000_001).unwrap().is_none());
        // Seeking to a tile, as a query from mid-contig does, after a read from the front.
        let base: u64 = tiles[..17].iter().map(|tile| tile.len() as u64).sum();
        bytes.seek(starts[17], base);
        let got = bytes
            .range(base + 3, base + 200_000)
            .unwrap()
            .expect("in range");
        assert_eq!(got, &whole[base as usize + 3..base as usize + 200_000]);
        std::fs::write(&path, &file[..file.len() - 3]).unwrap();
        let mut reader = TileFile::open(&path, 333).unwrap();
        let refused = loop {
            match reader.next_tile() {
                Ok(Some(_)) => {}
                Ok(None) => break None,
                Err(reason) => break Some(reason),
            }
        };
        assert_eq!(
            refused.as_deref(),
            Some("an array tile is not a zlib stream.")
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn kputd_text(d: f64) -> String {
        let mut out = String::new();
        kputd(d, &mut out);
        out
    }

    #[test]
    fn kputd_matches_htslib() {
        assert_eq!(kputd_text(3.0103f32 as f64), "3.0103");
        assert_eq!(kputd_text(-0.524f32 as f64), "-0.524");
        assert_eq!(kputd_text(0.0), "0");
        assert_eq!(kputd_text(1.253f32 as f64), "1.253");
        assert_eq!(kputd_text(123456.7), "123457.0");
        assert_eq!(kputd_text(0.00001), "1.00000e-05");
        assert_eq!(kputd_text(1234567.0), "1.23457e+06");
    }

    #[test]
    fn unordered_iteration_is_libstdcxx() {
        // The measured order of the histogram annotations, keyed by vid index.
        assert_eq!(unordered_order(&[15, 19, 22]).unwrap(), vec![2, 0, 1]);
        // `rs100` then `rs102` inserted; the reference prints `rs102;rs100`.
        let codes = [hash_bytes(b"rs100"), hash_bytes(b"rs102")];
        assert_eq!(unordered_order(&codes).unwrap(), vec![1, 0]);
    }

    #[test]
    fn the_bucket_count_follows_the_prime_list() {
        assert_eq!(next_bucket_count(13).unwrap(), (13, 13));
        assert_eq!(next_bucket_count(130).unwrap(), (137, 137));
        assert_eq!(next_bucket_count(194).unwrap(), (199, 199));
        assert!(next_bucket_count(200).is_err());
        // 199 keys fit, the 200th does not.
        assert!(unordered_order(&(0..199).collect::<Vec<u64>>()).is_ok());
        assert!(unordered_order(&(0..200).collect::<Vec<u64>>()).is_err());
    }

    /// The engine's canonical order, which the remap walks, is VCF order.
    #[test]
    fn genotypes_are_in_vcf_order() {
        for (ploidy, alleles) in [(1, 3), (2, 3), (2, 5), (3, 4)] {
            let order = gatk_engine::genotype_index::canonical_genotypes(ploidy, alleles);
            for (index, genotype) in order.iter().enumerate() {
                assert_eq!(genotype_index(genotype), index as u128);
            }
        }
        assert_eq!(
            gatk_engine::genotype_index::canonical_genotypes(2, 3)[3],
            vec![0, 2]
        );
    }

    /// The vid map GenomicsDBImport writes for a HaplotypeCaller GVCF with the AS annotations.
    const VID_FIELDS: &str = r#"{"fields": [{"name": "ID", "type": ["char"], "length": [{"variable_length_descriptor": "var"}]}, {"name": "LowQual", "type": ["Integer"], "vcf_field_class": ["FILTER"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "AD", "type": ["Integer"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "R"}]}, {"name": "DP", "type": ["Integer"], "vcf_field_class": ["FORMAT", "INFO"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "GQ", "type": ["Integer"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "GT", "type": ["int"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "PP"}]}, {"name": "MIN_DP", "type": ["Integer"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "PGT", "type": ["String"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "var"}]}, {"name": "PID", "type": ["String"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "var"}]}, {"name": "PL", "type": ["Integer"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "G"}]}, {"name": "PS", "type": ["Integer"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "SB", "type": ["Integer"], "vcf_field_class": ["FORMAT"], "length": [{"variable_length_descriptor": "4"}]}, {"name": "AS_InbreedingCoeff", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "A"}]}, {"name": "AS_QD", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "A"}]}, {"name": "AS_RAW_BaseQRankSum", "type": ["float", "int"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "R"}, {"variable_length_descriptor": "var"}], "vcf_delimiter": ["|", ","], "VCF_field_combine_operation": "histogram_sum"}, {"name": "AS_RAW_MQ", "type": ["float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "R"}, {"variable_length_descriptor": "var"}], "vcf_delimiter": ["|", ","], "VCF_field_combine_operation": "element_wise_sum", "disable_remap_missing_with_non_ref": true}, {"name": "AS_RAW_MQRankSum", "type": ["float", "int"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "R"}, {"variable_length_descriptor": "var"}], "vcf_delimiter": ["|", ","], "VCF_field_combine_operation": "histogram_sum"}, {"name": "AS_RAW_ReadPosRankSum", "type": ["float", "int"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "R"}, {"variable_length_descriptor": "var"}], "vcf_delimiter": ["|", ","], "VCF_field_combine_operation": "histogram_sum"}, {"name": "AS_SB_TABLE", "type": ["int"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "R"}, {"variable_length_descriptor": "var"}], "vcf_delimiter": ["|", ","], "VCF_field_combine_operation": "element_wise_sum", "disable_remap_missing_with_non_ref": true}, {"name": "BaseQRankSum", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "END", "type": ["Integer"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "ExcessHet", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "InbreedingCoeff", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "MLEAC", "type": ["Integer"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "A"}]}, {"name": "MLEAF", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "A"}]}, {"name": "MQRankSum", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "1"}]}, {"name": "RAW_MQandDP", "type": ["Integer"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "2"}], "VCF_field_combine_operation": "element_wise_sum"}, {"name": "ReadPosRankSum", "type": ["Float"], "vcf_field_class": ["INFO"], "length": [{"variable_length_descriptor": "1"}]}]}"#;

    /// The array schema GenomicsDBImport writes with that vid map: (name, TileDB type, values).
    const SCHEMA: &[(&str, u8, i32)] = &[
        ("END", 1, 1),
        ("REF", 4, i32::MAX),
        ("ALT", 4, i32::MAX),
        ("ID", 4, i32::MAX),
        ("QUAL", 2, 1),
        ("FILTER", 0, i32::MAX),
        ("DP", 0, 1),
        ("AS_InbreedingCoeff", 2, i32::MAX),
        ("AS_QD", 2, i32::MAX),
        ("AS_RAW_BaseQRankSum_tuple_element_0", 4, i32::MAX),
        ("AS_RAW_BaseQRankSum_tuple_element_1", 4, i32::MAX),
        ("AS_RAW_MQ", 4, i32::MAX),
        ("AS_RAW_MQRankSum_tuple_element_0", 4, i32::MAX),
        ("AS_RAW_MQRankSum_tuple_element_1", 4, i32::MAX),
        ("AS_RAW_ReadPosRankSum_tuple_element_0", 4, i32::MAX),
        ("AS_RAW_ReadPosRankSum_tuple_element_1", 4, i32::MAX),
        ("AS_SB_TABLE", 4, i32::MAX),
        ("BaseQRankSum", 2, 1),
        ("ExcessHet", 2, 1),
        ("InbreedingCoeff", 2, 1),
        ("MLEAC", 0, i32::MAX),
        ("MLEAF", 2, i32::MAX),
        ("MQRankSum", 2, 1),
        ("RAW_MQandDP", 0, 2),
        ("ReadPosRankSum", 2, 1),
        ("AD", 0, i32::MAX),
        ("DP_FORMAT", 0, 1),
        ("GQ", 0, 1),
        ("GT", 0, i32::MAX),
        ("MIN_DP", 0, 1),
        ("PGT", 4, i32::MAX),
        ("PID", 4, i32::MAX),
        ("PL", 0, i32::MAX),
        ("PS", 0, 1),
        ("SB", 0, 4),
    ];

    struct Base;
    impl ReferenceBase for Base {
        fn base(&mut self, _: &str, _: i64) -> u8 {
            b'a'
        }
    }

    /// No import writes the largest int into a genotype, but a workspace may hold it.
    #[test]
    fn the_null_int_in_a_genotype_is_a_no_call() {
        let mut encoded = Vec::new();
        encode_gt(&[0, 1, NULL_INT32], true, true, &mut encoded);
        assert_eq!(encoded, [2, 1]);
    }

    /// Every record the plain reference block check takes is one whose written line the grammar
    /// takes: a plain record, and each one- or two-field change to it, over every field the
    /// check reads.
    #[test]
    fn a_record_taken_as_plain_is_written_as_a_plain_line() {
        use crate::reference_confidence_merger::is_plain_reference_block;
        let json: Json = serde_json::from_str(VID_FIELDS).expect("the vid map");
        let workspace = Workspace {
            fields: vid_fields(&json).expect("the fields"),
            contigs: Vec::new(),
            samples: vec!["a".into(), "b".into()],
            header_lines: Vec::new(),
            arrays: Vec::new(),
        };
        let schema: Vec<SchemaAttribute> = SCHEMA
            .iter()
            .map(|(name, cell_type, values)| SchemaAttribute {
                name: name.to_string(),
                cell_type: *cell_type,
                values: *values,
            })
            .collect();
        let config = QueryConfig::new(&workspace, &schema).expect("the config");
        let slot = |name: &str| {
            (0..config.slots.len())
                .find(|slot| config.field(*slot).name == name)
                .expect(name)
        };
        let ints = |values: &[i32]| Some(Data::Int(values.to_vec()));
        let mut plain = Call {
            valid: true,
            begin: 100,
            end: 200,
            deletion_or_mnv: false,
            reference_block: true,
            fields: vec![None; config.slots.len()],
        };
        plain.fields[slot("REF")] = Some(Data::Str(b"A".to_vec()));
        plain.fields[slot("ALT")] = Some(Data::Alt(vec!["<NON_REF>".into()]));
        plain.fields[slot("GT")] = ints(&[0, 0, 0]);
        plain.fields[slot("GQ")] = ints(&[30]);
        plain.fields[slot("MIN_DP")] = ints(&[10]);
        plain.fields[slot("PL")] = ints(&[0, 30, 300]);
        plain.fields[slot("DP_FORMAT")] = ints(&[12]);
        let values: Vec<Option<Data>> = vec![
            None,
            ints(&[0]),
            ints(&[1]),
            ints(&[-1]),
            ints(&[999_999_999]),
            ints(&[1_000_000_000]),
            ints(&[INT32_MISSING]),
            ints(&[INT32_VECTOR_END]),
            ints(&[NULL_INT32]),
            ints(&[0, 0]),
            ints(&[0, 1]),
            ints(&[0, 0, 0]),
            ints(&[0, 1, 0]),
            ints(&[1, 0, 0]),
            ints(&[0, 0, 1]),
            ints(&[0, 0, 0, 0, 0]),
            ints(&[0, 0, NULL_INT32]),
            ints(&[0, 30]),
            ints(&[5, 30]),
            ints(&[0, 30, 300, 3]),
            ints(&[0, INT32_VECTOR_END, 300]),
            Some(Data::Float(vec![0])),
            Some(Data::Str(b"A".to_vec())),
            Some(Data::Str(b"a".to_vec())),
            Some(Data::Str(b"N".to_vec())),
            Some(Data::Str(b"AC".to_vec())),
            Some(Data::Str(b";".to_vec())),
            Some(Data::Str(b"rs1".to_vec())),
            Some(Data::Alt(vec!["<NON_REF>".into()])),
            Some(Data::Alt(vec!["C".into(), "<NON_REF>".into()])),
            Some(Data::Multi(vec![vec![0, 0, 0, 0]])),
        ];
        // Each case: the calls and the record's span.
        let mut cases: Vec<(Vec<Call>, i64, i64)> =
            vec![(vec![plain.clone(), plain.clone()], 100, 200)];
        for at in 0..2 {
            for field in 0..config.slots.len() {
                for value in &values {
                    let mut calls = vec![plain.clone(), plain.clone()];
                    calls[at].fields[field] = value.clone();
                    cases.push((calls, 100, 200));
                }
            }
            let mut calls = vec![plain.clone(), plain.clone()];
            calls[at].valid = false;
            cases.push((calls, 100, 200));
        }
        // Two fields at once: the haploid shapes, and a no-call by GQ and PL.
        let pairs: Vec<[(&str, Option<Data>); 2]> = vec![
            [("GT", ints(&[0])), ("PL", ints(&[0, 30]))],
            [("GT", ints(&[0])), ("PL", ints(&[0, 30, 300]))],
            [("GT", ints(&[0, 0])), ("PL", ints(&[0, 30, 300]))],
            [("GQ", ints(&[0])), ("PL", ints(&[0, 30, 300]))],
            [("GQ", ints(&[0])), ("PL", ints(&[5, 0, 300]))],
            [("GT", ints(&[0])), ("GQ", ints(&[0]))],
        ];
        for pair in &pairs {
            for at in 0..2 {
                let mut calls = vec![plain.clone(), plain.clone()];
                for (name, value) in pair {
                    calls[at].fields[slot(name)] = value.clone();
                }
                cases.push((calls, 100, 200));
            }
        }
        for (begin, end) in [
            (100, 100),
            (0, 0),
            (998_999_999, 999_999_998),
            (5, 999_999_999),
        ] {
            cases.push((vec![plain.clone(), plain.clone()], begin, end));
        }
        let mut taken = 0;
        let mut checked = 0;
        for name in ["chr1", "", "#1", "c\thr"] {
            let contig = WorkspaceContig {
                name: name.into(),
                length: 2_000_000_000,
                offset: 1,
            };
            for (calls, begin, end) in &cases {
                let options = |drop| ExportOptions {
                    produce_gt: true,
                    max_diploid_alt_alleles: 50,
                    max_genotype_count: 1024,
                    drop_plain_reference_blocks: drop,
                };
                let (mut written, mut dropping) = (Base, Base);
                let mut writer =
                    Operator::new(&workspace, &config, &options(None), &contig, &mut written);
                let mut line = String::new();
                writer
                    .operate(&mut calls.clone(), *begin, *end, &mut line)
                    .expect("written");
                let mut dropper = Operator::new(
                    &workspace,
                    &config,
                    &options(Some(2)),
                    &contig,
                    &mut dropping,
                );
                let mut out = String::new();
                dropper
                    .operate(&mut calls.clone(), *begin, *end, &mut out)
                    .expect("dropped");
                checked += 1;
                if dropper.plain_taken == 1 {
                    taken += 1;
                    assert!(out.is_empty());
                    let changed: Vec<String> = (0..config.slots.len())
                        .filter(|f| calls.iter().any(|call| call.fields[*f] != plain.fields[*f]))
                        .map(|f| format!("{} {:?}", config.field(f).name, config.slots[f].known))
                        .collect();
                    assert!(
                        is_plain_reference_block(line.trim_end_matches('\n'), 2),
                        "{line} after {changed:?}"
                    );
                }
            }
        }
        // The plain record and its harmless changes are taken; most changes are not.
        assert!(taken > 50 && taken < checked / 2, "{taken} of {checked}");
    }
}
