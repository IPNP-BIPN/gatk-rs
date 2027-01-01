//! The annotated-interval collection, ported from
//! `org.broadinstitute.hellbender.tools.copynumber.utils.annotatedinterval` and the
//! `annotated_region_default.config` beside it (GATK 4.6.2.0).
//!
//! A tab-separated file of regions with any number of annotation columns, which four copy-number
//! tools read and write.
//!
//! # The locatable columns are found by name from a fixed list
//!
//! The config names twelve spellings of the contig column, fourteen of the start and sixteen of the
//! end, and `Position` (with `position`, `pos` and `POS`) is in BOTH the start list and the end
//! list. A file whose only coordinate column is `Position` therefore parses as one-base regions,
//! its start and its end being the same column. A file that has two of a list's names is read by the
//! one the LIST has first, wherever the columns stand.
//!
//! # The output is always this format, whatever the input was
//!
//! A SAM header, then three `@CO` lines naming the locatable columns the writer renamed, then a
//! column line of `CONTIG`, `START`, `END` and the annotations SORTED ALPHABETICALLY. An input's
//! own comments become `@CO` lines ahead of those three; an input's `@SQ` lines are kept.
//!
//! # A file of no rows throws
//!
//! The collection reads its annotation names off the first record, so a file with a column line and
//! nothing under it dies with an `IndexOutOfBoundsException` rather than writing an empty result.
//! That is what the golden's `no-rows` row is, and this port returns it as a refusal.

use std::collections::BTreeMap;

/// `annotated_region_default.config`'s `contig_column`.
pub const CONTIG_COLUMNS: [&str; 12] = [
    "CONTIG",
    "contig",
    "Chromosome",
    "chrom",
    "chromosome",
    "Chrom",
    "seqname",
    "seqnames",
    "CHROM",
    "target_contig",
    "segment_contig",
    "chr",
];

/// `start_column`, in which `segment_start` appears twice.
pub const START_COLUMNS: [&str; 14] = [
    "START",
    "start",
    "Start",
    "Start_Position",
    "start_position",
    "chromStart",
    "segment_start",
    "Start_position",
    "target_start",
    "Position",
    "position",
    "pos",
    "POS",
    "segment_start",
];

/// `end_column`, which shares `Position`, `position`, `pos` and `POS` with the start list.
pub const END_COLUMNS: [&str; 16] = [
    "END",
    "end",
    "End",
    "End_Position",
    "end_position",
    "chromEnd",
    "segment_end",
    "End_position",
    "target_end",
    "stop",
    "Stop",
    "Position",
    "position",
    "pos",
    "POS",
    "segment_end",
];

/// `MergeAnnotatedRegions.DEFAULT_SEPARATOR`.
pub const DEFAULT_SEPARATOR: &str = "__";

/// One region and its annotations, which are held sorted by name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnnotatedInterval {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    /// A `SortedMap`, which is what makes the written columns alphabetical.
    pub annotations: BTreeMap<String, String>,
}

/// A whole file: the SAM header lines it came with, the annotation names, and the records.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AnnotatedIntervalCollection {
    /// The `@` lines of the input, `@HD` included, in the order they were read.
    pub header_lines: Vec<String>,
    /// The `#` comments of the input, without their marker.
    pub comments: Vec<String>,
    /// Sorted alphabetically, as the collection's constructor sorts them.
    pub annotations: Vec<String>,
    pub records: Vec<AnnotatedInterval>,
    /// The names the locatable columns had in the input, which the output records as comments.
    pub contig_column: String,
    pub start_column: String,
    pub end_column: String,
}

/// What reading a collection refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CollectionError {
    /// No line of the input is a column line.
    NoHeader,
    /// `Collectors.toMap` over the columns: a name that is there twice, and its two places.
    RepeatedColumn(String, usize, usize),
    /// No column of the input is in this list of a contig's, a start's or an end's names.
    NoLocatableColumns(&'static [&'static str]),
    /// A line of tabs alone, which `String.split` leaves no field of, and the codec's count of the
    /// lines it was given.
    NoFields(usize),
    /// A start or an end that is no int.
    NotAnInt(String),
    /// `new SimpleInterval` of a row's contig, start and end.
    InvalidInterval(String, i32, i32),
    /// A column line with no rows under it: the annotations are read off record zero.
    NoRecords,
    /// `IntervalUtils.compareContigs`, reached by a sort over a contig the dictionary lacks.
    ContigNotInDictionary,
}

impl CollectionError {
    pub fn java_class(&self) -> &'static str {
        match self {
            CollectionError::NoHeader
            | CollectionError::RepeatedColumn(..)
            | CollectionError::NoLocatableColumns(_) => {
                "htsjdk.tribble.TribbleException$MalformedFeatureFile"
            }
            CollectionError::NoFields(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
            }
            CollectionError::NotAnInt(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile"
            }
            CollectionError::InvalidInterval(..) => "java.lang.IllegalArgumentException",
            CollectionError::NoRecords => "java.lang.IndexOutOfBoundsException",
            CollectionError::ContigNotInDictionary => "java.lang.IllegalArgumentException",
        }
    }

    pub fn message(&self) -> String {
        self.message_with_source("")
    }

    /// The message, with the input's URI as tribble appends it.
    ///
    /// The reader is given text rather than a path here, so the source is the caller's to supply;
    /// an empty one leaves the message without tribble's trailing clause.
    pub fn message_with_source(&self, source: &str) -> String {
        let header = match self {
            CollectionError::NoHeader => {
                "Bad input: Given file is malformed - does not contain a header!".to_string()
            }
            CollectionError::RepeatedColumn(name, first, second) => {
                format!("Duplicate key {name} (attempted merging values {first} and {second})")
            }
            CollectionError::NoLocatableColumns(names) => format!(
                "Bad input: Input did not contain any headers from the list: {}",
                names.join(",")
            ),
            CollectionError::NoFields(line) => {
                return format!(
                    "Bad input: XSV file has a line with no delimiter at line number: {line}"
                )
            }
            CollectionError::NotAnInt(text) => {
                return format!(
                    "Unknown file is malformed: Could not convert value (For input string: \
                     \"{text}\") from input file into a number for Data Source: "
                )
            }
            CollectionError::InvalidInterval(contig, start, end) => {
                return format!("Invalid interval. Contig:{contig} start:{start} end:{end}")
            }
            CollectionError::NoRecords => return "Index 0 out of bounds for length 0".to_string(),
            CollectionError::ContigNotInDictionary => {
                return "Can't do comparison because Locatables' contigs not found in sequence \
                        dictionary"
                    .to_string()
            }
        };
        let source = match source {
            "" => String::new(),
            source => format!(", for input source: {source}"),
        };
        format!("Unable to parse header with error: {header}{source}")
    }
}

/// Where the column the codec picks from a list stands: the first name of the list that is there.
fn pick(columns: &'static [&'static str], names: &[&str]) -> Result<usize, CollectionError> {
    columns
        .iter()
        .find_map(|column| names.iter().position(|name| name == column))
        .ok_or(CollectionError::NoLocatableColumns(columns))
}

/// `String.split("\t")`, which drops the empty fields a line ends with, and all of them where it
/// has no other.
fn split(line: &str) -> Vec<&str> {
    match line.trim_end_matches('\t') {
        "" if !line.is_empty() => Vec::new(),
        kept => kept.split('\t').collect(),
    }
}

/// Read a file. `text` is the whole file, lines and all.
pub fn read(text: &str) -> Result<AnnotatedIntervalCollection, CollectionError> {
    // `determinePreambleLineStart`: a file has one marker, and it is a SAM header's only where the
    // file starts as one.
    let sam = text.starts_with("@HD\tVN:");
    let marker = if sam { '@' } else { '#' };
    let mut preamble = Vec::new();
    let mut lines = text.lines();
    let column_line = loop {
        let line = lines.next().ok_or(CollectionError::NoHeader)?;
        match line.strip_prefix(marker) {
            Some(comment) => preamble.push(if sam { line } else { comment }.to_string()),
            None => break line,
        }
    };
    let header_length = preamble.len() + 1;
    let (header_lines, comments) = if sam {
        (preamble, Vec::new())
    } else {
        (Vec::new(), preamble)
    };
    let names = split(column_line);
    for (at, name) in names.iter().enumerate() {
        if let Some(first) = names[..at].iter().position(|earlier| earlier == name) {
            return Err(CollectionError::RepeatedColumn(name.to_string(), first, at));
        }
    }
    let contig_at = pick(&CONTIG_COLUMNS, &names)?;
    let start_at = pick(&START_COLUMNS, &names)?;
    let end_at = pick(&END_COLUMNS, &names)?;
    let mut records: Vec<AnnotatedInterval> = Vec::new();
    for (at, line) in lines.enumerate() {
        if line.starts_with(marker) {
            continue;
        }
        let mut fields = split(line);
        if fields.is_empty() {
            // The codec is given the header twice, to read it and then as the file's first lines.
            return Err(CollectionError::NoFields(2 * header_length + at + 1));
        }
        // Which is why it passes over the column line until it has read a record.
        if records.is_empty() && fields == names {
            continue;
        }
        fields.resize(names.len(), "");
        let int = |at: usize| {
            let refused = |_| CollectionError::NotAnInt(fields[at].to_string());
            fields[at].parse::<i32>().map_err(refused)
        };
        let (contig, start, end) = (fields[contig_at].to_string(), int(start_at)?, int(end_at)?);
        if start < 1 || end < start {
            return Err(CollectionError::InvalidInterval(contig, start, end));
        }
        let annotations = names
            .iter()
            .zip(&fields)
            .enumerate()
            .filter(|(at, _)| ![contig_at, start_at, end_at].contains(at))
            .map(|(_, (name, value))| (name.to_string(), value.to_string()))
            .collect();
        records.push(AnnotatedInterval {
            contig,
            start,
            end,
            annotations,
        });
    }
    // The collection takes its annotation names off the first record.
    let Some(first) = records.first() else {
        return Err(CollectionError::NoRecords);
    };
    let annotations: Vec<String> = first.annotations.keys().cloned().collect();
    Ok(AnnotatedIntervalCollection {
        header_lines,
        comments,
        annotations,
        records,
        contig_column: names[contig_at].to_string(),
        start_column: names[start_at].to_string(),
        end_column: names[end_at].to_string(),
    })
}

impl AnnotatedIntervalCollection {
    /// The file this collection writes: the SAM header, the three column comments, the column
    /// line, then the records.
    ///
    /// The header is `SAMFileHeader.getSAMString`, so the `@HD` line is written whether or not the
    /// input had one and always says `VN:1.6`, and the input's own comments come before the three
    /// the writer adds.
    pub fn write(&self) -> String {
        let lines: String = self
            .header_lines
            .iter()
            .map(|line| format!("{line}\n"))
            .collect();
        let mut text = htsjdk_bam::reader::parse_header_text(&lines).encode_replacing_version();
        for comment in &self.comments {
            text.push_str(&format!("@CO\t{comment}\n"));
        }
        text.push_str(&format!("@CO\t_ContigHeader={}\n", "CONTIG"));
        text.push_str(&format!("@CO\t_StartHeader={}\n", "START"));
        text.push_str(&format!("@CO\t_EndHeader={}\n", "END"));
        let mut columns = vec!["CONTIG".to_string(), "START".to_string(), "END".to_string()];
        columns.extend(self.annotations.iter().cloned());
        text.push_str(&columns.join("\t"));
        text.push('\n');
        for record in &self.records {
            let mut fields = vec![
                record.contig.clone(),
                record.start.to_string(),
                record.end.to_string(),
            ];
            for annotation in &self.annotations {
                fields.push(
                    record
                        .annotations
                        .get(annotation)
                        .cloned()
                        .unwrap_or_default(),
                );
            }
            text.push_str(&fields.join("\t"));
            text.push('\n');
        }
        text
    }
}

/// `IntervalUtils.sortLocatablesBySequenceDictionary`, for records [`check_sortable`] accepts.
///
/// An unknown contig sorts last here, which is what a single record under an incomplete
/// dictionary looks like: the reference's sort never compares it, so it is written as it came.
/// Whether `sortLocatablesBySequenceDictionary` sorts the records or refuses them.
///
/// `ArrayList.sort` is a TimSort, which compares nothing for fewer than two elements and compares
/// every element at least once otherwise, and each comparison is `compareContigs`, which refuses a
/// contig the dictionary does not hold. So two or more records with one such contig among them are
/// refused, whatever order they are in.
pub fn check_sortable(
    records: &[AnnotatedInterval],
    dictionary: &[String],
) -> Result<(), CollectionError> {
    if records.len() >= 2
        && records
            .iter()
            .any(|record| !dictionary.contains(&record.contig))
    {
        return Err(CollectionError::ContigNotInDictionary);
    }
    Ok(())
}

pub fn sort_by_dictionary(records: &mut [AnnotatedInterval], dictionary: &[String]) {
    let index_of = |contig: &str| {
        dictionary
            .iter()
            .position(|name| name == contig)
            .map(|index| index as i64)
            .unwrap_or(i64::MAX)
    };
    records.sort_by(|left, right| {
        (index_of(&left.contig), left.start, left.end).cmp(&(
            index_of(&right.contig),
            right.start,
            right.end,
        ))
    });
}

/// `IntervalUtils.overlaps`, which is a real overlap: abutting regions do not.
fn overlaps(left: &AnnotatedInterval, right: &AnnotatedInterval) -> bool {
    left.contig == right.contig && left.start <= right.end && right.start <= left.end
}

/// `renderConflict`: split both values on the separator, deduplicate, sort, rejoin.
///
/// The split is `StringUtils.splitByWholeSeparator`, which answers an EMPTY ARRAY for an empty
/// string rather than an array holding one empty string. So an empty value contributes nothing:
/// merging `` with `7` gives `7`, not `__7`. Rust's own `split` would give the second.
pub fn render_conflict(first: &str, second: &str, separator: &str) -> String {
    let split = |text: &str| -> Vec<String> {
        if text.is_empty() {
            Vec::new()
        } else {
            text.split(separator).map(str::to_string).collect()
        }
    };
    let mut values: Vec<String> = Vec::new();
    for value in split(first).into_iter().chain(split(second)) {
        if !values.contains(&value) {
            values.push(value);
        }
    }
    values.sort();
    values.join(separator)
}

/// `merge`, on two regions already known to overlap.
fn merge(
    first: &AnnotatedInterval,
    second: &AnnotatedInterval,
    separator: &str,
) -> AnnotatedInterval {
    let mut annotations: BTreeMap<String, String> = BTreeMap::new();
    for key in first.annotations.keys().chain(second.annotations.keys()) {
        if annotations.contains_key(key) {
            continue;
        }
        let value = match (first.annotations.get(key), second.annotations.get(key)) {
            (Some(left), Some(right)) => render_conflict(left, right, separator),
            (Some(left), None) => left.clone(),
            (None, Some(right)) => right.clone(),
            (None, None) => continue,
        };
        annotations.insert(key.clone(), value);
    }
    AnnotatedInterval {
        contig: first.contig.clone(),
        start: first.start.min(second.start),
        end: first.end.max(second.end),
        annotations,
    }
}

/// `AnnotatedIntervalUtils.mergeRegions`: one pass with a peek, over the sorted list.
///
/// The merged region is what the next comparison uses, so a chain of overlaps collapses into one
/// region however long it is.
pub fn merge_regions(
    records: &[AnnotatedInterval],
    dictionary: &[String],
    separator: &str,
) -> Vec<AnnotatedInterval> {
    let mut sorted = records.to_vec();
    sort_by_dictionary(&mut sorted, dictionary);
    let mut merged = Vec::new();
    let mut index = 0;
    while index < sorted.len() {
        let mut current = sorted[index].clone();
        index += 1;
        while index < sorted.len() && overlaps(&current, &sorted[index]) {
            current = merge(&current, &sorted[index], separator);
            index += 1;
        }
        merged.push(current);
    }
    merged
}

/// `getDistance`: zero for OVERLAPPING regions, the gap between the nearer endpoints otherwise.
///
/// The method's own comment says overlapping *or abutting* regions answer zero. They do not:
/// `IntervalUtils.overlaps` does not count an abuttal, so `1-100` and `101-200` are one apart and a
/// maximum merge distance of zero merges nothing at all.
///
/// Regions on different contigs are `Long.MAX_VALUE` apart.
pub fn distance(left: &AnnotatedInterval, right: &AnnotatedInterval) -> i64 {
    if left.contig != right.contig {
        return i64::MAX;
    }
    if left.start <= right.end && right.start <= left.end {
        return 0;
    }
    if left.end < right.start {
        i64::from(right.start - left.end)
    } else {
        i64::from(left.start - right.end)
    }
}

/// `mergeRegionsByAnnotation`: neighbours merge when the named annotations agree and the distance
/// is within the maximum.
///
/// The comparison is against the region built so far, so a run of short hops travels however far
/// it goes in total. The annotations NOT named are reconciled the same way an overlap merge
/// reconciles them.
pub fn merge_regions_by_annotation(
    records: &[AnnotatedInterval],
    dictionary: &[String],
    annotation_names: &[String],
    separator: &str,
    max_distance: i64,
) -> Vec<AnnotatedInterval> {
    let mut sorted = records.to_vec();
    sort_by_dictionary(&mut sorted, dictionary);
    let mut merged = Vec::new();
    let mut index = 0;
    while index < sorted.len() {
        let mut current = sorted[index].clone();
        index += 1;
        while index < sorted.len() {
            let next = &sorted[index];
            let agrees = annotation_names
                .iter()
                .all(|name| current.annotations.get(name) == next.annotations.get(name));
            if current.contig != next.contig || distance(&current, next) > max_distance || !agrees {
                break;
            }
            current = merge(&current, next, separator);
            index += 1;
        }
        merged.push(current);
    }
    merged
}

/// The file `MergeAnnotatedRegionsByAnnotation` writes, which goes through the writer rather than
/// the collection: three column names of the caller's choosing, the annotations of the FIRST
/// region, and no SAM header at all.
pub fn write_without_header(
    records: &[AnnotatedInterval],
    contig_column: &str,
    start_column: &str,
    end_column: &str,
) -> Result<String, CollectionError> {
    let first = records.first().ok_or(CollectionError::NoRecords)?;
    let annotations: Vec<String> = first.annotations.keys().cloned().collect();
    let mut columns = vec![
        contig_column.to_string(),
        start_column.to_string(),
        end_column.to_string(),
    ];
    columns.extend(annotations.iter().cloned());
    let mut text = columns.join("\t");
    text.push('\n');
    for record in records {
        let mut fields = vec![
            record.contig.clone(),
            record.start.to_string(),
            record.end.to_string(),
        ];
        for annotation in &annotations {
            fields.push(
                record
                    .annotations
                    .get(annotation)
                    .cloned()
                    .unwrap_or_default(),
            );
        }
        text.push_str(&fields.join("\t"));
        text.push('\n');
    }
    Ok(text)
}
