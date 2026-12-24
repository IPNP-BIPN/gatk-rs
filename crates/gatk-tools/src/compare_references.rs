//! `CompareReferences`, ported from
//! `org.broadinstitute.hellbender.tools.reference.CompareReferences`,
//! `ReferenceSequenceTable` and `ReferencePair` (GATK 4.6.2.0).
//!
//! Several references compared by the MD5 of each sequence.
//!
//! # The table is keyed by MD5
//!
//! Two references whose sequences agree base for base share one row however differently they name
//! them, and one name over two different sequences is two rows. That is the whole design: the
//! names are the CELLS, not the keys.
//!
//! # The analysis removes a flag and then adds others
//!
//! ```java
//! analysis = EnumSet.of(Status.EXACT_MATCH);
//! ```
//!
//! Every pair starts as an exact match and loses that on the first disagreement, so a pair can end
//! up carrying two flags at once. And the printing is `EnumSet` order, which is the enum's
//! declaration order rather than the order they were added, so `DIFFER_IN_SEQUENCE_NAMES` always
//! precedes `DIFFER_IN_SEQUENCES_PRESENT`.
//!
//! # Superset and subset are a replacement, not a conclusion
//!
//! `DIFFER_IN_SEQUENCES_PRESENT` is REMOVED and one of the two added, but only when every missing
//! entry points the same way AND no naming discrepancy was found. A pair that both renames and
//! omits keeps both flags, which the golden's three-reference run shows.
//!
//! # The MD5 mode decides what is read
//!
//! `USE_DICT` refuses a dictionary with no `M5` and TRUSTS one that lies, which produces a table
//! with a row per lie. `ALWAYS_RECALCULATE` ignores what the dictionary says.

use gatk_engine::java_hash::{hash_map_order, string_hash_code};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::VariantContext;
use std::collections::BTreeSet;

/// `ReferenceSequenceTable.MISSING_ENTRY_DISPLAY_STRING`.
pub const MISSING_ENTRY: &str = "---";

/// One reference, as the table reads it: the file's name and its dictionary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    /// `getReferenceColumnName`, which is the file NAME and not the path.
    pub column: String,
    pub sequences: Vec<Sequence>,
}

/// One `@SQ` line, as far as the comparison reads one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sequence {
    pub name: String,
    pub length: i64,
    /// `M5`, absent when the dictionary has none.
    pub md5: Option<String>,
    /// What recalculating would give, which the fixtures carry so the modes can be compared
    /// without a fasta reader here.
    pub calculated_md5: String,
}

/// `CompareReferences.MD5CalculationMode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Md5Mode {
    UseDict,
    RecalculateIfMissing,
    AlwaysRecalculate,
}

/// What the table refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TableError {
    /// `USE_DICT` over a sequence with no `M5`.
    MissingMd5 { sequence: String },
    /// A name found in more than two rows for one pair.
    DuplicateSequence {
        sequence: String,
        first: String,
        second: String,
    },
}

impl TableError {
    pub fn java_class(&self) -> &str {
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
    }

    pub fn message(&self) -> String {
        match self {
            TableError::MissingMd5 { sequence } => format!(
                "Bad input: Running in USE_DICT mode, but MD5 missing for sequence {sequence}. Run \
                 --md5-calculation-mode with a different mode to recalculate MD5."
            ),
            TableError::DuplicateSequence {
                sequence,
                first,
                second,
            } => format!(
                "Bad input: Duplicate of sequence '{sequence}' found in {first} or {second}."
            ),
        }
    }
}

/// One row of the table: an MD5, a length, and one cell per reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub md5: String,
    pub length: i64,
    /// The sequence's name in each reference, in the references' own order, or `None` for a
    /// reference that does not have it.
    pub cells: Vec<Option<String>>,
}

impl Row {
    /// The cell as the table prints it.
    pub fn cell(&self, index: usize) -> &str {
        self.cells[index].as_deref().unwrap_or(MISSING_ENTRY)
    }
}

/// The built table, in MD5 insertion order, which is the order the rows are written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Table {
    pub columns: Vec<String>,
    pub rows: Vec<Row>,
}

/// `getMD5ForRecord`, whose answer depends on the mode alone.
fn md5_of(sequence: &Sequence, mode: Md5Mode) -> Result<String, TableError> {
    match mode {
        Md5Mode::UseDict => match &sequence.md5 {
            Some(md5) if !md5.is_empty() => Ok(md5.clone()),
            _ => Err(TableError::MissingMd5 {
                sequence: sequence.name.clone(),
            }),
        },
        Md5Mode::RecalculateIfMissing => match &sequence.md5 {
            Some(md5) if !md5.is_empty() => Ok(md5.clone()),
            _ => Ok(sequence.calculated_md5.clone()),
        },
        Md5Mode::AlwaysRecalculate => Ok(sequence.calculated_md5.clone()),
    }
}

/// `ReferenceSequenceTable.build`.
pub fn build(references: &[Reference], mode: Md5Mode) -> Result<Table, TableError> {
    let mut columns = vec!["MD5".to_string(), "Length".to_string()];
    for reference in references {
        columns.push(reference.column.clone());
    }
    let mut rows: Vec<Row> = Vec::new();
    for (index, reference) in references.iter().enumerate() {
        for sequence in &reference.sequences {
            let md5 = md5_of(sequence, mode)?;
            let position = match rows.iter().position(|row| row.md5 == md5) {
                Some(position) => position,
                None => {
                    rows.push(Row {
                        md5: md5.clone(),
                        length: sequence.length,
                        cells: vec![None; references.len()],
                    });
                    rows.len() - 1
                }
            };
            rows[position].cells[index] = Some(sequence.name.clone());
        }
    }
    Ok(Table { columns, rows })
}

/// `ReferencePair.Status`, in the enum's own declaration order, which is also `EnumSet`'s.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Status {
    ExactMatch,
    DifferInSequenceNames,
    DifferInSequence,
    DifferInSequencesPresent,
    Superset,
    Subset,
}

impl Status {
    pub fn name(&self) -> &'static str {
        match self {
            Status::ExactMatch => "EXACT_MATCH",
            Status::DifferInSequenceNames => "DIFFER_IN_SEQUENCE_NAMES",
            Status::DifferInSequence => "DIFFER_IN_SEQUENCE",
            Status::DifferInSequencesPresent => "DIFFER_IN_SEQUENCES_PRESENT",
            Status::Superset => "SUPERSET",
            Status::Subset => "SUBSET",
        }
    }
}

/// One compared pair and what the analysis concluded.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Pair {
    pub first: String,
    pub second: String,
    /// A `BTreeSet` so the order is the enum's, which is what `EnumSet` gives the printing.
    pub analysis: BTreeSet<Status>,
}

impl Pair {
    /// `ReferencePair.toString`.
    pub fn rendered(&self) -> String {
        let mut out = format!("REFERENCE PAIR: {}, {}\nStatus:\n", self.first, self.second);
        for status in &self.analysis {
            out.push_str(&format!("\t{}\n", status.name()));
        }
        out
    }
}

/// `compareAllReferences`: every pair in index order, analysed.
pub fn compare_all(table: &Table, references: &[Reference]) -> Result<Vec<Pair>, TableError> {
    let mut pairs = Vec::new();
    for first in 0..references.len() {
        for second in (first + 1)..references.len() {
            pairs.push(analyse(table, references, first, second)?);
        }
    }
    Ok(pairs)
}

/// `analyzeTable` for one pair.
fn analyse(
    table: &Table,
    references: &[Reference],
    first: usize,
    second: usize,
) -> Result<Pair, TableError> {
    let mut analysis: BTreeSet<Status> = BTreeSet::new();
    analysis.insert(Status::ExactMatch);

    for row in &table.rows {
        let left = row.cell(first);
        let right = row.cell(second);
        if left != right {
            analysis.remove(&Status::ExactMatch);
        }
        // Both present and different is the same sequence under two names.
        if left != right && row.cells[first].is_some() && row.cells[second].is_some() {
            analysis.insert(Status::DifferInSequenceNames);
        }
    }

    let mut superset = false;
    let mut subset = false;
    // `tableBySequenceName.keySet()`, which is every name either reference used, in the order the
    // build met them.
    let mut names: Vec<&str> = Vec::new();
    for reference in references {
        for sequence in &reference.sequences {
            if !names.contains(&sequence.name.as_str()) {
                names.push(&sequence.name);
            }
        }
    }
    for name in names {
        let mut found_in_one = 0;
        for row in &table.rows {
            let left = row.cell(first);
            let right = row.cell(second);
            if !(left == name || right == name) {
                continue;
            }
            let left_empty = row.cells[first].is_none();
            let right_empty = row.cells[second].is_none();
            if ((left == name) ^ (right == name)) && (left_empty ^ right_empty) {
                found_in_one += 1;
            }
            if left_empty ^ right_empty {
                if left_empty {
                    subset = true;
                } else {
                    superset = true;
                }
            }
        }
        match found_in_one {
            2 => {
                analysis.insert(Status::DifferInSequence);
            }
            1 => {
                analysis.insert(Status::DifferInSequencesPresent);
            }
            count if count > 2 => {
                return Err(TableError::DuplicateSequence {
                    sequence: name.to_string(),
                    first: references[first].column.clone(),
                    second: references[second].column.clone(),
                })
            }
            _ => {}
        }
    }

    if (superset ^ subset) && !analysis.contains(&Status::DifferInSequenceNames) {
        analysis.remove(&Status::DifferInSequencesPresent);
        if superset {
            analysis.insert(Status::Superset);
        } else {
            analysis.insert(Status::Subset);
        }
    }

    Ok(Pair {
        first: references[first].column.clone(),
        second: references[second].column.clone(),
        analysis,
    })
}

/// `writeTable`: the tab-delimited file, header included.
pub fn write_table(table: &Table) -> String {
    let mut out = table.columns.join("\t");
    out.push('\n');
    for row in &table.rows {
        out.push_str(&row.md5);
        out.push('\t');
        out.push_str(&row.length.to_string());
        for index in 0..row.cells.len() {
            out.push('\t');
            out.push_str(row.cell(index));
        }
        out.push('\n');
    }
    out
}

/// `writeTableBySequenceName`, which is `--display-sequences-by-name`.
///
/// The names come out in the order the table met them, which is `tableBySequenceName`'s: a
/// `LinkedHashMap`, so insertion order, and the insertion runs reference by reference and, inside
/// one reference, in the dictionary's own order. What is under each name is a `HashSet<TableRow>`
/// filled reference by reference, and `TableRow.hashCode` is `Objects.hash(md5)`: a name with two
/// MD5s prints them in that set's order, not the table's.
pub fn write_by_sequence_name(
    table: &Table,
    references: &[Reference],
    only_differing: bool,
) -> String {
    let mut out = String::from("*********************************************************\n");
    out.push_str("Name \tMD5 \tReference\n");
    for name in sequence_names(references) {
        let mut rows: Vec<(usize, &Row)> = table
            .rows
            .iter()
            .filter_map(|row| {
                let first = row
                    .cells
                    .iter()
                    .position(|cell| cell.as_deref() == Some(name.as_str()))?;
                Some((first, row))
            })
            .collect();
        rows.sort_by_key(|(first, _)| *first);
        let hashed: Vec<(&Row, i32)> = rows
            .iter()
            .map(|(_, row)| (*row, 31i32.wrapping_add(string_hash_code(&row.md5))))
            .collect();
        // Refused only past eight of one name's MD5s in one bucket of 64 or more.
        let rows = hash_map_order(&hashed)
            .unwrap_or_else(|_| hashed.iter().map(|(row, _)| *row).collect());
        if only_differing && rows.len() <= 1 {
            continue;
        }
        out.push_str(&name);
        for row in rows {
            out.push_str("\n\t");
            out.push_str(&row.md5);
            out.push('\t');
            // `entries[i].getColumnValue().equals(sequenceName)`: only the references that carry
            // the name under THIS md5 are named, so a row prints one column per matching cell.
            for index in 0..row.cells.len() {
                if row.cells[index].as_deref() == Some(name.as_str()) {
                    out.push_str(&table.columns[index + 2]);
                    out.push('\t');
                }
            }
        }
        out.push('\n');
    }
    out
}

/// Each name `queryBySequenceName` finds under exactly two MD5s, with those two rows.
fn mismatching<'a>(table: &'a Table, references: &[Reference]) -> Vec<(String, [&'a Row; 2])> {
    let mut found = Vec::new();
    for name in sequence_names(references) {
        let rows: Vec<&Row> = table
            .rows
            .iter()
            .filter(|row| {
                row.cells
                    .iter()
                    .any(|cell| cell.as_deref() == Some(name.as_str()))
            })
            .collect();
        if let [first, second] = rows[..] {
            found.push((name, [first, second]));
        }
    }
    found
}

/// `runFindSNPS`'s selection: the mismatching names, with their length. Two rows of different
/// lengths are skipped (the reference logs and moves on).
pub fn snp_candidates(table: &Table, references: &[Reference]) -> Vec<(String, i64)> {
    mismatching(table, references)
        .into_iter()
        .filter(|(_, [first, second])| first.length == second.length)
        .map(|(name, [first, _])| (name, first.length))
        .collect()
}

/// `runFullAlignment`'s selection: the mismatching names, whatever their lengths.
pub fn alignment_candidates(table: &Table, references: &[Reference]) -> Vec<String> {
    mismatching(table, references)
        .into_iter()
        .map(|(name, _)| name)
        .collect()
}

/// Why `convertSnpsFileToVCF` stopped: the Java exception and its message.
#[derive(Debug, PartialEq, Eq)]
pub struct SnpsError {
    pub java_class: &'static str,
    pub message: String,
}

fn illegal_argument(message: String) -> SnpsError {
    SnpsError {
        java_class: "java.lang.IllegalArgumentException",
        message,
    }
}

/// An indel being joined from consecutive rows of the table, `MummerIndel`.
struct Indel {
    contig: String,
    start: i64,
    reference: String,
    alternate: String,
    insertion: bool,
}

impl Indel {
    fn record(&self) -> Result<VariantContext, SnpsError> {
        record(&self.contig, self.start, &self.reference, &self.alternate)
    }
}

fn record(
    contig: &str,
    start: i64,
    reference: &str,
    alt: &str,
) -> Result<VariantContext, SnpsError> {
    let allele = |bases: &str, is_ref| {
        Allele::from_str(bases, is_ref).map_err(|error| illegal_argument(error.to_string()))
    };
    let alleles = vec![allele(reference, true)?, allele(alt, false)?];
    Ok(VariantContext::new(contig, start, alleles))
}

/// `convertSnpsFileToVCF`: the rows of `show-snps -rlTH`, one a base, as records. Rows of an
/// insertion share a position and those of a deletion follow each other; both are joined into one
/// record with the reference's base before it, from `base(contig, position)`. The records made
/// before a failure come with it, since the reference has written them.
///
/// GATK's own arithmetic is kept: `show-snps` gives an insertion the position of the base BEFORE
/// it, GATK takes the base before that one, and the record sits one base too far left. Joining looks
/// at the position alone, so the rows of two contigs can meet in one record.
pub fn snps_to_records(
    table: &str,
    mut base: impl FnMut(&str, i64) -> Result<String, SnpsError>,
) -> (Vec<VariantContext>, Option<SnpsError>) {
    let mut records = Vec::new();
    let failure = joined_rows(table, &mut base, &mut records).err();
    (records, failure)
}

fn joined_rows(
    table: &str,
    base: &mut impl FnMut(&str, i64) -> Result<String, SnpsError>,
    records: &mut Vec<VariantContext>,
) -> Result<(), SnpsError> {
    let mut open: Option<Indel> = None;
    let mut previous = -1;
    for line in table.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        let [position, reference, alt, contig] = [0, 1, 2, 12].map(|at| fields.get(at).copied());
        let (Some(position), Some(reference), Some(alt), Some(contig)) =
            (position, reference, alt, contig)
        else {
            return Err(SnpsError {
                java_class: "java.lang.ArrayIndexOutOfBoundsException",
                message: format!("Index 12 out of bounds for length {}", fields.len()),
            });
        };
        let position: i64 = position.parse().map_err(|_| SnpsError {
            java_class: "org.broadinstitute.hellbender.exceptions.UserException",
            message: "Expected integer position, but found non-integer value.".to_string(),
        })?;
        let insertion = reference == "." && alt != ".";
        if !insertion && (reference == "." || alt != ".") {
            if let Some(indel) = open.take() {
                records.push(indel.record()?);
            }
            records.push(record(contig, position, reference, alt)?);
        } else {
            let next = if insertion { previous } else { previous + 1 };
            match &mut open {
                Some(indel) if indel.insertion == insertion && position == next => {
                    let grown = if insertion {
                        &mut indel.alternate
                    } else {
                        &mut indel.reference
                    };
                    grown.push_str(if insertion { alt } else { reference });
                }
                _ => {
                    if let Some(indel) = open.take() {
                        records.push(indel.record()?);
                    }
                    let start = position - 1;
                    if start < 1 {
                        return Err(illegal_argument(format!(
                            "Invalid interval. Contig:{contig} start:{start} end:{start}"
                        )));
                    }
                    let padding = base(contig, start)?;
                    let bases = |more: &str| format!("{padding}{more}");
                    open = Some(Indel {
                        contig: contig.to_string(),
                        start,
                        reference: bases(if insertion { "" } else { reference }),
                        alternate: bases(if insertion { alt } else { "" }),
                        insertion,
                    });
                }
            }
        }
        previous = position;
    }
    if let Some(indel) = open {
        records.push(indel.record()?);
    }
    Ok(())
}

/// `FindSNPsOnlyTableWriter`: one row per base that differs, at its 1-based position, each base
/// as the file has it (`ReferenceDataSource.of(path, true)` keeps case and IUPAC codes).
pub fn find_snps_table(
    first: &str,
    second: &str,
    sequences: &[(String, Vec<u8>, Vec<u8>)],
) -> String {
    let mut out = format!("Sequence Name\tPosition\t{first}\t{second}\n");
    for (name, ours, theirs) in sequences {
        for (index, (a, b)) in ours.iter().zip(theirs).enumerate() {
            if a != b {
                out.push_str(&format!(
                    "{name}\t{}\t{}\t{}\n",
                    index + 1,
                    *a as char,
                    *b as char
                ));
            }
        }
    }
    out
}

/// `getAllSequenceNames`, in `tableBySequenceName`'s insertion order.
///
/// A name is met when its record is read, which is reference by reference and, inside one
/// reference, in the dictionary's own order. That is not the table's row order: a sequence a
/// later reference shares with an earlier one sits at the earlier row's position.
pub fn sequence_names(references: &[Reference]) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    for reference in references {
        for sequence in &reference.sequences {
            if !names.contains(&sequence.name) {
                names.push(sequence.name.clone());
            }
        }
    }
    names
}

/// `ReferenceUtils.calculateMD5` of a sequence read in `pieces`: every base upper-cased, and the digest printed as a
/// `BigInteger` left-padded to thirty-two characters rather than as fixed-width hex.
///
/// The two agree on every digest whose leading bytes are non-zero and differ on the rest, which is
/// why the padding is written out rather than left to a formatter.
pub fn calculate_md5<E>(pieces: impl Iterator<Item = Result<Vec<u8>, E>>) -> Result<String, E> {
    use md5::Digest;
    let mut digest = md5::Md5::new();
    for piece in pieces {
        digest.update(piece?.to_ascii_uppercase());
    }
    let bytes = digest.finalize();
    let hash = bytes
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    let trimmed = hash.trim_start_matches('0');
    Ok(format!("{:0>32}", trimmed))
}
