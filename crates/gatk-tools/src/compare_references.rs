//! `CompareReferences`, ported from
//! `org.broadinstitute.hellbender.tools.reference.CompareReferences`,
//! `ReferenceSequenceTable` and `ReferencePair` (GATK 4.7.0.0; all three files are unchanged
//! since 4.6.2.0).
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
//!
//! # Reading this file without reading Rust
//!
//! - `&[Reference]` is a borrowed, read-only view of a list; the caller keeps ownership.
//! - `Option<String>` is "a string or nothing": a cell is `None` where the Java's table entry is
//!   empty and prints `---`.
//! - `Result<T, TableError>` is "a value or a refusal", and `?` hands the refusal to the caller.
//! - `BTreeSet<Status>` is a sorted set; with `#[derive(Ord)]` on the enum it iterates in
//!   declaration order, which is what `EnumSet` does.
//! - `Some(md5) if !md5.is_empty() =>` is a `match` case with an extra guard.
//! - `a ^ b` on two `bool`s is exclusive or, as in Java.

use std::collections::BTreeSet;

/// `ReferenceSequenceTable.MISSING_ENTRY_DISPLAY_STRING`.
pub const MISSING_ENTRY: &str = "---";

/// One reference, as the table reads it: the file's name and its dictionary.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    /// `getReferenceColumnName`, which is the file NAME and not the path.
    pub column: String,
    /// The dictionary's records, in its own order.
    pub sequences: Vec<Sequence>,
}

/// One `@SQ` line, as far as the comparison reads one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sequence {
    /// `getSequenceName()`.
    pub name: String,
    /// `getSequenceLength()`.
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
    /// `USE_DICT`: the dictionary's `M5` only; a missing one is refused.
    UseDict,
    /// `RECALCULATE_IF_MISSING`: the dictionary's `M5`, or the sequence's own digest without one.
    RecalculateIfMissing,
    /// `ALWAYS_RECALCULATE`: the sequence's own digest, whatever the dictionary says.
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

/// The refusals as `Main` prints them: `UserException`s, so the run ends at status two with the
/// decorated message.
impl TableError {
    /// Both refusals are `UserException.BadInput`.
    pub fn java_class(&self) -> &str {
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
    }

    /// The message, with the `"Bad input: "` prefix `BadInput` adds.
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
    /// The key.
    pub md5: String,
    /// The length of the first sequence that created the row.
    pub length: i64,
    /// The sequence's name in each reference, in the references' own order, or `None` for a
    /// reference that does not have it.
    pub cells: Vec<Option<String>>,
}

/// How a row is read out when the tables are written.
impl Row {
    /// The cell as the table prints it.
    pub fn cell(&self, index: usize) -> &str {
        self.cells[index].as_deref().unwrap_or(MISSING_ENTRY)
    }
}

/// The built table, in MD5 insertion order, which is the order the rows are written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Table {
    /// `MD5`, `Length`, then one column per reference.
    pub columns: Vec<String>,
    /// `tableByMD5.values()`, a `LinkedHashMap` in the Java.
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
///
/// ```java
/// if (!tableByMD5.containsKey(md5)) {
///     newRow = new TableRow(md5, length, new ArrayList<>(referenceDictionaries.keySet()));
///     tableByMD5.put(md5, newRow);
/// }
/// tableByMD5.get(md5).add(newEntry);
/// ```
///
/// The `LinkedHashMap` is a list searched by MD5 here: insertion order is what both iterate in.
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
    /// `EXACT_MATCH`.
    ExactMatch,
    /// `DIFFER_IN_SEQUENCE_NAMES`: one MD5 under two names.
    DifferInSequenceNames,
    /// `DIFFER_IN_SEQUENCE`: one name over two MD5s.
    DifferInSequence,
    /// `DIFFER_IN_SEQUENCES_PRESENT`: a sequence in one reference and not the other.
    DifferInSequencesPresent,
    /// `SUPERSET`: "ref1 is a superset of ref2".
    Superset,
    /// `SUBSET`.
    Subset,
}

/// `ReferencePair.Status`'s constants, which the analysis prints by their Java names.
impl Status {
    /// The constant's `name()`.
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
    /// `getRef1AsString()`: the first reference's column name.
    pub first: String,
    /// `getRef2AsString()`.
    pub second: String,
    /// A `BTreeSet` so the order is the enum's, which is what `EnumSet` gives the printing.
    pub analysis: BTreeSet<Status>,
}

/// The pair as the tool's standard output shows it.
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
    // `analysis = EnumSet.of(Status.EXACT_MATCH);` in the `ReferencePair` constructor.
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
/// one reference, in the dictionary's own order. What is under each name is a `HashSet<TableRow>`,
/// and there this port stops short of the reference: `TableRow.hashCode` is `Objects.hash(md5)`,
/// so the set's iteration order is a `java.util.HashSet`'s over a hash this repository has not
/// measured. A name that reaches more than one row is therefore printed here in the TABLE's row
/// order, which is the reference's answer only when the set holds one row.
///
/// That case is the whole of `--only-display-differing-sequences`, which prints exactly the names
/// with more than one row, so the flag's `true` value is where the gap lives. It is declared
/// rather than guessed: no row of this tool's covering array reaches it, because the corpus's two
/// references share no sequence name.
pub fn write_by_sequence_name(
    table: &Table,
    references: &[Reference],
    only_differing: bool,
) -> String {
    let mut out = String::from("*********************************************************\n");
    out.push_str("Name \tMD5 \tReference\n");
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

/// `runFindSNPS`'s selection: each name `queryBySequenceName` finds under exactly two MD5s, with
/// its length. Two rows of different lengths are skipped (the reference logs and moves on).
pub fn snp_candidates(table: &Table, references: &[Reference]) -> Vec<(String, i64)> {
    let mut candidates = Vec::new();
    // `getAllSequenceNames`, so the candidates come out in the order the reference writes them.
    for name in sequence_names(references) {
        // `queryBySequenceName`: every row some reference names this sequence in.
        let rows: Vec<&Row> = table
            .rows
            .iter()
            .filter(|row| {
                row.cells
                    .iter()
                    .any(|cell| cell.as_deref() == Some(name.as_str()))
            })
            .collect();
        // `rows.size() == 2`: the name under two MD5s, one per reference. A slice pattern
        // `[first, second]` matches a list of exactly two and names both. Unequal lengths are
        // the reference's `logger.warn` and `continue`.
        if let [first, second] = rows.as_slice() {
            if first.length == second.length {
                candidates.push((name, first.length));
            }
        }
    }
    candidates
}

/// `FindSNPsOnlyTableWriter`: one row per base that differs, at its 1-based position, each base
/// as the file has it (`ReferenceDataSource.of(path, true)` keeps case and IUPAC codes).
pub fn find_snps_table(
    first: &str,
    second: &str,
    sequences: &[(String, Vec<u8>, Vec<u8>)],
) -> String {
    let mut out = format!("Sequence Name\tPosition\t{first}\t{second}\n");
    // The reference walks two base iterators side by side with a 1-based `position++`; `zip`
    // is that walk, and `index + 1` that position. The two sequences have the same length here,
    // which is what the reference's `ShouldNeverReachHereException` after the loop asserts.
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

/// `ReferenceUtils.calculateMD5`: every base upper-cased, and the digest printed as a
/// `BigInteger` left-padded to thirty-two characters.
///
/// ```java
/// String hash = new BigInteger(1, md5.digest()).toString(16);
/// if (hash.length() != 32) {
///     final String zeros = "00000000000000000000000000000000";
///     hash = zeros.substring(0, 32 - hash.length()) + hash;
/// }
/// ```
///
/// The padding puts back exactly the leading zeroes `toString(16)` dropped, so the result is the
/// plain 32-character lower-case hex of the digest for every input.
pub fn calculate_md5(bases: &[u8]) -> String {
    use md5::Digest;
    let mut digest = md5::Md5::new();
    for base in bases {
        digest.update([base.to_ascii_uppercase()]);
    }
    // Hex per byte, then the leading zeroes dropped and the string left-padded back to 32: the
    // Java's `BigInteger` round trip spelled out, which returns the hex unchanged.
    let bytes = digest.finalize();
    let hash = bytes
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect::<String>();
    let trimmed = hash.trim_start_matches('0');
    format!("{:0>32}", trimmed)
}
