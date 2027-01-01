//! `TableWriter` and `TableReader`, ported from `org.broadinstitute.hellbender.utils.tsv`
//! (GATK 4.7.0.0; `TableReader.java`, `TableWriter.java`, `DataLine.java` and `TableUtils.java`
//! are unchanged since 4.6.2.0).
//!
//! GATK's own table format, under every `.table` file the contamination tools read and write. It is
//! not a plain TSV: it is opencsv configured with a tab separator, a quote character and a
//! backslash escape, plus a comment convention that carries metadata.
//!
//! # Metadata is a tagged comment, and the tag is easy to miss
//!
//! ```java
//! if (commentText.startsWith(TableWriter.METADATA_TAG)) {
//!     final String[] keyAndValue = commentText.substring(...).split("=");
//!     metadata.put(keyAndValue[0], keyAndValue[1]);
//! }
//! ```
//!
//! The line is `#<METADATA>key=value`. A hand-written `#sample=s1` looks like metadata and is not.
//! And the map is filled by `processCommentLine` **itself**, so a subclass overriding that method
//! without calling super loses every pair: the same file read twice, once with an override and once
//! without, gives an empty map and `sample=s1`. Nothing in the signature says so, which is why the
//! reader here separates the two: [`Table::parse`] always collects the metadata, and the comments
//! are returned beside it rather than through a hook a caller can swallow.
//!
//! # A value is quoted only when it has to be
//!
//! Measured: a space and a comma pass through bare, a tab and a quote force quotes, a backslash is
//! escaped **and** forces quotes, and a value beginning with the comment prefix is written
//! unquoted.
//!
//! # The layout of a file
//!
//! - Comment lines (`#...`) may come before the header, between rows and after them. The first
//!   line that is **not** a comment is the header, and it fixes the column order; every later
//!   non-comment line is a row and must have exactly as many fields
//!   (`TableReader.fetchNextRecord`, the `mismatch between number of values` refusal).
//! - Metadata lines come first because the writer refuses them after the header:
//!   `Utils.validateArg(!headerWritten, "Metadata must precede the header.");`
//!   (`TableWriter.writeMetadata`).
//! - The header is written even when no record follows, because `close()` calls
//!   `writeHeaderIfApplies()` (golden `tsv_table.txt.gz`, `written empty`).
//! - A missing value is an empty field, read back as the empty string, not as a null
//!   (`read quoting 5 chr1,6,1.0,`). A number column with an empty field is refused only when it
//!   is asked for as a number (`error empty-number`).
//! - A double is `Double.toString`'s spelling, point included: `1.0`, `1.0E-7`, `1.0E21`, `NaN`,
//!   `Infinity` (`written doubles`, `read doubles`); see [`java_double_to_string`].
//!
//! # Reading this file without reading Rust
//!
//! - `Result<Table, TableError>` is "a `Table` or one of the refusals in [`TableError`]"; it is how
//!   this codebase models a method that throws. `Err(..)` is the throw, `Ok(..)` the return, and
//!   `?` after a call rethrows the caller's error unchanged.
//! - `match self { ... }` picks the branch for the variant at hand, and the compiler refuses a
//!   `match` that leaves a variant out, so every refusal has a message.
//! - `&str` is a borrowed, read-only string and `String` an owned one; `.to_string()` makes the
//!   owned copy a struct can keep. `&[String]` is a borrowed view of a `String[]`.
//! - `.iter().map(..).collect::<Vec<String>>()` is Java's `stream().map(..).collect(toList())`.

use std::borrow::Cow;
use std::collections::HashMap;
use std::fmt::Write as _;

/// `TableUtils.COLUMN_SEPARATOR`.
pub const COLUMN_SEPARATOR: char = '\t';
/// `TableUtils.COMMENT_PREFIX`.
pub const COMMENT_PREFIX: &str = "#";
/// `TableWriter.METADATA_TAG`, which follows the comment prefix.
pub const METADATA_TAG: &str = "<METADATA>";

/// What the reader refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TableError {
    /// A row whose column count is not the header's.
    ColumnCount {
        source: String,
        line: u64,
        values: usize,
        columns: usize,
    },
    /// A column the caller asked for and the header does not have.
    NoSuchColumn(String),
    /// A field asked for as a number that is not one. The message names the COLUMN and prints the
    /// offending value unquoted, so an empty field ends the sentence with a space.
    NotAnInteger {
        source: String,
        line: u64,
        column: String,
        value: String,
    },
    /// A file that ends before its column line, which `TableReader`'s constructor refuses. `line`
    /// counts the lines read before the end.
    NoHeader { source: String, line: u64 },
    /// A column line that names a column twice (`TableColumnCollection.checkNames`).
    /// It is thrown while the header is read, by a constructor given `IllegalArgumentException::new`, so
    /// it names neither the file nor the line where every other refusal of the reader does.
    RepeatedColumn(String),
}

impl TableError {
    /// The message the reference carries.
    pub fn message(&self) -> String {
        match self {
            TableError::ColumnCount {
                source,
                line,
                values,
                columns,
            } => format!(
                "format error in '{source}' at line {line}: mismatch between number of values in line ({values}) and number of columns ({columns})"
            ),
            TableError::NoSuchColumn(name) => format!("there is no such column: {name}"),
            TableError::NotAnInteger {
                source,
                line,
                column,
                value,
            } => format!(
                "format error in '{source}' at line {line}: expected int value for column {column} but found {value}"
            ),
            TableError::NoHeader { source, line } => format!(
                "format error in '{source}' at line {line}: premature end of table: header line not found"
            ),
            TableError::RepeatedColumn(name) => {
                format!("more than one column have the same name: {name}")
            }
        }
    }

    /// The Java class, which is not the same for all.
    pub fn java_class(&self) -> &'static str {
        match self {
            TableError::NoSuchColumn(_) => "java.lang.IllegalArgumentException",
            _ => "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        }
    }
}

/// One table: its columns, its rows, its metadata and the comments that were not metadata.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Table {
    pub columns: Vec<String>,
    pub rows: Vec<Vec<String>>,
    /// Every `#<METADATA>key=value`. A hash map, as the reference's is, so it keeps no order; a
    /// repeated key keeps the last value, as `metadata.put` does.
    pub metadata: HashMap<String, String>,
    /// Every comment line, tagged or not, with the prefix stripped.
    pub comments: Vec<String>,
    /// The line number each row was read from, which the numeric refusals name.
    pub row_lines: Vec<u64>,
}

impl Table {
    /// `TableReader`: the header, the rows and the comments of one file.
    ///
    /// `source` is the name the error messages use, which is the path the reference was given.
    ///
    /// A line is a comment by the reference's own test, made on the parsed fields and not on the
    /// raw text (`TableReader.isCommentLine`):
    ///
    /// ```java
    /// return line.length > 0 && line[0].startsWith(TableUtils.COMMENT_PREFIX);
    /// ```
    ///
    /// The first non-comment line becomes the header (`findAndProcessHeaderLine`), and each later
    /// one a row. The line number is 1-based and counts comment lines, which is what
    /// `LineNumberReader.getLineNumber()` gives the reference for a one-line record (golden
    /// `tsv_table.txt.gz`, `error short-row`: one comment, the header, then `at line 3`).
    pub fn parse(text: &str, source: &str) -> Result<Table, TableError> {
        let mut table = Table::default();
        let mut header_seen = false;

        // `.enumerate()` pairs each line with its 0-based index, Java's `for (int i ...)` beside
        // the element.
        for (index, line) in text.lines().enumerate() {
            let number = index as u64 + 1;
            let values = fields(line);
            // A comment is recognised **after** the line is parsed, on the first field, and its
            // text is rebuilt by joining the fields with tabs. So a metadata value holding a tab,
            // which the writer quotes, is still read as one comment and not as a row.
            if values[0].starts_with(COMMENT_PREFIX) {
                let mut comment = values[0][COMMENT_PREFIX.len()..].to_string();
                for value in &values[1..] {
                    comment.push(COLUMN_SEPARATOR);
                    comment.push_str(value);
                }
                // `if let Some(pair) = ...` runs the block only when the tag is there, with
                // `pair` bound to the text after it: Java's `startsWith` and `substring` in one.
                if let Some(pair) = comment.strip_prefix(METADATA_TAG) {
                    // `split("=")` with no limit, so a value containing `=` keeps only its first
                    // piece, and the reference would throw on a line with no `=` at all.
                    let mut pieces = pair.split('=');
                    if let (Some(key), Some(value)) = (pieces.next(), pieces.next()) {
                        table.metadata.insert(key.to_string(), value.to_string());
                    }
                }
                table.comments.push(comment);
                continue;
            }
            if !header_seen {
                table.columns = values.into_iter().map(Cow::into_owned).collect();
                check_names(&table.columns)?;
                header_seen = true;
                continue;
            }
            // `isHeaderLine`: the column line again is not a row.
            // ```java
            // protected boolean isHeaderLine(final String[] line) { return columns.matchesExactly(line); }
            // ```
            //
            // Tables that were put end to end carry the line again, and it is passed over without a word.
            if values == table.columns {
                continue;
            }
            if values.len() != table.columns.len() {
                return Err(TableError::ColumnCount {
                    source: source.to_string(),
                    line: number,
                    values: values.len(),
                    columns: table.columns.len(),
                });
            }
            table
                .rows
                .push(values.into_iter().map(Cow::into_owned).collect());
            table.row_lines.push(number);
        }
        if !header_seen {
            return Err(TableError::NoHeader {
                source: source.to_string(),
                line: text.lines().count() as u64,
            });
        }
        Ok(table)
    }

    /// `DataLine.get(columnName)`: the field under a named column, or `IllegalArgumentException`
    /// with `"there is no such column: " + columnName` (`DataLine.columnIndex`).
    ///
    /// `.position(..)` is the index of the first column with that name, or nothing; `.ok_or_else`
    /// turns the nothing into the refusal and `?` throws it. The `'a` marks say the returned text
    /// is borrowed from the row, so no copy is made.
    pub fn get<'a>(&'a self, row: &'a [String], column: &str) -> Result<&'a str, TableError> {
        let index = self
            .columns
            .iter()
            .position(|name| name == column)
            .ok_or_else(|| TableError::NoSuchColumn(column.to_string()))?;
        Ok(&row[index])
    }

    /// `DataLine.getInt(column)`, whose refusal names the column **and** the value (wrapped here):
    ///
    /// ```java
    /// throw formatErrorFactory.apply(String.format(
    ///         "expected int value for column %s but found %s",
    ///         columns.nameAt(index), get(index)));
    /// ```
    ///
    /// The value is printed bare, so an empty field ends the message with `found `
    /// (golden `tsv_table.txt.gz`, `error empty-number`).
    pub fn get_int(
        &self,
        row: &[String],
        column: &str,
        source: &str,
        line: u64,
    ) -> Result<i32, TableError> {
        let value = self.get(row, column)?;
        value.parse::<i32>().map_err(|_| TableError::NotAnInteger {
            source: source.to_string(),
            line,
            column: column.to_string(),
            value: value.to_string(),
        })
    }

    /// `DataLine.getDouble(column)`, whose refusal is the **int** getter's message:
    ///
    /// ```java
    /// throw formatErrorFactory.apply(String.format("expected int value for column %s but found %s", ...));
    /// ```
    ///
    /// The line is copied into the double getter, so a malformed frequency is reported as a bad
    /// integer. It reaches the user, so the port says the same thing.
    /// What is a number is `Double.parseDouble`'s to say: spaces around it, `NaN`, `Infinity`, `1d` and a
    /// hexadecimal float are, `inf` is not. Rust's own `parse::<f64>` draws that line elsewhere, hence
    /// `parse_java_double`.
    pub fn get_double(
        &self,
        row: &[String],
        column: &str,
        source: &str,
        line: u64,
    ) -> Result<f64, TableError> {
        let value = self.get(row, column)?;
        htsjdk_vcf::genotype_likelihoods::parse_java_double(value).ok_or_else(|| {
            TableError::NotAnInteger {
                source: source.to_string(),
                line,
                column: column.to_string(),
                value: value.to_string(),
            }
        })
    }
}

/// `TableColumnCollection.checkNames`: a column line that names a column twice is refused.
/// ```java
/// for (int i = 0; i < columnNames.length; i++) {
///     if (!columnNameSet.add(columnName)) {
///         throw exceptionFactory.apply("more than one column have the same name: " + columnNames[i]);
///     }
/// }
/// ```
///
/// The name reported is the first that repeats one before it. The Java's two other refusals do not
/// arise from a file: a line is split into one field at least, and a line that begins with the comment
/// prefix is no column line.
pub fn check_names(columns: &[String]) -> Result<(), TableError> {
    match (1..columns.len()).find(|&at| columns[..at].contains(&columns[at])) {
        Some(at) => Err(TableError::RepeatedColumn(columns[at].clone())),
        None => Ok(()),
    }
}

/// `TableWriter`: the metadata, the header and the rows.
///
/// The header is written whether or not any record follows, which is what an empty table with a
/// header shows.
///
/// Every line, metadata and header included, goes through the same quoting as a row, because the
/// reference hands each one to `CSVWriter.writeNext(..., false)`. `writeln!` appends a line to the
/// `String`; writing to a `String` cannot fail, and `let _ =` discards the `Result` it returns.
pub fn write_table(columns: &[&str], rows: &[Vec<String>], metadata: &[(&str, &str)]) -> String {
    let mut out = String::new();
    for (key, value) in metadata {
        // `writeComment` hands the whole line to the same csv writer a row goes through, so a
        // value holding a tab gets the **comment line** quoted rather than escaped in place.
        let _ = writeln!(
            out,
            "{}",
            quote_if_needed(&format!("{COMMENT_PREFIX}{METADATA_TAG}{key}={value}"))
        );
    }
    let _ = writeln!(
        out,
        "{}",
        columns
            .iter()
            .map(|column| quote_if_needed(column))
            .collect::<Vec<String>>()
            .join(&COLUMN_SEPARATOR.to_string())
    );
    for row in rows {
        let _ = writeln!(
            out,
            "{}",
            row.iter()
                .map(|value| quote_if_needed(value))
                .collect::<Vec<String>>()
                .join(&COLUMN_SEPARATOR.to_string())
        );
    }
    out
}

/// `DataLine.set(index, double)`, whose short form never survives.
///
/// ```java
/// final long rounded = Math.round(value);
/// if (rounded == value) {
///     set(index, Long.toString(rounded));
/// } else {
///     set(index, Double.toString(value));
/// }
/// return set(index, Double.toString(value));
/// ```
///
/// The `return` writes over whatever the branch above chose, so the rounding is dead: `1.0` is
/// written `1.0` and never `1` (golden `tsv_table.txt.gz`, `written doubles`, the `integral` row).
/// A port that read the intent rather than the code would differ on every integral frequency,
/// which is why this function is only `Double.toString`.
///
/// `DataLine.append(double)` is the method where the short form is live, because there the
/// branches return:
///
/// ```java
/// if (rounded == value) {
///     return append(Long.toString(rounded));
/// } else {
///     return append(Double.toString(value));
/// }
/// ```
///
/// so a writer that fills its line with `append` prints `1` where one using `set` prints `1.0`.
/// This function is the `set` spelling only.
///
/// Java 17's `Double.toString`, which is not always the shortest decimal that round-trips: it
/// can print a digit more, as at most powers of two, and `jmath` reproduces where.
pub fn java_double_to_string(value: f64) -> String {
    jmath::to_string::double_to_string(value)
}

/// opencsv's `processLine` with `applyQuotesToAll = false`.
///
/// A value is quoted when it holds the separator, a quote, a newline or a backslash; inside the
/// quotes a quote and a backslash are escaped with a backslash. A comma and a space force nothing,
/// which a port that reused a CSV writer would get wrong in the other direction. opencsv has no
/// local source; the rule is the one the golden measures (`written quoting`: the value
/// `has a \backslash` is written `"has a \\backslash"`).
pub fn quote_if_needed(value: &str) -> String {
    let needs_quotes = value.contains(COLUMN_SEPARATOR)
        || value.contains('"')
        || value.contains('\n')
        || value.contains('\\');
    if !needs_quotes {
        return value.to_string();
    }
    let mut out = String::with_capacity(value.len() + 2);
    out.push('"');
    for character in value.chars() {
        if character == '"' || character == '\\' {
            out.push('\\');
        }
        out.push(character);
    }
    out.push('"');
    out
}

/// The fields of one line of a table, copied only where a quote makes [`split_line`] rebuild them.
/// opencsv is a state machine over the characters, and only a quote changes its state: without one, a
/// line is what stands between its tabs. That is nearly every line of a table, and none of its
/// fields is copied until somebody keeps it.
///
/// `Cow` is "borrowed or owned": a field that is a stretch of the line points into it, and a field that
/// had to be rebuilt holds its own text. Whoever reads it does not see which.
pub fn fields(line: &str) -> Vec<Cow<'_, str>> {
    if line.contains('"') {
        split_line(line).into_iter().map(Cow::Owned).collect()
    } else {
        line.split(COLUMN_SEPARATOR).map(Cow::Borrowed).collect()
    }
}

/// opencsv's parser: tab-separated, with quotes and backslash escapes.
///
/// As written here: a `"` anywhere toggles quoting and is dropped; a backslash inside quotes is
/// dropped and the character after it kept literally; a tab outside quotes ends the field. The
/// result always has at least one field, so an empty line is one empty field, not a skipped line.
///
/// `while let Some(c) = characters.next()` loops until the iterator is exhausted (`.peekable()`
/// would allow a look ahead; nothing here uses it). A `match` arm with
/// `if ...` after its pattern only applies when that condition also holds.
/// `std::mem::take(&mut current)` hands over the field built so far and leaves an empty one behind.
pub fn split_line(line: &str) -> Vec<String> {
    let mut values = Vec::new();
    let mut current = String::new();
    let mut in_quotes = false;
    let mut characters = line.chars().peekable();

    while let Some(character) = characters.next() {
        match character {
            '\\' if in_quotes => {
                if let Some(next) = characters.next() {
                    current.push(next);
                }
            }
            '"' => in_quotes = !in_quotes,
            c if c == COLUMN_SEPARATOR && !in_quotes => {
                values.push(std::mem::take(&mut current));
            }
            c => current.push(c),
        }
    }
    values.push(current);
    values
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_tab_and_a_quote_force_quotes_and_a_comma_does_not() {
        assert_eq!(quote_if_needed("has a space"), "has a space");
        assert_eq!(quote_if_needed("has a , comma"), "has a , comma");
        assert_eq!(quote_if_needed("has\ta tab"), "\"has\ta tab\"");
        assert_eq!(
            quote_if_needed("has a \"quote\""),
            "\"has a \\\"quote\\\"\""
        );
        assert_eq!(quote_if_needed("#comment"), "#comment");
        assert_eq!(quote_if_needed(""), "");
    }

    #[test]
    fn a_hand_written_comment_is_not_metadata() {
        let tagged = Table::parse("#<METADATA>sample=s1\na\tb\n1\t2\n", "x").expect("parses");
        assert_eq!(
            tagged.metadata.get("sample").map(String::as_str),
            Some("s1")
        );

        let untagged = Table::parse("#sample=s1\na\tb\n1\t2\n", "x").expect("parses");
        assert!(untagged.metadata.is_empty());
        // It is still kept as a comment.
        assert_eq!(untagged.comments, vec!["sample=s1".to_string()]);
    }

    #[test]
    fn a_row_of_the_wrong_width_names_the_line_and_the_counts() {
        let error = Table::parse("a\tb\tc\n1\t2\n", "file.table").unwrap_err();
        assert_eq!(
            error.message(),
            "format error in 'file.table' at line 2: mismatch between number of values in line (2) and number of columns (3)"
        );
    }

    #[test]
    fn a_column_line_counts_once_and_names_a_column_once() {
        let table = Table::parse("a\tb\n1\t2\na\tb\n3\t4\n", "x").expect("parses");
        assert_eq!((table.rows.len(), table.row_lines), (2, vec![2, 4]));
        let error = Table::parse("a\tb\ta\n1\t2\t3\n", "x").unwrap_err();
        assert_eq!(error, TableError::RepeatedColumn("a".to_string()));
    }

    #[test]
    fn a_double_that_is_none_is_reported_as_an_int() {
        let table = Table::parse("a\n1.5x\n 1e-3f \n", "file.table").expect("parses");
        let double = |row: usize| table.get_double(&table.rows[row], "a", "file.table", 2);
        assert_eq!(
            double(0).unwrap_err().message(),
            "format error in 'file.table' at line 2: expected int value for column a but found 1.5x"
        );
        assert_eq!(double(1), Ok(1e-3));
    }

    #[test]
    fn a_missing_column_is_a_different_class_from_a_bad_row() {
        let table = Table::parse("a\tb\n1\t2\n", "x").expect("parses");
        let error = table.get(&table.rows[0], "c").unwrap_err();
        assert_eq!(error.java_class(), "java.lang.IllegalArgumentException");
        assert_eq!(error.message(), "there is no such column: c");
    }

    #[test]
    fn a_double_keeps_its_point_and_the_short_form_is_dead_code() {
        assert_eq!(java_double_to_string(1.0), "1.0");
        assert_eq!(java_double_to_string(0.0), "0.0");
        assert_eq!(java_double_to_string(-0.0), "-0.0");
        assert_eq!(java_double_to_string(1.0 / 3.0), "0.3333333333333333");
        assert_eq!(java_double_to_string(1e-7), "1.0E-7");
        assert_eq!(java_double_to_string(1e21), "1.0E21");
        assert_eq!(java_double_to_string(f64::NAN), "NaN");
        assert_eq!(java_double_to_string(f64::INFINITY), "Infinity");
        assert_eq!(java_double_to_string(f64::NEG_INFINITY), "-Infinity");
    }

    #[test]
    fn a_metadata_value_with_a_tab_quotes_the_whole_comment_line() {
        let text = write_table(&["a"], &[], &[("SAMPLE", "has\ta tab")]);
        assert!(
            text.starts_with("\"#<METADATA>SAMPLE=has\ta tab\"\n"),
            "{text}"
        );
        // And it is read back as one comment, not as a row.
        let table = Table::parse(&text, "x").expect("parses");
        assert_eq!(
            table.metadata.get("SAMPLE").map(String::as_str),
            Some("has\ta tab")
        );
        assert!(table.rows.is_empty());
    }

    #[test]
    fn the_header_is_written_even_with_no_rows() {
        let text = write_table(&["a", "b"], &[], &[("sample", "s1")]);
        assert_eq!(text, "#<METADATA>sample=s1\na\tb\n");
    }
}
