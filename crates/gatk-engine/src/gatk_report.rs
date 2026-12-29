//! Ported from `org.broadinstitute.hellbender.utils.report` (GATK 4.6.2.0): `GATKReport`,
//! `GATKReportTable`, `GATKReportColumn`, `GATKReportColumnFormat` and `GATKReportDataType`.
//!
//! The file format BQSR is written in. `ApplyBQSR` reads a recalibration table and
//! `BaseRecalibrator` writes one, so the bytes are settled here or they are settled twice.
//!
//! # The width is the widest formatted value, and it freezes
//!
//! `GATKReportColumn` starts at the column name's length and grows as values are added, measuring
//! the **formatted** value rather than the value. `getColumnFormat()` caches the result, so the
//! width a column reports after the first call is the width it will always report.
//!
//! # Two spaces between columns, and the padding is inside them
//!
//! `writeRow` prints `"  "` before every column but the first, and each value goes through
//! `%-<w>s` or `%<w>s`. A left-aligned last column therefore carries trailing spaces and a
//! right-aligned one carries none, which is invisible in a diff and decides the bytes.
//!
//! # Alignment is right until a value asks for left
//!
//! The default is [`Alignment::Right`]. A value that is not numeric and is not one of `null`,
//! `NA`, `Infinity`, `-Infinity`, `NaN` turns the whole column left-aligned. Measured: a column of
//! `true`/`false` comes out left-aligned, and a `%.4f` column holding `NaN` stays right-aligned.
//!
//! # Two escapes in `writeRow` that the table declaration does not announce
//!
//! A column whose format is the empty string is [`DataType::Unknown`], and a double in it is
//! written `%.8f` rather than through the column's `%s`. And a **non-finite** double escapes its
//! own format entirely: `Double.isFinite` decides, and `toString()` is used instead, so a `%.4f`
//! column can hold `-Infinity` with no decimal point.
//!
//! # The header carries the formats, not the widths
//!
//! `#:GATKTable:<columns>:<rows>:<format>:...:;` then `#:GATKTable:<name>:<description>`. A reader
//! recomputes every width from the values it parses, which is why a parse and a second writing
//! reproduce the first byte for byte.

use std::fmt::Write as _;

use crate::java_format::{format_decimals, format_scientific};
use crate::tsv_table::java_double_to_string;
use crate::variant_getters::java_double;

/// `GATKReport.GATKREPORT_HEADER_PREFIX` and the version this port writes.
pub const REPORT_VERSION: &str = "v1.1";

/// `GATKReportColumnFormat.Alignment`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Alignment {
    Left,
    Right,
}

/// `GATKReportDataType`, as far as the writer needs it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DataType {
    /// An empty format string. A double in such a column is written `%.8f`.
    Unknown,
    Boolean,
    Character,
    Decimal,
    Integer,
    String,
}

impl DataType {
    /// `GATKReportDataType.fromFormatString`, matched on the conversion character.
    ///
    /// `format.matches(regex)` is a WHOLE-string match: `%[Dd]` is `%d` and nothing longer, and a
    /// format that does not start with `%` is `Unknown` whatever it ends with. VariantEval's first
    /// column takes the table's name as its format, and `CountVariants` is not `%s`.
    pub fn from_format(format: &str) -> DataType {
        let exact = |kinds: &[&str]| kinds.contains(&format);
        if exact(&["%b", "%B"]) {
            DataType::Boolean
        } else if exact(&["%c", "%C"]) {
            DataType::Character
        } else if format.starts_with('%')
            && format.len() >= 2
            && matches!(format.chars().last(), Some('e' | 'E' | 'f' | 'F'))
        {
            DataType::Decimal
        } else if exact(&["%d", "%D"]) {
            DataType::Integer
        } else if exact(&["%s", "%S"]) {
            DataType::String
        } else {
            DataType::Unknown
        }
    }
}

/// One cell. The variants are the Java types `GATKReportTable.set` accepts.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Null,
    Int(i64),
    Double(f64),
    Bool(bool),
    Char(char),
    Str(String),
}

/// `GATKReportColumn.RIGHT_ALIGN_STRINGS`: the renderings that do not force a left alignment even
/// though they are not numeric.
const RIGHT_ALIGN_STRINGS: [&str; 5] = ["null", "NA", "Infinity", "-Infinity", "NaN"];

/// `GATKReportColumn.isRightAlign`: numeric, or one of the five strings above. The value is trimmed
/// for the numeric test alone, whatever the reference's own comment says.
pub fn is_right_align(value: &str) -> bool {
    RIGHT_ALIGN_STRINGS.contains(&value) || is_creatable(value.trim_matches(|c| c <= ' '))
}

/// `NumberUtils.isCreatable`, commons-lang's test for a number a Java source could hold: `0x1F`,
/// `017` and `1.5f` are, `08` and `inf` are not.
fn is_creatable(value: &str) -> bool {
    let unsigned = value.strip_prefix(['+', '-']).unwrap_or(value);
    let all =
        |text: &str, known: fn(&u8) -> bool| !text.is_empty() && text.bytes().all(|b| known(&b));
    if let Some(rest) = unsigned.strip_prefix('0').filter(|_| !value.contains('.')) {
        if let Some(digits) = rest.strip_prefix(['x', 'X']) {
            return all(digits, u8::is_ascii_hexdigit);
        }
        if rest.starts_with(|c: char| c.is_ascii_digit()) {
            return all(rest, |b| (b'0'..=b'7').contains(b));
        }
    }
    if let Some(integer) = unsigned.strip_suffix(['l', 'L']) {
        return all(integer, u8::is_ascii_digit);
    }
    let decimal = value.strip_suffix(['d', 'D', 'f', 'F']).unwrap_or(value);
    all(decimal, |b| b.is_ascii_digit() || b".eE+-".contains(b)) && decimal.parse::<f64>().is_ok()
}

/// `GATKReportColumn`.
#[derive(Debug, Clone)]
pub struct Column {
    pub name: String,
    /// The format as declared. An empty string becomes `%s` with [`DataType::Unknown`].
    pub format: String,
    pub data_type: DataType,
    max_width: usize,
    alignment: Alignment,
}

impl Column {
    pub fn new(name: &str, format: &str) -> Column {
        let (format, data_type) = if format.is_empty() {
            ("%s".to_string(), DataType::Unknown)
        } else {
            (format.to_string(), DataType::from_format(format))
        };
        Column {
            name: name.to_string(),
            format,
            data_type,
            // "this.maxWidth = columnName.length()" before any value is seen.
            max_width: name.chars().count(),
            alignment: Alignment::Right,
        }
    }

    /// `updateFormatting`: the width grows to the rendering, and one non-numeric value is enough to
    /// turn the whole column left-aligned. An empty one changes neither.
    fn observe(&mut self, rendered: &str) {
        if rendered.is_empty() {
            return;
        }
        self.max_width = self.max_width.max(rendered.chars().count());
        if !is_right_align(rendered) {
            self.alignment = Alignment::Left;
        }
    }

    pub fn width(&self) -> usize {
        self.max_width
    }

    pub fn alignment(&self) -> Alignment {
        self.alignment
    }
}

/// `String.format(format, value)` for the conversions this format uses.
///
/// `%.Nf` goes through [`format_decimals`], which rounds HALF_UP as Java does rather than
/// half-to-even as Rust does.
pub fn format_value(format: &str, data_type: DataType, value: &Value) -> String {
    match value {
        // "if ( obj == null ) value = "null";", before the type is consulted at all.
        Value::Null => "null".to_string(),
        Value::Double(number) => {
            if data_type == DataType::Unknown {
                // The first escape: an untyped column renders a double `%.8f`.
                return format_decimals(*number, 8);
            }
            if !number.is_finite() {
                // The second: a non-finite double leaves its own format for `Double.toString`.
                return format_decimals(*number, 0)
                    .trim_end_matches('.')
                    .to_string();
            }
            apply_format(format, *number)
        }
        Value::Int(number) => number.to_string(),
        Value::Bool(flag) => flag.to_string(),
        Value::Char(character) => character.to_string(),
        Value::Str(text) => text.clone(),
    }
}

/// `GATKReportTable.ROW_COMPARATOR`, which is what `SORT_BY_COLUMN` sorts by.
///
/// **It compares the values, not their renderings.** The reference dispatches on the boxed type and
/// uses `compareTo` for every numeric one, falling back to `toString` only for the rest and for two
/// values of different classes. So a column of integers sorts 2 before 10, where comparing the
/// formatted text would put 10 first. `QuantizationInfo`'s quantization map is 94 rows keyed by
/// quality score and is the table that shows it.
///
/// **`toString` is the value's, not the column's format.** A double written `%.4f` still compares as
/// `Double.toString` when it reaches the fallback, which it does only against a value of a different
/// class.
///
/// Two places where this cannot be exactly the reference and the reason is in the type:
///
///  * Java boxes an `int` to `Integer` and a `long` to `Long`, and a column mixing them takes the
///    different-class branch and compares as text. [`Value::Int`] is one variant, so a mixed column
///    compares numerically here. Nothing in BQSR mixes them in one column;
///  * `String.compareTo` orders by UTF-16 code unit and Rust's `str` ordering is by byte, which
///    disagree only above the basic multilingual plane.
///
/// A null cell is a `NullPointerException` in the reference, because the comparator asks for its
/// class before anything else. Here it sorts as the string `null`, which is what the row would have
/// been written as.
fn compare_values(left: &Value, right: &Value) -> std::cmp::Ordering {
    match (left, right) {
        // `((Integer) a).compareTo((Integer) b)`, numeric.
        (Value::Int(left), Value::Int(right)) => left.cmp(right),
        // `((Double) a).compareTo((Double) b)`, which orders NaN last and -0.0 below 0.0.
        // `total_cmp` is that ordering exactly.
        (Value::Double(left), Value::Double(right)) => left.total_cmp(right),
        // Everything else, and every pair of different classes, is `toString().compareTo(...)`.
        _ => java_to_string(left).cmp(&java_to_string(right)),
    }
}

/// `Object.toString()` on a cell, which is not the column's rendering of it.
pub(crate) fn java_to_string(value: &Value) -> String {
    match value {
        Value::Null => "null".to_string(),
        Value::Int(number) => number.to_string(),
        // `Double.toString`, which the writer also reaches for a non-finite value.
        Value::Double(number) => java_double_to_string(*number),
        Value::Bool(flag) => flag.to_string(),
        Value::Char(character) => character.to_string(),
        Value::Str(text) => text.clone(),
    }
}

/// `%.Nf` and `%s` over a double, which is every numeric conversion this format uses.
fn apply_format(format: &str, number: f64) -> String {
    if let Some(rest) = format.strip_prefix("%.") {
        if let Some(digits) = rest.strip_suffix('f') {
            if let Ok(places) = digits.parse::<usize>() {
                return format_decimals(number, places);
            }
        }
    }
    if let Some(rest) = format.strip_prefix("%.") {
        if let Some(digits) = rest.strip_suffix('e') {
            if let Ok(places) = digits.parse::<usize>() {
                return format_scientific(number, places);
            }
        }
    }
    if let Some(rest) = format.strip_prefix("%.") {
        if let Some(digits) = rest.strip_suffix('E') {
            if let Ok(places) = digits.parse::<usize>() {
                return crate::java_format::format_scientific_upper(number, places);
            }
        }
    }
    // `%s` on a Double is `Double.toString`, which this port only needs for whole values.
    format_decimals(number, 0).trim_end_matches('.').to_string()
}

/// `GATKReportTable.Sorting`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sorting {
    SortByColumn,
    SortByRow,
    DoNotSort,
}

/// `GATKReportTable`.
#[derive(Debug, Clone)]
pub struct Table {
    pub name: String,
    pub description: String,
    pub columns: Vec<Column>,
    /// Parallel to `rows`: the row key each row was set under, for `SORT_BY_ROW`.
    pub row_keys: Vec<String>,
    pub rows: Vec<Vec<Value>>,
    pub sorting: Sorting,
}

impl Table {
    pub fn new(name: &str, description: &str, sorting: Sorting) -> Table {
        Table {
            name: name.to_string(),
            description: description.to_string(),
            columns: Vec::new(),
            row_keys: Vec::new(),
            rows: Vec::new(),
            sorting,
        }
    }

    pub fn add_column(&mut self, name: &str, format: &str) {
        self.columns.push(Column::new(name, format));
        for row in &mut self.rows {
            row.push(Value::Null);
        }
    }

    /// `set(rowKey, columnName, value)`, which creates the row on first use.
    pub fn set(&mut self, row_key: &str, column: &str, value: Value) {
        // The keys are unique, and the row being set is nearly always the newest: searched from
        // the end, filling a table is linear rather than quadratic in its rows.
        let index = match self.row_keys.iter().rposition(|key| key == row_key) {
            Some(index) => index,
            None => {
                self.row_keys.push(row_key.to_string());
                self.rows.push(vec![Value::Null; self.columns.len()]);
                self.rows.len() - 1
            }
        };
        let column_index = self
            .columns
            .iter()
            .position(|c| c.name == column)
            .expect("a declared column");
        let rendered = format_value(
            &self.columns[column_index].format,
            self.columns[column_index].data_type,
            &value,
        );
        self.columns[column_index].observe(&rendered);
        self.rows[index][column_index] = value;
    }

    /// The rows in the order this table's sorting writes them.
    fn ordered(&self) -> Vec<usize> {
        let mut indices: Vec<usize> = (0..self.rows.len()).collect();
        match self.sorting {
            Sorting::DoNotSort => {}
            // `new TreeMap<>(rowIdToIndex)`: the row keys, in their natural order.
            Sorting::SortByRow => {
                indices.sort_by(|a, b| self.row_keys[*a].cmp(&self.row_keys[*b]));
            }
            // `Collections.sort(underlyingData, ROW_COMPARATOR)`: column by column, left to right.
            Sorting::SortByColumn => {
                indices.sort_by(|a, b| {
                    for column in 0..self.columns.len() {
                        match compare_values(&self.rows[*a][column], &self.rows[*b][column]) {
                            std::cmp::Ordering::Equal => continue,
                            other => return other,
                        }
                    }
                    std::cmp::Ordering::Equal
                });
            }
        }
        indices
    }

    /// `GATKReportTable.write`.
    pub fn write(&self, out: &mut String) {
        let _ = write!(
            out,
            "#:GATKTable:{}:{}",
            self.columns.len(),
            self.rows.len()
        );
        for column in &self.columns {
            // `getFormat()`, which is `%s` for any column whose format names no known type.
            let format = if column.data_type == DataType::Unknown {
                "%s"
            } else {
                column.format.as_str()
            };
            let _ = write!(out, ":{format}");
        }
        // `ENDLINE` is ":;", printed by `println(ENDLINE)` after the last `:<format>`, so the line
        // ends with a separator the formats do not account for. Measured, not read off the source.
        out.push_str(":;\n");
        let _ = writeln!(out, "#:GATKTable:{}:{}", self.name, self.description);

        let mut first = true;
        for column in &self.columns {
            if !first {
                out.push_str("  ");
            }
            first = false;
            // The name always uses `%-<w>s`, whatever the column's alignment.
            let _ = write!(out, "{:<width$}", column.name, width = column.width());
        }
        out.push('\n');

        for index in self.ordered() {
            let mut first = true;
            for (position, column) in self.columns.iter().enumerate() {
                if !first {
                    out.push_str("  ");
                }
                first = false;
                let value = format_value(
                    &column.format,
                    column.data_type,
                    &self.rows[index][position],
                );
                match column.alignment() {
                    Alignment::Left => {
                        let _ = write!(out, "{:<width$}", value, width = column.width());
                    }
                    Alignment::Right => {
                        let _ = write!(out, "{:>width$}", value, width = column.width());
                    }
                }
            }
            out.push('\n');
        }
        // `out.println()` after the body: every table is followed by a blank line.
        out.push('\n');
    }
}

/// `GATKReport`.
#[derive(Debug, Clone, Default)]
pub struct Report {
    pub tables: Vec<Table>,
}

impl Report {
    pub fn new() -> Report {
        Report::default()
    }

    pub fn add_table(&mut self, table: Table) {
        self.tables.push(table);
    }

    pub fn table(&mut self, name: &str) -> &mut Table {
        self.tables
            .iter_mut()
            .find(|table| table.name == name)
            .expect("a declared table")
    }

    /// `GATKReport.print`: the version line, then every table.
    pub fn write(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(out, "#:GATKReport.{}:{}", REPORT_VERSION, self.tables.len());
        for table in &self.tables {
            table.write(&mut out);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn types_table() -> Report {
        let mut table = Table::new("Types", "one column per data type", Sorting::DoNotSort);
        table.add_column("Name", "%s");
        table.add_column("Count", "%d");
        table.add_column("Rate", "%.4f");
        table.add_column("Flag", "%b");
        table.add_column("Letter", "%c");
        table.add_column("Untyped", "");

        let rows: [(&str, Value, Value, Value, Value, Value, Value); 4] = [
            (
                "0",
                Value::Str("short".into()),
                Value::Int(1),
                Value::Double(0.5),
                Value::Bool(true),
                Value::Char('A'),
                Value::Double(0.5),
            ),
            (
                "1",
                Value::Str("a considerably longer value".into()),
                Value::Int(1234567),
                Value::Double(0.123456789),
                Value::Bool(false),
                Value::Char('z'),
                Value::Double(1.0 / 3.0),
            ),
            (
                "2",
                Value::Null,
                Value::Int(0),
                Value::Double(f64::NAN),
                Value::Bool(true),
                Value::Char('x'),
                Value::Double(f64::INFINITY),
            ),
            (
                "3",
                Value::Str("neg".into()),
                Value::Int(-42),
                Value::Double(f64::NEG_INFINITY),
                Value::Bool(false),
                Value::Char('y'),
                Value::Double(f64::NAN),
            ),
        ];
        for (key, name, count, rate, flag, letter, untyped) in rows {
            table.set(key, "Name", name);
            table.set(key, "Count", count);
            table.set(key, "Rate", rate);
            table.set(key, "Flag", flag);
            table.set(key, "Letter", letter);
            table.set(key, "Untyped", untyped);
        }
        let mut report = Report::new();
        report.add_table(table);
        report
    }

    #[test]
    fn the_widths_are_the_widest_formatted_value() {
        let report = types_table();
        let widths: Vec<(usize, Alignment)> = report.tables[0]
            .columns
            .iter()
            .map(|c| (c.width(), c.alignment()))
            .collect();
        assert_eq!(
            widths,
            vec![
                (27, Alignment::Left),  // "a considerably longer value"
                (7, Alignment::Right),  // "1234567"
                (9, Alignment::Right),  // "-Infinity", which does not force left
                (5, Alignment::Left),   // "false"
                (6, Alignment::Left),   // the name, wider than one character
                (10, Alignment::Right), // "0.50000000"
            ]
        );
    }

    #[test]
    fn the_two_escapes_in_write_row() {
        // An untyped column renders a double %.8f rather than through its own %s.
        assert_eq!(
            format_value("%s", DataType::Unknown, &Value::Double(1.0 / 3.0)),
            "0.33333333"
        );
        // A non-finite double leaves its own format.
        assert_eq!(
            format_value("%.4f", DataType::Decimal, &Value::Double(f64::NEG_INFINITY)),
            "-Infinity"
        );
        assert_eq!(
            format_value("%.4f", DataType::Decimal, &Value::Double(f64::NAN)),
            "NaN"
        );
        // And a finite one does not.
        assert_eq!(
            format_value("%.4f", DataType::Decimal, &Value::Double(0.123456789)),
            "0.1235"
        );
    }

    #[test]
    fn a_null_is_four_characters_whatever_the_column_is() {
        for (format, data_type) in [("%d", DataType::Integer), ("%.4f", DataType::Decimal)] {
            assert_eq!(format_value(format, data_type, &Value::Null), "null");
        }
    }

    #[test]
    fn the_five_strings_that_do_not_force_a_left_alignment() {
        for value in ["null", "NA", "Infinity", "-Infinity", "NaN", "42", "-0.5"] {
            assert!(is_right_align(value), "{value}");
        }
        for value in ["true", "false", "A", "short"] {
            assert!(!is_right_align(value), "{value}");
        }
    }

    /// The answers of `NumberUtils.isCreatable` in GATK 4.7.0.0's jar (commons-lang 3.14.0).
    #[test]
    fn a_number_is_what_commons_lang_can_create() {
        for value in [
            "0", "00", "017", "0x1F", "-0X1f", "+5", "1.", ".5", "-.5", "00.5", "1e10", "1E-10",
            "1.e5", "1e400", "0f", "1.5D", "1e5f", "12L", " 12 ", "0e1",
        ] {
            assert!(is_right_align(value), "{value}");
        }
        for value in [
            "", " ", "+", ".", "08", "0180", "-09", "0x", "0x1G", "07L", "1.5L", "1e5L", "1e",
            "1ef", "1e+", "+-5", "1_000", "nan", "inf", "infinity", "-NaN", "d", ".f", "1.2.3",
            "1 2",
        ] {
            assert!(!is_right_align(value), "{value}");
        }
    }

    /// BaseRecalibrator's table when the only context seen is the empty one: GATK keeps the
    /// column of cycles on the right.
    #[test]
    fn an_empty_value_leaves_its_column_on_the_right() {
        let mut table = Table::new("T", "", Sorting::DoNotSort);
        table.add_column("CovariateValue", "%s");
        for (key, value) in [("a", "-12"), ("b", ""), ("c", "7")] {
            table.set(key, "CovariateValue", Value::Str(value.to_string()));
        }
        let mut text = String::new();
        table.write(&mut text);
        let rows: Vec<&str> = text.lines().skip(3).collect();
        assert_eq!(
            rows[..3],
            ["           -12", "              ", "             7"]
        );
    }

    #[test]
    fn an_empty_value_does_not_force_a_left_alignment() {
        let mut column = Column::new("CovariateValue", "%s");
        for value in ["", "-11"] {
            column.observe(value);
        }
        assert_eq!(column.alignment(), Alignment::Right);
    }

    #[test]
    fn the_table_header_carries_the_formats_and_not_the_widths() {
        let text = types_table().write();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "#:GATKReport.v1.1:1");
        assert_eq!(lines[1], "#:GATKTable:6:4:%s:%d:%.4f:%b:%c:%s:;");
        assert_eq!(lines[2], "#:GATKTable:Types:one column per data type");
    }

    #[test]
    fn a_row_is_two_spaces_between_columns_and_padding_inside_them() {
        let text = types_table().write();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(
            lines[3].replace(' ', "_"),
            "Name_________________________Count____Rate_______Flag___Letter__Untyped___"
        );
        assert_eq!(
            lines[6].replace(' ', "_"),
            "null_______________________________0________NaN__true___x_________Infinity"
        );
    }

    #[test]
    fn every_table_is_followed_by_a_blank_line() {
        let text = types_table().write();
        assert!(text.ends_with("\n\n"), "{text:?}");
    }
}

// ---------------------------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------------------------

/// `TextFormattingUtils.getWordStarts(line)`.
///
/// Every index whose previous character is whitespace and whose own is not, **excluding zero**.
/// This is where a parsed table's column boundaries come from: no width is declared anywhere in the
/// file, and the reader infers them from where the header line's words begin.
pub fn word_starts(line: &str) -> Vec<usize> {
    let characters: Vec<char> = line.chars().collect();
    let mut starts = Vec::new();
    for i in 1..characters.len() {
        if characters[i - 1].is_whitespace() && !characters[i].is_whitespace() {
            starts.push(i);
        }
    }
    starts
}

/// `TextFormattingUtils.splitFixedWidth(line, columnStarts)`.
///
/// Cut at the given indexes and trim every field. With no starts the whole line is one field.
///
/// **A line shorter than the last start is an error, not a short row.** The reference calls
/// `substring` with the header's indexes and no clamping, so it throws
/// `StringIndexOutOfBoundsException`. That is reachable from a hand-edited report and is why this
/// returns a `Result`.
pub fn split_fixed_width(line: &str, starts: &[usize]) -> Result<Vec<String>, ReportReadError> {
    let characters: Vec<char> = line.chars().collect();
    let slice = |from: usize, to: usize| -> Result<String, ReportReadError> {
        if from > characters.len() || to > characters.len() || from > to {
            return Err(ReportReadError::LineTooShort {
                begin: from,
                end: to,
                length: characters.len(),
            });
        }
        Ok(characters[from..to]
            .iter()
            .collect::<String>()
            .trim()
            .to_string())
    };
    if starts.is_empty() {
        return Ok(vec![line.trim().to_string()]);
    }
    let mut row = Vec::with_capacity(starts.len() + 1);
    row.push(slice(0, starts[0])?);
    for i in 1..starts.len() {
        row.push(slice(starts[i - 1], starts[i])?);
    }
    row.push(slice(starts[starts.len() - 1], characters.len())?);
    Ok(row)
}

/// Everything reading a report can refuse.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ReportReadError {
    /// `UserException`: the stream had no first line at all.
    Empty,
    /// `UserException.BadInput`: the header names a version this reader does not know, or is not a
    /// header at all.
    UnknownVersion(String),
    /// The reference's `NullPointerException`: the header promised more tables than the file holds,
    /// so a `readLine` returned null and was split.
    MissingTable,
    /// `GATKException("line is null")`: the header promised more rows than the file holds.
    MissingRow,
    /// `NumberFormatException`, from a `%d` or a `%.Nf` column holding something else: its message.
    NotANumber(String),
    /// `UserException`: a header of the first two versions.
    Legacy,
    /// `GATKException`: a table under a header of version 1.0.
    OldTables,
    /// `ArrayIndexOutOfBoundsException`: a header line with fewer fields than it is asked for.
    NoSuchField { index: usize, length: usize },
    /// `IllegalArgumentException`: a number of rows or of columns below zero.
    IllegalCapacity(i32),
    /// `GATKException` from `verifyEntry`, or `NullPointerException` for a column of no such name.
    Java(&'static str, String),
    /// `StringIndexOutOfBoundsException` from the fixed-width cut. See [`split_fixed_width`].
    LineTooShort {
        begin: usize,
        end: usize,
        length: usize,
    },
    /// `GATKException`: `getTable` asked for a name the report does not carry.
    NoSuchTable(String),
}

impl ReportReadError {
    pub fn java_class(&self) -> &'static str {
        match self {
            ReportReadError::Empty => "org.broadinstitute.hellbender.exceptions.UserException",
            ReportReadError::UnknownVersion(_) => {
                "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
            }
            ReportReadError::MissingTable => "java.lang.NullPointerException",
            ReportReadError::MissingRow
            | ReportReadError::OldTables
            | ReportReadError::NoSuchTable(_) => {
                "org.broadinstitute.hellbender.exceptions.GATKException"
            }
            ReportReadError::Legacy => "org.broadinstitute.hellbender.exceptions.UserException",
            ReportReadError::NoSuchField { .. } => "java.lang.ArrayIndexOutOfBoundsException",
            ReportReadError::IllegalCapacity(_) => "java.lang.IllegalArgumentException",
            ReportReadError::Java(class, _) => class,
            ReportReadError::NotANumber(_) => "java.lang.NumberFormatException",
            ReportReadError::LineTooShort { .. } => "java.lang.StringIndexOutOfBoundsException",
        }
    }

    /// The exact message, which the golden compares character for character.
    pub fn message(&self) -> String {
        match self {
            // `RECAL_FILE` is the reference's name for the file this reader is for.
            ReportReadError::Empty => {
                "input covariates table file for base quality score recalibration is empty."
                    .to_string()
            }
            ReportReadError::UnknownVersion(header) => format!(
                "Bad input: The GATK report has an unknown/unsupported version in the header: {header}"
            ),
            ReportReadError::MissingTable => {
                "Cannot invoke \"String.split(String)\" because the return value of \
                 \"java.io.BufferedReader.readLine()\" is null"
                    .to_string()
            }
            ReportReadError::MissingRow => "line is null".to_string(),
            ReportReadError::NotANumber(message) | ReportReadError::Java(_, message) => {
                message.clone()
            }
            ReportReadError::Legacy => "The GATK no longer supports reading legacy GATK Reports. \
                                        Please use v1.0 or newer."
                .to_string(),
            ReportReadError::OldTables => {
                "We no longer support older versions of the GATK Tables".to_string()
            }
            ReportReadError::NoSuchField { index, length } => {
                format!("Index {index} out of bounds for length {length}")
            }
            ReportReadError::IllegalCapacity(count) => format!("Illegal Capacity: {count}"),
            ReportReadError::LineTooShort {
                begin,
                end,
                length,
            } => format!("begin {begin}, end {end}, length {length}"),
            ReportReadError::NoSuchTable(name) => {
                format!("Table is not in GATKReport: {name}")
            }
        }
    }
}

impl Report {
    /// `new GATKReport(InputStream)`.
    ///
    /// The header is `#:GATKReport.<version>:<numTables>`, and the reader then reads exactly that
    /// many tables. Nothing checks that the file ends there.
    pub fn parse(text: &str) -> Result<Report, ReportReadError> {
        let mut lines = text.lines();
        let header = lines.next().ok_or(ReportReadError::Empty)?;
        // `GATKReportVersion.fromHeader`, which looks at how the line starts and no further.
        if ["##:GATKReport.v0.1 ", "##:GATKReport.v0.2 "]
            .iter()
            .any(|legacy| header.starts_with(legacy))
        {
            return Err(ReportReadError::Legacy);
        }
        let old = header.starts_with("#:GATKReport.v1.0");
        if !old && !header.starts_with(&format!("#:GATKReport.{REPORT_VERSION}")) {
            return Err(ReportReadError::UnknownVersion(header.to_string()));
        }
        let count = java_int(field(&fields(header), 2)?)?;

        let mut report = Report::new();
        for _ in 0..count {
            if old {
                return Err(ReportReadError::OldTables);
            }
            // A map by name: a later table of the same name takes the place of the first.
            let table = Table::parse(&mut lines)?;
            report.tables.retain(|other| other.name != table.name);
            report.tables.push(table);
        }
        Ok(report)
    }

    /// `getTable(name)`, which fails rather than answering nothing.
    pub fn table_named(&self, name: &str) -> Result<&Table, ReportReadError> {
        self.tables
            .iter()
            .find(|table| table.name == name)
            .ok_or_else(|| ReportReadError::NoSuchTable(name.to_string()))
    }

    /// `getReadGroups()`: the read group column of `RecalTable0`, **sorted and deduplicated**.
    ///
    /// The order of a parsed report's read groups is therefore alphabetical and not the file's,
    /// which is what makes two reports gathered together agree on their key numbering.
    pub fn read_groups(&self) -> Result<Vec<String>, ReportReadError> {
        let table = self.table_named("RecalTable0")?;
        let mut groups = Vec::with_capacity(table.rows.len());
        for row in 0..table.rows.len() {
            groups.push(java_to_string(table.get(row, "ReadGroup")?));
        }
        groups.sort();
        groups.dedup();
        Ok(groups)
    }
}

impl Table {
    /// `new GATKReportTable(reader, version)`.
    ///
    /// Four header pieces and then the rows: the data header carrying the column count, the row
    /// count and one format per column; the name header; the column-name line, which is what the
    /// widths are inferred from; the rows; and one blank line that is read and discarded.
    ///
    /// **A parsed table is `DO_NOT_SORT`** whatever it was written with, and its row keys are its
    /// indexes. That is what makes a parse and a second writing reproduce the first.
    fn parse<'a>(lines: &mut impl Iterator<Item = &'a str>) -> Result<Table, ReportReadError> {
        let data_header = lines.next().ok_or(ReportReadError::MissingTable)?;
        let name_header = lines.next().ok_or(ReportReadError::MissingTable)?;

        let data = fields(data_header);
        let name_data = fields(name_header);
        // `TableNameHeaderFields.NAME` is index 2 and `DESCRIPTION` is 3, and a table may have no
        // description at all.
        let name = field(&name_data, 2)?;
        let description = name_data.get(3).copied().unwrap_or("");

        // `TableDataHeaderFields`: COLS is 2, ROWS is 3, FORMAT_START is 4.
        let columns = java_int(field(&data, 2)?)?;
        let rows = java_int(field(&data, 3)?)?;
        // The lists the rows and the columns go to, in this order.
        if let Some(count) = [rows, columns].into_iter().find(|count| *count < 0) {
            return Err(ReportReadError::IllegalCapacity(count));
        }
        let columns = columns as usize;

        let column_line = lines.next().ok_or(ReportReadError::MissingRow)?;
        let starts = word_starts(column_line);
        let column_names = split_fixed_width(column_line, &starts)?;

        let mut table = Table::new(name, description, Sorting::DoNotSort);
        let column_names: Vec<&str> = column_names.iter().map(String::as_str).collect();
        for index in 0..columns {
            let format = field(&data, 4 + index)?;
            let name = field(&column_names, index)?;
            table.columns.push(Column::new(name, format));
        }

        for _ in 0..rows {
            let line = lines.next().ok_or(ReportReadError::MissingRow)?;
            let fields = split_fixed_width(line, &starts)?;
            let mut row = Vec::with_capacity(columns);
            for (index, column) in table.columns.iter().enumerate() {
                // As many as there are column names, so there is one for each column.
                row.push(parse_value(column.data_type, &fields[index])?);
            }
            // The widths of a parsed table are recomputed from its values, exactly as they are when
            // it is built by hand, which is why a second writing reproduces the first.
            for (index, value) in row.iter().enumerate() {
                let rendered = format_value(
                    &table.columns[index].format,
                    table.columns[index].data_type,
                    value,
                );
                table.columns[index].observe(&rendered);
            }
            table.row_keys.push(table.rows.len().to_string());
            table.rows.push(row);
        }

        // The blank line after the table, read and discarded. Its absence is not an error: the
        // reference's `readLine` simply answers null at the end of the file.
        let _ = lines.next();
        Ok(table)
    }
}

impl Table {
    /// `get(int, String)`, which looks the column up by its name.
    pub fn get(&self, row: usize, column: &str) -> Result<&Value, ReportReadError> {
        // The last column of a name is the one the map holds.
        let index = self.columns.iter().rposition(|held| held.name == column);
        let index = index.ok_or_else(|| {
            ReportReadError::Java(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \
                 \"java.util.Map.get(Object)\" is null"
                    .to_string(),
            )
        })?;
        Ok(&self.rows[row][index])
    }
}

/// `String.split(":")`, which leaves out the empty fields at the end, but not an empty line's one.
fn fields(line: &str) -> Vec<&str> {
    let mut fields: Vec<&str> = line.split(':').collect();
    while !line.is_empty() && fields.last() == Some(&"") {
        fields.pop();
    }
    fields
}

/// One of the fields of a line, as an array gives it.
fn field<'a>(fields: &[&'a str], index: usize) -> Result<&'a str, ReportReadError> {
    let length = fields.len();
    let held = fields.get(index).copied();
    held.ok_or(ReportReadError::NoSuchField { index, length })
}

/// The words of a `NumberFormatException` for a whole number.
fn not_whole(text: &str) -> ReportReadError {
    ReportReadError::NotANumber(format!("For input string: \"{text}\""))
}

/// `Integer.parseInt`.
pub fn java_int(text: &str) -> Result<i32, ReportReadError> {
    text.parse().map_err(|_| not_whole(text))
}

/// `Long.parseLong`.
pub fn java_long(text: &str) -> Result<i64, ReportReadError> {
    text.parse().map_err(|_| not_whole(text))
}

/// `Byte.parseByte`, which reads an `int` and then looks at its range.
pub fn java_byte(text: &str) -> Result<i8, ReportReadError> {
    i8::try_from(java_int(text)?).map_err(|_| {
        ReportReadError::NotANumber(format!("Value out of range. Value:\"{text}\" Radix:10"))
    })
}

/// `GATKReportDataType.Parse(String)`, which is where the Java types of a parsed table come from.
///
/// **An `Integer` column parses to a `Long`.** `Long.parseLong` is what the reference calls, which
/// is why `RecalibrationReport.asLong` has an `Integer` branch it never takes from a parsed table.
/// A `Character` column takes the **first character** and drops the rest. Everything else, `Unknown`
/// included, is the string.
fn parse_value(data_type: DataType, text: &str) -> Result<Value, ReportReadError> {
    match data_type {
        DataType::Decimal => java_double(text)
            .map(Value::Double)
            .map_err(|error| ReportReadError::NotANumber(error.message())),
        DataType::Boolean => Ok(Value::Bool(text.eq_ignore_ascii_case("true"))),
        DataType::Integer => java_long(text).map(Value::Int),
        // `toCharArray()[0]`.
        DataType::Character => {
            let first = text.chars().next();
            let none = ReportReadError::NoSuchField {
                index: 0,
                length: 0,
            };
            first.map(Value::Char).ok_or(none)
        }
        // `String` and `Unknown` both keep the text, which is why the `%.8f` an untyped double was
        // written with comes back as the characters `0.50000000`.
        DataType::String | DataType::Unknown => Ok(Value::Str(text.to_string())),
    }
}
