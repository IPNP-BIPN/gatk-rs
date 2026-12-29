//! `RecalibrationReport`, ported from `org.broadinstitute.hellbender.utils.recalibration`
//! (GATK 4.7.0.0; `RecalibrationReport.java` and `RecalUtils.java` are unchanged since 4.6.2.0).
//!
//! A recalibration table read off disk: five named tables in a `GATKReport`, turned back into a
//! [`RecalibrationTables`], a [`StandardCovariateList`] and a [`QuantizationInfo`]. Every part is
//! measured on its own already; this is the assembly, and the assembly is where the keys are
//! chosen.
//!
//! | table | what it holds |
//! |---|---|
//! | `Arguments` | the covariate sizes the tables were built with |
//! | `Quantized` | the map from every quality to its quantized value |
//! | `RecalTable0` | one datum per (read group, event) |
//! | `RecalTable1` | one per (read group, reported quality, event) |
//! | `RecalTable2` | one per (read group, reported quality, covariate value, event) |
//!
//! # The read group keys are the sorted order, not the file's
//!
//! `getReadGroups` returns a `TreeSet` and the covariate list is built from it, so a report written
//! with `zebra` first comes back with `alpha` as key 0. That is what makes a gathered report number
//! its groups the same way whichever input was read first, and it means **the numbering in the file
//! is not the numbering in memory**.
//!
//! It also reads **only `RecalTable0`**. A read group named in `RecalTable1` but not in
//! `RecalTable0` gets the missing key -1 and is written at a negative index, which the reference
//! reports as `ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 1`.
//!
//! # And the empirical quality column is thrown away
//!
//! Every datum is built with a reported quality of one and then corrected through the setter, and
//! its empirical quality is left uncomputed on purpose, so `ApplyBQSR` can recompute it against
//! whatever prior it is run with. A report whose `EmpiricalQuality` column is nonsense parses
//! without complaint.
//!
//! # What the columns are, and what type they come back as
//!
//! The writer (`RecalUtils.generateReportTables`) fixes the column order: `ReadGroup`, then
//! `QualityScore` outside `RecalTable0`, then `CovariateValue` and `CovariateName` in
//! `RecalTable2`, then `EventType`, `EmpiricalQuality`, `EstimatedQReported` (in `RecalTable0`
//! only), `Observations`, `Errors`. Each column carries its format in the table header, and the
//! `GATKReport` reader types a cell by that format, not by its text (`GATKReportDataType.Parse`:
//! `%d` is a `Long`, `%.Nf` a `Double`, `%s` a `String`). `EmpiricalQuality` and
//! `EstimatedQReported` are `"%." + 4 + 'f'` (`EMPIRICAL_QUAL_DECIMAL_PLACES = 4`,
//! `REPORTED_QUALITY_DECIMAL_PLACES = 4`), `Errors` is two places
//! (`NUMBER_ERRORS_DECIMAL_PLACES = 2`), `Observations` is `"%d"`, and so is `QualityScore`
//! (`RecalUtils.generateReportTables`, wrapped here, trailing comment omitted):
//!
//! ```java
//! columnNames.add(new MutablePair<>(
//!         covariates.getQualityScoreCovariate().parseNameForReport(), "%d"));
//! ```
//!
//! So a report the reference wrote hands back `QualityScore` as a `Long`, and `EstimatedQReported`
//! as a `Double`: the reported quality comes from columns of two different types depending on
//! the table.
//!
//! # What a damaged table is refused with
//!
//! `RecalibrationReport` checks almost nothing itself. A cell has the type of its column's format,
//! and is then cast or decoded to the type the code expects, so an altered report ends in the
//! exception of whichever of these meets it first:
//!
//! | the reference's code | what it takes | what it says otherwise |
//! |---|---|---|
//! | `(String) value`, `(Double) value` | that class alone | `ClassCastException` |
//! | `asLong`, `asDouble` | any number | `GATKException: Object ... is expected to be ...` |
//! | `decodeByte`, `decodeInteger`, `decodeBoolean` | a `String` to parse, or their own type | `IllegalArgumentException: expected ...` |
//!
//! The cells of a row are read here in the reference's order, since a row can hold two that it
//! would refuse. `SideFilesDump` alters a report in a hundred ways, each held to GATK's answer.
//!
//! # Reading this file without reading Rust
//!
//! - `Result<T, RecalibrationReportError>` is "a `T` or one of the refusals below"; `?` after a
//!   call rethrows its error. `.map_err(RecalibrationReportError::Report)` first wraps the callee's
//!   error type in this file's, the way a Java method would catch and rethrow as another class.
//! - `Option<&Value>` is a cell that may be absent (`Some(v)` or `None`), and `match` on it must
//!   name every case; `_` is the catch-all arm.
//! - `Rc<RefCell<RecalDatum>>` is a shared, mutable `RecalDatum`: `Rc` lets several tables hold the
//!   same datum, as Java references do, and `RefCell` allows changing it through any of them.
//! - `x as i64`, `x as i8`, `x as f64` are casts. From a `f64` to an integer it truncates toward
//!   zero, as Java's `(long)` does; between integers it keeps the low bits, as `(byte)` does.
//! - `.unwrap_or(d)` takes the value, or `d` when there is none or the parse failed.

use std::cell::RefCell;
use std::rc::Rc;

use crate::covariates::{CovariateKind, RecalibrationArguments, StandardCovariateList};
use crate::gatk_report::{
    java_byte, java_int, java_long, java_to_string, Report, ReportReadError, Table, Value,
};
use crate::qual_quantizer::QuantizationInfo;
use crate::recal_datum::{EventType, RecalDatum, RecalDatumError};
use crate::recalibration_tables::{NestedArrayError, RecalibrationTables, SharedDatum};

/// `RecalUtils`' table titles.
pub const ARGUMENT_REPORT_TABLE_TITLE: &str = "Arguments";
pub const QUANTIZED_REPORT_TABLE_TITLE: &str = "Quantized";
pub const READGROUP_REPORT_TABLE_TITLE: &str = "RecalTable0";
pub const QUALITY_SCORE_REPORT_TABLE_TITLE: &str = "RecalTable1";
pub const ALL_COVARIATES_REPORT_TABLE_TITLE: &str = "RecalTable2";

/// `RecalUtils`' column names.
const ARGUMENT_COLUMN_NAME: &str = "Argument";
const ARGUMENT_VALUE_COLUMN_NAME: &str = "Value";
const QUANTIZED_VALUE_COLUMN_NAME: &str = "QuantizedScore";
const QUANTIZED_COUNT_COLUMN_NAME: &str = "Count";
const READGROUP_COLUMN_NAME: &str = "ReadGroup";
const EVENT_TYPE_COLUMN_NAME: &str = "EventType";
const ESTIMATED_Q_REPORTED_COLUMN_NAME: &str = "EstimatedQReported";
const QUALITY_SCORE_COLUMN_NAME: &str = "QualityScore";
const COVARIATE_VALUE_COLUMN_NAME: &str = "CovariateValue";
const COVARIATE_NAME_COLUMN_NAME: &str = "CovariateName";
const NUMBER_OBSERVATIONS_COLUMN_NAME: &str = "Observations";
const NUMBER_ERRORS_COLUMN_NAME: &str = "Errors";

use RecalibrationReportError as Refused;

/// Everything reading a recalibration report can refuse.
#[derive(Debug, Clone, PartialEq)]
pub enum RecalibrationReportError {
    /// Anything the underlying `GATKReport` reader refuses.
    Report(ReportReadError),
    /// The reference's `ArrayIndexOutOfBoundsException`, from a read group the covariate does not
    /// know reaching a table as the key -1. See the module note.
    Nested(NestedArrayError),
    /// A datum the report describes that `RecalDatum` refuses.
    Datum(RecalDatumError),
    /// `UserException`: the `covariate` argument names something other than the four standard ones.
    NonStandardCovariates { supported: String, found: String },
    /// An argument the report carries that this version does not support, or a cell of another kind
    /// than it is read as: the class and the message.
    Java(&'static str, String),
    /// `IllegalArgumentException` from `EventType.eventFrom(String)`.
    UnknownEventType(String),
    /// The reference's `NullPointerException`: a covariate name `RecalTable2` carries that the
    /// standard list does not hold.
    UnknownCovariateName(String),
    /// A covariate refusing a value the report holds, such as a cycle above `--maximum-cycle-value`.
    Covariate(crate::covariates::CovariateError),
}

impl RecalibrationReportError {
    pub fn java_class(&self) -> &'static str {
        match self {
            RecalibrationReportError::Report(error) => error.java_class(),
            RecalibrationReportError::Nested(error) => error.java_class(),
            RecalibrationReportError::Datum(_) | RecalibrationReportError::UnknownEventType(_) => {
                "java.lang.IllegalArgumentException"
            }
            RecalibrationReportError::NonStandardCovariates { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException"
            }
            RecalibrationReportError::UnknownCovariateName(_) => "java.lang.NullPointerException",
            RecalibrationReportError::Java(class, _) => class,
            RecalibrationReportError::Covariate(error) => error.java_class(),
        }
    }

    pub fn message(&self) -> String {
        match self {
            RecalibrationReportError::Report(error) => error.message(),
            RecalibrationReportError::Nested(error) => error.message(),
            RecalibrationReportError::Datum(error) => error.message(),
            RecalibrationReportError::NonStandardCovariates { supported, found } => format!(
                "Non-standard covariates are not supported. Only the following are supported \
                 {supported} but was {found}"
            ),
            RecalibrationReportError::UnknownEventType(name) => {
                format!("Event {name} does not exist.")
            }
            RecalibrationReportError::UnknownCovariateName(_) => {
                "Cannot invoke \"org.broadinstitute.hellbender.utils.recalibration.covariates.\
                 Covariate.keyFromValue(Object)\" because \"cov\" is null"
                    .to_string()
            }
            RecalibrationReportError::Java(_, message) => message.clone(),
            RecalibrationReportError::Covariate(error) => error.message(),
        }
    }
}

/// `RecalibrationReport`.
#[derive(Debug)]
pub struct RecalibrationReport {
    pub arguments: RecalibrationArguments,
    /// `QUANTIZING_LEVELS`, kept because re-quantizing needs it.
    pub quantizing_levels: i32,
    pub quantization_info: QuantizationInfo,
    pub covariates: StandardCovariateList,
    pub tables: RecalibrationTables,
}

impl RecalibrationReport {
    /// `new RecalibrationReport(InputStream)`.
    ///
    /// The order matters and is the reference's. `getReadGroups` runs **first**, because the public
    /// constructor is `this(report, report.getReadGroups())` and Java evaluates the argument before
    /// the body, so a report with no `RecalTable0` is refused by that name rather than by the
    /// argument table (golden `recalibration_report.txt.gz`, `error no-read-group-table`:
    /// `Table is not in GATKReport: RecalTable0`). Then the arguments, which size the covariates;
    /// then the quantization map; then the three data tables, keyed by the read groups already
    /// fixed.
    pub fn parse(text: &str) -> Result<RecalibrationReport, RecalibrationReportError> {
        RecalibrationReport::parse_with_read_groups(text, None)
    }

    /// `new RecalibrationReport(report, allReadGroups)`, the constructor the gather uses.
    ///
    /// `read_groups` is the UNION of every input's read groups, so that a shard which never saw one
    /// still numbers its keys the same way as the shard that did. `None` is the public
    /// constructor, which takes the report's own. `<[String]>::to_vec` copies the caller's list so
    /// the report owns it.
    ///
    /// With `Some`, the reference's two-argument constructor never calls `getReadGroups` on this
    /// report, but `gatherReports` already has on every input
    /// (`final Set<String> readGroups = report.getReadGroups();`), so a missing `RecalTable0` is
    /// refused by the same name on that path too.
    pub fn parse_with_read_groups(
        text: &str,
        read_groups: Option<&[String]>,
    ) -> Result<RecalibrationReport, RecalibrationReportError> {
        let report = Report::parse(text).map_err(RecalibrationReportError::Report)?;

        // `RecalTable0` is asked for FIRST, before the arguments, because the public constructor is
        // `this(report, report.getReadGroups())` and Java evaluates the argument before the body. A
        // report with no read group table is refused by name here and not by the argument table.
        let own_read_groups = report
            .read_groups()
            .map_err(RecalibrationReportError::Report)?;
        let read_groups: Vec<String> = read_groups
            .map(<[String]>::to_vec)
            .unwrap_or(own_read_groups);

        let argument_table = report
            .table_named(ARGUMENT_REPORT_TABLE_TITLE)
            .map_err(RecalibrationReportError::Report)?;
        let (arguments, quantizing_levels) = parse_arguments(argument_table)?;

        let quantized_table = report
            .table_named(QUANTIZED_REPORT_TABLE_TITLE)
            .map_err(RecalibrationReportError::Report)?;
        let quantization_info = parse_quantization(quantized_table)?;

        let covariates = StandardCovariateList::new(&arguments, &read_groups)
            .map_err(RecalibrationReportError::Covariate)?;
        let mut tables = RecalibrationTables::with_read_groups(&covariates, read_groups.len())
            .map_err(RecalibrationReportError::Nested)?;

        parse_read_group_table(
            report
                .table_named(READGROUP_REPORT_TABLE_TITLE)
                .map_err(RecalibrationReportError::Report)?,
            &covariates,
            &mut tables,
        )?;
        parse_quality_score_table(
            report
                .table_named(QUALITY_SCORE_REPORT_TABLE_TITLE)
                .map_err(RecalibrationReportError::Report)?,
            &covariates,
            &mut tables,
        )?;
        parse_all_covariates_table(
            report
                .table_named(ALL_COVARIATES_REPORT_TABLE_TITLE)
                .map_err(RecalibrationReportError::Report)?,
            &covariates,
            &mut tables,
        )?;

        Ok(RecalibrationReport {
            arguments,
            quantizing_levels,
            quantization_info,
            covariates,
            tables,
        })
    }

    /// `isEmpty()`: no table holds a datum.
    pub fn is_empty(&self) -> bool {
        self.tables.is_empty()
    }
}

/// `GATKReportTable.get(int, String)`, which refuses a column that the table does not have.
fn cell<'a>(table: &'a Table, row: usize, column: &str) -> Result<&'a Value, Refused> {
    table.get(row, column).map_err(Refused::Report)
}

/// `value.getClass()`: the class the report's reader gives a cell, by its column's format. No
/// format gives an `Integer` or a `Byte`, whatever the reference's casts allow for.
fn class_of(value: &Value) -> &'static str {
    match value {
        Value::Int(_) => "java.lang.Long",
        Value::Double(_) => "java.lang.Double",
        Value::Bool(_) => "java.lang.Boolean",
        Value::Char(_) => "java.lang.Character",
        // A cell with no value holds the four letters `null`.
        Value::Str(_) | Value::Null => "java.lang.String",
    }
}

/// A cast to a class the cell is not of, in the JVM's words: both classes are in `java.base`, and
/// the message says so.
fn cast(value: &Value, to: &str) -> Refused {
    let from = class_of(value);
    let message = format!(
        "class {from} cannot be cast to class {to} ({from} and {to} are in module java.base of \
         loader 'bootstrap')"
    );
    Refused::Java("java.lang.ClassCastException", message)
}

/// `(String) value`.
fn string(value: &Value) -> Result<&str, Refused> {
    match value {
        Value::Str(text) => Ok(text),
        other => Err(cast(other, "java.lang.String")),
    }
}

fn gatk_exception(message: String) -> Refused {
    Refused::Java(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        message,
    )
}

fn illegal_argument(message: String) -> Refused {
    Refused::Java("java.lang.IllegalArgumentException", message)
}

/// `asLong(Object)`: a `Long`, an `Integer` widened, or a `Double` **truncated**.
fn as_long(value: &Value) -> Result<i64, Refused> {
    match value {
        Value::Int(number) => Ok(*number),
        // `((Double) o).longValue()`, which truncates toward zero.
        Value::Double(number) => Ok(*number as i64),
        other => Err(gatk_exception(format!(
            "Object {} is expected to be a long but it's not: class {}",
            java_to_string(other),
            class_of(other)
        ))),
    }
}

/// `decodeByte(Object)`: a `Byte`, a `String` parsed, or a `Long` narrowed.
///
/// The reference writes the `QualityScore` column as `%d` (see the module note), so a report it
/// wrote takes the `Long` branch, `byteValue()`; the `String` branch is for a table built in
/// memory with a `%s` column. For a quality from 0 to 127 the two give the same byte.
fn decode_byte(value: Option<&Value>) -> Result<i8, Refused> {
    match value {
        Some(Value::Str(text)) => java_byte(text).map_err(Refused::Report),
        // `((Long) value).byteValue()`, which truncates to the low eight bits.
        Some(Value::Int(number)) => Ok(*number as i8),
        other => Err(illegal_argument(format!(
            "expected a Byte, String, or Long, but got {}",
            shown(other)
        ))),
    }
}

/// `decodeInteger(Object)`: an `Integer`, or a `String` parsed.
///
/// A `Long` is refused, though it is what a `%d` column gives: the `Value` column of the arguments
/// is `%s`, so only an altered format brings one here.
fn decode_integer(value: Option<&Value>) -> Result<i32, Refused> {
    match value {
        Some(Value::Str(text)) => java_int(text).map_err(Refused::Report),
        other => Err(illegal_argument(format!(
            "expected an Integer or a String but got {}",
            shown(other)
        ))),
    }
}

/// `decodeBoolean(Object)`: a `Boolean`, or `Boolean.parseBoolean` of a `String`, which takes any
/// text but `true` for false and refuses none.
fn decode_boolean(value: Option<&Value>) -> Result<bool, Refused> {
    match value {
        Some(Value::Bool(value)) => Ok(*value),
        Some(Value::Str(text)) => Ok(text.eq_ignore_ascii_case("true")),
        other => Err(illegal_argument(format!(
            "expected a Boolean or a String but got {}",
            shown(other)
        ))),
    }
}

/// `"" + value`, where a Java null is the word `null`.
fn shown(value: Option<&Value>) -> String {
    value.map_or("null".to_string(), java_to_string)
}

/// `asDouble(Object)`: a `Double`, or an `Integer` or `Long` widened.
fn as_double(value: &Value) -> Result<f64, Refused> {
    match value {
        Value::Double(number) => Ok(*number),
        Value::Int(number) => Ok(*number as f64),
        other => Err(gatk_exception(format!(
            "Object {} is expected to be either a double, long or integer but it's not either: \
             class {}",
            java_to_string(other),
            class_of(other)
        ))),
    }
}

/// `getRecalDatum(table, row, hasEstimatedQReportedColumn)`.
///
/// The datum is built with a reported quality of **one** and then corrected, because the
/// constructor refuses a negative quality and the setter is what the report's own value goes
/// through. The empirical quality is deliberately left uncomputed.
fn recal_datum(
    table: &Table,
    row: usize,
    has_estimated_q_reported: bool,
) -> Result<SharedDatum, RecalibrationReportError> {
    let observations = as_long(cell(table, row, NUMBER_OBSERVATIONS_COLUMN_NAME)?)?;
    let errors = as_double(cell(table, row, NUMBER_ERRORS_COLUMN_NAME)?)?;
    let reported = if has_estimated_q_reported {
        // The read group table alone carries this column, and it is a Double.
        match cell(table, row, ESTIMATED_Q_REPORTED_COLUMN_NAME)? {
            Value::Double(number) => *number,
            other => return Err(cast(other, "java.lang.Double")),
        }
    } else {
        // `decodeByte(get(row, QUALITY_SCORE_COLUMN_NAME))`, and **not** `asDouble`. The writer
        // declares that column `%d`, so a parsed report hands back a Long and the decoder narrows
        // it with `byteValue()`; a `%s` column would hand back a String and be parsed as a byte.
        decode_byte(Some(cell(table, row, QUALITY_SCORE_COLUMN_NAME)?))? as f64
    };

    let mut datum =
        RecalDatum::new(observations, errors, 1).map_err(RecalibrationReportError::Datum)?;
    datum
        .set_reported_quality(reported)
        .map_err(RecalibrationReportError::Datum)?;
    Ok(Rc::new(RefCell::new(datum)))
}

/// `QualityScoreCovariate.keyFromValue` on a row's `QualityScore` cell. The key is the quality.
fn quality_key(table: &Table, row: usize) -> Result<i32, Refused> {
    key_of_quality(cell(table, row, QUALITY_SCORE_COLUMN_NAME)?)
}

/// The same on any cell: a `String` is parsed as a byte, a `Long` narrowed to an int, and anything
/// else is cast to a `Byte`, which it never is.
///
/// A quality past the table is therefore no refusal here. It is one of the array it indexes.
fn key_of_quality(value: &Value) -> Result<i32, Refused> {
    match value {
        Value::Str(text) => java_byte(text).map(i32::from).map_err(Refused::Report),
        // `((Long) value).intValue()`.
        Value::Int(number) => Ok(*number as i32),
        other => Err(cast(other, "java.lang.Byte")),
    }
}

/// The `EventType` a row names, by its one-letter representation.
fn event_of(table: &Table, row: usize) -> Result<EventType, Refused> {
    let name = string(cell(table, row, EVENT_TYPE_COLUMN_NAME)?)?;
    EventType::from_representation(name).ok_or_else(|| Refused::UnknownEventType(name.to_string()))
}

/// `ReadGroupCovariate.keyFromValue` on a row's `ReadGroup` cell: -1 for a group that `RecalTable0`
/// does not name, which the array it indexes refuses. See the module note.
fn group_key(
    table: &Table,
    row: usize,
    covariates: &StandardCovariateList,
) -> Result<i32, Refused> {
    let name = string(cell(table, row, READGROUP_COLUMN_NAME)?)?;
    Ok(covariates.read_group.key_from_value(name))
}

/// `parseReadGroupTable`: one datum per read group and event.
fn parse_read_group_table(
    table: &Table,
    covariates: &StandardCovariateList,
    tables: &mut RecalibrationTables,
) -> Result<(), RecalibrationReportError> {
    for row in 0..table.rows.len() {
        let group = group_key(table, row, covariates)?;
        let event = event_of(table, row)?.ordinal() as i32;
        let datum = recal_datum(table, row, true)?;
        tables
            .read_group_table_mut()
            .put(datum, &[group, event])
            .map_err(RecalibrationReportError::Nested)?;
    }
    Ok(())
}

/// `parseQualityScoreTable`: one datum per read group, reported quality and event.
fn parse_quality_score_table(
    table: &Table,
    covariates: &StandardCovariateList,
    tables: &mut RecalibrationTables,
) -> Result<(), RecalibrationReportError> {
    for row in 0..table.rows.len() {
        let group = group_key(table, row, covariates)?;
        // `QualityScoreCovariate.keyFromValue`, whose String branch is `Byte.parseByte`.
        let quality = quality_key(table, row)?;
        let event = event_of(table, row)?.ordinal() as i32;
        let datum = recal_datum(table, row, false)?;
        tables
            .quality_score_table_mut()
            .put(datum, &[group, quality, event])
            .map_err(RecalibrationReportError::Nested)?;
    }
    Ok(())
}

/// `parseAllCovariatesTable`: one datum per read group, reported quality, covariate value and event,
/// in the table of the covariate that the row names.
fn parse_all_covariates_table(
    table: &Table,
    covariates: &StandardCovariateList,
    tables: &mut RecalibrationTables,
) -> Result<(), RecalibrationReportError> {
    for row in 0..table.rows.len() {
        let group = group_key(table, row, covariates)?;
        let quality = quality_key(table, row)?;
        let name = string(cell(table, row, COVARIATE_NAME_COLUMN_NAME)?)?;
        let value = cell(table, row, COVARIATE_VALUE_COLUMN_NAME)?;
        let kind = covariates
            .covariate_by_parsed_name(name)
            .ok_or_else(|| Refused::UnknownCovariateName(name.to_string()))?;
        let key = match kind {
            CovariateKind::Context => covariates.context.key_from_value(string(value)?),
            // A cycle past `maximum_cycle_value` is the covariate's to refuse.
            CovariateKind::Cycle => {
                let Value::Str(cycle) = value else {
                    return Err(cast(value, "java.lang.Integer"));
                };
                let cycle = java_int(cycle).map_err(Refused::Report)?;
                let key = covariates.cycle.key_from_value(cycle);
                key.map_err(Refused::Covariate)?
            }
            // The special covariates are not in this table as it is written.
            CovariateKind::ReadGroup => covariates.read_group.key_from_value(string(value)?),
            CovariateKind::QualityScore => key_of_quality(value)?,
        };
        let event = event_of(table, row)?.ordinal() as i32;
        let datum = recal_datum(table, row, false)?;
        let index = covariates.index_by_class(kind) as usize;
        tables.all_tables[index]
            .put(datum, &[group, quality, key, event])
            .map_err(RecalibrationReportError::Nested)?;
    }
    Ok(())
}

/// `initializeQuantizationTable`: read **by row index**, not by the `QualityScore` column.
///
/// A table whose rows are out of order is therefore read as though they were in order. The values
/// go through `toString` and then a parse, so a `%d` column that came back as a `Long` is turned
/// into a byte the long way round.
fn parse_quantization(table: &Table) -> Result<QuantizationInfo, RecalibrationReportError> {
    let mut quals = vec![0u8; 94];
    let mut counts = vec![0i64; 94];
    let rows = table.rows.len();
    for row in 0..rows {
        let quantized = java_to_string(cell(table, row, QUANTIZED_VALUE_COLUMN_NAME)?);
        let count = java_to_string(cell(table, row, QUANTIZED_COUNT_COLUMN_NAME)?);
        let quantized = java_byte(&quantized).map_err(Refused::Report)?;
        let count = java_long(&count).map_err(Refused::Report)?;
        // The row number is narrowed to a byte before it is an index.
        let at = row as i8;
        let (Some(slot), Some(counted)) = (quals.get_mut(at as usize), counts.get_mut(at as usize))
        else {
            return Err(Refused::Java(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {at} out of bounds for length 94"),
            ));
        };
        *slot = quantized as u8;
        *counted = count;
    }
    // The qualities with no row are null, which is seen when the levels are counted.
    if rows < quals.len() {
        return Err(Refused::Java(
            "java.lang.NullPointerException",
            "Cannot invoke \"java.lang.Byte.byteValue()\" because the return value of \
             \"java.util.Iterator.next()\" is null"
                .to_string(),
        ));
    }
    Ok(QuantizationInfo::new(quals, counts))
}

/// `initializeArgumentCollectionTable`: a chain of name comparisons over the `Arguments` table.
///
/// `null` is turned into a real absence first, so `binary_tag_name` of `null` is nothing rather
/// than the four characters. The `covariate` argument is checked against the four standard class
/// names and anything else is refused.
fn parse_arguments(
    table: &Table,
) -> Result<(RecalibrationArguments, i32), RecalibrationReportError> {
    let mut arguments = RecalibrationArguments::default();
    let mut quantizing_levels = 16;
    let standard = "[ReadGroupCovariate, QualityScoreCovariate, ContextCovariate, CycleCovariate]";

    for row in 0..table.rows.len() {
        let name = java_to_string(cell(table, row, ARGUMENT_COLUMN_NAME)?);
        let value = cell(table, row, ARGUMENT_VALUE_COLUMN_NAME)?;
        // "if (value.equals("null")) value = null;", before any comparison.
        let null = Value::Str("null".to_string());
        let value = Some(value).filter(|value| **value != null && **value != Value::Null);
        // `(String) value`, of a null too.
        let as_string = || value.map(string).transpose();
        // The arguments of SOLiD data are read to be refused, a null included.
        let not_solid = |only: &str| {
            Refused::Java(
                "org.broadinstitute.hellbender.exceptions.UserException",
                format!("Solid is not supported. Only {only} is allowed as value for {name}"),
            )
        };

        match name.as_str() {
            "covariate" => {
                let Some(value) = value else { continue };
                let value = java_to_string(value);
                let mut found: Vec<&str> = value.split(',').collect();
                // `String.split` leaves out the empty strings at the end.
                while found.last() == Some(&"") {
                    found.pop();
                }
                let found = format!("[{}]", found.join(", "));
                if found != standard {
                    return Err(RecalibrationReportError::NonStandardCovariates {
                        supported: standard.to_string(),
                        found,
                    });
                }
            }
            "no_standard_covs" => {
                if decode_boolean(value)? {
                    return Err(Refused::Java(
                        "org.broadinstitute.hellbender.exceptions.UserException",
                        format!(
                            "Non-standard covariates are not supported. Only the following are \
                             supported {standard} but no_standard_covs was true"
                        ),
                    ));
                }
            }
            "solid_recal_mode" if as_string()? != Some("SET_Q_ZERO") => {
                return Err(not_solid("SET_Q_ZERO"));
            }
            "solid_nocall_strategy" if as_string()? != Some("THROW_EXCEPTION") => {
                return Err(not_solid("THROW_EXCEPTION"));
            }
            "mismatches_context_size" => {
                arguments.mismatches_context_size = decode_integer(value)?;
            }
            "indels_context_size" => arguments.indels_context_size = decode_integer(value)?,
            "maximum_cycle_value" => arguments.maximum_cycle_value = decode_integer(value)?,
            "low_quality_tail" => arguments.low_qual_tail = decode_byte(value)? as u8,
            "mismatches_default_quality" => {
                arguments.mismatches_default_quality = decode_byte(value)?;
            }
            "deletions_default_quality" => {
                arguments.deletions_default_quality = decode_byte(value)?;
            }
            "insertions_default_quality" => {
                arguments.insertions_default_quality = decode_byte(value)?;
            }
            "quantizing_levels" => quantizing_levels = decode_integer(value)?,
            "default_platform" => arguments.default_platform = as_string()?.map(str::to_string),
            "force_platform" => arguments.force_platform = as_string()?.map(str::to_string),
            "binary_tag_name" => arguments.binary_tag_name = as_string()?.map(str::to_string),
            // Read, cast and left alone, as is a name that no comparison knows.
            "recalibration_report" => {
                as_string()?;
            }
            _ => {}
        }
    }
    Ok((arguments, quantizing_levels))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_null_argument_is_an_absence_and_not_four_characters() {
        // The `covariate` row is skipped when its value is `null`, so a report that names no
        // covariates at all is not refused.
        let mut table = Table::new("Arguments", "", crate::gatk_report::Sorting::DoNotSort);
        table.add_column("Argument", "%s");
        table.add_column("Value", "%s");
        table.set("0", "Argument", Value::Str("covariate".into()));
        table.set("0", "Value", Value::Str("null".into()));
        assert!(parse_arguments(&table).is_ok());
    }

    /// `String.split` leaves out the empty strings at the end, and no others.
    #[test]
    fn a_covariate_list_may_end_in_commas_and_platforms_are_kept() {
        let read = |rows: &[(&str, Value)]| {
            let mut table = Table::new("Arguments", "", crate::gatk_report::Sorting::DoNotSort);
            table.add_column("Argument", "%s");
            table.add_column("Value", "%s");
            for (at, (name, value)) in rows.iter().enumerate() {
                table.set(&at.to_string(), "Argument", Value::Str((*name).into()));
                table.set(&at.to_string(), "Value", value.clone());
            }
            parse_arguments(&table).map(|(arguments, _)| arguments)
        };
        let text = |value: &str| Value::Str(value.into());
        let standard = "ReadGroupCovariate,QualityScoreCovariate,ContextCovariate,CycleCovariate";
        assert!(read(&[("covariate", text(&format!("{standard},,")))]).is_ok());
        assert!(read(&[("covariate", text(&format!(",{standard}")))]).is_err());
        assert!(read(&[("covariate", text(","))]).is_err());
        let arguments = read(&[
            ("default_platform", text("illumina")),
            ("force_platform", text("454")),
        ])
        .unwrap();
        assert_eq!(arguments.default_platform.as_deref(), Some("illumina"));
        assert_eq!(arguments.force_platform.as_deref(), Some("454"));
        // `(String) value`, of a value nothing asks for.
        assert!(read(&[("recalibration_report", Value::Int(1))]).is_err());
    }

    #[test]
    fn a_non_standard_covariate_list_is_refused_with_both_lists() {
        let mut table = Table::new("Arguments", "", crate::gatk_report::Sorting::DoNotSort);
        table.add_column("Argument", "%s");
        table.add_column("Value", "%s");
        table.set("0", "Argument", Value::Str("covariate".into()));
        table.set(
            "0",
            "Value",
            Value::Str("ReadGroupCovariate,NonesuchCovariate".into()),
        );
        let error = parse_arguments(&table).unwrap_err();
        assert!(
            error.message().contains("NonesuchCovariate"),
            "{}",
            error.message()
        );
        assert!(
            error.message().contains("ContextCovariate"),
            "{}",
            error.message()
        );
    }
}
