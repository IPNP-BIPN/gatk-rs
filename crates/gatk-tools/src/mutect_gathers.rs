//! The three gathers a scattered Mutect run ends with, ported from
//! `MergeMutectStats`, `GatherPileupSummaries` and `GatherNormalArtifactData` (GATK 4.6.2.0).
//!
//! The record formats are already ported: [`gatk_engine::pileup_summary`] and
//! [`crate::get_normal_artifact_data`]. What is here is what each tool does with several shards.
//!
//! # The three disagree about everything else
//!
//! `MergeMutectStats` sums, and refuses any statistic its aggregation map does not hold: that map
//! carries `callable` and nothing else, so a shard with a second statistic ends the run.
//!
//! `GatherPileupSummaries` sorts its FILES by their first record against the sequence dictionary,
//! having first dropped the files with no records at all, and does not sort within a file.
//!
//! `GatherNormalArtifactData` concatenates in the order it was given, empty shards included.
//!
//! # The sum is a double
//!
//! `MutectStats` holds a `double` and the writer formats it as one, so shards of `1` and `2` come
//! back as `3.0`.

use gatk_engine::pileup_summary::{self, PileupSummary, PileupSummaryError};
use gatk_engine::tsv_table::{java_double_to_string, Table, TableError};

/// `Mutect2Engine.CALLABLE_SITES_NAME`, the one statistic the aggregation map holds.
pub const CALLABLE_SITES_NAME: &str = "callable";

/// `MutectStats`'s two columns.
pub const STATS_COLUMNS: [&str; 2] = ["statistic", "value"];

/// What a gather refuses.
#[derive(Debug, Clone, PartialEq)]
pub enum GatherError {
    /// `Utils.validate` on a statistic the aggregation map does not hold.
    UnknownStatistic(String),
    /// The pileup-summary reader or writer refused.
    PileupSummary(PileupSummaryError),
    /// The normal-artifact reader refused.
    Table(TableError),
}

impl GatherError {
    pub fn java_class(&self) -> &'static str {
        match self {
            GatherError::UnknownStatistic(_) => "java.lang.IllegalStateException",
            GatherError::PileupSummary(error) => error.java_class(),
            GatherError::Table(error) => error.java_class(),
        }
    }

    pub fn message(&self) -> String {
        match self {
            GatherError::UnknownStatistic(statistic) => {
                format!("aggregations list missing key {statistic}")
            }
            // `UserException.BadInput.getMessage()` prefixes `Bad input: `, which the two errors
            // carry without: their suites compare the message and this one compares what the tool
            // printed.
            GatherError::PileupSummary(error) => self.printed(error.message()),
            GatherError::Table(error) => self.printed(error.message()),
        }
    }

    fn printed(&self, message: String) -> String {
        if self.java_class().ends_with("$BadInput") {
            format!("Bad input: {message}")
        } else {
            message
        }
    }
}

/// One row of a stats file.
#[derive(Debug, Clone, PartialEq)]
pub struct MutectStat {
    pub statistic: String,
    pub value: f64,
}

/// `MutectStats.readFromFile`, which is the two columns and nothing else.
pub fn read_stats(text: &str) -> Vec<MutectStat> {
    text.lines()
        .skip(1)
        .filter(|line| !line.is_empty())
        .filter_map(|line| line.split_once('\t'))
        .map(|(statistic, value)| MutectStat {
            statistic: statistic.to_string(),
            value: value.parse().unwrap_or(f64::NAN),
        })
        .collect()
}

/// `MergeMutectStats.doWork`: every shard's statistics summed, in the order the keys were first
/// seen.
///
/// The reference accumulates into a `HashMap` and writes the entry set, so a file with more than
/// one statistic would have Java's hash order; every file this port has met carries `callable`
/// alone, which is the only key the aggregation map allows anyway, so first-seen order is enough.
pub fn merge_stats(shards: &[&str]) -> Result<String, GatherError> {
    let mut order: Vec<String> = Vec::new();
    let mut totals: Vec<f64> = Vec::new();
    for shard in shards {
        for stat in read_stats(shard) {
            match order.iter().position(|name| *name == stat.statistic) {
                Some(index) => totals[index] += stat.value,
                None => {
                    order.push(stat.statistic);
                    totals.push(stat.value);
                }
            }
        }
    }
    for statistic in &order {
        if statistic != CALLABLE_SITES_NAME {
            return Err(GatherError::UnknownStatistic(statistic.clone()));
        }
    }
    let mut text = STATS_COLUMNS.join("\t");
    text.push('\n');
    for (statistic, total) in order.iter().zip(totals.iter()) {
        text.push_str(&format!("{statistic}\t{}\n", java_double_to_string(*total)));
    }
    Ok(text)
}

/// `GatherPileupSummaries.doWork`: the empty files dropped, the rest sorted by their FIRST record,
/// then concatenated.
///
/// Each input is its text and the name the messages use.
pub fn gather_pileup_summaries(
    inputs: &[(&str, &str)],
    dictionary: &[String],
) -> Result<String, GatherError> {
    let mut kept: Vec<(&str, &str, PileupSummary)> = Vec::new();
    for (text, source) in inputs {
        let (_, records) =
            pileup_summary::read_from_file(text, source).map_err(GatherError::PileupSummary)?;
        // `removeEmptyFiles` runs before the sort, so an empty shard is never a first record.
        if let Some(first) = records.first() {
            kept.push((text, source, first.clone()));
        }
    }
    kept.sort_by(|left, right| pileup_summary::compare(dictionary, &left.2, &right.2));
    let ordered: Vec<(&str, &str)> = kept
        .iter()
        .map(|(text, source, _)| (*text, *source))
        .collect();
    pileup_summary::gather(&ordered).map_err(GatherError::PileupSummary)
}

/// The column line of `GatherNormalArtifactData`'s output, written once whatever follows.
pub fn normal_artifact_header() -> String {
    crate::get_normal_artifact_data::COLUMNS.join("\t") + "\n"
}

/// One shard of `GatherNormalArtifactData.doWork`: read into records, and written from them, so a
/// number comes out as Java prints it and the columns in the writer's order.
pub fn normal_artifact_records(text: &str, source: &str) -> Result<String, GatherError> {
    match plain_artifact_records(text) {
        Some(records) => Ok(records),
        None => read_artifact_records(text, source),
    }
}

/// The records of a shard as `GetNormalArtifactData` writes one, whose lines come out as they are
/// but for the way the number is spelt; `None` for a shard with anything else in it.
fn plain_artifact_records(text: &str) -> Option<String> {
    if text
        .bytes()
        .any(|byte| matches!(byte, b'"' | b'\\' | b'#' | b'\r'))
    {
        return None;
    }
    let lines = text.strip_prefix(&normal_artifact_header())?.lines();
    let as_java_prints_it = |count: &str| match count.as_bytes() {
        [b'0'] => true,
        [b'1'..=b'9', rest @ ..] => rest.len() < 9 && rest.iter().all(u8::is_ascii_digit),
        _ => false,
    };
    // Few numbers, each of them many times.
    let mut spelt = std::collections::HashMap::new();
    let mut out = String::with_capacity(text.len());
    for line in lines {
        let mut rest = line;
        for _ in 0..4 {
            let (count, after) = rest.split_once('\t')?;
            if !as_java_prints_it(count) {
                return None;
            }
            rest = after;
        }
        let (downsampling, kind) = rest.split_once('\t')?;
        if kind.contains('\t') {
            return None;
        }
        if !spelt.contains_key(downsampling) {
            let number = pileup_summary::parse_java_double(downsampling)?;
            spelt.insert(downsampling, java_double_to_string(number));
        }
        out.push_str(&line[..line.len() - rest.len()]);
        out.push_str(&spelt[downsampling]);
        out.push('\t');
        out.push_str(kind);
        out.push('\n');
    }
    Some(out)
}

fn read_artifact_records(text: &str, source: &str) -> Result<String, GatherError> {
    use std::fmt::Write;

    let table = Table::parse(text, source).map_err(GatherError::Table)?;
    let mut out = String::with_capacity(text.len());
    for (row, line) in table.rows.iter().zip(&table.row_lines) {
        for column in &crate::get_normal_artifact_data::COLUMNS[..4] {
            let count = table.get_int(row, column, source, *line);
            let _ = write!(out, "{}\t", count.map_err(GatherError::Table)?);
        }
        let get = |column| table.get(row, column).map_err(GatherError::Table);
        let (column, kind) = ("downsampling", "type");
        let downsampling = pileup_summary::parse_java_double(get(column)?).ok_or_else(|| {
            // `DataLine.getDouble` says `int` too.
            GatherError::Table(TableError::NotAnInteger {
                source: source.to_string(),
                line: *line,
                column: column.to_string(),
                value: get(column).unwrap_or_default().to_string(),
            })
        })?;
        let kind = gatk_engine::tsv_table::quote_if_needed(get(kind)?);
        let _ = writeln!(out, "{}\t{kind}", java_double_to_string(downsampling));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plain shard is written without the reader and any other goes through it: the two agree.
    #[test]
    fn a_plain_shard_comes_out_as_the_reader_gives_it() {
        let row = "3\t44\t0\t77\t0.760\tSMALL_INDEL\n";
        for (rows, plain) in [
            (String::new(), true),
            (
                row.repeat(2) + "10\t1\t2\t3\t1\tSNV\n1\t1\t1\t1\tNaN\t",
                true,
            ),
            (row.replace("44", "+44"), false),
            (row.replace("44", "044"), false),
            (row.replace("44", ""), false),
            (row.replace("44", "9999999999"), false),
            (row.replace("0.760", "often"), false),
            (row.replace("SMALL", "a \\ b"), false),
            (row.replace("SMALL_INDEL", "SMALL\tINDEL"), false),
            (String::from("#a comment\n") + row, false),
            (String::from(row) + "\n", false),
            (row.replace('\n', "\r\n"), false),
        ] {
            let text = normal_artifact_header() + &rows;
            let read = read_artifact_records(&text, "shard");
            assert_eq!(normal_artifact_records(&text, "shard"), read, "{rows:?}");
            assert_eq!(plain_artifact_records(&text).is_some(), plain, "{rows:?}");
        }
        let other_order = "type\tnormal_alt\tnormal_dp\ttumor_alt\ttumor_dp\tdownsampling\nSNV\t1\t2\t3\t4\t0.50\n";
        assert_eq!(
            normal_artifact_records(other_order, "shard").expect("a table"),
            "1\t2\t3\t4\t0.5\tSNV\n"
        );
    }
}
