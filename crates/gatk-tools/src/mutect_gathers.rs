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
//! `GatherNormalArtifactData` concatenates in the order it was given, empty shards included, and
//! writes each record again from what it decoded.
//!
//! # The sum is a double
//!
//! `MutectStats` holds a `double` and the writer formats it as one, so shards of `1` and `2` come
//! back as `3.0`.

use gatk_engine::pileup_summary::{self, PileupSummary, PileupSummaryError};
use gatk_engine::tsv_table::{java_double_to_string, write_table, Table, TableError};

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
}

impl GatherError {
    pub fn java_class(&self) -> &'static str {
        match self {
            GatherError::UnknownStatistic(_) => "java.lang.IllegalStateException",
            GatherError::PileupSummary(error) => error.java_class(),
        }
    }

    pub fn message(&self) -> String {
        match self {
            GatherError::UnknownStatistic(statistic) => {
                format!("aggregations list missing key {statistic}")
            }
            // `UserException.BadInput.getMessage()` prefixes `Bad input: `, which the pileup
            // summary's own error carries without: its suite compares the message and this one
            // compares what the tool printed.
            GatherError::PileupSummary(error) => {
                if self.java_class().ends_with("$BadInput") {
                    format!("Bad input: {}", error.message())
                } else {
                    error.message()
                }
            }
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
pub fn read_stats(text: &str, source: &str) -> Result<Vec<MutectStat>, TableError> {
    let table = Table::parse(text, source)?;
    (table.rows.iter().zip(&table.row_lines))
        .map(|(row, &line)| {
            Ok(MutectStat {
                statistic: table.get(row, STATS_COLUMNS[0])?.to_string(),
                value: table.get_double(row, STATS_COLUMNS[1], source, line)?,
            })
        })
        .collect()
}

/// `MergeMutectStats.doWork`: every shard's statistics summed, in the order the keys were first
/// seen.
///
/// The reference accumulates into a `HashMap` and writes the entry set, so a file with more than
/// one statistic would have Java's hash order; every file this port has met carries `callable`
/// alone, which is the only key the aggregation map allows anyway, so first-seen order is enough.
pub fn merge_stats(shards: &[Vec<MutectStat>]) -> Result<String, GatherError> {
    let mut order: Vec<&String> = Vec::new();
    let mut values: Vec<Vec<f64>> = Vec::new();
    for stat in shards.iter().flatten() {
        match order.iter().position(|name| **name == stat.statistic) {
            Some(index) => values[index].push(stat.value),
            None => {
                order.push(&stat.statistic);
                values.push(vec![stat.value]);
            }
        }
    }
    for statistic in &order {
        if *statistic != CALLABLE_SITES_NAME {
            return Err(GatherError::UnknownStatistic(statistic.to_string()));
        }
    }
    let mut text = STATS_COLUMNS.join("\t");
    text.push('\n');
    for (statistic, values) in order.iter().zip(&values) {
        let total = gatk_engine::stream_sum::double_stream_sum(values);
        text.push_str(&format!("{statistic}\t{}\n", java_double_to_string(total)));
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

/// `NormalArtifactRecord.readFromFile`, each record as its writer composes it again.
pub fn read_normal_artifacts(text: &str, source: &str) -> Result<Vec<Vec<String>>, TableError> {
    let table = Table::parse(text, source)?;
    let [normal_alt, normal_depth, tumor_alt, tumor_depth, downsampling, kind] =
        crate::get_normal_artifact_data::COLUMNS;
    (table.rows.iter().zip(&table.row_lines))
        .map(|(row, &line)| {
            let int = |column| -> Result<String, TableError> {
                Ok(table.get_int(row, column, source, line)?.to_string())
            };
            Ok(vec![
                int(normal_alt)?,
                int(normal_depth)?,
                int(tumor_alt)?,
                int(tumor_depth)?,
                java_double_to_string(table.get_double(row, downsampling, source, line)?),
                table.get(row, kind)?.to_string(),
            ])
        })
        .collect()
}

/// `GatherNormalArtifactData.doWork`: every shard's records, in the order given, under one header.
pub fn gather_normal_artifact_data(records: &[Vec<String>]) -> String {
    write_table(&crate::get_normal_artifact_data::COLUMNS, records, &[])
}
