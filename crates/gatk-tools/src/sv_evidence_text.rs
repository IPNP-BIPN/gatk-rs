//! The three text codecs of SV evidence that carry one sample per line, and what
//! `PrintSVEvidence` does with them (GATK 4.7.0.0):
//!
//! - `DiscordantPairEvidenceCodec` (`.pe.txt`): `contig start strand contig2 end strand2 sample`,
//!   positions zero-based on disk and one-based in the feature, strands `+` or `-`;
//! - `SplitReadEvidenceCodec` (`.sr.txt`): `contig position direction count sample`, the direction
//!   `left` or `right`;
//! - `BafEvidenceCodec` (`.baf.txt`): `contig position value sample`, the value written by
//!   `DecimalFormat("#.00")`.
//!
//! Each feature is one base long (`getEnd()` is the start, even for a pair). Pairs go straight to
//! the sink; split reads and B-allele fractions go through `AbstractEvidenceSortMerger`, which
//! orders the records of one locus by sample (and split reads then by direction, left first) and
//! refuses two that compare equal.

use crate::site_depth_to_baf::format_baf;

/// One line of a `.pe.txt`, `.sr.txt` or `.baf.txt`, decoded.
#[derive(Debug, Clone, PartialEq)]
pub enum Evidence {
    Pair {
        contig: String,
        start: i32,
        start_strand: bool,
        end_contig: String,
        end: i32,
        end_strand: bool,
        sample: String,
    },
    Split {
        contig: String,
        position: i32,
        right: bool,
        count: i32,
        sample: String,
    },
    Baf {
        contig: String,
        position: i32,
        value: f64,
        sample: String,
    },
}

/// Which of the three codecs a file is read with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Pair,
    Split,
    Baf,
}

impl Kind {
    /// The kind for a `FeatureOutputCodecFinder` feature type, if it is one of the three.
    pub fn of_feature_type(feature_type: &str) -> Option<Kind> {
        match feature_type {
            "DiscordantPairEvidence" => Some(Kind::Pair),
            "SplitReadEvidence" => Some(Kind::Split),
            "BafEvidence" => Some(Kind::Baf),
            _ => None,
        }
    }
}

/// `Integer.parseUnsignedInt`, which refuses a sign.
fn unsigned(text: &str) -> Result<i32, String> {
    if text.starts_with(['+', '-']) {
        return Err(format!("For input string: \"{text}\""));
    }
    text.parse::<u32>()
        .ok()
        .and_then(|value| i32::try_from(value).ok())
        .ok_or_else(|| format!("For input string: \"{text}\""))
}

/// The codec's `decode(line)`; the error is the exception's message.
pub fn decode(kind: Kind, line: &str) -> Result<Evidence, String> {
    let tokens: Vec<&str> = line.split('\t').collect();
    let columns = |wanted: usize| {
        if tokens.len() == wanted {
            Ok(())
        } else {
            Err(format!("Invalid number of columns: {}", tokens.len()))
        }
    };
    match kind {
        Kind::Pair => {
            columns(7)?;
            Ok(Evidence::Pair {
                contig: tokens[0].to_string(),
                start: unsigned(tokens[1])? + 1,
                start_strand: tokens[2] == "+",
                end_contig: tokens[3].to_string(),
                end: unsigned(tokens[4])? + 1,
                end_strand: tokens[5] == "+",
                sample: tokens[6].to_string(),
            })
        }
        Kind::Split => {
            columns(5)?;
            let position = unsigned(tokens[1])? + 1;
            if tokens[2] != "left" && tokens[2] != "right" {
                return Err(format!("Invalid direction: {}", tokens[2]));
            }
            Ok(Evidence::Split {
                contig: tokens[0].to_string(),
                position,
                right: tokens[2] == "right",
                count: unsigned(tokens[3])?,
                sample: tokens[4].to_string(),
            })
        }
        Kind::Baf => {
            columns(4)?;
            let position = unsigned(tokens[1])? + 1;
            // shortcut: Rust's parse is stricter than Double.parseDouble ("1d", hex, padding),
            // upgrade if an evidence file writes a value that way.
            let value = tokens[2]
                .parse::<f64>()
                .map_err(|_| format!("For input string: \"{}\"", tokens[2]))?;
            Ok(Evidence::Baf {
                contig: tokens[0].to_string(),
                position,
                value,
                sample: tokens[3].to_string(),
            })
        }
    }
}

impl Evidence {
    /// The feature's contig and its one base, `getStart()` and `getEnd()`.
    pub fn locus(&self) -> (&str, i32) {
        match self {
            Evidence::Pair { contig, start, .. } => (contig, *start),
            Evidence::Split {
                contig, position, ..
            }
            | Evidence::Baf {
                contig, position, ..
            } => (contig, *position),
        }
    }

    pub fn sample(&self) -> &str {
        match self {
            Evidence::Pair { sample, .. }
            | Evidence::Split { sample, .. }
            | Evidence::Baf { sample, .. } => sample,
        }
    }

    /// The codec's static `encode`, without the newline.
    pub fn encode(&self) -> String {
        let strand = |plus: bool| if plus { "+" } else { "-" };
        match self {
            Evidence::Pair {
                contig,
                start,
                start_strand,
                end_contig,
                end,
                end_strand,
                sample,
            } => format!(
                "{contig}\t{}\t{}\t{end_contig}\t{}\t{}\t{sample}",
                start - 1,
                strand(*start_strand),
                end - 1,
                strand(*end_strand)
            ),
            Evidence::Split {
                contig,
                position,
                right,
                count,
                sample,
            } => format!(
                "{contig}\t{}\t{}\t{count}\t{sample}",
                position - 1,
                if *right { "right" } else { "left" }
            ),
            Evidence::Baf {
                contig,
                position,
                value,
                sample,
            } => format!(
                "{contig}\t{}\t{}\t{sample}",
                position - 1,
                format_baf(*value)
            ),
        }
    }

    /// The sort merger's comparator within one locus; `None` for pairs, which have no merger.
    fn same_locus_key(&self) -> Option<(&str, bool)> {
        match self {
            Evidence::Pair { .. } => None,
            Evidence::Split { sample, right, .. } => Some((sample, *right)),
            Evidence::Baf { sample, .. } => Some((sample, false)),
        }
    }

    /// The merger's `complain`, a `UserException`'s message.
    fn complaint(&self) -> String {
        match self {
            Evidence::Split {
                contig,
                position,
                right,
                sample,
                ..
            } => format!(
                "Two instances of SplitReadEvidence for sample {sample} at {contig}:{position}{}",
                if *right { " right" } else { " left" }
            ),
            Evidence::Baf {
                contig,
                position,
                sample,
                ..
            } => format!("Two instances of BafEvidence for sample {sample} at {contig}:{position}"),
            Evidence::Pair { .. } => unreachable!("pairs have no sort merger"),
        }
    }
}

/// `makeSortMerger(...)` fed `records` in walk order: pairs unchanged; split reads and B-allele
/// fractions reordered within each locus. `Err` carries what was written before the refusal and
/// the `UserException`'s message.
pub fn sort_merge(records: Vec<Evidence>) -> Result<Vec<Evidence>, (Vec<Evidence>, String)> {
    if records
        .iter()
        .all(|record| record.same_locus_key().is_none())
    {
        return Ok(records);
    }
    let mut out: Vec<Evidence> = Vec::with_capacity(records.len());
    let mut group: Vec<Evidence> = Vec::new();
    let flush = |group: &mut Vec<Evidence>, out: &mut Vec<Evidence>| -> Result<(), String> {
        // `PriorityQueue.poll` in comparator order; a tie is refused when the second is polled,
        // before the first is written.
        group.sort_by(|a, b| a.same_locus_key().cmp(&b.same_locus_key()));
        for index in 0..group.len() {
            if index + 1 < group.len()
                && group[index].same_locus_key() == group[index + 1].same_locus_key()
            {
                return Err(group[index + 1].complaint());
            }
            out.push(group[index].clone());
        }
        group.clear();
        Ok(())
    };
    for record in records {
        if group
            .last()
            .is_some_and(|last| last.locus() != record.locus())
        {
            if let Err(message) = flush(&mut group, &mut out) {
                return Err((out, message));
            }
        }
        group.push(record);
    }
    if let Err(message) = flush(&mut group, &mut out) {
        return Err((out, message));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_codec_round_trips_its_line() {
        for (kind, line) in [
            (Kind::Pair, "chr22\t30500010\t+\tchr22\t30500400\t-\tNA1"),
            (Kind::Split, "chr22\t30500010\tright\t3\tNA1"),
            (Kind::Baf, "chr22\t30500010\t.50\tNA1"),
        ] {
            assert_eq!(decode(kind, line).expect("a record").encode(), line);
        }
    }

    #[test]
    fn a_wrong_column_count_and_a_bad_direction_are_refused() {
        assert_eq!(
            decode(Kind::Split, "chr22\t1\tleft\t3"),
            Err("Invalid number of columns: 4".to_string())
        );
        assert_eq!(
            decode(Kind::Split, "chr22\t1\tup\t3\tNA1"),
            Err("Invalid direction: up".to_string())
        );
    }

    #[test]
    fn one_locus_is_ordered_by_sample_then_direction_and_ties_refused() {
        let split = |sample: &str, right: bool| Evidence::Split {
            contig: "chr1".to_string(),
            position: 5,
            right,
            count: 1,
            sample: sample.to_string(),
        };
        let merged = sort_merge(vec![split("b", false), split("a", true), split("a", false)])
            .expect("no tie");
        assert_eq!(
            merged,
            vec![split("a", false), split("a", true), split("b", false)]
        );
        let (written, message) =
            sort_merge(vec![split("a", true), split("a", true)]).expect_err("a tie");
        assert!(written.is_empty());
        assert_eq!(
            message,
            "Two instances of SplitReadEvidence for sample a at chr1:5 right"
        );
    }
}
