//! `AbstractConcordanceWalker.ConcordanceIterator`, ported from
//! `org.broadinstitute.hellbender.engine.AbstractConcordanceWalker` (GATK 4.6.2.0), with
//! `ConcordanceState` from `org.broadinstitute.hellbender.tools.walkers.validation`.
//!
//! Two VCFs walked in lockstep, each step labelled with one of five states. The labels are the
//! visible part; which of the two iterators a step consumes is what decides everything after it.
//!
//! # A same-locus disagreement advances truth alone
//!
//! ```java
//! } else {
//!     // advance truth in case of same-locus discordance -- we could equally well advance eval
//!     return TruthVersusEval.falseNegative(truthIterator.next());
//! }
//! ```
//!
//! The eval record stays where it is and is compared against the **next** truth record. In the
//! golden that is three steps from one disagreement: truth `chr1:200 AT/A` and eval `chr1:200 A/C`
//! disagree, so truth 200 is a false negative; eval 200 then sits before truth 210 and comes out a
//! false positive; and truth 210 is a false negative of its own. A port pairing locally would emit
//! one step here and disagree with the reference on everything downstream.
//!
//! # A filtered eval record is labelled by what truth has
//!
//! At a truth locus it is a filtered **false negative** and consumes both iterators without ever
//! asking whether the two agree. Alone it is a filtered **true negative**. The same record, the
//! same filter, two different labels.
//!
//! # Two of the five states depend on the walker's filters
//!
//! The base class drops filtered **truth** records and keeps every eval record, which is what makes
//! the two filtered states reachable. A walker that drops filtered records on both sides, as
//! `EvaluateInfoFieldConcordance` does, can never produce them: the golden runs the same two files
//! through both filter sets and the second one has no filtered state in it at all.
//!
//! # The order is the dictionary's
//!
//! `VariantContextComparator` compares the contig's index in the sequence dictionary and then the
//! start. Nothing looks at the end of a record, so a spanning deletion sorts by where it begins.

/// `ConcordanceState`, with the abbreviations the summary tables print.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConcordanceState {
    TruePositive,
    FalsePositive,
    FalseNegative,
    FilteredTrueNegative,
    FilteredFalseNegative,
}

impl ConcordanceState {
    /// `getAbbreviation()`.
    pub fn abbreviation(&self) -> &'static str {
        match self {
            ConcordanceState::TruePositive => "TP",
            ConcordanceState::FalsePositive => "FP",
            ConcordanceState::FalseNegative => "FN",
            ConcordanceState::FilteredTrueNegative => "FTN",
            ConcordanceState::FilteredFalseNegative => "FFN",
        }
    }

    /// The enum constant's own name, which is what an unexpected-state message quotes.
    pub fn name(&self) -> &'static str {
        match self {
            ConcordanceState::TruePositive => "TRUE_POSITIVE",
            ConcordanceState::FalsePositive => "FALSE_POSITIVE",
            ConcordanceState::FalseNegative => "FALSE_NEGATIVE",
            ConcordanceState::FilteredTrueNegative => "FILTERED_TRUE_NEGATIVE",
            ConcordanceState::FilteredFalseNegative => "FILTERED_FALSE_NEGATIVE",
        }
    }
}

/// One step of the traversal: `TruthVersusEval`, as indices into the two filtered inputs.
///
/// Indices rather than records, so that a caller can keep whatever record type it already has and
/// so that "the same record twice" is visible as the same index.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TruthVersusEval {
    pub truth: Option<usize>,
    pub eval: Option<usize>,
    pub state: ConcordanceState,
}

/// As much of a record as the iterator itself looks at.
pub trait ConcordanceRecord {
    fn contig(&self) -> &str;
    fn start(&self) -> i32;
    fn is_filtered(&self) -> bool;
}

impl ConcordanceRecord for htsjdk_vcf::variant::VariantContext {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.start as i32
    }
    fn is_filtered(&self) -> bool {
        self.is_filtered()
    }
}

/// A record and its place in its file, which is what [`concordance`] walks.
impl<T: ConcordanceRecord> ConcordanceRecord for (usize, &T) {
    fn contig(&self) -> &str {
        self.1.contig()
    }
    fn start(&self) -> i32 {
        self.1.start()
    }
    fn is_filtered(&self) -> bool {
        self.1.is_filtered()
    }
}

/// A record compared whose contig the walk's dictionary does not name: `VariantContextComparator`
/// unboxes the index its map does not hold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnknownContig;

impl UnknownContig {
    pub fn java_class(&self) -> &'static str {
        "java.lang.NullPointerException"
    }

    pub fn message(&self) -> &'static str {
        "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \
         \"java.util.Map.get(Object)\" is null"
    }
}

/// `VariantContextComparator`: the contig's index in the dictionary, then the start.
fn compare<T: ConcordanceRecord>(
    left: &T,
    right: &T,
    dictionary: &[String],
) -> Result<std::cmp::Ordering, UnknownContig> {
    let index = |record: &T| {
        (dictionary.iter())
            .position(|contig| contig == record.contig())
            .ok_or(UnknownContig)
    };
    let here = index(left)?;
    if left.contig() == right.contig() {
        return Ok(left.start().cmp(&right.start()));
    }
    Ok(here
        .cmp(&index(right)?)
        .then(left.start().cmp(&right.start())))
}

/// The whole traversal: every step, in order.
///
/// `truth` and `eval` are the records that survived the walker's own filters, in file order.
/// `concordant` is `areVariantsAtSameLocusConcordant`, which each tool defines for itself.
pub fn concordance<T: ConcordanceRecord>(
    truth: &[T],
    eval: &[T],
    dictionary: &[String],
    concordant: impl Fn(&T, &T) -> bool,
) -> Result<Vec<TruthVersusEval>, UnknownContig> {
    let numbered = |records| <[T]>::iter(records).enumerate().map(Ok);
    let mut steps = Vec::new();
    concordance_stream(
        numbered(truth),
        numbered(eval),
        dictionary,
        |truth, eval| concordant(truth.1, eval.1),
        |truth, eval, state| {
            steps.push(TruthVersusEval {
                truth: truth.map(|(index, _)| index),
                eval: eval.map(|(index, _)| index),
                state,
            });
            Ok::<(), UnknownContig>(())
        },
    )?;
    Ok(steps)
}

/// [`concordance`] over records read as the walk needs them: each side holds the one record it is
/// at, and `step` is given the records of a step, truth then eval, with its state. The walk ends at
/// the first error, a record's or `step`'s.
pub fn concordance_stream<T: ConcordanceRecord, E: From<UnknownContig>>(
    mut truth: impl Iterator<Item = Result<T, E>>,
    mut eval: impl Iterator<Item = Result<T, E>>,
    dictionary: &[String],
    concordant: impl Fn(&T, &T) -> bool,
    mut step: impl FnMut(Option<T>, Option<T>, ConcordanceState) -> Result<(), E>,
) -> Result<(), E> {
    // Eval alone: filtered or not decides the label.
    let alone = |record: &T| {
        if record.is_filtered() {
            ConcordanceState::FilteredTrueNegative
        } else {
            ConcordanceState::FalsePositive
        }
    };
    let mut at_truth = truth.next().transpose()?;
    let mut at_eval = eval.next().transpose()?;
    loop {
        let state = match (&at_truth, &at_eval) {
            (None, None) => return Ok(()),
            (None, Some(eval)) => alone(eval),
            (Some(_), None) => ConcordanceState::FalseNegative,
            (Some(truth), Some(eval)) => match compare(truth, eval, dictionary)? {
                std::cmp::Ordering::Greater => alone(eval),
                std::cmp::Ordering::Less => ConcordanceState::FalseNegative,
                // Both consumed, and the agreement is never tested.
                std::cmp::Ordering::Equal if eval.is_filtered() => {
                    ConcordanceState::FilteredFalseNegative
                }
                std::cmp::Ordering::Equal if concordant(truth, eval) => {
                    ConcordanceState::TruePositive
                }
                // The choice the reference's own comment calls arbitrary: truth alone.
                std::cmp::Ordering::Equal => ConcordanceState::FalseNegative,
            },
        };
        let (takes_truth, takes_eval) = match state {
            ConcordanceState::TruePositive | ConcordanceState::FilteredFalseNegative => {
                (true, true)
            }
            ConcordanceState::FalseNegative => (true, false),
            ConcordanceState::FalsePositive | ConcordanceState::FilteredTrueNegative => {
                (false, true)
            }
        };
        let taken_truth = if takes_truth {
            std::mem::replace(&mut at_truth, truth.next().transpose()?)
        } else {
            None
        };
        let taken_eval = if takes_eval {
            std::mem::replace(&mut at_eval, eval.next().transpose()?)
        } else {
            None
        };
        step(taken_truth, taken_eval, state)?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Record {
        contig: &'static str,
        start: i32,
        reference: &'static str,
        alternates: Vec<&'static str>,
        filtered: bool,
    }

    impl ConcordanceRecord for Record {
        fn contig(&self) -> &str {
            self.contig
        }
        fn start(&self) -> i32 {
            self.start
        }
        fn is_filtered(&self) -> bool {
            self.filtered
        }
    }

    fn record(
        contig: &'static str,
        start: i32,
        reference: &'static str,
        alternate: &'static str,
        filtered: bool,
    ) -> Record {
        Record {
            contig,
            start,
            reference,
            alternates: vec![alternate],
            filtered,
        }
    }

    /// The rule the golden's probe uses: the same reference allele, and truth's first alternate
    /// among eval's.
    fn concordant(truth: &Record, eval: &Record) -> bool {
        truth.reference == eval.reference && eval.alternates.contains(&truth.alternates[0])
    }

    fn dictionary() -> Vec<String> {
        vec!["chr1".to_string(), "chr2".to_string()]
    }

    #[test]
    fn a_contig_the_dictionary_lacks_is_refused_once_compared() {
        let known = [record("chr1", 200, "A", "C", false)];
        let unknown = [record("chr3", 200, "A", "C", false)];
        let walk = |truth, eval| concordance(truth, eval, &dictionary(), concordant);
        assert_eq!(walk(&known, &unknown), Err(UnknownContig));
        assert_eq!(walk(&unknown, &unknown), Err(UnknownContig));
        // With nothing on the other side there is nothing to compare.
        assert_eq!(walk(&[], &unknown).map(|steps| steps.len()), Ok(1));
    }

    #[test]
    fn one_disagreement_puts_the_two_sides_out_of_step() {
        // The golden's records at 200 and 210.
        let truth = [
            record("chr1", 200, "AT", "A", false),
            record("chr1", 210, "A", "G", false),
        ];
        let eval = [record("chr1", 200, "A", "C", false)];
        let steps = concordance(&truth, &eval, &dictionary(), concordant).unwrap();
        assert_eq!(
            steps.iter().map(|step| step.state).collect::<Vec<_>>(),
            vec![
                ConcordanceState::FalseNegative,
                ConcordanceState::FalsePositive,
                ConcordanceState::FalseNegative
            ]
        );
        // The eval record survives the first step and is spent on the second.
        assert_eq!(steps[0].eval, None);
        assert_eq!(steps[1].eval, Some(0));
    }

    #[test]
    fn a_filtered_eval_record_is_labelled_by_what_truth_has() {
        let truth = [record("chr1", 140, "A", "C", false)];
        let eval = [record("chr1", 140, "A", "C", true)];
        let both = concordance(&truth, &eval, &dictionary(), concordant).unwrap();
        assert_eq!(both[0].state, ConcordanceState::FilteredFalseNegative);
        assert_eq!((both[0].truth, both[0].eval), (Some(0), Some(0)));

        let alone = concordance(&[], &eval, &dictionary(), concordant).unwrap();
        assert_eq!(alone[0].state, ConcordanceState::FilteredTrueNegative);
    }

    #[test]
    fn dropping_filtered_records_on_both_sides_removes_two_states() {
        let truth = [record("chr1", 140, "A", "C", false)];
        let eval = [record("chr1", 140, "A", "C", true)];
        // What EvaluateInfoFieldConcordance's filters leave the iterator.
        let kept: Vec<&Record> = eval.iter().filter(|record| !record.is_filtered()).collect();
        assert!(kept.is_empty());

        let steps = concordance(&truth, &[], &dictionary(), concordant).unwrap();
        assert_eq!(steps[0].state, ConcordanceState::FalseNegative);
    }

    #[test]
    fn the_order_is_the_dictionarys() {
        let truth = [
            record("chr1", 500, "A", "C", false),
            record("chr2", 100, "A", "C", false),
        ];
        let eval = [record("chr2", 100, "A", "C", false)];
        let steps = concordance(&truth, &eval, &dictionary(), concordant).unwrap();
        assert_eq!(
            steps.iter().map(|step| step.state).collect::<Vec<_>>(),
            vec![
                ConcordanceState::FalseNegative,
                ConcordanceState::TruePositive
            ]
        );
    }

    #[test]
    fn the_abbreviations_are_what_the_tables_print() {
        assert_eq!(ConcordanceState::TruePositive.abbreviation(), "TP");
        assert_eq!(ConcordanceState::FilteredTrueNegative.abbreviation(), "FTN");
        assert_eq!(
            ConcordanceState::FilteredFalseNegative.name(),
            "FILTERED_FALSE_NEGATIVE"
        );
    }
}
