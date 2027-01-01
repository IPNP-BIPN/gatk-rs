//! Ported from `org.broadinstitute.hellbender.engine.ReferenceWalker` and the parts of
//! `org.broadinstitute.hellbender.engine.GATKTool` it runs on (GATK 4.6.2.0).
//!
//! Thirty lines of traversal standing on the interval machinery. What makes it worth its own module
//! is the branch it reaches that no other walker in this port does.
//!
//! # An absent `-L` is the whole reference
//!
//! `getTraversalIntervals` is `hasUserSuppliedIntervals() ? userIntervals : hasReference() ?
//! getAllIntervalsForReference(dictionary) : null`. [`crate::interval_walker`] cannot get there:
//! its `requiresIntervals()` is true, so Barclay rejects a run without `-L` before any interval is
//! parsed. `ReferenceWalker`'s is false, so all three arms are live here, and the golden measures
//! the first two.
//!
//! `-XL` with no `-L` is therefore legal as well, and goes through
//! [`gatk_engine::interval_args::parse_intervals`], whose include set is the whole reference for
//! exactly that case.
//!
//! # Every locus is one base, and the window is a method
//!
//! The interval list is cut by `IntervalLocusIterator`, which is `ShardedIntervalIterator` at shard
//! size one, so an eleven-base interval is eleven `apply` calls. Each call gets a
//! `ReferenceContext` built from the locus and from `getReferenceWindow(locus)` -- a METHOD, not an
//! argument, so a tool that wants flanking bases overrides it and still sees one locus at a time.
//! The window it returns is what decides which bases, reads and features `apply` sees.

use gatk_engine::context::{self, ContextError};
use gatk_engine::interval::SimpleInterval;
use gatk_engine::interval_args::{self, IntervalArgumentError, IntervalArguments};
use gatk_engine::reference::ReferenceFileSource;
use htsjdk_bam::header::{SamHeader, SequenceRecord};

/// One `apply` call: the window it was given, and the bases under it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Applied {
    /// `referenceContext.getWindow()`, which is the locus unless the walker widened it.
    pub window: SimpleInterval,
    /// `referenceContext.getBases()`, already upper-cased with IUPAC codes flattened to `N`.
    pub bases: Vec<u8>,
}

/// What stopped a traversal.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TraversalError {
    /// The interval arguments did not resolve.
    Intervals(IntervalArgumentError),
}

/// `getReferenceDictionary()` for a tool whose only data source is the reference.
///
/// A `SamHeader` because that is what the interval parser reads a dictionary out of; nothing else
/// on it is set, and nothing else is looked at.
pub fn dictionary(reference: &ReferenceFileSource) -> SamHeader {
    let mut header = SamHeader::new();
    for (name, length) in reference.sequences() {
        header
            .sequences
            .push(SequenceRecord::new(name, *length as i32));
    }
    header
}

/// `GATKTool.getTraversalIntervals`.
///
/// With no interval argument at all this is `getAllIntervalsForReference`, one interval per contig
/// covering all of it, in dictionary order. With any argument -- including `-XL` alone -- it is the
/// parser's answer.
pub fn traversal_intervals(
    arguments: &IntervalArguments,
    header: &SamHeader,
) -> Result<Vec<SimpleInterval>, TraversalError> {
    if !arguments.specified() {
        return Ok(header
            .sequences
            .iter()
            .map(|sequence| {
                SimpleInterval::new(&sequence.name, 1, sequence.length)
                    .expect("a contig length is at least one")
            })
            .collect());
    }
    let parameters =
        interval_args::parse_intervals(arguments, header).map_err(TraversalError::Intervals)?;
    Ok(parameters.intervals)
}

/// `ReferenceWalker.traverse`: one `apply` per base, in interval order.
///
/// `window` is `getReferenceWindow`, whose default is the locus itself. It is passed in rather than
/// overridden because the reference makes it a method on the walker and the tools that widen it are
/// the exception: `CountBasesInReference` takes the default.
pub fn traverse(
    reference: &mut ReferenceFileSource,
    arguments: &IntervalArguments,
    window: impl Fn(&SimpleInterval) -> SimpleInterval,
) -> Result<Vec<Applied>, TraversalError> {
    let header = dictionary(reference);
    let intervals = traversal_intervals(arguments, &header)?;
    traverse_intervals(reference, &intervals, window)
}

/// The same traversal over intervals somebody else resolved.
///
/// It exists because the dictionary the intervals resolve against is NOT always the reference's:
/// `getBestAvailableSequenceDictionary` prefers a `--sequence-dictionary` over it, so a run with
/// both resolves `-L` against the master and then queries the FASTA, which is how the reference
/// answers `Given reference file does not have data at the requested contig` rather than refusing
/// the interval. A traversal that resolved its own intervals could not reach that.
pub fn traverse_intervals(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    window: impl Fn(&SimpleInterval) -> SimpleInterval,
) -> Result<Vec<Applied>, TraversalError> {
    let mut applied = Vec::new();
    for interval in intervals {
        contig_length(reference, interval);
        for position in interval.start..=interval.end {
            let locus = SimpleInterval::new(&interval.contig, position, position)
                .expect("a base of a valid interval is a valid interval");
            let window = window(&locus);
            let bases = reference.query(&window.contig, window.start, window.end);
            applied.push(Applied { window, bases });
        }
    }
    Ok(applied)
}

/// The same traversal at the default window, a run of loci at a time: `each` is given the contig,
/// the first position and `getBase()` from there on.
pub fn for_each_run<E>(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    each: impl FnMut(&str, i32, &[u8]) -> Result<(), E>,
) -> Result<(), E> {
    for_each_run_of(RUN, reference, intervals, each)
}

/// The length each locus' `ReferenceContext` is trimmed to, which throws for an absent contig.
fn contig_length(reference: &ReferenceFileSource, interval: &SimpleInterval) -> i32 {
    context::contig_length(reference, &interval.contig)
        .unwrap_or_else(|error: ContextError| error.thrown().throw()) as i32
}

/// The most bases read in one query.
const RUN: i32 = 1 << 16;

fn for_each_run_of<E>(
    longest: i32,
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    mut each: impl FnMut(&str, i32, &[u8]) -> Result<(), E>,
) -> Result<(), E> {
    for interval in intervals {
        let mut start = interval.start;
        let length = contig_length(reference, interval);
        while start <= interval.end {
            let end = interval.end.min(start.saturating_add(longest - 1));
            // The loci before one past the contig's end are walked.
            let end = end.min(length).max(start);
            let bases = reference.query(&interval.contig, start, end);
            each(&interval.contig, start, &bases)?;
            start += bases.len() as i32;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::main_entry::Thrown;

    /// Runs of any length hold the bases one query a locus answers, up to a locus past the
    /// contig's end, which is refused.
    #[test]
    fn runs_are_one_query_a_locus() {
        let dir = std::env::temp_dir().join(format!("walker-runs-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fasta");
        let one: String = (0..97)
            .map(|i| b"ACGTacgtNRYKMSWBDHV"[i * 7 % 19] as char)
            .collect();
        let two = "TTTTGGGGCCCCAAAAT";
        std::fs::write(&fasta, format!(">c1\n{one}\n>c2\n{two}\n")).unwrap();
        let fai = format!("c1\t97\t4\t97\t98\nc2\t17\t{}\t17\t18\n", 4 + 98 + 4);
        std::fs::write(dir.join("ref.fasta.fai"), fai).unwrap();
        let mut reference = ReferenceFileSource::open(&fasta).unwrap();
        for last in [17, 20] {
            let intervals = [
                SimpleInterval::new("c1", 1, 97).unwrap(),
                SimpleInterval::new("c2", 3, last).unwrap(),
            ];
            let refused = Thrown::catch(|| {
                Ok(traverse_intervals(&mut reference, &intervals, |locus| {
                    locus.clone()
                }))
            });
            let loci = [
                SimpleInterval::new("c1", 1, 97).unwrap(),
                SimpleInterval::new("c2", 3, 17).unwrap(),
            ];
            let loci = traverse_intervals(&mut reference, &loci, |locus| locus.clone()).unwrap();
            let expected: Vec<(String, i32, u8)> = loci
                .into_iter()
                .map(|locus| (locus.window.contig, locus.window.start, locus.bases[0]))
                .collect();
            for longest in [1, 3, 7, 16, 1000] {
                let mut got = Vec::new();
                let answer = Thrown::catch(|| {
                    for_each_run_of(
                        longest,
                        &mut reference,
                        &intervals,
                        |contig, start, bases| {
                            let at = (start..).zip(bases);
                            got.extend(at.map(|(at, base)| (contig.to_string(), at, *base)));
                            Ok(())
                        },
                    )
                });
                assert_eq!(got, expected, "{longest}");
                assert_eq!(answer.is_err(), last > 17);
                assert_eq!(answer.err(), refused.as_ref().err().cloned(), "{longest}");
            }
        }
        let absent = [SimpleInterval::new("c3", 1, 2).unwrap()];
        let whole = Thrown::catch(|| {
            Ok(traverse_intervals(&mut reference, &absent, |locus| {
                locus.clone()
            }))
        });
        let run = Thrown::catch(|| for_each_run(&mut reference, &absent, |_, _, _| Ok(())));
        let refused = run.unwrap_err();
        assert_eq!(whole.err(), Some(refused.clone()));
        assert_eq!(
            refused.message.unwrap(),
            "Given reference file does not have data at the requested contig(c3)!"
        );
    }
}
