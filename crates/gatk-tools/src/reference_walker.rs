//! Ported from `org.broadinstitute.hellbender.engine.ReferenceWalker` and the parts of
//! `org.broadinstitute.hellbender.engine.GATKTool` it runs on (GATK 4.6.2.0).
//!
//! Thirty lines of traversal standing on the interval machinery. What makes it worth its own module
//! is the branch it reaches that no other walker in this port does.
//!
//! # An absent `-L` is the whole reference
//!
//! `getTraversalIntervals` is
//!
//! ```java
//! return hasUserSuppliedIntervals() ? userIntervals : hasReference() ?
//!     IntervalUtils.getAllIntervalsForReference(getReferenceDictionary()) : null;
//! ```
//!
//! (one line in `GATKTool.java`, wrapped here). [`crate::interval_walker`] cannot get there:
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
//!
//! ```java
//! for(final SimpleInterval locus : getIntervalIterator()){
//!     final SimpleInterval referenceWindow = getReferenceWindow(locus);
//!     final ReferenceContext referenceContext =
//!         new ReferenceContext(reference, locus, referenceWindow);
//! ```
//!
//! (`ReferenceWalker.traverse`; the last statement is one line there, wrapped here.)
//!
//! # Reading this file without reading Rust
//!
//! - `Result<T, E>` is "a value or an error", how a Java exception is modelled here, and `?` after
//!   a call hands that call's error straight back to this function's caller;
//! - `.map_err(TraversalError::Reference)` wraps the callee's error type in this module's, so the
//!   caller sees one error type; an enum variant that carries a value can be used as a function;
//! - `impl Fn(&SimpleInterval) -> SimpleInterval` is a function argument (a lambda), Java's
//!   `Function<SimpleInterval, SimpleInterval>`;
//! - `&mut ReferenceFileSource` is a writable borrow: the reader's cursor state changes as it is
//!   queried, and the caller keeps ownership.

use gatk_engine::interval::SimpleInterval;
use gatk_engine::interval_args::{self, IntervalArgumentError, IntervalArguments};
use gatk_engine::reference::{ReferenceError, ReferenceFileSource};
use htsjdk_bam::header::{SamHeader, SequenceRecord};

/// One `apply` call: the window it was given, and the bases under it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Applied {
    /// `referenceContext.getWindow()`, which is the locus unless the walker widened it.
    pub window: SimpleInterval,
    /// `referenceContext.getBases()`, already upper-cased with IUPAC codes flattened to `N`.
    pub bases: Vec<u8>,
}

/// What stopped a traversal: the two kinds of exception the Java can throw on the way.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TraversalError {
    /// The interval arguments did not resolve.
    Intervals(IntervalArgumentError),
    /// The reference could not answer.
    Reference(ReferenceError),
}

/// `getReferenceDictionary()` for a tool whose only data source is the reference.
///
/// A `SamHeader` because that is what the interval parser reads a dictionary out of; nothing else
/// on it is set, and nothing else is looked at.
pub fn dictionary(reference: &ReferenceFileSource) -> SamHeader {
    let mut header = SamHeader::new();
    for (name, length) in reference.sequences() {
        // `as i32` narrows the index's `usize` length to Java's `int`, the type a dictionary
        // record holds; it truncates rather than fails on a length past `i32::MAX`.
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
    for_each_applied(
        reference,
        intervals,
        window,
        |error| error,
        |call| {
            applied.push(call);
            Ok(())
        },
    )?;
    Ok(applied)
}

/// The same traversal, one `apply` at a time: a walker over a whole chromosome holds one locus,
/// not one `Applied` per base (64 M of them on chr20). `lift` turns a reference failure into the
/// caller's error, so `each` can fail with its own.
pub fn for_each_applied<E>(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    window: impl Fn(&SimpleInterval) -> SimpleInterval,
    lift: impl Fn(TraversalError) -> E,
    each: impl FnMut(Applied) -> Result<(), E>,
) -> Result<(), E> {
    for_each_applied_in(reference, intervals, window, lift, each, CHUNK)
}

fn for_each_applied_in<E>(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    window: impl Fn(&SimpleInterval) -> SimpleInterval,
    lift: impl Fn(TraversalError) -> E,
    mut each: impl FnMut(Applied) -> Result<(), E>,
    chunk_size: i32,
) -> Result<(), E> {
    // `interval_loci`, one locus at a time: that function builds every single-base interval first.
    let mut chunk = Chunk::default();
    for interval in intervals {
        for position in interval.start..=interval.end {
            let locus = SimpleInterval::new(&interval.contig, position, position)
                .expect("a base of a valid interval is a valid interval");
            if !chunk.covers(&interval.contig, position, position) {
                chunk.fill(reference, interval, position, chunk_size);
            }
            let reference_window = window(&locus);
            let bases = match chunk.slice(&reference_window) {
                Some(bases) => bases.to_vec(),
                None => reference
                    .query(
                        &reference_window.contig,
                        reference_window.start,
                        reference_window.end,
                    )
                    .map_err(|error| lift(TraversalError::Reference(error)))?,
            };
            each(Applied {
                window: reference_window,
                bases,
            })?;
        }
    }
    Ok(())
}

/// Up to [`CHUNK`] bases of the interval being walked, read in one query. A query upper-cases and
/// flattens each base on its own, so a window inside the chunk is the slice of it; any other
/// window, or a chunk the reference refused, is queried on its own and refused there.
#[derive(Default)]
struct Chunk {
    contig: String,
    start: i32,
    bases: Vec<u8>,
}

const CHUNK: i32 = 1 << 16;

impl Chunk {
    fn covers(&self, contig: &str, start: i32, end: i32) -> bool {
        !self.bases.is_empty()
            && self.contig == contig
            && start >= self.start
            && end < self.start + self.bases.len() as i32
    }

    fn fill(
        &mut self,
        reference: &mut ReferenceFileSource,
        interval: &SimpleInterval,
        from: i32,
        size: i32,
    ) {
        let to = interval.end.min(from.saturating_add(size - 1));
        self.contig.clone_from(&interval.contig);
        self.start = from;
        self.bases = reference
            .query(&interval.contig, from, to)
            .unwrap_or_default();
    }

    fn slice(&self, window: &SimpleInterval) -> Option<&[u8]> {
        self.covers(&window.contig, window.start, window.end)
            .then(|| {
                &self.bases
                    [(window.start - self.start) as usize..=(window.end - self.start) as usize]
            })
    }
}

#[cfg(test)]
mod chunk_tests {
    use super::*;

    /// A walk through chunks of any size answers what one query per window answered, windows that
    /// cross a chunk's edge or the contig's end (refused) included.
    #[test]
    fn chunked_walk_is_one_query_per_window() {
        let dir = std::env::temp_dir().join(format!("walker-chunks-{}", std::process::id()));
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
        let intervals = [
            SimpleInterval::new("c1", 1, 97).unwrap(),
            SimpleInterval::new("c2", 3, 17).unwrap(),
        ];
        let windows: [fn(&SimpleInterval) -> SimpleInterval; 3] = [
            |locus| locus.clone(),
            |locus| {
                SimpleInterval::new(&locus.contig, (locus.start - 2).max(1), locus.end + 2).unwrap()
            },
            |locus| SimpleInterval::new(&locus.contig, locus.start, locus.end + 5).unwrap(),
        ];
        for window in windows {
            let mut expected = Vec::new();
            let mut wanted_error = None;
            'walk: for interval in &intervals {
                for position in interval.start..=interval.end {
                    let w =
                        window(&SimpleInterval::new(&interval.contig, position, position).unwrap());
                    match reference.query(&w.contig, w.start, w.end) {
                        Ok(bases) => expected.push((w, bases)),
                        Err(error) => {
                            wanted_error = Some(format!("{:?}", TraversalError::Reference(error)));
                            break 'walk;
                        }
                    }
                }
            }
            for size in [1, 3, 7, 16, 1000] {
                let mut got = Vec::new();
                let answer = for_each_applied_in(
                    &mut reference,
                    &intervals,
                    window,
                    |error| format!("{error:?}"),
                    |call| {
                        got.push((call.window, call.bases));
                        Ok(())
                    },
                    size,
                );
                assert_eq!(got, expected, "chunk {size}");
                assert_eq!(answer.err(), wanted_error, "chunk {size}");
            }
        }
    }
}
