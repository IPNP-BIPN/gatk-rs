//! Ported from `org.broadinstitute.hellbender.tools.walkers.fasta.FastaReferenceMaker`
//! (GATK 4.6.2.0).
//!
//! A `ReferenceWalker` whose `apply` appends one base, and whose output is a FASTA written through
//! [`htsjdk_bam::fasta_writer`] with its index and dictionary beside it.
//!
//! # The output sequences are numbered, and the contig is a description
//!
//! `appendSequence(String.valueOf(contigCount), description, basesPerLine, bases)`: the NAME is a
//! counter starting at one and the contig and coordinates are the description, so a FASTA made from
//! `chr1:1-12` holds a sequence called `1` whose header reads `>1 chr1:1-12`. Anything downstream
//! that expected the contig's name gets an integer.
//!
//! # A gap starts a new sequence, and so does a contig boundary
//!
//! `advancePosition` compares each locus with the last through
//! `lastPosition.withinDistanceOf(interval, 1)`, which is false when the contig differs as well as
//! when the positions are more than one apart. So two abutting intervals are one output sequence,
//! two a base apart are two, and a run with no `-L` over a two-contig reference writes two.
//!
//! # The description is the span written, not the interval asked for
//!
//! `currentSequenceStartPosition` is the first locus of the sequence and the end is the last locus
//! seen, so the header describes what was written. With intervals that is the same thing; with a
//! gap in the middle it is not.

use std::io::Write;

use gatk_engine::interval::SimpleInterval;
use gatk_engine::interval_args::IntervalArguments;
use gatk_engine::reference::{ReferenceError, ReferenceFileSource};
use htsjdk_bam::fasta_writer::{
    FastaOutputs, FastaReferenceWriter, FastaWriterError, DEFAULT_BASES_PER_LINE,
};

use crate::fasta_writer::FastaWriter;
use crate::reference_walker::{self, TraversalError};

/// What stopped the tool.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MakerError {
    /// The traversal did not start, or the reference refused a window.
    Traversal(TraversalError),
    /// The writer refused, which is where a line width of zero lands.
    Writer(FastaWriterError),
    /// The FASTA could not be written.
    Output(String),
}

/// `doWork`: the FASTA, the `.fai` and the `.dict`.
///
/// `bases_per_line` is `--line-width`, whose default is the writer's own.
pub fn run(
    reference: &mut ReferenceFileSource,
    arguments: &IntervalArguments,
    bases_per_line: usize,
) -> Result<FastaOutputs, MakerError> {
    let intervals =
        reference_walker::traversal_intervals(arguments, &reference_walker::dictionary(reference))
            .map_err(MakerError::Traversal)?;
    let mut fasta = Vec::new();
    let outputs = run_over(reference, &intervals, bases_per_line, &mut fasta)?;
    Ok(FastaOutputs { fasta, ..outputs })
}

/// What the writer leaves behind when the traversal refuses.
///
/// The writer is built in `onTraversalStart` and closed in `closeTool`, so a run that dies in the
/// middle of the traversal still writes its three files: the FASTA and the `.fai` are empty, and
/// the dictionary holds nothing but its `@HD` line. This is that state, produced by the same
/// writer rather than spelled out, so it cannot drift from what a real close would emit.
pub fn empty_outputs(bases_per_line: usize) -> Result<FastaOutputs, MakerError> {
    let writer = FastaReferenceWriter::new(bases_per_line, true).map_err(MakerError::Writer)?;
    // `close_streams` and not `close`: an empty reference is refused by `close()`, and what is
    // wanted here is the three files the reference's `finally` clause leaves behind, not that
    // refusal. The tool has already refused for its own reason by the time this is called.
    writer.close_streams().map_err(MakerError::Writer)
}

/// The same run over intervals somebody else resolved, the FASTA going to `out`.
///
/// It exists for the reason [`reference_walker::traverse_intervals`] does: a command line resolves
/// its intervals against the BEST available dictionary, which a `--sequence-dictionary` outranks
/// the reference in, and the traversal then queries the FASTA with them.
pub fn run_over(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    bases_per_line: usize,
    out: impl Write,
) -> Result<FastaOutputs, MakerError> {
    let mut writer = FastaWriter::new(out, bases_per_line)?;
    for (index, sequence) in sequences(intervals).enumerate() {
        writer.start(&(index + 1).to_string(), &description(sequence))?;
        reference_walker::for_each_run(reference, sequence, unread, |_, _, bases| {
            writer.append(bases)
        })?;
    }
    writer.close()
}

/// `advancePosition`: the intervals of each output sequence. A locus that is not within one of the
/// last opens the next, which only an interval's first can be.
pub(crate) fn sequences(intervals: &[SimpleInterval]) -> impl Iterator<Item = &[SimpleInterval]> {
    intervals
        .chunk_by(|left, right| left.contig == right.contig && left.end.abs_diff(right.start) <= 1)
}

/// `finalizeSequence`'s description, of a sequence over `intervals`.
pub(crate) fn description(intervals: &[SimpleInterval]) -> String {
    let (first, last) = (&intervals[0], &intervals[intervals.len() - 1]);
    format!("{}:{}-{}", last.contig, first.start, last.end)
}

pub(crate) fn unread(error: ReferenceError) -> MakerError {
    MakerError::Traversal(TraversalError::Reference(error))
}

/// `FastaReferenceMaker.basesPerLine`'s default, which is the writer's.
pub const DEFAULT_LINE_WIDTH: usize = DEFAULT_BASES_PER_LINE;
