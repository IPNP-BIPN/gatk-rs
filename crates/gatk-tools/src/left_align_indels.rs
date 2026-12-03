//! Ported from `org.broadinstitute.hellbender.tools.LeftAlignIndels` (GATK 4.7.0.0;
//! `LeftAlignIndels.java` is unchanged since 4.6.2.0).
//!
//! The eighth whole tool of the record-transform archetype, and the first whose
//! `requiresReference()` is true.
//!
//! `LeftAlignIndels.apply` (`LeftAlignIndels.java:74-89`) passes two classes of read through:
//!
//! ```java
//! if ( read.isUnmapped() || read.numCigarElements() <= 1 ) {
//!     outputWriter.addRead(read);
//!     return;
//! }
//! ```
//!
//! calls `AlignmentUtils.leftAlignIndels(read.getCigar(), ref.getBases(), read.getBases(), 0)` on
//! the rest, and then
//!
//! ```java
//! read.setCigar(result.getCigar());
//! if (result.getLeadingDeletionBasesRemoved() > 0) {
//! ```
//!
//! moves the read with
//! `read.setPosition(read.getContig(), read.getStart() + result.getLeadingDeletionBasesRemoved())`.
//!
//! # The window is the read, not the contig
//!
//! A `ReadWalker` builds `new ReferenceContext(reference, new SimpleInterval(read))`, so the bases
//! `apply` receives are the read's own span with no padding, and the read start passed into
//! [`gatk_engine::alignment_utils::left_align_indels`] is 0 because the window already starts at
//! the read. An indel can therefore only be moved as far as the read itself reaches. A port that
//! queried the contig instead would left-align further than the reference does and produce a file
//! that looks healthier and is wrong.
//!
//! # A deletion moves the read; an insertion does not
//!
//! Measured: `4M1D5M` at `chr1:6` over a homopolymer comes back as `9M` at `chr1:7`. The deletion
//! walked to the front of the window, [`gatk_engine::cigar_builder::CigarBuilder`] dropped it, and
//! the tool moved the read right by the one reference base it removed. `4M2I4M` over an `AC`
//! repeat becomes `2I8M` at the same start: an insertion that walks to the front is kept, and only
//! a deletion is dropped, which is why the tool has a line for one and not the other.
//!
//! This is the second tool of this archetype that changes a read's position, after
//! [`crate::print_distant_mates`], and it does it for an unrelated reason.
//!
//! # Two classes of read never reach the call
//!
//! An unmapped read, and a read whose cigar has one element or none, are written straight out. The
//! guard is `read.isUnmapped()`, which is the adapter's three criteria rather than the flag alone,
//! and it runs before the reference is touched.
//!
//! # Reading this file without reading Rust
//!
//! - `Result<T, E>` is "a `T` or the error `E`", how this codebase models a method that throws;
//!   `?` after a call hands its error straight to the caller, Java's `throws` at one call site.
//!   [`RunResult`] nests two: the outer error is the reads source failing, the inner one is the
//!   alignment util refusing a read.
//! - `&mut BamRecord` is a writable borrowed reference: [`left_align`] changes the caller's record
//!   in place, as `read.setCigar` does to the `GATKRead`.
//! - `&dyn Fn(&BamRecord) -> bool` is a borrowed function value, the read filter, which Java would
//!   pass as a `ReadFilter` (a `Predicate<GATKRead>`).

use htsjdk_bam::record::BamRecord;

use gatk_engine::alignment_utils::{self, AlignmentError};
use gatk_engine::read;
use gatk_engine::reads::{ReadsDataSource, ReadsError};
use gatk_engine::reference::ReferenceFileSource;

use crate::sam_output::{header_for_sam_writer, Options};

/// `GATKTool.getToolName()` for this tool.
pub const TOOL_NAME: &str = "GATK LeftAlignIndels";

/// What a run produces: the output BAM and its index, or the refusal the util raised.
pub type RunResult = Result<Result<(Vec<u8>, Option<Vec<u8>>), AlignmentError>, ReadsError>;

/// `apply` for one read: the left-aligned cigar, and the position it moved to.
///
/// `reference_bases` is the window the walker handed this read, which is the read's own span.
/// Returns `false` when the read was passed through untouched, which is the first branch of the
/// reference's `apply` rather than a no-op outcome of the call.
pub fn left_align(read: &mut BamRecord, reference_bases: &[u8]) -> Result<bool, AlignmentError> {
    // We cannot deal with screwy records, and a read with one cigar element is a trivial case.
    if read::is_unmapped(read) || read.cigar.num_elements() <= 1 {
        return Ok(false);
    }

    let result =
        alignment_utils::left_align_indels(&read.cigar, reference_bases, &read.read_bases, 0)?;
    read.cigar = result.cigar;
    // `setCigar` leaves htsjdk's record stale even for the cigar it had, so every read that gets
    // here is written with its tags in the sorted order, not in the order they were read.
    read.tags.forget_raw();
    // `as i32` converts the count to the type of the position it is added to.
    if result.leading_deletion_bases_removed > 0 {
        // `setPosition(read.getContig(), read.getStart() + removed)`: the contig does not change,
        // so only the start moves.
        read.alignment_start += result.leading_deletion_bases_removed as i32;
    }
    Ok(true)
}

/// `LeftAlignIndels`: every read the traversal reaches, with its indels moved as far left as the
/// read's own window allows.
pub fn left_align_indels(
    source: &ReadsDataSource,
    reference: &mut ReferenceFileSource,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> RunResult {
    left_align_indels_with(
        source,
        reference,
        options,
        filter,
        htsjdk_bgzf::DEFAULT_COMPRESSION_LEVEL,
        htsjdk_bgzf::Deflater::Jdk,
    )
}

/// The same run with the writer's compression named, which is what a command line decides.
///
/// `--gatk-config-file` sets the level and `--use-jdk-deflater` the implementation, and neither
/// reaches the records: they reach the bytes the records are written as.
pub fn left_align_indels_with(
    source: &ReadsDataSource,
    reference: &mut ReferenceFileSource,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> RunResult {
    // Every read the traversal reaches, each with its `ReferenceContext` over its own span.
    let applied = crate::read_walker::traverse_with_reference(
        source,
        Some(reference),
        &options.intervals,
        false,
        filter,
    )?;

    let mut records = Vec::with_capacity(applied.len());
    for mut entry in applied {
        let bases = entry
            .context
            .bases(reference)
            .map_err(|error| match error {
                // The window is queried PER READ, so a reference that does not carry the read's
                // contig is refused here and not at startup, and it is a `UserException` naming the
                // contig rather than a format error. The caller turns it into the message, because
                // the dictionary that message prints is the caller's to pretty-print.
                gatk_engine::context::ContextError::Reference(
                    gatk_engine::reference::ReferenceError::UnknownContig(contig),
                ) => ReadsError::ContigNotInDictionary(contig),
                gatk_engine::context::ContextError::Reference(
                    error @ gatk_engine::reference::ReferenceError::BadBase(_),
                ) => ReadsError::Reference(error),
                other => ReadsError::Malformed(format!("{other:?}")),
            })?;
        // The first read the util refuses ends the run, as the exception does in `apply`.
        if let Err(error) = left_align(&mut entry.read, &bases) {
            return Ok(Err(error));
        }
        records.push(entry.read);
    }

    let header = header_for_sam_writer(source.header(), TOOL_NAME, options);
    Ok(Ok(crate::sam_output::write_records_with(
        &header,
        &records,
        options.create_output_bam_index,
        level,
        deflater,
    )?))
}

/// [`left_align_indels_with`] written to `path` as the reads come, holding neither the traversal
/// nor the BAM. The first refusal, the traversal's or an alignment's, leaves `path` as it was.
///
/// The records are the ones [`left_align_indels_with`] would hold and write, in the same order:
/// the traversal, the per-read window and [`left_align`] are the same calls, made one read at a
/// time instead of over the whole list. Only where the reads wait differs, so peak memory no
/// longer grows with the input.
// Eight arguments, each one a command-line setting or a source; a struct would only rename them.
#[allow(clippy::too_many_arguments)]
pub fn left_align_indels_to(
    path: &std::path::Path,
    source: &ReadsDataSource,
    reference: &mut ReferenceFileSource,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<crate::sam_output::Written, crate::sam_output::RewriteError<AlignmentError>> {
    use crate::sam_output::RewriteError;
    let source_header = source.header();
    // The lazy form of `traverse_with_reference`'s reads: the same bounds and filter, but each
    // read is read from the source only when the writer asks for it. `false` is
    // `traverseUnmappedReads` as `getTraversalParameters` leaves it without `-L unmapped`.
    let traversed = crate::read_walker::traverse_iter(source, &options.intervals, false, filter)
        .map_err(RewriteError::Traversal)?;
    // The alignment's refusal, kept aside: the writer sees only that the stream stopped, and the
    // match at the end turns the stop back into the error that caused it.
    let mut refusal = None;
    // `map` is lazy: nothing below runs until `write_bam_file` pulls the next record.
    let aligned = traversed.map(|record| {
        // A traversal error (a malformed record) passes straight through to the writer.
        let mut read = record?;
        // `traverse_with_reference`'s windowless context: the read's own span.
        let interval = crate::read_walker::read_interval(&read, source_header);
        let mut context = gatk_engine::context::ReferenceContext::new(reference, interval, 0, 0)
            .unwrap_or_else(|_| gatk_engine::context::ReferenceContext::empty());
        // The same mapping as in `left_align_indels_with`: a contig the reference lacks is the
        // `UserException` naming it, found at this read and not at startup.
        let bases = context.bases(reference).map_err(|error| match error {
            gatk_engine::context::ContextError::Reference(
                gatk_engine::reference::ReferenceError::UnknownContig(contig),
            ) => ReadsError::ContigNotInDictionary(contig),
            gatk_engine::context::ContextError::Reference(
                error @ gatk_engine::reference::ReferenceError::BadBase(_),
            ) => ReadsError::Reference(error),
            other => ReadsError::Malformed(format!("{other:?}")),
        })?;
        // The first read the util refuses ends the run, as the exception does in `apply`.
        if let Err(error) = left_align(&mut read, &bases) {
            refusal = Some(error);
            // Only stops the writer; the refusal itself is the one kept above.
            return Err(ReadsError::Malformed(String::new()));
        }
        Ok(read)
    });
    // `getHeaderForSAMWriter`: the input's header with this tool's `@PG` appended.
    let header = header_for_sam_writer(source_header, TOOL_NAME, options);
    let written = crate::sam_output::write_bam_file(
        path,
        &header,
        aligned,
        options.create_output_bam_index,
        level,
        deflater,
        md5,
    );
    // Which error stopped the stream: a refusal recorded above wins over the placeholder the
    // writer reports for it; with none, the stop was the traversal's or the reference's. An I/O
    // error is the writer's, met while every record so far was good.
    match (written, refusal) {
        (Err(_), Some(error)) => Err(RewriteError::Refusal(error)),
        (Err(error), None) => Err(RewriteError::Traversal(error)),
        (Ok(Err(error)), _) => Err(RewriteError::Io(error)),
        (Ok(Ok(written)), _) => Ok(written),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::text_parse::parse_cigar;

    // A mapped forward read on contig 0; every test hands `left_align` the reference bases of
    // the read's own span, as the walker's windowless context does.
    fn read(start: i32, cigar: &str, bases: &str) -> BamRecord {
        BamRecord {
            read_name: "r".to_string(),
            flags: 0,
            reference_index: 0,
            alignment_start: start,
            mapping_quality: 60,
            cigar: parse_cigar(cigar).unwrap(),
            read_bases: bases.as_bytes().to_vec(),
            ..BamRecord::default()
        }
    }

    #[test]
    fn a_deletion_that_walks_off_the_front_moves_the_read() {
        // The deleted A can sit at any of the five; leftmost puts it before the first aligned
        // base, where the util drops it and the read starts one base later.
        let mut record = read(6, "4M1D5M", "AAAATTTTT");
        assert!(left_align(&mut record, b"AAAAATTTTT").unwrap());
        assert_eq!(record.cigar.to_text(), "9M");
        assert_eq!(record.alignment_start, 7);
    }

    #[test]
    fn an_insertion_that_walks_off_the_front_does_not() {
        // The inserted AC moves to the front of the repeat; an insertion takes no reference
        // base, so the start stays.
        let mut record = read(21, "4M2I4M", "ACACACACAC");
        assert!(left_align(&mut record, b"ACACACAC").unwrap());
        assert_eq!(record.cigar.to_text(), "2I8M");
        assert_eq!(record.alignment_start, 21, "only a deletion moves the read");
    }

    #[test]
    fn an_indel_with_no_repeat_to_move_into_stays() {
        // The deleted A has a T to its left, so no shift keeps the read's bases matching.
        let mut record = read(17, "4M1D5M", "TTTTCACAC");
        assert!(left_align(&mut record, b"TTTTACACAC").unwrap());
        assert_eq!(record.cigar.to_text(), "4M1D5M");
        assert_eq!(record.alignment_start, 17);
    }

    #[test]
    fn a_single_element_cigar_never_reaches_the_call() {
        // `numCigarElements() <= 1`: `apply` writes the read as it came, without the util.
        let mut record = read(11, "10M", "TTTTTTTTTT");
        assert!(
            !left_align(&mut record, b"TTTTTTTTTT").unwrap(),
            "passed through"
        );
        assert_eq!(record.cigar.to_text(), "10M");
    }

    #[test]
    fn an_unmapped_read_never_reaches_the_call() {
        // The cigar would shift if aligned; the unmapped flag (0x4) alone keeps it as it is.
        let mut record = read(41, "4M1D5M", "AAAATTTTT");
        record.flags |= 0x4;
        assert!(!left_align(&mut record, b"").unwrap(), "passed through");
        assert_eq!(record.cigar.to_text(), "4M1D5M", "and keeps its cigar");
    }
}
