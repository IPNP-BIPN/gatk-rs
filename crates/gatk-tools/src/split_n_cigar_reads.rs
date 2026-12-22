//! `SplitNCigarReads`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.rnaseq.SplitNCigarReads` (GATK 4.6.2.0), with the
//! two transformers it installs: `NDNCigarReadTransformer` and `MappingQualityReadTransformer`.
//!
//! The tool [`gatk_engine::overhang_fixing_manager`] was built for. Every `N` in a read's cigar is a
//! splice, and a read spanning k of them becomes k+1 reads: each keeps **all** the bases and soft
//! clips everything outside its own section, so `3M2N5M` comes out as `3M5S` at the read's start and
//! `3S5M` five bases later, both carrying the same bases and qualities.
//!
//! # Two passes over the same reads
//!
//! It is a `MultiplePassReadWalker`. The first pass splits and clips but writes nothing: it records
//! which reads the overhang clipper moved. The second pass splits again, this time with the manager
//! writing, so a read whose **mate** was moved has its mate position and `MC` tag repaired from what
//! the first pass learned.
//!
//! # Three edges of the split that are not obvious
//!
//! ```java
//! while (read.getCigarElement(cigarFirstIndex).getOperator().equals(CigarOperator.D)) cigarFirstIndex++;
//! while (read.getCigarElement(cigarSecondIndex-1).getOperator().equals(CigarOperator.D)) cigarSecondIndex--;
//! if (cigarFirstIndex > cigarSecondIndex) throw new IllegalArgumentException(...);
//! ```
//!
//!  * a section that would begin or end on a **deletion** is trimmed back first, so `3M1D2N5M` and
//!    `3M2N1D5M` both come out the same shape as `3M2N5M`;
//!  * a cigar that **ends** in `N` emits one piece and loses the `N`: `8M2N` becomes `8M`;
//!  * a cigar that **begins** with `N` is passed through untouched, `2N8M` and all, because the
//!    leading `N` produces no section and the tool returns the read it was handed.
//!
//! `N-D-N` is where the throw lands: the middle section is empty, and the message names the cigar.
//! `--refactor-cigar-string` merges the motif into one `N` before the read reaches the filters, and
//! it merges **one motif per two elements skipped**, so `3M2N1D2N1D2N2M` comes out `3M5N1D2N2M`
//! rather than fully merged.
//!
//! # The mapping quality transform is on by default
//!
//! 255 becomes 60, and only 255: it exists so that STAR's "uniquely mapped" reads are not dropped by
//! `HaplotypeCaller`'s mapping quality filter. `--skip-mapping-quality-transform` leaves it alone.
//! The transform runs **after** the read filters, and this tool's only filter is `ALLOW_ALL_READS`,
//! so a read whose cigar disagrees with its bases is split and written like any other.

use std::ops::Range;

use gatk_engine::cigar_utils;
use gatk_engine::clipping;
use gatk_engine::overhang_fixing_manager::{
    OverhangArguments, OverhangError, OverhangFixingManager, ReferenceQuery,
};
use gatk_engine::read;
use gatk_engine::reads::{ReadsDataSource, ReadsError};
use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

use crate::external_sort::SortedRead;
use crate::sam_output::{header_for_sam_writer, sorter_as_written, Options};

/// `GATKTool.getToolName()` for this tool.
pub const TOOL_NAME: &str = "GATK SplitNCigarReads";

/// `MATE_CIGAR_TAG`.
pub const MATE_CIGAR_TAG: &[u8; 2] = b"MC";

/// The mapping quality the transform rewrites, and what it rewrites it to.
pub const FROM_QUALITY: u8 = 255;
pub const TO_QUALITY: u8 = 60;

/// This tool's own arguments, whose defaults are the reference's.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SplitArguments {
    /// `--refactor-cigar-string`.
    pub refactor_ndn_cigar_reads: bool,
    /// `--skip-mapping-quality-transform`.
    pub skip_mq_transform: bool,
    /// `--process-secondary-alignments`, which the manager also reads.
    pub process_secondary_alignments: bool,
    /// The manager's own arguments: the queue size, the overhang tolerances and whether to fix.
    pub overhang: OverhangArguments,
}

/// What this tool refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SplitError {
    /// `splitReadBasedOnCigar`: a section with nothing in it, which `N-D-N` produces.
    CannotSplit(String),
    /// Anything the manager or the clipper refused.
    Overhang(OverhangError),
    /// A clip the clipper refused.
    Clip(clipping::ClipError),
}

impl SplitError {
    /// The message the reference carries.
    pub fn message(&self) -> String {
        match self {
            SplitError::CannotSplit(cigar) => format!(
                "Cannot split this read (might be an empty section between Ns, for example 1N1D1N): {cigar}"
            ),
            SplitError::Overhang(error) => error.message(),
            SplitError::Clip(error) => error.message(),
        }
    }
}

/// `NDNCigarReadTransformer.refactorNDNtoN`.
///
/// One `N-D-N` becomes one `N` of the three lengths added. The loop then skips **two** elements, so
/// a run of motifs sharing an element is only partly merged: `3M2N1D2N1D2N2M` comes out
/// `3M5N1D2N2M`, where a second pass would have merged the rest.
pub fn refactor_ndn_to_n(cigar: &Cigar) -> Cigar {
    let elements = &cigar.elements;
    let mut refactored: Vec<CigarElement> = Vec::with_capacity(elements.len());
    let mut i = 0;
    while i < elements.len() {
        let element = elements[i];
        // `thereAreAtLeast2MoreElements`: `index < cigarLength - 2`, so a trailing N is left alone.
        if element.op == Op::N && i + 2 < elements.len() {
            let next = elements[i + 1];
            let next_next = elements[i + 2];
            if next.op == Op::D && next_next.op == Op::N {
                refactored.push(CigarElement {
                    length: element.length + next.length + next_next.length,
                    op: Op::N,
                });
                i += 3;
                continue;
            }
        }
        refactored.push(element);
        i += 1;
    }
    Cigar::new(refactored)
}

/// `MappingQualityReadTransformer(255, 60)`.
pub fn transform_mapping_quality(record: &mut BamRecord, from: u8, to: u8) {
    if record.mapping_quality == from {
        record.mapping_quality = to;
    }
}

/// The pieces one read is split into, and the splices it declares along the way.
pub type SplitFamily = (Vec<BamRecord>, Vec<(i32, i32)>);

/// `splitNCigarRead(read, manager, emitReads, header, secondaryAlignments)`.
///
/// With `emit` set the family is handed to the manager and the read itself is returned; without it
/// the manager is never touched and the **first** piece is returned, which is how the tool predicts
/// what a mate's cigar will become.
pub fn split_n_cigar_read(
    record: BamRecord,
    header: &SamHeader,
    secondary_alignments: bool,
) -> Result<SplitFamily, SplitError> {
    // A secondary alignment is passed to the manager whole, and its mate information is still
    // repaired: the split is what it is spared, not the traversal.
    let spared = !secondary_alignments && read::is_secondary_alignment(&record);
    if spared || record.cigar.elements.iter().all(|e| e.op != Op::N) {
        return Ok((vec![record], Vec::new()));
    }
    if is_plain(&record.cigar)
        && record.read_bases.len() == record.cigar.read_length() as usize
        && !read::is_unmapped(&record)
    {
        return Ok(split_plain(record));
    }
    split_by_clipping(record, header)
}

/// [`split_n_cigar_read`] of any other read.
fn split_by_clipping(record: BamRecord, header: &SamHeader) -> Result<SplitFamily, SplitError> {
    let mut split_reads: Vec<BamRecord> = Vec::with_capacity(2);
    let mut section_has_match = false;
    let mut first_cigar_index = 0usize;
    let mut splices: Vec<(i32, i32)> = Vec::new();

    for (i, element) in record.cigar.elements.iter().enumerate() {
        let op = element.op;
        if matches!(op, Op::M | Op::Eq | Op::X | Op::I | Op::D) {
            section_has_match = true;
        }
        if op == Op::N {
            if section_has_match {
                let (piece, splice) =
                    split_read_based_on_cigar(record.clone(), first_cigar_index, i, header, true)?;
                if let Some(splice) = splice {
                    splices.push(splice);
                }
                split_reads.push(piece);
            }
            first_cigar_index = i + 1;
            section_has_match = false;
        }
    }

    // No N at all, or nothing before the first one: the read is handed over as it arrived.
    if split_reads.is_empty() {
        return Ok((vec![record], splices));
    }
    // The last section, which a cigar ending in N does not have.
    let elements = record.cigar.elements.len();
    if first_cigar_index < elements && section_has_match {
        let (piece, _) =
            split_read_based_on_cigar(record, first_cigar_index, elements, header, false)?;
        split_reads.push(piece);
    }

    Ok((split_reads, splices))
}

/// Whether each indel and each `N` of a cigar stands between two `M`, with soft clips at most at its
/// two ends. The clipper then answers each section as it stands, with the rest of the read as soft
/// clips around it, so that no clipping is needed to know it.
fn is_plain(cigar: &Cigar) -> bool {
    let mut aligned = &cigar.elements[..];
    if let [first, rest @ ..] = aligned {
        aligned = if first.op == Op::S { rest } else { aligned };
    }
    if let [rest @ .., last] = aligned {
        aligned = if last.op == Op::S { rest } else { aligned };
    }
    // A read of one or two bases is never clipped.
    cigar.read_length() > 2
        && cigar.elements.iter().all(|element| element.length > 0)
        && aligned.len() % 2 == 1
        && aligned.iter().enumerate().all(|(i, element)| match i % 2 {
            0 => element.op == Op::M,
            _ => matches!(element.op, Op::I | Op::D | Op::N),
        })
}

/// The elements `section` of a cigar, with the bases on both sides soft clipped.
fn clipped_to(cigar: &Cigar, section: Range<usize>) -> Cigar {
    let elements = &cigar.elements;
    let clip = |rest: &[CigarElement]| {
        let bases = rest
            .iter()
            .filter(|element| element.op.consumes_read_bases());
        let length: u32 = bases.map(|element| element.length).sum();
        (length > 0).then_some(CigarElement { length, op: Op::S })
    };
    let mut clipped = Vec::with_capacity(section.len() + 2);
    clipped.extend(clip(&elements[..section.start]));
    let after = clip(&elements[section.end..]);
    clipped.extend_from_slice(&elements[section]);
    clipped.extend(after);
    Cigar::new(clipped)
}

/// [`split_n_cigar_read`] of a read whose cigar [`is_plain`].
fn split_plain(mut record: BamRecord) -> SplitFamily {
    let cigar = std::mem::take(&mut record.cigar);
    let mut sections = cigar
        .elements
        .split(|element| element.op == Op::N)
        .peekable();
    let mut pieces = Vec::with_capacity(2);
    let mut splices = Vec::with_capacity(1);
    let (mut from, mut start) = (0, record.alignment_start);
    while let Some(section) = sections.next() {
        let to = from + section.len();
        let mut piece = match sections.peek() {
            Some(_) => record.clone(),
            None => std::mem::take(&mut record),
        };
        piece.cigar = clipped_to(&cigar, from..to);
        piece.alignment_start = start;
        pieces.push(piece);
        start += section
            .iter()
            .filter(|element| element.op.consumes_reference_bases())
            .map(|element| element.length as i32)
            .sum::<i32>();
        if let Some(skipped) = cigar.elements.get(to) {
            splices.push((start, start + skipped.length as i32 - 1));
            start += skipped.length as i32;
        }
        from = to + 1;
    }
    (pieces, splices)
}

/// `splitReadBasedOnCigar`: one section of the read, with everything else soft clipped.
///
/// Returns the piece and, when asked for, the splice it sits beside: the `N` element at
/// `cigar_end_index`, whose **untrimmed** end is used on purpose, so deletions at the end of the
/// section do not move the splice.
pub fn split_read_based_on_cigar(
    record: BamRecord,
    cigar_start_index: usize,
    cigar_end_index: usize,
    header: &SamHeader,
    want_splice: bool,
) -> Result<(BamRecord, Option<(i32, i32)>), SplitError> {
    let elements = &record.cigar.elements;
    let mut first = cigar_start_index;
    let mut second = cigar_end_index;

    // A section that begins or ends on a deletion is trimmed back before anything is measured.
    while first < elements.len() && elements[first].op == Op::D {
        first += 1;
    }
    while second > 0 && elements[second - 1].op == Op::D {
        second -= 1;
    }
    if first > second {
        return Err(SplitError::CannotSplit(record.cigar.to_text()));
    }

    let start_ref_index = gatk_engine::read_utils::unclipped_start(&record)
        + cigar_utils::count_ref_bases_and_clips(&elements[0..first]);
    let stop_ref_index =
        start_ref_index + cigar_utils::count_ref_bases_and_clips(&elements[first..second]) - 1;

    let splice = if want_splice && cigar_end_index < elements.len() {
        let splice_start = start_ref_index
            + cigar_utils::count_ref_bases_and_clips(&elements[first..cigar_end_index]);
        let splice_end = splice_start + elements[cigar_end_index].length as i32 - 1;
        Some((splice_start, splice_end))
    } else {
        None
    };

    let piece = clipping::soft_clip_to_region_including_clipped_bases(
        record,
        Some(header),
        start_ref_index,
        stop_ref_index,
    )
    .map_err(SplitError::Clip)?;
    Ok((piece, splice))
}

/// `SplitNCigarReads`: the whole tool, both passes, its BAM in memory.
///
/// `reference` answers the manager's one query per splice.
pub fn split_n_cigar_reads(
    source: &ReadsDataSource,
    arguments: &SplitArguments,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    reference: ReferenceQuery<'_>,
) -> Result<(Vec<u8>, Option<Vec<u8>>), SplitToolError> {
    split_n_cigar_reads_with(
        source,
        arguments,
        options,
        filter,
        reference,
        &std::env::temp_dir(),
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
        htsjdk_bgzf::Deflater::Jdk,
    )
}

/// The same run with the writer's compression named, which is what a command line decides, and the
/// directory the sorted runs spill to.
#[allow(clippy::too_many_arguments)]
pub fn split_n_cigar_reads_with(
    source: &ReadsDataSource,
    arguments: &SplitArguments,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    reference: ReferenceQuery<'_>,
    directory: &std::path::Path,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(Vec<u8>, Option<Vec<u8>>), SplitToolError> {
    let pieces = split_and_sort(source, arguments, options, filter, reference, directory)?;
    crate::sam_output::write_stream(
        Vec::new(),
        &out_header(source, options),
        pieces,
        options.create_output_bam_index,
        level,
        deflater,
    )
    .map_err(SplitToolError::Reads)
}

/// The same run, its BAM written to `path` as the pieces come out of the sort.
#[allow(clippy::too_many_arguments)]
pub fn split_n_cigar_reads_to(
    path: &std::path::Path,
    source: &ReadsDataSource,
    arguments: &SplitArguments,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    reference: ReferenceQuery<'_>,
    directory: &std::path::Path,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<std::io::Result<crate::sam_output::Written>, SplitToolError> {
    let pieces = split_and_sort(source, arguments, options, filter, reference, directory)?;
    crate::sam_output::write_bam_file(
        path,
        &out_header(source, options),
        pieces,
        options.create_output_bam_index,
        level,
        deflater,
        md5,
    )
    .map_err(SplitToolError::Reads)
}

/// TWO `@PG` records, not one. `onTraversalStart` keeps `getHeaderForSAMWriter()` in a field and
/// then calls `createSAMWriter`, which asks for the header again; each call appends a program
/// record and makes its ID unique, so the output header carries `GATK SplitNCigarReads` and
/// `GATK SplitNCigarReads.1` with the same command line. No other tool ported so far does this,
/// and it is worth two lines here rather than a note somewhere else: it is 1266 bytes of the
/// output file.
fn out_header(source: &ReadsDataSource, options: &Options) -> SamHeader {
    let once = header_for_sam_writer(source.header(), TOOL_NAME, options);
    header_for_sam_writer(&once, TOOL_NAME, options)
}

/// Both passes over the reads, and what the manager handed to the writer, in the writer's order.
///
/// That is **not** the order it was handed over in: `createSAMWriter(OUTPUT, false)` tells the
/// writer the reads are NOT sorted, so htsjdk's sorting collection puts them in the header's order
/// before they reach the file. The manager hands over whole families at once, so without this the
/// second piece of a family comes out beside the first instead of where its own coordinate puts it.
fn split_and_sort(
    source: &ReadsDataSource,
    arguments: &SplitArguments,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    reference: ReferenceQuery<'_>,
    directory: &std::path::Path,
) -> Result<impl Iterator<Item = Result<BamRecord, ReadsError>>, SplitToolError> {
    let header = source.header();
    let overhang = OverhangArguments {
        process_secondary_reads: arguments.process_secondary_alignments,
        ..arguments.overhang.clone()
    };
    let overhang_error = |error| SplitToolError::Split(SplitError::Overhang(error));
    let sort_error =
        |error: std::io::Error| SplitToolError::Reads(ReadsError::Io(error.to_string()));
    let mut manager = OverhangFixingManager::new(header, overhang);
    let mut sorter = sorter_as_written(header, directory);

    // The first pass records which reads the clipper moved; the second writes them out.
    for pass in 0..2 {
        if pass == 1 {
            manager.activate_writing().map_err(overhang_error)?;
        }
        let records =
            crate::read_walker::traverse_iter(source, &options.intervals, false, |_| true)
                .map_err(SplitToolError::Reads)?;
        for record in records {
            let mut record = record.map_err(SplitToolError::Reads)?;
            // `makePreReadFilterTransformer` runs before the filters,
            // `makePostReadFilterTransformer` after, and this tool's only filter is
            // ALLOW_ALL_READS unless the caller replaced it.
            if arguments.refactor_ndn_cigar_reads {
                record.cigar = refactor_ndn_to_n(&record.cigar);
                // `setCigar`, stale even for the cigar it had, as in `left_align_indels`.
                record.tags.forget_raw();
            }
            if !filter(&record) {
                continue;
            }
            if !arguments.skip_mq_transform {
                transform_mapping_quality(&mut record, FROM_QUALITY, TO_QUALITY);
            }
            // The MC tag is rewritten to what the mate's cigar will become, worked out by running
            // the split over an artificial read carrying that cigar and nothing else.
            let predicted = record
                .tags
                .with_str(Tag::new(MATE_CIGAR_TAG), |mate_cigar| {
                    let cigar = mate_cigar.filter(|cigar| !stays_as_it_is(cigar))?;
                    let predicted = predicted_mate_cigar(cigar, header, arguments);
                    (predicted.as_deref() != Ok(cigar)).then_some(predicted)
                });
            let predicted = predicted.transpose()?;
            if pass == 0 {
                // Nothing of this pass is written: it goes by the reads' bases and cigars.
                record.tags = Tags::new();
                record.base_qualities = Vec::new();
            } else if let Some(predicted) = predicted {
                record
                    .tags
                    .insert(Tag::new(MATE_CIGAR_TAG), TagValue::Str(predicted));
            }
            manager.set_predicted_mate_information(&mut record);

            let contig = contig_of(&record, header).unwrap_or_default();
            let (family, splices) =
                split_n_cigar_read(record, header, arguments.process_secondary_alignments)
                    .map_err(SplitToolError::Split)?;
            // The reference records each splice as it builds the piece beside it, before the family
            // is queued, so every splice this read declares is already held when its own family is
            // checked against them.
            for (start, end) in splices {
                manager
                    .add_splice_position(contig, start, end, reference)
                    .map_err(overhang_error)?;
            }
            manager.add_read_group(family).map_err(overhang_error)?;
            for piece in manager.written.drain(..) {
                sorter.push(SortedRead::new(piece)).map_err(sort_error)?;
            }
        }
        manager.flush().map_err(overhang_error)?;
    }
    for piece in manager.written {
        sorter.push(SortedRead::new(piece)).map_err(sort_error)?;
    }
    let sorted = sorter.finish().map_err(sort_error)?;
    Ok(sorted.map(|piece| {
        piece
            .map(SortedRead::into_record)
            .map_err(|error| ReadsError::Io(error.to_string()))
    }))
}

/// What the tool as a whole can fail with.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SplitToolError {
    Reads(ReadsError),
    Split(SplitError),
}

/// Whether [`predicted_mate_cigar`] answers a cigar with its own text: it has no `N`, and is written
/// as [`Cigar::to_text`] would write it.
fn stays_as_it_is(cigar: &str) -> bool {
    let mut digits = 0;
    let elements = cigar.bytes().all(|byte| match byte {
        b'0' if digits == 0 => false,
        b'0'..=b'9' => {
            digits += 1;
            digits < 10
        }
        _ => std::mem::take(&mut digits) > 0 && b"MIDSHP=X".contains(&byte),
    });
    cigar == "*" || elements && digits == 0 && !cigar.is_empty()
}

/// The cigar a mate's `MC` tag will hold after the mate is itself split.
///
/// The reference builds an artificial read carrying that cigar, splits it with the manager left out
/// of it, and takes the **first** piece's cigar. A cigar with no `N` comes back as it is written.
fn predicted_mate_cigar(
    mate_cigar: &str,
    header: &SamHeader,
    arguments: &SplitArguments,
) -> Result<String, SplitToolError> {
    let cigar = parse_cigar(mate_cigar);
    let Some(first) = cigar.elements.iter().position(|e| e.op == Op::N) else {
        return Ok(cigar.to_text());
    };
    if is_plain(&cigar) {
        return Ok(clipped_to(&cigar, 0..first).to_text());
    }
    let mut artificial = artificial_read(cigar);
    if arguments.refactor_ndn_cigar_reads {
        artificial.cigar = refactor_ndn_to_n(&artificial.cigar);
    }
    let (pieces, _) =
        split_n_cigar_read(artificial, header, arguments.process_secondary_alignments)
            .map_err(SplitToolError::Split)?;
    Ok(pieces[0].cigar.to_text())
}

/// `ArtificialReadUtils.createArtificialRead(header, cigar)`: a read at the first contig's first
/// base whose bases and qualities are as long as the cigar says.
fn artificial_read(cigar: Cigar) -> BamRecord {
    let length = cigar.read_length() as usize;
    BamRecord {
        read_name: "read".to_string(),
        reference_index: 0,
        alignment_start: 1,
        mapping_quality: 0,
        cigar,
        read_bases: vec![b'A'; length],
        base_qualities: vec![30; length],
        ..Default::default()
    }
}

/// `TextCigarCodec.decode`, for the one place a cigar arrives as text: an `MC` tag.
fn parse_cigar(text: &str) -> Cigar {
    if text == "*" {
        return Cigar::new(Vec::new());
    }
    let mut elements = Vec::new();
    let mut length = 0u32;
    for byte in text.bytes() {
        if byte.is_ascii_digit() {
            length = length * 10 + u32::from(byte - b'0');
            continue;
        }
        let op = match byte {
            b'M' => Op::M,
            b'I' => Op::I,
            b'D' => Op::D,
            b'N' => Op::N,
            b'S' => Op::S,
            b'H' => Op::H,
            b'P' => Op::P,
            b'=' => Op::Eq,
            b'X' => Op::X,
            _ => continue,
        };
        elements.push(CigarElement { length, op });
        length = 0;
    }
    Cigar::new(elements)
}

fn contig_of<'a>(record: &BamRecord, header: &'a SamHeader) -> Option<&'a str> {
    usize::try_from(record.reference_index)
        .ok()
        .and_then(|index| header.sequences.get(index))
        .map(|sequence| sequence.name.as_str())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cigar(text: &str) -> Cigar {
        parse_cigar(text)
    }

    #[test]
    fn one_motif_is_merged_per_two_elements_skipped() {
        assert_eq!(refactor_ndn_to_n(&cigar("3M2N1D2N4M")).to_text(), "3M5N4M");
        // The second motif shares an element with the first, and is left where it is.
        assert_eq!(
            refactor_ndn_to_n(&cigar("3M2N1D2N1D2N2M")).to_text(),
            "3M5N1D2N2M"
        );
    }

    #[test]
    fn a_trailing_n_has_too_few_elements_after_it_to_merge() {
        assert_eq!(refactor_ndn_to_n(&cigar("3M2N")).to_text(), "3M2N");
        assert_eq!(refactor_ndn_to_n(&cigar("2N3M")).to_text(), "2N3M");
        // N-I-N is not the motif.
        assert_eq!(
            refactor_ndn_to_n(&cigar("3M2N1I2N4M")).to_text(),
            "3M2N1I2N4M"
        );
    }

    /// Every cigar of up to five of these elements, with and without soft clips around them: those
    /// that are cut without the clipper are cut as it cuts them, the mate's cigar too.
    #[test]
    fn a_plain_cigar_is_split_as_the_clipper_splits_it() {
        let header = SamHeader::default();
        let choices = ["", "2S", "1M", "4M", "3I", "2D", "7N"];
        let mut plain = 0;
        for case in 0..4 * 7usize.pow(5) {
            let part = |place: u32| choices[case / 4 / 7usize.pow(place) % 7];
            let middle: String = (0..5).map(part).collect();
            let (before, after) = (["", "2S"][case % 2], ["", "2S"][case / 2 % 2]);
            let cigar = parse_cigar(&format!("{before}{middle}{after}"));
            if !is_plain(&cigar) || cigar.elements.iter().all(|e| e.op != Op::N) {
                continue;
            }
            plain += 1;
            let mut record = artificial_read(cigar.clone());
            record.alignment_start = 100;
            let clipped = split_by_clipping(record.clone(), &header).expect("a read to split");
            assert_eq!(split_plain(record), clipped, "{}", cigar.to_text());
            let first = cigar.elements.iter().position(|e| e.op == Op::N);
            let predicted = clipped_to(&cigar, 0..first.expect("an N"));
            assert_eq!(predicted, clipped.0[0].cigar);
        }
        assert!(plain > 200, "{plain}");
    }

    #[test]
    fn only_a_mate_cigar_without_an_n_stays_as_it_is() {
        for same in ["*", "100M", "5S10M3I2D8=1X4H"] {
            assert!(stays_as_it_is(same), "{same}");
            assert_eq!(parse_cigar(same).to_text(), same);
        }
        for other in ["", "5M10N5M", "05M", "0M", "M", "5M3", "5Z", "1234567890M"] {
            assert!(!stays_as_it_is(other), "{other}");
        }
    }

    #[test]
    fn only_the_one_mapping_quality_is_rewritten() {
        let mut record = BamRecord {
            mapping_quality: 255,
            ..Default::default()
        };
        transform_mapping_quality(&mut record, FROM_QUALITY, TO_QUALITY);
        assert_eq!(record.mapping_quality, 60);

        let mut untouched = BamRecord {
            mapping_quality: 254,
            ..Default::default()
        };
        transform_mapping_quality(&mut untouched, FROM_QUALITY, TO_QUALITY);
        assert_eq!(untouched.mapping_quality, 254);
    }
}
