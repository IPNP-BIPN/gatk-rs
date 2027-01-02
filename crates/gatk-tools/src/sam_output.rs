//! What every read-writing tool pays before it does anything of its own.
//!
//! Ported from `org.broadinstitute.hellbender.engine.GATKTool`: `getHeaderForSAMWriter`,
//! `createProgramGroupID` and `createSAMWriter` (GATK 4.6.2.0).
//!
//! This module exists because of a measurement rather than a taste for structure. `PrintReads` was
//! the first whole tool in this crate, and the question G2's calibration gate asks is what the
//! *second* one costs. Splitting the shared part out is the only way to answer it honestly: what
//! stays here is what the first tool paid for once, and what a new tool file contains is its
//! marginal cost.
//!
//! # The `@PG` record is where the bytes are decided
//!
//! Three things about it are observable and easy to get wrong:
//!
//!  * **the tool name and the command line are different strings.** `getToolName()` returns
//!    `GATK PrintReads`, with a space; the command line the tool records begins `PrintReads`. Both
//!    land in the same `@PG` record, in different fields;
//!  * **the ID is made unique by suffixing.** `.1`, `.2`, and so on until one is free, so running a
//!    tool over its own output appends a second record rather than replacing or duplicating the
//!    first;
//!  * **the attribute order is the order the setters run**, not alphabetical and not the order the
//!    SAM specification lists: `VN`, then `CL`, then `PN`, after the `ID` every `@PG` line leads
//!    with.
//!
//! `getHeaderForSAMWriter` mutates the reads header in place rather than copying it. That is not
//! observable in a single run's output, and is reproduced anyway.

use std::borrow::Borrow;
use std::cell::RefCell;
use std::cmp::Ordering;
use std::collections::VecDeque;
use std::rc::Rc;
use std::sync::Arc;

use gatk_engine::lean_record::{place, AsRead, Fields, Lean};
use gatk_engine::reads::{ask_for_contigs, decoded, ReadsDataSource, ReadsError};
use htsjdk_bam::bin;
use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::{ProgramRecord, SamHeader};
use htsjdk_bam::index::{BamIndexer, Chunk};
use htsjdk_bam::record::{BamRecord, MAX_CIGAR_ELEMENT_LENGTH, MAX_CIGAR_OPERATORS};
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_bam::writer::{BamWriter, WriteError};
use htsjdk_bgzf::BgzfWriter;

use gatk_engine::interval::SimpleInterval;

use crate::external_sort::{ExternalSorter, SortedRead};
use crate::output_file::Scratch;
use crate::pathseq_score::{text_cigar, ScoreError};
use crate::read_walker::{parts, traverse_iter};

/// The arguments a read-writing tool has in common. Only those that change the output bytes.
///
/// Every tool in this archetype declares the same 42 common arguments through Barclay, and all but
/// these are either inputs or have no effect on what is written.
pub struct Options<'a> {
    /// `-L`. Empty is an unbounded traversal.
    pub intervals: Vec<SimpleInterval>,
    /// `--create-output-bam-index`, whose default is true.
    pub create_output_bam_index: bool,
    /// `--add-output-sam-program-record`, whose default is true.
    pub add_output_sam_program_record: bool,
    /// The expanded command line the tool records in `CL`. An input, not something a port can
    /// invent: Barclay builds it from every argument including the defaults.
    pub command_line: &'a str,
    /// `--version`, which lands in `VN`.
    pub version: &'a str,
}

impl Default for Options<'_> {
    fn default() -> Self {
        Options {
            intervals: Vec::new(),
            create_output_bam_index: true,
            add_output_sam_program_record: true,
            command_line: "",
            version: "4.7.0.0",
        }
    }
}

/// `GATKTool.createProgramGroupID`: the tool name, then the tool name with `.1`, `.2`, until one
/// is free.
pub fn create_program_group_id(header: &SamHeader, tool_name: &str) -> String {
    let taken = |id: &str| header.programs.iter().any(|record| record.id == id);
    if !taken(tool_name) {
        return tool_name.to_string();
    }
    let mut count = 1;
    loop {
        let candidate = format!("{tool_name}.{count}");
        if !taken(&candidate) {
            return candidate;
        }
        count += 1;
    }
}

/// `GATKTool.getHeaderForSAMWriter`: the reads header with the tool's `@PG` appended, and the
/// `SO:unsorted` that `SAMFileWriterImpl.setHeader` gives a header without one.
pub fn header_for_sam_writer(header: &SamHeader, tool_name: &str, options: &Options) -> SamHeader {
    let mut header = header.clone();
    // `new SAMFileHeader()`, which an `@HD` line without a version leaves as it was.
    if header
        .attributes
        .get(htsjdk_bam::header::VERSION_TAG)
        .is_none()
    {
        header.attributes = SamHeader::new().attributes;
    }
    if header.attributes.get("SO").is_none() {
        header.set_sort_order("unsorted");
    }
    if !options.add_output_sam_program_record {
        return header;
    }
    let mut record = ProgramRecord::new(&create_program_group_id(&header, tool_name));
    record.attributes.set("VN", options.version);
    record.attributes.set("CL", options.command_line);
    record.attributes.set("PN", tool_name);
    header.programs.push(record);
    header
}

/// How htsjdk orders the reads of a header's `SO`, `None` for a file it does not order.
// shortcut: `SO:duplicate`, htsjdk's own and in no file GATK writes, is neither checked nor sorted.
fn sort_order(header: &SamHeader) -> Option<fn(&BamRecord, &BamRecord) -> Ordering> {
    match header.attributes.get("SO") {
        Some("coordinate") => Some(htsjdk_bam::coordinate::compare),
        Some("queryname") => Some(htsjdk_bam::query_name::compare),
        _ => None,
    }
}

/// What `createSAMWriter(OUTPUT, false)` makes of the reads: `SortingCollection` puts them in the
/// header's order, those that compare equal in the order they came.
pub fn sort_as_written(header: &SamHeader, records: &mut [BamRecord]) {
    if let Some(compare) = sort_order(header) {
        records.sort_by(compare);
    }
}

type Compare = fn(&SortedRead, &SortedRead) -> Ordering;

/// [`sort_as_written`] over reads that are not held: runs of them go to `directory`. A header of
/// no order gives them back as they came.
pub fn sorter_as_written(
    header: &SamHeader,
    directory: &std::path::Path,
) -> ExternalSorter<SortedRead, Compare> {
    let sorter = |compare: Compare| ExternalSorter::new(compare, SORT_BUDGET, directory);
    match header.attributes.get("SO") {
        Some("coordinate") => sorter(SortedRead::by_coordinate),
        Some("queryname") => sorter(SortedRead::by_query_name).with_keys(SortedRead::name_keys),
        _ => sorter(|_, _| Ordering::Equal),
    }
}

/// The reads in the order [`sorter_as_written`] gives them.
pub fn sorted_as_written<'a>(
    header: &SamHeader,
    mut records: impl Iterator<Item = Result<BamRecord, ReadsError>> + 'a,
    directory: &std::path::Path,
) -> Result<Box<dyn Iterator<Item = Result<BamRecord, ReadsError>> + 'a>, ReadsError> {
    let io = |error: std::io::Error| ReadsError::Io(error.to_string());
    if sort_order(header).is_none() {
        return Ok(Box::new(records));
    }
    let mut sorter = sorter_as_written(header, directory);
    records.try_for_each(|record| sorter.push(SortedRead::new(record?)).map_err(io))?;
    let sorted = sorter.finish().map_err(io)?;
    Ok(Box::new(sorted.map(move |read| {
        read.map(SortedRead::into_record).map_err(io)
    })))
}

/// What a sort of reads holds in memory.
const SORT_BUDGET: usize = 128 << 20;

/// `SAMFileWriterImpl.addAlignment` up to the writing, for reads it is told are sorted: it refuses
/// one on a contig its header lacks, and the first that comes before the one it follows.
pub struct SortCheck {
    header: SamHeader,
    /// The output's name in the refusal, `null` for SAM text, whose writer has none.
    file: String,
    previous: Previous,
}

enum Previous {
    Unchecked,
    /// The reference, one past the last for none, and the start.
    Coordinate(u32, i32),
    Name(String),
    /// Nothing before the first read. A key that cannot be had is refused when it is compared.
    Duplicate(Option<Result<DuplicateKey, ReadsError>>),
}

/// What `SAMRecordDuplicateComparator.fileOrderCompare` looks at of a read.
struct DuplicateKey {
    /// The library, the reference with none last, the unclipped 5' end and the orientation.
    place: (String, u32, i32, u8),
    /// The mate's reference and unclipped 5' end, when both are mapped.
    mate: Option<(i32, i32)>,
    paired: bool,
    unmapped: bool,
    mate_unmapped: bool,
}

impl DuplicateKey {
    fn new(header: &SamHeader, read: &BamRecord) -> Result<Self, ReadsError> {
        let has = |flag: u16| read.flags & flag != 0;
        let (paired, unmapped, reverse) = (has(0x1), has(0x4), has(0x10));
        let (mate_unmapped, mate_reverse) = (paired && has(0x8), has(0x20));
        let library = gatk_engine::read_group::attribute(read, header, "LB");
        let library = library.unwrap_or("Unknown Library").to_string();
        // `SAMUtils.getUnclippedStart` and `getUnclippedEnd`, which ask nothing of the flags.
        let end_of = |start: i32, end: i32, cigar: &[CigarElement], reverse: bool| {
            let clipped = |element: &&CigarElement| matches!(element.op, Op::S | Op::H);
            let length = |element: &CigarElement| element.length as i32;
            match reverse {
                true => end + (cigar.iter().rev().take_while(clipped).map(length)).sum::<i32>(),
                false => start - (cigar.iter().take_while(clipped).map(length)).sum::<i32>(),
            }
        };
        let (start, end) = (read.alignment_start, read.alignment_end());
        let end = end_of(start, end, &read.cigar.elements, reverse);
        let mate = if paired && !unmapped && !mate_unmapped {
            let Some(TagValue::Str(cigar)) = read.tags.get(Tag::new(b"MC")) else {
                return Err(ReadsError::Thrown {
                    class: "htsjdk.samtools.SAMException",
                    message: format!("Mate CIGAR (Tag MC) not found: {}", text_of(header, read)),
                });
            };
            let cigar = text_cigar(cigar).map_err(|error| match error {
                ScoreError::Other { class, message } => ReadsError::Thrown { class, message },
                ScoreError::BadInput(message) => ReadsError::Malformed(message),
            })?;
            let cigar = Cigar::new(cigar);
            let start = read.mate_alignment_start;
            let end = start + cigar.reference_length() as i32 - 1;
            let end = end_of(start, end, &cigar.elements, mate_reverse);
            Some((read.mate_reference_index, end))
        } else {
            None
        };
        // Forward and reverse of a read alone are 2 and 5, between the pairs' and after them.
        let orientation = match (&mate, reverse) {
            (Some(_), false) => u8::from(mate_reverse),
            (Some(_), true) => 3 + u8::from(mate_reverse),
            (None, false) => 2,
            (None, true) => 5,
        };
        Ok(DuplicateKey {
            place: (library, read.reference_index as u32, end, orientation),
            mate,
            paired,
            unmapped,
            mate_unmapped,
        })
    }

    fn file_order(&self, next: &Self) -> Ordering {
        let mates = || match (self.mate, next.mate) {
            (Some(mate), Some(next)) => mate.cmp(&next),
            _ => Ordering::Equal,
        };
        let no_end = |key: &Self| key.unmapped && (!key.paired || key.mate_unmapped);
        let ends = || match self.paired == next.paired {
            true => {
                (self.unmapped || self.mate_unmapped).cmp(&(next.unmapped || next.mate_unmapped))
            }
            // The paired one goes first.
            false => next.paired.cmp(&self.paired),
        };
        (self.place.cmp(&next.place).then_with(mates))
            .then(no_end(self).cmp(&no_end(next)))
            .then_with(ends)
    }
}

fn contig_of<'a>(header: &'a SamHeader, read: &BamRecord) -> &'a str {
    let contig = usize::try_from(read.reference_index).ok();
    let contig = contig.and_then(|index| header.sequences.get(index));
    contig.map_or("*", |sequence| sequence.name.as_str())
}

impl SortCheck {
    pub fn new(header: &SamHeader, path: &std::path::Path) -> Self {
        let path = path.to_string_lossy();
        SortCheck {
            header: header.clone(),
            file: if path.ends_with(".sam") {
                "null".to_string()
            } else {
                crate::gatk_path::file_uri(&path)
            },
            previous: match header.attributes.get("SO") {
                Some("coordinate") => Previous::Coordinate(0, i32::MIN),
                Some("queryname") => Previous::Name(String::new()),
                Some("duplicate") => Previous::Duplicate(None),
                _ => Previous::Unchecked,
            },
        }
    }

    pub fn check(&mut self, record: &BamRecord) -> Result<(), ReadsError> {
        ask_for_contigs([record.reference_index, record.mate_reference_index])?;
        let (order, key) = match &mut self.previous {
            Previous::Unchecked => return Ok(()),
            Previous::Coordinate(reference, start) => {
                // Every unplaced read, -1, is as far as another.
                let next = match record.reference_index {
                    -1 => (u32::MAX, 0),
                    index => (index as u32, record.alignment_start),
                };
                if (*reference, *start) <= next {
                    (*reference, *start) = next;
                    return Ok(());
                }
                let contig = contig_of(&self.header, record);
                ("coordinate", format!("{contig}:{}", record.alignment_start))
            }
            Previous::Name(name) => {
                if htsjdk_bam::query_name::compare_read_names(name, &record.read_name).is_le() {
                    name.clone_from(&record.read_name);
                    return Ok(());
                }
                ("queryname", record.read_name.clone())
            }
            Previous::Duplicate(previous) => {
                let key = DuplicateKey::new(&self.header, record);
                let Some(before) = previous.take() else {
                    *previous = Some(key);
                    return Ok(());
                };
                let (before, key) = (before?, key?);
                let sorted = before.file_order(&key).is_le();
                *previous = Some(Ok(key));
                if sorted {
                    return Ok(());
                }
                ("duplicate", text_of(&self.header, record))
            }
        };
        // The checker keeps the read before it is asked for the one it follows, so both are one.
        Err(ReadsError::Thrown {
            class: "java.lang.IllegalArgumentException",
            message: format!(
                "Alignments added out of order in SAMFileWriterImpl.addAlignment for {}. Sort order \
                 is {order}. Offending records are at [{key}] and [{key}]",
                self.file
            ),
        })
    }
}

/// `createSAMWriter(OUTPUT, true)` and everything written through it, as bytes.
///
/// The `true` is `preSorted`, which every tool in this archetype passes: the traversal emits reads
/// in the order the source held them, so the writer is not asked to sort and the index it builds
/// is the index of that order. The writer's own check of that order is [`SortCheck`]'s.
pub fn write_records(
    header: &SamHeader,
    records: &[BamRecord],
    create_index: bool,
) -> Result<(Vec<u8>, Option<Vec<u8>>), ReadsError> {
    write_records_with(
        header,
        records,
        create_index,
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
        htsjdk_bgzf::Deflater::Jdk,
    )
}

/// The same, with the BGZF compression named.
///
/// htsjdk writes with the JDK deflater at level five and GATK does not: `GATKConfig` sets
/// `samjdk.compression_level` to TWO and GATK replaces the static factory with Intel's GKL, so a
/// tool run from a command line writes different bytes from the same records
/// (`gatk-config`, #1032). The suites here call the first form because a dump reaches the tool
/// through `instanceMain` and never installs the config; a runner calls this one.
pub fn write_records_with(
    header: &SamHeader,
    records: &[BamRecord],
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(Vec<u8>, Option<Vec<u8>>), ReadsError> {
    write_stream(
        Vec::new(),
        header,
        records.iter().cloned().map(Ok),
        create_index,
        level,
        deflater,
    )
}

/// The same, a record at a time into `out`: the BAM is written as the reads arrive and the `.bai`
/// is built beside it, so neither the reads nor the output are held.
///
/// This thread makes the records and another writes them, in their order; the blocks are deflated
/// on every core, as [`BamWriter`] does.
///
/// A refusal from the traversal stops the writing where it came, and `out` holds what came
/// before it; a caller that must leave no file behind writes to a scratch path, as
/// [`write_bam_file`] does.
pub fn write_stream<W: std::io::Write + Send>(
    out: W,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(W, Option<Vec<u8>>), ReadsError> {
    let create_index = create_index && indexes(header);
    on_two_threads(
        |mut batches: Batches<BamRecord>| {
            let mut writer = BamWriter::with_compression(out, header, level, deflater)
                .map_err(|e| ReadsError::Io(e.to_string()))?;
            if create_index {
                writer = writer.with_index();
            }
            while let Some(batch) = batches.next() {
                for record in batch {
                    let (contig, first) = (record.reference_index, record.alignment_start);
                    if create_index && past_index(header, contig, first, || record.alignment_end())
                    {
                        return Err(not_indexed(header, record));
                    }
                    writer
                        .write(record)
                        .map_err(|error| not_written(header, record, create_index, error))?;
                }
            }
            if create_index {
                let (bam, bai) = writer
                    .finish_with_index()
                    .map_err(|e| ReadsError::Io(e.to_string()))?;
                Ok((bam, Some(bai)))
            } else {
                let bam = writer.finish().map_err(|e| ReadsError::Io(e.to_string()))?;
                Ok((bam, None))
            }
        },
        |hand_over| {
            let (mut batch, mut bases) = (Vec::new(), 0);
            for record in records {
                match record {
                    Ok(record) => {
                        bases += record.read_bases.len();
                        batch.push(record);
                    }
                    Err(error) => {
                        hand_over(batch);
                        return Some(error);
                    }
                }
                if batch.len() == BATCH || bases >= BATCH_BASES {
                    bases = 0;
                    batch = hand_over(batch)?;
                }
            }
            hand_over(batch);
            None
        },
    )
}

/// What `BAMFileWriter.writeAlignment` throws at a read it cannot write: the codec's exception, or
/// its own while it makes an index.
pub fn not_written(
    header: &SamHeader,
    read: &BamRecord,
    indexing: bool,
    error: WriteError,
) -> ReadsError {
    let error = match error {
        WriteError::Io(error) => return ReadsError::Io(error.to_string()),
        WriteError::Encode(error) if !indexing => error,
        _ => return not_indexed(header, read),
    };
    let (class, message) = not_encoded(&read.read_name, error);
    ReadsError::Thrown { class, message }
}

/// What `BAMRecordCodec.encode` throws at the read `name`.
pub fn not_encoded(name: &str, error: htsjdk_bam::record::EncodeError) -> (&'static str, String) {
    use htsjdk_bam::{bases::BadBase, record::EncodeError, tag::TagError};
    const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";
    const ILLEGAL_STATE: &str = "java.lang.IllegalStateException";
    match error {
        EncodeError::QualityLengthMismatch { read_length, quals } => (
            "java.lang.RuntimeException",
            format!(
                "Mismatch between read length and quals length writing read {name}; \
                 read length: {read_length}; quals length: {quals}"
            ),
        ),
        EncodeError::ReadNameTooLong(length) => (
            ILLEGAL_ARGUMENT,
            format!("Value ({}) to large to be written as ubyte.", length + 1),
        ),
        EncodeError::CigarTooLongToDisplace { read, .. } => (
            ILLEGAL_ARGUMENT,
            match read > MAX_CIGAR_ELEMENT_LENGTH {
                true => {
                    "Cannot encode (to BAM) a record with more than 65535 cigar operations and a \
                     read-length greater than 268435455."
                }
                false => {
                    "Cannot encode (to BAM) a record that has than 65535 cigar operations and spans \
                     more than 268435455 bases on the reference."
                }
            }
            .into(),
        ),
        EncodeError::BadBase(BadBase { base, index }) => (
            ILLEGAL_STATE,
            format!(
                "Bad base passed to charToCompressedBase{}: {}({}) in read: {name}",
                ["High", "Low"][index % 2],
                base as char,
                base as i8
            ),
        ),
        EncodeError::Tag(TagError::IntegerTooLarge(_)) => (
            ILLEGAL_ARGUMENT,
            "Integer attribute value too large to be encoded in BAM".into(),
        ),
        EncodeError::Tag(TagError::IntegerTooNegative(_)) => (
            ILLEGAL_ARGUMENT,
            "Integer attribute value too negative to be encoded in BAM".into(),
        ),
        EncodeError::Bin(_) => (
            ILLEGAL_STATE,
            "Read position too high for BAI bin indexing.".into(),
        ),
    }
}

/// Whether `BAMIndexer` has no bin for a read: it has a start and no contig, which is refused as an
/// unexpected reference, or there is a bin for each window of the contig and it starts past them all.
/// Java overruns its array there, where `BamIndexer` would panic.
fn past_index(header: &SamHeader, contig: i32, first: i32, last: impl FnOnce() -> i32) -> bool {
    let Ok(contig) = usize::try_from(contig) else {
        return first != bin::NO_ALIGNMENT_START;
    };
    let contig = header.sequences.get(contig);
    let length = contig.map_or(0, |contig| contig.length);
    let bins = bin::LEVEL_STARTS[5] + (length >> 14);
    length > 0
        && first >> 14 > length >> 14
        && bin::compute_indexing_bin(first, last()).is_ok_and(|bin| bin > bins)
}

/// `SAMRecord.getSAMString`, which is its `toString` too.
fn text_of(header: &SamHeader, read: &BamRecord) -> String {
    let names = header.sequences.iter().map(|contig| contig.name.clone());
    htsjdk_bam::text::sam_string(read, &names.collect::<Vec<_>>())
}

/// `BAMFileWriter.writeAlignment`'s refusal of a read that has no place in the index.
fn not_indexed(header: &SamHeader, read: &BamRecord) -> ReadsError {
    let read = text_of(header, read);
    ReadsError::Thrown {
        class: "htsjdk.samtools.SAMException",
        message: format!("Exception when processing alignment for BAM index {read}"),
    }
}

/// What one thread makes and another writes, a batch at a time. `make` hands a batch over for an
/// empty one, or for none once the writer has stopped, and answers what ended it early, if anything
/// did. The writer's error comes first: it is about something made before that.
fn on_two_threads<T: Send, R: Send>(
    write: impl FnOnce(Batches<T>) -> Result<R, ReadsError> + Send,
    make: impl FnOnce(&mut dyn FnMut(Vec<T>) -> Option<Vec<T>>) -> Option<ReadsError>,
) -> Result<R, ReadsError> {
    use std::sync::mpsc;
    let (to_writer, made) = mpsc::sync_channel(2);
    let (to_maker, written) = mpsc::channel();
    let batches = Batches {
        made,
        written: to_maker,
        batch: Vec::new(),
    };
    std::thread::scope(|scope| {
        let writing = scope.spawn(move || write(batches));
        let refusal = make(&mut |batch| {
            let mut next = written.try_recv().unwrap_or_default();
            next.clear();
            to_writer.send(batch).is_ok().then_some(next)
        });
        drop(to_writer);
        let written = writing
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
        refusal.map_or(Ok(written), Err)
    })
}

/// The batches [`on_two_threads`] gives the writer. A written one goes back, so that what it holds
/// is freed by the thread that made it.
struct Batches<T> {
    made: std::sync::mpsc::Receiver<Vec<T>>,
    written: std::sync::mpsc::Sender<Vec<T>>,
    batch: Vec<T>,
}

impl<T> Batches<T> {
    fn next(&mut self) -> Option<&[T]> {
        let batch = self.made.recv().ok()?;
        // Refused only once everything is made.
        let _ = self.written.send(std::mem::replace(&mut self.batch, batch));
        Some(&self.batch)
    }
}

/// `SAMTextWriter`: the header, then a line per record.
pub fn write_text<W: std::io::Write>(
    mut out: W,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
) -> Result<W, ReadsError> {
    let io = |error: std::io::Error| ReadsError::Io(error.to_string());
    let mut header = header.clone();
    // `SAMTextHeaderCodec.encode(.., false)`: the text writer prints the current version.
    header.attributes.set(
        htsjdk_bam::header::VERSION_TAG,
        htsjdk_bam::header::CURRENT_VERSION,
    );
    out.write_all(&ascii(&header.encode())).map_err(io)?;
    let name_of = |index: i32| {
        usize::try_from(index)
            .ok()
            .and_then(|index| header.sequences.get(index))
            .map_or("*", |sequence| sequence.name.as_str())
    };
    let mut line = String::new();
    for record in records {
        let record = record?;
        gatk_engine::read::ask_for_quality_string(&record);
        line.clear();
        htsjdk_bam::text::write_alignment_into(
            &record,
            name_of(record.reference_index),
            name_of(record.mate_reference_index),
            &mut line,
        )
        .ok_or_else(|| ReadsError::Malformed(format!("{} has no SAM text", record.read_name)))?;
        ask_for_tag_names(&record, &line)?;
        line.push('\n');
        out.write_all(&ascii(&line)).map_err(io)?;
    }
    Ok(out)
}

/// `SAMTag.makeStringTag`, asked for the name of each tag of `record`, whose text is `line`: it looks
/// them up in an array of `Short.MAX_VALUE`, by a number that a byte past ASCII makes negative.
pub fn ask_for_tag_names(record: &BamRecord, line: &str) -> Result<(), ReadsError> {
    if line.is_ascii() {
        return Ok(());
    }
    let tags = record.tags.decoded();
    match tags.iter().find(|(tag, _)| !(0..i16::MAX).contains(&tag.0)) {
        Some((tag, _)) => Err(ReadsError::Thrown {
            class: "java.lang.ArrayIndexOutOfBoundsException",
            message: format!("Index {} out of bounds for length {}", tag.0, i16::MAX),
        }),
        None => Ok(()),
    }
}

/// What `AsciiWriter` makes of `text`: the low byte of each character. Those of a BAM's text are its
/// bytes, so UTF-8 in one comes out as it went in.
pub fn ascii(text: &str) -> std::borrow::Cow<'_, [u8]> {
    match text.is_ascii() {
        true => text.as_bytes().into(),
        false => text.chars().map(|each| each as u32 as u8).collect(),
    }
}

/// Reads on their way to a writer, one at a time.
pub type Reads<'a> = dyn Iterator<Item = Result<BamRecord, ReadsError>> + 'a;

/// The records handed to the writing thread at once: this many, or fewer of this many bases.
const BATCH: usize = 1024;
const BATCH_BASES: usize = 1 << 18;

/// What a BAM written to disk leaves: its `.bai` when one was asked for, and the MD5 of its bytes
/// when one was, taken as they were written rather than read back.
pub struct Written {
    pub index: Option<Vec<u8>>,
    pub md5: Option<String>,
}

/// [`write_stream`] to `path`, through a scratch file put in place only once everything is written:
/// a refusal partway leaves `path` as it was, which is what writing the bytes only after the
/// traversal had finished did. A read out of the header's order is refused.
/// For a `.sam` name it is [`write_text`], as `SAMFileWriterFactory.makeWriter` chooses.
pub fn write_bam_file(
    path: &std::path::Path,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<Result<Written, std::io::Error>, ReadsError> {
    let mut order = SortCheck::new(header, path);
    let records = records.into_iter().map(|record| {
        let record = record?;
        order.check(&record)?;
        Ok(record)
    });
    write_hashed(path, md5, |out| {
        if is_text(path) {
            return Ok((write_text(out, header, records)?, None));
        }
        write_stream(out, header, records, create_index, level, deflater)
    })
}

/// [`rewrite_to`] over the reads of `source` that `filter` keeps, for a tool that writes most of
/// them as they came: `as_is` answers the flags to write such a read with, and nothing for one that
/// takes `rewrite`.
///
/// The former are copied as bytes from a BAM to a BAM, which is all htsjdk does with a record nobody
/// changed: it writes a bin of its own, and what follows the fixed fields as it was read. `lean`
/// says that the filter looks at no more of a read than its fields, its cigar, its qualities, its
/// length and these tags, so that the rest need not be decoded.
#[allow(clippy::too_many_arguments)]
pub fn copy_to<E>(
    path: &std::path::Path,
    header: &SamHeader,
    source: &ReadsDataSource,
    intervals: &[SimpleInterval],
    filter: &dyn Fn(&BamRecord) -> bool,
    lean: Option<&'static [[u8; 2]]>,
    as_is: impl Fn(&BamRecord) -> Option<u16>,
    mut rewrite: impl FnMut(&mut BamRecord) -> Result<(), E>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<Written, RewriteError<E>> {
    if !source.is_bam() || is_text(path) {
        let records = traverse_iter(source, intervals, false, filter);
        let records = records.map_err(RewriteError::Traversal)?;
        return rewrite_to(
            path,
            header,
            records,
            rewrite,
            create_index,
            level,
            deflater,
            md5,
        );
    }
    let parts = parts(source, intervals, false).map_err(RewriteError::Traversal)?;
    let create_index = create_index && indexes(header);
    let mut order = SortCheck::new(header, path);
    // The order of duplicates is by tags too, and its refusal prints the read.
    let lean = lean.filter(|_| !matches!(order.previous, Previous::Duplicate(_)));
    let mut lean = lean.map(|tags| Lean::new(Fields { bases: false, tags }));
    let mut refusal = None;
    // Makes of the bytes of `read` in `batch`, from `at` on, those to write.
    let mut keep = |read: &BamRecord, batch: &mut Vec<u8>, at: usize| {
        let reference = usize::try_from(read.reference_index).ok();
        let reference = reference.and_then(|index| header.sequences.get(index));
        // `BAMRecordCodec.warnIfReferenceIsTooLargeForBinField`.
        let no_bin = reference.is_some_and(|reference| reference.length > bin::BIN_GENOMIC_SPAN);
        let bin = match read.alignment_start {
            start if start != bin::NO_ALIGNMENT_START && !no_bin => {
                bin::compute_indexing_bin(start, read.alignment_end())
            }
            _ => Ok(0),
        };
        // A cigar of too many operations for its place has htsjdk write the record again.
        let flags = as_is(read).filter(|_| read.cigar.num_elements() <= MAX_CIGAR_OPERATORS);
        if let (Some(flags), Ok(bin)) = (flags, bin) {
            order.check(read)?;
            batch[at + 14..at + 16].copy_from_slice(&(bin as u16).to_le_bytes());
            batch[at + 18..at + 20].copy_from_slice(&flags.to_le_bytes());
            return Ok(());
        }
        let mut read = decoded(&batch[at..])?.expect("a read just decoded");
        rewrite(&mut read).map_err(|error| {
            refusal = Some(error);
            refused()
        })?;
        order.check(&read)?;
        batch.truncate(at);
        let encoded = match no_bin {
            true => read.encode_with_bin_into(0, batch),
            false => read.encode_into(batch),
        };
        encoded.map_err(|error| not_written(header, &read, create_index, WriteError::Encode(error)))
    };
    let make = |hand_over: &mut dyn FnMut(Vec<u8>) -> Option<Vec<u8>>| {
        let mut batch = Vec::new();
        // How much of `batch` is reads to write: the read at hand comes after them.
        let mut kept = 0;
        let mut stopped = None;
        for records in parts {
            let mut records = match records {
                Ok(records) => records,
                Err(error) => {
                    stopped = Some(error);
                    break;
                }
            };
            // Where the last reads start that the reader still holds: when it refuses the one after
            // them, they are not written, and none of them was refused.
            let held = records.held();
            let mut starts = VecDeque::new();
            let mut left = usize::MAX;
            while left > 0 {
                left -= 1;
                let read = records.next_as(&mut |bytes| {
                    batch.truncate(kept);
                    batch.extend_from_slice(bytes);
                    match lean.as_mut().and_then(|lean| lean.decode(bytes)) {
                        Some(read) => Ok(Some(read.clone())),
                        None => Ok(decoded(bytes)?.map(Rc::new)),
                    }
                });
                let read = match read {
                    Some(Ok(read)) => read,
                    Some(Err(error)) => {
                        kept = starts.front().copied().unwrap_or(kept);
                        stopped = Some(error);
                        break;
                    }
                    None => break,
                };
                starts.push_back(kept);
                if starts.len() > held {
                    starts.pop_front();
                }
                if stopped.is_none() && filter(&read) {
                    match keep(&read, &mut batch, kept) {
                        Ok(()) => kept = batch.len(),
                        Err(error) => {
                            stopped = Some(error);
                            left = held;
                        }
                    }
                }
                let out_of_hand = starts.front().copied().unwrap_or(kept);
                if out_of_hand >= BATCH_BASES {
                    let rest = batch.split_off(out_of_hand);
                    batch = hand_over(batch)?;
                    batch.extend_from_slice(&rest);
                    kept -= out_of_hand;
                    starts.iter_mut().for_each(|start| *start -= out_of_hand);
                }
            }
            if stopped.is_some() {
                break;
            }
        }
        batch.truncate(kept);
        hand_over(batch);
        stopped
    };
    let written = write_hashed(path, md5, |out| {
        let write = |batches| write_encoded(out, header, batches, create_index, level, deflater);
        on_two_threads(write, make)
    });
    rewritten(written, refusal)
}

/// The BAM [`BamWriter`] writes of records, from the bytes it would encode them to.
fn write_encoded<W: std::io::Write + Send>(
    out: W,
    header: &SamHeader,
    mut batches: Batches<u8>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(W, Option<Vec<u8>>), ReadsError> {
    use std::io::Write;
    let io = |error: std::io::Error| ReadsError::Io(error.to_string());
    // Only a whole file gives what `BamWriter` writes for the header.
    let empty = BamWriter::new(Vec::new(), header).and_then(BamWriter::finish);
    let start = gatk_engine::bgzf::decompress_all(&empty.map_err(io)?);
    let mut bgzf = BgzfWriter::with_deflater(out, level, deflater);
    bgzf.write_all(&start.expect("what was just compressed"))
        .map_err(io)?;
    let lengths = || header.sequences.iter().map(|sequence| sequence.length);
    let mut indexer = create_index.then(|| BamIndexer::new(lengths().collect()));
    while let Some(mut batch) = batches.next() {
        while let Some(length) = batch.first_chunk() {
            let (read, rest) = batch.split_at(4 + u32::from_le_bytes(*length) as usize);
            batch = rest;
            let Some(indexer) = &mut indexer else {
                bgzf.write_all(read).map_err(io)?;
                continue;
            };
            let start = bgzf.logical_file_pointer().map_err(io)?;
            bgzf.write_all(read).map_err(io)?;
            let end = bgzf.logical_file_pointer().map_err(io)?;
            let (reference, first, last, unmapped) = place(read).expect("a read decoded before");
            let chunk = Chunk { start, end };
            if past_index(header, reference, first, || last)
                || (indexer.process(reference, first, last, unmapped, chunk)).is_err()
            {
                let read = decoded(read)?.expect("a read decoded before");
                return Err(not_indexed(header, &read));
            }
        }
    }
    bgzf.finish().map_err(io)?;
    let index = indexer
        .map(|indexer| indexer.finish_resolving(|pointer| bgzf.resolve_file_pointer(pointer)));
    Ok((bgzf.into_inner().map_err(io)?, index))
}

/// Whether `SAMFileWriterFactory.makeWriter` writes SAM text at `path`.
fn is_text(path: &std::path::Path) -> bool {
    path.extension().is_some_and(|extension| extension == "sam")
}

type Out<'a> = Md5Writer<&'a mut (dyn std::io::Write + Send)>;

/// [`write_file`] of what `write` leaves in a file it hands back, with the index beside it.
fn write_hashed(
    path: &std::path::Path,
    md5: bool,
    write: impl FnOnce(Out<'_>) -> Result<(Out<'_>, Option<Vec<u8>>), ReadsError>,
) -> Result<Result<Written, std::io::Error>, ReadsError> {
    let written = write_file(path, Scratch::put_in_place, |out| {
        let (out, index) = write(Md5Writer {
            inner: out,
            // Hashing every byte costs as much as a tenth of the deflate, so only when asked.
            md5: md5.then(<md5::Md5 as md5::Digest>::new),
        })?;
        let md5 = out.md5.map(|md5| {
            format!(
                "{:032x}",
                u128::from_be_bytes(md5::Digest::finalize(md5).into())
            )
        });
        Ok((index, md5))
    })?;
    Ok(written.map(|(index, md5)| Written { index, md5 }))
}

/// `write` given a stream to `path` through a scratch file, given to `place` only once `write` has
/// succeeded. A refusal from `write` leaves `path` as it was; an error of the file's own is the
/// inner one. A device or a pipe has nothing to keep, and is written as the bytes come.
pub fn write_file<T, E>(
    path: &std::path::Path,
    place: fn(Scratch, &std::path::Path) -> std::io::Result<()>,
    write: impl FnOnce(&mut (dyn std::io::Write + Send)) -> Result<T, E>,
) -> Result<Result<T, std::io::Error>, E> {
    use crate::output_file::{open, special};
    let made = if special(path) {
        open(path).map(|out| (None, out))
    } else {
        Scratch::create(path).map(|(scratch, file)| {
            let out: Box<dyn std::io::Write + Send> = Box::new(file);
            (Some(scratch), out)
        })
    };
    let (scratch, out) = match made {
        Ok(made) => made,
        Err(error) => return Ok(Err(error)),
    };
    let mut out = std::io::BufWriter::with_capacity(1 << 20, out);
    let value = write(&mut out)?;
    let finished = std::io::Write::flush(&mut out)
        .and_then(|()| scratch.map_or(Ok(()), |scratch| place(scratch, path)));
    Ok(finished.map(|()| value))
}

/// A read walker whose `apply` rewrites a read and hands it to the writer: each read of `records`
/// through `rewrite`, then to `path` through [`write_bam_file`], so neither the reads nor the BAM
/// are held. The first refusal, the traversal's or `rewrite`'s, ends the run and leaves `path` as
/// it was, as writing only once the whole traversal had been rewritten did.
#[allow(clippy::too_many_arguments)]
pub fn rewrite_to<E>(
    path: &std::path::Path,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    mut rewrite: impl FnMut(&mut BamRecord) -> Result<(), E>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<Written, RewriteError<E>> {
    rewrite_some_to(
        path,
        header,
        records,
        |read| rewrite(read).map(|()| true),
        create_index,
        level,
        deflater,
        md5,
    )
}

/// [`rewrite_to`] where `rewrite` may also drop a read, by answering `false`.
#[allow(clippy::too_many_arguments)]
pub fn rewrite_some_to<E>(
    path: &std::path::Path,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    mut rewrite: impl FnMut(&mut BamRecord) -> Result<bool, E>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<Written, RewriteError<E>> {
    let mut refusal = None;
    let kept = records.into_iter().filter_map(|record| {
        let mut read = match record {
            Ok(read) => read,
            Err(error) => return Some(Err(error)),
        };
        match rewrite(&mut read) {
            Ok(true) => Some(Ok(read)),
            Ok(false) => None,
            Err(error) => {
                refusal = Some(error);
                Some(Err(refused()))
            }
        }
    });
    let written = write_bam_file(path, header, kept, create_index, level, deflater, md5);
    rewritten(written, refusal)
}

/// [`rewrite_some_to`] with the reads decoded and rewritten by [`in_batches`].
#[allow(clippy::too_many_arguments)]
pub fn rewrite_batches_to<E: Send>(
    path: &std::path::Path,
    header: &SamHeader,
    reads: impl Iterator<Item = Result<AsRead, ReadsError>>,
    rewrite: impl Fn(&mut BamRecord) -> Result<bool, E> + Sync,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<Written, RewriteError<E>> {
    in_batches(
        reads,
        (),
        |_, ()| false,
        |_| Ok(()),
        |read, ()| rewrite(read),
        |records, refusal| {
            rewrite_to(
                path,
                header,
                records,
                |_| refusal(),
                create_index,
                level,
                deflater,
                md5,
            )
        },
    )
}

/// Why no read comes after those of a batch.
enum Stop<E> {
    Traversal(ReadsError),
    Refusal(E),
    /// Unwinding, as `java_exception::throw` does.
    Panic(Box<dyn std::any::Any + Send>),
}

/// The reads a batch became, and what stopped it after them.
struct Rewritten<E> {
    reads: Vec<BamRecord>,
    stop: Option<Stop<E>>,
}

/// Gives `write` what `rewrite` makes of `reads`, without those it answers `false` for, a batch to a
/// thread: both the decoding, where the read is still bytes, and the rewriting. They come in the
/// order of `reads`, and whatever stops a traversal of one read at a time stops this one at the same
/// read, those before it given first.
///
/// `rewrite` is given the `context` too, which starts as `first`. A read for which `changes` is true
/// has another made by `context`, once the reads before it are all rewritten and the one they used
/// is dropped: there is never more than one.
///
/// A read that `rewrite` or `context` refuses is given to `write` as an empty one, and its `refusal`
/// then answers why: `write` calls it for each read, before anything else.
pub fn in_batches<C: Send + Sync, E: Send, W>(
    reads: impl Iterator<Item = Result<AsRead, ReadsError>>,
    first: C,
    changes: impl Fn(&BamRecord, &C) -> bool,
    mut context: impl FnMut(&BamRecord) -> Result<C, E>,
    rewrite: impl Fn(&mut BamRecord, &C) -> Result<bool, E> + Sync,
    write: impl FnOnce(
        &mut dyn Iterator<Item = Result<BamRecord, ReadsError>>,
        &dyn Fn() -> Result<(), E>,
    ) -> W,
) -> W {
    use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
    type Taken = Result<Box<[u8]>, Box<BamRecord>>;
    let work = |(batch, context): (Vec<Taken>, Arc<C>)| {
        let mut reads = Vec::with_capacity(batch.len());
        let worked = catch_unwind(AssertUnwindSafe(|| {
            for read in batch {
                let mut read = match read {
                    Ok(bytes) => (decoded(&bytes).map_err(Stop::Traversal)?)
                        .expect("a read looked at before"),
                    Err(read) => *read,
                };
                if rewrite(&mut read, &context).map_err(Stop::Refusal)? {
                    reads.push(read);
                }
            }
            Ok(())
        }));
        let stop = worked.unwrap_or_else(|panic| Err(Stop::Panic(panic))).err();
        Rewritten { reads, stop }
    };
    let threads = crate::in_order::threads();
    let most = if threads <= 1 { 1 } else { 2 * threads };
    crate::in_order::with_pool(threads, work, |pool| {
        let mut reads = reads;
        let mut held = Some(Arc::new(first));
        // The read that waits for its own context, and what ended the reading.
        let mut waiting = None;
        let (mut ended, mut end) = (false, None);
        let mut asked = VecDeque::new();
        let mut rewritten: VecDeque<Rewritten<E>> = VecDeque::new();
        let mut given = Vec::new().into_iter();
        let mut stop = None;
        let refused = RefCell::new(None);
        let mut records = std::iter::from_fn(|| loop {
            if let Some(read) = given.next() {
                return Some(Ok(read));
            }
            match stop.take() {
                Some(Stop::Traversal(error)) => return Some(Err(error)),
                Some(Stop::Refusal(error)) => {
                    *refused.borrow_mut() = Some(error);
                    return Some(Ok(BamRecord::default()));
                }
                Some(Stop::Panic(panic)) => resume_unwind(panic),
                None => {}
            }
            while !ended && asked.len() + rewritten.len() < most {
                let (mut batch, mut bytes) = (Vec::new(), 0);
                let read = catch_unwind(AssertUnwindSafe(|| {
                    while batch.len() < BATCH && bytes < BATCH_BASES {
                        let read: AsRead = match waiting.take().map(Ok).or_else(|| reads.next()) {
                            Some(read) => read.map_err(Stop::Traversal)?,
                            None => return Ok(false),
                        };
                        let looked_at: &BamRecord = read.borrow();
                        if changes(looked_at, held.as_ref().expect("one is held")) {
                            if !batch.is_empty() {
                                waiting = Some(read);
                                return Ok(true);
                            }
                            rewritten.extend(asked.drain(..).map(|ticket| pool.take(ticket)));
                            held = None;
                            held = Some(Arc::new(context(looked_at).map_err(Stop::Refusal)?));
                        }
                        let read = read.into_parts();
                        bytes += match &read {
                            Ok(bytes) => bytes.len(),
                            Err(read) => 2 * read.read_bases.len(),
                        };
                        batch.push(read);
                    }
                    Ok(true)
                }));
                match read.unwrap_or_else(|panic| Err(Stop::Panic(panic))) {
                    Ok(more) => ended = !more,
                    Err(stop) => (ended, end) = (true, Some(stop)),
                }
                if let (false, Some(held)) = (batch.is_empty(), &held) {
                    asked.push_back(pool.put((batch, held.clone())));
                }
            }
            let next = (rewritten.pop_front())
                .or_else(|| asked.pop_front().map(|ticket| pool.take(ticket)));
            match next {
                Some(next) => (given, stop) = (next.reads.into_iter(), next.stop),
                None => stop = Some(end.take()?),
            }
        });
        write(&mut records, &|| {
            refused.borrow_mut().take().map_or(Ok(()), Err)
        })
    })
}

/// What came of [`write_bam_file`] over reads that a tool may have refused one of. The writer's own
/// error is about a read before the one refused, which is why it is told apart by [`refused`].
pub fn rewritten<E>(
    written: Result<Result<Written, std::io::Error>, ReadsError>,
    refusal: Option<E>,
) -> Result<Written, RewriteError<E>> {
    match (written, refusal) {
        (Err(stopped), Some(error)) if stopped == refused() => Err(RewriteError::Refusal(error)),
        (Err(error), _) => Err(RewriteError::Traversal(error)),
        (Ok(Err(error)), _) => Err(RewriteError::Io(error)),
        (Ok(Ok(written)), _) => Ok(written),
    }
}

/// What stops the writer when a tool refuses a read, whose refusal is kept beside: no record is
/// malformed without a word.
pub fn refused() -> ReadsError {
    ReadsError::Malformed(String::new())
}

/// Why a read-at-a-time rewrite stopped: the traversal refused a read, the tool's own `apply`
/// refused one, or the file could not be written.
#[derive(Debug)]
pub enum RewriteError<E> {
    Traversal(ReadsError),
    Refusal(E),
    Io(std::io::Error),
}

/// Whether htsjdk's writer indexes a BAM with this header: `SAMFileWriterFactory.initializeBAMWriter`
/// indexes only a writer whose sort order is `coordinate`, whatever was asked, so a queryname or
/// unsorted BAM gets no `.bai`.
pub fn indexes(header: &SamHeader) -> bool {
    header.attributes.get("SO") == Some("coordinate")
}

/// The bytes on their way to the file, hashed as they pass.
struct Md5Writer<W> {
    inner: W,
    md5: Option<md5::Md5>,
}

impl<W: std::io::Write> std::io::Write for Md5Writer<W> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let written = self.inner.write(bytes)?;
        if let Some(md5) = &mut self.md5 {
            md5::Digest::update(md5, &bytes[..written]);
        }
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read_walker::traverse_undecoded;

    fn reads() -> Vec<BamRecord> {
        (0..3)
            .map(|i| BamRecord {
                read_name: format!("r{i}"),
                flags: 0x4 | 0x400,
                ..BamRecord::default()
            })
            .collect()
    }

    /// The reads that tie are told apart by their length, which no order looks at.
    #[test]
    fn a_sort_to_disk_is_the_one_in_memory_whatever_the_header_says() {
        let places = [("b", 5), ("a", 9), ("b", 5), ("a", 5), ("c", 1), ("a", 9)];
        let reads: Vec<BamRecord> = (1..)
            .zip(places)
            .map(|(length, (name, start))| BamRecord {
                read_name: name.to_string(),
                reference_index: 0,
                alignment_start: start,
                read_bases: vec![b'A'; length],
                base_qualities: vec![30; length],
                ..BamRecord::default()
            })
            .collect();
        let lengths = |reads: Vec<BamRecord>| -> Vec<usize> {
            reads.iter().map(|read| read.read_bases.len()).collect()
        };
        for (order, expected) in [
            ("coordinate", [5, 4, 1, 3, 2, 6]),
            ("queryname", [2, 4, 6, 1, 3, 5]),
            ("unsorted", [1, 2, 3, 4, 5, 6]),
        ] {
            let mut header = SamHeader::default();
            header.set_sort_order(order);
            let mut held = reads.clone();
            sort_as_written(&header, &mut held);
            assert_eq!(lengths(held), expected, "{order}");
            let given = reads.iter().cloned().map(Ok);
            let sorted = sorted_as_written(&header, given, &std::env::temp_dir()).unwrap();
            assert_eq!(lengths(sorted.map(Result::unwrap).collect()), expected);
        }
    }

    #[test]
    fn a_rewrite_writes_what_the_whole_traversal_wrote() {
        let header = SamHeader::default();
        let mut expected = reads();
        for read in &mut expected {
            read.flags &= !0x400;
        }
        let (whole, _) =
            write_records_with(&header, &expected, false, 2, htsjdk_bgzf::Deflater::Jdk).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        let written = rewrite_to::<()>(
            &path,
            &header,
            reads().into_iter().map(Ok),
            |read| {
                read.flags &= !0x400;
                Ok(())
            },
            false,
            2,
            htsjdk_bgzf::Deflater::Jdk,
            true,
        )
        .unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), whole);
        assert_eq!(written.md5, Some(crate::gather_bam_files::md5_file(&whole)));
    }

    #[test]
    fn a_refusal_partway_leaves_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        let mut seen = 0;
        let result = rewrite_to(
            &path,
            &SamHeader::default(),
            reads().into_iter().map(Ok),
            |_| {
                seen += 1;
                if seen == 2 {
                    Err("refused")
                } else {
                    Ok(())
                }
            },
            false,
            2,
            htsjdk_bgzf::Deflater::Jdk,
            true,
        );
        assert!(matches!(result, Err(RewriteError::Refusal("refused"))));
        assert!(!path.exists());
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
    }

    #[test]
    fn a_dropped_read_is_not_written() {
        let header = SamHeader::default();
        let kept: Vec<BamRecord> = reads()
            .into_iter()
            .filter(|r| r.read_name != "r1")
            .collect();
        let (whole, _) =
            write_records_with(&header, &kept, false, 2, htsjdk_bgzf::Deflater::Jdk).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        rewrite_some_to::<()>(
            &path,
            &header,
            reads().into_iter().map(Ok),
            |read| Ok(read.read_name != "r1"),
            false,
            2,
            htsjdk_bgzf::Deflater::Jdk,
            true,
        )
        .unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), whole);
    }

    #[test]
    fn only_a_coordinate_sorted_bam_is_indexed() {
        let mut header = SamHeader::new();
        header.set_sort_order("queryname");
        assert!(write_records(&header, &[], true).unwrap().1.is_none());
        header.set_sort_order("coordinate");
        assert!(write_records(&header, &[], true).unwrap().1.is_some());
        assert!(write_records(&header, &[], false).unwrap().1.is_none());
    }

    #[test]
    fn a_record_that_cannot_be_written_is_refused_before_a_later_refusal() {
        let unwritable = BamRecord {
            read_name: "r".repeat(300),
            ..BamRecord::default()
        };
        let refuses_last = |records: Vec<BamRecord>| {
            let dir = tempfile::tempdir().unwrap();
            let count = records.len();
            let mut seen = 0;
            rewrite_to(
                &dir.path().join("out.bam"),
                &SamHeader::default(),
                records.into_iter().map(Ok),
                |_| {
                    seen += 1;
                    if seen == count {
                        Err("refused")
                    } else {
                        Ok(())
                    }
                },
                false,
                2,
                htsjdk_bgzf::Deflater::Jdk,
                false,
            )
        };
        assert!(matches!(
            refuses_last(reads()),
            Err(RewriteError::Refusal("refused"))
        ));
        for after in [1, 5 * BATCH] {
            let mut records = vec![unwritable.clone()];
            records.resize(1 + after, BamRecord::default());
            assert!(matches!(
                refuses_last(records),
                Err(RewriteError::Traversal(ReadsError::Thrown { message, .. }))
                    if message == "Value (301) to large to be written as ubyte."
            ));
        }
    }

    #[test]
    fn a_bam_of_many_batches_is_the_one_a_single_writer_makes() {
        let mut header = SamHeader::new();
        header.set_sort_order("coordinate");
        let records: Vec<BamRecord> = (0..3 * BATCH + 7)
            .map(|i| BamRecord {
                read_name: format!("r{i}"),
                flags: 4,
                read_bases: vec![b'A'; if i % 1000 == 0 { BATCH_BASES } else { 50 }],
                ..BamRecord::default()
            })
            .collect();
        let deflater = htsjdk_bgzf::Deflater::Jdk;
        let (bam, bai) = write_records_with(&header, &records, true, 1, deflater).unwrap();
        let mut writer = BamWriter::with_compression(Vec::new(), &header, 1, deflater)
            .unwrap()
            .with_index();
        for record in &records {
            writer.write(record).unwrap();
        }
        let (expected, expected_bai) = writer.finish_with_index().unwrap();
        assert!(bam == expected && bai == Some(expected_bai));
    }

    fn header() -> SamHeader {
        let mut header = SamHeader::new();
        header.set_sort_order("coordinate");
        header.sequences = [("a", 1_000_000), ("b", 1_000), ("long", 600_000_000)]
            .map(|(name, length)| htsjdk_bam::header::SequenceRecord::new(name, length))
            .to_vec();
        header
    }

    /// Read `i`, of 10 bases, at a place or at none.
    fn read(i: usize, reference_index: i32, alignment_start: i32) -> Vec<u8> {
        let cigar = [10 << 4];
        let cigar = &cigar[..usize::from(alignment_start > 0)];
        let mut bytes = Vec::new();
        BamRecord {
            read_name: format!("r{i}"),
            flags: [0x100, 0x400, 0, 0, 0, 0, 0][i % 7] | u16::from(cigar.is_empty()) << 2,
            mapping_quality: if i.is_multiple_of(50) { 7 } else { 60 },
            reference_index,
            alignment_start,
            cigar: htsjdk_bam::Cigar::decode(cigar).unwrap(),
            read_bases: b"ACGTACGTAC".to_vec(),
            base_qualities: vec![30; 10],
            ..BamRecord::default()
        }
        .encode_with_bin_into(0, &mut bytes)
        .unwrap();
        bytes.extend_from_slice(b"XSi\x05\0\0\0RGZg1\0NMC\0");
        let length = bytes.len() as i32 - 4;
        bytes[..4].copy_from_slice(&length.to_le_bytes());
        bytes
    }

    /// The BAM of these reads. It is not compressed: a damaged read leaves the others where the
    /// index of the BAM without the damage says that they are.
    fn bam(reads: &[Vec<u8>]) -> Vec<u8> {
        use std::io::Write;
        let empty = write_records_with(&header(), &[], false, 0, htsjdk_bgzf::Deflater::Jdk);
        let start = gatk_engine::bgzf::decompress_all(&empty.unwrap().0).unwrap();
        let mut bgzf = BgzfWriter::with_deflater(Vec::new(), 0, htsjdk_bgzf::Deflater::Jdk);
        bgzf.write_all(&start).unwrap();
        bgzf.write_all(&reads.concat()).unwrap();
        bgzf.into_inner().unwrap()
    }

    /// What a tool makes of a source that unmarks the reads, but for those of mapping quality 7 which
    /// it rewrites until it refuses the `refused`th: read by read, with the others copied, and by
    /// batches.
    #[allow(clippy::type_complexity)]
    fn written_and_copied(
        source: &ReadsDataSource,
        intervals: &[SimpleInterval],
        lean: bool,
        create_index: bool,
        refused: usize,
    ) -> [Result<(Vec<u8>, Option<Vec<u8>>), String>; 3] {
        const GROUP: &[[u8; 2]] = &[*b"RG"];
        let header = source.header();
        let filter = |read: &BamRecord| read.flags & 0x100 == 0;
        let as_is = |read: &BamRecord| (read.mapping_quality != 7).then_some(read.flags & !0x400);
        let deflater = htsjdk_bgzf::Deflater::Jdk;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        // The batches are not rewritten in order, so they know the read to refuse by its name.
        let the_refused = RefCell::new(None);
        let identity = |read: &BamRecord| {
            let place = (read.reference_index, read.alignment_start);
            (place, read.read_name.clone())
        };
        ["one by one", "copied", "by batches"].map(|way| {
            let mut seen = 0;
            let rewrite = |read: &mut BamRecord| {
                if let Some(flags) = as_is(read) {
                    read.flags = flags;
                    return Ok(());
                }
                seen += 1;
                read.mapping_quality = 8;
                if seen == refused {
                    *the_refused.borrow_mut() = Some(identity(read));
                    Err("the tool's")
                } else {
                    Ok(())
                }
            };
            let write = || match way {
                "by batches" => {
                    let known = the_refused.borrow().clone();
                    traverse_undecoded(source, intervals, lean.then_some(GROUP), filter)
                        .map_err(RewriteError::Traversal)
                        .and_then(|reads| {
                            rewrite_batches_to(
                                &path,
                                header,
                                reads,
                                |read| {
                                    if let Some(flags) = as_is(read) {
                                        read.flags = flags;
                                    } else if known.as_ref() == Some(&identity(read)) {
                                        return Err("the tool's");
                                    } else {
                                        read.mapping_quality = 8;
                                    }
                                    Ok(true)
                                },
                                create_index,
                                1,
                                deflater,
                                true,
                            )
                        })
                }
                "copied" => copy_to(
                    &path,
                    header,
                    source,
                    intervals,
                    &filter,
                    lean.then_some(GROUP),
                    as_is,
                    rewrite,
                    create_index,
                    1,
                    deflater,
                    true,
                ),
                _ => traverse_iter(source, intervals, false, &filter)
                    .map_err(RewriteError::Traversal)
                    .and_then(|reads| {
                        rewrite_to(
                            &path,
                            header,
                            reads,
                            rewrite,
                            create_index,
                            1,
                            deflater,
                            true,
                        )
                    }),
            };
            // What unwinds as `java_exception::throw` does is a refusal as well.
            let written = crate::main_entry::Thrown::catch(|| Ok(write()));
            let written = written.map_err(|thrown| format!("{thrown:?}"))?;
            let written = written.map_err(|error| format!("{error:?}"))?;
            let bam = std::fs::read(&path).unwrap();
            assert_eq!(written.md5, Some(crate::gather_bam_files::md5_file(&bam)));
            std::fs::remove_file(&path).unwrap();
            Ok((bam, written.index))
        })
    }

    #[test]
    fn a_read_copied_is_the_read_written() {
        let mut reads: Vec<Vec<u8>> = (0..12_000).map(|i| read(i, 0, 10 * i as i32 + 1)).collect();
        reads.extend((0..90).map(|i| read(i, 1, 10 * i as i32 + 1)));
        // On a reference too long for a bin, and of no place.
        reads.extend((0..90).map(|i| read(i, 2, 10 * i as i32 + 1)));
        reads.extend((0..90).map(|i| read(i, -1, 0)));
        let whole = bam(&reads);
        let bai = htsjdk_bam::build_bam_index(&whole).unwrap();
        let path = std::path::Path::new("in.bam");
        let interval = |contig: &str, start, end| SimpleInterval {
            contig: contig.to_string(),
            start,
            end,
        };
        let some = [
            interval("a", 10_001, 40_000),
            interval("a", 90_001, 90_100),
            interval("b", 500, 700),
        ];
        let mut answers = std::collections::BTreeSet::new();
        // Each with one of the reads that it rewrites: the third, or the only one of no place.
        for (intervals, unmapped, rewritten) in [
            (&[][..], false, 150),
            (&some, false, 1_150),
            (&some, true, 1_150),
            (&[], true, 12_230),
        ] {
            let damages = (0..5).flat_map(|after| [0, 1, 2].map(|part| (rewritten + after, part)));
            for damage in [None].into_iter().chain(damages.map(Some)) {
                let mut reads = reads.clone();
                if let Some((at, part)) = damage {
                    // Its reference, the length of its name, or the type of its last tag.
                    let at = &mut reads[at];
                    let part = [4, 12, at.len() - 2][part];
                    at[part] = b'q';
                }
                let mut source = ReadsDataSource::from_bam_bytes(path, &bam(&reads)).unwrap();
                source.load_index_bytes(&bai).unwrap();
                source.set_traverse_unmapped(unmapped);
                for (lean, refused) in [(true, 0), (false, 0), (true, 1), (true, 3), (false, 3)] {
                    let [written, copied, batched] =
                        written_and_copied(&source, intervals, lean, refused != 1, refused);
                    assert!(
                        written == copied,
                        "{intervals:?} {unmapped} {damage:?} {lean} {refused}: {:?} {:?}",
                        written.as_ref().map(|(bam, _)| bam.len()),
                        copied.as_ref().map(|(bam, _)| bam.len())
                    );
                    assert!(
                        written == batched,
                        "{intervals:?} {unmapped} {damage:?} {lean} {refused}: {:?} {:?}",
                        written.as_ref().map(|(bam, _)| bam.len()),
                        batched.as_ref().map(|(bam, _)| bam.len())
                    );
                    answers.insert(written.map_or_else(|error| error, |_| String::new()));
                }
            }
        }
        // All of it, the tool's refusal, and at least one of the reader's.
        assert!(answers.contains(""), "{answers:?}");
        assert!(answers.contains("Refusal(\"the tool's\")"), "{answers:?}");
        assert!(answers.len() > 2, "{answers:?}");
    }

    #[test]
    fn a_read_that_cannot_be_copied_is_refused_as_one_written() {
        let far = 536_870_913;
        let not_indexed = "Exception when processing alignment for BAM index";
        for (place, indexed, words) in [
            // Before the read that it follows, too far for the bin of a record, and for an index.
            ((0, 1), true, "Alignments added out of order"),
            ((1, far), false, "Read position too high for BAI bin"),
            ((1, far), true, not_indexed),
            ((2, far), true, not_indexed),
            ((1, 200_000), true, not_indexed),
        ] {
            for at in [40, 6_000] {
                let mut reads: Vec<Vec<u8>> = (0..at).map(|i| read(i, 0, 5 + i as i32)).collect();
                reads.push(read(1, place.0, place.1));
                // The tool refuses the next of those that follow it, and the reader what ends them.
                let refused = 1 + (0..at).filter(|i| i % 50 == 0 && i % 7 != 0).count();
                for after in [None, Some(0), Some(1), Some(5_000)] {
                    let mut reads = reads.clone();
                    if let Some(after) = after {
                        reads.resize(at + 1 + after, read(50, 2, far));
                        reads.push(vec![1, 0, 0, 0]);
                    }
                    let path = std::path::Path::new("in.bam");
                    let source = ReadsDataSource::from_bam_bytes(path, &bam(&reads)).unwrap();
                    for lean in [false, true] {
                        let [written, copied, batched] =
                            written_and_copied(&source, &[], lean, indexed, refused);
                        assert_eq!(written, copied, "{place:?} {at} {after:?} {lean}");
                        assert_eq!(written, batched, "{place:?} {at} {after:?} {lean}");
                        // The reader has not handed it out when it refuses the one after it.
                        let error = written.unwrap_err();
                        assert_eq!(error.contains(words), after != Some(0), "{error}");
                    }
                }
            }
        }
    }

    /// A read waits for its contig's context until those of the one before are done with theirs, and
    /// of two that stop the run on two threads the first in the file does.
    #[test]
    fn batches_keep_one_context_and_stop_at_the_first_read_that_stops_them() {
        use std::sync::atomic::{AtomicI32, Ordering};
        static ALIVE: AtomicI32 = AtomicI32::new(0);
        struct Contig(i32);
        impl Contig {
            fn new(index: i32) -> Self {
                assert_eq!(ALIVE.fetch_add(1, Ordering::SeqCst), 0);
                Contig(index)
            }
        }
        impl Drop for Contig {
            fn drop(&mut self) {
                ALIVE.fetch_sub(1, Ordering::SeqCst);
            }
        }
        let reads = |contig: i32| (0..5_000).map(move |i| read(i, contig, 10 + i as i32));
        let whole = bam(&reads(0).chain(reads(1)).chain(reads(2)).collect::<Vec<_>>());
        let source = ReadsDataSource::from_bam_bytes("in.bam".as_ref(), &whole).unwrap();
        let run = |refused: (i32, i32), thrown: (i32, i32), no_context: i32| {
            crate::main_entry::Thrown::catch(|| {
                let reads = traverse_undecoded(&source, &[], None, |_| true).unwrap();
                Ok(in_batches(
                    reads,
                    Contig::new(-1),
                    |read, contig| read.reference_index != contig.0,
                    |read| match read.reference_index == no_context {
                        true => Err("no contig"),
                        false => Ok(Contig::new(read.reference_index)),
                    },
                    |read, contig| {
                        assert_eq!(read.reference_index, contig.0);
                        let place = (read.reference_index, read.alignment_start);
                        if place == thrown {
                            gatk_engine::java_exception::throw("thrown", String::new());
                        }
                        match place == refused {
                            true => Err("refused"),
                            false => Ok(read.flags & 0x400 == 0),
                        }
                    },
                    |records, refusal| {
                        let mut count = 0;
                        for record in records {
                            record.unwrap();
                            refusal().map_err(|error| (error, count))?;
                            count += 1;
                        }
                        Ok(count)
                    },
                ))
            })
            .map_err(|thrown| thrown.exception)
        };
        let none = (9, 9);
        // One in seven is marked a duplicate, and dropped.
        let kept = |reads: usize| (0..reads).filter(|i| i % 7 != 1).count();
        assert_eq!(run(none, none, 9), Ok(Ok(3 * kept(5_000))));
        assert_eq!(run((0, 4_010), none, 1), Ok(Err(("refused", kept(4_000)))));
        assert_eq!(run((2, 10), none, 1), Ok(Err(("no contig", kept(5_000)))));
        assert_eq!(
            run((0, 4_010), (0, 4_011), 9),
            Ok(Err(("refused", kept(4_000))))
        );
        assert_eq!(run((0, 4_010), (0, 4_009), 9), Err("thrown"));
        assert_eq!(run((0, 4_010), (0, 12), 9), Err("thrown"));
        assert_eq!(ALIVE.load(Ordering::SeqCst), 0);
    }

    /// The damaged BAMs whose refusals are measured on GATK, and the whole ones beside them.
    #[test]
    fn the_bams_of_the_read_inputs_are_copied_as_they_are_written() {
        let inputs = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tools/argument-conformance/read_inputs");
        let mut compared = 0;
        for input in std::fs::read_dir(inputs).unwrap() {
            let input = input.unwrap().path();
            // The bytes that only a copy keeps are in this one.
            if input.extension().is_none_or(|kind| kind != "bam")
                || input.ends_with("odd_bytes.bam")
            {
                continue;
            }
            let Ok(source) = ReadsDataSource::open_unindexed(&input) else {
                continue;
            };
            for lean in [false, true] {
                let [written, copied, batched] = written_and_copied(&source, &[], lean, false, 0);
                assert!(written == copied, "{} {lean}", input.display());
                assert!(written == batched, "{} {lean}", input.display());
            }
            compared += 1;
        }
        assert!(compared > 10, "{compared}");
    }
}
