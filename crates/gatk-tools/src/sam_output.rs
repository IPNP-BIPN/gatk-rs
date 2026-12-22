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

use std::cmp::Ordering;

use gatk_engine::reads::ReadsError;
use htsjdk_bam::header::{ProgramRecord, SamHeader};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::writer::BamWriter;

use gatk_engine::interval::SimpleInterval;

use crate::external_sort::{ExternalSorter, SortedRead};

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
pub fn sorted_as_written(
    header: &SamHeader,
    mut records: impl Iterator<Item = Result<BamRecord, ReadsError>>,
) -> Result<impl Iterator<Item = Result<BamRecord, ReadsError>>, ReadsError> {
    let io = |error: std::io::Error| ReadsError::Io(error.to_string());
    let mut sorter = sorter_as_written(header, &std::env::temp_dir());
    records.try_for_each(|record| sorter.push(SortedRead::new(record?)).map_err(io))?;
    let sorted = sorter.finish().map_err(io)?;
    Ok(sorted.map(move |read| read.map(SortedRead::into_record).map_err(io)))
}

/// What a sort of reads holds in memory.
const SORT_BUDGET: usize = 128 << 20;

/// `SAMSortOrderChecker` over the reads a writer is told are sorted, which refuses the first that
/// comes before the one it follows.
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
                _ => Previous::Unchecked,
            },
        }
    }

    pub fn check(&mut self, record: &BamRecord) -> Result<(), ReadsError> {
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
                let contig = usize::try_from(record.reference_index)
                    .ok()
                    .and_then(|index| self.header.sequences.get(index))
                    .map_or("*", |sequence| sequence.name.as_str());
                ("coordinate", format!("{contig}:{}", record.alignment_start))
            }
            Previous::Name(name) => {
                if htsjdk_bam::query_name::compare_read_names(name, &record.read_name).is_le() {
                    name.clone_from(&record.read_name);
                    return Ok(());
                }
                ("queryname", record.read_name.clone())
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
    use std::sync::mpsc;
    let create_index = create_index && indexes(header);
    let (to_writer, batches) = mpsc::sync_channel::<Vec<BamRecord>>(2);
    // Written batches come back, so that the records are freed by the thread that made them.
    let (to_refill, written) = mpsc::channel::<Vec<BamRecord>>();
    std::thread::scope(|scope| {
        let writing = scope.spawn(move || {
            let mut writer = BamWriter::with_compression(out, header, level, deflater)
                .map_err(|e| ReadsError::Io(e.to_string()))?;
            if create_index {
                writer = writer.with_index();
            }
            for batch in batches {
                for record in &batch {
                    writer
                        .write(record)
                        .map_err(|e| ReadsError::Malformed(format!("{e:?}")))?;
                }
                // Refused only once the records are all made.
                let _ = to_refill.send(batch);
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
        });

        let mut refusal = None;
        let (mut batch, mut bases) = (Vec::new(), 0);
        for record in records {
            match record {
                Ok(record) => {
                    bases += record.read_bases.len();
                    batch.push(record);
                }
                Err(error) => {
                    refusal = Some(error);
                    break;
                }
            }
            if batch.len() == BATCH || bases >= BATCH_BASES {
                let mut next = written.try_recv().unwrap_or_default();
                next.clear();
                bases = 0;
                if to_writer.send(std::mem::replace(&mut batch, next)).is_err() {
                    // The writer has stopped, and says why below.
                    break;
                }
            }
        }
        if !batch.is_empty() {
            let _ = to_writer.send(batch);
        }
        drop(to_writer);
        // The writer's error first: it is about a record that came before the refusal.
        let written = writing
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
        refusal.map_or(Ok(written), Err)
    })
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
    out.write_all(header.encode().as_bytes()).map_err(io)?;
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
        line.push('\n');
        out.write_all(line.as_bytes()).map_err(io)?;
    }
    Ok(out)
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
    let written = write_file(path, |out| {
        let out = Md5Writer {
            inner: out,
            // Hashing every byte costs as much as a tenth of the deflate, so only when asked.
            md5: md5.then(<md5::Md5 as md5::Digest>::new),
        };
        let (out, index) = if path.extension().is_some_and(|extension| extension == "sam") {
            (write_text(out, header, records)?, None)
        } else {
            write_stream(out, header, records, create_index, level, deflater)?
        };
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

/// `write` given a stream to `path` through a scratch file, put in place only once `write` has
/// succeeded. A refusal from `write` leaves `path` as it was; an error of the file's own is the
/// inner one. A device or a pipe has nothing to keep, and is written as the bytes come.
pub fn write_file<T, E>(
    path: &std::path::Path,
    write: impl FnOnce(&mut (dyn std::io::Write + Send)) -> Result<T, E>,
) -> Result<Result<T, std::io::Error>, E> {
    use crate::output_file::{open, special, Scratch};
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
        .and_then(|()| scratch.map_or(Ok(()), |scratch| scratch.put_in_place(path)));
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
            let sorted = sorted_as_written(&header, reads.iter().cloned().map(Ok)).unwrap();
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
                Err(RewriteError::Traversal(ReadsError::Malformed(error))) if error.contains("ReadNameTooLong")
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
}
