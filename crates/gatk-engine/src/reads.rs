//! Ported from `org.broadinstitute.hellbender.engine.ReadsPathDataSource` and
//! `utils.iterators.SamReaderQueryingIterator` (GATK 4.6.2.0), over htsjdk's
//! `BAMFileReader.createIndexIterator`, `BAMQueryMultipleIntervalsIteratorFilter`,
//! `QueryInterval.optimizeIntervals` and `Chunk.optimizeChunkList` (htsjdk 4.2.0).
//!
//! # Why an interval query is not "the reads that overlap the interval"
//!
//! The index says which *blocks* to read, and a filter says which records to keep. The filter is
//! the part with the decisions, and three of them are invisible from the outside:
//!
//!  * **It is stateful and single-pass.** `intervalIndex` only ever advances. An interval the
//!    scan has walked past can never match again, and once every interval is behind the current
//!    record the iteration *stops* rather than continuing to the end of the file. On a
//!    coordinate-sorted BAM that is an optimisation; on any other order it silently truncates.
//!  * **Unmapped reads that carry their mate's position are kept.** Their end would otherwise be
//!    `getAlignmentEnd()`, which is `0` for an unmapped record, so every one of them would sort
//!    before every interval and be dropped. The filter special-cases them to `end = start`.
//!  * **A mapped record with an empty cigar ends before it starts.** `getAlignmentEnd()` is
//!    `start + referenceLength - 1`, and a `*` cigar has reference length zero, so `end` is
//!    `start - 1` and the record fails `alignmentEnd < interval.start` for an interval that
//!    begins exactly at its start.
//!
//! Above that, GATK converts each `SimpleInterval` through the *reads* sequence dictionary and
//! runs `QueryInterval.optimizeIntervals`, which sorts and merges not only overlapping intervals
//! but **abutting** ones. Two adjacent intervals become one, so a record spanning the join is
//! returned once rather than twice, and the count of returned reads is not the sum of the
//! per-interval counts.
//!
//! # What is a dependency and what is a port
//!
//! The `.bai` bytes are parsed by [`htsjdk_bam::index::read_bai`], under the rule in
//! `docs/a-library-first-and-gatks-rules-on-top.md`: a bin's chunk list is what the format
//! says it is. Everything that decides *which records come back* is ported here: `regionToBins`,
//! the linear-index minimum offset, `optimizeChunkList`, the interval optimisation and the
//! record filter. Records are decompressed by `htsjdk-bgzf` and decoded by `htsjdk-bam`, which
//! are this programme's own ports, because what a record *is* is htsjdk's decision.

use std::borrow::Borrow;
use std::collections::VecDeque;
use std::io::{BufReader, Read};
use std::path::Path;
use std::rc::Rc;
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::Arc;
use std::thread::JoinHandle;

use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::reader::BamReader;
use htsjdk_bam::record::{cg_tag, is_sentinel_cigar, BamRecord, DecodeError, MAX_CIGAR_OPERATORS};
use htsjdk_bam::tag::TagValue;
use htsjdk_bgzf::read::BgzfReader;
use htsjdk_bgzf::vfp;

use crate::interval::SimpleInterval;
use crate::java_exception::{throw, JavaException};
use crate::lean_record::{self, AsRead, Lean};

/// `BAMFileConstants.FIXED_BLOCK_SIZE`: the part of a record before its name.
const FIXED_BLOCK_SIZE: usize = 32;

/// What a query refuses to answer, rather than answering wrongly.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ReadsError {
    /// `IntervalUtils.convertSimpleIntervalToQueryInterval`: the contig is not in the reads
    /// sequence dictionary. A `UserException` there, not a silently empty result.
    ContigNotInDictionary(String),
    /// The BAM, or its index, could not be read at all.
    Io(String),
    /// The bytes are not a BAM, or a record does not decode.
    Malformed(String),
    /// A record's length was read and the bytes it promises are not there.
    ///
    /// `BinaryCodec.readBytes` reads until it has the length it was asked for and raises
    /// `RuntimeEOFException` when the stream ends first, counting both numbers. It is reached by
    /// seeking to an offset that is not a record boundary, which is what an index built for a
    /// DIFFERENT file does: the four bytes there read as a length of over a gigabyte and the file
    /// has a few hundred left. The reference names the file it was reading, so this carries it.
    PrematureEof {
        expected: i64,
        received: usize,
        file: String,
    },
}

/// `htsjdk.samtools.QueryInterval`: a reference *index*, not a name, and a 1-based closed span.
///
/// `end <= 0` means "to the end of the contig", which is why the comparison operators below
/// cannot simply compare the numbers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct QueryInterval {
    pub reference_index: i32,
    pub start: i32,
    pub end: i32,
}

impl QueryInterval {
    /// `QueryInterval.compareTo`, including its treatment of `end == 0` as the largest end.
    ///
    /// Written out rather than derived because `end == 0` sorts *after* every other end on the
    /// same start, which no ordinary numeric ordering gives.
    pub fn compare(&self, other: &QueryInterval) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        match self.reference_index.cmp(&other.reference_index) {
            Ordering::Equal => {}
            other => return other,
        }
        match self.start.cmp(&other.start) {
            Ordering::Equal => {}
            other => return other,
        }
        if self.end == other.end {
            Ordering::Equal
        } else if self.end == 0 {
            Ordering::Greater
        } else if other.end == 0 {
            Ordering::Less
        } else {
            self.end.cmp(&other.end)
        }
    }

    /// `QueryInterval.endsAtStartOf`: abutting, which counts as mergeable.
    pub fn ends_at_start_of(&self, other: &QueryInterval) -> bool {
        self.reference_index == other.reference_index && self.end + 1 == other.start
    }

    /// `QueryInterval.overlaps`, with `end == 0` standing for `Integer.MAX_VALUE`.
    pub fn overlaps(&self, other: &QueryInterval) -> bool {
        if self.reference_index != other.reference_index {
            return false;
        }
        let this_end = if self.end == 0 { i32::MAX } else { self.end };
        let other_end = if other.end == 0 { i32::MAX } else { other.end };
        // CoordMath.overlaps
        (self.start >= other.start && self.start <= other_end)
            || (other.start >= self.start && other.start <= this_end)
    }
}

/// `QueryInterval.optimizeIntervals`: sort, then merge overlapping **and abutting** intervals.
///
/// The abutting case is the one worth naming: `1:100-200` and `1:201-300` come back as
/// `1:100-300`, so a read crossing 200/201 is returned once. htsjdk's query API requires this to
/// have been done and asserts it, so it is not optional.
pub fn optimize_intervals(intervals: &[QueryInterval]) -> Vec<QueryInterval> {
    if intervals.is_empty() {
        return Vec::new();
    }
    let mut sorted = intervals.to_vec();
    sorted.sort_by(QueryInterval::compare);

    let mut unique: Vec<QueryInterval> = Vec::new();
    let mut previous = sorted[0];
    for next in &sorted[1..] {
        if previous.ends_at_start_of(next) || previous.overlaps(next) {
            // A zero end on either side swallows the other: it already runs to the contig's end.
            let new_end = if previous.end == 0 || next.end == 0 {
                0
            } else {
                previous.end.max(next.end)
            };
            previous = QueryInterval {
                reference_index: previous.reference_index,
                start: previous.start,
                end: new_end,
            };
        } else {
            unique.push(previous);
            previous = *next;
        }
    }
    unique.push(previous);
    unique
}

/// `IntervalUtils.convertSimpleIntervalToQueryInterval`.
///
/// The dictionary is the **reads'** dictionary, so an interval naming a contig that exists in the
/// reference but not in the BAM header is a user error rather than an empty result.
pub fn convert_simple_interval_to_query_interval(
    interval: &SimpleInterval,
    header: &SamHeader,
) -> Result<QueryInterval, ReadsError> {
    let index = header
        .sequences
        .iter()
        .position(|s| s.name == interval.contig)
        .ok_or_else(|| ReadsError::ContigNotInDictionary(interval.contig.clone()))?;
    Ok(QueryInterval {
        reference_index: index as i32,
        start: interval.start,
        end: interval.end,
    })
}

/// `htsjdk.samtools.BAMIteratorFilter.IntervalComparison`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntervalComparison {
    /// The interval lies before the record: advance to the next interval.
    Before,
    /// The interval lies after the record: advance to the next record.
    After,
    Contained,
    Overlapping,
}

/// `BAMQueryMultipleIntervalsIteratorFilter.compareIntervalToRecord`.
///
/// The unmapped-with-a-position case is the reason this cannot be `interval.overlaps(read)`:
/// `getAlignmentEnd()` returns 0 for any record with the unmapped flag, so without the
/// special case every mate-placed unmapped read would compare `After` and never be returned.
pub fn compare_interval_to_record(
    interval: &QueryInterval,
    record: &BamRecord,
) -> IntervalComparison {
    let interval_end = if interval.end <= 0 {
        i32::MAX
    } else {
        interval.end
    };
    let alignment_end = if record.read_unmapped() && record.alignment_start != 0 {
        // Unmapped read at the coordinate of its mate.
        record.alignment_start
    } else {
        record.alignment_end()
    };

    if interval.reference_index < record.reference_index {
        IntervalComparison::Before
    } else if interval.reference_index > record.reference_index {
        IntervalComparison::After
    } else if interval_end < record.alignment_start {
        IntervalComparison::Before
    } else if alignment_end < interval.start {
        IntervalComparison::After
    } else if interval.start <= record.alignment_start && alignment_end <= interval_end {
        // CoordMath.encloses
        IntervalComparison::Contained
    } else {
        IntervalComparison::Overlapping
    }
}

/// `BAMIteratorFilter.FilteringIteratorState`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FilterState {
    MatchesFilter,
    ContinueIteration,
    StopIteration,
}

/// `BAMQueryMultipleIntervalsIteratorFilter`: stateful, and that is the point.
///
/// `interval_index` never goes backwards, and `StopIteration` ends the traversal outright.
pub struct IntervalFilter {
    intervals: Vec<QueryInterval>,
    contained: bool,
    interval_index: usize,
}

impl IntervalFilter {
    pub fn new(intervals: &[QueryInterval], contained: bool) -> Self {
        IntervalFilter {
            intervals: intervals.to_vec(),
            contained,
            interval_index: 0,
        }
    }

    /// The interval the next record is compared with first.
    fn wanted(&self) -> Option<&QueryInterval> {
        self.intervals.get(self.interval_index)
    }

    pub fn compare_to_filter(&mut self, record: &BamRecord) -> FilterState {
        while self.interval_index < self.intervals.len() {
            match compare_interval_to_record(&self.intervals[self.interval_index], record) {
                IntervalComparison::Before => self.interval_index += 1,
                IntervalComparison::After => return FilterState::ContinueIteration,
                IntervalComparison::Contained => return FilterState::MatchesFilter,
                IntervalComparison::Overlapping => {
                    return if self.contained {
                        FilterState::ContinueIteration
                    } else {
                        FilterState::MatchesFilter
                    };
                }
            }
        }
        FilterState::StopIteration
    }
}

/// `htsjdk.samtools.Chunk`: a half-open span of BGZF virtual file pointers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Chunk {
    pub start: u64,
    pub end: u64,
}

/// `Chunk.overlaps`, which is not the interval test it sounds like.
///
/// It sorts the pair first and then asks whether the earlier one's *end* is past the later
/// one's *start*, comparing block address then block offset. A virtual pointer is
/// `address << 16 | offset`, so that comparison is the pointers' numeric order.
fn chunks_overlap(a: &Chunk, b: &Chunk) -> bool {
    let order = (a.start, a.end).cmp(&(b.start, b.end));
    match order {
        std::cmp::Ordering::Equal => true,
        std::cmp::Ordering::Less => a.end > b.start,
        std::cmp::Ordering::Greater => b.end > a.start,
    }
}

/// `Chunk.isAdjacentTo`: the pointers *touch* exactly, end to start. Not "the same BGZF block",
/// which is what the comment about pointing directly at a block might suggest.
fn chunks_adjacent(a: &Chunk, b: &Chunk) -> bool {
    a.end == b.start || a.start == b.end
}

/// `Chunk.optimizeChunkList`.
///
/// Two rules, both htsjdk's: chunks ending at or before the linear index's minimum offset are
/// dropped, and chunks that overlap or exactly touch are coalesced into the running one.
pub fn optimize_chunk_list(chunks: &[Chunk], minimum_offset: u64) -> Vec<Chunk> {
    let mut sorted = chunks.to_vec();
    sorted.sort_by(|a, b| a.start.cmp(&b.start).then(a.end.cmp(&b.end)));

    let mut result: Vec<Chunk> = Vec::new();
    for chunk in sorted {
        if chunk.end <= minimum_offset {
            continue; // linear index optimisation
        }
        match result.last_mut() {
            None => result.push(chunk),
            Some(last) => {
                if !chunks_overlap(last, &chunk) && !chunks_adjacent(last, &chunk) {
                    result.push(chunk);
                } else if chunk.end > last.end {
                    last.end = chunk.end;
                }
            }
        }
    }
    result
}

/// `GenomicIndexUtil.regionToBins`: the bins that may hold a record overlapping `[start, stop]`.
///
/// 1-based inclusive in, and the ends are decremented before shifting, which htsjdk's own
/// comment calls "suspicious" and then keeps.
pub fn region_to_bins(start_pos: i32, end_pos: i32) -> Option<Vec<usize>> {
    const MAX_POS: i32 = 0x1FFF_FFFF;
    let start = if start_pos <= 0 {
        0
    } else {
        (start_pos - 1) & MAX_POS
    };
    let end = if end_pos <= 0 {
        MAX_POS
    } else {
        (end_pos - 1) & MAX_POS
    };
    if start > end {
        return None;
    }
    let mut bins = vec![0usize];
    for (offset, shift) in [(1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)] {
        for k in (offset + (start >> shift))..=(offset + (end >> shift)) {
            bins.push(k as usize);
        }
    }
    Some(bins)
}

/// `LinearIndex.getMinimumOffset`: the earliest virtual offset any record covering `start_pos`
/// can have. Out of range means no constraint, which is `0`.
pub fn minimum_offset(linear_index: &[u64], start_pos: i32) -> u64 {
    const BAM_LIDX_SHIFT: i32 = 14;
    let start = if start_pos <= 0 { 0 } else { start_pos - 1 };
    let bin = (start >> BAM_LIDX_SHIFT) as usize;
    linear_index.get(bin).copied().unwrap_or(0)
}

/// The compressed BAM where it lies, read a block at a time rather than held whole.
///
/// Positional reads (`pread`) rather than a seek and a read, so two cursors over one source, or two
/// threads, never move each other's position. Every read below asks for bytes `&data[at..]` would
/// have given, so what comes back is the same as when the file was a `Vec`. A clone is the same
/// open file, which an inflating thread reads from.
#[derive(Clone)]
struct CompressedFile {
    file: Arc<htsjdk_nio::Input>,
    len: u64,
}

/// What `BufReader` sits on: the file from a position, read forward.
struct At<'a> {
    file: &'a htsjdk_nio::Input,
    pos: u64,
}

impl Read for At<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        loop {
            match self.file.read_at(buf, self.pos) {
                Ok(read) => {
                    self.pos += read as u64;
                    return Ok(read);
                }
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
        }
    }
}

/// A block's worth twice over, so a header and its body are one read.
const READ_BUFFER: usize = 1 << 17;

impl CompressedFile {
    /// `std::fs::read`'s refusals, without its read: the open, then one byte, which is where a
    /// directory is refused.
    fn open(path: &Path) -> Result<CompressedFile, ReadsError> {
        let io = |error: std::io::Error| ReadsError::Io(error.to_string());
        let file = open_path(path).map_err(io)?;
        file.read_at(&mut [0u8; 1], 0).map_err(io)?;
        let len = file.len().map_err(io)?;
        Ok(CompressedFile {
            file: Arc::new(file),
            len,
        })
    }

    fn len(&self) -> u64 {
        self.len
    }

    /// The file from `address` on, as `&data[address..]` was.
    fn reader_at(&self, address: u64) -> BufReader<At<'_>> {
        BufReader::with_capacity(
            READ_BUFFER,
            At {
                file: &self.file,
                pos: address,
            },
        )
    }

    /// The blocks from `address` on, inflated in order.
    fn blocks_from(&self, address: u64) -> BgzfReader<BufReader<At<'_>>> {
        BgzfReader::new(self.reader_at(address))
    }

    /// `data.get(at..at + length)`.
    fn get(&self, at: u64, length: usize) -> Result<Option<Vec<u8>>, ReadsError> {
        match at.checked_add(length as u64) {
            Some(end) if end <= self.len => {}
            _ => return Ok(None),
        }
        let mut bytes = vec![0u8; length];
        self.file
            .read_exact_at(&mut bytes, at)
            .map_err(|error| ReadsError::Io(error.to_string()))?;
        Ok(Some(bytes))
    }
}

fn malformed(error: impl std::fmt::Debug) -> ReadsError {
    ReadsError::Malformed(format!("{error:?}"))
}

/// Where up to `count` blocks from `address` end, walking only frames `BgzfReader::next_block`
/// would accept: `address` itself where it cannot vouch for the first.
fn frames(compressed: &CompressedFile, address: u64, count: usize) -> Result<u64, ReadsError> {
    let mut end = address;
    for _ in 0..count {
        let Some(head) = compressed.get(end, 18)? else {
            break;
        };
        if head[..4] != [0x1f, 0x8b, 8, 4] || u16::from_le_bytes([head[10], head[11]]) != 6 {
            break;
        }
        let length = u64::from(u16::from_le_bytes([head[16], head[17]])) + 1;
        if length < 18 || end + length > compressed.len() {
            break;
        }
        end += length;
    }
    Ok(end)
}

/// How many blocks a tail cursor inflates at once where it has no prefetch: at most 4 MiB either
/// side of the inflate.
const STREAM_BLOCKS: usize = 64;

/// How many inflated blocks a reader is handed at once, and how many such handfuls wait ready:
/// at most a few MiB ahead of the record being decoded.
const AHEAD_BLOCKS: usize = 16;
const AHEAD_BATCHES: usize = 2;

/// Each block's compressed length and inflated bytes, as `BgzfReader::next_block` gave them.
type Blocks = Vec<(u64, Vec<u8>)>;

/// The serial reader's blocks from an address on, inflated on a thread of its own a few blocks
/// ahead of the decoding, so a block inflates while the one before it is decoded. One thread, and
/// no worker pool: the inflating costs what it cost serially, only earlier. The blocks, then a
/// refusal, are handed over in order, so a refusal reaches the decoding only once it asks for the
/// bytes past the blocks before it, as when the decoding inflated them itself.
struct Prefetch {
    batches: Receiver<Result<Blocks, ReadsError>>,
    thread: Option<JoinHandle<()>>,
}

impl Prefetch {
    /// The blocks from `address` on, none starting past `until`: past it, the reader's own.
    fn new(file: CompressedFile, address: u64, until: u64) -> Prefetch {
        let (send, batches) = sync_channel(AHEAD_BATCHES);
        let thread = std::thread::spawn(move || {
            let mut reader = file.blocks_from(address);
            let mut at = address;
            loop {
                let mut blocks = Vec::with_capacity(AHEAD_BLOCKS);
                let mut refusal = None;
                let mut ended = false;
                while blocks.len() < AHEAD_BLOCKS && !ended {
                    match reader.next_block() {
                        Ok(Some(block)) => {
                            let length = block.block_compressed_size as u64;
                            at += length;
                            blocks.push((length, block.data));
                            ended = at > until;
                        }
                        Ok(None) => ended = true,
                        Err(error) => {
                            refusal = Some(malformed(error));
                            ended = true;
                        }
                    }
                }
                // A send refused is the reader dropped: nothing more is wanted.
                if !blocks.is_empty() && send.send(Ok(blocks)).is_err() {
                    return;
                }
                if let Some(refusal) = refusal {
                    let _ = send.send(Err(refusal));
                }
                if ended {
                    return;
                }
            }
        });
        Prefetch {
            batches,
            thread: Some(thread),
        }
    }

    /// The next blocks; none at the end of the stream, past `until`, or after a refusal.
    fn next(&mut self) -> Result<Blocks, ReadsError> {
        if let Ok(next) = self.batches.recv() {
            return next;
        }
        // Hung up without a word: the thread panicked, and so does the decoding.
        if let Some(Err(panic)) = self.thread.take().map(JoinHandle::join) {
            std::panic::resume_unwind(panic);
        }
        Ok(Vec::new())
    }
}

/// `BamReader::new` over the whole inflated stream, inflating only the blocks the header spans:
/// a `Truncated` refusal is final only once the stream has run out, which is when the whole
/// stream would have given it. The header, and where the records start.
fn read_header(compressed: &CompressedFile) -> Result<(SamHeader, usize), ReadsError> {
    let mut blocks = compressed.blocks_from(0);
    let mut inflated = Vec::new();
    let mut ended = false;
    loop {
        match BamReader::new(&inflated) {
            Ok(reader) => {
                let start = reader.records_start();
                return Ok((reader.header.text, start));
            }
            Err(htsjdk_bam::reader::ReadError::Truncated { .. }) if !ended => {}
            Err(error) => return Err(malformed(error)),
        }
        match blocks.next_block().map_err(malformed)? {
            Some(block) => inflated.extend_from_slice(&block.data),
            None => ended = true,
        }
    }
}

/// Whether `start` holds what a reader decides a stream by: the first line, and the four bytes a
/// magic needs.
fn decides(start: &[u8]) -> bool {
    start.len() >= 4 && start.contains(&b'\n')
}

/// The start of a file, as `std::fs::read` would have begun it: up to the end of its first line
/// and at least four bytes, or the whole of a shorter file. `None` where the read is refused.
pub fn file_start(path: &Path) -> Option<Vec<u8>> {
    let mut file = open_path(path).ok()?;
    let mut start = Vec::new();
    let mut buffer = [0u8; 1 << 16];
    while !decides(&start) {
        match file.read(&mut buffer) {
            Ok(0) => break,
            Ok(read) => start.extend_from_slice(&buffer[..read]),
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
            Err(_) => return None,
        }
    }
    Some(start)
}

/// A local path, or a `gs://`, `s3://` or `http(s)://` URL read by ranges, as GATK's
/// `IOUtils.getPath` hands either to htsjdk.
pub fn open_path(path: &Path) -> std::io::Result<htsjdk_nio::Input> {
    htsjdk_nio::open(&path.to_string_lossy())
}

/// `std::fs::read`, for a local path or a remote URL.
pub fn read_path(path: &Path) -> std::io::Result<Vec<u8>> {
    htsjdk_nio::read(&path.to_string_lossy())
}

/// `Path::exists`, for a local path or a remote URL; a remote error reads as absent.
pub fn path_exists(path: &Path) -> bool {
    htsjdk_nio::exists(&path.to_string_lossy()).unwrap_or(false)
}

/// `SamFiles.findIndex` for a local path or a remote URL: `x.bai`, then `x.bam.bai`.
pub fn find_index(path: &Path) -> Option<std::path::PathBuf> {
    let text = path.to_string_lossy();
    if !htsjdk_nio::is_remote(&text) {
        return htsjdk_bam::sam_files::find_index(path);
    }
    let stem = text.strip_suffix(".bam").map(|stem| format!("{stem}.bai"));
    stem.into_iter()
        .chain([format!("{text}.bai")])
        .map(std::path::PathBuf::from)
        .find(|candidate| path_exists(candidate))
}

/// [`file_start`] of the inflated stream: a block it cannot inflate is refused.
pub fn inflated_start(path: &Path) -> Result<Vec<u8>, ReadsError> {
    let compressed = CompressedFile::open(path)?;
    let mut blocks = compressed.blocks_from(0);
    let mut start = Vec::new();
    while !decides(&start) {
        match blocks.next_block().map_err(malformed)? {
            Some(block) => start.extend_from_slice(&block.data),
            None => break,
        }
    }
    Ok(start)
}

/// `ReadsPathDataSource` over a single indexed BAM.
///
/// The file is read where a query needs it: a traversal holds a block and the record it is
/// decoding, whatever the size of the file.
pub struct ReadsDataSource {
    compressed: CompressedFile,
    header: SamHeader,
    /// Where the records start in the inflated stream, which is the header's length.
    records_start: usize,
    /// The path the BAM was opened from, which a `RuntimeEOFException` names.
    path: String,
    /// One entry per reference sequence: its bins' chunks and its linear index.
    index: Vec<ReferenceIndex>,
    /// The virtual pointer no record before which is read: Disq's guessed first record for a
    /// Spark tool, and 0, which clips nothing, for everything else.
    split_start: u64,
    /// `ReadsPathDataSource.traverseUnmapped`: `-L unmapped` was given, so a walker's traversal
    /// ends with the unplaced unmapped reads. Like the reference's, it is part of the traversal
    /// bounds the data source holds rather than an argument of each traversal.
    traverse_unmapped: bool,
    /// Whether the CIGAR of each read is asked for, which is when htsjdk refuses one of a BAM that
    /// its `CG` tag belies.
    asks_for_cigars: bool,
    /// The other inputs when `--input` named more than one: this source is the first, its header
    /// the merged one, and its traversals `MergingSamRecordIterator`'s over every input.
    merge: Option<Box<Merge>>,
}

/// What `SamFileHeaderMerger` maps an input's ids to, for the records `MergingSamRecordIterator`
/// hands out: every id of the input, collided or not.
#[derive(Debug, Clone, Default)]
pub struct InputTranslation {
    pub read_groups: std::collections::HashMap<String, String>,
    pub programs: std::collections::HashMap<String, String>,
}

/// The merger's answer for the records: whether read groups or programs collided, which is when
/// `MergingSamRecordIterator` rewrites a record's `RG` and `PG`, each input's translation, and the
/// merged sort order's comparator.
#[derive(Debug, Clone)]
pub struct MergeTables {
    pub read_group_collisions: bool,
    pub program_collisions: bool,
    /// One per input, in the order the inputs were given.
    pub inputs: Vec<InputTranslation>,
    /// `true` for `SO:queryname`, `false` for `SO:coordinate`: the only two orders merged here.
    pub queryname: bool,
}

struct Merge {
    others: Vec<ReadsDataSource>,
    tables: MergeTables,
}

struct ReferenceIndex {
    bins: Vec<(usize, Vec<Chunk>)>,
    linear: Vec<u64>,
}

impl ReadsDataSource {
    /// Open a BAM and its `.bai`, which must exist: GATK raises a `UserException` naming the
    /// `samtools index` command rather than falling back to a linear scan.
    pub fn open(bam: &Path, bai: &Path) -> Result<ReadsDataSource, ReadsError> {
        let mut source = Self::open_unindexed(bam)?;
        source.index = Self::read_reference_indexes(bai)?;
        Ok(source)
    }

    /// The half of `setTraversalBounds` that says whether the unplaced unmapped reads are wanted.
    pub fn set_traverse_unmapped(&mut self, traverse_unmapped: bool) {
        self.traverse_unmapped = traverse_unmapped;
    }

    /// The reads are for a caller that asks for the CIGAR of none.
    pub fn leave_cigars(&mut self) {
        self.asks_for_cigars = false;
        if let Some(merge) = &mut self.merge {
            merge.others.iter_mut().for_each(Self::leave_cigars);
        }
    }

    /// Whether a walker's traversal of this source ends with the unplaced unmapped reads.
    pub fn traverses_unmapped(&self) -> bool {
        self.traverse_unmapped
    }

    fn read_reference_indexes(bai: &Path) -> Result<Vec<ReferenceIndex>, ReadsError> {
        let bai_bytes = read_path(bai).map_err(|e| ReadsError::Io(e.to_string()))?;
        Self::parse_reference_indexes(&bai_bytes)
    }

    fn parse_reference_indexes(bai_bytes: &[u8]) -> Result<Vec<ReferenceIndex>, ReadsError> {
        // The `.bai` is parsed by the port's own reader rather than by a dependency. It is the
        // same file either way; what differs is who answers for it, and htsjdk-bam's `read_bai`
        // is measured by the `textual-index` suite, which parses six `.bai` files and reprints
        // each through `TextualBAMIndexWriter`'s format.
        let parsed = htsjdk_bam::index::read_bai(bai_bytes)
            .map_err(|e| ReadsError::Malformed(format!("{e:?}")))?;
        Ok(parsed
            .references
            .iter()
            .map(|reference| ReferenceIndex {
                // The pseudo-bin is not a bin: `read_bai` keeps it as `metadata`, so the map here
                // carries exactly the bins a query walks.
                bins: reference
                    .bins
                    .iter()
                    .map(|bin| {
                        (
                            bin.bin_number as usize,
                            bin.chunks
                                .iter()
                                .map(|c| Chunk {
                                    start: c.start,
                                    end: c.end,
                                })
                                .collect(),
                        )
                    })
                    .collect(),
                linear: reference.linear_index.clone(),
            })
            .collect())
    }

    /// Open a BAM with no index, which is what `new ReadsPathDataSource(path)` does.
    ///
    /// The index is not a property of the file for the reference either: `ReadsPathDataSource`
    /// takes one when it is given one and refuses only when a query needs it. A queryname-sorted
    /// BAM cannot be indexed at all, so a tool that walks one whole, like
    /// `crate::transfer_read_tags`'s reference does, must be able to open it. Every interval query
    /// on a source opened this way finds no bins and returns nothing, which is the shape a caller
    /// with no intervals never reaches.
    ///
    /// Only the header is read, as `SamReaderFactory.open` reads it: a damaged block further on is
    /// refused when a traversal reaches it, and one an indexed query never reaches is never read.
    pub fn open_unindexed(bam: &Path) -> Result<ReadsDataSource, ReadsError> {
        let compressed = CompressedFile::open(bam)?;
        let (header, records_start) = read_header(&compressed)?;
        Ok(ReadsDataSource {
            compressed,
            header,
            records_start,
            path: bam.display().to_string(),
            index: Vec::new(),
            split_start: 0,
            traverse_unmapped: false,
            asks_for_cigars: true,
            merge: None,
        })
    }

    /// The `.bai` [`Self::open`] reads. On a refusal the source stays unindexed.
    pub fn load_index(&mut self, bai: &Path) -> Result<(), ReadsError> {
        self.index = Self::read_reference_indexes(bai)?;
        Ok(())
    }

    /// [`Self::load_index`] from `.bai` bytes already in memory.
    pub fn load_index_bytes(&mut self, bai: &[u8]) -> Result<(), ReadsError> {
        self.index = Self::parse_reference_indexes(bai)?;
        Ok(())
    }

    /// `indicesAvailable`: whether every input's index was loaded, so that an interval query can be
    /// answered.
    pub fn has_index(&self) -> bool {
        !self.index.is_empty()
            && self
                .merge
                .iter()
                .flat_map(|merge| &merge.others)
                .all(Self::has_index)
    }

    /// The header the tool sees, in place of the one the BAM bytes carry: a source transcoded
    /// from SAM text or CRAM keeps its file's header rather than the one a BAM writer stamps.
    pub fn with_header(mut self, header: SamHeader) -> Self {
        self.header = header;
        self
    }

    /// A BAM built in memory, as SAM text and CRAM are transcoded, read like a file: it is written
    /// to the temporary directory and unlinked once open, so the source holds a descriptor and the
    /// file is gone when the source is.
    pub fn from_bam_bytes(path: &Path, bam: &[u8]) -> Result<ReadsDataSource, ReadsError> {
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let io = |error: std::io::Error| ReadsError::Io(error.to_string());
        let scratch = std::env::temp_dir().join(format!(
            ".gatk-rs-transcoded.{}.{}.bam",
            std::process::id(),
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        ));
        std::fs::write(&scratch, bam).map_err(io)?;
        let opened = CompressedFile::open(&scratch);
        let _ = std::fs::remove_file(&scratch);
        let compressed = opened?;
        let (header, records_start) = read_header(&compressed)?;
        Ok(ReadsDataSource {
            compressed,
            header,
            records_start,
            path: path.display().to_string(),
            index: Vec::new(),
            split_start: 0,
            traverse_unmapped: false,
            // Only a `BAMRecord` looks for its CIGAR in the tag.
            asks_for_cigars: false,
            merge: None,
        })
    }

    pub fn header(&self) -> &SamHeader {
        &self.header
    }

    /// Fill in the file a `RuntimeEOFException` names, which the cursor cannot know.
    fn name_the_file(&self, error: ReadsError) -> ReadsError {
        match error {
            ReadsError::PrematureEof {
                expected, received, ..
            } => ReadsError::PrematureEof {
                expected,
                received,
                file: self.path.clone(),
            },
            other => other,
        }
    }

    /// `BinningIndexContent.getChunksOverlapping` then `Chunk.optimizeChunkList`.
    fn chunks_overlapping(&self, interval: &QueryInterval) -> Vec<Chunk> {
        let Some(reference) = self.index.get(interval.reference_index as usize) else {
            return Vec::new();
        };
        let Some(wanted) = region_to_bins(interval.start, interval.end) else {
            return Vec::new();
        };
        let mut chunks = Vec::new();
        // htsjdk walks the bit set in ascending bin order, so the pre-sort order is that and not
        // the index's own bin order. optimizeChunkList sorts anyway, but the two differ before it.
        let mut wanted = wanted;
        wanted.sort_unstable();
        for bin_id in wanted {
            if let Some((_, bin)) = reference.bins.iter().find(|(id, _)| *id == bin_id) {
                chunks.extend(bin.iter().copied());
            }
        }
        if chunks.is_empty() {
            return Vec::new();
        }
        optimize_chunk_list(&chunks, minimum_offset(&reference.linear, interval.start))
    }

    /// `ReadsPathDataSource.query`: the records overlapping the intervals, in file order.
    ///
    /// The intervals go through `convertSimpleIntervalToQueryInterval` and
    /// `optimizeIntervals` first, exactly as `SamReaderQueryingIterator` does, so abutting
    /// intervals merge and a read is returned once rather than once per interval.
    pub fn query(&self, intervals: &[SimpleInterval]) -> Result<Vec<BamRecord>, ReadsError> {
        self.query_iter(intervals)?.collect()
    }

    /// [`Self::query`], a record at a time.
    pub fn query_iter(&self, intervals: &[SimpleInterval]) -> Result<Records<'_>, ReadsError> {
        self.query_within_iter(intervals, self.split_start, u64::MAX)
    }

    /// `query` over what `span.removeContentsBefore(splitSpan)` and `removeContentsAfter` leave of
    /// the index's chunks, with a filter of its own: each Disq partition opens a new iterator.
    pub fn query_within(
        &self,
        intervals: &[SimpleInterval],
        from: u64,
        to: u64,
    ) -> Result<Vec<BamRecord>, ReadsError> {
        self.query_within_iter(intervals, from, to)?.collect()
    }

    /// [`Self::query_within`], a record at a time.
    pub fn query_within_iter(
        &self,
        intervals: &[SimpleInterval],
        from: u64,
        to: u64,
    ) -> Result<Records<'_>, ReadsError> {
        self.merged_or(|source| source.query_within_one(intervals, from, to))
    }

    fn query_within_one(
        &self,
        intervals: &[SimpleInterval],
        from: u64,
        to: u64,
    ) -> Result<Records<'_>, ReadsError> {
        let converted: Result<Vec<_>, _> = intervals
            .iter()
            .map(|i| convert_simple_interval_to_query_interval(i, &self.header))
            .collect();
        let optimized = optimize_intervals(&converted?);
        if optimized.is_empty() {
            return Ok(self.records(Kind::Done));
        }

        // BAMFileReader.getFileSpan: one span per interval, merged with minimumOffset 0.
        let mut spans = Vec::new();
        for interval in &optimized {
            spans.extend(self.chunks_overlapping(interval));
        }
        let span = optimize_chunk_list(&spans, 0);
        Ok(self.records(Kind::Chunks {
            chunks: span.into_iter(),
            clip: Some((from, to)),
            cursor: None,
            filter: Some(IntervalFilter::new(&optimized, false)),
        }))
    }

    /// `ReadsPathDataSource.queryUnmapped`: the unplaced unmapped reads at the tail of the file.
    ///
    /// htsjdk seeks to the last linear-index offset and then skips forward to the first record
    /// with no reference, which is why a file whose unmapped reads are not at the end returns
    /// nothing here.
    pub fn query_unmapped(&self) -> Result<Vec<BamRecord>, ReadsError> {
        self.query_unmapped_iter()?.collect()
    }

    /// [`Self::query_unmapped`], a record at a time.
    pub fn query_unmapped_iter(&self) -> Result<Records<'_>, ReadsError> {
        self.merged_or(Self::query_unmapped_one)
    }

    fn query_unmapped_one(&self) -> Result<Records<'_>, ReadsError> {
        let start = match self.start_of_last_linear_bin() {
            Some(pointer) => pointer,
            // Disq (a source with a split start is one Disq cut) asks the index for the last
            // linear bin and, when there is none, reads no unplaced reads at all.
            None if self.split_start != 0 => return Ok(self.records(Kind::Done)),
            // No mapped reads in the file, so start at the first record.
            None => self.first_record_pointer()?,
        };
        let cursor = BlockCursor::seek(&self.compressed, start, u64::MAX)?;
        Ok(self.records(Kind::Unmapped {
            cursor,
            reached: false,
        }))
    }

    /// `AbstractBAMFileIndex.getStartOfLastLinearBin`: the **last** entry of the last reference
    /// that has a linear index at all, which is not the same as the largest entry.
    ///
    /// The loop overwrites rather than maximising, so a reference whose linear index is shorter
    /// than an earlier one's still wins by being later. htsjdk's own comment explains the shape:
    /// no read may align to the last sequences in the dictionary.
    pub fn start_of_last_linear_bin(&self) -> Option<u64> {
        let mut last = None;
        for reference in &self.index {
            if let Some(&offset) = reference.linear.last() {
                last = Some(offset);
            }
        }
        last
    }

    /// The virtual pointer of the first record, which htsjdk keeps as `mFirstRecordPointer`.
    ///
    /// The header can span BGZF blocks, so this walks blocks counting decompressed bytes rather
    /// than assuming the records start in the first one.
    fn first_record_pointer(&self) -> Result<u64, ReadsError> {
        let header_end = self.records_start;
        let mut consumed = 0usize;
        let mut address = 0u64;
        let mut blocks = self.compressed.blocks_from(0);
        while address < self.compressed.len() {
            let Some(block) = blocks.next_block().map_err(malformed)? else {
                break;
            };
            if consumed + block.data.len() > header_end {
                let offset = (header_end - consumed) as u32;
                return vfp::make_file_pointer(address, offset).map_err(malformed);
            }
            consumed += block.data.len();
            address += block.block_compressed_size as u64;
        }
        Ok(0)
    }

    /// A full traversal, which is what a walker with no `-L` does.
    pub fn iter_all(&self) -> Result<Vec<BamRecord>, ReadsError> {
        self.records_all()?.collect()
    }

    /// [`Self::iter_all`], a record at a time.
    pub fn records_all(&self) -> Result<Records<'_>, ReadsError> {
        self.merged_or(Self::records_all_one)
    }

    fn records_all_one(&self) -> Result<Records<'_>, ReadsError> {
        if self.split_start != 0 {
            let mut cursor = BlockCursor::seek(&self.compressed, self.split_start, u64::MAX)?;
            cursor.batched = true;
            return Ok(self.records(Kind::Tail(cursor)));
        }
        Ok(self.records(Kind::Stream(Stream::new(
            &self.compressed,
            self.records_start,
        )?)))
    }

    fn records<'a>(&'a self, kind: Kind<'a>) -> Records<'a> {
        Records { source: self, kind }
    }

    /// `ReadsPathDataSource` over several inputs: `first` and `others` in the order they were
    /// given, `header` the one `SamFileHeaderMerger` made of theirs, and `tables` its translations.
    /// The dictionaries must be the same, which the caller has checked: an interval is converted
    /// against the merged header for every input.
    pub fn merged(
        first: ReadsDataSource,
        others: Vec<ReadsDataSource>,
        header: SamHeader,
        tables: MergeTables,
    ) -> ReadsDataSource {
        ReadsDataSource {
            header,
            merge: Some(Box::new(Merge { others, tables })),
            ..first
        }
    }

    /// `query` on each input, the first being this source, merged; or on this source alone.
    fn merged_or<'a>(
        &'a self,
        query: impl Fn(&'a ReadsDataSource) -> Result<Records<'a>, ReadsError>,
    ) -> Result<Records<'a>, ReadsError> {
        let Some(merge) = &self.merge else {
            return query(self);
        };
        let mut inputs = vec![query(self)?];
        for other in &merge.others {
            inputs.push(query(other)?);
        }
        Ok(self.records(Kind::Merge(Box::new(Merging {
            heads: vec![None; inputs.len()],
            inputs,
            queue: Vec::new(),
            started: false,
            tables: &merge.tables,
        }))))
    }
}

/// `MergingSamRecordIterator` over a `PriorityQueue` of the inputs, ordered by their next records.
///
/// The queue is `java.util.PriorityQueue`'s binary heap, sifted as it sifts, so two inputs whose
/// next records compare equal come out in the order the reference's queue gives them.
struct Merging<'a> {
    inputs: Vec<Records<'a>>,
    heads: Vec<Option<BamRecord>>,
    queue: Vec<usize>,
    started: bool,
    tables: &'a MergeTables,
}

impl Merging<'_> {
    fn compare(&self, a: usize, b: usize) -> std::cmp::Ordering {
        let (a, b) = (
            self.heads[a].as_ref().expect("queued"),
            self.heads[b].as_ref().expect("queued"),
        );
        if self.tables.queryname {
            htsjdk_bam::query_name::compare(a, b)
        } else {
            htsjdk_bam::coordinate::compare(a, b)
        }
    }

    /// `PriorityQueue.offer`: `siftUp`, which stops at a parent no greater.
    fn offer(&mut self, input: usize) {
        let mut k = self.queue.len();
        self.queue.push(input);
        while k > 0 {
            let parent = (k - 1) >> 1;
            if self.compare(input, self.queue[parent]).is_ge() {
                break;
            }
            self.queue[k] = self.queue[parent];
            k = parent;
        }
        self.queue[k] = input;
    }

    /// `PriorityQueue.poll`: the head, then the last moved to the root and `siftDown`.
    fn poll(&mut self) -> Option<usize> {
        let result = *self.queue.first()?;
        let last = self.queue.pop().expect("not empty");
        let n = self.queue.len();
        if n > 0 {
            let mut k = 0;
            let half = n >> 1;
            while k < half {
                let mut child = 2 * k + 1;
                let right = child + 1;
                if right < n && self.compare(self.queue[child], self.queue[right]).is_gt() {
                    child = right;
                }
                if self.compare(last, self.queue[child]).is_le() {
                    break;
                }
                self.queue[k] = self.queue[child];
                k = child;
            }
            self.queue[k] = last;
        }
        Some(result)
    }

    /// `addIfNotEmpty`: the input's next record read, and the input queued behind it.
    fn add_if_not_empty(&mut self, input: usize) -> Result<(), ReadsError> {
        if let Some(record) = self.inputs[input].next().transpose()? {
            self.heads[input] = Some(record);
            self.offer(input);
        }
        Ok(())
    }

    /// `MergingSamRecordIterator.next`: the least record, its input read on (whose refusal is
    /// this call's, as the reference's `addIfNotEmpty` throws before `next` returns), and its `RG`
    /// and `PG` translated when the merge had collisions of either.
    fn next_record(&mut self) -> Result<Option<BamRecord>, ReadsError> {
        if !self.started {
            self.started = true;
            for input in 0..self.inputs.len() {
                self.add_if_not_empty(input)?;
            }
        }
        let Some(input) = self.poll() else {
            return Ok(None);
        };
        let mut record = self.heads[input].take().expect("queued");
        self.add_if_not_empty(input)?;
        let translation = &self.tables.inputs[input];
        if self.tables.read_group_collisions {
            translate(&mut record, b"RG", &translation.read_groups);
        }
        if self.tables.program_collisions {
            translate(&mut record, b"PG", &translation.programs);
        }
        Ok(Some(record))
    }
}

/// `record.setAttribute(tag, translation.get(old))`, on every record carrying the tag, the ones
/// whose id did not change too: `setAttribute` decodes the record's tags, which it then writes in
/// tag order. An id the input's header never declared maps to null, which drops the tag.
fn translate(
    record: &mut BamRecord,
    name: &[u8; 2],
    table: &std::collections::HashMap<String, String>,
) {
    let tag = htsjdk_bam::tag::Tag::new(name);
    let Some(old) = record.tags.with_str(tag, |value| value.map(str::to_string)) else {
        return;
    };
    match table.get(&old) {
        Some(new) => record
            .tags
            .insert(tag, htsjdk_bam::tag::TagValue::Str(new.clone())),
        None => record.tags.remove(tag),
    }
}

/// [`ReadsDataSource::query`] for a walker's own intervals, which mostly move forward: the reads
/// are read once and held while they can overlap, where a query for each would read the blocks
/// around it again. An interval that goes back or far ahead starts from the index.
pub struct ReadWindow<'a, K> {
    source: &'a ReadsDataSource,
    /// The reads asked for, applied to each as it is read.
    keep: K,
    records: Option<Records<'a>>,
    contig: String,
    /// The least start the reads held answer for, and the last position `records` reads to.
    from: i32,
    to: i32,
    /// Where the last read read starts.
    at: i32,
    held: Vec<BamRecord>,
}

/// How far a [`ReadWindow`] asks the index for at once.
const WINDOW_SPAN: i32 = 1 << 20;

/// How far ahead a [`ReadWindow`] reads on rather than start from the index, whose linear part
/// has a pointer every 16,384 bases.
const WINDOW_GAP: i32 = 2 << 14;

impl<'a, K: Fn(&BamRecord) -> bool> ReadWindow<'a, K> {
    pub fn new(source: &'a ReadsDataSource, keep: K) -> Self {
        ReadWindow {
            source,
            keep,
            records: None,
            contig: String::new(),
            from: 0,
            to: 0,
            at: 0,
            held: Vec::new(),
        }
    }

    /// The kept reads of `source.query(&[interval])`, in its order.
    pub fn query(&mut self, interval: &SimpleInterval) -> Result<&[BamRecord], ReadsError> {
        if interval.end < interval.start {
            // Not an interval a window has an answer to: the index's.
            self.contig.clear();
            self.held = self.source.query(std::slice::from_ref(interval))?;
            self.held.retain(|read| (self.keep)(read));
            return Ok(&self.held);
        }
        let wanted = convert_simple_interval_to_query_interval(interval, &self.source.header)?;
        if self.contig != interval.contig
            || interval.start < self.from
            || interval.end > self.to
            || i64::from(interval.start) > i64::from(self.at) + i64::from(WINDOW_GAP)
        {
            self.held.clear();
            self.contig.clone_from(&interval.contig);
            self.to = interval.end.max(interval.start.saturating_add(WINDOW_SPAN));
            self.at = interval.start;
            self.records = Some(self.source.query_iter(&[SimpleInterval {
                contig: interval.contig.clone(),
                start: interval.start,
                end: self.to,
            }])?);
        }
        self.from = interval.start;
        self.held
            .retain(|read| compare_interval_to_record(&wanted, read) != IntervalComparison::After);
        let past = |read: &BamRecord| {
            compare_interval_to_record(&wanted, read) == IntervalComparison::Before
        };
        while self.at <= interval.end {
            let Some(read) = self.records.as_mut().and_then(Iterator::next).transpose()? else {
                self.at = self.to;
                break;
            };
            self.at = read.alignment_start;
            if (self.keep)(&read)
                && compare_interval_to_record(&wanted, &read) != IntervalComparison::After
            {
                self.held.push(read);
            }
        }
        let within = self.held.partition_point(|read| !past(read));
        Ok(&self.held[..within])
    }
}

/// The records a query, a chunk or a traversal reads, a record at a time, in the order the
/// `Vec` forms return them: those are this collected.
pub struct Records<'a> {
    source: &'a ReadsDataSource,
    kind: Kind<'a>,
}

enum Kind<'a> {
    /// The inflated stream from the first record, as `BamReader` reads it.
    Stream(Stream),
    /// From a pointer to the end of the file.
    Tail(BlockCursor<'a>),
    /// Each chunk from its start until the cursor passes its end, clipped to a split when there
    /// is one, through the interval filter when there is one.
    Chunks {
        chunks: std::vec::IntoIter<Chunk>,
        clip: Option<(u64, u64)>,
        cursor: Option<(BlockCursor<'a>, u64)>,
        filter: Option<IntervalFilter>,
    },
    /// Skipping to the first record with no reference, then everything.
    Unmapped {
        cursor: BlockCursor<'a>,
        reached: bool,
    },
    /// Several inputs' records, merged.
    Merge(Box<Merging<'a>>),
    Done,
}

impl Iterator for Records<'_> {
    type Item = Result<BamRecord, ReadsError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_as(&mut decoded)
    }
}

impl<'a> Records<'a> {
    /// The records, with their tags in htsjdk's order for a caller that has them all `changed`: see
    /// [`lean_record::ordered`].
    pub fn with_ordered_tags(
        mut self,
        changed: bool,
    ) -> impl Iterator<Item = Result<BamRecord, ReadsError>> + 'a {
        let mut scratch = Vec::new();
        let mut decode = move |bytes: &[u8]| {
            let ordered = match changed {
                true => lean_record::ordered(bytes, &mut scratch),
                false => None,
            };
            decoded(ordered.unwrap_or(bytes))
        };
        std::iter::from_fn(move || self.next_as(&mut decode))
    }

    /// The records with no more in them than `fields`, all one that is decoded into again: for a
    /// caller that looks at a read and lets it go.
    pub fn lean(
        mut self,
        fields: lean_record::Fields,
    ) -> impl Iterator<Item = Result<Rc<BamRecord>, ReadsError>> + 'a {
        let mut lean = Lean::new(fields);
        let mut decode = move |bytes: &[u8]| match lean.decode(bytes) {
            Some(record) => Ok(Some(record.clone())),
            None => Ok(decoded(bytes)?.map(Rc::new)),
        };
        std::iter::from_fn(move || self.next_as(&mut decode))
    }

    /// The next record as [`AsRead`], by a `lean` that holds what the caller looks at and with what
    /// `rewrite` makes of its bytes.
    pub fn next_as_read(
        &mut self,
        lean: &mut Lean,
        rewrite: impl Fn(&[u8], &BamRecord) -> Option<Box<[u8]>>,
    ) -> Option<Result<AsRead, ReadsError>> {
        self.next_as(&mut |bytes| match AsRead::new(bytes, lean, &rewrite) {
            Some(read) => Ok(Some(read)),
            None => Ok(decoded(bytes)?.map(AsRead::from)),
        })
    }

    fn next_as<T: Borrow<BamRecord> + From<BamRecord>>(
        &mut self,
        decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
    ) -> Option<Result<T, ReadsError>> {
        let next = self.advance(decode);
        if let (Ok(Some(record)), true) = (&next, self.source.asks_for_cigars) {
            ask_for_cigar(record.borrow());
        }
        if !matches!(next, Ok(Some(_))) {
            // An error ends the traversal, as the `Vec` forms' `?` did.
            self.kind = Kind::Done;
        }
        next.transpose()
    }

    /// Where in the file the next record starts, for a traversal from Disq's split start; to be
    /// asked from the first record on, as it is only known of blocks inflated one at a time.
    pub fn position(&mut self) -> Option<u64> {
        match &mut self.kind {
            Kind::Tail(cursor) => {
                cursor.batched = false;
                Some(cursor.virtual_pos())
            }
            _ => None,
        }
    }

    /// The next record, from `decode` where it is read from its blocks.
    fn advance<T: Borrow<BamRecord> + From<BamRecord>>(
        &mut self,
        decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
    ) -> Result<Option<T>, ReadsError> {
        let source = self.source;
        match &mut self.kind {
            Kind::Done => Ok(None),
            Kind::Merge(merging) => Ok(merging.next_record()?.map(T::from)),
            Kind::Stream(stream) => Ok(stream.next_record()?.map(T::from)),
            Kind::Tail(cursor) => cursor
                .next_record(decode)
                .map_err(|e| source.name_the_file(e)),
            Kind::Unmapped { cursor, reached } => loop {
                let Some(record) = cursor
                    .next_record(decode)
                    .map_err(|e| source.name_the_file(e))?
                else {
                    return Ok(None);
                };
                if !*reached {
                    if record.borrow().reference_index != -1 {
                        continue;
                    }
                    *reached = true;
                }
                return Ok(Some(record));
            },
            Kind::Chunks {
                chunks,
                clip,
                cursor,
                filter,
            } => loop {
                let Some((reading, end)) = cursor else {
                    let Some(chunk) = chunks.next() else {
                        return Ok(None);
                    };
                    let (start, end) = match *clip {
                        // `removeContentsBefore(splitSpan)`: Disq's split clips the index's chunks.
                        Some((from, to)) => {
                            if chunk.end <= from || chunk.start >= to {
                                continue;
                            }
                            (chunk.start.max(from), chunk.end.min(to))
                        }
                        None => (chunk.start, chunk.end),
                    };
                    let reading = BlockCursor::seek(&source.compressed, start, end)?;
                    *cursor = Some((reading, end));
                    continue;
                };
                if reading.virtual_pos() >= *end {
                    *cursor = None;
                    continue;
                }
                let wanted = filter.as_ref().and_then(IntervalFilter::wanted);
                if wanted.is_some_and(|wanted| reading.pass_before(wanted)) {
                    continue;
                }
                let Some(record) = reading
                    .next_record(decode)
                    .map_err(|e| source.name_the_file(e))?
                else {
                    *cursor = None;
                    continue;
                };
                let Some(filter) = filter else {
                    return Ok(Some(record));
                };
                if source.asks_for_cigars {
                    ask_for_cigar(record.borrow());
                }
                match filter.compare_to_filter(record.borrow()) {
                    FilterState::MatchesFilter => return Ok(Some(record)),
                    FilterState::ContinueIteration => {}
                    FilterState::StopIteration => return Ok(None),
                }
            },
        }
    }
}

/// The inflated stream from the first record, decoded as `BamReader` decodes the whole stream: a
/// length the stream cannot honour is `Truncated` with what was left, not `RuntimeEOFException`.
struct Stream {
    blocks: Prefetch,
    buffer: Vec<u8>,
    at: usize,
    ended: bool,
}

/// How much decoded stream is kept before it is dropped from the front.
const STREAM_KEPT: usize = 4 << 20;

impl Stream {
    fn new(compressed: &CompressedFile, records_start: usize) -> Result<Stream, ReadsError> {
        let mut stream = Stream {
            blocks: Prefetch::new(compressed.clone(), 0, u64::MAX),
            buffer: Vec::new(),
            at: 0,
            ended: false,
        };
        stream.fill(records_start)?;
        stream.at = records_start.min(stream.buffer.len());
        Ok(stream)
    }

    /// At least `wanted` bytes past `at`, or the rest of the stream.
    fn fill(&mut self, wanted: usize) -> Result<(), ReadsError> {
        if self.at > STREAM_KEPT {
            self.buffer.drain(..self.at);
            self.at = 0;
        }
        while !self.ended && self.buffer.len() - self.at < wanted {
            let blocks = self.blocks.next()?;
            self.ended = blocks.is_empty();
            for (_, data) in blocks {
                self.buffer.extend_from_slice(&data);
            }
        }
        Ok(())
    }

    fn next_record(&mut self) -> Result<Option<BamRecord>, ReadsError> {
        self.fill(4)?;
        let have = &self.buffer[self.at..];
        if have.is_empty() {
            return Ok(None);
        }
        if have.len() >= 4 {
            let length = i32::from_le_bytes([have[0], have[1], have[2], have[3]]);
            if length >= FIXED_BLOCK_SIZE as i32 {
                // shortcut: a damaged length reads the rest of the stream to report `have`; a
                // block that does not inflate on the way is refused by `fill` first.
                self.fill(4 + length as usize)?;
            }
        }
        match decode_record(&self.buffer[self.at..]) {
            Ok(None) => Ok(None),
            Ok(Some((record, used))) => {
                self.at += used;
                Ok(Some(record))
            }
            Err(error) => Err(malformed(htsjdk_bam::reader::ReadError::Record(error))),
        }
    }
}

impl ReadsDataSource {
    /// A BAM and, under intervals, its `.bai`, inflating the header's blocks and no others: the
    /// whole file inflated at once is what a split exists to avoid.
    pub fn open_for_splits(bam: &Path, bai: Option<&Path>) -> Result<ReadsDataSource, ReadsError> {
        let compressed = CompressedFile::open(bam)?;
        let mut inflated = Vec::new();
        let mut blocks = compressed.blocks_from(0);
        let (header, records_start) = loop {
            match BamReader::new(&inflated) {
                Ok(reader) => {
                    let start = reader.records_start();
                    break (reader.header.text, start);
                }
                Err(htsjdk_bam::reader::ReadError::Truncated { .. }) => {}
                Err(error) => return Err(malformed(error)),
            }
            let Some(block) = blocks.next_block().map_err(malformed)? else {
                let error = BamReader::new(&inflated).err();
                return Err(malformed(error));
            };
            inflated.extend_from_slice(&block.data);
        };
        let index = match bai {
            Some(bai) => Self::read_reference_indexes(bai)?,
            None => Vec::new(),
        };
        Ok(ReadsDataSource {
            compressed,
            header,
            records_start,
            path: bam.display().to_string(),
            index,
            split_start: 0,
            traverse_unmapped: false,
            asks_for_cigars: true,
            merge: None,
        })
    }

    /// `BamSource.getPathChunks`: a chunk for each split, or none for a split no record starts in,
    /// which is still a partition, with no reads.
    ///
    /// With a `.sbi` beside the BAM the index says where a split's records run. Without one, the
    /// split is its blocks, the start is the first position `BamRecordGuesser` accepts in them, and
    /// the end is the split's own, so a record belongs to the split its block starts in, however
    /// far it runs. A record the guesser rejects at the head of a split is in no partition at all.
    pub fn disq_partitions(
        &self,
        split_size: i32,
        use_nio: bool,
    ) -> Result<Vec<Option<Chunk>>, DisqSplitError> {
        let splits = disq_path_splits(self.compressed.len() as i64, split_size, use_nio);
        let sbi_path = format!("{}.sbi", self.path);
        if Path::new(&sbi_path).exists() {
            let bytes = std::fs::read(&sbi_path).map_err(|e| ReadsError::Io(e.to_string()))?;
            let offsets = load_sbi(&bytes)?;
            return Ok(splits
                .into_iter()
                .map(|(start, end)| sbi_chunk(&offsets, start, end))
                .collect());
        }
        let blocks = readers_block_table(&self.compressed, u64::MAX)?;
        let total = blocks
            .last()
            .map_or(0, |block| block.linear as usize + block.size as usize);
        let mut stream = InflatedStream::new(&self.compressed, &blocks, total);
        let mut window = ByteWindow::new(&self.compressed);
        let lengths: Vec<i32> = self.header.sequences.iter().map(|s| s.length).collect();
        let mut partitions = Vec::with_capacity(splits.len());
        for (start, end) in splits {
            partitions.push(first_read_in_split(
                &mut window,
                &blocks,
                &mut stream,
                &lengths,
                start,
                end,
            )?);
        }
        Ok(partitions)
    }

    /// `BAMFileReader.getIterator(chunks)`: a record belongs to the chunk it starts in.
    pub fn read_chunk(&self, chunk: &Chunk) -> Result<Vec<BamRecord>, ReadsError> {
        self.read_chunk_iter(chunk).collect()
    }

    /// [`Self::read_chunk`], a record at a time.
    pub fn read_chunk_iter(&self, chunk: &Chunk) -> Records<'_> {
        self.records(Kind::Chunks {
            chunks: vec![*chunk].into_iter(),
            clip: None,
            cursor: None,
            filter: None,
        })
    }

    /// Disq's `BamSource.getFirstReadInPartition` with no `.sbi`: the reads start where its
    /// `BamRecordGuesser` first accepts a record, not where the header ends.
    ///
    /// The guess scans every uncompressed byte from the start of the first block, the header's
    /// own, and accepts a position from which ten records chain, or the file ends after at least
    /// one. A mapped record with no cigar is never a start, so every record before one that lies
    /// within ten of it is never read: the reads are lost, not refused. No accepted position in
    /// the first ten million is a partition with no reads.
    ///
    /// Only the blocks the guess looks at are inflated: a damaged one after them is refused when
    /// the traversal comes to it.
    ///
    /// shortcut: one partition, which is what a file under the split size gets; a larger file is
    /// split and each split guesses its own start, which [`Self::disq_partitions`] does.
    pub fn with_disq_split_start(mut self) -> Result<ReadsDataSource, ReadsError> {
        self.split_start = match self.guessed_start(GUESSED_FIRST)? {
            Some(start) => start,
            // Nothing accepted: past every block, so nothing is read.
            None => match self.guessed_start(u64::MAX)? {
                Some(start) => start,
                None => vfp::make_file_pointer(self.compressed.len(), 0).map_err(malformed)?,
            },
        };
        Ok(self)
    }

    /// The first position the guesser accepts, over the blocks that hold the first `limit`
    /// inflated bytes. `None` too where the end of those blocks had a say, short of the file's.
    fn guessed_start(&self, limit: u64) -> Result<Option<u64>, ReadsError> {
        let blocks = readers_block_table(&self.compressed, limit)?;
        let total = blocks
            .last()
            .map_or(0, |block| block.linear + u64::from(block.size));
        let mut stream = InflatedStream::new(&self.compressed, &blocks, total as usize);
        let lengths: Vec<i32> = self.header.sequences.iter().map(|s| s.length).collect();
        let positions = blocks
            .iter()
            .flat_map(|block| (0..block.size).map(move |up| (block, up)));
        for (block, up) in positions.take(MAX_READ_SIZE) {
            match guess_chain(&mut stream, &lengths, block.linear as usize + up as usize)? {
                Chain::Refused => {}
                Chain::Ended(_) if total >= limit => return Ok(None),
                Chain::Ended(false) => {}
                Chain::Ended(true) | Chain::Accepted => {
                    return vfp::make_file_pointer(block.address, up)
                        .map(Some)
                        .map_err(malformed);
                }
            }
        }
        Ok(None)
    }
}

/// How much of the inflated file the first guess looks at: a header, and some.
const GUESSED_FIRST: u64 = 16 << 20;

/// What the guesser reads: the decompressed stream, addressed from its first byte.
trait GuessedStream {
    fn total(&self) -> usize;
    fn bytes(&mut self, at: usize, length: usize) -> Result<&[u8], ReadsError>;
}

/// `BamRecordGuesser.checkRecordStart`'s answers.
enum Chain {
    /// Ten records chain.
    Accepted,
    /// The stream ends first, which accepts the position after at least one record.
    Ended(bool),
    Refused,
}

/// `BamRecordGuesser.checkRecordStart`: ten records chaining from `at`, or the end of the
/// stream after at least one.
fn guess_chain(
    flat: &mut impl GuessedStream,
    lengths: &[i32],
    mut at: usize,
) -> Result<Chain, ReadsError> {
    for successful in 0..10 {
        match guess_record(flat, lengths, at)? {
            Guess::Start(next) => at = next,
            Guess::NoStart => return Ok(Chain::Refused),
            Guess::Eof => return Ok(Chain::Ended(successful > 0)),
        }
    }
    Ok(Chain::Accepted)
}

enum Guess {
    Start(usize),
    NoStart,
    Eof,
}

/// `BamRecordGuesser.checkRecordStartInternal`, over the decompressed stream.
fn guess_record(
    flat: &mut impl GuessedStream,
    lengths: &[i32],
    at: usize,
) -> Result<Guess, ReadsError> {
    let total = flat.total();
    if at + 36 > total {
        return Ok(Guess::Eof);
    }
    let fixed: [u8; 36] = flat.bytes(at, 36)?.try_into().expect("36 bytes");
    let int = |offset: usize| {
        i32::from_le_bytes([
            fixed[offset],
            fixed[offset + 1],
            fixed[offset + 2],
            fixed[offset + 3],
        ])
    };
    let count = lengths.len() as i32;
    let locus_ok = |id: i32, pos: i32| {
        !(id < -1 || id >= count || pos < -1 || (id >= 0 && pos > lengths[id as usize]))
    };
    let remaining = int(0);
    if !locus_ok(int(4), int(8)) || !locus_ok(int(24), int(28)) {
        return Ok(Guess::NoStart);
    }
    let name_length = (int(12) & 0xff) as usize;
    if name_length < 2 {
        return Ok(Guess::NoStart);
    }
    let flags = (int(16) as u32 >> 16) as u16;
    let cigar_ops = (int(16) & 0xffff) as usize;
    let l_seq = int(20);
    let seq_length = l_seq.wrapping_add(l_seq.wrapping_add(1) / 2);
    let mapped = flags & 0x4 == 0;
    let primary = flags & 0x100 == 0 && flags & 0x800 == 0;
    if mapped && ((seq_length == 0 && primary) || cigar_ops == 0) {
        return Ok(Guess::NoStart);
    }
    let name = at + 36;
    if name + name_length > total {
        return Ok(Guess::Eof);
    }
    let bytes = flat.bytes(name, name_length)?;
    if bytes[name_length - 1] != 0 {
        return Ok(Guess::NoStart);
    }
    let valid = |b: u8| (b'!'..=b'?').contains(&b) || (b'A'..=b'~').contains(&b);
    if !bytes[..name_length - 1].iter().all(|&b| valid(b)) {
        return Ok(Guess::NoStart);
    }
    let mut cigar = name + name_length;
    for _ in 0..cigar_ops {
        if cigar + 4 > total {
            return Ok(Guess::Eof);
        }
        let held = flat.bytes(cigar, 4)?;
        let op = i32::from_le_bytes([held[0], held[1], held[2], held[3]]);
        if op == -1 {
            return Ok(Guess::Eof);
        }
        if op & 0xf > 8 {
            return Ok(Guess::NoStart);
        }
        cigar += 4;
    }
    let zero_min = (32 + name_length as i64 + 4 * cigar_ops as i64) + seq_length as i64;
    if (remaining as i64) < zero_min {
        return Ok(Guess::NoStart);
    }
    let next = at + 4 + remaining as usize;
    if next > total {
        return Ok(Guess::Eof);
    }
    Ok(Guess::Start(next))
}

/// `FileInputFormat.SPLIT_SLOP`: a last split may run a tenth over.
const SPLIT_SLOP: f64 = 1.1;
/// `fs.local.block.size`, which caps a split on a local file whatever was asked for.
const LOCAL_BLOCK_SIZE: i64 = 32 * 1024 * 1024;
/// `PathSplitSource`'s default when `--use-nio` is given no size.
const NIO_SPLIT_SIZE: i64 = 128 * 1024 * 1024;
/// `BamSource.MAX_READ_SIZE`.
const MAX_READ_SIZE: usize = 10_000_000;

/// `PathSplitSource.getPathSplits` over a file of `length` bytes, as (start, end).
///
/// `splitSize` reached Disq through `(int) splitSize`, and only a positive one is set on the
/// configuration, so `2^32` asks for the default and `--bam-partition-size` above the block size
/// changes nothing on a local file.
pub fn disq_path_splits(length: i64, split_size: i32, use_nio: bool) -> Vec<(i64, i64)> {
    let mut splits = Vec::new();
    if use_nio {
        let actual = if split_size <= 0 {
            NIO_SPLIT_SIZE
        } else {
            i64::from(split_size)
        };
        let count = (length as f64 / actual as f64).ceil() as i64;
        for index in 0..count {
            let start = index * actual;
            splits.push((start, (start + actual).min(length)));
        }
        return splits;
    }
    let maximum = if split_size > 0 {
        i64::from(split_size)
    } else {
        i64::MAX
    };
    let size = maximum.clamp(1, LOCAL_BLOCK_SIZE);
    let mut remaining = length;
    while remaining as f64 / size as f64 > SPLIT_SLOP {
        splits.push((length - remaining, length - remaining + size));
        remaining -= size;
    }
    if remaining != 0 {
        splits.push((length - remaining, length));
    }
    splits
}

/// What Disq's split computation can stop on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DisqSplitError {
    Reads(ReadsError),
    /// `BgzfBlockGuesser` accepted bytes no block starts at, which its reader would then inflate
    /// as a block: the port's own refusal, carrying the address.
    NotABlock(i64),
    /// `SBIIndex.load` said no.
    Sbi(String),
}

impl From<ReadsError> for DisqSplitError {
    fn from(error: ReadsError) -> DisqSplitError {
        DisqSplitError::Reads(error)
    }
}

/// One real block of the file, and where its bytes fall in the decompressed stream.
#[derive(Debug, Clone, Copy)]
struct BlockEntry {
    address: u64,
    linear: u64,
    size: u32,
}

/// `data.get(at..at + length)` over the file, through a window that is read again only when a
/// request falls outside it.
struct ByteWindow<'a> {
    file: &'a CompressedFile,
    start: u64,
    bytes: Vec<u8>,
}

/// How much of the file one read of a [`ByteWindow`] brings in.
const BYTE_WINDOW: usize = 1 << 18;

impl<'a> ByteWindow<'a> {
    fn new(file: &'a CompressedFile) -> ByteWindow<'a> {
        ByteWindow {
            file,
            start: 0,
            bytes: Vec::new(),
        }
    }

    fn get(&mut self, at: u64, length: usize) -> Result<Option<&[u8]>, ReadsError> {
        let Some(end) = at.checked_add(length as u64) else {
            return Ok(None);
        };
        if end > self.file.len() {
            return Ok(None);
        }
        if at < self.start || end > self.start + self.bytes.len() as u64 {
            let wanted = length.max(BYTE_WINDOW).min((self.file.len() - at) as usize);
            self.bytes = self.file.get(at, wanted)?.expect("inside the file");
            self.start = at;
        }
        let from = (at - self.start) as usize;
        Ok(Some(&self.bytes[from..from + length]))
    }
}

/// [`block_table`], or, for a file with something else than a block in it, what the reader makes of
/// it: its refusal, or the blocks it inflates.
fn readers_block_table(data: &CompressedFile, limit: u64) -> Result<Vec<BlockEntry>, ReadsError> {
    if let Ok(blocks) = block_table(data, limit) {
        return Ok(blocks);
    }
    let mut blocks = Vec::new();
    let (mut address, mut linear) = (0u64, 0u64);
    let mut reader = data.blocks_from(0);
    while address < data.len() {
        let Some(block) = reader.next_block().map_err(malformed)? else {
            break;
        };
        blocks.push(BlockEntry {
            address,
            linear,
            size: block.data.len() as u32,
        });
        linear += block.data.len() as u64;
        address += block.block_compressed_size as u64;
    }
    Ok(blocks)
}

/// The file's blocks up to the one that ends the first `limit` inflated bytes, read from their
/// headers and trailers with nothing inflated.
fn block_table(data: &CompressedFile, limit: u64) -> Result<Vec<BlockEntry>, ReadsError> {
    let mut window = ByteWindow::new(data);
    let mut blocks = Vec::new();
    let mut address = 0usize;
    let mut linear = 0u64;
    let malformed = |address: usize| {
        ReadsError::Malformed(format!("no BGZF block where one was due at {address}"))
    };
    while (address as u64) < data.len() && linear < limit {
        let head = window
            .get(address as u64, 12)?
            .ok_or(malformed(address))?
            .to_vec();
        if head[..4] != [0x1f, 0x8b, 8, 4] {
            return Err(malformed(address));
        }
        let extra = usize::from(u16::from_le_bytes([head[10], head[11]]));
        let fields = window
            .get(address as u64 + 12, extra)?
            .ok_or(malformed(address))?
            .to_vec();
        let mut at = 0;
        let mut size = None;
        while at + 4 <= fields.len() {
            let length = usize::from(u16::from_le_bytes([fields[at + 2], fields[at + 3]]));
            if fields[at..at + 2] == *b"BC" && length == 2 && at + 6 <= fields.len() {
                size = Some(usize::from(u16::from_le_bytes([
                    fields[at + 4],
                    fields[at + 5],
                ])));
            }
            at += 4 + length;
        }
        let compressed = size.ok_or(malformed(address))? + 1;
        let trailer = window
            .get((address + compressed).saturating_sub(4) as u64, 4)?
            .ok_or(malformed(address))?;
        let inflated = u32::from_le_bytes([trailer[0], trailer[1], trailer[2], trailer[3]]);
        blocks.push(BlockEntry {
            address: address as u64,
            linear,
            size: inflated,
        });
        linear += u64::from(inflated);
        address += compressed;
    }
    Ok(blocks)
}

/// How far behind the guesser's position its window is allowed to fall.
const WINDOW_KEPT: usize = 16 * 1024 * 1024;

/// The decompressed stream, inflated as the guesser walks it, keeping a window behind.
struct InflatedStream<'a> {
    data: &'a CompressedFile,
    blocks: &'a [BlockEntry],
    total: usize,
    window: Vec<u8>,
    window_start: usize,
    next_block: usize,
}

impl<'a> InflatedStream<'a> {
    fn new(data: &'a CompressedFile, blocks: &'a [BlockEntry], total: usize) -> Self {
        InflatedStream {
            data,
            blocks,
            total,
            window: Vec::new(),
            window_start: 0,
            next_block: 0,
        }
    }
}

impl GuessedStream for InflatedStream<'_> {
    fn total(&self) -> usize {
        self.total
    }

    fn bytes(&mut self, at: usize, length: usize) -> Result<&[u8], ReadsError> {
        if at < self.window_start || at > self.window_start + self.window.len() + WINDOW_KEPT {
            let block = self
                .blocks
                .partition_point(|block| block.linear as usize + block.size as usize <= at);
            self.next_block = block;
            self.window.clear();
            self.window_start = self.blocks.get(block).map_or(at, |b| b.linear as usize);
        } else if at > self.window_start + 2 * WINDOW_KEPT {
            let dropped = at - WINDOW_KEPT - self.window_start;
            self.window.drain(..dropped);
            self.window_start += dropped;
        }
        while self.window_start + self.window.len() < at + length {
            let Some(block) = self.blocks.get(self.next_block) else {
                break;
            };
            let mut reader = self.data.blocks_from(block.address);
            let inflated = reader
                .next_block()
                .map_err(|e| ReadsError::Malformed(format!("{e:?}")))?
                .ok_or_else(|| ReadsError::Malformed("a block that is not there".to_string()))?;
            self.window.extend_from_slice(&inflated.data);
            self.next_block += 1;
        }
        let from = at - self.window_start;
        Ok(&self.window[from..from + length])
    }
}

/// `BgzfBlockGuesser.guessNextBGZFPos`: (pos, cSize, uSize), or null at the end or on a short read.
fn guess_next_block(
    data: &mut ByteWindow<'_>,
    mut p: i64,
    end: i64,
) -> Result<Option<(i64, i32, i32)>, ReadsError> {
    const MAGIC: u32 = 0x0408_8b1f;
    const MAGIC_SUB: u32 = 0x0002_4342;
    // `data.get(p..p + n)` on the file, and the `None` it gave ends the guess.
    macro_rules! at {
        ($p:expr, $n:expr) => {
            match u64::try_from($p) {
                Ok(p) => match data.get(p, $n)? {
                    Some(bytes) => bytes,
                    None => return Ok(None),
                },
                Err(_) => return Ok(None),
            }
        };
    }
    macro_rules! int {
        ($p:expr) => {{
            let b = at!($p, 4);
            u32::from_le_bytes([b[0], b[1], b[2], b[3]])
        }};
    }
    macro_rules! short {
        ($p:expr) => {{
            let b = at!($p, 2);
            i64::from(u16::from_le_bytes([b[0], b[1]]))
        }};
    }
    loop {
        loop {
            let n = int!(p);
            if n == MAGIC {
                break;
            }
            if n >> 8 == MAGIC & 0x00ff_ffff {
                p += 1;
            } else if n >> 16 == MAGIC & 0x0000_ffff {
                p += 2;
            } else {
                p += 3;
            }
            if p >= end {
                return Ok(None);
            }
        }
        let start = p;
        p += 10;
        let xlen = short!(p);
        p += 2;
        let sub_end = p + xlen;
        while p < sub_end {
            let found = int!(p);
            if found != MAGIC_SUB {
                p += 4 + i64::from(found >> 16);
                continue;
            }
            let bsize = short!(p + 4);
            p += 6;
            while p < sub_end {
                p += 4 + i64::from(int!(p) >> 16);
            }
            if p != sub_end {
                break;
            }
            p += bsize - xlen - 19 + 4;
            let size = int!(p);
            return Ok(Some((start, (p + 4 - start) as i32, size as i32)));
        }
        p = start + 4;
    }
}

/// `SBIIndex.load`: the virtual offsets.
fn load_sbi(bytes: &[u8]) -> Result<Vec<u64>, DisqSplitError> {
    let eof = || DisqSplitError::Sbi("Premature EOF".to_string());
    let long = |at: usize| -> Result<u64, DisqSplitError> {
        let held = bytes.get(at..at + 8).ok_or_else(eof)?;
        Ok(u64::from_le_bytes(held.try_into().expect("eight bytes")))
    };
    if bytes.get(..4) != Some(b"SBI\x01".as_slice()) {
        return Err(DisqSplitError::Sbi(
            "Invalid file header in SBI".to_string(),
        ));
    }
    // The magic, the length, the MD5, the UUID, the record count, the granularity, then how many.
    let count = long(4 + 8 + 16 + 16 + 8 + 8)? as i64;
    let mut offsets = Vec::new();
    let mut previous = -1i64;
    for index in 0..count.max(0) as usize {
        let current = long(68 + 8 * index)? as i64;
        if previous > current {
            return Err(DisqSplitError::Sbi(format!(
                "Invalid SBI; offsets not in order: {previous:#x} > {current:#x}"
            )));
        }
        offsets.push(current as u64);
        previous = current;
    }
    if offsets.is_empty() {
        return Err(DisqSplitError::Sbi(
            "Invalid SBI format: should contain at least one offset".to_string(),
        ));
    }
    Ok(offsets)
}

/// `SBIIndex.getChunk`.
fn sbi_chunk(offsets: &[u64], start: i64, end: i64) -> Option<Chunk> {
    let last = *offsets.last().expect("at least one offset");
    let maximum = vfp::block_address(last) as i64;
    let ceiling = |address: i64| {
        let pointer = (address.min(maximum) as u64) << 16;
        offsets
            .get(offsets.partition_point(|offset| *offset < pointer))
            .copied()
    };
    let (from, to) = (ceiling(start)?, ceiling(end)?);
    (from != to).then_some(Chunk {
        start: from,
        end: to,
    })
}

/// `getFirstReadInPartition`, over the blocks `BgzfBlockSource` guesses in one split.
fn first_read_in_split(
    data: &mut ByteWindow<'_>,
    blocks: &[BlockEntry],
    stream: &mut InflatedStream<'_>,
    lengths: &[i32],
    split_start: i64,
    split_end: i64,
) -> Result<Option<Chunk>, DisqSplitError> {
    let mut index = 0usize;
    let mut start = split_start;
    while start < split_end {
        let Some((position, compressed, size)) = guess_next_block(data, start, split_end)? else {
            break;
        };
        start = position + i64::from(compressed);
        let entry = blocks
            .binary_search_by_key(&(position as u64), |block| block.address)
            .map_err(|_| DisqSplitError::NotABlock(position))?;
        let linear = blocks[entry].linear as usize;
        for up in 0..size.max(0) as usize {
            index += 1;
            if index > MAX_READ_SIZE {
                return Ok(None);
            }
            if matches!(
                guess_chain(stream, lengths, linear + up)?,
                Chain::Accepted | Chain::Ended(true)
            ) {
                let pointer = |address: i64, offset: u32| {
                    vfp::make_file_pointer(address as u64, offset)
                        .map_err(|e| ReadsError::Malformed(format!("{e:?}")))
                };
                return Ok(Some(Chunk {
                    start: pointer(position, up as u32)?,
                    end: pointer(split_end, 0)?,
                }));
            }
        }
    }
    Ok(None)
}

/// The blocks a [`Prefetch`] inflated ahead of a cursor, from `address` on.
struct Ahead {
    prefetch: Prefetch,
    address: u64,
    blocks: VecDeque<(u64, Vec<u8>)>,
}

impl Ahead {
    /// The block at `address` where it is the next one inflated ahead; `None` where there is
    /// none, and the cursor's own reader carries on from there.
    fn block(&mut self, address: u64) -> Result<Option<(u64, Vec<u8>)>, ReadsError> {
        if address != self.address {
            return Ok(None);
        }
        if self.blocks.is_empty() {
            self.blocks = self.prefetch.next()?.into();
        }
        let block = self.blocks.pop_front();
        if let Some((length, _)) = &block {
            self.address += length;
        }
        Ok(block)
    }
}

/// Reads records from an arbitrary virtual file pointer, crossing BGZF block boundaries.
///
/// `BAMFileIndexIterator` checks the position *before* pulling a record, so a record that starts
/// inside a chunk is read whole even when it runs past the chunk's end.
struct BlockCursor<'a> {
    data: &'a CompressedFile,
    /// The blocks from `next_address` on, while the cursor reads forward.
    reader: Option<BgzfReader<BufReader<At<'a>>>>,
    /// The blocks inflated ahead, which come before `reader`'s while they last.
    ahead: Option<Ahead>,
    /// Byte offset of the current block in the compressed file.
    block_address: u64,
    /// Byte offset of the block after the current one.
    next_address: u64,
    block: Vec<u8>,
    offset: usize,
    /// Reading on, the blocks after the first inflate a batch at a time, as [`Inflating`] does;
    /// `block` is then the batch, so the pointer is only right for a cursor nobody asks it of.
    batched: bool,
    /// A record that crosses blocks, gathered here; kept between records so that it is
    /// allocated once.
    scratch: Vec<u8>,
}

/// The length of the BAM record `bytes` start with, when it is whole there, mapped, and
/// [`compare_interval_to_record`] puts `wanted` after it. Its other fields are not looked at, so
/// nothing in them is refused: htsjdk decodes them only when they are asked for.
fn length_before(bytes: &[u8], wanted: &QueryInterval) -> Option<usize> {
    let fixed: &[u8; 4 + FIXED_BLOCK_SIZE] = bytes.first_chunk()?;
    let word = |at: usize| i32::from_le_bytes([0, 1, 2, 3].map(|byte| fixed[at + byte]));
    // The first base, less one.
    let (reference, start) = (word(4), word(8));
    let same = reference == wanted.reference_index;
    let unmapped = fixed[18] & 4 != 0;
    // Most records of a long interval start inside it.
    if same && start >= wanted.start || reference > wanted.reference_index {
        return None;
    }
    if unmapped || reference < 0 || start < 0 {
        return None;
    }
    let length = 4 + usize::try_from(word(0)).ok()?;
    let cigar = fixed.len() + usize::from(fixed[12]);
    let operators = usize::from(u16::from_le_bytes([fixed[16], fixed[17]]));
    let elements = bytes
        .get(..length)?
        .get(cigar..cigar + 4 * operators)?
        .as_chunks::<4>()
        .0;
    // `kSmN` stands for the CIGAR of a tag, which htsjdk reads here and refuses when it belies them.
    if matches!(elements, [[clip, ..], [skip, ..]] if (clip & 15, skip & 15) == (4, 3)) {
        return None;
    }
    let covered: i64 = elements
        .iter()
        .map(|element| u32::from_le_bytes(*element))
        // M, D, N, = and X.
        .map(|element| i64::from(element >> 4) * i64::from(0b1_1000_1101 >> (element & 15) & 1))
        .sum();
    (!same || i64::from(start) + covered < i64::from(wanted.start)).then_some(length)
}

impl<'a> BlockCursor<'a> {
    /// A cursor at `pointer`, inflating ahead the blocks up to the one `end` points into.
    fn seek(
        data: &'a CompressedFile,
        pointer: u64,
        end: u64,
    ) -> Result<BlockCursor<'a>, ReadsError> {
        let address = vfp::block_address(pointer);
        let until = vfp::block_address(end);
        let mut cursor = BlockCursor {
            data,
            reader: None,
            // One block is not worth a thread.
            ahead: (until > address).then(|| Ahead {
                prefetch: Prefetch::new(data.clone(), address, until),
                address,
                blocks: VecDeque::new(),
            }),
            block_address: address,
            next_address: address,
            block: Vec::new(),
            offset: 0,
            batched: false,
            scratch: Vec::new(),
        };
        cursor.load_block(address)?;
        cursor.offset = vfp::block_offset(pointer) as usize;
        Ok(cursor)
    }

    fn load_block(&mut self, address: u64) -> Result<bool, ReadsError> {
        if address >= self.data.len() {
            return Ok(false);
        }
        if let Some(ahead) = &mut self.ahead {
            match ahead.block(address)? {
                Some((length, data)) => {
                    self.block_address = address;
                    self.next_address = address + length;
                    self.block = data;
                    self.offset = 0;
                    return Ok(true);
                }
                None => self.ahead = None,
            }
        }
        // Where the prefetch has no block for this address, a tail cursor inflates a batch at a time.
        if self.batched && address == self.next_address && address != self.block_address {
            let end = frames(self.data, address, STREAM_BLOCKS).unwrap_or(address);
            let bytes = match end > address {
                true => self
                    .data
                    .get(address, (end - address) as usize)
                    .ok()
                    .flatten(),
                false => None,
            };
            if let Some(Ok(inflated)) = bytes.map(|bytes| htsjdk_bgzf::read::decompress_all(&bytes))
            {
                self.block_address = address;
                self.next_address = end;
                self.block = inflated;
                self.offset = 0;
                // The serial reader is behind the batch now.
                self.reader = None;
                return Ok(true);
            }
        }
        // The reader carries on from the block before; anywhere else is a new one.
        let reader = match &mut self.reader {
            Some(reader) if address == self.next_address && self.block_address != address => reader,
            reader => reader.insert(self.data.blocks_from(address)),
        };
        match reader
            .next_block()
            .map_err(|e| ReadsError::Malformed(format!("{e:?}")))?
        {
            None => Ok(false),
            Some(block) => {
                self.block_address = address;
                self.next_address = address + block.block_compressed_size as u64;
                self.block = block.data;
                self.offset = 0;
                Ok(true)
            }
        }
    }

    /// The virtual pointer of the next byte, matching `getFilePointer`: a pointer never dangles
    /// past the end of a block, it becomes the next block's zero offset.
    fn virtual_pos(&self) -> u64 {
        if self.offset >= self.block.len() {
            vfp::make_file_pointer(self.next_address, 0).unwrap_or(0)
        } else {
            vfp::make_file_pointer(self.block_address, self.offset as u32).unwrap_or(0)
        }
    }

    /// Appends up to `n` bytes to `out`, crossing into following blocks as needed, and answers
    /// how many it appended.
    ///
    /// A short count is the stream ending, and the caller decides what that means: the length
    /// word ending short is the end of the records, and a record BODY ending short is
    /// `RuntimeEOFException`. Both need the count, which is why this returns what it read rather
    /// than `None`.
    fn read_up_to(&mut self, n: usize, out: &mut Vec<u8>) -> Result<usize, ReadsError> {
        let mut read = 0;
        while read < n {
            if self.offset >= self.block.len() {
                let next = self.next_address;
                if !self.load_block(next)? {
                    return Ok(read);
                }
                // An empty block (the BGZF terminator) is not the end of the stream by itself.
                if self.block.is_empty() && self.next_address >= self.data.len() {
                    return Ok(read);
                }
                continue;
            }
            let take = (n - read).min(self.block.len() - self.offset);
            out.extend_from_slice(&self.block[self.offset..self.offset + take]);
            self.offset += take;
            read += take;
        }
        Ok(read)
    }

    /// Steps over the record at hand, undecoded, when it ends before `wanted`: one the interval
    /// filter would drop and stay where it is.
    fn pass_before(&mut self, wanted: &QueryInterval) -> bool {
        let at_hand = &self.block[self.offset.min(self.block.len())..];
        let passed = length_before(at_hand, wanted);
        self.offset += passed.unwrap_or(0);
        passed.is_some()
    }

    fn next_record<T>(
        &mut self,
        decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
    ) -> Result<Option<T>, ReadsError> {
        // A record whole in the block at hand meets no boundary, so no read below can come up
        // short on it: it is decoded where it lies rather than copied out first.
        let at_hand = &self.block[self.offset.min(self.block.len())..];
        if let Some(length) = at_hand.first_chunk::<4>() {
            let block_size = i32::from_le_bytes(*length);
            if block_size >= FIXED_BLOCK_SIZE as i32 && at_hand.len() >= 4 + block_size as usize {
                let end = 4 + block_size as usize;
                let record = decode(&at_hand[..end]);
                self.offset += end;
                return record;
            }
        }
        let mut bytes = std::mem::take(&mut self.scratch);
        bytes.clear();
        let record = match self.gather_record(&mut bytes) {
            Ok(true) => decode(&bytes),
            Ok(false) => Ok(None),
            Err(error) => Err(error),
        };
        self.scratch = bytes;
        record
    }

    /// The record's length word and body into `bytes`, read as `BAMRecordCodec.decode` reads
    /// them: false where the length itself ends short.
    fn gather_record(&mut self, bytes: &mut Vec<u8>) -> Result<bool, ReadsError> {
        if self.read_up_to(4, bytes)? < 4 {
            // `BAMRecordCodec.decode` catches the EOF on the LENGTH and answers null, which is
            // how a traversal ends rather than how it fails.
            return Ok(false);
        }
        let block_size = i32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        // A length under the fixed block size, negative ones included, never reaches a read at
        // all: `BAMRecordCodec.decode` compares it first and raises `SAMFormatException`, which is
        // what `BamRecord::decode` answers with the bytes it was given.
        if (block_size as usize) < FIXED_BLOCK_SIZE || block_size < 0 {
            self.read_up_to(block_size.max(0) as usize, bytes)?;
            return Ok(true);
        }
        // The body is read in TWO calls, and which one runs out decides the numbers the
        // exception carries: the fixed block first, then the variable part after it. So a
        // stream with a hundred bytes left and a length of a gigabyte reports the SECOND
        // call, expecting the length less the fixed block and having received what was left
        // after it.
        let fixed = self.read_up_to(FIXED_BLOCK_SIZE, bytes)?;
        if fixed < FIXED_BLOCK_SIZE {
            return Err(ReadsError::PrematureEof {
                expected: FIXED_BLOCK_SIZE as i64,
                received: fixed,
                file: String::new(),
            });
        }
        let rest_length = block_size as usize - FIXED_BLOCK_SIZE;
        let rest = self.read_up_to(rest_length, bytes)?;
        if rest < rest_length {
            // The EOF here is not caught: `BinaryCodec.readBytes` raises, and the file it
            // names is filled in by the caller, which is the one that knows the path.
            return Err(ReadsError::PrematureEof {
                expected: rest_length as i64,
                received: rest,
                file: String::new(),
            });
        }
        Ok(true)
    }
}

/// `BamRecord::decode`, and the two fields a record can hold elsewhere or not at all: a CIGAR of
/// more operators than a record counts is in its `CG` tag, behind one of the same lengths, and a
/// first quality of 0xFF says that there are none, whatever follows it. A tag that holds no such
/// CIGAR stays one, for [`ask_for_cigar`] to refuse.
pub fn decode_record(bytes: &[u8]) -> Result<Option<(BamRecord, usize)>, DecodeError> {
    let Some((mut record, used)) = BamRecord::decode(bytes)? else {
        return Ok(None);
    };
    if record.base_qualities.first() == Some(&0xff) {
        record.base_qualities.clear();
    }
    if let Ok(Some(long)) = cigar_in_tag(&record) {
        record.cigar = long;
        record.tags.remove(cg_tag());
    }
    Ok(Some((record, used)))
}

/// `BAMRecord.extractCigarFromCGAttribute`: the CIGAR in the `CG` tag of a record whose own stands
/// for one, if it does, or what it throws at a tag that is no such CIGAR.
fn cigar_in_tag(record: &BamRecord) -> Result<Option<Cigar>, JavaException> {
    let sentinel = &record.cigar;
    if !is_sentinel_cigar(sentinel, record.read_bases.len() as u32) {
        return Ok(None);
    }
    let Some(TagValue::IntArray { values, .. }) = record.tags.get(cg_tag()) else {
        return Ok(None);
    };
    let operators = values.iter().map(|&value| {
        let (length, op) = (value as u32 >> 4, value as u32 & 0xf);
        let element = Op::from_binary(op).map(|op| CigarElement { length, op });
        element.ok_or_else(|| JavaException {
            class: "java.lang.IllegalArgumentException",
            message: format!("Unrecognized CigarOperator: {op}"),
        })
    });
    let long = Cigar::new(operators.collect::<Result<_, _>>()?);
    let count = long.num_elements();
    let lengths = [
        (
            "reference",
            sentinel.reference_length(),
            long.reference_length(),
        ),
        ("read", sentinel.read_length(), long.read_length()),
    ];
    let refusal = if count <= MAX_CIGAR_OPERATORS {
        format!(
            "Only Cigar with > {MAX_CIGAR_OPERATORS} operators should be placed in CG tag. Found \
             {count} operators. "
        )
    } else if let Some((name, short, long)) = lengths.iter().find(|(_, short, long)| short != long)
    {
        format!(
            "Sentinel cigar and CG cigar should have the same {name} length. Found {short} and \
             {long}."
        )
    } else {
        return Ok(Some(long));
    };
    Err(JavaException {
        class: "java.lang.IllegalStateException",
        message: format!("{refusal}\n Here's the Cigar:\n{}", long.to_text()),
    })
}

/// `BAMRecord.getCigar` for the first time, which throws where the `CG` tag belies the CIGAR.
pub fn ask_for_cigar(record: &BamRecord) {
    if let Err(JavaException { class, message }) = cigar_in_tag(record) {
        throw(class, message);
    }
}

/// `BAMRecordCodec.decode` on one record's bytes, its length word first.
fn decoded(bytes: &[u8]) -> Result<Option<BamRecord>, ReadsError> {
    match decode_record(bytes) {
        Ok(Some((record, _))) => Ok(Some(record)),
        Ok(None) => Ok(None),
        Err(e) => Err(ReadsError::Malformed(format!("{e:?}"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// GATK 4.7.0.0's CountBasesSpark leaves the second read out: a read with no qualities is not
    /// well formed.
    #[test]
    fn a_long_cigar_comes_out_of_its_tag_and_no_quality_follows_a_first_that_is_none() {
        let operators = |count: u32| {
            let element = |at: u32| CigarElement {
                length: 1,
                op: [Op::M, Op::I][at as usize % 2],
            };
            Cigar::new((0..count).map(element).collect())
        };
        let read = |cigar: Cigar| BamRecord {
            read_name: "long".to_string(),
            reference_index: 0,
            alignment_start: 1000,
            read_bases: vec![b'A'; cigar.read_length() as usize],
            base_qualities: vec![30; cigar.read_length() as usize],
            cigar,
            ..BamRecord::default()
        };
        let mut lean = Lean::new(lean_record::Fields {
            bases: true,
            tags: &[],
        });
        let long = read(operators(MAX_CIGAR_OPERATORS as u32 + 1));
        let bytes = long.encode().unwrap();
        assert_eq!(decode_record(&bytes).unwrap().unwrap().0, long);
        assert!(lean.decode(&bytes).is_none());

        let mut short = read(operators(4));
        short.base_qualities = vec![0xff, 30, 30, 30];
        let bytes = short.encode().unwrap();
        short.base_qualities.clear();
        assert_eq!(decode_record(&bytes).unwrap().unwrap().0, short);
        assert_eq!(**lean.decode(&bytes).unwrap(), short);

        // What htsjdk throws at a tag that is no CIGAR of the lengths the record's own gives it.
        let mut lying = read(Cigar::decode(&[(10 << 4) | 4, (10 << 4) | 3]).unwrap());
        let tag = |first: i32, count: usize| {
            let mut values = vec![0; count];
            values[0] = first;
            values
        };
        let most = MAX_CIGAR_OPERATORS;
        for (values, refusal) in [
            (
                tag(5 << 4, 2),
                "Only Cigar with > 65535 operators should be placed in CG tag. Found 2 operators. \
                 \n Here's the Cigar:\n5M0M",
            ),
            (
                tag(0, most + 1),
                "Sentinel cigar and CG cigar should have the same reference length. Found 10 and \
                 0.\n Here's the Cigar:\n0M0M",
            ),
            (
                tag((10 << 4) | 2, most + 1),
                "Sentinel cigar and CG cigar should have the same read length. Found 10 and 0.\n \
                 Here's the Cigar:\n10D0M",
            ),
            (vec![15], "Unrecognized CigarOperator: 15"),
        ] {
            let unsigned = true;
            let tag = TagValue::IntArray { values, unsigned };
            lying.tags.insert(cg_tag(), tag);
            let back = decode_record(&lying.encode().unwrap()).unwrap().unwrap().0;
            assert_eq!(back, lying);
            let message = cigar_in_tag(&back).err().unwrap().message;
            assert!(message.starts_with(refusal), "{message:.200}");
        }
    }

    /// A record passed over undecoded is one the interval filter drops for lying before the
    /// interval, and every such record is, but for those it leaves to the decoder: the unmapped, and
    /// one whose CIGAR may be in its tag.
    #[test]
    fn a_record_is_passed_over_when_the_filter_would_drop_it() {
        let cigars = [
            "10M",
            "3S7M",
            "2M5D3M",
            "4M20N6M",
            "2H4=1X5=",
            "5M3I2M1P1M",
            "6S",
            "10S5N",
            "",
        ];
        let mut passed = 0;
        for cigar in cigars {
            let in_a_tag = cigar == "10S5N";
            for (reference_index, alignment_start, flags) in [
                (0, 50, 0),
                (1, 50, 0),
                (1, 95, 16),
                (2, 1, 0),
                (1, 50, 4),
                (-1, 0, 4),
            ] {
                let cigar = htsjdk_bam::text_parse::parse_cigar(cigar).unwrap_or_default();
                let bases = cigar.read_length() as usize;
                let record = BamRecord {
                    read_name: "read".to_string(),
                    flags,
                    reference_index,
                    alignment_start,
                    cigar,
                    read_bases: vec![b'A'; bases],
                    base_qualities: vec![30; bases],
                    ..BamRecord::default()
                };
                let bytes = [record.encode().unwrap(), vec![7; 9]].concat();
                for start in 40..130 {
                    let wanted = QueryInterval {
                        reference_index: 1,
                        start,
                        end: start + 3,
                    };
                    let before =
                        compare_interval_to_record(&wanted, &record) == IntervalComparison::After;
                    let passes = before && flags & 4 == 0 && !in_a_tag;
                    let expected = passes.then_some(bytes.len() - 9);
                    assert_eq!(
                        length_before(&bytes, &wanted),
                        expected,
                        "{record:?} {start}"
                    );
                    assert_eq!(length_before(&bytes[..bytes.len() - 10], &wanted), None);
                    passed += usize::from(expected.is_some());
                }
            }
        }
        assert!(passed > 1000, "{passed}");
    }

    /// Records cut across blocks at awkward places come back as they went in, whether a record
    /// sits whole in its block (decoded in place) or crosses into the next (gathered); a body
    /// cut short names the second read's numbers, as before either path existed.
    #[test]
    fn a_cursor_reads_records_whole_or_across_blocks_alike() {
        use htsjdk_bgzf::BgzfWriter;
        use std::io::Write as _;
        let records: Vec<BamRecord> = (0..40)
            .map(|i| BamRecord {
                read_name: format!("read{i}"),
                flags: 4,
                read_bases: vec![b'A'; i * 7 % 90],
                base_qualities: vec![30; i * 7 % 90],
                ..BamRecord::default()
            })
            .collect();
        let encoded: Vec<Vec<u8>> = records.iter().map(|r| r.encode().unwrap()).collect();
        let stream = encoded.concat();
        let path = std::env::temp_dir().join(format!("block-cursor-{}.bam", std::process::id()));
        let read = |bytes: &[u8], cut: usize| {
            let mut file = Vec::new();
            for chunk in bytes.chunks(cut) {
                let mut block = BgzfWriter::new(Vec::new());
                block.write_all(chunk).unwrap();
                file.extend(block.into_inner_without_terminator().unwrap());
            }
            file.extend(BgzfWriter::new(Vec::new()).into_inner().unwrap());
            std::fs::write(&path, &file).unwrap();
            let compressed = CompressedFile::open(&path).unwrap();
            let mut cursor = BlockCursor::seek(&compressed, 0, u64::MAX).unwrap();
            let mut got = Vec::new();
            let end = loop {
                match cursor.next_record(&mut decoded) {
                    Ok(Some(record)) => got.push(record.encode().unwrap()),
                    other => break other.map(|_| ()),
                }
            };
            (got, end)
        };
        let last_rest = encoded.last().unwrap().len() - 4 - FIXED_BLOCK_SIZE;
        for cut in [13, 36, 37, 64, 500, 1 << 16] {
            assert_eq!(read(&stream, cut), (encoded.clone(), Ok(())), "cut {cut}");
            let (got, end) = read(&stream[..stream.len() - 5], cut);
            assert_eq!(got, encoded[..encoded.len() - 1], "cut {cut}, short");
            assert_eq!(
                end,
                Err(ReadsError::PrematureEof {
                    expected: last_rest as i64,
                    received: last_rest - 5,
                    file: String::new(),
                }),
                "cut {cut}, short"
            );
        }
        std::fs::remove_file(&path).unwrap();
    }

    fn interval(reference_index: i32, start: i32, end: i32) -> QueryInterval {
        QueryInterval {
            reference_index,
            start,
            end,
        }
    }

    #[test]
    fn a_local_split_stops_at_the_block_size_and_the_slop_keeps_a_tenth() {
        let mib = 1024 * 1024;
        // 35 MiB over 32 is under the slop, and 36 is over it; asking for more changes nothing.
        assert_eq!(disq_path_splits(35 * mib, 0, false), vec![(0, 35 * mib)]);
        assert_eq!(
            disq_path_splits(36 * mib, 64 * mib as i32, false),
            vec![(0, 32 * mib), (32 * mib, 36 * mib)]
        );
        assert_eq!(disq_path_splits(0, 0, false), Vec::new());
        // NIO has no slop and no block size.
        assert_eq!(
            disq_path_splits(11, 5, true),
            vec![(0, 5), (5, 10), (10, 11)]
        );
    }

    #[test]
    fn an_sbi_holds_its_count_then_its_offsets() {
        let mut bytes = b"SBI\x01".to_vec();
        bytes.extend_from_slice(&[0; 56]);
        bytes.extend_from_slice(&2i64.to_le_bytes());
        bytes.extend_from_slice(&7i64.to_le_bytes());
        bytes.extend_from_slice(&9i64.to_le_bytes());
        assert_eq!(load_sbi(&bytes).unwrap(), vec![7, 9]);
    }

    #[test]
    fn an_sbi_chunk_is_the_offsets_between_its_ceilings() {
        let offsets = [1 << 16, 100 << 16, (100 << 16) + 7, 300 << 16];
        let chunk = sbi_chunk(&offsets, 0, 200).unwrap();
        assert_eq!((chunk.start, chunk.end), (1 << 16, 300 << 16));
        // No offset starts between them, so the split is empty.
        assert_eq!(sbi_chunk(&offsets, 101, 200), None);
        // An end past the last offset's block stops at that offset.
        assert_eq!(sbi_chunk(&offsets, 301, 400), None);
    }

    #[test]
    fn abutting_intervals_merge_so_a_read_is_returned_once() {
        let merged = optimize_intervals(&[interval(0, 201, 300), interval(0, 100, 200)]);
        assert_eq!(merged, vec![interval(0, 100, 300)]);
    }

    #[test]
    fn a_zero_end_swallows_what_follows_it_on_the_same_contig() {
        let merged = optimize_intervals(&[interval(0, 100, 0), interval(0, 150, 200)]);
        assert_eq!(merged, vec![interval(0, 100, 0)]);
    }

    #[test]
    fn intervals_on_different_contigs_never_merge() {
        let merged = optimize_intervals(&[interval(1, 1, 10), interval(0, 1, 10)]);
        assert_eq!(merged, vec![interval(0, 1, 10), interval(1, 1, 10)]);
    }

    #[test]
    fn region_to_bins_always_includes_bin_zero() {
        let bins = region_to_bins(1, 100).unwrap();
        assert!(bins.contains(&0));
        // 1-based [1,100] falls in the first 16 kb window, bin 4681.
        assert!(bins.contains(&4681));
        assert!(region_to_bins(100, 1).is_none());
    }

    #[test]
    fn the_linear_index_bounds_a_query_and_missing_entries_do_not() {
        let linear = vec![100u64, 200, 300];
        assert_eq!(minimum_offset(&linear, 1), 100);
        assert_eq!(minimum_offset(&linear, 16_385), 200);
        assert_eq!(minimum_offset(&linear, 1_000_000), 0);
    }
}
