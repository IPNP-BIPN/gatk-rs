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
//! The index is [`crate::bam_index`]'s, under the rule in
//! `docs/a-library-first-and-gatks-rules-on-top.md`: a bin's chunk list is what the format
//! says it is. Everything that decides *which records come back* is ported here: `regionToBins`,
//! the linear-index minimum offset, `optimizeChunkList`, the interval optimisation and the
//! record filter. Records are decompressed by `htsjdk-bgzf` and decoded by `htsjdk-bam`, which
//! are this programme's own ports, because what a record *is* is htsjdk's decision.

use std::borrow::Borrow;
use std::collections::{BTreeMap, VecDeque};
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::{Arc, Mutex, OnceLock};
use std::thread::JoinHandle;

use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::{SamHeader, SequenceRecord};
use htsjdk_bam::record::{cg_tag, is_sentinel_cigar, BamRecord, DecodeError, MAX_CIGAR_OPERATORS};
use htsjdk_bam::tag::TagValue;
use htsjdk_bam::text_parse::ValidationStringency;
use htsjdk_bgzf::read::{BgzfError, BgzfReader};
use htsjdk_bgzf::vfp;

use crate::bam_index::BamIndex;
use crate::interval::SimpleInterval;
use crate::java_exception::JavaException;
use crate::lean_record::{self, AsRead, Lean};
use crate::read_validation::{decode_header, report, sequence_name, HeaderError, Validation};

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
    /// Any other exception the reference throws, by its class and its message.
    Thrown {
        class: &'static str,
        message: String,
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
    /// What `BlockCompressedInputStream` calls it in its refusals.
    name: Arc<str>,
    /// Whether it is Disq that opens it, as a stream, whose name `BinaryCodec` does not know.
    streamed: bool,
}

/// What Hadoop's `Path` makes of a local file as the command line has it.
pub fn hadoop_path(input: &str) -> String {
    let local = input.strip_prefix("file://").unwrap_or(input);
    let absolute = std::path::absolute(local).unwrap_or_else(|_| local.into());
    let mut path = PathBuf::new();
    for part in absolute.components() {
        match part {
            std::path::Component::ParentDir => {
                path.pop();
            }
            part => path.push(part),
        }
    }
    format!("file:{}", path.display())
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

impl Seek for At<'_> {
    fn seek(&mut self, to: SeekFrom) -> std::io::Result<u64> {
        self.pos = match to {
            SeekFrom::Start(at) => at,
            SeekFrom::Current(by) => self.pos.saturating_add_signed(by),
            SeekFrom::End(by) => self.file.len()?.saturating_add_signed(by),
        };
        Ok(self.pos)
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
            name: named_path(path).into(),
            streamed: false,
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
    fn blocks_from(&self, address: u64) -> BlockReader<'_> {
        BgzfReader::new(crate::damaged_input::Blocks::new(self.reader_at(address)))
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

fn malformed(error: impl std::fmt::Display) -> ReadsError {
    ReadsError::Malformed(format!("{error}"))
}

/// The blocks of a file, in order.
type BlockReader<'a> = BgzfReader<crate::damaged_input::Blocks<BufReader<At<'a>>>>;

impl CompressedFile {
    /// Whether a block that holds something comes at `address`, past the empty ones.
    fn data_follows(&self, mut address: u64) -> Result<bool, ReadsError> {
        while let Some(head) = self.get(address, 18)? {
            if !htsjdk_bgzf::read::is_valid_block_header(&head) {
                return Ok(false);
            }
            let length = u64::from(u16::from_le_bytes([head[16], head[17]])) + 1;
            address += length;
            // `ISIZE`, which ends a block.
            let size = self.get(address.saturating_sub(4), 4)?;
            if size.is_none_or(|size| size != [0; 4]) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// What `BinaryCodec` lets out of the block at `at`, which `BlockCompressedInputStream` refuses.
    fn refused(&self, error: BgzfError, at: u64) -> ReadsError {
        // The first block is read through a stream without a name, to see whether this is a BAM.
        let file: &str = match at == 0 && !self.streamed {
            true => "data stream",
            false => &self.name,
        };
        let (class, message) = match error {
            // Also what the reader makes of a block that is whole and leaves its data no byte.
            BgzfError::PrematureEnd => (self.block_length(at))
                .and_then(|length| self.get(at, length as usize).ok()?)
                .and_then(|block| crate::damaged_input::block(&block, file).err())
                .unwrap_or_else(|| {
                    let class = "htsjdk.samtools.FileTruncatedException";
                    (class, format!("Premature end of file: {file}"))
                }),
            BgzfError::IncorrectHeaderSize
            | BgzfError::UnexpectedBlockLength(_)
            | BgzfError::InvalidFilePointer(_)
            | BgzfError::Io(_) => (
                "htsjdk.samtools.util.RuntimeIOException",
                match self.streamed {
                    true => "Read error; BinaryCodec in readmode; streamed file (filename not \
                             available)"
                        .to_string(),
                    false => format!("Read error; BinaryCodec in readmode; file: {file}"),
                },
            ),
            // `inflateBlock` looks at the size before `unzipBlock` looks at the header.
            BgzfError::InvalidGzipHeader => match self.declared_size(at) {
                Some(size) if size < 0 => (
                    "htsjdk.samtools.util.RuntimeIOException",
                    format!("{file} has invalid uncompressedLength: {size}"),
                ),
                _ => (SAM_FORMAT, "Invalid GZIP header".to_string()),
            },
            BgzfError::BlockSizeDisagreement { declared, .. } if declared > i32::MAX as usize => (
                "htsjdk.samtools.util.RuntimeIOException",
                format!(
                    "{file} has invalid uncompressedLength: {}",
                    declared as u32 as i32
                ),
            ),
            BgzfError::BlockSizeDisagreement { .. } => {
                (SAM_FORMAT, "Did not inflate expected amount".to_string())
            }
            BgzfError::CrcMismatch { .. } => (SAM_FORMAT, "CRC mismatch".to_string()),
            // igzip's words for zlib's.
            BgzfError::Inflate(why) => {
                let what = if why.contains("too far back") {
                    "lookback distance"
                } else if why.contains("invalid literal/length code")
                    || why.contains("invalid distance code")
                {
                    "deflate symbol"
                } else {
                    "deflate block"
                };
                (
                    "java.lang.RuntimeException",
                    format!("Invalid {what} found."),
                )
            }
        };
        ReadsError::Thrown { class, message }
    }

    /// The length of the block at `at`, as its header's bytes give it, whatever they are.
    fn block_length(&self, at: u64) -> Option<u64> {
        let header = self.get(at, 18).ok()??;
        Some(u64::from(u16::from_le_bytes([header[16], header[17]])) + 1)
    }

    /// The inflated size the block at `at` ends with.
    fn declared_size(&self, at: u64) -> Option<i32> {
        let last = (at + self.block_length(at)?).checked_sub(4)?;
        let size = self.get(last, 4).ok()??;
        Some(i32::from_le_bytes(size.try_into().ok()?))
    }

    /// What `BlockCompressedInputStream.seek` refuses at `at`, whose `IOException` a
    /// `BAMFileReader`'s iterator wraps under its own message.
    fn seek_refused(&self, error: BgzfError, at: u64) -> ReadsError {
        let file = &self.name;
        let message = match error {
            BgzfError::InvalidFilePointer(at) => format!("Invalid file pointer: {at} for {file}"),
            BgzfError::IncorrectHeaderSize => format!("Incorrect header size for file: {file}"),
            BgzfError::UnexpectedBlockLength(length) => {
                format!("Unexpected compressed block length: {length} for {file}")
            }
            // A block too short for its own header is passed over for the bytes after that header.
            // shortcut: so is an empty one, for which `at` stays; only a file with something else
            // than a block after a terminator the index points at would tell.
            other => {
                let short = self.block_length(at).is_some_and(|length| length < 18);
                return self.refused(other, if short { at + 18 } else { at });
            }
        };
        ReadsError::Thrown {
            class: "htsjdk.samtools.util.RuntimeIOException",
            message,
        }
    }
}

pub const SAM_FORMAT: &str = "htsjdk.samtools.SAMFormatException";
const RUNTIME_EOF: &str = "htsjdk.samtools.util.RuntimeEOFException";

/// The contigs that lines of SAM text name and their header lacks, with the index each is given.
/// htsjdk keeps the name, and goes on with it until the read reaches a writer.
static UNKNOWN_CONTIGS: Mutex<BTreeMap<String, i32>> = Mutex::new(BTreeMap::new());

/// The index of the contig `name`, which its header lacks: past those of any header.
pub fn unknown_contig(name: &str) -> i32 {
    let mut contigs = UNKNOWN_CONTIGS.lock().expect("no one panics with it");
    let next = i32::MAX - contigs.len() as i32;
    *contigs.entry(name.to_string()).or_insert(next)
}

/// The name [`unknown_contig`] gave `index` for.
fn unknown_name(index: i32) -> Option<String> {
    let contigs = UNKNOWN_CONTIGS.lock().expect("no one panics with it");
    let mut contigs = contigs.iter();
    Some(contigs.find(|(_, known)| **known == index)?.0.clone())
}

/// `SAMRecord.setHeaderStrict`, which each read goes through to a writer: the refusal of one whose
/// contig, or whose mate's, is an [`unknown_contig`].
pub fn ask_for_contigs(contigs: [i32; 2]) -> Result<(), ReadsError> {
    // No header has a billion.
    let mut unknown = contigs.into_iter().filter(|index| *index > i32::MAX / 2);
    match unknown.find_map(unknown_name) {
        None => Ok(()),
        Some(name) => Err(ReadsError::Thrown {
            class: "java.lang.IllegalArgumentException",
            message: format!("Reference index for '{name}' not found in sequence dictionary."),
        }),
    }
}

/// What `BAMRecordCodec.decode` throws over a record [`BamRecord::decode`] refuses.
fn record_refused(error: DecodeError) -> ReadsError {
    let (class, message) = match error {
        DecodeError::InvalidRecordLength(length) => {
            (SAM_FORMAT, format!("Invalid record length: {length}"))
        }
        DecodeError::UnknownCigarOperator(operator) => (
            "java.lang.IllegalArgumentException",
            format!("Unrecognized CigarOperator: {operator}"),
        ),
        // The record is as long as it says and its fields are not.
        DecodeError::Truncated { .. } => ("java.lang.IndexOutOfBoundsException", String::new()),
        DecodeError::MalformedTags(why) => {
            let (exception, message) = why.split_once(": ").unwrap_or((&why, ""));
            let class = match exception {
                "BufferUnderflowException" => "java.nio.BufferUnderflowException",
                "NegativeArraySizeException" => "java.lang.NegativeArraySizeException",
                "NumberFormatException" => "java.lang.NumberFormatException",
                _ => SAM_FORMAT,
            };
            (class, message.to_string())
        }
    };
    ReadsError::Thrown { class, message }
}

/// Where `BinaryCodec` runs out in a record of `length` bytes whose stream holds `received` of
/// them: `BAMRecordCodec.decode` reads its fixed fields one by one, then the rest at once.
fn cut_record(length: usize, received: usize) -> ReadsError {
    let mut received = received;
    let fields = [4, 4, 1, 1, 2, 2, 2, 4, 4, 4, 4, length - FIXED_BLOCK_SIZE];
    for expected in fields {
        if received < expected {
            return ReadsError::PrematureEof {
                expected: expected as i64,
                received,
                file: String::new(),
            };
        }
        received -= expected;
    }
    unreachable!("the record is cut")
}

/// As long as a block with nothing in it is, at the most.
const EMPTY_BLOCK: u64 = 31;

/// The refusal of a BAM, `file`, with an empty block between two of its records. That is the mark of
/// a file's end, and htsjdk takes it for one.
pub fn ends_early(file: &str) -> ReadsError {
    ReadsError::Thrown {
        class: crate::java_exception::PORT_LIMITATION,
        message: format!(
            "{file} has the block that marks the end of a file between two of its reads, as files \
             put end to end have. GATK stops there and leaves out the rest without a message. This \
             message is the port's own and not GATK's."
        ),
    }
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
        // An empty block has its say, which the inflated bytes of a batch would not show.
        if length <= EMPTY_BLOCK || end + length > compressed.len() {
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
                            refusal = Some(file.refused(error, at));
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

/// [`read_header`] of the BAM at `path`, for a tool that copies its blocks and opens no source.
pub fn bam_header(path: &Path) -> Result<(SamHeader, Vec<HeaderError>, usize), ReadsError> {
    let file = CompressedFile::open(path)?;
    // Its stream has the file's name.
    read_header(&file).map_err(|error| match error {
        ReadsError::Thrown { class, message } => ReadsError::Thrown {
            class,
            message: message.replace("data stream", &file.name),
        },
        error => error,
    })
}

/// `BAMFileReader.readHeader`, inflating only the blocks the header spans: the header, what is wrong
/// with it, and where the records start.
fn read_header(
    compressed: &CompressedFile,
) -> Result<(SamHeader, Vec<HeaderError>, usize), ReadsError> {
    let mut blocks = compressed.blocks_from(0);
    let mut inflated = Vec::new();
    // `BinaryCodec.readBytes`, whose stream the header's reader gives no name.
    let (mut at, mut address) = (0, 0);
    let mut read = |length: i32| -> Result<Vec<u8>, ReadsError> {
        let length = usize::try_from(length).map_err(|_| ReadsError::Thrown {
            class: "java.lang.StringIndexOutOfBoundsException",
            message: format!("offset 0, count {length}, length 16"),
        })?;
        // `BlockCompressedInputStream.read` ends at an empty block with what it has, and is asked
        // for the rest; one that begins with an empty block says the file is at its end.
        let (mut received, mut taken) = (0, 0);
        while received < length {
            if inflated.len() == at + received {
                let block = blocks.next_block();
                let block = block.map_err(|error| compressed.refused(error, address))?;
                address += (block.as_ref()).map_or(0, |block| block.block_compressed_size as u64);
                match block.filter(|block| !block.data.is_empty()) {
                    Some(block) => inflated.extend_from_slice(&block.data),
                    None if taken > 0 => {
                        taken = 0;
                        continue;
                    }
                    None => {
                        return Err(ReadsError::Thrown {
                            class: RUNTIME_EOF,
                            message: format!(
                                "Premature EOF. Expected {length} but only received {received}; \
                                 BinaryCodec in readmode; streamed file (filename not available)"
                            ),
                        })
                    }
                }
            }
            let some = (inflated.len() - at - received).min(length - received);
            received += some;
            taken += some;
        }
        at += length;
        Ok(inflated[at - length..at].to_vec())
    };
    let int = |bytes: Vec<u8>| i32::from_le_bytes(bytes.try_into().expect("four bytes"));
    // `BinaryCodec.readString`: a character per byte.
    let string = |bytes: Vec<u8>| bytes.into_iter().map(char::from).collect::<String>();
    let refused = |message: String| {
        Err(ReadsError::Thrown {
            class: SAM_FORMAT,
            message: format!("{message} file {}", compressed.name),
        })
    };
    let illegal = |message: String| ReadsError::Thrown {
        class: "java.lang.IllegalArgumentException",
        message,
    };
    // `SAMSequenceDictionary.addSequence`, which takes a name once.
    let each_once = |sequences: &[SequenceRecord]| {
        let mut names = std::collections::HashSet::new();
        match sequences.iter().find(|record| !names.insert(&record.name)) {
            Some(again) => Err(illegal(format!(
                "Cannot add sequence that already exists in SAMSequenceDictionary: {}",
                again.name
            ))),
            None => Ok(()),
        }
    };

    if read(4)? != b"BAM\x01" {
        return Err(ReadsError::Thrown {
            class: "java.io.IOException",
            message: "Invalid BAM file header".to_string(),
        });
    }
    let length = int(read(4)?);
    let (mut header, errors) = decode_header(&string(read(length)?))?;
    let count = int(read(4)?);
    // The text may name no sequence, and then the binary ones are the header's.
    let binary_only = header.sequences.is_empty();
    if !binary_only && count != header.sequences.len() as i32 {
        return refused(format!(
            "Number of sequences in text header ({}) != number of sequences in binary header \
             ({count}) for",
            header.sequences.len()
        ));
    }
    if count < 0 {
        return Err(illegal(format!("Illegal Capacity: {count}")));
    }
    for index in 0..count as usize {
        let length = int(read(4)?);
        if length <= 1 {
            return refused("Invalid BAM file header: missing sequence name in".to_string());
        }
        let name = string(read(length - 1)?);
        let name = sequence_name(&name);
        // `readByte`, whose own words count nothing.
        read(1).map_err(|error| match error {
            ReadsError::Thrown {
                class: RUNTIME_EOF, ..
            } => ReadsError::Thrown {
                class: RUNTIME_EOF,
                message: "Premature EOF; BinaryCodec in readmode; streamed file (filename not \
                          available)"
                    .to_string(),
            },
            error => error,
        })?;
        let length = int(read(4)?);
        if binary_only {
            header.sequences.push(SequenceRecord::new(name, length));
        } else if header.sequences[index].name != name {
            return refused(format!(
                "For sequence {index}, text and binary have different names in"
            ));
        } else if header.sequences[index].length != length {
            return refused(format!(
                "For sequence {index}, text and binary have different lengths in"
            ));
        }
    }
    if binary_only {
        each_once(&header.sequences)?;
    }
    Ok((header, errors, at))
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

/// What htsjdk's refusals call the file at `path`: `Path.toString`, which `GATKPath.toPath` made
/// absolute, or the URL.
pub fn named_path(path: &Path) -> String {
    let text = path.to_string_lossy();
    if htsjdk_nio::is_remote(&text) {
        return text.into_owned();
    }
    let local = Path::new(text.strip_prefix("file://").unwrap_or(&text));
    let absolute = std::path::absolute(local).unwrap_or_else(|_| local.to_path_buf());
    absolute.display().to_string()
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
    let (mut blocks, mut address) = (compressed.blocks_from(0), 0);
    let mut start = Vec::new();
    while !decides(&start) {
        let block = blocks.next_block();
        match block.map_err(|error| compressed.refused(error, address))? {
            Some(block) => {
                start.extend_from_slice(&block.data);
                address += block.block_compressed_size as u64;
            }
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
    /// The BAM, which a [`Decoded`] source has only once something asked for it.
    bam: std::sync::OnceLock<Bam>,
    decoded: Option<Decoded>,
    header: SamHeader,
    /// What [`Self::validating`] says of a BAM's header.
    header_errors: Vec<HeaderError>,
    /// The path the BAM was opened from, which a `RuntimeEOFException` names.
    path: String,
    /// The virtual pointer no record before which is read: Disq's guessed first record for a
    /// Spark tool, once a traversal has asked for it, and 0, which clips nothing, for everything
    /// else.
    split_start: std::sync::OnceLock<u64>,
    /// `ReadsPathDataSource.traverseUnmapped`: `-L unmapped` was given, so a walker's traversal
    /// ends with the unplaced unmapped reads. Like the reference's, it is part of the traversal
    /// bounds the data source holds rather than an argument of each traversal.
    traverse_unmapped: bool,
    /// [`Self::sort_tags`] was called.
    sorts_tags: bool,
    /// Whether the CIGAR of each read is asked for, which is when htsjdk refuses one of a BAM that
    /// its `CG` tag belies.
    asks_for_cigars: bool,
    /// [`Self::read_by_disq`] was called.
    by_disq: bool,
    /// What [`Self::validating`] asked for.
    validation: Option<Arc<Validation>>,
    /// The other inputs when `--input` named more than one: this source is the first, its header
    /// the merged one, and its traversals `MergingSamRecordIterator`'s over every input.
    merge: Option<Box<Merge>>,
}

struct Bam {
    compressed: CompressedFile,
    /// Where the records start in the inflated stream, which is the header's length.
    records_start: usize,
    index: Option<BamIndex>,
    /// The answer of [`ReadsDataSource::disq_index`].
    asked_by_disq: OnceLock<Result<(), ReadsError>>,
}

/// A file's records, decoded as they are asked for.
pub type DecodedRecords = Box<dyn Iterator<Item = Result<BamRecord, ReadsError>>>;

/// Decodes a file from its start: every record in file order, or at least the records that overlap
/// the intervals. The flag says that they are only counted: [`ReadsDataSource::only_count`].
pub type Decode =
    Box<dyn Fn(Option<&[QueryInterval]>, bool) -> Result<DecodedRecords, ReadsError> + Send + Sync>;

/// Writes the same records as a BAM and opens it, with its index when the file has one.
pub type Transcode = Box<dyn Fn() -> Result<ReadsDataSource, ReadsError> + Send + Sync>;

/// How a file that is not a BAM is read: decoded where one traversal of it is enough, transcoded
/// to a BAM where random access is wanted.
struct Decoded {
    decode: Decode,
    transcode: Transcode,
    indexed: bool,
    /// Whether an interval query was already answered by decoding; a second one transcodes.
    queried: std::sync::Mutex<bool>,
    /// See [`ReadsDataSource::scan`].
    scanned: bool,
    counted: bool,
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
    /// Where the inputs' dictionaries differ, one per input: the place in the merged dictionary of
    /// each of its contigs. Empty where they are the same.
    pub contigs: Vec<Vec<i32>>,
    pub order: MergeOrder,
}

/// `MergingSamRecordIterator.getComparator`, by the merged header's sort order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MergeOrder {
    Coordinate,
    Queryname,
    /// The reference orders records by `System.identityHashCode`, a number the Java machine draws
    /// for each object: any input may be next, and what else the machine did decides. Here the
    /// inputs follow each other, one of the orders the reference may give.
    Unsorted,
    /// `SO:unknown`, or a value htsjdk does not know, has no comparator: the first comparison of
    /// two inputs throws.
    Unknown,
}

struct Merge {
    others: Vec<ReadsDataSource>,
    /// The first input's own header, in whose dictionary its records and index count.
    header: SamHeader,
    tables: MergeTables,
}

/// `SAMFileHeader.setAttribute`, which the header's parsing calls: an `SO` that names no order becomes
/// `unknown`, and is written so.
fn with_known_order(mut header: SamHeader) -> SamHeader {
    let orders = [
        "unsorted",
        "queryname",
        "coordinate",
        "duplicate",
        "unknown",
    ];
    if (header.attributes.get("SO")).is_some_and(|order| !orders.contains(&order)) {
        header.attributes.set("SO", "unknown");
    }
    header
}

impl ReadsDataSource {
    /// Open a BAM and its `.bai`, which must exist: GATK raises a `UserException` naming the
    /// `samtools index` command rather than falling back to a linear scan.
    pub fn open(bam: &Path, bai: &Path) -> Result<ReadsDataSource, ReadsError> {
        let mut source = Self::open_unindexed(bam)?;
        source.load_index(bai)?;
        Ok(source)
    }

    fn from_bam(compressed: CompressedFile, path: &Path) -> Result<ReadsDataSource, ReadsError> {
        let (header, header_errors, records_start) = read_header(&compressed)?;
        let bam = Bam {
            compressed,
            records_start,
            index: None,
            asked_by_disq: OnceLock::new(),
        };
        Ok(ReadsDataSource {
            bam: bam.into(),
            decoded: None,
            header: with_known_order(header),
            header_errors,
            path: named_path(path),
            split_start: 0u64.into(),
            traverse_unmapped: false,
            sorts_tags: false,
            asks_for_cigars: true,
            by_disq: false,
            validation: None,
            merge: None,
        })
    }

    /// A source over the file at `path` that is not a BAM, `header` being the file's own and
    /// `indexed` whether it can be queried by interval.
    pub fn decoded(
        path: &Path,
        header: SamHeader,
        indexed: bool,
        decode: Decode,
        transcode: Transcode,
    ) -> ReadsDataSource {
        ReadsDataSource {
            bam: std::sync::OnceLock::new(),
            decoded: Some(Decoded {
                decode,
                transcode,
                indexed,
                queried: std::sync::Mutex::new(false),
                scanned: false,
                counted: false,
            }),
            header: with_known_order(header),
            header_errors: Vec::new(),
            path: named_path(path),
            split_start: 0u64.into(),
            traverse_unmapped: false,
            sorts_tags: false,
            asks_for_cigars: false,
            by_disq: false,
            validation: None,
            merge: None,
        }
    }

    /// The BAM, made now if this is a [`Decoded`] source nothing asked it of before.
    fn bam(&self) -> Result<&Bam, ReadsError> {
        if let (None, Some(decoded)) = (self.bam.get(), &self.decoded) {
            // Held while transcoding, so that threads asking at once transcode once.
            let _transcoding = decoded.queried.lock().expect("no query panicked");
            if self.bam.get().is_none() {
                let made = (decoded.transcode)()?.bam.into_inner();
                let _ = self.bam.set(made.expect("a transcoded source is a BAM"));
            }
        }
        Ok(self.bam.get().expect("a source is a BAM or decoded"))
    }

    /// How to decode the records, while that is cheaper than going through a BAM.
    fn decoding(&self) -> Option<&Decoded> {
        self.decoded.as_ref().filter(|_| self.bam.get().is_none())
    }

    /// Answers an interval query as Disq does over SAM text: the whole file read, with no index, and
    /// the reads kept that the intervals overlap, unplaced ones among them when those are wanted.
    pub fn scan(&mut self) {
        if let Some(decoded) = &mut self.decoded {
            decoded.scanned = true;
        }
    }

    /// Whether [`Self::scan`] was asked for, so that a query also gives the unplaced reads.
    pub fn scans(&self) -> bool {
        self.decoded.as_ref().is_some_and(|decoded| decoded.scanned)
    }

    /// The half of `setTraversalBounds` that says whether the unplaced unmapped reads are wanted.
    pub fn set_traverse_unmapped(&mut self, traverse_unmapped: bool) {
        self.traverse_unmapped = traverse_unmapped;
    }

    /// For a tool that sets a tag of every read, which is then written with its tags in htsjdk's
    /// order: a BAM's records are put in it before they are decoded, and need no parsing for it.
    pub fn sort_tags(&mut self) {
        self.sorts_tags = true;
        for other in self.merge.iter_mut().flat_map(|merge| &mut merge.others) {
            other.sort_tags();
        }
    }

    /// The source of a BAM, whose header is validated at `stringency` as the one of `file`, and its
    /// records as they are read. To be asked while the header is still the file's own.
    pub fn validating(
        self,
        file: &str,
        stringency: ValidationStringency,
    ) -> Result<Self, ReadsError> {
        report(&self.header_errors, Some(file), stringency)?;
        let validation = Validation::new(&self.header, stringency, false);
        Ok(self.validated_by(validation))
    }

    /// The source of a CRAM, of whose reads `validation` is asked once they are transcoded: its own
    /// decode validates those it gives.
    pub fn validated_by(self, validation: Option<Arc<Validation>>) -> Self {
        ReadsDataSource { validation, ..self }
    }

    /// [`Self::open_unindexed`] by Disq's driver, whose reader calls the file `input`, as the
    /// command line has it.
    pub fn open_as_disq(path: &Path, input: &str) -> Result<ReadsDataSource, ReadsError> {
        let mut file = CompressedFile::open(path)?;
        file.name = input.into();
        file.streamed = true;
        Self::from_bam(file, path)
    }

    /// The reads come through Disq's iterators, which hold one read fewer under a query, and whose
    /// readers call the file what Hadoop makes of `input`.
    pub fn read_by_disq(&mut self, input: &str) {
        self.by_disq = true;
        if let Some(bam) = self.bam.get_mut() {
            bam.compressed.name = hadoop_path(input).into();
            bam.compressed.streamed = true;
        }
    }

    /// The reads are for a caller that asks for the CIGAR of none.
    pub fn leave_cigars(&mut self) {
        self.asks_for_cigars = false;
        if let Some(merge) = &mut self.merge {
            merge.others.iter_mut().for_each(Self::leave_cigars);
        }
    }

    /// For a tool that only counts reads. A file that is decoded is read and checked as whole as for
    /// any other tool, but its records may hold no name, no tag but the read group, and an `N` for
    /// each base; the flags, places, cigar, qualities and insert size are their own.
    pub fn only_count(&mut self) {
        // Several inputs are merged by the names too.
        if let (Some(decoded), None) = (&mut self.decoded, &self.merge) {
            decoded.counted = true;
        }
    }

    /// Whether the records come from the bytes of one BAM, as they are there.
    pub fn is_bam(&self) -> bool {
        self.merge.is_none() && self.decoding().is_none() && !self.sorts_tags
    }

    /// Whether a walker's traversal of this source ends with the unplaced unmapped reads.
    pub fn traverses_unmapped(&self) -> bool {
        self.traverse_unmapped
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
    pub fn open_unindexed(path: &Path) -> Result<ReadsDataSource, ReadsError> {
        Self::from_bam(CompressedFile::open(path)?, path)
    }

    /// The index [`Self::open`] reads, or the source stays unindexed. What is wrong inside it is
    /// refused by a query, as htsjdk opens it then.
    pub fn load_index(&mut self, index: &Path) -> Result<(), ReadsError> {
        let bytes = read_path(index).map_err(|e| ReadsError::Io(e.to_string()))?;
        self.set_index(BamIndex::new(bytes, index))
    }

    /// `SamReaderFactory.Option.CACHE_FILE_BASED_INDEXES`, for a source whose index is loaded.
    pub fn cache_index(&mut self) {
        let index = self.bam.get_mut().and_then(|bam| bam.index.as_mut());
        index.into_iter().for_each(BamIndex::cache);
    }

    /// [`Self::load_index`] for Disq, whose driver opens the index before any task.
    pub fn load_index_as_disq(&mut self, index: &Path) -> Result<(), ReadsError> {
        let bytes = read_path(index).map_err(|e| ReadsError::Io(e.to_string()))?;
        self.set_index(BamIndex::of_stream(bytes, index)?)
    }

    /// What Disq asks of the index at the start of each task that has intervals: where the last
    /// linear bin starts, and how many reads have no place, which has to be there.
    fn disq_index(&self) -> Result<(), ReadsError> {
        let bam = self.bam()?;
        let Some(index) = bam.index.as_ref().filter(|_| self.by_disq) else {
            return Ok(());
        };
        let asked = bam.asked_by_disq.get_or_init(|| {
            index.start_of_last_linear_bin()?;
            index.no_coordinate().map(|_| ())
        });
        asked.clone()
    }

    /// [`Self::load_index`] from `.bai` bytes already in memory.
    pub fn load_index_bytes(&mut self, bai: &[u8]) -> Result<(), ReadsError> {
        self.set_index(BamIndex::new(bai.to_vec(), Path::new("")))
    }

    fn set_index(&mut self, index: BamIndex) -> Result<(), ReadsError> {
        self.bam()?;
        self.bam.get_mut().expect("just made").index = Some(index);
        Ok(())
    }

    /// `indicesAvailable`: whether every input's index was loaded, so that an interval query can be
    /// answered.
    pub fn has_index(&self) -> bool {
        let indexed = match (self.bam.get(), &self.decoded) {
            (None, Some(decoded)) => decoded.indexed,
            (bam, _) => bam.is_some_and(|bam| bam.index.is_some()),
        };
        let mut others = self.merge.iter().flat_map(|merge| &merge.others);
        indexed && others.all(Self::has_index)
    }

    /// The header the tool sees, in place of the one the BAM bytes carry: a source transcoded
    /// from SAM text or CRAM keeps its file's header rather than the one a BAM writer stamps.
    pub fn with_header(mut self, header: SamHeader) -> Self {
        self.header = with_known_order(header);
        self
    }

    /// The source named after `path`, which a `RuntimeEOFException` prints: a BAM transcoded to
    /// a scratch file is still the input the user named.
    pub fn named(mut self, path: &Path) -> Self {
        self.path = named_path(path);
        self
    }

    /// A BAM built in memory, as SAM text and CRAM are transcoded, read like a file: it is written
    /// to the temporary directory and unlinked once open, so the source holds a descriptor and the
    /// file is gone when the source is.
    pub fn from_bam_bytes(path: &Path, bam: &[u8]) -> Result<ReadsDataSource, ReadsError> {
        let io = |error: std::io::Error| ReadsError::Io(error.to_string());
        let directory = std::env::temp_dir();
        let (scratch, mut file) =
            crate::temporary::make_in(&directory, ".gatk-rs-transcoded.", ".bam", |path| {
                std::fs::File::create_new(path)
            })
            .map_err(io)?;
        std::io::Write::write_all(&mut file, bam).map_err(io)?;
        let opened = CompressedFile::open(&scratch);
        let _ = std::fs::remove_file(&scratch);
        Ok(ReadsDataSource {
            // Only a `BAMRecord` looks for its CIGAR in the tag.
            asks_for_cigars: false,
            ..Self::from_bam(opened?, path)?
        })
    }

    pub fn header(&self) -> &SamHeader {
        &self.header
    }

    /// The header of this source's own file, where [`Self::header`] is the merged one's.
    fn own_header(&self) -> &SamHeader {
        (self.merge.as_ref()).map_or(&self.header, |merge| &merge.header)
    }

    /// A record read, its references resolved against the header as `new BAMRecord` resolves
    /// them; or its refusal, with the file a `RuntimeEOFException` names, which the cursor cannot
    /// know.
    fn resolved<T: Borrow<BamRecord>>(
        &self,
        read: Result<Option<T>, ReadsError>,
    ) -> Result<Option<T>, ReadsError> {
        let record = match read {
            Err(ReadsError::PrematureEof {
                expected, received, ..
            }) => {
                return Err(ReadsError::PrematureEof {
                    expected,
                    received,
                    file: self.path.clone(),
                })
            }
            read => read?,
        };
        if let Some(record) = record.as_ref().map(T::borrow) {
            let known = -1..self.own_header().sequences.len() as i32;
            for index in [record.reference_index, record.mate_reference_index] {
                // A scratch BAM holds what the SAM text it was made of did.
                if !known.contains(&index) && unknown_name(index).is_none() {
                    return Err(ReadsError::Thrown {
                        class: "java.lang.IllegalArgumentException",
                        message: format!(
                            "Reference name for '{index}' not found in sequence dictionary."
                        ),
                    });
                }
            }
        }
        Ok(record)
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
        self.query_within_iter(intervals, self.split_start()?, u64::MAX)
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
        if self.merge.is_none() {
            return self.merged_or(|source| source.query_within_one(intervals, from, to));
        }
        // `getIntervalsOverlappingReader`, for more than one input: each is asked for the intervals that
        // end within its own contig of that name, where a single one refuses a contig it lacks.
        self.merged_or(|source| {
            let contigs = &source.own_header().sequences;
            let known = |at: &&SimpleInterval| {
                (contigs.iter()).any(|contig| contig.name == at.contig && at.end <= contig.length)
            };
            let intervals: Vec<_> = intervals.iter().filter(known).cloned().collect();
            source.query_within_one(&intervals, from, to)
        })
    }

    /// How far on a contig a query may ask for more than is wanted and leave no read out. Several
    /// inputs are asked only for what ends within their contig, whose length is one where they have the
    /// same dictionary; where they have not, no query is wider than what is wanted.
    fn widest(&self, contig: &str) -> i32 {
        match &self.merge {
            None => i32::MAX,
            Some(merge) if merge.tables.contigs.is_empty() => {
                let mut contigs = self.header.sequences.iter();
                contigs
                    .find(|one| one.name == contig)
                    .map_or(0, |one| one.length)
            }
            Some(_) => 0,
        }
    }

    fn query_within_one(
        &self,
        intervals: &[SimpleInterval],
        from: u64,
        to: u64,
    ) -> Result<Records<'_>, ReadsError> {
        let converted = intervals
            .iter()
            .map(|i| convert_simple_interval_to_query_interval(i, self.own_header()));
        if self.scans() {
            let records = match (from, to) {
                (0, u64::MAX) => self.records_all_one()?,
                (start, end) => self.read_chunk_iter(&Chunk { start, end }),
            };
            // An interval on a contig the file does not know overlaps nothing.
            let known: Vec<_> = converted.filter_map(Result::ok).collect();
            return Ok(self.records(Kind::Scan {
                records: Box::new(records),
                intervals: optimize_intervals(&known),
            }));
        }
        let converted: Result<Vec<_>, _> = converted.collect();
        let optimized = optimize_intervals(&converted?);
        if optimized.is_empty() {
            return Ok(self.records(Kind::Done));
        }

        if !self.has_index() {
            // An answer of no reads would pass for one: the tools refuse such an input before they
            // query it, in words of their own.
            return Err(ReadsError::Thrown {
                class: "org.broadinstitute.hellbender.exceptions.UserException",
                message: format!(
                    "Cannot query reads data source by interval unless all files are \
                     indexed\nPlease index all input files:\n\nsamtools index {}\n",
                    self.path
                ),
            });
        }

        if let Some(decoded) = self.decoding() {
            // A walker asks once, for all its intervals. A caller asking again is seeking about,
            // which decodes a whole container each time, so it is given the BAM.
            let first = (from, to) == (0, u64::MAX)
                && !std::mem::replace(
                    &mut *decoded.queried.lock().expect("no query panicked"),
                    true,
                );
            if first {
                return Ok(self.records(Kind::Decoded {
                    records: (decoded.decode)(Some(&optimized), decoded.counted)?,
                    filter: Some(IntervalFilter::new(&optimized, false)),
                }));
            }
        }

        self.disq_index()?;
        // BAMFileReader.getFileSpan: one span per interval, merged with minimumOffset 0.
        let bam = self.bam()?;
        let mut spans = Vec::new();
        for interval in &optimized {
            let Some(index) = &bam.index else { break };
            let contig = interval.reference_index;
            let length = usize::try_from(contig).ok();
            let length = length.and_then(|contig| self.own_header().sequences.get(contig));
            let bounds = (interval.start, interval.end);
            spans.extend(index.span(contig, length.map(|one| one.length), bounds)?);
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
        self.disq_index()?;
        let bam = self.bam()?;
        let start = match self.start_of_last_linear_bin()? {
            Some(pointer) => pointer,
            // Disq (a source with a split start is one Disq cut) asks the index for the last
            // linear bin and, when there is none, reads no unplaced reads at all.
            None if self.split_start()? != 0 => return Ok(self.records(Kind::Done)),
            // No mapped reads in the file, so start at the first record.
            None => self.first_record_pointer()?,
        };
        let cursor =
            BlockCursor::seek(&bam.compressed, start, u64::MAX).map_err(|error| match error {
                ReadsError::Thrown {
                    class: class @ "htsjdk.samtools.util.RuntimeIOException",
                    ..
                } => ReadsError::Thrown {
                    class,
                    message: "IOException seeking to unmapped reads".to_string(),
                },
                other => other,
            })?;
        Ok(self.records(Kind::Unmapped {
            cursor,
            reached: false,
        }))
    }

    /// `BAMIndex.getStartOfLastLinearBin`.
    pub fn start_of_last_linear_bin(&self) -> Result<Option<u64>, ReadsError> {
        match &self.bam()?.index {
            Some(index) => index.start_of_last_linear_bin(),
            None => Ok(None),
        }
    }

    /// The virtual pointer of the first record, which htsjdk keeps as `mFirstRecordPointer`.
    ///
    /// The header can span BGZF blocks, so this walks blocks counting decompressed bytes rather
    /// than assuming the records start in the first one.
    fn first_record_pointer(&self) -> Result<u64, ReadsError> {
        let bam = self.bam()?;
        let header_end = bam.records_start;
        let mut consumed = 0usize;
        let mut address = 0u64;
        let mut blocks = bam.compressed.blocks_from(0);
        while address < bam.compressed.len() {
            let block = blocks.next_block();
            let refused = |error| bam.compressed.refused(error, address);
            let Some(block) = block.map_err(refused)? else {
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
        if let Some(decoded) = self.decoding() {
            return Ok(self.records(Kind::Decoded {
                records: (decoded.decode)(None, decoded.counted)?,
                filter: None,
            }));
        }
        let bam = self.bam()?;
        let split_start = self.split_start()?;
        if split_start != 0 {
            let mut cursor = BlockCursor::seek(&bam.compressed, split_start, u64::MAX)?;
            cursor.batched = true;
            return Ok(self.records(Kind::Tail(cursor)));
        }
        Ok(self.records(Kind::Stream(Stream::new(
            &bam.compressed,
            bam.records_start,
        )?)))
    }

    /// Disq's `TraversalOverlapDetector`: an unmapped read has no contig, whatever its place, and
    /// `intervals` are in order and apart.
    fn is_wanted(&self, record: &BamRecord, intervals: &[QueryInterval]) -> bool {
        let (start, end) = (record.alignment_start, record.alignment_end());
        if record.read_unmapped() {
            return self.traverse_unmapped && start == 0;
        }
        let place = (record.reference_index, start);
        let first = intervals.partition_point(|at| (at.reference_index, at.end) < place);
        start <= end
            && intervals
                .get(first)
                .is_some_and(|at| at.reference_index == record.reference_index && at.start <= end)
    }

    fn records<'a>(&'a self, kind: Kind<'a>) -> Records<'a> {
        Records {
            source: self,
            kind,
            sorter: self.sorts_tags.then(TagSorter::default),
            validator: self.validation.as_deref().map(Validator::new),
            ahead: Default::default(),
        }
    }

    /// `ReadsPathDataSource` over several inputs: `first` and `others` in the order they were
    /// given, `header` the one `SamFileHeaderMerger` made of theirs, and `tables` its translations.
    pub fn merged(
        first: ReadsDataSource,
        others: Vec<ReadsDataSource>,
        header: SamHeader,
        tables: MergeTables,
    ) -> ReadsDataSource {
        ReadsDataSource {
            merge: Some(Box::new(Merge {
                others,
                header: first.header,
                tables,
            })),
            header,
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
        let (left, right) = (
            self.heads[a].as_ref().expect("queued"),
            self.heads[b].as_ref().expect("queued"),
        );
        match self.tables.order {
            MergeOrder::Queryname => htsjdk_bam::query_name::compare(left, right),
            MergeOrder::Coordinate if self.tables.contigs.is_empty() => {
                htsjdk_bam::coordinate::compare(left, right)
            }
            MergeOrder::Coordinate => (self.place(a, left).cmp(&self.place(b, right)))
                .then_with(|| compare_at_one_place(left, right)),
            MergeOrder::Unsorted | MergeOrder::Unknown => a.cmp(&b),
        }
    }

    /// `MergedSequenceDictionaryCoordinateOrderComparator.fileOrderCompare`: the contig's place in the
    /// merged dictionary, then the start. A read without a contig is placed on its mate's, which the
    /// comparator for one dictionary does not do, and one without either is last, whatever its start.
    fn place(&self, input: usize, record: &BamRecord) -> (bool, i32, i32) {
        let contigs = [record.reference_index, record.mate_reference_index];
        match contigs.into_iter().find(|contig| *contig != -1) {
            Some(contig) => {
                let merged = self.tables.contigs[input][contig as usize];
                (false, merged, record.alignment_start)
            }
            None => (true, 0, 0),
        }
    }

    /// `PriorityQueue.offer`: `siftUp`, which stops at a parent no greater.
    fn offer(&mut self, input: usize) -> Result<(), ReadsError> {
        let mut k = self.queue.len();
        if k > 0 && self.tables.order == MergeOrder::Unknown {
            return Err(ReadsError::Thrown {
                class: "java.lang.NullPointerException",
                message: "Cannot invoke \"Object.getClass()\" because \"this.comparator\" is null"
                    .to_string(),
            });
        }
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
        Ok(())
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
            self.offer(input)?;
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
        // `record.setHeader(merged)`, which looks both contigs up by their names.
        if let Some(contigs) = self.tables.contigs.get(input) {
            for contig in [
                &mut record.reference_index,
                &mut record.mate_reference_index,
            ] {
                if *contig != -1 {
                    *contig = contigs[*contig as usize];
                }
            }
        }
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

/// `SAMRecordCoordinateComparator.compare` for two records of one place. The mates' contigs are compared
/// by each input's own index, as the reference compares them: the merged dictionary is not asked.
fn compare_at_one_place(a: &BamRecord, b: &BamRecord) -> std::cmp::Ordering {
    let key = |read: &BamRecord| {
        (
            read.flags,
            read.mapping_quality,
            read.mate_reference_index,
            read.mate_alignment_start,
            read.inferred_insert_size,
        )
    };
    // Forward before reverse, which is `false` before `true`.
    let reverse = |read: &BamRecord| read.flags & 0x10 != 0;
    (reverse(a).cmp(&reverse(b)))
        .then_with(|| a.read_name.cmp(&b.read_name))
        .then_with(|| key(a).cmp(&key(b)))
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
    /// [`ReadsDataSource::widest`] on the contig.
    widest: i32,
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
            widest: 0,
            at: 0,
            held: Vec::new(),
        }
    }

    /// The kept reads of `source.query(&[interval])`, in its order.
    pub fn query(&mut self, interval: &SimpleInterval) -> Result<&[BamRecord], ReadsError> {
        // Asked again only where the contig changes: a window's end is never past it.
        let widest = match self.contig == interval.contig {
            true => self.widest,
            false => self.source.widest(&interval.contig),
        };
        if interval.end < interval.start || interval.end > widest {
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
            self.widest = widest;
            self.to = (interval.end)
                .max(interval.start.saturating_add(WINDOW_SPAN))
                .min(widest);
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
    sorter: Option<TagSorter>,
    validator: Option<Validator<'a>>,
    /// The records read and not handed out: one that does not decode is refused before them.
    ahead: std::collections::VecDeque<BamRecord>,
}

enum Kind<'a> {
    /// The inflated stream from the first record.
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
    /// A file that is not a BAM, through the interval filter when there is one.
    Decoded {
        records: DecodedRecords,
        filter: Option<IntervalFilter>,
    },
    /// The records that overlap the intervals, of a source that [`ReadsDataSource::scans`].
    Scan {
        records: Box<Records<'a>>,
        intervals: Vec<QueryInterval>,
    },
    /// Several inputs' records, merged.
    Merge(Box<Merging<'a>>),
    Done,
}

impl Iterator for Records<'_> {
    type Item = Result<BamRecord, ReadsError>;

    fn next(&mut self) -> Option<Self::Item> {
        let held = self.held();
        let Records {
            source,
            kind,
            sorter,
            validator,
            ahead,
        } = self;
        let mut decode = |bytes: &[u8]| decoded(sorted_tags(sorter, bytes));
        let next = loop {
            match advance(kind, source, validator, &mut decode) {
                Ok(Some(record)) if ahead.len() < held => ahead.push_back(record),
                Ok(Some(record)) => {
                    ahead.push_back(record);
                    break Ok(ahead.pop_front());
                }
                Ok(None) => {
                    *kind = Kind::Done;
                    break Ok(ahead.pop_front());
                }
                Err(error) => {
                    // An error ends the traversal, as the `Vec` forms' `?` did.
                    *kind = Kind::Done;
                    ahead.clear();
                    break Err(error);
                }
            }
        };
        if let (Ok(Some(record)), true) = (&next, source.asks_for_cigars) {
            ask_for_cigar(record);
        }
        next.transpose()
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

    /// The records as their bytes, for a caller that decodes them on other threads, refused here
    /// where [`Iterator::next`] refuses them. They are looked at without their bases and with no tag
    /// but `RG`. Unless they may be `lean`, or where the source makes them itself, they are decoded
    /// here.
    pub fn undecoded(
        mut self,
        lean: bool,
    ) -> impl Iterator<Item = Result<AsRead, ReadsError>> + 'a {
        let lean = lean && self.source.is_bam();
        let held = self.held();
        // One for each read not handed out, and for the one that the caller has: none is made anew.
        let mut leans: Vec<Lean> = (0..held + 2).map(|_| Lean::new(VALIDATED)).collect();
        let mut ahead = std::collections::VecDeque::new();
        std::iter::from_fn(move || {
            if !lean {
                return Some(self.next()?.map(AsRead::from));
            }
            let (source, validator) = (self.source, &mut self.validator);
            let mut decode = |bytes: &[u8]| {
                leans.rotate_left(1);
                let read = match AsRead::new(bytes, &mut leans[0], |bytes, _| Some(bytes.into())) {
                    Some(read) => Some(read),
                    None => source.resolved(decoded(bytes))?.map(AsRead::from),
                };
                if let (Some(read), Some(validator)) = (&read, validator.as_mut()) {
                    validator.check_read(read.borrow(), source.asks_for_cigars)?;
                }
                Ok(read)
            };
            while ahead.len() <= held && !matches!(self.kind, Kind::Done) {
                match self.kind.advance(source, &mut decode) {
                    Ok(Some(read)) => ahead.push_back(read),
                    Ok(None) => self.kind = Kind::Done,
                    Err(error) => {
                        self.kind = Kind::Done;
                        ahead.clear();
                        return Some(Err(error));
                    }
                }
            }
            let read: AsRead = ahead.pop_front()?;
            if source.asks_for_cigars {
                ask_for_cigar(read.borrow());
            }
            Some(Ok(read))
        })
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

    /// The next record with none read ahead of it, as [`Iterator::next`] reads them: what
    /// [`Self::position`] said before is where it starts.
    pub fn next_alone(&mut self) -> Option<Result<BamRecord, ReadsError>> {
        self.next_as(&mut decoded)
    }

    /// How many records are read before the first is handed out: `BAMFileIterator.mNextRecord`, and
    /// under a query the two iterators around it that hold a record too, one of which Disq does
    /// without. A merge holds one of each
    /// input, and a CRAM or SAM text none.
    pub fn held(&self) -> usize {
        match self.kind {
            Kind::Stream(_) | Kind::Tail(_) => 1,
            Kind::Chunks { filter: None, .. } => 1,
            Kind::Chunks { .. } if self.source.by_disq => 2,
            Kind::Chunks { .. } | Kind::Unmapped { .. } => 3,
            Kind::Decoded { .. } | Kind::Scan { .. } | Kind::Merge(_) | Kind::Done => 0,
        }
    }

    /// The next record as `decode` makes it of its bytes, at once: a caller that is refused the one
    /// after takes back the last [`Self::held`], which the iterator would not have handed out yet.
    /// `decode` is given the records too that the intervals then leave out, and none of those a
    /// source has decoded itself, for which [`ReadsDataSource::is_bam`] is false.
    pub fn next_as<T: Borrow<BamRecord> + From<BamRecord>>(
        &mut self,
        decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
    ) -> Option<Result<T, ReadsError>> {
        let next = advance(&mut self.kind, self.source, &mut self.validator, decode);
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
}

/// What [`Validator`] looks at.
const VALIDATED: lean_record::Fields = lean_record::Fields {
    bases: false,
    tags: &[*b"RG"],
};

/// Validates the records of one traversal, as `BAMFileIterator.advance` does each it reads.
struct Validator<'a> {
    validation: &'a Validation,
    lean: Lean,
    read: u64,
}

impl<'a> Validator<'a> {
    fn new(validation: &'a Validation) -> Self {
        Validator {
            validation,
            lean: Lean::new(VALIDATED),
            read: 0,
        }
    }

    fn check(&mut self, bytes: &[u8], asks_for_cigars: bool) -> Result<(), ReadsError> {
        let read = match self.lean.decode(bytes) {
            Some(read) => read.clone(),
            None => Rc::new(decoded(bytes)?.unwrap_or_default()),
        };
        self.check_read(&read, asks_for_cigars)
    }

    /// [`Self::check`] of a record already decoded, with at least what is [`VALIDATED`].
    fn check_read(&mut self, read: &BamRecord, asks_for_cigars: bool) -> Result<(), ReadsError> {
        self.read += 1;
        let refused = |message| ReadsError::Thrown {
            class: SAM_FORMAT,
            message,
        };
        self.validation
            .check(read, self.read, asks_for_cigars)
            .map_err(refused)
    }
}

/// [`Kind::advance`], each record validated as it is read when there is a `validator`.
fn advance<'a, T: Borrow<BamRecord> + From<BamRecord>>(
    kind: &mut Kind<'a>,
    source: &'a ReadsDataSource,
    validator: &mut Option<Validator<'a>>,
    decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
) -> Result<Option<T>, ReadsError> {
    let Some(validator) = validator else {
        return kind.advance(source, decode);
    };
    kind.advance(source, &mut |bytes: &[u8]| {
        let record = source.resolved(decode(bytes))?;
        if record.is_some() {
            validator.check(bytes, source.asks_for_cigars)?;
        }
        Ok(record)
    })
}

impl<'a> Kind<'a> {
    /// The next record, from `decode` where it is read from its blocks.
    fn advance<T: Borrow<BamRecord> + From<BamRecord>>(
        &mut self,
        source: &'a ReadsDataSource,
        decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
    ) -> Result<Option<T>, ReadsError> {
        match self {
            Kind::Done => Ok(None),
            Kind::Merge(merging) => Ok(merging.next_record()?.map(T::from)),
            Kind::Stream(stream) => source.resolved(stream.next_record(decode)),
            Kind::Tail(cursor) => source.resolved(cursor.next_record(decode)),
            Kind::Decoded { records, filter } => loop {
                let Some(record) = records.next().transpose()? else {
                    return Ok(None);
                };
                match filter
                    .as_mut()
                    .map(|filter| filter.compare_to_filter(&record))
                {
                    None | Some(FilterState::MatchesFilter) => return Ok(Some(record.into())),
                    Some(FilterState::ContinueIteration) => {}
                    Some(FilterState::StopIteration) => return Ok(None),
                }
            },
            Kind::Scan { records, intervals } => loop {
                let Some(record) = records.kind.advance(records.source, decode)? else {
                    return Ok(None);
                };
                if source.is_wanted(record.borrow(), intervals) {
                    return Ok(Some(record));
                }
            },
            Kind::Unmapped { cursor, reached } => loop {
                let Some(record) = source.resolved(cursor.next_record(decode))? else {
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
                    let reading = BlockCursor::seek(&source.bam()?.compressed, start, end)?;
                    *cursor = Some((reading, end));
                    continue;
                };
                if reading.virtual_pos() >= *end {
                    *cursor = None;
                    continue;
                }
                let wanted = match source.validation {
                    None => filter.as_ref().and_then(IntervalFilter::wanted),
                    // Every record read is checked, those before the interval too.
                    Some(_) => None,
                };
                let contigs = source.own_header().sequences.len() as i32;
                if wanted.is_some_and(|wanted| reading.pass_before(wanted, contigs)) {
                    continue;
                }
                // The stream's end is the iteration's, whatever chunks are left.
                let Some(record) = source.resolved(reading.next_record(decode))? else {
                    return Ok(None);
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
                    FilterState::StopIteration => {
                        // The iterator below the filter has read the one after by then.
                        let mut unfiltered = Kind::Chunks {
                            chunks: std::mem::take(chunks),
                            clip: *clip,
                            cursor: cursor.take(),
                            filter: None,
                        };
                        return unfiltered.advance(source, decode).map(|_| None);
                    }
                }
            },
        }
    }
}

/// The inflated stream from the first record.
struct Stream {
    file: CompressedFile,
    blocks: Prefetch,
    /// Where the next block is in the file.
    address: u64,
    buffer: Vec<u8>,
    at: usize,
    /// Where in `buffer` an empty block came, and the address after it.
    empty: VecDeque<(usize, u64)>,
    ended: bool,
}

/// How much decoded stream is kept before it is dropped from the front.
const STREAM_KEPT: usize = 4 << 20;

impl Stream {
    fn new(compressed: &CompressedFile, records_start: usize) -> Result<Stream, ReadsError> {
        let mut stream = Stream {
            file: compressed.clone(),
            blocks: Prefetch::new(compressed.clone(), 0, u64::MAX),
            address: 0,
            buffer: Vec::new(),
            at: 0,
            empty: VecDeque::new(),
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
            self.empty.retain(|(at, _)| *at >= self.at);
            for (at, _) in &mut self.empty {
                *at -= self.at;
            }
            self.at = 0;
        }
        while !self.ended && self.buffer.len() - self.at < wanted {
            let blocks = self.blocks.next()?;
            self.ended = blocks.is_empty();
            for (length, data) in blocks {
                self.address += length;
                if data.is_empty() {
                    self.empty.push_back((self.buffer.len(), self.address));
                }
                self.buffer.extend_from_slice(&data);
            }
        }
        Ok(())
    }

    fn next_record<T: From<BamRecord>>(
        &mut self,
        decode: &mut impl FnMut(&[u8]) -> Result<Option<T>, ReadsError>,
    ) -> Result<Option<T>, ReadsError> {
        let filled = self.fill(4);
        // An empty block where a record would start ends the reading, whatever comes after it.
        // shortcut: htsjdk refuses one inside a record too, where one of its fields starts.
        while self.empty.front().is_some_and(|(at, _)| *at < self.at) {
            self.empty.pop_front();
        }
        if let Some((_, address)) = self.empty.front().filter(|(at, _)| *at == self.at) {
            return match self.file.data_follows(*address)? {
                true => Err(ends_early(&self.file.name)),
                false => Ok(None),
            };
        }
        filled?;
        let have = &self.buffer[self.at..];
        if have.is_empty() {
            return Ok(None);
        }
        if have.len() >= 4 {
            let length = i32::from_le_bytes([have[0], have[1], have[2], have[3]]);
            if length >= FIXED_BLOCK_SIZE as i32 {
                // shortcut: a damaged length reads the rest of the stream to report what it holds;
                // a block that does not inflate on the way is refused by `fill` first.
                self.fill(4 + length as usize)?;
                let have = self.buffer.len() - self.at - 4;
                if have < length as usize {
                    return Err(cut_record(length as usize, have));
                }
                let end = self.at + 4 + length as usize;
                let record = decode(&self.buffer[self.at..end]);
                self.at = end;
                return record;
            }
        }
        // No record, or one whose length is refused, which `decode` might not look at.
        Ok(decoded(&self.buffer[self.at..])?.map(T::from))
    }
}

impl ReadsDataSource {
    /// A BAM and, under intervals, its `.bai`, inflating the header's blocks and no others: the
    /// whole file inflated at once is what a split exists to avoid.
    pub fn open_for_splits(path: &Path, bai: Option<&Path>) -> Result<ReadsDataSource, ReadsError> {
        match bai {
            Some(bai) => Self::open(path, bai),
            None => Self::open_unindexed(path),
        }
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
        let compressed = &self.bam()?.compressed;
        let splits = disq_path_splits(compressed.len() as i64, split_size, use_nio);
        let sbi_path = format!("{}.sbi", self.path);
        if Path::new(&sbi_path).exists() {
            let bytes = std::fs::read(&sbi_path).map_err(|e| ReadsError::Io(e.to_string()))?;
            let offsets = load_sbi(&bytes)?;
            return Ok(splits
                .into_iter()
                .map(|(start, end)| sbi_chunk(&offsets, start, end))
                .collect());
        }
        let blocks = readers_block_table(compressed, u64::MAX)?;
        let total = blocks
            .last()
            .map_or(0, |block| block.linear as usize + block.size as usize);
        let mut stream = InflatedStream::new(compressed, &blocks, total);
        let mut window = ByteWindow::new(compressed);
        let sequences = &self.own_header().sequences;
        let lengths: Vec<i32> = sequences.iter().map(|s| s.length).collect();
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
    /// The guess is the task's, so what it cannot read is refused by the first traversal, and only
    /// the blocks it looks at are inflated: a damaged one after them is refused when the traversal
    /// comes to it.
    ///
    /// shortcut: one partition, which is what a file under the split size gets; a larger file is
    /// split and each split guesses its own start, which [`Self::disq_partitions`] does.
    pub fn with_disq_split_start(mut self) -> ReadsDataSource {
        self.split_start = std::sync::OnceLock::new();
        self
    }

    /// The field, guessed if it has not been.
    fn split_start(&self) -> Result<u64, ReadsError> {
        if let Some(start) = self.split_start.get() {
            return Ok(*start);
        }
        let start = match self.guessed_start(GUESSED_FIRST)? {
            Some(start) => start,
            // Nothing accepted: past every block, so nothing is read.
            None => match self.guessed_start(u64::MAX)? {
                Some(start) => start,
                None => {
                    vfp::make_file_pointer(self.bam()?.compressed.len(), 0).map_err(malformed)?
                }
            },
        };
        Ok(*self.split_start.get_or_init(|| start))
    }

    /// The first position the guesser accepts, over the blocks that hold the first `limit`
    /// inflated bytes. `None` too where the end of those blocks had a say, short of the file's.
    fn guessed_start(&self, limit: u64) -> Result<Option<u64>, ReadsError> {
        let compressed = &self.bam()?.compressed;
        let blocks = readers_block_table(compressed, limit)?;
        let total = blocks
            .last()
            .map_or(0, |block| block.linear + u64::from(block.size));
        let mut stream = InflatedStream::new(compressed, &blocks, total as usize);
        let sequences = &self.own_header().sequences;
        let lengths: Vec<i32> = sequences.iter().map(|s| s.length).collect();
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
        let block = reader.next_block();
        let Some(block) = block.map_err(|error| data.refused(error, address))? else {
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
                .map_err(|e| ReadsError::Malformed(format!("{e}")))?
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
                        .map_err(|e| ReadsError::Malformed(format!("{e}")))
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
    reader: Option<BlockReader<'a>>,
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
/// [`compare_interval_to_record`] puts `wanted` after it. What htsjdk refuses of a record it drops
/// is left to the decoder: a mate on none of the header's `contigs`, and an operator there is not.
/// Its other fields are not looked at: htsjdk decodes them only when they are asked for.
fn length_before(bytes: &[u8], wanted: &QueryInterval, contigs: i32) -> Option<usize> {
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
    if unmapped || reference < 0 || start < 0 || !(-1..contigs).contains(&word(24)) {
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
    if same && elements.iter().any(|[first, ..]| first & 15 > 8) {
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
        let loaded = cursor.load_block(address);
        cursor.offset = vfp::block_offset(pointer) as usize;
        if loaded.is_err() || cursor.offset >= cursor.block.len() {
            // No record starts here: the pointer is another file's, as an index that is not this
            // file's gives. `BlockCompressedInputStream.seek` takes some of those, and says where
            // it stands then.
            let mut reader = data.blocks_from(address);
            // `eof()` is the very end, and past it no pointer is good.
            let sought = match address > data.len() {
                true => Err(BgzfError::InvalidFilePointer(pointer)),
                false => reader.seek_virtual(pointer),
            };
            sought.map_err(|error| data.seek_refused(error, address))?;
            let pointer = reader.virtual_pos();
            cursor.ahead = None;
            cursor.reader = None;
            cursor.block.clear();
            cursor.next_address = vfp::block_address(pointer);
            cursor.block_address = cursor.next_address;
            cursor.load_block(cursor.next_address)?;
            cursor.offset = vfp::block_offset(pointer) as usize;
        }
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
            .map_err(|e| self.data.refused(e, address))?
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
    fn pass_before(&mut self, wanted: &QueryInterval, contigs: i32) -> bool {
        let at_hand = &self.block[self.offset.min(self.block.len())..];
        let passed = length_before(at_hand, wanted, contigs);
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
        while self.offset >= self.block.len() {
            if !self.load_block(self.next_address)? {
                return Ok(false);
            }
            if self.block.is_empty() {
                return match self.data.data_follows(self.next_address)? {
                    true => Err(ends_early(&self.data.name)),
                    false => Ok(false),
                };
            }
        }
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
        let read = self.read_up_to(block_size as usize, bytes)?;
        if read < block_size as usize {
            // The EOF here is not caught: `BinaryCodec.readBytes` raises, and the file it
            // names is filled in by the caller, which is the one that knows the path.
            return Err(cut_record(block_size as usize, read));
        }
        Ok(true)
    }
}

/// The buffers of [`ReadsDataSource::sort_tags`], kept from read to read.
#[derive(Default)]
struct TagSorter {
    /// Each tag's name, as the number htsjdk orders it by, and where its bytes are.
    tags: Vec<(i16, std::ops::Range<usize>)>,
    sorted: Vec<u8>,
}

/// The record `bytes` begin with, its tags sorted when there is a sorter and they are not; else, or
/// when they cannot be told apart, `bytes` as they are.
fn sorted_tags<'b>(sorter: &'b mut Option<TagSorter>, bytes: &'b [u8]) -> &'b [u8] {
    let Some(sorter) = sorter else {
        return bytes;
    };
    match sorter.sort(bytes) {
        Some(()) => &sorter.sorted,
        None => bytes,
    }
}

impl TagSorter {
    fn sort(&mut self, bytes: &[u8]) -> Option<()> {
        let length = |at: usize| -> Option<usize> {
            let word = bytes.get(at..at + 4)?.try_into().expect("four bytes");
            usize::try_from(i32::from_le_bytes(word)).ok()
        };
        let record = bytes.get(..length(0)?.checked_add(4)?)?;
        let cigar = u16::from_le_bytes(record.get(16..18)?.try_into().expect("two bytes"));
        let read_length = length(20)?;
        let start = (4 + FIXED_BLOCK_SIZE + usize::from(record[12]) + 4 * usize::from(cigar))
            .checked_add(read_length.div_ceil(2) + read_length)?;
        self.tags.clear();
        let mut in_order = true;
        let mut at = start;
        while at < record.len() {
            let value = record.get(at + 3..)?;
            let width = |kind: u8| match kind {
                b'A' | b'c' | b'C' => Some(1usize),
                b's' | b'S' => Some(2),
                b'i' | b'I' | b'f' => Some(4),
                _ => None,
            };
            let width = match record[at + 2] {
                b'Z' => value.iter().position(|&byte| byte == 0)? + 1,
                b'B' => width(*value.first()?)?
                    .checked_mul(length(at + 4)?)?
                    .checked_add(5)?,
                kind => width(kind)?,
            };
            if width > value.len() {
                return None;
            }
            let name = i16::from_le_bytes([record[at], record[at + 1]]);
            in_order &= self.tags.last().is_none_or(|(last, _)| *last < name);
            self.tags.push((name, at..at + 3 + width));
            at += 3 + width;
        }
        if in_order {
            return None;
        }
        // Of tags of one name the last read is the one kept, so they stay in the order read.
        self.tags.sort_by_key(|(name, _)| *name);
        self.sorted.clear();
        self.sorted.extend_from_slice(&record[..start]);
        for (_, tag) in &self.tags {
            self.sorted.extend_from_slice(&record[tag.clone()]);
        }
        Some(())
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
            message: Some(format!("Unrecognized CigarOperator: {op}")),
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
        message: Some(format!("{refusal}\n Here's the Cigar:\n{}", long.to_text())),
    })
}

/// `BAMRecord.getCigar` for the first time, which throws where the `CG` tag belies the CIGAR.
pub fn ask_for_cigar(record: &BamRecord) {
    if let Err(thrown) = cigar_in_tag(record) {
        thrown.throw();
    }
}

/// `BAMRecordCodec.decode` on one record's bytes, its length word first.
pub fn decoded(bytes: &[u8]) -> Result<Option<BamRecord>, ReadsError> {
    match decode_record(bytes) {
        Ok(Some((record, _))) => Ok(Some(record)),
        Ok(None) => Ok(None),
        Err(error) => Err(record_refused(error)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::tag::Tag;
    use htsjdk_bam::text_parse::parse_cigar;

    /// The blocks of `parts`, one each, an empty one where a part is empty, and where each ends.
    fn blocks_of(parts: &[&[u8]]) -> (Vec<u8>, Vec<u64>) {
        use std::io::Write as _;
        let (mut file, mut ends) = (Vec::new(), Vec::new());
        for part in parts {
            let mut block = htsjdk_bgzf::BgzfWriter::new(Vec::new());
            block.write_all(part).unwrap();
            file.extend(match part.is_empty() {
                true => block.into_inner().unwrap(),
                false => block.into_inner_without_terminator().unwrap(),
            });
            ends.push(file.len() as u64);
        }
        (file, ends)
    }

    fn compressed(name: &str, bytes: &[u8]) -> CompressedFile {
        let path = std::env::temp_dir().join(format!("{name}-{}.gz", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        let file = CompressedFile::open(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        file
    }

    #[test]
    fn data_follows_the_empty_blocks_or_does_not() {
        let (mut bytes, ends) = blocks_of(&[b"one", b"", b"", b"two", b""]);
        bytes.extend([7; 40]);
        let file = compressed("data-follows", &bytes);
        let follows = |at| file.data_follows(at).unwrap();
        assert_eq!(
            [0, ends[0], ends[1], ends[2]].map(follows),
            [true; 4],
            "{ends:?}"
        );
        assert_eq!([ends[3], ends[4]].map(follows), [false; 2]);
    }

    /// The frames taken at once stop before an empty block, a header that is none and the file's end.
    #[test]
    fn frames_end_where_the_blocks_one_by_one_would() {
        let text = [b"some words, ".repeat(9), b"and others, ".repeat(9)];
        let (bytes, ends) = blocks_of(&[&text[0], &text[1], b"", &text[0]]);
        let file = compressed("frames", &bytes);
        let to = |at, count| frames(&file, at, count).unwrap();
        assert_eq!([to(0, 1), to(0, 2), to(0, 9)], [ends[0], ends[1], ends[1]]);
        assert_eq!([to(ends[1], 9), to(ends[2], 9)], [ends[1], ends[3]]);
        assert_eq!(to(1, 9), 1);
        let cut = compressed("frames-cut", &bytes[..ends[1] as usize - 1]);
        assert_eq!(frames(&cut, 0, 9).unwrap(), ends[0]);
    }

    /// What a stream drops from its front moves the places of the empty blocks behind it.
    #[test]
    fn an_empty_block_keeps_its_place_when_the_front_is_dropped() {
        let part = vec![b'x'; 60_000];
        let (before, after) = (STREAM_KEPT / part.len() + 2, 3);
        let mut parts: Vec<&[u8]> = vec![b"start", b""];
        parts.extend(std::iter::repeat_n(&part[..], before));
        parts.push(b"");
        parts.extend(std::iter::repeat_n(&part[..], after));
        let (bytes, ends) = blocks_of(&parts);
        let mut stream = Stream::new(&compressed("stream", &bytes), 0).unwrap();
        let whole = 5 + (before + after) * part.len();
        stream.fill(whole).unwrap();
        let second = 5 + before * part.len();
        let expected = [(5, ends[1]), (second, ends[before + 2])];
        assert_eq!(stream.empty, expected);
        stream.at = STREAM_KEPT + 1;
        stream.fill(whole - stream.at).unwrap();
        assert_eq!(
            (stream.at, stream.buffer.len()),
            (0, whole - STREAM_KEPT - 1)
        );
        assert_eq!(stream.empty, [(second - STREAM_KEPT - 1, ends[before + 2])]);
    }

    #[test]
    fn a_long_cigar_comes_back_from_its_tag() {
        // 65,535 operations, which have their place, and one more.
        let most = "1M".to_string() + &"1I1P".repeat(MAX_CIGAR_OPERATORS / 2);
        for cigar in [most.clone(), most + "1M"] {
            let mut read = BamRecord {
                read_name: "long".to_string(),
                alignment_start: 7,
                cigar: parse_cigar(&cigar).unwrap(),
                ..BamRecord::default()
            };
            read.read_bases = vec![b'A'; read.cigar.read_length() as usize];
            read.tags.insert(Tag::new(b"XA"), TagValue::Char(b'x'));
            assert_eq!(decoded(&read.encode().unwrap()).unwrap(), Some(read));
        }
    }

    #[test]
    fn sorted_tags_are_the_list_a_changed_record_writes() {
        let plain = BamRecord {
            read_name: "read".to_string(),
            read_bases: b"ACG".to_vec(),
            base_qualities: vec![30; 3],
            ..BamRecord::default()
        }
        .encode()
        .unwrap();
        let record = |tags: &[&[u8]]| {
            let mut bytes = plain.clone();
            bytes.extend_from_slice(&tags.concat());
            let size = bytes.len() as i32 - 4;
            bytes[..4].copy_from_slice(&size.to_le_bytes());
            bytes
        };
        let changed = |bytes: &[u8]| {
            let (mut read, _) = BamRecord::decode(bytes).unwrap().unwrap();
            read.tags.remove(htsjdk_bam::tag::Tag::new(b"BI"));
            read.encode().unwrap()
        };
        let array = [&b"MLBS"[..], &2i32.to_le_bytes(), &[1, 0, 2, 0]].concat();
        let tags: [&[u8]; 6] = [
            b"XSi\x05\0\0\0",
            &array,
            b"RGZgroup\0",
            b"NMC\x01",
            b"MDZ3\0",
            b"XAAq",
        ];
        for (count, sorts) in [(6, true), (1, false), (0, false)] {
            let bytes = record(&tags[..count]);
            let mut sorter = Some(TagSorter::default());
            // What follows the record is the next one's, and is left alone.
            let after = [&bytes[..], b"next"].concat();
            let sorted = sorted_tags(&mut sorter, &after);
            assert_eq!(sorted.len(), bytes.len() + if sorts { 0 } else { 4 });
            assert_eq!(changed(sorted), changed(&bytes));
        }
        let repeated = record(&[b"XSAa", b"NMAb", b"XSAc"]);
        let mut sorter = Some(TagSorter::default());
        let sorted = changed(sorted_tags(&mut sorter, &repeated));
        assert_eq!(sorted, changed(&repeated));
        assert!(sorted.ends_with(b"NMAbXSAc"));
        // Tags that end past the record, or of no known type, are the decoder's to refuse.
        for broken in [&b"XSAaNMZb"[..], b"XSAaNMQb", b"XSAaNMi\x01", b"XSAaN"] {
            let bytes = record(&[broken]);
            let mut sorter = Some(TagSorter::default());
            assert_eq!(sorted_tags(&mut sorter, &bytes), &bytes[..]);
        }
    }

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
            let message = cigar_in_tag(&back).err().unwrap().message.unwrap();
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
                        length_before(&bytes, &wanted, 3),
                        expected,
                        "{record:?} {start}"
                    );
                    assert_eq!(length_before(&bytes[..bytes.len() - 10], &wanted, 3), None);
                    passed += usize::from(expected.is_some());
                }
            }
        }
        assert!(passed > 1000, "{passed}");
    }

    /// The file of a run beside this one, whose process id is the same in its own container, is
    /// left to it.
    #[test]
    fn a_transcoded_file_takes_no_name_in_use() {
        let id = std::process::id();
        let name = |n| std::env::temp_dir().join(format!(".gatk-rs-transcoded.{id}.{n}.bam"));
        for n in 0..64 {
            std::fs::write(name(n), "another's").unwrap();
        }
        let bam = htsjdk_bam::writer::BamWriter::new(Vec::new(), &SamHeader::default()).unwrap();
        ReadsDataSource::from_bam_bytes(Path::new("x.sam"), &bam.finish().unwrap()).unwrap();
        for n in 0..64 {
            assert_eq!(std::fs::read_to_string(name(n)).unwrap(), "another's");
            std::fs::remove_file(name(n)).unwrap();
        }
    }

    #[test]
    fn a_record_that_htsjdk_refuses_is_not_passed_over() {
        let record = BamRecord {
            read_name: "read".to_string(),
            reference_index: 1,
            alignment_start: 50,
            cigar: htsjdk_bam::text_parse::parse_cigar("10M").unwrap(),
            read_bases: vec![b'A'; 10],
            base_qualities: vec![30; 10],
            ..BamRecord::default()
        };
        let sound = record.encode().unwrap();
        let wanted = |reference_index| QueryInterval {
            reference_index,
            start: 100,
            end: 103,
        };
        assert_eq!(length_before(&sound, &wanted(1), 3), Some(sound.len()));
        // The mate's contig, and the operator, which is not asked for on another contig.
        for (at, value, contig, passed) in [
            (24, 3, 1, false),
            (24, 3, 2, false),
            (41, 0xaf, 1, false),
            (41, 0xaf, 2, true),
        ] {
            let mut bytes = sound.clone();
            bytes[at] = value;
            let passes = length_before(&bytes, &wanted(contig), 3).is_some();
            assert_eq!(passes, passed, "{at} {contig}");
        }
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

    /// An index made for another file points anywhere: into the middle of a block, at a block's
    /// end, past the file. The answers are htsjdk 5.0.0's over this very file
    /// (`SamReader.indexing().iterator`), the records read and how the reading ends.
    #[test]
    fn a_pointer_that_is_no_records_start_is_answered_as_htsjdk_does() {
        // A block of `data` as it is, stored; htsjdk reads no CRC unless it is told to.
        let block = |data: &[u8]| {
            let size = data.len() as u16;
            let mut block = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0".to_vec();
            block.extend((size + 30).to_le_bytes());
            block.push(1);
            block.extend([size.to_le_bytes(), (!size).to_le_bytes()].concat());
            block.extend([data, &[0; 4], &u32::from(size).to_le_bytes()].concat());
            block
        };
        // Inside a record's qualities, what reads as a block of `length` bytes that inflate to
        // `size`, under a header that is not GZIP's.
        let inner = |length: u16, size: i32| {
            let mut block = vec![b'!'; 16];
            block.extend((length - 1).to_le_bytes());
            block.resize(usize::from(length.max(18)), b'!');
            if length > 22 {
                block.splice(usize::from(length) - 4.., size.to_le_bytes());
            }
            block
        };
        let record = |qualities: Vec<u8>| {
            let record = BamRecord {
                read_name: "r".to_string(),
                flags: 4,
                read_bases: vec![b'A'; qualities.len()],
                base_qualities: qualities,
                ..BamRecord::default()
            };
            record.encode().unwrap()
        };
        let header = b"BAM\x01\0\0\0\0\x01\0\0\0\x05\0\0\0chr1\0\xa0\x86\x01\0";
        let odd = [inner(5, 0), inner(30, -1), inner(30, 0)].concat();
        let (first, second) = (record(vec![30; 40]), record(odd));
        let blocks = [
            block(header),
            block(&[&first[..], &second].concat()),
            block(&record(vec![30; 20])),
            htsjdk_bgzf::EMPTY_GZIP_BLOCK.to_vec(),
        ];
        let path = std::env::temp_dir().join(format!("odd-pointers-{}.bam", std::process::id()));
        std::fs::write(&path, blocks.concat()).unwrap();
        let source = ReadsDataSource::open_unindexed(&path).unwrap();
        // The blocks start at 0, 56, 340 and 439, and the file ends at 467.
        for (address, offset, read, end) in [
            (56, 0, 3, ""),
            (56, 98, 2, ""),
            // At a block's end and past it: good only where nothing but the terminator is left.
            (56, 253, 0, "Invalid file pointer: 3670269 for FILE"),
            (56, 254, 0, "Invalid file pointer: 3670270 for FILE"),
            (340, 68, 0, ""),
            (340, 69, 0, "Invalid file pointer: 22282309 for FILE"),
            // The three odd blocks; the first is too short, and passed over for the second.
            (254, 0, 0, "FILE has invalid uncompressedLength: -1"),
            (272, 0, 0, "FILE has invalid uncompressedLength: -1"),
            (302, 0, 0, "Invalid GZIP header"),
            // A fault of the block sought is passed over; one of the block after it is not.
            (57, 0, 0, "Invalid GZIP header"),
            (58, 0, 0, ""),
            (420, 0, 0, "Premature end of file: FILE"),
            (430, 0, 0, "Unexpected compressed block length: 1 for FILE"),
            (433, 0, 0, "Incorrect header size for file: FILE"),
            (450, 0, 0, ""),
            (467, 0, 0, ""),
            (468, 0, 0, "Invalid file pointer: 30670848 for FILE"),
        ] {
            let start = vfp::make_file_pointer(address, offset).unwrap();
            let chunks = vec![Chunk {
                start,
                end: u64::MAX,
            }];
            let records = source.records(Kind::Chunks {
                chunks: chunks.into_iter(),
                clip: None,
                cursor: None,
                filter: None,
            });
            let (mut count, mut refusal) = (0, String::new());
            for record in records {
                match record {
                    Ok(_) => count += 1,
                    Err(ReadsError::Thrown { message, .. }) => refusal = message,
                    Err(other) => panic!("{address} {offset}: {other:?}"),
                }
            }
            let end = end.replace("FILE", &path.to_string_lossy());
            assert_eq!((count, refusal), (read, end), "{address} {offset}");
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
