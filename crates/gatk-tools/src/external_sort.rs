//! A stable sort whose memory is a budget, not the input: sorted runs spill to a directory once
//! the budget is spent, and are merged back in one pass.
//!
//! Stable as Java's `TimSort` is (Spark's `sortByKey`, htsjdk's `SortingCollection`): items that
//! compare equal come out in the order they went in. Each run is a stable in-memory sort of a
//! contiguous stretch of the input, and the merge breaks ties by run index and then by position
//! in the run, so the merged order is exactly that of one stable sort of the whole input.

use std::cmp::Ordering;
use std::collections::binary_heap::{BinaryHeap, PeekMut};
use std::io::{BufRead, BufReader, BufWriter, Seek, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use gatk_engine::lean_record::AsRead;
use htsjdk_bam::cigar::CigarElement;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::TagValue;

/// How an item goes to a run on disk and comes back.
pub trait Spill: Sized {
    /// About what the item holds in memory, which is what the budget counts.
    fn footprint(&self) -> usize;
    /// Appends the item's bytes; an `InvalidData` error carries the item's own refusal.
    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()>;
    /// The next item, or `None` at the end of the run.
    fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>>;
}

/// The most any sort's budget comes to: for a test that makes them all spill.
pub static MOST_BUDGET: AtomicUsize = AtomicUsize::new(usize::MAX);

/// A number for each item of a run, that settles the order of two where theirs differ.
pub type Keys<T> = fn(&[T]) -> Vec<u128>;

/// Items pushed in input order, sorted with `compare` when [`Self::finish`] is called.
pub struct ExternalSorter<T, F> {
    compare: F,
    keys: Option<Keys<T>>,
    budget: usize,
    dir: PathBuf,
    buffer: Vec<T>,
    used: usize,
    /// Each run in input order, and how many merges made it.
    runs: Vec<(u32, std::fs::File)>,
    len: u64,
}

impl<T: Spill, F: Fn(&T, &T) -> Ordering + Copy> ExternalSorter<T, F> {
    /// Runs go to `dir` as unnamed files, gone when the sorter or its output is dropped.
    pub fn new(compare: F, budget: usize, dir: impl Into<PathBuf>) -> Self {
        ExternalSorter {
            compare,
            keys: None,
            budget: budget.min(MOST_BUDGET.load(Relaxed)),
            dir: dir.into(),
            buffer: Vec::new(),
            used: 0,
            runs: Vec::new(),
            len: 0,
        }
    }

    /// The same order, with `keys` asked before `compare`, which has to look the items up in memory.
    pub fn with_keys(self, keys: Keys<T>) -> Self {
        ExternalSorter {
            keys: Some(keys),
            ..self
        }
    }

    pub fn push(&mut self, item: T) -> std::io::Result<()> {
        self.used += item.footprint() + std::mem::size_of::<T>();
        self.buffer.push(item);
        self.len += 1;
        if self.used > self.budget {
            self.spill()?;
        }
        Ok(())
    }

    /// How many items were pushed.
    pub fn len(&self) -> u64 {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    fn sort(&mut self) {
        let compare = self.compare;
        let Some(keys) = self.keys else {
            return self.buffer.sort_by(compare);
        };
        let keys = keys(&self.buffer);
        let mut keyed: Vec<_> = keys.into_iter().zip(self.buffer.drain(..)).collect();
        keyed.sort_by(|(a, left), (b, right)| a.cmp(b).then_with(|| compare(left, right)));
        self.buffer.extend(keyed.into_iter().map(|(_, item)| item));
    }

    fn spill(&mut self) -> std::io::Result<()> {
        self.sort();
        let run = write_run(&self.dir, self.buffer.drain(..).map(Ok))?;
        self.runs.push((0, run));
        self.used = 0;
        // As many neighbours of one level as may be open make one run of the next, so an item is
        // rewritten once a level and not at every merge.
        while self.runs.len() >= MAX_RUNS {
            let from = self.runs.len() - MAX_RUNS;
            let level = self.runs[self.runs.len() - 1].0;
            if self.runs[from].0 != level {
                break;
            }
            let runs = self.runs.drain(from..).map(|(_, run)| run).collect();
            let merged = merge(runs, Vec::new(), self.compare)?;
            let run = write_run(&self.dir, merged)?;
            self.runs.push((level + 1, run));
        }
        Ok(())
    }

    /// The items in order. Nothing spilled: the buffer, sorted in place. Otherwise a k-way merge of
    /// the runs and of what is left in memory, which is the last run.
    pub fn finish(mut self) -> std::io::Result<Sorted<T, F>> {
        self.sort();
        let runs = self.runs.into_iter().map(|(_, run)| run).collect();
        merge(runs, self.buffer, self.compare)
    }
}

/// A sorted run to disk, rewound for the merge.
fn write_run<T: Spill>(
    dir: &std::path::Path,
    items: impl Iterator<Item = std::io::Result<T>>,
) -> std::io::Result<std::fs::File> {
    let mut file = BufWriter::with_capacity(1 << 20, tempfile::tempfile_in(dir)?);
    let mut bytes = Vec::new();
    for item in items {
        bytes.clear();
        item?.spill(&mut bytes)?;
        file.write_all(&bytes)?;
    }
    let mut file = file.into_inner().map_err(|error| error.into_error())?;
    file.rewind()?;
    Ok(file)
}

/// Runs of one level open at once before they are merged into one, which keeps a sort of any size
/// within the descriptors a process is given.
const MAX_RUNS: usize = 128;

/// The runs, in input order, and a sorted last run still in memory, merged.
fn merge<T: Spill, F: Fn(&T, &T) -> Ordering + Copy>(
    runs: Vec<std::fs::File>,
    memory: Vec<T>,
    compare: F,
) -> std::io::Result<Sorted<T, F>> {
    let mut sources: Vec<Source<T>> = Vec::with_capacity(runs.len() + 1);
    for run in runs {
        sources.push(Source::Run(BufReader::with_capacity(1 << 16, run)));
    }
    sources.push(Source::Memory(memory.into_iter()));
    let mut heap = BinaryHeap::with_capacity(sources.len());
    for (run, source) in sources.iter_mut().enumerate() {
        if let Some(item) = source.next()? {
            heap.push(Head { item, run, compare });
        }
    }
    Ok(Sorted { sources, heap })
}

enum Source<T> {
    Run(BufReader<std::fs::File>),
    Memory(std::vec::IntoIter<T>),
}

impl<T: Spill> Source<T> {
    fn next(&mut self) -> std::io::Result<Option<T>> {
        match self {
            Source::Run(reader) => T::unspill(reader),
            Source::Memory(items) => Ok(items.next()),
        }
    }
}

/// A run's next item. `BinaryHeap` pops the greatest, so the order is reversed: the least item,
/// and among equal ones the earliest run.
struct Head<T, F> {
    item: T,
    run: usize,
    compare: F,
}

impl<T, F: Fn(&T, &T) -> Ordering> Ord for Head<T, F> {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.compare)(&other.item, &self.item).then(other.run.cmp(&self.run))
    }
}

impl<T, F: Fn(&T, &T) -> Ordering> PartialOrd for Head<T, F> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<T, F: Fn(&T, &T) -> Ordering> PartialEq for Head<T, F> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl<T, F: Fn(&T, &T) -> Ordering> Eq for Head<T, F> {}

/// The merged items, read from the runs as they are taken.
pub struct Sorted<T, F> {
    sources: Vec<Source<T>>,
    heap: BinaryHeap<Head<T, F>>,
}

impl<T: Spill, F: Fn(&T, &T) -> Ordering + Copy> Iterator for Sorted<T, F> {
    type Item = std::io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        // The next item takes the place of the one before it, and sinks no further than it must: a
        // run in order with its neighbours keeps the top.
        let mut head = self.heap.peek_mut()?;
        match self.sources[head.run].next() {
            Ok(Some(next)) => Some(Ok(std::mem::replace(&mut head.item, next))),
            Ok(None) => Some(Ok(PeekMut::pop(head).item)),
            Err(error) => {
                drop(head);
                self.heap.clear();
                Some(Err(error))
            }
        }
    }
}

/// A read on its way through a sort to the file it is written to: its BAM record, length prefix
/// included, which is what a run on disk holds and what a BAM is written from. Spark's shuffle
/// carries a read the same way, through `SAMRecordSparkCodec`.
#[derive(Clone)]
pub enum SortedRead {
    Encoded {
        /// [`file_order`] of the read, at hand for the comparisons it settles.
        place: u64,
        bytes: Box<[u8]>,
    },
    /// A read that does not encode, for whoever writes it to refuse.
    Whole(Box<BamRecord>),
}

/// A read on its way to a place among the others, or a place with none.
pub struct Placed {
    pub place: (u32, u32),
    pub read: Option<SortedRead>,
}

impl Placed {
    /// A sort to their places, those of one place as they were pushed.
    pub fn sorter(dir: impl Into<PathBuf>) -> ExternalSorter<Self, fn(&Self, &Self) -> Ordering> {
        ExternalSorter::new(|a, b| a.place.cmp(&b.place), 128 << 20, dir)
    }
}

impl Spill for Placed {
    fn footprint(&self) -> usize {
        self.read.as_ref().map_or(0, SortedRead::footprint)
    }

    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
        out.extend_from_slice(&self.place.0.to_le_bytes());
        out.extend_from_slice(&self.place.1.to_le_bytes());
        out.push(u8::from(self.read.is_some()));
        self.read.as_ref().map_or(Ok(()), |read| read.spill(out))
    }

    fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let mut fixed = [0; 9];
        input.read_exact(&mut fixed)?;
        let read = match fixed[8] {
            0 => None,
            _ => SortedRead::unspill(input)?,
        };
        Ok(Some(Placed {
            place: (int(&fixed, 0) as u32, int(&fixed, 4) as u32),
            read,
        }))
    }
}

/// The fields of a BAM record, from its length prefix on.
const REFERENCE_INDEX: usize = 4;
const POSITION: usize = 8;
const NAME_LENGTH: usize = 12;
const MAPPING_QUALITY: usize = 13;
const CIGAR_LENGTH: usize = 16;
const FLAGS: usize = 18;
const MATE_REFERENCE_INDEX: usize = 24;
const MATE_POSITION: usize = 28;
const INSERT_SIZE: usize = 32;
const NAME: usize = 36;

const REVERSE: u16 = 0x10;

/// Where a run has a record's length: that the read's qualities come first.
const APART: u32 = u32::MAX;

/// `SAMRecordCoordinateComparator.fileOrderCompare` as the order of a number: the reference index,
/// then the start, and every read without a reference last, whatever its start.
pub fn file_order(reference_index: i32, alignment_start: i32) -> u64 {
    if reference_index == -1 {
        return u64::MAX;
    }
    let ordered = |value: i32| u64::from((value as u32) ^ (1 << 31));
    (ordered(reference_index) << 32) | ordered(alignment_start)
}

fn int(bytes: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(std::array::from_fn(|byte| bytes[at + byte]))
}

fn short(bytes: &[u8], at: usize) -> u16 {
    u16::from_le_bytes([bytes[at], bytes[at + 1]])
}

impl From<AsRead> for SortedRead {
    fn from(read: AsRead) -> Self {
        read.into_parts()
            .map_or_else(|record| SortedRead::new(*record), SortedRead::encoding)
    }
}

impl SortedRead {
    /// A read of these bytes, its length first.
    pub fn encoding(bytes: Box<[u8]>) -> Self {
        SortedRead::Encoded {
            place: file_order(int(&bytes, REFERENCE_INDEX), int(&bytes, POSITION) + 1),
            bytes,
        }
    }

    pub fn new(record: BamRecord) -> Self {
        // A read's own size to the byte, near enough, so the buffer is not grown and then cut.
        let mut bytes = Vec::with_capacity(
            NAME + 8
                + record.read_name.len()
                + 4 * record.cigar.elements.len()
                + 2 * record.read_bases.len()
                + 128,
        );
        // What SAM text has room for and a BAM record reads back as something else: a zero inside a
        // text, and an operation of more than 28 bits.
        let changes = || {
            let ends = |value: &TagValue| matches!(value, TagValue::Str(it) if it.contains('\0'));
            let long = |element: &CigarElement| element.length >= 1 << 28;
            record.tags.iter().any(|(_, value)| ends(value))
                || record.cigar.elements.iter().any(long)
        };
        match record.encode_into(&mut bytes) {
            Ok(()) if !changes() => SortedRead::Encoded {
                place: file_order(record.reference_index, record.alignment_start),
                bytes: bytes.into_boxed_slice(),
            },
            _ => SortedRead::Whole(Box::new(record)),
        }
    }

    /// The BAM record's bytes, unless it has none.
    pub fn encoded(&self) -> Option<&[u8]> {
        match self {
            SortedRead::Encoded { bytes, .. } => Some(bytes),
            SortedRead::Whole(_) => None,
        }
    }

    pub fn name(&self) -> &[u8] {
        match self {
            SortedRead::Encoded { bytes, .. } => name(bytes),
            SortedRead::Whole(record) => record.read_name.as_bytes(),
        }
    }

    pub fn flags(&self) -> u16 {
        match self {
            SortedRead::Encoded { bytes, .. } => short(bytes, FLAGS),
            SortedRead::Whole(record) => record.flags,
        }
    }

    pub fn set_flags(&mut self, flags: u16) {
        match self {
            SortedRead::Encoded { bytes, .. } => {
                bytes[FLAGS..FLAGS + 2].copy_from_slice(&flags.to_le_bytes());
            }
            SortedRead::Whole(record) => record.flags = flags,
        }
    }

    pub fn into_record(self) -> BamRecord {
        match self {
            SortedRead::Encoded { bytes, .. } => match gatk_engine::reads::decode_record(&bytes) {
                Ok(Some((record, _))) => record,
                _ => unreachable!("a read this run encoded decodes"),
            },
            SortedRead::Whole(record) => *record,
        }
    }

    /// The reference index of the read, and of its mate.
    pub fn contigs(&self) -> [i32; 2] {
        match self {
            SortedRead::Encoded { bytes, .. } => {
                [REFERENCE_INDEX, MATE_REFERENCE_INDEX].map(|at| int(bytes, at))
            }
            SortedRead::Whole(record) => [record.reference_index, record.mate_reference_index],
        }
    }

    /// Where the read lies, as `BAMIndexer.processAlignment` asks for it: its reference index, its
    /// start and its end, and whether it is unmapped.
    pub fn span(&self) -> (i32, i32, i32, bool) {
        match self {
            SortedRead::Encoded { bytes, .. } => {
                let start = int(bytes, POSITION) + 1;
                let unmapped = short(bytes, FLAGS) & 0x4 != 0;
                let cigar = &bytes[NAME + usize::from(bytes[NAME_LENGTH])..]
                    [..4 * usize::from(short(bytes, CIGAR_LENGTH))];
                let end = if unmapped {
                    0
                } else {
                    let length: u32 = cigar
                        .as_chunks()
                        .0
                        .iter()
                        .map(|element| u32::from_le_bytes(*element))
                        .filter(|element| {
                            htsjdk_bam::cigar::Op::from_binary(element & 0xf)
                                .is_some_and(|op| op.consumes_reference_bases())
                        })
                        .map(|element| element >> 4)
                        .sum();
                    start + length as i32 - 1
                };
                (int(bytes, REFERENCE_INDEX), start, end, unmapped)
            }
            SortedRead::Whole(record) => (
                record.reference_index,
                record.alignment_start,
                record.alignment_end(),
                record.read_unmapped(),
            ),
        }
    }

    /// The bytes of two encoded reads: the orders below are read off them as far as they go.
    fn both<'a>(&'a self, other: &'a Self) -> Option<[&'a [u8]; 2]> {
        Some([self.encoded()?, other.encoded()?])
    }

    /// `SAMRecordCoordinateComparator.compare`.
    pub fn by_coordinate(&self, other: &Self) -> Ordering {
        if let (SortedRead::Encoded { place: a, .. }, SortedRead::Encoded { place: b, .. }) =
            (self, other)
        {
            if a != b {
                return a.cmp(b);
            }
        }
        if let Some(reads) = self.both(other) {
            let [a, b] = reads.map(fields);
            if a.flags & REVERSE == b.flags & REVERSE {
                let [left, right] = reads.map(name);
                if left != right {
                    return left.cmp(right);
                }
            }
            return htsjdk_bam::coordinate::compare(&a, &b);
        }
        htsjdk_bam::coordinate::compare(&self.clone().into_record(), &other.clone().into_record())
    }

    /// The names' first 128 bits that are not the same in all of them: the names of a run of the
    /// sequencer share most of theirs. A number per read, in the order of the names.
    pub fn name_keys(reads: &[Self]) -> Vec<u128> {
        let first = reads.first().map_or(&[][..], Self::name);
        let mut differs = vec![0u8; 256.max(first.len())];
        for name in reads.iter().map(Self::name) {
            if name.len() > differs.len() {
                differs.resize(name.len(), 0);
            }
            let paired = name.len().min(first.len());
            for ((differs, a), b) in differs.iter_mut().zip(name).zip(first) {
                *differs |= a ^ b;
            }
            // Past the end of a name there is a zero, less than any letter.
            for (differs, letter) in differs[paired..].iter_mut().zip(&name[paired..]) {
                *differs |= letter;
            }
            for (differs, letter) in differs[paired..].iter_mut().zip(&first[paired..]) {
                *differs |= letter;
            }
        }
        // Of each place, the bits from the highest that differs down.
        let mut left = 128;
        let mut places = Vec::new();
        for (at, differs) in differs.into_iter().enumerate() {
            let bits = 8 - differs.leading_zeros();
            if bits > left {
                break;
            }
            if bits > 0 {
                left -= bits;
                places.push((at, bits));
            }
        }
        let key = |name: &[u8]| {
            places.iter().fold(0, |key, &(at, bits)| {
                let letter = name.get(at).copied().unwrap_or(0);
                key << bits | u128::from(letter & (u8::MAX >> (8 - bits)))
            })
        };
        reads.iter().map(|read| key(read.name())).collect()
    }

    /// `SAMRecordQueryNameComparator.compare`, whose last tie-break is a tag.
    pub fn by_query_name(&self, other: &Self) -> Ordering {
        if let Some(reads) = self.both(other) {
            let [left, right] = reads.map(name);
            let order = left.cmp(right).then_with(|| {
                let [a, b] = reads.map(fields);
                htsjdk_bam::query_name::compare(&a, &b)
            });
            if order != Ordering::Equal {
                return order;
            }
        }
        htsjdk_bam::query_name::compare(&self.clone().into_record(), &other.clone().into_record())
    }
}

/// The sort by coordinate of reads whose [`file_order`] never goes down: the reads of one place are
/// all it holds, within `budget`, and it writes no run for the others. A whole read is encoded only
/// if it has others to be sorted among.
pub fn sort_in_place<E>(
    reads: impl Iterator<Item = Result<SortedRead, E>>,
    budget: usize,
    dir: PathBuf,
    failed: impl Fn(std::io::Error) -> E,
) -> impl Iterator<Item = Result<SortedRead, E>> {
    let place = |read: &SortedRead| match read {
        SortedRead::Encoded { place, .. } => *place,
        SortedRead::Whole(read) => file_order(read.reference_index, read.alignment_start),
    };
    let mut reads = reads.peekable();
    let mut sorted: Option<Sorted<SortedRead, _>> = None;
    std::iter::from_fn(move || {
        if let Some(read) = sorted.as_mut().and_then(Iterator::next) {
            return Some(read.map_err(&failed));
        }
        let first = match reads.next()? {
            Ok(first) => first,
            refused => return Some(refused),
        };
        let here = place(&first);
        let mut next = || reads.next_if(|read| read.as_ref().is_ok_and(|read| place(read) == here));
        let Some(second) = next() else {
            return Some(Ok(first));
        };
        let mut sorter = ExternalSorter::new(SortedRead::by_coordinate, budget, &dir);
        let pushed = [Ok(first), second]
            .into_iter()
            .chain(std::iter::from_fn(next))
            .try_for_each(|read| {
                let read = match read? {
                    SortedRead::Whole(read) => SortedRead::new(*read),
                    encoded => encoded,
                };
                sorter.push(read).map_err(&failed)
            });
        match pushed.and_then(|()| sorter.finish().map_err(&failed)) {
            Ok(place) => sorted
                .insert(place)
                .next()
                .map(|read| read.map_err(&failed)),
            Err(error) => Some(Err(error)),
        }
    })
}

/// An encoded read's name, its terminator aside.
fn name(bytes: &[u8]) -> &[u8] {
    &bytes[NAME..NAME + usize::from(bytes[NAME_LENGTH]) - 1]
}

/// What the two comparators read of an encoded read but its name and its `HI` tag, which a read
/// without either ties on.
fn fields(bytes: &[u8]) -> BamRecord {
    BamRecord {
        flags: short(bytes, FLAGS),
        reference_index: int(bytes, REFERENCE_INDEX),
        alignment_start: int(bytes, POSITION) + 1,
        mapping_quality: bytes[MAPPING_QUALITY],
        mate_reference_index: int(bytes, MATE_REFERENCE_INDEX),
        mate_alignment_start: int(bytes, MATE_POSITION) + 1,
        inferred_insert_size: int(bytes, INSERT_SIZE),
        ..BamRecord::default()
    }
}

impl Spill for SortedRead {
    fn footprint(&self) -> usize {
        match self {
            // An allocator's header beside the bytes.
            SortedRead::Encoded { bytes, .. } => bytes.len() + 16,
            SortedRead::Whole(record) => {
                std::mem::size_of::<BamRecord>()
                    + record.read_name.len()
                    + record.read_bases.len()
                    + record.base_qualities.len()
            }
        }
    }

    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
        match self {
            SortedRead::Encoded { bytes, .. } => {
                out.extend_from_slice(bytes);
                Ok(())
            }
            // Its qualities are not as many as its bases, which SAM text has room for and a BAM
            // record has not: they go ahead of it.
            SortedRead::Whole(record) => {
                let mut record = record.clone();
                let qualities = std::mem::take(&mut record.base_qualities);
                out.extend_from_slice(&APART.to_le_bytes());
                out.extend_from_slice(&(qualities.len() as u32).to_le_bytes());
                out.extend_from_slice(&qualities);
                record.encode_into(out).map_err(|error| {
                    let (class, message) = crate::sam_output::not_encoded(&record.read_name, error);
                    let refusal = format!("{class}: {message}");
                    std::io::Error::new(std::io::ErrorKind::InvalidData, refusal)
                })
            }
        }
    }

    fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>> {
        let mut length = [0u8; 4];
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        input.read_exact(&mut length)?;
        if u32::from_le_bytes(length) == APART {
            input.read_exact(&mut length)?;
            let mut qualities = vec![0; u32::from_le_bytes(length) as usize];
            input.read_exact(&mut qualities)?;
            return Ok(Self::unspill(input)?.map(|read| {
                let mut record = read.into_record();
                record.base_qualities = qualities;
                SortedRead::Whole(Box::new(record))
            }));
        }
        let mut bytes = vec![0; 4 + u32::from_le_bytes(length) as usize].into_boxed_slice();
        bytes[..4].copy_from_slice(&length);
        input.read_exact(&mut bytes[4..])?;
        Ok(Some(SortedRead::encoding(bytes)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    /// A key with few values and the item's input position, which the comparison ignores.
    #[derive(Debug, Clone, PartialEq)]
    struct Item {
        key: u8,
        position: u32,
    }

    impl Spill for Item {
        fn footprint(&self) -> usize {
            0
        }

        fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
            out.push(self.key);
            out.extend_from_slice(&self.position.to_le_bytes());
            Ok(())
        }

        fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>> {
            let mut bytes = [0u8; 5];
            if input.fill_buf()?.is_empty() {
                return Ok(None);
            }
            input.read_exact(&mut bytes)?;
            Ok(Some(Item {
                key: bytes[0],
                position: u32::from_le_bytes(bytes[1..].try_into().unwrap()),
            }))
        }
    }

    fn by_key(a: &Item, b: &Item) -> Ordering {
        a.key.cmp(&b.key)
    }

    fn external(items: &[Item], budget: usize) -> Vec<Item> {
        let dir = tempfile::tempdir().unwrap();
        let mut sorter = ExternalSorter::new(by_key, budget, dir.path());
        for item in items {
            sorter.push(item.clone()).unwrap();
        }
        assert_eq!(sorter.len(), items.len() as u64);
        sorter.finish().unwrap().map(Result::unwrap).collect()
    }

    #[test]
    fn equals_a_stable_in_memory_sort_on_many_equal_keys() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let item = std::mem::size_of::<Item>();
        for (count, keys) in [
            (0, 1),
            (1, 1),
            (7, 1),
            (1000, 1),
            (1000, 3),
            (4099, 17),
            (5000, 256),
            // Past a merge of merged runs, when each item is a run.
            (17_000, 5),
        ] {
            let items: Vec<Item> = (0..count)
                .map(|position| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    Item {
                        key: (state % keys) as u8,
                        position,
                    }
                })
                .collect();
            let mut stable = items.clone();
            stable.sort_by(by_key);
            // A run of one item, of a few, of many, and none spilled at all.
            for budget in [0, item, 3 * item, 64 * item, usize::MAX] {
                assert_eq!(
                    external(&items, budget),
                    stable,
                    "{count} items, {keys} keys, {budget}"
                );
            }
        }
    }

    #[test]
    fn descending_and_constant_inputs_keep_their_order_among_equals() {
        let descending: Vec<Item> = (0..300)
            .map(|position| Item {
                key: (299 - position) as u8 / 10,
                position,
            })
            .collect();
        let mut stable = descending.clone();
        stable.sort_by(by_key);
        assert_eq!(
            external(&descending, 7 * std::mem::size_of::<Item>()),
            stable
        );
        let constant: Vec<Item> = (0..300).map(|position| Item { key: 4, position }).collect();
        assert_eq!(
            external(&constant, 7 * std::mem::size_of::<Item>()),
            constant
        );
    }

    /// Reads that tie on all but one field each, in every pair, with and without a reference.
    fn reads() -> Vec<BamRecord> {
        let mut read = BamRecord {
            read_name: "q1".to_string(),
            flags: 0x41,
            alignment_start: 100,
            mapping_quality: 7,
            mate_alignment_start: 200,
            inferred_insert_size: 150,
            cigar: htsjdk_bam::cigar::Cigar::decode(&[2 << 4, (3 << 4) | 2, (2 << 4) | 4]).unwrap(),
            read_bases: b"ACGT".to_vec(),
            base_qualities: vec![30, 31, 32, 33],
            ..Default::default()
        };
        read.tags.insert(
            htsjdk_bam::tag::Tag::new(b"RG"),
            htsjdk_bam::tag::TagValue::Str("rg".to_string()),
        );
        let changes: [fn(&mut BamRecord); 13] = [
            |_| {},
            |read| read.read_name = "q10".to_string(),
            |read| read.read_name = "é".to_string(),
            |read| read.flags = 0x51,
            |read| read.flags = 0x81,
            |read| read.flags = 0x4,
            |read| read.alignment_start = 0,
            |read| read.reference_index = 1,
            |read| (read.reference_index, read.alignment_start) = (-1, 0),
            |read| (read.reference_index, read.alignment_start) = (-1, 5),
            |read| read.mapping_quality = 200,
            |read| (read.mate_reference_index, read.mate_alignment_start) = (-1, 0),
            |read| {
                read.tags.insert(
                    htsjdk_bam::tag::Tag::new(b"HI"),
                    htsjdk_bam::tag::TagValue::Int(2),
                );
            },
        ];
        let changed = |change: &fn(&mut BamRecord)| {
            let mut read = read.clone();
            change(&mut read);
            read
        };
        changes.iter().map(changed).collect()
    }

    #[test]
    fn reads_in_order_of_their_places_sort_a_place_at_a_time() {
        let mut given: Vec<SortedRead> = [reads(), reads()]
            .concat()
            .into_iter()
            .rev()
            .map(SortedRead::new)
            .collect();
        let place = |read: &SortedRead| file_order(read.span().0, read.span().1);
        given.sort_by_key(place);
        let mut stable = given.clone();
        stable.sort_by(SortedRead::by_coordinate);
        let encoded = |read: &SortedRead| read.encoded().unwrap().to_vec();
        assert_ne!(
            given.iter().map(encoded).collect::<Vec<_>>(),
            stable.iter().map(encoded).collect::<Vec<_>>()
        );
        for budget in [0, usize::MAX] {
            let reads = given.iter().cloned().map(Ok);
            let sorted = sort_in_place(reads, budget, std::env::temp_dir(), |error| error);
            assert_eq!(
                sorted
                    .map(|read| encoded(&read.unwrap()))
                    .collect::<Vec<_>>(),
                stable.iter().map(encoded).collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn a_read_comes_back_from_a_run_as_it_went() {
        let mut reads = reads();
        // One that no BAM record holds.
        let short = reads[0].read_bases.len() / 2;
        reads[0].base_qualities = vec![30; short];
        let mut bytes = Vec::new();
        for read in &reads {
            SortedRead::new(read.clone()).spill(&mut bytes).unwrap();
        }
        let mut input = std::io::BufReader::new(bytes.as_slice());
        for read in &reads {
            let back = SortedRead::unspill(&mut input).unwrap().unwrap();
            let span = (
                read.reference_index,
                read.alignment_start,
                read.alignment_end(),
                read.read_unmapped(),
            );
            assert_eq!(back.span(), span);
            assert_eq!(&back.into_record(), read);
        }
        assert!(SortedRead::unspill(&mut input).unwrap().is_none());
        assert_eq!(input.bytes().count(), 0);
    }

    #[test]
    fn a_read_that_bam_would_change_is_kept_whole() {
        let mut text = reads().remove(0);
        let tag = htsjdk_bam::tag::Tag::new(b"RG");
        text.tags.insert(tag, TagValue::Str("g1\0".to_string()));
        let mut long = reads().remove(0);
        long.cigar.elements[0].length = 1 << 28;
        for read in [text, long] {
            assert_eq!(SortedRead::new(read.clone()).into_record(), read);
        }
    }

    #[test]
    fn encoded_reads_take_the_orders_of_their_records() {
        let reads = reads();
        let mut sorted: Vec<SortedRead> = reads.iter().cloned().map(SortedRead::new).collect();
        assert!(sorted.iter().all(|read| read.encoded().is_some()));
        // One that does not encode takes its place among them all the same.
        let mut whole = reads.clone();
        whole.push(BamRecord {
            read_name: "q".repeat(300),
            ..reads[0].clone()
        });
        sorted.push(SortedRead::new(whole[whole.len() - 1].clone()));
        assert!(sorted[sorted.len() - 1].encoded().is_none());
        let keys = SortedRead::name_keys(&sorted);
        assert!(keys.iter().any(|key| *key != keys[0]));
        for ((a, left), key) in whole.iter().zip(&sorted).zip(&keys) {
            for ((b, right), other) in whole.iter().zip(&sorted).zip(&keys) {
                if key != other {
                    assert_eq!(key.cmp(other), a.read_name.cmp(&b.read_name));
                }
                assert_eq!(
                    left.by_coordinate(right),
                    htsjdk_bam::coordinate::compare(a, b),
                    "{a:?} against {b:?}"
                );
                assert_eq!(
                    left.by_query_name(right),
                    htsjdk_bam::query_name::compare(a, b),
                    "{a:?} against {b:?}"
                );
            }
        }
    }
}
