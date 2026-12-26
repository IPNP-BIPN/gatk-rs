//! The binary SV evidence files of GATK 4.7.0.0: `BlockCompressedIntervalStream$Reader` over the
//! five `*BCICodec`s, whole or by intervals, and those codecs' `encode` over the container's writer,
//! which is [`crate::block_compressed_interval_stream`], where the layout of a `.bci` is told.
//!
//! Each record names its sample and its contigs by their places in the header's lists; a depth record
//! holds one count for each sample instead.
//!
//! # The records are what lies before the index
//!
//! The last block, an empty one, holds the virtual offset of the index. A record is read as long as
//! the stream stands before it, so a last record cut short takes the fields it lacks from the index
//! and is handed over like the others.
//!
//! # A query asks a half-open question of closed intervals
//!
//! An index entry covers the records of one block on one contig, from the first one's start to the
//! furthest end, both included, and a query takes the entries with
//! `entry.start < query.end && query.start < entry.end`. A block that only touches the query at its
//! last base is therefore missed. The entries are kept in a map by their interval, so of two blocks
//! with the same one the first is never found.

use std::collections::{BTreeMap, HashMap};
use std::io::{self, Read, Seek, SeekFrom, Write};

use gatk_engine::interval::SimpleInterval;
use htsjdk_bam::header::SequenceRecord;
use htsjdk_bgzf::read::{BgzfError, BgzfReader};

use crate::block_compressed_interval_stream::{
    is_new_block, IntervalStreamWriter, SvFeaturesHeader, EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER,
    FILE_POINTER_OFFSET,
};
use crate::sv_evidence_text::{Detail, Kind, Record, SinkError};

/// `BCI_VERSION`, the same for the five feature classes.
const VERSION: &str = "1.0";

const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";

/// Why a `.bci` could not be read, as the reference words it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BciError {
    /// A `UserException`.
    User(String),
    /// Any other exception: its class and its message.
    Java(&'static str, String),
}

/// What reading was refused, `wrapped` being what the reference's reader makes of an `IOException`:
/// what `BlockGunzipper` throws passes it by.
pub(crate) fn refused(error: io::Error, wrapped: BciError) -> BciError {
    const SAM_FORMAT: &str = "htsjdk.samtools.SAMFormatException";
    let block = error.get_ref().and_then(|inner| inner.downcast_ref());
    let (class, message) = match block {
        Some(BgzfError::InvalidGzipHeader) => (SAM_FORMAT, "Invalid GZIP header"),
        Some(BgzfError::BlockSizeDisagreement { .. }) => {
            (SAM_FORMAT, "Did not inflate expected amount")
        }
        // igzip's words.
        Some(BgzfError::Inflate(_)) => {
            ("java.lang.RuntimeException", "Invalid deflate block found.")
        }
        _ => return wrapped,
    };
    BciError::Java(class, message.to_string())
}

/// `DataInputStream`, whose numbers are big-endian.
trait DataInput: Read {
    fn array<const N: usize>(&mut self) -> io::Result<[u8; N]> {
        let mut bytes = [0; N];
        self.read_exact(&mut bytes)?;
        Ok(bytes)
    }
    fn int(&mut self) -> io::Result<i32> {
        self.array().map(i32::from_be_bytes)
    }
    fn boolean(&mut self) -> io::Result<bool> {
        self.array().map(|[byte]| byte != 0)
    }
    /// `readUTF`: a two-byte length, then modified UTF-8.
    // shortcut: decoded as UTF-8, which differs from modified UTF-8 only for NUL and characters
    // outside the BMP; upgrade if a sample name carries either.
    fn utf(&mut self) -> io::Result<String> {
        let mut bytes = vec![0; usize::from(self.array().map(u16::from_be_bytes)?)];
        self.read_exact(&mut bytes)?;
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    }
}

impl<R: Read> DataInput for R {}

/// What stops a codec's `decode`: the stream's `IOException`, or an exception of the codec's own.
enum Fault {
    Stream(io::Error),
    Thrown(BciError),
}

impl From<io::Error> for Fault {
    fn from(error: io::Error) -> Self {
        Fault::Stream(error)
    }
}

impl From<BciError> for Fault {
    fn from(error: BciError) -> Self {
        Fault::Thrown(error)
    }
}

/// `BlockCompressedIntervalStream$Reader`, one block of the file held at a time.
pub struct Reader<R: Read + Seek> {
    /// The command line's name for the file, which the refusals repeat.
    path: String,
    kind: Kind,
    version: String,
    pub samples: Vec<String>,
    /// The header's dictionary, `(name, length)` in order.
    pub dictionary: Vec<(String, i32)>,
    stream: BgzfReader<R>,
    first_record: u64,
    index: u64,
}

impl<R: Read + Seek> Reader<R> {
    /// The file of `kind` at its header, whose own class name must agree.
    pub fn open(mut input: R, path: &str, kind: Kind) -> Result<Self, BciError> {
        let index = index_pointer(&mut input, path)?;
        let mut stream = BgzfReader::new(input);
        let mut header = || -> io::Result<_> {
            let (class, version) = (stream.utf()?, stream.utf()?);
            let samples = (0..stream.int()?)
                .map(|_| stream.utf())
                .collect::<io::Result<Vec<_>>>()?;
            let mut dictionary = Vec::new();
            for _ in 0..stream.int()? {
                let length = stream.int()?;
                dictionary.push((stream.utf()?, length));
            }
            Ok((class, version, samples, dictionary))
        };
        let (class, version, samples, dictionary) = header().map_err(|error| {
            let message = format!("can't read header from {path}");
            refused(error, BciError::User(message))
        })?;
        if class != kind.class() {
            return Err(BciError::User(format!(
                "can't use {path} to read {} features -- it contains {class} features",
                kind.class()
            )));
        }
        Ok(Reader {
            path: path.to_string(),
            kind,
            version,
            samples,
            dictionary,
            first_record: stream.virtual_pos(),
            stream,
            index,
        })
    }

    /// Every record of the file: `CompleteIterator`.
    pub fn records(mut self) -> impl Iterator<Item = Result<Record, BciError>> {
        let mut start = Some(self.first_record);
        std::iter::from_fn(move || {
            if let Some(Err(error)) = start.take().map(|start| self.seek(start)) {
                return Some(Err(error));
            }
            (self.stream.virtual_pos() < self.index).then(|| self.record())
        })
    }

    /// The records that overlap `intervals`, which are sorted and apart: `FeatureIntervalIterator`
    /// over a query of each. A record is in the first interval it overlaps alone.
    pub fn within(
        self,
        intervals: Vec<SimpleInterval>,
    ) -> impl Iterator<Item = Result<Record, BciError>> {
        Within {
            reader: self,
            index: None,
            intervals: intervals.into_iter(),
            previous: None,
            current: None,
            blocks: Vec::new().into_iter(),
            block: None,
            ahead: None,
        }
    }

    fn seek(&mut self, position: u64) -> Result<(), BciError> {
        self.stream.seek_virtual(position).map_err(|error| {
            let message = format!("unable to position stream for {}", self.path);
            refused(error.into(), BciError::User(message))
        })
    }

    /// The codec's `decode`, whose first look is at the header's version.
    fn record(&mut self) -> Result<Record, BciError> {
        if self.version != VERSION {
            // Every codec but one says `baf.bci`, whatever it reads: broadinstitute/gatk#9644.
            let file = match self.kind {
                Kind::Site => "bci",
                _ => "baf.bci",
            };
            return Err(BciError::User(format!(
                "{file} file has wrong version: expected {VERSION} but found {}",
                self.version
            )));
        }
        self.decode().map_err(|fault| match fault {
            Fault::Thrown(error) => error,
            Fault::Stream(error) => {
                const GATK: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
                refused(
                    error,
                    BciError::Java(GATK, format!("can't read {}", self.path)),
                )
            }
        })
    }

    fn decode(&mut self) -> Result<Record, Fault> {
        let (stream, samples, dictionary) = (&mut self.stream, &self.samples, &self.dictionary);
        let sample = |index: i32| {
            samples.get(index as usize).cloned().ok_or_else(|| {
                let message = format!("Index {index} out of bounds for length {}", samples.len());
                BciError::Java("java.lang.IndexOutOfBoundsException", message)
            })
        };
        let contig = |index: i32| {
            let sequence = dictionary.get(index as usize);
            sequence.map(|(name, _)| name.clone()).ok_or_else(|| {
                let message =
                    "Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceName()\" \
                               because the return value of \
                               \"htsjdk.samtools.SAMSequenceDictionary.getSequence(int)\" is null";
                BciError::Java("java.lang.NullPointerException", message.to_string())
            })
        };
        let mut own_sample = String::new();
        if matches!(self.kind, Kind::Pair | Kind::Split | Kind::Baf) {
            own_sample = sample(stream.int()?)?;
        }
        let (own_contig, start) = (contig(stream.int()?)?, stream.int()?);
        let mut end = start;
        let detail = match self.kind {
            Kind::Pair => Detail::Pair {
                strand: stream.boolean()?,
                mate_contig: contig(stream.int()?)?,
                mate_start: stream.int()?,
                mate_strand: stream.boolean()?,
            },
            Kind::Split => {
                let count = stream.int()?;
                let right = stream.boolean()?;
                Detail::Split { right, count }
            }
            Kind::Baf => Detail::Baf(stream.array().map(f64::from_be_bytes)?),
            Kind::Site => {
                own_sample = sample(stream.int()?)?;
                let (a, c, g, t) = (stream.int()?, stream.int()?, stream.int()?, stream.int()?);
                Detail::Site([a, c, g, t])
            }
            Kind::Depth => {
                end = stream.int()?;
                let counts = (0..stream.int()?).map(|_| stream.int());
                Detail::Depth(counts.collect::<io::Result<_>>()?)
            }
        };
        let record = Record {
            contig: own_contig,
            start,
            end,
            sample: own_sample,
            detail,
        };
        match record.unconstructible() {
            Some(message) => Err(BciError::Java(ILLEGAL_ARGUMENT, message.to_string()).into()),
            None => Ok(record),
        }
    }

    /// `loadIndex`: the entries in their intervals' order, of equal ones the last.
    fn load_index(&mut self) -> Result<Vec<Entry>, BciError> {
        let mut read = || -> Result<_, Fault> {
            self.stream
                .seek_virtual(self.index)
                .map_err(io::Error::from)?;
            let mut entries = BTreeMap::new();
            for _ in 0..self.stream.int()? {
                let (contig, start) = (self.stream.int()?, self.stream.int()?);
                let end = self.stream.int()?;
                sv_interval(contig, start, end)?;
                let position = self.stream.array().map(u64::from_be_bytes)?;
                entries.insert((contig, start, end), position);
            }
            self.stream
                .seek_virtual(self.first_record)
                .map_err(io::Error::from)?;
            Ok(entries)
        };
        let entries = read().map_err(|fault| match fault {
            Fault::Thrown(error) => error,
            Fault::Stream(error) => {
                let message = format!("unable to read index from {}", self.path);
                refused(error, BciError::User(message))
            }
        })?;
        let mut furthest = (-1, 0);
        let reaching = entries.into_iter().map(|((contig, start, end), position)| {
            furthest = furthest.max((contig, end));
            Entry {
                contig,
                start,
                end,
                reach: furthest.1,
                position,
            }
        });
        Ok(reaching.collect())
    }
}

/// `findIndexFilePointer`: where the last block, the writer's own in all its other bytes, points.
fn index_pointer(input: &mut (impl Read + Seek), path: &str) -> Result<u64, BciError> {
    let expected = EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER;
    let mut block = expected;
    input
        .seek(SeekFrom::End(-(block.len() as i64)))
        .and_then(|_| input.read_exact(&mut block))
        .and_then(|()| input.rewind())
        .map_err(|_| BciError::User(format!("unable to read final bgzip block from {path}")))?;
    let pointer = &mut block[FILE_POINTER_OFFSET..][..8];
    let index = pointer
        .iter()
        .rev()
        .fold(0, |index, byte| index << 8 | u64::from(*byte));
    pointer.fill(0);
    if block != expected {
        return Err(BciError::User(format!(
            "unable to recover index pointer from final block of {path}"
        )));
    }
    Ok(index)
}

/// What `new SVInterval(contig, start, end)` refuses.
fn sv_interval(contig: i32, start: i32, end: i32) -> Result<(), BciError> {
    for (what, value) in [("contig", contig), ("start", start), ("end", end)] {
        if value < 0 {
            let message = format!("provided {what} is negative: {value}");
            return Err(BciError::Java(ILLEGAL_ARGUMENT, message));
        }
    }
    Ok(())
}

/// `IndexEntry`: where the first record of a block on one contig is, and what those records span.
struct Entry {
    contig: i32,
    start: i32,
    end: i32,
    /// The furthest end of the contig's entries up to this one.
    reach: i32,
    position: u64,
}

/// `FeatureIntervalIterator`, with the reader's `OverlapIterator` over the current interval.
struct Within<R: Read + Seek> {
    reader: Reader<R>,
    index: Option<Vec<Entry>>,
    intervals: std::vec::IntoIter<SimpleInterval>,
    previous: Option<SimpleInterval>,
    current: Option<SimpleInterval>,
    /// The positions of the current interval's entries not yet reached.
    blocks: std::vec::IntoIter<u64>,
    block: Option<u64>,
    /// `nextT`: the query's next record, read before the one in front of it is handed over.
    ahead: Option<Record>,
}

impl<R: Read + Seek> Within<R> {
    /// `Reader.query` of the current interval, and its first record.
    fn query(&mut self) -> Result<Option<Record>, BciError> {
        let index = match &mut self.index {
            Some(index) => index,
            unread => unread.insert(self.reader.load_index()?),
        };
        let Some(interval) = &self.current else {
            return Ok(None);
        };
        let mut names = self.reader.dictionary.iter().map(|(name, _)| name);
        let contig = names.position(|name| *name == interval.contig);
        let contig = contig.map_or(-1, |contig| contig as i32);
        sv_interval(contig, interval.start, interval.end)?;
        let first =
            index.partition_point(|entry| (entry.contig, entry.reach) <= (contig, interval.start));
        self.blocks = index[first..]
            .iter()
            .take_while(|entry| entry.contig == contig && entry.start < interval.end)
            .filter(|entry| interval.start < entry.end)
            .map(|entry| entry.position)
            .collect::<Vec<_>>()
            .into_iter();
        self.block = None;
        self.advance()
    }

    /// `OverlapIterator.advance`: a block left is followed by the next the index gave, and the first
    /// record past the interval ends the query, whatever blocks remain.
    fn advance(&mut self) -> Result<Option<Record>, BciError> {
        let Some(interval) = &self.current else {
            return Ok(None);
        };
        loop {
            let position = self.reader.stream.virtual_pos();
            if self.block.is_none_or(|block| is_new_block(block, position)) {
                self.block = self.blocks.next();
                match self.block {
                    Some(block) => self.reader.seek(block)?,
                    None => return Ok(None),
                }
            }
            let record = self.reader.record()?;
            if record.contig != interval.contig || interval.end < record.start {
                return Ok(None);
            }
            if record.end >= interval.start {
                return Ok(Some(record));
            }
        }
    }

    /// `loadNextNovelFeature`: a record that the interval before overlaps too was handed over there.
    fn novel(&mut self) -> Result<Option<Record>, BciError> {
        loop {
            let Some(record) = self.ahead.take() else {
                self.previous = self.current.take();
                self.current = self.intervals.next();
                if self.current.is_none() {
                    return Ok(None);
                }
                self.ahead = self.query()?;
                continue;
            };
            self.ahead = self.advance()?;
            let Some(previous) = &self.previous else {
                return Ok(Some(record));
            };
            if let Some(message) = record.invalid_interval() {
                return Err(BciError::Java(ILLEGAL_ARGUMENT, message));
            }
            if !previous.overlaps(&record.contig, record.start, record.end) {
                return Ok(Some(record));
            }
        }
    }
}

impl<R: Read + Seek> Iterator for Within<R> {
    type Item = Result<Record, BciError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.novel().transpose()
    }
}

/// `BlockCompressedIntervalStream$Writer` over one of the codecs.
pub struct Writer<W: Write> {
    stream: IntervalStreamWriter<W>,
    samples: HashMap<String, i32>,
    contigs: HashMap<String, i32>,
    record: Vec<u8>,
}

/// The place of each name in its list, the last one of a name given twice.
fn places<'a>(names: impl Iterator<Item = &'a String>) -> HashMap<String, i32> {
    names
        .zip(0..)
        .map(|(name, at)| (name.clone(), at))
        .collect()
}

impl<W: Write> Writer<W> {
    /// The codec's `makeSink`, which writes the header as a block of its own.
    pub fn new(
        out: W,
        kind: Kind,
        samples: &[String],
        dictionary: &[SequenceRecord],
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> io::Result<Self> {
        let header = SvFeaturesHeader {
            class_name: kind.class(),
            version: VERSION,
            samples,
            dictionary,
        };
        Ok(Writer {
            stream: IntervalStreamWriter::new(out, &header, level, deflater)?,
            samples: places(samples.iter()),
            contigs: places(dictionary.iter().map(|sequence| &sequence.name)),
            record: Vec::new(),
        })
    }

    /// The codec's `encode`, and the index's note of it.
    pub fn write(&mut self, record: &Record) -> Result<(), SinkError> {
        let sample = || {
            let known = self.samples.get(&record.sample).copied();
            known.ok_or_else(|| {
                SinkError::User(format!(
                    "Can't find index for sampleName {}.  Supply a complete list of sample names.",
                    record.sample
                ))
            })
        };
        let contig = |name: &str| {
            let known = self.contigs.get(name).copied();
            known.ok_or_else(|| {
                SinkError::User(format!(
                    "can't find contig name {name}.  Please check your dictionaries for \
                     completeness and consistency."
                ))
            })
        };
        let out = &mut self.record;
        out.clear();
        let int = |out: &mut Vec<u8>, value: i32| out.extend(value.to_be_bytes());
        if !matches!(record.detail, Detail::Site(_) | Detail::Depth(_)) {
            int(out, sample()?);
        }
        let own_contig = contig(&record.contig)?;
        int(out, own_contig);
        int(out, record.start);
        match &record.detail {
            Detail::Pair {
                strand,
                mate_contig,
                mate_start,
                mate_strand,
            } => {
                out.push(u8::from(*strand));
                int(out, contig(mate_contig)?);
                int(out, *mate_start);
                out.push(u8::from(*mate_strand));
            }
            Detail::Split { right, count } => {
                int(out, *count);
                out.push(u8::from(*right));
            }
            Detail::Baf(value) => out.extend(value.to_be_bytes()),
            Detail::Site(depths) => {
                int(out, sample()?);
                depths.iter().for_each(|depth| int(out, *depth));
            }
            Detail::Depth(counts) => {
                int(out, record.end);
                int(out, counts.len() as i32);
                counts.iter().for_each(|count| int(out, *count));
            }
        }
        Ok(self
            .stream
            .write(own_contig, record.start, record.end, out)?)
    }

    /// `close`: the index, and the block that points at it.
    pub fn finish(self) -> io::Result<W> {
        self.stream.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn utf(out: &mut Vec<u8>, text: &str) {
        out.extend((text.len() as u16).to_be_bytes());
        out.extend(text.as_bytes());
    }

    /// One payload in its own BGZF block, without the writer's terminator.
    fn block(payload: &[u8]) -> Vec<u8> {
        let mut writer = gatk_engine::bgzf::writer(Vec::new(), 5);
        writer.write_all(payload).expect("written");
        let mut bytes = writer.finish().expect("finished");
        bytes.truncate(bytes.len() - gatk_engine::bgzf::EOF_BLOCK.len());
        bytes
    }

    /// A header and its records as a whole file.
    fn file(payload: &[u8]) -> Vec<u8> {
        let data = block(payload);
        // The index, which the records must stop before: an empty one.
        let index = block(&0i32.to_be_bytes());
        let mut terminator = EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER;
        let pointer = (data.len() as u64) << 16;
        terminator[FILE_POINTER_OFFSET..][..8].copy_from_slice(&pointer.to_le_bytes());
        [data, index, terminator.to_vec()].concat()
    }

    fn open(file: Vec<u8>, kind: Kind) -> Result<Reader<Cursor<Vec<u8>>>, BciError> {
        Reader::open(Cursor::new(file), "in.bci", kind)
    }

    fn all(records: impl Iterator<Item = Result<Record, BciError>>) -> Vec<Record> {
        records.map(|record| record.expect("a record")).collect()
    }

    #[test]
    fn a_baf_bci_reads_its_header_and_records_up_to_the_index() {
        let mut payload = Vec::new();
        utf(&mut payload, "BafEvidence");
        utf(&mut payload, "1.0");
        payload.extend(2i32.to_be_bytes());
        utf(&mut payload, "s1");
        utf(&mut payload, "s2");
        payload.extend(1i32.to_be_bytes());
        payload.extend(1000i32.to_be_bytes());
        utf(&mut payload, "chr1");
        for (sample, position, value) in [(1i32, 5i32, 0.25f64), (0, 9, 0.5)] {
            payload.extend(sample.to_be_bytes());
            payload.extend(0i32.to_be_bytes());
            payload.extend(position.to_be_bytes());
            payload.extend(value.to_be_bytes());
        }
        let bci = open(file(&payload), Kind::Baf).expect("a .bci");
        assert_eq!(bci.samples, vec!["s1".to_string(), "s2".to_string()]);
        assert_eq!(bci.dictionary, vec![("chr1".to_string(), 1000)]);
        let baf = |position, value, sample: &str| Record {
            contig: "chr1".to_string(),
            start: position,
            end: position,
            sample: sample.to_string(),
            detail: Detail::Baf(value),
        };
        assert_eq!(
            all(bci.records()),
            vec![baf(5, 0.25, "s2"), baf(9, 0.5, "s1")]
        );
    }

    #[test]
    fn a_depth_bci_holds_a_count_for_each_sample() {
        let mut payload = Vec::new();
        utf(&mut payload, "DepthEvidence");
        utf(&mut payload, "1.0");
        payload.extend(2i32.to_be_bytes());
        utf(&mut payload, "s1");
        utf(&mut payload, "s2");
        payload.extend(1i32.to_be_bytes());
        payload.extend(1000i32.to_be_bytes());
        utf(&mut payload, "chr1");
        // Contig, one-based start, end, the number of counts, the counts.
        for number in [0i32, 101, 200, 2, 7, 9] {
            payload.extend(number.to_be_bytes());
        }
        let bci = open(file(&payload), Kind::Depth).expect("a .bci");
        assert_eq!(bci.samples, ["s1", "s2"]);
        assert_eq!(
            all(bci.records()),
            [Record {
                contig: "chr1".to_string(),
                start: 101,
                end: 200,
                sample: String::new(),
                detail: Detail::Depth(vec![7, 9]),
            }]
        );
    }

    /// `count` split reads a hundred bases apart on each of two contigs, written by [`Writer`], in
    /// so many blocks that the index has several entries a contig.
    fn split_reads(count: i32) -> (Vec<Record>, Vec<u8>) {
        let samples = ["s1", "s2"].map(str::to_string);
        let dictionary = ["chr1", "chr2"].map(|name| SequenceRecord::new(name, 10_000_000));
        let mut writer = Writer::new(
            Vec::new(),
            Kind::Split,
            &samples,
            &dictionary,
            1,
            htsjdk_bgzf::Deflater::Jdk,
        )
        .expect("a header");
        let records: Vec<Record> = (0..2 * count)
            .map(|at| Record {
                contig: dictionary[(at / count) as usize].name.clone(),
                start: 100 * (at % count + 1),
                end: 100 * (at % count + 1),
                sample: samples[(at % 2) as usize].clone(),
                detail: Detail::Split {
                    right: at % 3 == 0,
                    count: at,
                },
            })
            .collect();
        for record in &records {
            writer.write(record).expect("known names");
        }
        (records, writer.finish().expect("an index"))
    }

    #[test]
    fn what_is_written_is_read_back_whole_and_by_intervals() {
        let (records, bytes) = split_reads(10_000);
        let bci = || open(bytes.clone(), Kind::Split).expect("a .bci");
        assert!(bci().load_index().expect("an index").len() > 4);
        assert_eq!(all(bci().records()), records);
        let interval = |contig: &str, start, end| SimpleInterval {
            contig: contig.to_string(),
            start,
            end,
        };
        let intervals = vec![
            interval("chr1", 1, 99),
            interval("chr1", 150, 400_050),
            interval("chr1", 999_000, 999_099),
            interval("chr2", 300_000, 300_100),
        ];
        let expected: Vec<&Record> = records
            .iter()
            .filter(|record| {
                let (contig, at) = (&record.contig, record.start);
                (intervals.iter()).any(|interval| interval.overlaps(contig, at, at))
            })
            .collect();
        assert_eq!(expected.len(), 3_999 + 1 + 2);
        assert_eq!(
            all(bci().within(intervals)).iter().collect::<Vec<_>>(),
            expected
        );
        let absent = bci().within(vec![interval("chr3", 1, 9)]).next();
        assert_eq!(
            absent,
            Some(Err(BciError::Java(
                ILLEGAL_ARGUMENT,
                "provided contig is negative: -1".to_string()
            )))
        );
    }

    /// The words are GATK 4.7.0.0's.
    #[test]
    fn a_file_of_another_kind_or_none_is_refused() {
        let (_, bytes) = split_reads(2);
        let error = |bytes: &[u8], kind| match open(bytes.to_vec(), kind) {
            Err(BciError::User(message)) => message,
            _ => panic!("a file that opens"),
        };
        assert_eq!(
            error(&bytes, Kind::Baf),
            "can't use in.bci to read BafEvidence features -- it contains SplitReadEvidence \
             features"
        );
        assert_eq!(
            error(b"short", Kind::Split),
            "unable to read final bgzip block from in.bci"
        );
        assert_eq!(
            error(&bytes[..bytes.len() - 1], Kind::Split),
            "unable to recover index pointer from final block of in.bci"
        );
    }

    #[test]
    fn a_name_the_header_lacks_is_refused() {
        let mut writer = Writer::new(
            Vec::new(),
            Kind::Site,
            &["s1".to_string()],
            &[SequenceRecord::new("chr1", 100)],
            4,
            htsjdk_bgzf::Deflater::Jdk,
        )
        .expect("a header");
        let mut write = |contig: &str, sample: &str| {
            let written = writer.write(&Record {
                contig: contig.to_string(),
                start: 1,
                end: 1,
                sample: sample.to_string(),
                detail: Detail::Site([1, 2, 3, 4]),
            });
            match written {
                Ok(()) => String::new(),
                Err(SinkError::User(message)) => message,
                Err(error) => panic!("{error:?}"),
            }
        };
        assert_eq!(write("chr1", "s1"), "");
        assert_eq!(
            write("chr1", "s3"),
            "Can't find index for sampleName s3.  Supply a complete list of sample names."
        );
        assert_eq!(
            write("chr3", "s3"),
            "can't find contig name chr3.  Please check your dictionaries for completeness and \
             consistency."
        );
    }

    /// The bytes of a record, its place one-based: the sample first, but for a depth, which has
    /// none, and a site depth, whose sample comes after its place.
    #[test]
    fn each_kind_of_record_has_its_own_bytes() {
        let contigs = ["a", "b"].map(|name| SequenceRecord::new(name, 1000));
        let encoded = |kind: Kind, contig: &str, start: i32, end: i32, detail: Detail| {
            let samples = ["s".to_string()];
            let level = htsjdk_bgzf::Deflater::Jdk;
            let mut writer = Writer::new(Vec::new(), kind, &samples, &contigs, 4, level).unwrap();
            let record = Record {
                contig: contig.to_string(),
                start,
                end,
                sample: "s".to_string(),
                detail,
            };
            writer.write(&record).map(|()| writer.record)
        };
        let pair = Detail::Pair {
            strand: true,
            mate_contig: "b".to_string(),
            mate_start: 20,
            mate_strand: false,
        };
        assert_eq!(
            encoded(Kind::Pair, "a", 10, 10, pair).unwrap(),
            [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 0, 0, 0, 1, 0, 0, 0, 20, 0]
        );
        let split = Detail::Split {
            right: true,
            count: 3,
        };
        assert_eq!(
            encoded(Kind::Split, "b", 5, 5, split.clone()).unwrap(),
            [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 0, 3, 1]
        );
        let ints = |bytes: Vec<u8>| -> Vec<i32> {
            let words = bytes.chunks(4).map(|word| word.try_into().unwrap());
            words.map(i32::from_be_bytes).collect()
        };
        let site = encoded(Kind::Site, "a", 1, 1, Detail::Site([1, 2, 3, 4]));
        assert_eq!(ints(site.unwrap()), [0, 1, 0, 1, 2, 3, 4]);
        let depth = encoded(Kind::Depth, "b", 101, 200, Detail::Depth(vec![7]));
        assert_eq!(ints(depth.unwrap()), [1, 101, 200, 1, 7]);
        assert!(encoded(Kind::Split, "z", 5, 5, split).is_err());
    }
}
