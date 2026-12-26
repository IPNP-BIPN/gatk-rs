//! The index of a BAM as htsjdk asks it: `CachingBAMFileIndex` and `CSIIndex`, over a file that may
//! be cut or altered.
//!
//! htsjdk maps a `.bai` and walks to the contig that is asked for, so what is wrong elsewhere in the
//! file is never seen, and what is wrong on the way ends as the exception of a `ByteBuffer` or of an
//! array. A `.bai` read whole would refuse what GATK reads, and in other words.

use crate::java_exception::PORT_LIMITATION;
use crate::reads::{
    minimum_offset, optimize_chunk_list, region_to_bins, Chunk, ReadsError, SAM_FORMAT,
};
use htsjdk_bam::csi::{CsiBin, CsiError, CsiIndex};
use std::collections::HashMap;
use std::path::Path;
use std::sync::{Mutex, OnceLock};

const UNDERFLOW: &str = "java.nio.BufferUnderflowException";
const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";
const OUT_OF_BOUNDS: &str = "java.lang.ArrayIndexOutOfBoundsException";
/// `GenomicIndexUtil.MAX_BINS`, whose number is also that of the bin of the counts.
const MAX_BINS: i32 = 37450;

fn thrown(class: &'static str, message: impl Into<String>) -> ReadsError {
    ReadsError::Thrown {
        class,
        message: message.into(),
    }
}

/// How htsjdk goes through a `.bai`: `MemoryMappedFileBuffer` for a file, and `IndexStreamBuffer`
/// for the stream that Disq opens.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Through {
    Memory,
    Stream,
}

struct Mapped<'a> {
    bytes: &'a [u8],
    at: i32,
    through: Through,
}

impl Mapped<'_> {
    fn read<const N: usize>(&mut self) -> Result<[u8; N], ReadsError> {
        let at = self.at as usize;
        let read = self.bytes.get(at..at + N).ok_or_else(|| {
            let held = self.bytes.len().saturating_sub(at);
            match self.through {
                Through::Memory => thrown(UNDERFLOW, ""),
                Through::Stream => thrown(
                    "htsjdk.samtools.util.RuntimeIOException",
                    format!("Expected to read {N} bytes, but expired stream after {held}."),
                ),
            }
        })?;
        self.at += N as i32;
        Ok(read.try_into().expect("as many bytes as asked for"))
    }

    fn integer(&mut self) -> Result<i32, ReadsError> {
        self.read().map(i32::from_le_bytes)
    }

    fn long(&mut self) -> Result<u64, ReadsError> {
        self.read().map(u64::from_le_bytes)
    }

    /// `position(position() + count)`, the count and the sum being Java's `int`s.
    /// A stream does nothing of a negative one, and goes past its end.
    fn skip(&mut self, width: i32, count: i32) -> Result<(), ReadsError> {
        let count = width.wrapping_mul(count);
        if self.through == Through::Stream {
            self.at = self.at.saturating_add(count.max(0));
            return Ok(());
        }
        let to = self.at.wrapping_add(count);
        if to < 0 {
            return Err(thrown(
                ILLEGAL_ARGUMENT,
                format!("newPosition < 0: ({to} < 0)"),
            ));
        }
        if to as usize > self.bytes.len() {
            return Err(thrown(
                ILLEGAL_ARGUMENT,
                format!("newPosition > limit: ({to} > {})", self.bytes.len()),
            ));
        }
        self.at = to;
        Ok(())
    }

    fn chunks(&mut self, count: i32, to: &mut Vec<Chunk>) -> Result<(), ReadsError> {
        for _ in 0..count {
            let (start, end) = (self.long()?, self.long()?);
            to.push(Chunk { start, end });
        }
        Ok(())
    }

    /// Past one contig of the file.
    fn skip_contig(&mut self) -> Result<(), ReadsError> {
        for _ in 0..self.integer()? {
            self.integer()?;
            let chunks = self.integer()?;
            self.skip(16, chunks)?;
        }
        let windows = self.integer()?;
        self.skip(8, windows)
    }
}

/// What a contig's bins hold, and its linear index.
pub(crate) struct ContigIndex {
    /// By number, one that comes twice being the last.
    pub bins: Vec<(usize, Vec<Chunk>)>,
    pub linear: Vec<u64>,
}

/// `LinearIndex.convertToLinearIndexOffset`.
fn window(position: i32) -> i32 {
    (position - 1).max(0) >> 14
}

impl ContigIndex {
    /// `BinningIndexContent.getChunksOverlapping` then `Chunk.optimizeChunkList`.
    fn overlapping(&self, start: i32, end: i32) -> Vec<Chunk> {
        let Some(mut wanted) = region_to_bins(start, end) else {
            return Vec::new();
        };
        // htsjdk walks the bit set in ascending bin order, so the pre-sort order is that and not
        // the index's own bin order. optimizeChunkList sorts anyway, but the two differ before it.
        wanted.sort_unstable();
        let mut chunks = Vec::new();
        for number in wanted {
            if let Some((_, bin)) = self.bins.iter().find(|(bin, _)| *bin == number) {
                chunks.extend(bin.iter().copied());
            }
        }
        optimize_chunk_list(&chunks, minimum_offset(&self.linear, start))
    }
}

/// `BAMIndexMetaData`: the reads of a contig that are aligned, and those that are not.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Counts {
    pub aligned: i32,
    pub unaligned: i32,
}

pub struct Bai {
    bytes: Vec<u8>,
    through: Through,
    /// What its magic and its count of contigs are read as when the index is first asked for.
    contigs: Result<i32, ReadsError>,
    read: Vec<OnceLock<Result<ContigIndex, ReadsError>>>,
    /// `CachingBAMFileIndex`, that reads a contig whole, and not `DiskBasedBAMFileIndex`, that reads
    /// what a query needs of it. They differ in what they refuse of a damaged file.
    whole: bool,
    /// Where the first contigs start, as far as the file was walked.
    starts: Mutex<Vec<i32>>,
}

impl Bai {
    /// `new CachingBAMFileIndex(file)`, `name` being the file's own without its folder. What it
    /// refuses waits for a query, which is what makes htsjdk open the index.
    pub fn new(bytes: Vec<u8>, name: &str, through: Through) -> Self {
        let contigs = Self::opened(&bytes, name, through);
        // No file declares more than it has bytes for four of.
        let most = bytes.len() / 4;
        let known = (contigs.as_ref()).map_or(0, |contigs| (*contigs).max(0) as usize);
        let read = (0..known.min(most)).map(|_| OnceLock::new()).collect();
        Bai {
            bytes,
            through,
            contigs,
            read,
            whole: through == Through::Stream,
            starts: Mutex::new(vec![8]),
        }
    }

    fn opened(bytes: &[u8], name: &str, through: Through) -> Result<i32, ReadsError> {
        let mut file = Mapped {
            bytes,
            at: 0,
            through,
        };
        let magic: [u8; 4] = file.read()?;
        if magic != *b"BAI\x01" {
            let shown = String::from_utf8_lossy(&magic);
            return Err(thrown(
                "htsjdk.samtools.util.RuntimeIOException",
                format!("Invalid file header in BAM index {name}: {shown}"),
            ));
        }
        let contigs = file.integer()?;
        // `new long[contigs + 1]`.
        if contigs < -1 {
            return Err(thrown(
                "java.lang.NegativeArraySizeException",
                (contigs + 1).to_string(),
            ));
        }
        Ok(contigs)
    }

    /// The file from a contig's first bin.
    fn at_contig(&self, contig: i32) -> Result<Mapped<'_>, ReadsError> {
        let mut starts = self.starts.lock().expect("no walk panicked");
        let mut file = Mapped {
            bytes: &self.bytes,
            at: 0,
            through: self.through,
        };
        while starts.len() <= contig as usize {
            file.at = starts[starts.len() - 1];
            file.skip_contig()?;
            starts.push(file.at);
        }
        file.at = starts[contig as usize];
        Ok(file)
    }

    /// `query(contig, 1, -1)`, or nothing past the contigs that the index has. `length` is the
    /// contig's in the BAM's own dictionary.
    pub(crate) fn contig(
        &self,
        contig: i32,
        length: Option<i32>,
    ) -> Result<Option<&ContigIndex>, ReadsError> {
        if contig >= self.contigs.clone()? {
            return Ok(None);
        }
        let Some(read) = self.read.get(contig as usize) else {
            // Past the end of the file, which the walk to it says.
            self.at_contig(contig)?.integer()?;
            return Err(thrown(UNDERFLOW, ""));
        };
        let read = read.get_or_init(|| self.read_contig(contig, length, None));
        read.as_ref().map(Some).map_err(Clone::clone)
    }

    fn span(
        &self,
        contig: i32,
        length: Option<i32>,
        (start, end): (i32, i32),
    ) -> Result<Vec<Chunk>, ReadsError> {
        let index = match self.contig(contig, length) {
            // What can be read whole gives a query of a part of it the same answer.
            Err(_) if !self.whole => {
                self.contigs.clone()?;
                if region_to_bins(start, end).is_none() {
                    return Ok(Vec::new());
                }
                &self.read_contig(contig, length, Some((start, end)))?
            }
            read => match read? {
                Some(index) => index,
                None => return Ok(Vec::new()),
            },
        };
        Ok(index.overlapping(start, end))
    }

    /// All that the file has on the contig, or what `AbstractBAMFileIndex.query` reads for `region`.
    fn read_contig(
        &self,
        contig: i32,
        length: Option<i32>,
        region: Option<(i32, i32)>,
    ) -> Result<ContigIndex, ReadsError> {
        let wanted = region.and_then(|(start, end)| region_to_bins(start, end));
        let asked = |bin: i32| match &wanted {
            Some(wanted) => wanted.contains(&(bin as usize)),
            // The bins of a whole contig are all those there are.
            None => bin < MAX_BINS - 1,
        };
        let mut file = self.at_contig(contig)?;
        let last_bin = length.map_or(MAX_BINS, |length| 4681 + (length >> 14));
        let mut bins = Vec::new();
        let mut counts = Vec::new();
        for _ in 0..file.integer()? {
            let bin = file.integer()?;
            let held = file.integer()?;
            if bin < 0 {
                return Err(thrown(
                    "java.lang.IndexOutOfBoundsException",
                    format!("bitIndex < 0: {bin}"),
                ));
            }
            if bin == MAX_BINS {
                file.chunks(held, &mut counts)?;
                continue;
            }
            let mut chunks = Vec::new();
            if asked(bin) {
                if held < 0 {
                    return Err(thrown(
                        ILLEGAL_ARGUMENT,
                        format!("Illegal Capacity: {held}"),
                    ));
                }
                file.chunks(held, &mut chunks)?;
            } else {
                file.skip(16, held)?;
            }
            if bin > last_bin {
                return Err(thrown(
                    OUT_OF_BOUNDS,
                    format!("Index {bin} out of bounds for length {}", last_bin + 1),
                ));
            }
            bins.push((bin as usize, chunks));
        }
        let mut linear = Vec::new();
        let windows = file.integer()?;
        let (first, last) = match region {
            Some((start, end)) if end > 0 => (window(start), window(end).min(windows - 1)),
            Some((start, _)) => (window(start), windows - 1),
            None => (0, windows - 1),
        };
        if first < windows {
            file.skip(8, first)?;
            linear.resize(first as usize, 0);
            for _ in first..=last {
                linear.push(file.long()?);
            }
        }
        Self::counted(&counts)?;
        // The last of a number that comes twice is the one that stays.
        bins.reverse();
        Ok(ContigIndex { bins, linear })
    }

    fn counted(counts: &[Chunk]) -> Result<Counts, ReadsError> {
        match counts {
            [] => Ok(Counts::default()),
            [_, counted] => Ok(Counts {
                aligned: counted.start as i32,
                unaligned: counted.end as i32,
            }),
            more => Err(thrown(
                "htsjdk.samtools.SAMException",
                format!("Unexpected number of metadata chunks {}", more.len()),
            )),
        }
    }

    /// `getMetaData`, or nothing past the contigs that the index has.
    pub fn counts(&self, contig: i32) -> Result<Option<Counts>, ReadsError> {
        if contig >= self.contigs.clone()? {
            return Ok(None);
        }
        let mut file = self.at_contig(contig)?;
        let mut counts = Vec::new();
        for _ in 0..file.integer()? {
            let bin = file.integer()?;
            let held = file.integer()?;
            match bin == MAX_BINS {
                true => file.chunks(held, &mut counts)?,
                false => file.skip(16, held)?,
            }
        }
        Self::counted(&counts).map(Some)
    }

    /// `getNoCoordinateCount`, which an old index has not.
    pub fn no_coordinate(&self) -> Result<Option<u64>, ReadsError> {
        let contigs = self.contigs.clone()?;
        if contigs < 0 {
            // `sequenceIndexes[contigs]`, of an array of none.
            return Err(thrown(
                OUT_OF_BOUNDS,
                format!("Index {contigs} out of bounds for length 0"),
            ));
        }
        let mut file = self.at_contig(contigs)?;
        Ok(file.long().ok())
    }

    /// `getStartOfLastLinearBin`: the **last** entry of the last contig that has a linear index at
    /// all, which is not the same as the largest entry.
    fn start_of_last_linear_bin(&self) -> Result<Option<u64>, ReadsError> {
        let contigs = self.contigs.clone()?;
        let mut file = self.at_contig(0)?;
        let mut last = None;
        for _ in 0..contigs {
            for _ in 0..file.integer()? {
                file.skip(4, 1)?;
                let chunks = file.integer()?;
                file.skip(16, chunks)?;
            }
            let windows = file.integer()?;
            if windows > 0 {
                file.skip(8, windows - 1)?;
                last = Some(file.long()?);
            }
        }
        Ok(last.filter(|last| *last != u64::MAX))
    }
}

/// The bytes of a `.csi`, as `CompressedIndexFileBuffer` hands them over.
struct Blocks<'a> {
    text: &'a [u8],
    /// Whether they are the file's own, not made of blocks, which is then mapped.
    bare: bool,
    damage: Option<&'a ReadsError>,
    at: usize,
}

impl Blocks<'_> {
    fn read<const N: usize>(&mut self) -> Result<[u8; N], ReadsError> {
        self.bytes(N)
            .map(|bytes| bytes.try_into().expect("as many bytes as asked for"))
    }

    fn bytes(&mut self, count: usize) -> Result<Vec<u8>, ReadsError> {
        let left = self.text.get(self.at..).unwrap_or_default();
        if let Some(bytes) = left.get(..count) {
            self.at += count;
            return Ok(bytes.to_vec());
        }
        if self.bare {
            return Err(thrown(UNDERFLOW, ""));
        }
        Err(self.damage.cloned().unwrap_or_else(|| {
            let held = left.len();
            thrown(
                "htsjdk.samtools.util.RuntimeEOFException",
                format!(
                    "Premature EOF. Expected {count} but only received {held}; BinaryCodec in \
                     readmode; streamed file (filename not available)"
                ),
            )
        }))
    }

    fn integer(&mut self) -> Result<i32, ReadsError> {
        self.read().map(i32::from_le_bytes)
    }

    fn long(&mut self) -> Result<u64, ReadsError> {
        self.read().map(u64::from_le_bytes)
    }

    /// `InputStream.skip`, which stops at the end and does nothing of a negative count.
    fn skip(&mut self, chunks: i32) -> Result<(), ReadsError> {
        if self.bare {
            let mut mapped = Mapped {
                bytes: self.text,
                at: self.at as i32,
                through: Through::Memory,
            };
            mapped.skip(16, chunks)?;
            self.at = mapped.at as usize;
            return Ok(());
        }
        let count = usize::try_from(chunks.wrapping_mul(16)).unwrap_or(0);
        let to = self.at.saturating_add(count);
        self.at = to.min(self.text.len());
        match (to > self.text.len(), self.damage) {
            (true, Some(damage)) => Err(damage.clone()),
            _ => Ok(()),
        }
    }
}

/// `CSIIndex`.
pub(crate) struct Csi {
    text: Vec<u8>,
    bare: bool,
    damage: Option<ReadsError>,
    head: Result<Head, ReadsError>,
    /// What a query of a contig reads.
    read: Mutex<HashMap<i32, Result<CsiIndex, ReadsError>>>,
}

#[derive(Clone, Copy)]
struct Head {
    min_shift: i32,
    bin_depth: i32,
    contigs: i32,
    /// Where the first contig starts.
    at: usize,
}

impl Csi {
    fn new(bytes: &[u8], path: &Path) -> Self {
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        let shown = std::path::absolute(path).unwrap_or_else(|_| path.into());
        // `IndexFileBufferFactory`: a file that is not made of blocks is mapped as a `.bai` is.
        let blocks = bytes.starts_with(&[0x1f, 0x8b]);
        let (text, damage) = match blocks {
            true => crate::damaged_input::of_blocks(bytes, &shown.display().to_string()),
            false => (bytes.to_vec(), None),
        };
        let damage = damage.map(|damage| thrown(damage.class, damage.message));
        let mut file = Blocks {
            text: &text,
            bare: !blocks,
            damage: damage.as_ref(),
            at: 0,
        };
        let head = Self::opened(&mut file, &name);
        Csi {
            text,
            bare: !blocks,
            damage,
            head,
            read: Mutex::default(),
        }
    }

    fn opened(file: &mut Blocks, name: &str) -> Result<Head, ReadsError> {
        let magic: [u8; 4] = file.read()?;
        if magic != *b"CSI\x01" {
            let shown = String::from_utf8_lossy(&magic);
            return Err(thrown(
                "htsjdk.samtools.util.RuntimeIOException",
                format!("Invalid file header in BAM CSI index {name}: {shown}"),
            ));
        }
        let min_shift = file.integer()?;
        // HTSlib does not count the first level.
        let bin_depth = file.integer()?.wrapping_add(1);
        let length = file.integer()?;
        let negative =
            |length: i32| thrown("java.lang.NegativeArraySizeException", length.to_string());
        file.bytes(usize::try_from(length).map_err(|_| negative(length))?)?;
        let contigs = file.integer()?;
        if contigs < -1 {
            return Err(negative(contigs + 1));
        }
        if !(1..=30).contains(&min_shift) || !(1..=10).contains(&bin_depth) {
            return Err(thrown(
                PORT_LIMITATION,
                format!(
                    "the CSI index {name} has windows of 2^{min_shift} bases and {bin_depth} \
                     levels, which this port does not query. This message is the port's own and \
                     not GATK's."
                ),
            ));
        }
        Ok(Head {
            min_shift,
            bin_depth,
            contigs,
            at: file.at,
        })
    }

    fn file(&self, head: Head) -> Blocks<'_> {
        Blocks {
            text: &self.text,
            bare: self.bare,
            damage: self.damage.as_ref(),
            at: head.at,
        }
    }

    fn span(
        &self,
        contig: i32,
        length: Option<i32>,
        (start, end): (i32, i32),
    ) -> Result<Vec<Chunk>, ReadsError> {
        let head = self.head.clone()?;
        if contig >= head.contigs {
            return Ok(Vec::new());
        }
        let mut read = self.read.lock().expect("no query panicked");
        let index = read
            .entry(contig)
            .or_insert_with(|| self.read_contig(head, contig));
        let index = index.as_ref().map_err(Clone::clone)?;
        let span = index.span_overlapping(0, start, end, length);
        let span = span.map_err(|error| match error {
            CsiError::Sam(message) if message.starts_with("Index ") => {
                thrown(OUT_OF_BOUNDS, message)
            }
            CsiError::Sam(message) => thrown("htsjdk.samtools.SAMException", message),
            _ => unreachable!("only reading a file ends so"),
        });
        let chunk = |chunk: &htsjdk_bam::index::Chunk| Chunk {
            start: chunk.start,
            end: chunk.end,
        };
        Ok((span?.unwrap_or_default().iter()).map(chunk).collect())
    }

    /// `query` up to its bins, all of them read. That of a damaged file which is outside the region
    /// that is asked for is skipped by htsjdk, and says nothing if it is cut short.
    fn read_contig(&self, head: Head, contig: i32) -> Result<CsiIndex, ReadsError> {
        let mut file = self.file(head);
        self.past(&mut file, contig)?;
        let mut bins = Vec::new();
        for _ in 0..file.integer()? {
            let bin = file.integer()?;
            let l_offset = file.long()?;
            let held = file.integer()?;
            if bin < 0 {
                return Err(thrown(
                    "java.lang.IndexOutOfBoundsException",
                    format!("bitIndex < 0: {bin}"),
                ));
            }
            if held < 0 {
                return Err(thrown(
                    ILLEGAL_ARGUMENT,
                    format!("Illegal Capacity: {held}"),
                ));
            }
            let mut chunks = Vec::new();
            for _ in 0..held {
                let (start, end) = (file.long()?, file.long()?);
                chunks.push(htsjdk_bam::index::Chunk { start, end });
            }
            bins.push(CsiBin {
                bin: bin as u32,
                l_offset,
                chunks,
            });
        }
        Ok(CsiIndex {
            min_shift: head.min_shift,
            bin_depth: head.bin_depth,
            aux: Vec::new(),
            references: vec![bins],
        })
    }

    fn start_of_last_linear_bin(&self) -> Result<Option<u64>, ReadsError> {
        let head = self.head.clone()?;
        let mut file = self.file(head);
        let mut last = None;
        for _ in 0..head.contigs {
            for _ in 0..file.integer()? {
                file.integer()?;
                last = Some(file.long()?);
                let chunks = file.integer()?;
                file.skip(chunks)?;
            }
        }
        Ok(last.filter(|last| *last != u64::MAX))
    }

    fn no_coordinate(&self) -> Result<Option<u64>, ReadsError> {
        let head = self.head.clone()?;
        let mut file = self.file(head);
        self.past(&mut file, head.contigs)?;
        Ok(file.long().ok())
    }

    /// Past the first `contigs` of the file.
    fn past(&self, file: &mut Blocks, contigs: i32) -> Result<(), ReadsError> {
        for _ in 0..contigs {
            for _ in 0..file.integer()? {
                file.integer()?;
                file.long()?;
                let chunks = file.integer()?;
                file.skip(chunks)?;
            }
        }
        Ok(())
    }
}

/// An index, of either kind that htsjdk opens by its name.
pub(crate) enum BamIndex {
    Bai(Bai),
    Csi(Csi),
}

impl BamIndex {
    /// `BAMFileReader.getIndex`: the name of the file says what kind it is.
    pub fn new(bytes: Vec<u8>, path: &Path) -> Self {
        let name = path.file_name().unwrap_or_default().to_string_lossy();
        let kind = name.to_lowercase();
        if kind.ends_with(".csi") {
            return BamIndex::Csi(Csi::new(&bytes, path));
        }
        let mut bai = Bai::new(bytes, &name, Through::Memory);
        // Bytes that no file held have no name.
        if !kind.ends_with(".bai") && !kind.is_empty() {
            bai.contigs = Err(thrown(
                SAM_FORMAT,
                format!("Unknown BAM index file type: {name}"),
            ));
        }
        BamIndex::Bai(bai)
    }

    /// The same for Disq, which has the index as a stream: `SamIndexes.getSAMIndexTypeFromStream`
    /// looks at its first bytes, and the driver opens it before any task.
    pub fn of_stream(bytes: Vec<u8>, path: &Path) -> Result<Self, ReadsError> {
        let shown = std::path::absolute(path).unwrap_or_else(|_| path.into());
        let unknown = |kind: &str| {
            let shown = shown.display();
            thrown(
                SAM_FORMAT,
                format!("Unknown BAM index file type: {kind} in {shown}"),
            )
        };
        if bytes.starts_with(&[0x1f, 0x8b]) {
            let csi = Csi::new(&bytes, path);
            if !csi.text.starts_with(b"CSI\x01") {
                return Err(unknown("CRAI"));
            }
            csi.head.clone()?;
            return Ok(BamIndex::Csi(csi));
        }
        if !bytes.starts_with(b"BAI\x01") {
            return Err(unknown("null"));
        }
        let bai = Bai::new(bytes, "", Through::Stream);
        bai.contigs.clone()?;
        Ok(BamIndex::Bai(bai))
    }

    /// `AbstractBAMFileIndex.getNoCoordinateCount`, for Disq, which takes it to be there.
    pub fn no_coordinate(&self) -> Result<u64, ReadsError> {
        let count = match self {
            BamIndex::Bai(bai) => bai.no_coordinate()?,
            BamIndex::Csi(csi) => csi.no_coordinate()?,
        };
        count.ok_or_else(|| {
            thrown(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.lang.Long.longValue()\" because the return value of \
                 \"htsjdk.samtools.AbstractBAMFileIndex.getNoCoordinateCount()\" is null",
            )
        })
    }

    /// `SamReaderFactory.Option.CACHE_FILE_BASED_INDEXES`.
    // shortcut: a `.csi` is read whole either way; give it the two ways when a damaged one matters.
    pub fn cache(&mut self) {
        if let BamIndex::Bai(bai) = self {
            bai.whole = true;
        }
    }

    /// `getSpanOverlapping`: the chunks that may hold a read of the contig from `start` to `end`.
    pub fn span(
        &self,
        contig: i32,
        length: Option<i32>,
        (start, end): (i32, i32),
    ) -> Result<Vec<Chunk>, ReadsError> {
        match self {
            BamIndex::Bai(bai) => bai.span(contig, length, (start, end)),
            BamIndex::Csi(csi) => csi.span(contig, length, (start, end)),
        }
    }

    pub fn start_of_last_linear_bin(&self) -> Result<Option<u64>, ReadsError> {
        match self {
            BamIndex::Bai(bai) => bai.start_of_last_linear_bin(),
            BamIndex::Csi(csi) => csi.start_of_last_linear_bin(),
        }
    }
}
