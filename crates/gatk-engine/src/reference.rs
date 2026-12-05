//! Ported from `org.broadinstitute.hellbender.engine.ReferenceFileSource` and
//! `org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile` (GATK 4.6.2.0).
//!
//! # Why this is not "read the FASTA"
//!
//! The bases a GATK tool sees are **not** the bytes in the file. `CachingIndexedFastaSequenceFile`
//! defaults to `preserveCase = false` and `preserveIUPAC = false`, so every query comes back
//!
//!  * upper-cased, which erases soft-masking: `acgt` in the file is `ACGT` to every annotation;
//!  * with every IUPAC ambiguity code replaced by `N`, so `RYKMSWBDHV` all become `N`.
//!
//! Measured, not assumed: the golden shows `acgtNNNNacgt` in the file coming back as
//! `ACGTNNNNACGT`, and `ACGTRYKMSWBD` coming back as `ACGTNNNNNNNN`. A port that returned the
//! file's bytes, which is what any FASTA reader gives, would differ from the reference on every
//! soft-masked or ambiguous position in the genome, and those are not rare.
//!
//! # What is a dependency and what is a port
//!
//! The indexed-FASTA plumbing (`.fai` parsing and the seek to the first base) is
//! [`htsjdk_bam::fasta_index`], the port's own reader. It was `noodles-fasta` until the
//! arithmetic was measured: `getSubsequenceAt` computes the byte offset from the `.fai`'s
//! bases-per-line and bytes-per-line columns and never scans for a newline, so two readers of the
//! format agree on a well-formed file and disagree on one whose index does not describe its own
//! lines. htsjdk-rs's `indexed-fasta` suite holds that measurement: sixteen answered queries and
//! three refusals over three files, one of them CRLF, which is read correctly only because the
//! index says the terminator is two bytes. The *semantics* above are ported and measured here,
//! because they are GATK's and not the format's.
//!
//! Where the two disagree is also declared rather than smoothed over: the reference throws for a
//! query past the end of a contig, for `start > stop`, for a start below 1 and for an unknown
//! contig, and this returns [`ReferenceError`] in exactly those cases.
//!
//! # When a bad byte is an error
//!
//! A byte that is neither a base nor an IUPAC code is GATK's `BadInput`, and it is thrown for the
//! whole WINDOW the reference caches, not for the bases asked for. A miss reads
//! `[start - 1000, start + 1,001,000]` (`DEFAULT_CACHE_SIZE` ahead, a thousandth of it behind) and
//! converts all of it; a query inside that window is a hit and converts nothing. So a bad byte
//! 1,000 bases before the start of a query that misses, or 1,001,000 after it, refuses the run,
//! and one a base further away does not. Measured on both edges of both sides of the window
//! against GATK 4.7.0.0.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use htsjdk_bgzf::BgzfReader;

use htsjdk_bam::fasta_index::{FastaIndex, FastaIndexError, IndexedFasta};

/// What the reference throws rather than returning bases.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ReferenceError {
    /// The dictionary does not declare this contig.
    UnknownContig(String),
    /// `start < 1`, `stop < start`, or a stop past the end of the contig.
    BadInterval,
    /// The FASTA or its index could not be read at all.
    Io(String),
    /// `BaseUtils.convertIUPACtoN`'s `BadInput`: a byte in the cached window that is neither a
    /// base nor an IUPAC code, upper-cased and signed as Java prints it.
    BadBase(i8),
    /// htsjdk's `sanityCheckDictionaryAgainstIndex` refusing the `.dict` beside the FASTA, which
    /// GATK wraps in `CouldNotReadInputFile`: the FASTA's absolute path and the `SAMException`'s
    /// message.
    BadDictionary { fasta: String, message: String },
}

/// `CachingIndexedFastaSequenceFile.DEFAULT_CACHE_SIZE`: how far a cache miss reads ahead.
const CACHE_SIZE: i64 = 1_000_000;
/// `cacheMissBackup`, `max(cacheSize / 1000, 1)`: how far a cache miss reads behind.
const CACHE_MISS_BACKUP: i64 = CACHE_SIZE / 1000;

/// The window the last cache miss read, converted.
struct Window {
    contig: String,
    /// `cache.start`, which is 0 for a window that reaches the contig's first base: GATK reads the
    /// byte before it too and skips it, so `bases` starts at position 1 either way.
    start: i64,
    stop: i64,
    bases: Vec<u8>,
}

/// An indexed FASTA whatever reader it reads through. `IndexedFasta::open` returns
/// `IndexedFasta<File>` up to htsjdk-rs#272 and `IndexedFasta<PositionalFile>` from it, so the
/// source names neither and compiles against either revision.
trait Fasta: Send + Sync {
    fn index(&self) -> &FastaIndex;
    fn query(&mut self, contig: &str, start: i64, stop: i64) -> Result<Vec<u8>, FastaIndexError>;
}

impl<R: Read + Seek + Send + Sync> Fasta for IndexedFasta<R> {
    fn index(&self) -> &FastaIndex {
        IndexedFasta::index(self)
    }

    fn query(&mut self, contig: &str, start: i64, stop: i64) -> Result<Vec<u8>, FastaIndexError> {
        IndexedFasta::query(self, contig, start, stop)
    }
}

/// `ReferenceFileSource`: an indexed FASTA queried by interval.
pub struct ReferenceFileSource {
    reader: Box<dyn Fasta>,
    lengths: Vec<(String, usize)>,
    /// GATK's window cache, which [`ReferenceFileSource::query`] answers from and refuses on.
    cache: Option<Window>,
    /// The bases [`ReferenceFileSource::query_windowed`] read ahead: a contig, the position of the
    /// first base, and the bases as `query_unchecked` returns them.
    window: Option<(String, i32, Vec<u8>)>,
}

/// How far [`ReferenceFileSource::query_windowed`] reads ahead.
const WINDOW: i32 = 1 << 20;

impl ReferenceFileSource {
    /// Open a FASTA and its `.fai`, and check the `.dict` beside it against the `.fai` the way
    /// htsjdk's constructor does.
    pub fn open(path: &Path) -> Result<ReferenceFileSource, ReferenceError> {
        let reader: Box<dyn Fasta> = match BgzfFile::open(path)? {
            Some(bgzf) => Box::new(IndexedFasta::new(bgzf, index_beside(path)?)),
            None => {
                Box::new(IndexedFasta::open(path).map_err(|e| ReferenceError::Io(e.message()))?)
            }
        };
        let lengths = reader
            .index()
            .entries
            .iter()
            .map(|entry| (entry.name.clone(), entry.size as usize))
            .collect();
        check_dictionary_against_index(path)?;
        Ok(ReferenceFileSource {
            reader,
            lengths,
            cache: None,
            window: None,
        })
    }

    fn length_of(&self, contig: &str) -> Option<usize> {
        self.lengths
            .iter()
            .find(|(name, _)| name == contig)
            .map(|(_, length)| *length)
    }

    /// `getSequenceDictionary().getSequences()`: every contig and its length, in the `.fai`'s
    /// order, which is the dictionary order every interval list is sorted into.
    pub fn sequences(&self) -> &[(String, usize)] {
        &self.lengths
    }

    /// `getSequenceDictionary().getSequence(contig).getSequenceLength()`, or `None` where the
    /// reference has no such contig and throws.
    pub fn sequence_length(&self, contig: &str) -> Option<usize> {
        self.length_of(contig)
    }

    /// `ReferenceDataSource.queryAndPrefetch(interval)`: the bases of `[start, stop]`, 1-based and
    /// inclusive, upper-cased and with IUPAC codes flattened to `N`, through GATK's window cache.
    ///
    /// A query longer than the cache is read and converted alone; any other is served from the
    /// window, and a miss first reads and converts the window around `start`. The conversion is
    /// where a byte that is no base is [`ReferenceError::BadBase`], so whether a query fails
    /// depends on the queries before it, exactly as GATK's does.
    pub fn query(
        &mut self,
        contig: &str,
        start: i32,
        stop: i32,
    ) -> Result<Vec<u8>, ReferenceError> {
        let length = self.check(contig, start, stop)? as i64;
        let (start, stop) = (i64::from(start), i64::from(stop));
        if stop - start + 1 > CACHE_SIZE {
            let mut bases = self.read(contig, start, stop)?;
            convert_iupac_to_n(&mut bases)?;
            return Ok(bases);
        }
        let hit = matches!(&self.cache,
            Some(window) if window.contig == contig && start >= window.start && stop <= window.stop);
        if !hit {
            let window_start = (start - CACHE_MISS_BACKUP).max(0);
            let window_stop = (start + CACHE_SIZE + CACHE_MISS_BACKUP).min(length);
            let bases = self.read(contig, window_start.max(1), window_stop)?;
            let window = self.cache.insert(Window {
                contig: contig.to_string(),
                start: window_start,
                stop: window_stop,
                bases,
            });
            let converted = convert_iupac_to_n(&mut window.bases);
            // A refused window is not kept, so a caller that starts over (a streamed path handing
            // the run to its whole-list one) meets the refusal at the same query a fresh run does.
            if converted.is_err() {
                self.cache = None;
            }
            converted?;
        }
        let window = self.cache.as_ref().expect("filled above");
        let from = (start - window.start.max(1)) as usize;
        Ok(window.bases[from..from + (stop - start + 1) as usize].to_vec())
    }

    /// The same bases as [`ReferenceFileSource::query`] with no window and no bad-byte check: a
    /// byte that is no base comes back upper-cased. For the port's own whole-contig loads, which
    /// GATK never makes (its tools query windows), so that a bad byte the GATK tool never reaches
    /// refuses nothing here either.
    pub fn query_unchecked(
        &mut self,
        contig: &str,
        start: i32,
        stop: i32,
    ) -> Result<Vec<u8>, ReferenceError> {
        self.check(contig, start, stop)?;
        let mut bases = self.read(contig, i64::from(start), i64::from(stop))?;
        upper_case_and_flatten_iupac(&mut bases);
        Ok(bases)
    }

    /// The refusals every query makes before it reads, and the contig's length.
    fn check(&self, contig: &str, start: i32, stop: i32) -> Result<usize, ReferenceError> {
        let Some(length) = self.length_of(contig) else {
            return Err(ReferenceError::UnknownContig(contig.to_string()));
        };
        if start < 1 || stop < start || stop as usize > length {
            return Err(ReferenceError::BadInterval);
        }
        Ok(length)
    }

    /// [`ReferenceFileSource::query_unchecked`] for a caller whose queries mostly move forward a
    /// little at a time: each miss reads a mebibase ahead, and the queries inside it are answered
    /// from it. The flattening is base by base, so a slice of a longer query is the shorter query;
    /// a query `query_unchecked` refuses, or a read ahead that fails, goes to it itself. Unchecked
    /// as it is, so for the callers that answer a failed query with no base rather than refuse.
    pub fn query_windowed(
        &mut self,
        contig: &str,
        start: i32,
        stop: i32,
    ) -> Result<Vec<u8>, ReferenceError> {
        if let Some((name, first, bases)) = &self.window {
            if name == contig && start >= *first && stop >= start {
                if let Some(slice) = bases.get((start - first) as usize..=(stop - first) as usize) {
                    return Ok(slice.to_vec());
                }
            }
        }
        let Some(length) = self.length_of(contig) else {
            return self.query_unchecked(contig, start, stop);
        };
        if start < 1 || stop < start || stop as usize > length {
            return self.query_unchecked(contig, start, stop);
        }
        let end = (stop.max(start.saturating_add(WINDOW - 1)) as usize).min(length) as i32;
        match self.query_unchecked(contig, start, end) {
            Ok(bases) => {
                let answer = bases[..(stop - start + 1) as usize].to_vec();
                self.window = Some((contig.to_string(), start, bases));
                Ok(answer)
            }
            Err(_) => self.query_unchecked(contig, start, stop),
        }
    }

    fn read(&mut self, contig: &str, start: i64, stop: i64) -> Result<Vec<u8>, ReferenceError> {
        self.reader
            .query(contig, start, stop)
            .map_err(|e| ReferenceError::Io(e.message()))
    }
}

/// `ReferenceSequenceFileFactory.getDefaultDictionaryForReferenceSequence`: the FASTA's extension
/// (`FileExtensions.FASTA`) replaced by `.dict`, so `x.fasta.gz` reads `x.dict` and not
/// `x.fasta.dict`.
pub fn dictionary_path(fasta: &str) -> String {
    for extension in [
        ".fasta",
        ".fa",
        ".fna",
        ".fas",
        ".txt",
        ".fasta.gz",
        ".fa.gz",
        ".fna.gz",
        ".fas.gz",
        ".txt.gz",
    ] {
        if let Some(stem) = fasta.strip_suffix(extension) {
            return format!("{stem}.dict");
        }
    }
    format!("{fasta}.dict")
}

/// htsjdk's `AbstractIndexedFastaSequenceFile.sanityCheckDictionaryAgainstIndex`, which the
/// constructor runs whenever there is a dictionary: the same number of contigs, then name and
/// length pairwise, in order. Nothing to check where the `.dict` or the `.fai` cannot be read,
/// which GATK has refused before it gets here.
pub fn check_dictionary_against_index(fasta: &Path) -> Result<(), ReferenceError> {
    let Some(name) = fasta.to_str() else {
        return Ok(());
    };
    let (Ok(dictionary), Ok(index)) = (
        std::fs::read_to_string(dictionary_path(name)),
        std::fs::read_to_string(with_suffix(fasta, ".fai")),
    ) else {
        return Ok(());
    };
    let Ok(index) = FastaIndex::parse(&index) else {
        return Ok(());
    };
    let dictionary = htsjdk_bam::reader::parse_header_text(&dictionary).sequences;
    // `path.toAbsolutePath()`, which joins the working directory and normalises nothing.
    let absolute = std::env::current_dir()
        .map(|directory| directory.join(fasta))
        .unwrap_or_else(|_| fasta.to_path_buf())
        .display()
        .to_string();
    let refuse = |message: String| {
        Err(ReferenceError::BadDictionary {
            fasta: absolute.clone(),
            message,
        })
    };
    if dictionary.len() != index.entries.len() {
        return refuse(
            "Sequence dictionary and index contain different numbers of contigs".to_string(),
        );
    }
    for (sequence, entry) in dictionary.iter().zip(&index.entries) {
        if sequence.name != entry.name {
            return refuse(format!(
                "Mismatch between sequence dictionary fasta index for {absolute}, sequence '{}' != '{}'.",
                sequence.name, entry.name
            ));
        }
        if i64::from(sequence.length) != entry.size as i64 {
            return refuse(format!(
                "Index length does not match dictionary length for contig: {}",
                sequence.name
            ));
        }
    }
    Ok(())
}

/// The `.fai` beside `path`, as `IndexedFasta::open` reads it.
fn index_beside(path: &Path) -> Result<FastaIndex, ReferenceError> {
    let fai = with_suffix(path, ".fai");
    let text = std::fs::read_to_string(&fai)
        .map_err(|e| ReferenceError::Io(format!("{}: {e}", fai.display())))?;
    FastaIndex::parse(&text).map_err(|e| ReferenceError::Io(e.message()))
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(suffix);
    PathBuf::from(name)
}

/// htsjdk's `BlockCompressedIndexedFastaSequenceFile`: a bgzipped FASTA read at the uncompressed
/// offsets its `.fai` gives, through the `.gzi` that maps each block's uncompressed start to its
/// compressed one. `ReferenceSequenceFileFactory` picks it whenever the FASTA is block-compressed.
struct BgzfFile {
    file: File,
    /// `(compressed, uncompressed)` start of every block, the implicit first one included.
    blocks: Vec<(u64, u64)>,
    position: u64,
    /// Behind a mutex only to be `Sync`, as [`Fasta`] is: the reader inflates ahead on a thread
    /// it hands blocks back from, and is only ever reached through `&mut self`.
    reader: Option<std::sync::Mutex<BgzfReader<File>>>,
}

impl BgzfFile {
    /// `None` for a FASTA that is not block-compressed.
    fn open(path: &Path) -> Result<Option<BgzfFile>, ReferenceError> {
        let io = |e: io::Error| ReferenceError::Io(format!("{}: {e}", path.display()));
        let mut file = File::open(path).map_err(io)?;
        let mut magic = [0u8; 18];
        let n = file.read(&mut magic).map_err(io)?;
        if !htsjdk_bgzf::read::is_valid_block_header(&magic[..n]) {
            return Ok(None);
        }
        let gzi = with_suffix(path, ".gzi");
        let bytes = std::fs::read(&gzi)
            .map_err(|e| ReferenceError::Io(format!("{}: {e}", gzi.display())))?;
        let word = |i: usize| {
            bytes
                .get(8 * i..8 * i + 8)
                .map(|w| u64::from_le_bytes(w.try_into().expect("eight bytes")))
                .ok_or_else(|| ReferenceError::Io(format!("{}: truncated", gzi.display())))
        };
        let count = word(0)? as usize;
        let mut blocks = vec![(0, 0)];
        for i in 0..count {
            blocks.push((word(1 + 2 * i)?, word(2 + 2 * i)?));
        }
        Ok(Some(BgzfFile {
            file,
            blocks,
            position: 0,
            reader: None,
        }))
    }
}

impl Read for BgzfFile {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.reader.is_none() {
            let block = self
                .blocks
                .partition_point(|&(_, start)| start <= self.position)
                - 1;
            let (compressed, uncompressed) = self.blocks[block];
            let mut file = self.file.try_clone()?;
            file.seek(SeekFrom::Start(compressed))?;
            let mut reader = BgzfReader::new(file);
            let skip = self.position - uncompressed;
            if io::copy(&mut (&mut reader).take(skip), &mut io::sink())? != skip {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            self.reader = Some(std::sync::Mutex::new(reader));
        }
        let reader = self.reader.as_mut().expect("opened above");
        let n = reader
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .read(buf)?;
        self.position += n as u64;
        Ok(n)
    }
}

impl Seek for BgzfFile {
    /// Only `SeekFrom::Start`, the one `IndexedFasta::query` makes.
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let SeekFrom::Start(position) = to else {
            return Err(io::ErrorKind::Unsupported.into());
        };
        if position != self.position {
            self.reader = None;
            self.position = position;
        }
        Ok(position)
    }
}

/// `StringUtil.toUpperCase` then `BaseUtils.convertIUPACtoN`, which is what every query goes
/// through before a tool sees it.
///
/// The IUPAC set is the reference's own map: `N R Y M K W S B D H V`, in either case. Anything
/// that is not a base and not an ambiguity code passes through here; [`ReferenceFileSource::query`]
/// refuses it as the reference does.
pub fn upper_case_and_flatten_iupac(bases: &mut [u8]) {
    for base in bases.iter_mut() {
        *base = base.to_ascii_uppercase();
        if matches!(
            *base,
            b'N' | b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V'
        ) {
            *base = b'N';
        }
    }
}

/// `StringUtil.toUpperCase`, then `BaseUtils.convertIUPACtoN(bases, true, _)`: the IUPAC codes
/// become `N` and the first byte that is neither a base nor a code (`*` included, which
/// `baseIndexWithIupacMap` takes back) is `BadInput`. The whole array is upper-cased first, as
/// there, so a refused window keeps the same bytes the reference's cache does.
fn convert_iupac_to_n(bases: &mut [u8]) -> Result<(), ReferenceError> {
    bases.make_ascii_uppercase();
    for base in bases.iter_mut() {
        match *base {
            b'A' | b'C' | b'G' | b'T' => {}
            b'N' | b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V' => {
                *base = b'N'
            }
            other => return Err(ReferenceError::BadBase(other as i8)),
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn soft_masking_and_ambiguity_do_not_survive_a_query() {
        let mut bases = b"acgtRYKMSWBDHVn".to_vec();
        upper_case_and_flatten_iupac(&mut bases);
        assert_eq!(&bases, b"ACGTNNNNNNNNNNN");
    }

    /// A bgzipped FASTA spanning several blocks answers every query as its plain twin does.
    #[test]
    fn a_bgzipped_fasta_reads_as_its_plain_twin() {
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("gatk-rs-bgzf-fasta-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (mut text, mut fai) = (Vec::new(), String::new());
        let mut state = 7u64;
        for (name, length) in [("a", 150_000usize), ("b", 333)] {
            text.extend_from_slice(format!(">{name}\n").as_bytes());
            fai += &format!("{name}\t{length}\t{}\t60\t61\n", text.len());
            for i in 0..length {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                text.push(b"ACGTacgtN"[(state >> 33) as usize % 9]);
                if i % 60 == 59 || i + 1 == length {
                    text.push(b'\n');
                }
            }
        }
        let plain = dir.join("ref.fasta");
        let packed = dir.join("ref.fasta.gz");
        std::fs::write(&plain, &text).unwrap();
        std::fs::write(with_suffix(&plain, ".fai"), &fai).unwrap();
        std::fs::write(with_suffix(&packed, ".fai"), &fai).unwrap();
        let mut writer = htsjdk_bgzf::BgzfWriter::new(Vec::new());
        writer.write_all(&text).unwrap();
        let bytes = writer.into_inner().unwrap();
        std::fs::write(&packed, &bytes).unwrap();
        let (mut gzi, mut starts, mut uncompressed) = (Vec::new(), 0u64, 0u64);
        let mut blocks = htsjdk_bgzf::BgzfReader::new(&bytes[..]);
        while let Some(block) = blocks.next_block().unwrap() {
            if block.block_address > 0 && !block.data.is_empty() {
                gzi.extend_from_slice(&block.block_address.to_le_bytes());
                gzi.extend_from_slice(&uncompressed.to_le_bytes());
                starts += 1;
            }
            uncompressed += block.data.len() as u64;
        }
        assert!(starts >= 2, "the FASTA must span several blocks");
        std::fs::write(
            with_suffix(&packed, ".gzi"),
            [&starts.to_le_bytes()[..], &gzi].concat(),
        )
        .unwrap();

        let mut expected = ReferenceFileSource::open(&plain).unwrap();
        let mut actual = ReferenceFileSource::open(&packed).unwrap();
        for (contig, start, stop) in [
            ("b", 1, 333),
            ("a", 1, 150_000),
            ("a", 65_000, 66_000),
            ("a", 140_000, 140_001),
            ("a", 3, 3),
        ] {
            assert_eq!(
                actual.query(contig, start, stop),
                expected.query(contig, start, stop)
            );
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// The bases of one contig: the LCG above, seeded per contig, with the bad bytes put in after.
    fn contig(length: usize, seed: u64, bad: &[(usize, u8)]) -> Vec<u8> {
        let mut state = seed;
        let mut bases: Vec<u8> = (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGTacgt"[(state >> 33) as usize % 8]
            })
            .collect();
        for &(position, byte) in bad {
            bases[position - 1] = byte;
        }
        bases
    }

    /// A FASTA of 60-base lines, its `.fai`, and a `.dict` declaring `dictionary`.
    fn write_reference(
        dir: &Path,
        name: &str,
        contigs: &[(&str, Vec<u8>)],
        dictionary: &[(&str, usize)],
    ) -> PathBuf {
        let (mut text, mut fai) = (Vec::new(), String::new());
        for (contig, bases) in contigs {
            text.extend_from_slice(format!(">{contig}\n").as_bytes());
            fai += &format!("{contig}\t{}\t{}\t60\t61\n", bases.len(), text.len());
            for line in bases.chunks(60) {
                text.extend_from_slice(line);
                text.push(b'\n');
            }
        }
        let fasta = dir.join(format!("{name}.fasta"));
        std::fs::write(&fasta, text).unwrap();
        std::fs::write(with_suffix(&fasta, ".fai"), fai).unwrap();
        let sequences: String = dictionary
            .iter()
            .map(|(contig, length)| format!("@SQ\tSN:{contig}\tLN:{length}\n"))
            .collect();
        std::fs::write(
            dir.join(format!("{name}.dict")),
            format!("@HD\tVN:1.6\n{sequences}"),
        )
        .unwrap();
        fasta
    }

    /// Which query refuses a bad byte is the window GATK's cache read, not the bases asked for.
    /// Every case but the last two was a row run through `CountBasesInReference` against GATK
    /// 4.7.0.0 on the same contigs (`'x'` at c1:1,100,000, `'.'` at c2:100, 0xE9 at c3:1,500).
    #[test]
    fn a_bad_byte_refuses_the_query_whose_window_holds_it() {
        let dir = std::env::temp_dir().join(format!("gatk-rs-bad-base-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let contigs = [
            ("c1", contig(1_200_000, 1, &[(1_100_000, b'x')])),
            ("c2", contig(5_000, 2, &[(100, b'.')])),
            ("c3", contig(2_000, 3, &[(1_500, 0xE9)])),
        ];
        let lengths: Vec<(&str, usize)> = contigs.iter().map(|(c, b)| (*c, b.len())).collect();
        let fasta = write_reference(&dir, "bad", &contigs, &lengths);
        let run = |queries: &[(&str, i32, i32)]| -> Result<(), ReferenceError> {
            let mut source = ReferenceFileSource::open(&fasta).unwrap();
            for &(contig, start, stop) in queries {
                source.query(contig, start, stop)?;
            }
            Ok(())
        };
        let x = Err(ReferenceError::BadBase(88));
        // The window ahead: `start + 1,001,000` is the last base a miss converts.
        assert_eq!(run(&[("c1", 1, 1000)]), Ok(()));
        assert_eq!(run(&[("c1", 98_999, 99_010)]), Ok(()));
        assert_eq!(run(&[("c1", 99_000, 99_010)]), x);
        assert_eq!(run(&[("c1", 1_050_000, 1_050_010)]), x);
        // A hit converts nothing, the next miss converts its own window.
        assert_eq!(run(&[("c1", 1, 10), ("c1", 1_001_001, 1_001_001)]), Ok(()));
        assert_eq!(run(&[("c1", 1, 10), ("c1", 1_001_002, 1_001_002)]), x);
        // The window behind: a thousand bases before the query.
        assert_eq!(run(&[("c2", 1100, 1110)]), Err(ReferenceError::BadBase(46)));
        assert_eq!(run(&[("c2", 1101, 1110)]), Ok(()));
        // Upper-cased, then printed as Java's signed byte.
        assert_eq!(run(&[("c3", 1, 10)]), Err(ReferenceError::BadBase(-23)));
        // From the source and not measured: a query longer than the cache converts its own bases
        // and nothing around them.
        assert_eq!(run(&[("c1", 99_000, 1_099_999)]), Ok(()));
        assert_eq!(run(&[("c1", 99_000, 1_100_000)]), x);

        // What a query answers is the same bases wherever its window starts.
        let mut cached = ReferenceFileSource::open(&fasta).unwrap();
        let mut plain = ReferenceFileSource::open(&fasta).unwrap();
        for (contig, start, stop) in [("c1", 98_999, 99_010), ("c1", 1, 60), ("c1", 500, 900)] {
            assert_eq!(
                cached.query(contig, start, stop),
                plain.query_unchecked(contig, start, stop)
            );
        }
        // And the port's own whole-contig load refuses nothing.
        let whole = plain.query_unchecked("c1", 1, 1_200_000).unwrap();
        assert_eq!(whole[1_099_999], b'X');
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// htsjdk's `sanityCheckDictionaryAgainstIndex`: count, then name, then length, with GATK
    /// 4.7.0.0's three messages.
    #[test]
    fn a_dictionary_that_disagrees_with_the_index_refuses_the_open() {
        let dir = std::env::temp_dir().join(format!("gatk-rs-bad-dict-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let contigs = [("a", contig(3_000, 4, &[])), ("b", contig(2_000, 5, &[]))];
        for (name, dictionary, message) in [
            ("good", vec![("a", 3000), ("b", 2000)], None),
            (
                "dictx",
                vec![("a", 3000), ("b", 2000), ("z", 10)],
                Some(
                    "Sequence dictionary and index contain different numbers of contigs"
                        .to_string(),
                ),
            ),
            (
                "dictn",
                vec![("b", 2000), ("a", 3000)],
                Some(format!(
                    "Mismatch between sequence dictionary fasta index for {}, sequence 'b' != 'a'.",
                    dir.join("dictn.fasta").display()
                )),
            ),
            (
                "dictl",
                vec![("a", 3000), ("b", 2001)],
                Some("Index length does not match dictionary length for contig: b".to_string()),
            ),
        ] {
            let fasta = write_reference(&dir, name, &contigs, &dictionary);
            assert_eq!(
                ReferenceFileSource::open(&fasta).err(),
                message.map(|message| ReferenceError::BadDictionary {
                    fasta: fasta.display().to_string(),
                    message,
                }),
                "{name}"
            );
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
