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
//! [`crate::fasta_index`], htsjdk's own arithmetic: it computes the byte offset from the `.fai`'s
//! bases-per-line and bytes-per-line columns and never scans for a newline, so two readers of the
//! format agree on a well-formed file and disagree on one whose index does not describe its own
//! lines.
//!
//! Where the two disagree is also declared rather than smoothed over: the reference throws for a
//! query past the end of a contig, for `start > stop`, for a start below 1 and for an unknown
//! contig, and so does this, as [`crate::java_exception`] says.

use std::path::Path;

use htsjdk_bam::fasta_index::PositionalFile;

use crate::fasta_index::{self, Entry};
use crate::java_exception::{throw, JavaException, PORT_LIMITATION};

/// A FASTA and its `.fai`, whose queries answer the bytes the file holds.
///
/// A block-compressed one (`X.fasta.gz` with its `.gzi` beside it) is read through the `.gzi`, as
/// htsjdk's `BlockCompressedIndexedFastaSequenceFile` reads it: the `.fai`'s offsets are positions
/// in the uncompressed text.
pub struct IndexedFasta {
    source: String,
    entries: Vec<Entry>,
    file: Bytes,
}

enum Bytes {
    Plain(PositionalFile),
    Blocks(Box<noodles_bgzf::io::IndexedReader<std::fs::File>>),
}

fn read_from<R: std::io::Read + std::io::Seek>(
    file: &mut R,
    into: &mut [u8],
    position: i64,
) -> std::io::Result<usize> {
    file.seek(std::io::SeekFrom::Start(position as u64))?;
    fasta_index::fill(file, into)
}

impl IndexedFasta {
    pub fn open(path: &Path) -> Result<Self, JavaException> {
        let beside = |extension: &str| {
            let mut name = path.as_os_str().to_os_string();
            name.push(extension);
            std::path::PathBuf::from(name)
        };
        let unread = |of: &Path, error: std::io::Error| JavaException {
            class: "htsjdk.samtools.SAMException",
            message: Some(format!("{}: {error}", of.display())),
        };
        let (fai, gzi) = (beside(".fai"), beside(".gzi"));
        let text = std::fs::read(&fai).map_err(|error| unread(&fai, error))?;
        let entries = fasta_index::parse(&String::from_utf8_lossy(&text))?;
        let file = std::fs::File::open(path).map_err(|error| unread(path, error))?;
        let blocks = fasta_index::is_block_compressed(path).map_err(|error| unread(path, error))?;
        let file = if blocks {
            let blocks = noodles_bgzf::gzi::fs::read(&gzi).map_err(|error| unread(&gzi, error))?;
            Bytes::Blocks(Box::new(noodles_bgzf::io::IndexedReader::new(file, blocks)))
        } else {
            Bytes::Plain(PositionalFile::new(file))
        };
        Ok(IndexedFasta {
            source: path.display().to_string(),
            entries,
            file,
        })
    }

    pub fn entries(&self) -> &[Entry] {
        &self.entries
    }

    /// `getSubsequenceAt`.
    pub fn query(&mut self, contig: &str, start: i64, stop: i64) -> Result<Vec<u8>, JavaException> {
        let refused = |message: String| JavaException {
            class: "htsjdk.samtools.SAMException",
            message: Some(message),
        };
        if start > stop + 1 {
            return Err(refused(format!(
                "Malformed query; start point {start} lies after end point {stop}"
            )));
        }
        let at = (self.entries.iter())
            .position(|entry| entry.contig == contig)
            .ok_or_else(|| refused(format!("Unable to find entry for contig: {contig}")))?;
        if stop > self.entries[at].size {
            return Err(refused(
                "Query asks for data past end of contig".to_string(),
            ));
        }
        self.bases(at, start, stop)
    }

    fn bases(&mut self, contig: usize, start: i64, stop: i64) -> Result<Vec<u8>, JavaException> {
        let IndexedFasta {
            source,
            entries,
            file,
        } = self;
        let entry = &entries[contig];
        let mut read = |into: &mut [u8], position: i64| {
            if position < 0 {
                return Err(JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some("Negative position".to_string()),
                });
            }
            let (class, read) = match file {
                Bytes::Plain(file) => (
                    "htsjdk.samtools.SAMException",
                    read_from(file, into, position),
                ),
                Bytes::Blocks(file) => {
                    into.fill(0);
                    (PORT_LIMITATION, read_from(file, into, position))
                }
            };
            match read {
                Ok(0) => Ok(-1),
                Ok(n) => Ok(n as i64),
                Err(error) => Err(JavaException {
                    class,
                    message: Some(format!(
                        "Unable to load {}({start}, {stop}) from {source}: {error}",
                        entry.contig
                    )),
                }),
            }
        };
        let mut bases = Vec::with_capacity((stop - start + 1).max(0) as usize);
        fasta_index::subsequence(entry, start, stop, &mut read, &mut |run| {
            bases.extend_from_slice(run)
        })?;
        Ok(bases)
    }
}

/// `ReferenceFileSource`: an indexed FASTA queried by interval, through the cache of
/// `CachingIndexedFastaSequenceFile`. The cache is no detail: the whole of what it reads is
/// checked, so a base that is none is refused from a mebibase away.
pub struct ReferenceFileSource {
    fasta: IndexedFasta,
    lengths: Vec<(String, usize)>,
    /// The contig, the first position and the bases that are held. Position 0 is the byte before
    /// the contig's first base.
    cache: Option<(usize, i64, Vec<u8>)>,
}

/// `DEFAULT_CACHE_SIZE`, and `cacheMissBackup` for it.
const CACHE_SIZE: i64 = 1_000_000;
const CACHE_MISS_BACKUP: i64 = CACHE_SIZE / 1000;

impl ReferenceFileSource {
    /// Open a FASTA and its `.fai`, plain or block-compressed ([`IndexedFasta::open`]).
    pub fn open(path: &Path) -> Result<ReferenceFileSource, JavaException> {
        let fasta = IndexedFasta::open(path)?;
        let lengths = (fasta.entries().iter())
            .map(|entry| (entry.contig.clone(), entry.size as usize))
            .collect();
        Ok(ReferenceFileSource {
            fasta,
            lengths,
            cache: None,
        })
    }

    /// `getSequenceDictionary().getSequences()`: every contig and its length, in the `.fai`'s
    /// order, which is the dictionary order every interval list is sorted into.
    pub fn sequences(&self) -> &[(String, usize)] {
        &self.lengths
    }

    /// `getSequenceDictionary().getSequence(contig).getSequenceLength()`, or `None` where the
    /// reference has no such contig and throws.
    pub fn sequence_length(&self, contig: &str) -> Option<usize> {
        (self.lengths.iter())
            .find(|(name, _)| name == contig)
            .map(|(_, length)| *length)
    }

    /// `ReferenceDataSource.queryAndPrefetch(interval)`: the bases of `[start, stop]`, 1-based and
    /// inclusive, upper-cased and with IUPAC codes flattened to `N`.
    ///
    /// What GATK throws at a query, or at what the file holds there, unwinds as there
    /// ([`crate::java_exception`]).
    pub fn query(&mut self, contig: &str, start: i32, stop: i32) -> Vec<u8> {
        // `new SimpleInterval(contig, start, stop)`.
        if start < 1 || stop < start {
            throw(
                "java.lang.IllegalArgumentException",
                format!("Invalid interval. Contig:{contig} start:{start} end:{stop}"),
            )
        }
        let held = (self.cache.as_ref()).filter(|(at, ..)| self.lengths[*at].0 == contig);
        let at = held
            .map(|(at, ..)| *at)
            .or_else(|| self.lengths.iter().position(|(name, _)| name == contig));
        let at = at.unwrap_or_else(|| throw_missing(contig, &self.lengths));
        let length = self.lengths[at].1 as i64;
        let (start, stop) = (i64::from(start), i64::from(stop));
        if stop > length {
            throw_past_end(contig, start, stop, length);
        }
        if stop - start + 1 > CACHE_SIZE {
            return self.normalized(at, start, stop);
        }
        let inside = |(held, first, bases): &(usize, i64, Vec<u8>)| {
            *held == at && start >= *first && stop < first + bases.len() as i64
        };
        if !self.cache.as_ref().is_some_and(inside) {
            let first = (start - CACHE_MISS_BACKUP).max(0);
            let last = (start + CACHE_SIZE + CACHE_MISS_BACKUP).min(length);
            self.cache = Some((at, first, self.normalized(at, first, last)));
        }
        let (_, first, bases) = self.cache.as_ref().expect("the window just read");
        // What is held begins at `start` or before it, so GATK's two refusals here are never met.
        bases[(start - first) as usize..(stop - first + 1) as usize].to_vec()
    }

    /// `ReferenceContext.getBase()` of a locus without a window.
    pub fn base(&mut self, contig: &str, position: i32) -> u8 {
        if let Some((at, first, bases)) = &self.cache {
            let held = usize::try_from(i64::from(position) - first);
            if let (Ok(offset @ 1..), true) = (held, self.lengths[*at].0 == contig) {
                if let Some(base) = bases.get(offset) {
                    return *base;
                }
            }
        }
        self.query(contig, position, position)[0]
    }

    fn normalized(&mut self, contig: usize, start: i64, stop: i64) -> Vec<u8> {
        let bases = self.fasta.bases(contig, start, stop);
        let mut bases = bases.unwrap_or_else(|thrown| thrown.throw());
        let skipped = usize::from(start == 0);
        upper_case_and_flatten_iupac(&mut bases[skipped..]);
        bases
    }

    /// A whole contig upper-cased and with its IUPAC codes kept, as htsjdk's own
    /// `ReferenceSource` hands it to a CRAM.
    pub fn contig_bases(&mut self, contig: &str) -> Option<Vec<u8>> {
        let length = self.sequence_length(contig)?;
        let mut bases = self.fasta.query(contig, 1, length as i64).ok()?;
        bases.make_ascii_uppercase();
        Some(bases)
    }
}

fn throw_missing(contig: &str, sequences: &[(String, usize)]) -> ! {
    let names: Vec<&str> = sequences.iter().map(|(name, _)| &name[..]).collect();
    throw(
        "org.broadinstitute.hellbender.exceptions.UserException$MissingContigInSequenceDictionary",
        format!(
            "Contig {contig} not present in the sequence dictionary [{}]\n",
            names.join(", ")
        ),
    )
}

fn throw_past_end(contig: &str, start: i64, stop: i64, length: i64) -> ! {
    throw(
        "htsjdk.samtools.SAMException",
        format!(
            "Query asks for data past end of contig. Query contig {contig} start:{start} \
             stop:{stop} contigLength:{length}"
        ),
    )
}

/// A reference that any thread asks for any part of a contig: a few pieces of it are held, the ones
/// asked for last.
pub struct SharedReference {
    sequences: Vec<(String, usize)>,
    held: std::sync::Mutex<Held>,
}

struct Held {
    source: ReferenceFileSource,
    /// Contig by its index, piece of it by its number, and the piece's bases: the last asked for is
    /// the last.
    pieces: Vec<(usize, i32, Vec<u8>)>,
}

/// The size of a [`SharedReference`]'s pieces, and how many it holds: the callers' windows and the
/// regions in the making stand within a few hundred kilobases.
const PIECE: i32 = 1 << 18;
const PIECES: usize = 6;

impl SharedReference {
    pub fn new(source: ReferenceFileSource) -> Self {
        SharedReference {
            sequences: source.sequences().to_vec(),
            held: std::sync::Mutex::new(Held {
                source,
                pieces: Vec::new(),
            }),
        }
    }

    /// A contig of it, which a query of throws where it has none of that name.
    pub fn contig(&self, name: &str) -> ContigBases<'_> {
        let index = self.sequences.iter().position(|(other, _)| other == name);
        ContigBases::Of(
            self,
            index.unwrap_or_else(|| throw_missing(name, &self.sequences)),
        )
    }
}

/// A contig's bases: all of them, or a contig of a [`SharedReference`] by its index.
#[derive(Clone, Copy)]
pub enum ContigBases<'a> {
    Whole(&'a [u8]),
    Of(&'a SharedReference, usize),
}

impl<'a> ContigBases<'a> {
    pub fn length(&self) -> i32 {
        match self {
            ContigBases::Whole(bases) => bases.len() as i32,
            ContigBases::Of(reference, index) => reference.sequences[*index].1 as i32,
        }
    }

    /// [`ReferenceFileSource::query`] of `[start, stop]`, which has at least one base.
    /// Past the contig's end it throws as the query of the first locus there does.
    pub fn bases(&self, start: i32, stop: i32) -> Vec<u8> {
        let (reference, index) = match *self {
            ContigBases::Whole(bases) => return bases[start as usize - 1..stop as usize].to_vec(),
            ContigBases::Of(reference, index) => (reference, index),
        };
        let length = self.length();
        if stop > length {
            let past = i64::from(start.max(length + 1));
            throw_past_end(&reference.sequences[index].0, past, past, length.into());
        }
        // A query throws before it changes what is held.
        let held = reference.held.lock();
        let mut held = held.unwrap_or_else(std::sync::PoisonError::into_inner);
        let Held { source, pieces } = &mut *held;
        let mut bases = Vec::with_capacity((stop - start + 1) as usize);
        for number in (start - 1) / PIECE..=(stop - 1) / PIECE {
            let first = number * PIECE + 1;
            let known = (pieces.iter()).position(|piece| (piece.0, piece.1) == (index, number));
            match known {
                Some(at) => pieces[at..].rotate_left(1),
                None => {
                    let name = &reference.sequences[index].0;
                    let last = first.saturating_add(PIECE - 1).min(length);
                    let piece = source.query(name, first, last);
                    if pieces.len() == PIECES {
                        pieces.remove(0);
                    }
                    pieces.push((index, number, piece));
                }
            }
            let piece = &pieces.last().expect("the piece asked for").2;
            let to = (stop - first + 1) as usize;
            bases.extend_from_slice(&piece[(start - first).max(0) as usize..to.min(piece.len())]);
        }
        bases
    }

    /// The bases one at a time, for loci that mostly move forward.
    pub fn one_by_one(self) -> impl FnMut(i32) -> u8 + use<'a> {
        let (mut from, mut held) = (0, Vec::new());
        move |position| {
            let at = |from: i32, held: &Vec<u8>| {
                (usize::try_from(position - from).ok()).and_then(|at| held.get(at).copied())
            };
            at(from, &held).unwrap_or_else(|| {
                let ahead = position.saturating_add((1 << 12) - 1).min(self.length());
                from = position;
                held = self.bases(position, ahead.max(position));
                held[0]
            })
        }
    }
}

/// What a byte of the file is to a tool, 0 for one that is no base.
const NORMALIZED: [u8; 256] = {
    let mut table = [0; 256];
    let codes = b"ACGTNRYMKWSBDHV";
    let mut at = 0;
    while at < codes.len() {
        let base = if at < 4 { codes[at] } else { b'N' };
        table[codes[at] as usize] = base;
        table[codes[at].to_ascii_lowercase() as usize] = base;
        at += 1;
    }
    table
};

/// `StringUtil.toUpperCase` then `BaseUtils.convertIUPACtoN`, which is what every query goes
/// through before a tool sees it. A byte that is neither a base nor an ambiguity code is thrown at.
pub fn upper_case_and_flatten_iupac(bases: &mut [u8]) {
    for base in bases {
        match NORMALIZED[*base as usize] {
            0 => throw(
                "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                format!(
                    "Bad input: We encountered a non-standard non-IUPAC base in the provided \
                     input sequence: '{}'",
                    base.to_ascii_uppercase() as i8
                ),
            ),
            known => *base = known,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a query answers, or what it throws.
    fn caught(
        query: impl FnOnce() -> Vec<u8>,
    ) -> Result<Vec<u8>, crate::java_exception::JavaException> {
        std::panic::catch_unwind(std::panic::AssertUnwindSafe(query))
            .map_err(|thrown| *thrown.downcast().expect("an exception"))
    }

    /// The window that is held, on both sides of each of its bounds.
    #[test]
    fn a_query_reads_the_window_of_the_reference_s_cache() {
        let path = std::env::temp_dir().join(format!("window-{}.fasta", std::process::id()));
        let length = 2_100_000;
        let bases: Vec<u8> = (0..length)
            .map(|at: usize| b"ACGT"[(at * at / 7 + at / 1000) % 4])
            .collect();
        std::fs::write(&path, [b">a\n", &bases[..], b"\n"].concat()).unwrap();
        let fai = path.with_extension("fasta.fai");
        std::fs::write(&fai, format!("a\t{length}\t3\t{length}\t{}\n", length + 1)).unwrap();
        let mut source = ReferenceFileSource::open(&path).unwrap();
        let asked = |source: &mut ReferenceFileSource, start: i32, stop: i32| {
            let expected = &bases[start as usize - 1..stop as usize];
            assert!(source.query("a", start, stop) == expected, "{start}-{stop}");
            (source.cache.as_ref()).map(|(_, first, held)| (*first, first + held.len() as i64 - 1))
        };
        // One base more than the cache is wide goes past it.
        assert_eq!(asked(&mut source, 5_001, 1_005_001), None);
        assert_eq!(
            asked(&mut source, 5_001, 1_005_000),
            Some((4_001, 1_006_001))
        );
        for (start, stop) in [(4_001, 4_001), (1_006_001, 1_006_001), (4_001, 900_000)] {
            assert_eq!(asked(&mut source, start, stop), Some((4_001, 1_006_001)));
        }
        for position in [4_001, 4_002, 6_000, 1_006_001] {
            assert_eq!(source.base("a", position), bases[position as usize - 1]);
        }
        assert_eq!(
            asked(&mut source, 1_006_001, 1_006_002),
            Some((1_005_001, 2_007_001))
        );
        assert_eq!(asked(&mut source, 4_000, 4_000), Some((3_000, 1_005_000)));
        assert_eq!(asked(&mut source, 900, 901), Some((0, 1_001_900)));
        assert_eq!(
            asked(&mut source, 2_000_000, 2_100_000),
            Some((1_999_000, 2_100_000))
        );

        let mut fasta = IndexedFasta::open(&path).unwrap();
        let mut ask = |start, stop| {
            fasta
                .query("a", start, stop)
                .map_err(|thrown| thrown.message.unwrap())
        };
        assert_eq!(ask(2, 4), Ok(bases[1..4].to_vec()));
        assert_eq!(ask(5, 4), Ok(Vec::new()));
        let refused = "Malformed query; start point 6 lies after end point 4";
        assert_eq!(ask(6, 4), Err(refused.to_string()));
        assert_eq!(ask(2_100_000, 2_100_000), Ok(bases[length - 1..].to_vec()));
        let refused = "Query asks for data past end of contig";
        assert_eq!(ask(2_100_000, 2_100_001), Err(refused.to_string()));

        // A contig told to begin at the file's first byte has none before it.
        std::fs::write(&fai, "a\t2\t0\t60\t61\n").unwrap();
        let mut fasta = IndexedFasta::open(&path).unwrap();
        assert_eq!(fasta.query("a", 1, 1).unwrap(), b">");
        let thrown = fasta.query("a", 0, 1).unwrap_err();
        assert_eq!(thrown.message.as_deref(), Some("Negative position"));
        std::fs::remove_file(&path).unwrap();
        std::fs::remove_file(&fai).unwrap();
    }

    /// Any part of a contig, in any order, is what the file's query answers.
    #[test]
    fn a_shared_reference_answers_as_the_file() {
        let dir = std::env::temp_dir().join(format!("shared-reference-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("r.fasta");
        let lengths = [PIECE * 2 + 5, 3, PIECE];
        let (mut text, mut index) = (String::new(), String::new());
        for (contig, length) in lengths.iter().enumerate() {
            text += &format!(">c{contig}\n");
            index += &format!("c{contig}\t{length}\t{}\t70\t71\n", text.len());
            let bases: Vec<u8> = (0..*length)
                .map(|at| b"ACGTacgtNRy"[(at as usize * 7 + at as usize / 11 + contig) % 11])
                .collect();
            for line in bases.chunks(70) {
                text += std::str::from_utf8(line).unwrap();
                text.push('\n');
            }
        }
        std::fs::write(&path, text).unwrap();
        std::fs::write(dir.join("r.fasta.fai"), index).unwrap();
        let mut file = ReferenceFileSource::open(&path).unwrap();
        let shared = SharedReference::new(ReferenceFileSource::open(&path).unwrap());
        let missing = caught(|| shared.contig("other").bases(1, 1)).unwrap_err();
        assert_eq!(missing, caught(|| file.query("other", 1, 1)).unwrap_err());
        for round in 0..3 {
            for (contig, length) in lengths.into_iter().enumerate() {
                let name = format!("c{contig}");
                let bases = shared.contig(&name);
                assert_eq!(bases.length(), length);
                let cuts = [
                    1,
                    2,
                    PIECE - 1,
                    PIECE,
                    PIECE + 1,
                    2 * PIECE + 1,
                    length,
                    length + 1,
                ];
                for start in cuts {
                    for stop in cuts.into_iter().filter(|stop| start <= *stop) {
                        assert_eq!(
                            caught(|| bases.bases(start, stop)).ok(),
                            caught(|| file.query(&name, start, stop)).ok(),
                            "round {round} {name}:{start}-{stop}"
                        );
                    }
                }
                // The first locus past the end is what a walker asks for.
                assert_eq!(
                    caught(|| bases.bases(length + 1, length + 1)).unwrap_err(),
                    caught(|| file.query(&name, length + 1, length + 1)).unwrap_err()
                );
            }
        }
        assert!(shared.held.lock().unwrap().pieces.len() <= PIECES);
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// GATK's own block-compressed reference reads as its plain twin does.
    #[test]
    fn a_block_compressed_fasta_reads_through_its_gzi() {
        let resources =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../gatk/src/test/resources/large");
        // b37's chromosomes 20 and 21, uncompressed, against the whole b37 block-compressed.
        let (plain, packed) = (
            resources.join("human_g1k_v37.20.21.fasta"),
            resources.join("Homo_sapiens_assembly19.fasta.gz"),
        );
        if !plain.is_file() || !packed.is_file() {
            return; // the GATK checkout's LFS fixtures are not here
        }
        let mut a = ReferenceFileSource::open(&plain).unwrap();
        let mut b = ReferenceFileSource::open(&packed).unwrap();
        for (contig, start, stop) in [
            ("20", 61_050, 66_380),
            ("20", 10_000_000, 10_000_100),
            ("21", 9_411_190, 9_412_400),
        ] {
            assert_eq!(a.query(contig, start, stop), b.query(contig, start, stop));
        }
    }

    /// [`ReferenceFileSource`] over one compressed block, which a `.gzi` indexes with no entry.
    #[test]
    fn a_small_block_compressed_fasta_answers_its_own_bytes() {
        let dir = std::env::temp_dir().join(format!("gatk-open-fasta-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("r.fasta.gz");
        let packed = crate::bgzf::compress(b">c\nacgt\nRYn\n", 5).unwrap();
        std::fs::write(&fasta, packed).unwrap();
        std::fs::write(dir.join("r.fasta.gz.gzi"), 0u64.to_le_bytes()).unwrap();
        std::fs::write(dir.join("r.fasta.gz.fai"), "c\t7\t3\t4\t5\n").unwrap();
        let mut reader = ReferenceFileSource::open(&fasta).unwrap();
        assert_eq!(reader.query("c", 3, 6), b"GTNN");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn a_whole_contig_keeps_its_ambiguity_codes() {
        let dir = std::env::temp_dir().join(format!("gatk-contig-bases-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("r.fasta");
        std::fs::write(&fasta, ">c\nacgt\nRYn\n").unwrap();
        std::fs::write(dir.join("r.fasta.fai"), "c\t7\t3\t4\t5\n").unwrap();
        let mut source = ReferenceFileSource::open(&fasta).unwrap();
        assert_eq!(source.contig_bases("c").unwrap(), b"ACGTRYN");
        assert_eq!(source.query("c", 1, 7), b"ACGTNNN");
        assert_eq!(source.contig_bases("d"), None);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn soft_masking_and_ambiguity_do_not_survive_a_query() {
        let mut bases = b"acgtRYKMSWBDHVn".to_vec();
        upper_case_and_flatten_iupac(&mut bases);
        assert_eq!(&bases, b"ACGTNNNNNNNNNNN");
    }
}
