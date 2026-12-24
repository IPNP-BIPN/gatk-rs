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

use std::io::{Read, Seek};
use std::path::Path;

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
}

/// An indexed FASTA whatever reader it reads through. `IndexedFasta::open` returns
/// `IndexedFasta<File>` up to htsjdk-rs#272 and `IndexedFasta<PositionalFile>` from it, so the
/// source names neither and compiles against either revision.
pub trait Fasta: Send + Sync {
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

/// Open a FASTA and its `.fai`, whose queries answer the bytes the file holds.
///
/// A block-compressed FASTA (`X.fasta.gz` with its `.gzi` beside it) is read through the `.gzi`, as
/// htsjdk's `BlockCompressedIndexedFastaSequenceFile` reads it: the `.fai`'s offsets are positions
/// in the uncompressed text. `IndexedFasta::open` refuses such a file.
pub fn open_fasta(path: &Path) -> Result<Box<dyn Fasta>, String> {
    let io = |error: std::io::Error| format!("{}: {error}", path.display());
    let beside = |extension: &str| {
        path.with_file_name(format!(
            "{}.{extension}",
            path.file_name().unwrap_or_default().to_string_lossy()
        ))
    };
    let gzi = beside("gzi");
    if !gzi.is_file() {
        return Ok(Box::new(
            IndexedFasta::open(path).map_err(|error| error.message())?,
        ));
    }
    let index = FastaIndex::parse(&std::fs::read_to_string(beside("fai")).map_err(io)?)
        .map_err(|error| error.message())?;
    let blocks = noodles_bgzf::gzi::fs::read(&gzi).map_err(io)?;
    let file = std::fs::File::open(path).map_err(io)?;
    Ok(Box::new(IndexedFasta::new(
        noodles_bgzf::io::IndexedReader::new(file, blocks),
        index,
    )))
}

/// `ReferenceFileSource`: an indexed FASTA queried by interval.
pub struct ReferenceFileSource {
    reader: Box<dyn Fasta>,
    lengths: Vec<(String, usize)>,
    /// The bases [`ReferenceFileSource::query_windowed`] read ahead: a contig, the position of the
    /// first base, and the bases as `query` returns them.
    window: Option<(String, i32, Vec<u8>)>,
}

/// How far [`ReferenceFileSource::query_windowed`] reads ahead.
const WINDOW: i32 = 1 << 20;

impl ReferenceFileSource {
    /// Open a FASTA and its `.fai`, plain or block-compressed ([`open_fasta`]).
    pub fn open(path: &Path) -> Result<ReferenceFileSource, ReferenceError> {
        let reader = open_fasta(path).map_err(ReferenceError::Io)?;
        let lengths = reader
            .index()
            .entries
            .iter()
            .map(|entry| (entry.name.clone(), entry.size as usize))
            .collect();
        Ok(ReferenceFileSource {
            reader,
            lengths,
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
    /// inclusive, upper-cased and with IUPAC codes flattened to `N`.
    pub fn query(
        &mut self,
        contig: &str,
        start: i32,
        stop: i32,
    ) -> Result<Vec<u8>, ReferenceError> {
        let Some(length) = self.length_of(contig) else {
            return Err(ReferenceError::UnknownContig(contig.to_string()));
        };
        if start < 1 || stop < start || stop as usize > length {
            return Err(ReferenceError::BadInterval);
        }
        let mut bases = self
            .reader
            .query(contig, start as i64, stop as i64)
            .map_err(|e| ReferenceError::Io(e.message()))?;
        upper_case_and_flatten_iupac(&mut bases);
        Ok(bases)
    }

    /// A whole contig upper-cased and with its IUPAC codes kept, as htsjdk's own
    /// `ReferenceSource` hands it to a CRAM.
    pub fn contig_bases(&mut self, contig: &str) -> Option<Vec<u8>> {
        let length = self.length_of(contig)?;
        let mut bases = self.reader.query(contig, 1, length as i64).ok()?;
        bases.make_ascii_uppercase();
        Some(bases)
    }

    /// [`ReferenceFileSource::query`] for a caller whose queries mostly move forward a little at
    /// a time: a miss a little further on than the bases held reads four times as many of them, up
    /// to a mebibase, and the queries inside them are answered from them. Any other miss reads what
    /// was asked for, so queries in no order cost no more than `query`.
    /// The flattening is base by base, so a slice of a longer query is the shorter query; a
    /// query `query` refuses, or a read ahead that fails, goes to `query` itself.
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
            return self.query(contig, start, stop);
        };
        if start < 1 || stop < start || stop as usize > length {
            return self.query(contig, start, stop);
        }
        let ahead = match &self.window {
            Some((name, first, bases))
                if name == contig
                    && (*first..=(first + bases.len() as i32).saturating_add(WINDOW))
                        .contains(&start) =>
            {
                (bases.len() as i32).saturating_mul(4).min(WINDOW)
            }
            _ => 1,
        };
        let end = (stop.max(start.saturating_add(ahead - 1)) as usize).min(length) as i32;
        match self.query(contig, start, end) {
            Ok(bases) => {
                let answer = bases[..(stop - start + 1) as usize].to_vec();
                self.window = Some((contig.to_string(), start, bases));
                Ok(answer)
            }
            Err(_) => self.query(contig, start, stop),
        }
    }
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

    /// A contig of it, `None` for one it does not have.
    pub fn contig(&self, name: &str) -> Option<ContigBases<'_>> {
        let index = self.sequences.iter().position(|(other, _)| other == name)?;
        Some(ContigBases::Of(self, index))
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
    pub fn bases(&self, start: i32, stop: i32) -> Result<Vec<u8>, String> {
        let length = self.length();
        if start < 1 || stop < start || stop > length {
            return Err(format!(
                "{start}-{stop} is not inside a contig of {length} bases"
            ));
        }
        let (reference, index) = match *self {
            ContigBases::Whole(bases) => {
                return Ok(bases[start as usize - 1..stop as usize].to_vec())
            }
            ContigBases::Of(reference, index) => (reference, index),
        };
        let mut held = reference.held.lock().expect("a query does not panic");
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
                    let piece =
                        (source.query(name, first, last)).map_err(|error| format!("{error:?}"))?;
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
        Ok(bases)
    }

    /// The bases one at a time, for loci that mostly move forward.
    pub fn one_by_one(self) -> impl FnMut(i32) -> u8 + use<'a> {
        let (mut from, mut held) = (0, Vec::new());
        move |position| {
            let at = |from: i32, held: &Vec<u8>| {
                (usize::try_from(position - from).ok()).and_then(|at| held.get(at).copied())
            };
            at(from, &held).unwrap_or_else(|| {
                let stop = position.saturating_add((1 << 12) - 1).min(self.length());
                from = position;
                held = self
                    .bases(position, stop)
                    .expect("the reference is readable");
                held[0]
            })
        }
    }
}

/// `StringUtil.toUpperCase` then `BaseUtils.convertIUPACtoN`, which is what every query goes
/// through before a tool sees it.
///
/// The IUPAC set is the reference's own map: `N R Y M K W S B D H V`, in either case. Anything
/// that is not a base and not an ambiguity code is an error there (`errorOnBadReferenceBase`),
/// which no valid FASTA reaches.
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

#[cfg(test)]
mod tests {
    use super::*;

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
        assert!(shared.contig("other").is_none());
        for round in 0..3 {
            for (contig, length) in lengths.into_iter().enumerate() {
                let name = format!("c{contig}");
                let bases = shared.contig(&name).unwrap();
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
                for start in cuts.into_iter().chain([0, -round]) {
                    for stop in cuts {
                        assert_eq!(
                            bases.bases(start, stop).ok(),
                            file.query(&name, start, stop).ok(),
                            "{name}:{start}-{stop}"
                        );
                    }
                }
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
            assert_eq!(
                a.query(contig, start, stop).unwrap(),
                b.query(contig, start, stop).unwrap()
            );
        }
    }

    /// [`open_fasta`] over one compressed block, which a `.gzi` indexes with no entry.
    #[test]
    fn a_small_block_compressed_fasta_answers_its_own_bytes() {
        let dir = std::env::temp_dir().join(format!("gatk-open-fasta-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("r.fasta.gz");
        let packed = crate::bgzf::compress(b">c\nacgt\nRYn\n", 5).unwrap();
        std::fs::write(&fasta, packed).unwrap();
        std::fs::write(dir.join("r.fasta.gz.gzi"), 0u64.to_le_bytes()).unwrap();
        std::fs::write(dir.join("r.fasta.gz.fai"), "c\t7\t3\t4\t5\n").unwrap();
        let mut reader = open_fasta(&fasta).unwrap();
        assert_eq!(reader.query("c", 3, 6).unwrap(), b"gtRY");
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
        assert_eq!(source.query("c", 1, 7).unwrap(), b"ACGTNNN");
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
