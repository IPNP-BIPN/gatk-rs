//! `BwaSparkEngine.ReadAligner`: one partition of reads through BWA-MEM and back into records.
//!
//! GATK calls BWA through `gatk-bwamem-jni` and builds each record itself in
//! `BwaMemAlignmentUtils.applyAlignment`. Here the aligning is bwa-mem3 (`bwa-mem3-rs`), which
//! answers with packed BAM records, so the alignment's own fields are read from those and what
//! `applyAlignment` takes from the input (the name, the bases as stored, the qualities, the read
//! group) comes from the input. On 200,000 NA12878 chr20 pairs (400,666 records), bwa-mem3's records
//! equal bwa 0.7.19's in every field `applyAlignment` keeps: flag, position, MAPQ, CIGAR, mate,
//! insert size, `NM`, `AS`, `XS`, `MD`, `XA` and `SA`.
//!
//! The batch is the call, as the JNI's is: one insert-size model is inferred over every pair of
//! the call, because a batch's statistics decide the pairs in it.
//!
//! A partition is never held: the bases go over to bwa-mem3 and its records come back through a
//! file each, and the reads are gone over a second time to be given their records.

use std::cell::{OnceCell, RefCell};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::PathBuf;
use std::rc::Rc;
use std::sync::Mutex;

use bwa_mem3_rs::{
    AlignScratch, AlnRegs, BwaIndex, IdBases, MemOpts, MemPeStat, ReadBatch, ReadPair,
    RecordOrigin, RecordSink, SingleRead,
};
#[cfg(target_arch = "x86_64")]
use gatk_engine::pair_hmm::Kernel;
use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

use crate::in_order::map_in_order;

/// The reference an image holds, indexed for bwa-mem3 in a directory of its own.
///
/// bwa-mem3 neither reads bwa 0.7's image nor builds an index, so the image's FASTA is indexed by
/// `bwa-mem4-index`, whose files are byte for byte those of `bwa-mem2 index`, which bwa-mem3 loads.
/// shortcut: every call that opens an image re-indexes its reference, seconds for chr20 and minutes
/// for a human genome; reusing an index built once beside the image is the upgrade.
pub struct ImageIndex {
    pub index: BwaIndex,
    /// The index's prefix, the FASTA itself.
    pub fasta: PathBuf,
    _directory: tempfile::TempDir,
}

impl ImageIndex {
    /// The image is let go before the index is built, which takes as much again.
    pub fn from_image(image: Vec<u8>) -> Result<ImageIndex, String> {
        // bwa-mem3-sys is compiled for SSE4.2 at least, a SIGILL and not an error without it, and AVX2
        // is the narrowest CPU this port asks about.
        #[cfg(target_arch = "x86_64")]
        if !Kernel::available().contains(&Kernel::Avx2) {
            return Err("BWA needs an x86-64 CPU with AVX2".to_string());
        }
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let fasta = directory.path().join("reference.fa");
        std::fs::write(&fasta, fasta_from_image(&image)?).map_err(|error| error.to_string())?;
        drop(image);
        bwa_index::build_index(&fasta).map_err(|error| error.to_string())?;
        quiet();
        let index = BwaIndex::load(&fasta).map_err(|error| error.to_string())?;
        Ok(ImageIndex {
            index,
            fasta,
            _directory: directory,
        })
    }
}

/// `bwa mem -v 0`: GATK's JNI prints nothing of BWA's progress.
fn quiet() {
    // SAFETY: sets a C `int` bwa-mem3 only reads.
    unsafe { bwa_mem3_sys::bwa_shim_set_verbosity(0) };
}

/// The `BwaMemAligner` setters GATK's tools call, over `mem_opt_init`'s defaults.
#[derive(Debug, Clone, Copy, Default)]
pub struct AlignerOptions {
    /// `setMaxXAHitsOption` and `setMaxXAHitsAltOption`, which every caller sets together.
    pub max_xa_hits: Option<i32>,
    /// `setMinSeedLengthOption`.
    pub min_seed_length: Option<i32>,
    /// `setOutputScoreThresholdOption`.
    pub score_threshold: Option<i32>,
}

impl AlignerOptions {
    pub fn mem_opts(&self) -> Result<MemOpts, String> {
        let mut opts = MemOpts::new().map_err(|error| error.to_string())?;
        if let Some(hits) = self.max_xa_hits {
            opts.set_xa_max_hits(hits, hits);
        }
        if let Some(length) = self.min_seed_length {
            opts.set_min_seed_len(length);
        }
        if let Some(score) = self.score_threshold {
            opts.set_minimum_score(score);
        }
        Ok(opts)
    }
}

/// The contigs an image holds, in its order.
pub fn image_contigs(image: &[u8]) -> Result<Vec<String>, String> {
    let fasta = fasta_from_image(image)?;
    Ok(String::from_utf8_lossy(&fasta)
        .lines()
        .filter_map(|line| line.strip_prefix('>').map(str::to_string))
        .collect())
}

/// `FmIndex` and `BntSeq` read a prefix on disk, and the image is the only thing naming the contigs.
pub fn fasta_from_image(image: &[u8]) -> Result<Vec<u8>, String> {
    let bad = || "not a BWA-MEM index image".to_string();
    let read64 = |at: usize| -> Result<u64, String> {
        image
            .get(at..at + 8)
            .map(|b| u64::from_le_bytes(b.try_into().expect("eight bytes")))
            .ok_or_else(bad)
    };
    let read32 = |at: usize| -> Result<u32, String> {
        image
            .get(at..at + 4)
            .map(|b| u32::from_le_bytes(b.try_into().expect("four bytes")))
            .ok_or_else(bad)
    };
    let bwt_size = read64(56)? as usize;
    let n_sa = read64(1104)? as usize;
    let bns = crate::bwa_index_image::BWT_STRUCT_BYTES
        .checked_add(bwt_size.checked_mul(4).ok_or_else(bad)?)
        .and_then(|at| at.checked_add(n_sa.checked_mul(8)?))
        .ok_or_else(bad)?;
    let l_pac = read64(bns)? as usize;
    let n_seqs = read32(bns + 8)? as usize;
    let n_holes = read32(bns + 24)? as usize;
    let holes = bns + crate::bwa_index_image::BNS_STRUCT_BYTES;
    let anns = holes + n_holes * crate::bwa_index_image::AMB_STRUCT_BYTES;
    let mut text = anns + n_seqs * crate::bwa_index_image::ANN_STRUCT_BYTES;
    let mut names = Vec::with_capacity(n_seqs);
    for _ in 0..n_seqs {
        let end_of = |from: usize| {
            image
                .get(from..)
                .and_then(|rest| rest.iter().position(|&byte| byte == 0))
                .map(|length| from + length)
                .ok_or_else(bad)
        };
        let name_end = end_of(text)?;
        names.push(image[text..name_end].to_vec());
        text = end_of(name_end + 1)? + 1;
    }
    let pac = image.get(text..text + l_pac / 4 + 1).ok_or_else(bad)?;
    let mut bases: Vec<u8> = (0..l_pac)
        .map(|i| b"ACGT"[usize::from(pac[i >> 2] >> ((!i & 3) << 1) & 3)])
        .collect();
    // A hole goes back to being a hole, so that the index's own `lrand48` fills it again.
    for hole in 0..n_holes {
        let at = holes + hole * crate::bwa_index_image::AMB_STRUCT_BYTES;
        let offset = read64(at)? as usize;
        let length = read32(at + 8)? as usize;
        bases
            .get_mut(offset..offset + length)
            .ok_or_else(bad)?
            .fill(b'N');
    }
    let mut fasta = Vec::with_capacity(l_pac + n_seqs * 32);
    for (index, name) in names.iter().enumerate() {
        let at = anns + index * crate::bwa_index_image::ANN_STRUCT_BYTES;
        let offset = read64(at)? as usize;
        let length = read32(at + 8)? as usize;
        fasta.push(b'>');
        fasta.extend_from_slice(name);
        fasta.push(b'\n');
        fasta.extend_from_slice(bases.get(offset..offset + length).ok_or_else(bad)?);
        fasta.push(b'\n');
    }
    Ok(fasta)
}

/// An image's contigs, indexed once a read is there to align.
pub struct Index {
    image: RefCell<Vec<u8>>,
    built: OnceCell<Result<ImageIndex, String>>,
}

impl Index {
    pub fn new(image: Vec<u8>) -> Self {
        Index {
            image: RefCell::new(image),
            built: OnceCell::new(),
        }
    }

    fn get(&self) -> Result<&ImageIndex, String> {
        let build = || ImageIndex::from_image(self.image.take());
        self.built
            .get_or_init(build)
            .as_ref()
            .map_err(String::clone)
    }
}

/// The bases of the reads to align, on disk: BWA takes nothing else of them.
pub struct Sequences {
    file: BufWriter<File>,
    count: usize,
    paired: bool,
}

impl Sequences {
    pub fn create(paired: bool) -> std::io::Result<Self> {
        Ok(Sequences {
            file: BufWriter::new(tempfile::tempfile()?),
            count: 0,
            paired,
        })
    }

    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    pub fn push(&mut self, bases: &[u8]) -> std::io::Result<()> {
        self.count += 1;
        self.file.write_all(&(bases.len() as u32).to_le_bytes())?;
        self.file.write_all(bases)
    }

    /// `BwaMemAligner.alignSeqs`: what BWA says of each read, with the contigs numbered as `header`
    /// numbers them.
    fn align(
        self,
        index: &Index,
        header: &SamHeader,
        options: &AlignerOptions,
        threads: usize,
    ) -> Result<Answers, String> {
        let failed = |error: std::io::Error| error.to_string();
        let mut records = tempfile::tempfile().map_err(failed)?;
        if !self.is_empty() {
            let index = &index.get()?.index;
            // `applyAlignment` looks the contig up by its name, whatever the header holds.
            let mut known = HashMap::new();
            for (at, sequence) in header.sequences.iter().enumerate() {
                known.entry(sequence.name.as_str()).or_insert(at as i32);
            }
            let contigs: Vec<_> = (0..index.n_contigs())
                .map(|contig| {
                    let name = index.contig_name(contig);
                    known.get(name).copied().ok_or_else(|| {
                        format!("Reference index for '{name}' not found in sequence dictionary.")
                    })
                })
                .collect();
            let mut file = self.file.into_inner().map_err(|error| error.to_string())?;
            file.rewind().map_err(failed)?;
            let mut file = BufReader::new(file);
            let reads = (0..self.count).map(|_| sized(&mut file).map_err(failed));
            let mut opts = options.mem_opts()?;
            let mut out = BufWriter::new(&mut records);
            align_batch(
                index,
                &mut opts,
                reads,
                self.paired,
                threads,
                &contigs,
                &mut out,
            )?;
            out.flush().map_err(failed)?;
        }
        records.rewind().map_err(failed)?;
        Ok(Answers {
            records: BufReader::new(records),
            next: None,
        })
    }
}

/// So many bytes, and then those bytes.
fn sized(from: &mut impl Read) -> std::io::Result<Vec<u8>> {
    let mut size = [0; 4];
    from.read_exact(&mut size)?;
    let mut bytes = vec![0; u32::from_le_bytes(size) as usize];
    from.read_exact(&mut bytes)?;
    Ok(bytes)
}

/// What BWA said of a partition's reads, in their order, on its way from the file it was written to.
struct Answers {
    records: BufReader<File>,
    /// The first record of a read not asked for yet.
    next: Option<(usize, BamRecord)>,
}

impl Answers {
    /// The records that answer read `index`, asked for in order.
    fn of(&mut self, index: usize) -> Result<Vec<BamRecord>, String> {
        let mut answers = Vec::new();
        loop {
            let next = match self.next.take() {
                None => next_record(&mut self.records)?,
                next => next,
            };
            match next {
                Some((read, record)) if read == index => answers.push(record),
                Some((read, _)) if read < index => {
                    return Err(format!("BWA answered for read {read} after its turn"));
                }
                next => {
                    self.next = next;
                    return Ok(answers);
                }
            }
        }
    }
}

/// The records of a chunk as [`next_record`] reads them back: the number of the read each answers,
/// its size, and the record as a BAM holds it.
struct Packed<'a> {
    /// The number of the chunk's first read.
    first: usize,
    /// What to number the index's contigs, or why one cannot be. One past the end keeps its own.
    contigs: &'a [Result<i32, String>],
    records: Vec<u8>,
    refused: Option<String>,
}

impl RecordSink for Packed<'_> {
    fn emit(&mut self, origin: RecordOrigin, body: &[u8]) {
        let second = u16::from_le_bytes([body[14], body[15]]) & 0x80 != 0;
        let read = match origin {
            RecordOrigin::Pair(pair) => self.first + 2 * pair + usize::from(second),
            RecordOrigin::Single(read) => self.first + read,
        };
        self.records.extend_from_slice(&(read as u64).to_le_bytes());
        self.records
            .extend_from_slice(&(body.len() as u32).to_le_bytes());
        let at = self.records.len();
        self.records.extend_from_slice(body);
        // `refID` and `next_refID`.
        for field in [0, 20] {
            let contig = body[field..field + 4].try_into().expect("four bytes");
            match self.contigs.get(i32::from_le_bytes(contig) as usize) {
                Some(Ok(contig)) => {
                    self.records[at + field..][..4].copy_from_slice(&contig.to_le_bytes());
                }
                Some(Err(unknown)) => {
                    self.refused.get_or_insert_with(|| unknown.clone());
                }
                None => {}
            }
        }
    }
}

/// The next record [`Packed`] wrote, and the number of the read it answers.
fn next_record(from: &mut impl BufRead) -> Result<Option<(usize, BamRecord)>, String> {
    let failed = |error: std::io::Error| error.to_string();
    if from.fill_buf().map_err(failed)?.is_empty() {
        return Ok(None);
    }
    let mut read = [0; 8];
    from.read_exact(&mut read).map_err(failed)?;
    let body = sized(from).map_err(failed)?;
    let mut packed = (body.len() as u32).to_le_bytes().to_vec();
    packed.extend_from_slice(&body);
    let (record, _) = BamRecord::decode(&packed)
        .map_err(|error| format!("{error:?}"))?
        .ok_or("bwa-mem3 answered with a truncated record")?;
    Ok(Some((u64::from_le_bytes(read) as usize, record)))
}

/// bwa-mem3 over `reads` as one batch, its records to `out` in the order of the reads. A pair is two
/// consecutive reads.
///
/// The batch is split over `threads` for seeding and for pairing, with one insert-size model
/// inferred over all of it in between, and global read numbers throughout, which is what makes
/// the answer the same for any thread count.
fn align_batch<S: AsRef<[u8]> + Send>(
    index: &BwaIndex,
    opts: &mut MemOpts,
    mut reads: impl Iterator<Item = Result<S, String>>,
    paired: bool,
    threads: usize,
    contigs: &[Result<i32, String>],
    out: &mut impl Write,
) -> Result<(), String> {
    let failed = |error: bwa_mem3_rs::Error| error.to_string();
    opts.set_pe(paired);
    let opts = &*opts;
    let chunk = bwa_mem3_rs::kernel_batch_size() * (1 + usize::from(paired));
    let chunks = std::iter::from_fn(|| {
        let reads: Result<Vec<S>, String> = reads.by_ref().take(chunk).collect();
        (!reads.as_ref().is_ok_and(Vec::is_empty)).then_some(reads)
    });
    // One for each thread, whichever chunk it is at.
    let idle = Mutex::new(Vec::<AlignScratch>::new());
    let scratch = || {
        let scratch = idle.lock().expect("no thread panics with it").pop();
        scratch.map_or_else(|| AlignScratch::new().map_err(failed), Ok)
    };
    let put_back = |scratch: AlignScratch| {
        idle.lock().expect("no thread panics with it").push(scratch);
    };
    let seed = |reads: Vec<S>| -> Result<AlnRegs, String> {
        // A name only labels a record, and bwa-mem3 numbers reads itself: no name is needed.
        let (mut pairs, mut singles) = (Vec::new(), Vec::new());
        if paired {
            pairs.extend(reads.chunks(2).map(|pair| ReadPair {
                name_r1: b"",
                seq_r1: pair[0].as_ref(),
                qual_r1: None,
                name_r2: b"",
                seq_r2: pair[1].as_ref(),
                qual_r2: None,
            }));
        } else {
            singles.extend(reads.iter().map(|read| SingleRead {
                name: b"",
                seq: read.as_ref(),
                qual: None,
            }));
        }
        let batch = ReadBatch {
            pairs: &pairs,
            singles: &singles,
        };
        let mut own = scratch()?;
        let regs = bwa_mem3_rs::seed_extend(index, opts, &mut own, &batch).map_err(failed)?;
        put_back(own);
        Ok(regs)
    };
    let emit = |at: usize, regs: AlnRegs, model: Option<&MemPeStat>| -> Result<Vec<u8>, String> {
        let first = at * chunk;
        let ids = IdBases {
            first_single_id: first as u64,
            first_pair_id: first as u64 / 2,
        };
        let mut packed = Packed {
            first,
            contigs,
            records: Vec::new(),
            refused: None,
        };
        let mut own = scratch()?;
        bwa_mem3_rs::pair_emit(index, opts, &mut own, regs, model, ids, &mut packed)
            .map_err(failed)?;
        put_back(own);
        packed.refused.map_or(Ok(packed.records), Err)
    };
    let write = |records: Result<Vec<u8>, String>| -> Result<(), String> {
        out.write_all(&records?).map_err(|error| error.to_string())
    };
    if paired {
        // The one model is inferred from what seeding found for every read, which is all held.
        let mut found = Vec::new();
        map_in_order(chunks, threads, seed, |regs| {
            found.push(regs?);
            Ok::<_, String>(())
        })?;
        let model = MemPeStat::infer_cohort(index, opts, &found).map_err(failed)?;
        let found = found.into_iter().enumerate().map(Ok);
        let emit = |(at, regs)| emit(at, regs, Some(&model));
        map_in_order(found, threads, emit, write)
    } else {
        let chunks = chunks.enumerate();
        let chunks = chunks.map(|(at, reads)| Ok::<_, String>((at, reads?)));
        let align = |(at, reads)| emit(at, seed(reads)?, None);
        map_in_order(chunks, threads, align, write)
    }
}

/// bwa-mem3 over `sequences` as one batch: every record of each sequence, in its order, with the
/// contigs numbered as the index numbers them. A pair is two consecutive sequences.
pub fn align_sequences(
    index: &BwaIndex,
    opts: &mut MemOpts,
    sequences: &[&[u8]],
    paired: bool,
    threads: usize,
) -> Result<Vec<Vec<BamRecord>>, String> {
    if paired && !sequences.len().is_multiple_of(2) {
        return Err("paired alignment of an odd number of sequences".to_string());
    }
    let mut records = Vec::new();
    let reads = sequences.iter().map(|bases| Ok(*bases));
    align_batch(index, opts, reads, paired, threads, &[], &mut records)?;
    let mut answers = vec![Vec::new(); sequences.len()];
    let mut records = records.as_slice();
    while let Some((read, record)) = next_record(&mut records)? {
        answers
            .get_mut(read)
            .ok_or_else(|| format!("BWA answered for read {read} of {}", sequences.len()))?
            .push(record);
    }
    Ok(answers)
}

/// Why `ReadAligner.apply` failed: a read it was to take, or what it says.
pub enum AlignError<E> {
    Read(E),
    Aligner(String),
}

/// `ReadAligner.apply`: every alignment of every read, in the reads' order. The reads are gone over
/// twice, for BWA and to be given their alignments, and none is held.
pub fn align<'a, E: 'a, R: Iterator<Item = Result<BamRecord, E>> + 'a>(
    reads: impl Fn() -> Result<R, E>,
    paired: bool,
    image: Vec<u8>,
    header: &SamHeader,
    threads: usize,
) -> Result<impl Iterator<Item = Result<BamRecord, AlignError<E>>> + 'a, AlignError<E>> {
    let mut varying = None;
    let mut first = String::new();
    let sequences = sequences_of(&reads, paired, |at, read| {
        if paired && at.is_multiple_of(2) {
            first.clone_from(&read.read_name);
        } else if paired && varying.is_none() && first != read.read_name {
            varying = Some(format!(
                "Read pair has varying template name: {first} .vs {}",
                read.read_name
            ));
        }
    })?;
    if paired && !sequences.count.is_multiple_of(2) {
        return Err(AlignError::Aligner(
            "We're supposed to be aligning paired reads, but there are an odd number of them."
                .to_string(),
        ));
    }
    if let Some(varying) = varying {
        return Err(AlignError::Aligner(varying));
    }
    let answers = sequences
        .align(
            &Index::new(image),
            header,
            &AlignerOptions::default(),
            threads,
        )
        .map_err(AlignError::Aligner)?;
    answered(reads, answers, |read, records| {
        let records = records.into_iter();
        records
            .map(|record| apply_alignment(&read, record, true))
            .collect()
    })
}

/// The reads for BWA, each shown to `see` with its number.
fn sequences_of<E, R: Iterator<Item = Result<BamRecord, E>>>(
    reads: impl Fn() -> Result<R, E>,
    paired: bool,
    mut see: impl FnMut(usize, &BamRecord),
) -> Result<Sequences, AlignError<E>> {
    let refused = |error: std::io::Error| AlignError::Aligner(error.to_string());
    let mut sequences = Sequences::create(paired).map_err(refused)?;
    for read in reads().map_err(AlignError::Read)? {
        let read = read.map_err(AlignError::Read)?;
        see(sequences.count, &read);
        sequences.push(&read.read_bases).map_err(refused)?;
    }
    Ok(sequences)
}

/// What `apply` makes of each read and the records that answer it.
fn answered<'a, E: 'a, R: Iterator<Item = Result<BamRecord, E>> + 'a>(
    reads: impl Fn() -> Result<R, E>,
    mut answers: Answers,
    apply: impl Fn(BamRecord, Vec<BamRecord>) -> Vec<BamRecord> + 'a,
) -> Result<impl Iterator<Item = Result<BamRecord, AlignError<E>>> + 'a, AlignError<E>> {
    let mut reads = reads().map_err(AlignError::Read)?.enumerate();
    let mut aligned = Vec::new().into_iter();
    Ok(std::iter::from_fn(move || loop {
        if let Some(record) = aligned.next() {
            return Some(Ok(record));
        }
        let (index, read) = reads.next()?;
        let read = match read {
            Ok(read) => read,
            Err(error) => return Some(Err(AlignError::Read(error))),
        };
        aligned = match answers.of(index) {
            Ok(records) => apply(read, records).into_iter(),
            Err(message) => return Some(Err(AlignError::Aligner(message))),
        };
    }))
}

/// `PSBwaAligner.apply`: each read takes its primary line and nothing else, under the aligner's own
/// options, and with no `AS` or `XS` on one that stayed unmapped. The reads are gone over twice.
/// `index` is asked for once the reads are there for it.
pub fn align_for_pathseq<'a, E: 'a, R: Iterator<Item = Result<BamRecord, E>> + 'a>(
    reads: impl Fn() -> Result<R, E>,
    paired: bool,
    index: impl FnOnce() -> Result<Rc<Index>, E>,
    header: &SamHeader,
    options: &AlignerOptions,
    threads: usize,
) -> Result<impl Iterator<Item = Result<BamRecord, AlignError<E>>> + 'a, AlignError<E>> {
    let sequences = sequences_of(&reads, paired, |_, _| {})?;
    let index = index().map_err(AlignError::Read)?;
    if paired && !sequences.count.is_multiple_of(2) {
        return Err(AlignError::Aligner(
            "Bad input: Expected paired reads but there are an odd number".to_string(),
        ));
    }
    let answers = sequences
        .align(&index, header, options, threads)
        .map_err(AlignError::Aligner)?;
    answered(reads, answers, |read, records| {
        let is_primary = |record: &BamRecord| record.flags & (0x100 | 0x800) == 0;
        vec![match records.into_iter().find(is_primary) {
            Some(record) => apply_alignment(&read, record, false),
            None => read,
        }]
    })
}

/// `PSBwaFilter.apply`: which of the reads have no line that is a good enough match to the host.
/// `keeps` is `HostAlignmentReadFilter.test` over a line's CIGAR and `NM`.
pub fn host_filter(
    reads: Sequences,
    index: &Index,
    header: &SamHeader,
    min_seed_length: i32,
    keeps: impl Fn(&BamRecord) -> bool,
    threads: usize,
) -> Result<Vec<bool>, String> {
    let options = AlignerOptions {
        max_xa_hits: Some(0),
        min_seed_length: Some(min_seed_length),
        score_threshold: Some(0),
    };
    let count = reads.count;
    let mut answers = reads.align(index, header, &options, threads)?;
    (0..count)
        .map(|index| {
            let records = answers.of(index)?;
            let kept = |record: &BamRecord| record.cigar.is_empty() || keeps(record);
            Ok(records.iter().all(kept))
        })
        .collect()
}

/// `applyAlignment` over one line: the bases and qualities are the input's, turned round for a
/// reverse strand and cut to what a supplementary line's hard clips leave.
fn apply_alignment(read: &BamRecord, alignment: BamRecord, generic: bool) -> BamRecord {
    const REVERSE: u16 = 0x10;
    const SECONDARY: u16 = 0x100;
    let mut bases = read.read_bases.clone();
    let mut qualities = read.base_qualities.clone();
    if alignment.flags & REVERSE != 0 && alignment.flags & SECONDARY == 0 {
        bases.reverse();
        for base in &mut bases {
            *base = match *base {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                other => other,
            };
        }
        qualities.reverse();
    }
    let (start, length) = (
        leading_hard_clip(&alignment.cigar),
        alignment.read_bases.len(),
    );
    if alignment.read_bases.len() != bases.len() {
        bases = bases[start..start + length].to_vec();
        if !qualities.is_empty() {
            qualities = qualities[start..start + length].to_vec();
        }
    }
    // `createSATags` builds the list BWA wrote, and the record takes it last.
    let mut tags = Tags::new();
    if alignment.cigar.is_empty() {
        if generic {
            tags.insert(Tag::new(b"AS"), TagValue::Int(0));
            tags.insert(Tag::new(b"XS"), TagValue::Int(0));
        }
    } else {
        for name in [b"NM", b"AS", b"XS", b"MD", b"XA"] {
            if let Some(value) = alignment.tags.get(Tag::new(name)) {
                tags.insert(Tag::new(name), value.clone());
            }
        }
    }
    if let Some(group) = read.tags.get(Tag::new(b"RG")) {
        tags.insert(Tag::new(b"RG"), group.clone());
    }
    // `BwaMemAlignmentUtils.makeSAMRecords` writes it, which the PathSeq aligner does not go through.
    if generic {
        if let Some(value) = alignment.tags.get(Tag::new(b"SA")) {
            tags.insert(Tag::new(b"SA"), value.clone());
        }
    }
    BamRecord {
        read_name: read.read_name.clone(),
        read_bases: bases,
        base_qualities: qualities,
        tags,
        ..alignment
    }
}

fn leading_hard_clip(cigar: &Cigar) -> usize {
    match cigar.elements.first() {
        Some(element) if element.op.to_char() == b'H' => element.length as usize,
        _ => 0,
    }
}

/// What `BwaMemAlignment` says of one line of a contig, with the JNI's fields as `alignSeqs` fills
/// them in. `ref_id` is -1 on the one line of a contig that did not align.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ContigAlignment {
    pub ref_id: i32,
    pub start: i64,
    /// `getRefEnd`: past the last base aligned.
    pub end: i64,
    pub reverse: bool,
    pub supplementary: bool,
    pub mapq: u32,
    pub cigar: String,
    pub mismatches: i32,
    pub score: i32,
    pub suboptimal: i32,
    pub md: String,
    pub xa: Option<String>,
}

/// `BwaMemAligner` under options bwa-mem3 cannot be given, over single sequences: those of
/// `FindBreakpointEvidenceSpark` ([`Self::from_image`]) and of `FilterAlignmentArtifacts`
/// ([`Self::for_unitigs`]).
///
/// `setIntraCtgOptions` writes its fields into the C struct through a `ByteBuffer`, and libbwa fills
/// its scoring matrix only once, when the options are initialized. So a mismatch still costs what
/// the matrix says, 4, while `b` is 9 for what reads it directly, the MAPQ's identity and the
/// near-tie window. `bwa mem -B 9` refills the matrix and could not give this, which is why this is
/// the library and not the command.
///
/// This is the one aligner still on bwa-mem4: `bwa-mem3-rs` 0.6.3 has no setter for the Z-dropoff,
/// the drop ratio, the split factor or `MEM_F_ALL`, and no way to set `b` without refilling the
/// matrix (`docs/bwa-mem3.md`).
pub struct ContigAligner {
    fm: bwa_index::FmIndex,
    bns: bwa_index::BntSeq,
    options: bwa_mem4_core::MemOpt,
    _directory: tempfile::TempDir,
}

impl ContigAligner {
    /// After `setIntraCtgOptions` and `setZDropOption`.
    pub fn from_image(image: &[u8], z_dropoff: i32) -> Result<ContigAligner, String> {
        Self::with_options(
            image,
            bwa_mem4_core::MemOpt {
                o_del: 16,
                o_ins: 16,
                b: 9,
                pen_clip5: 5,
                pen_clip3: 5,
                zdrop: z_dropoff,
                ..bwa_mem4_core::MemOpt::default()
            },
        )
    }

    /// As `RealignmentEngine` sets it: every alignment of a sequence is a line of its own.
    pub fn for_unitigs(
        image: &[u8],
        min_seed_length: i32,
        drop_ratio: f32,
        split_factor: f32,
    ) -> Result<ContigAligner, String> {
        Self::with_options(
            image,
            bwa_mem4_core::MemOpt {
                min_seed_len: min_seed_length,
                drop_ratio,
                split_factor,
                flag: bwa_mem4_core::opt::flags::ALL,
                ..bwa_mem4_core::MemOpt::default()
            },
        )
    }

    fn with_options(image: &[u8], options: bwa_mem4_core::MemOpt) -> Result<ContigAligner, String> {
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let fasta = directory.path().join("reference.fa");
        std::fs::write(&fasta, fasta_from_image(image)?).map_err(|error| error.to_string())?;
        bwa_index::build_index(&fasta).map_err(|error| error.to_string())?;
        let fm = bwa_index::FmIndex::load(&fasta).map_err(|error| error.to_string())?;
        let bns = bwa_index::BntSeq::load(&fasta).map_err(|error| error.to_string())?;
        Ok(ContigAligner {
            fm,
            bns,
            options,
            _directory: directory,
        })
    }

    /// `alignSeqs` of one assembly's contigs. A contig's number in the call breaks a score tie in
    /// `mem_mark_primary_se`, so the call has to be one assembly's, as it is in the reference.
    pub fn align(&self, contigs: &[Vec<u8>]) -> Vec<Vec<ContigAlignment>> {
        let (fm, bns, options) = (&self.fm, &self.bns, &self.options);
        contigs
            .iter()
            .enumerate()
            .map(|(id, contig)| {
                let codes: Vec<u8> = contig
                    .iter()
                    .map(|&base| bwa_mem4_core::dna::nt4(base))
                    .collect();
                let length = codes.len() as i32;
                let found = bwa_mem4_mem::align_read(fm, bns, options, &codes);
                let mut regions = bwa_mem4_mem::mem_sort_dedup_patch(fm, options, &codes, found);
                bwa_mem4_mem::stamp_is_alt(bns, &mut regions);
                bwa_mem4_mem::mem_mark_primary_se(options, &mut regions, id as u64);
                // `mem_reg2sam`: under `MEM_F_ALL` a secondary is a line and no line has an `XA`.
                let all = options.flag & bwa_mem4_core::opt::flags::ALL != 0;
                let alternates = if all {
                    vec![None; regions.len()]
                } else {
                    bwa_mem4_mem::alt::mem_gen_alt(fm, bns, options, &regions, length, &codes)
                };
                let mut lines: Vec<ContigAlignment> = Vec::new();
                for (region, xa) in regions.iter().zip(alternates) {
                    let secondary = region.secondary >= 0;
                    if region.score < options.t || secondary && (region.is_alt || !all) {
                        continue;
                    }
                    if secondary
                        && region.secondary < i32::MAX
                        && (region.score as f32)
                            < regions[region.secondary as usize].score as f32 * options.drop_ratio
                    {
                        continue;
                    }
                    let aln = bwa_mem4_mem::reg2aln(fm, bns, options, length, &codes, region);
                    let mut mapq = match secondary {
                        true => 0,
                        false => bwa_mem4_mem::mem_approx_mapq_se(options, region),
                    };
                    if let Some(first) = lines.first() {
                        if !region.is_alt && mapq > first.mapq {
                            mapq = first.mapq;
                        }
                    }
                    lines.push(ContigAlignment {
                        ref_id: aln.rid,
                        start: aln.pos,
                        // BAM's operators: M is 0 and D is 2.
                        end: aln.pos
                            + (aln.cigar.iter())
                                .filter(|element| matches!(**element & 0xf, 0 | 2))
                                .map(|element| i64::from(element >> 4))
                                .sum::<i64>(),
                        reverse: aln.is_rev,
                        supplementary: !lines.is_empty() && !secondary,
                        mapq,
                        cigar: bwa_mem4_mem::cigar_string(&aln.cigar),
                        mismatches: aln.nm,
                        score: aln.score,
                        suboptimal: if secondary { -1 } else { aln.sub },
                        md: aln.md,
                        xa,
                    });
                }
                if lines.is_empty() {
                    lines.push(ContigAlignment {
                        ref_id: -1,
                        start: -1,
                        end: -1,
                        reverse: false,
                        supplementary: false,
                        mapq: 0,
                        cigar: String::new(),
                        mismatches: 0,
                        score: 0,
                        suboptimal: 0,
                        md: String::new(),
                        xa: None,
                    });
                }
                lines
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Reads cut out of a reference, more than a chunk of them, come back where they were cut, on
    /// the contig as the header numbers it.
    #[test]
    fn a_read_is_given_its_own_alignment() {
        let mut random = gatk_engine::java_random::JavaRandom::new(7);
        let mut contig = || -> Vec<u8> {
            let base = |_| b"ACGT"[random.next_int_bound(4) as usize];
            (0..9_000).map(base).collect()
        };
        let contigs = [contig(), contig()];
        let fasta = [b">a\n", &*contigs[0], b"\n>b\n", &*contigs[1], b"\n"].concat();
        let image = crate::bwa_index_image::build_image(&fasta).unwrap();
        let named = |name| htsjdk_bam::header::SequenceRecord::new(name, 9_000);
        let header = SamHeader {
            sequences: vec![named("b"), named("a")],
            ..SamHeader::default()
        };
        // Each read's contig, start and length: mates face each other.
        let cut = |read: usize| {
            let start = read / 2 * 13 % 8_000 + read % 2 * 300;
            (read / 2 % 2, start, 100 + read % 40)
        };
        let reads: Vec<BamRecord> = (0..5_000)
            .map(|read| {
                let (contig, start, length) = cut(read);
                let mut bases = contigs[contig][start..start + length].to_vec();
                if read % 2 == 1 {
                    bases.reverse();
                    for base in &mut bases {
                        *base = htsjdk_bam::sequence::complement(*base);
                    }
                }
                BamRecord {
                    read_name: (read / 2).to_string(),
                    base_qualities: vec![30; length],
                    read_bases: bases,
                    ..BamRecord::default()
                }
            })
            .collect();
        for (paired, threads) in [(true, 1), (true, 3), (false, 1), (false, 3)] {
            let given = || Ok::<_, String>(reads.iter().cloned().map(Ok));
            let aligned: Result<Vec<BamRecord>, _> =
                align(given, paired, image.clone(), &header, threads).and_then(Iterator::collect);
            let aligned = aligned.unwrap_or_else(|_| panic!("BWA refused the reads"));
            assert_eq!(aligned.len(), reads.len());
            for (read, record) in aligned.iter().enumerate() {
                let (contig, start, length) = cut(read);
                let on = 1 - contig as i32;
                assert_eq!(record.read_name, reads[read].read_name);
                assert_eq!(record.reference_index, on);
                assert_eq!(record.mate_reference_index, if paired { on } else { -1 });
                assert_eq!(record.alignment_start, start as i32 + 1);
                assert_eq!(record.cigar.to_text(), format!("{length}M"));
            }
        }
    }
}
