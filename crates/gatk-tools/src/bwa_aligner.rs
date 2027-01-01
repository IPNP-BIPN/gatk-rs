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

use crate::in_order::each_in_order;

/// The files both aligners load an index from, which an image's is written out as.
fn write_index(image: &[u8], prefix: &std::path::Path) -> Result<(), String> {
    let image = crate::bwa_index_files::Image::new(image)?;
    image.write(prefix).map_err(|error| error.to_string())
}

/// The reference an image holds, loaded into bwa-mem3, which has no more use for the files then.
pub struct ImageIndex {
    pub index: BwaIndex,
}

impl ImageIndex {
    /// The image is let go before the index is loaded, which takes as much again.
    pub fn from_image(image: Vec<u8>) -> Result<ImageIndex, String> {
        // bwa-mem3-sys is compiled for SSE4.2 at least, a SIGILL and not an error without it, and AVX2
        // is the narrowest CPU this port asks about.
        #[cfg(target_arch = "x86_64")]
        if !Kernel::available().contains(&Kernel::Avx2) {
            return Err("BWA needs an x86-64 CPU with AVX2".to_string());
        }
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let prefix = directory.path().join("reference");
        write_index(&image, &prefix)?;
        drop(image);
        quiet();
        let index = BwaIndex::load(&prefix).map_err(|error| error.to_string())?;
        Ok(ImageIndex { index })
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
    Ok(crate::bwa_index_files::Image::new(image)?.contigs())
}

/// An image's index, loaded once a read is there to align.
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
        .map_err(|_| "bwa-mem3 answered with a record that does not decode")?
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
        each_in_order(
            threads,
            chunks,
            |reads| seed(reads?),
            |regs| {
                found.push(regs?);
                Ok::<_, String>(())
            },
        )?;
        let model = MemPeStat::infer_cohort(index, opts, &found).map_err(failed)?;
        let emit = |(at, regs)| emit(at, regs, Some(&model));
        each_in_order(threads, found.into_iter().enumerate(), emit, write)
    } else {
        let align = |(at, reads): (usize, Result<_, String>)| emit(at, seed(reads?)?, None);
        each_in_order(threads, chunks.enumerate(), align, write)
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
        // Off, bwa-mem4's skip of a seed inside a longer one, which takes the longer one to have been
        // extended first. Past some 690 bases the seeds are scored again, and it may not have been.
        // Once: bwa-mem4 reads the variable once, and other threads may be reading the environment.
        static SKIP_OFF: std::sync::Once = std::sync::Once::new();
        SKIP_OFF.call_once(|| std::env::set_var("BWA4_NO_SKIP_CONTAINED", "1"));
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let prefix = directory.path().join("reference");
        write_index(image, &prefix)?;
        let fm = bwa_index::FmIndex::load(&prefix).map_err(|error| error.to_string())?;
        let bns = bwa_index::BntSeq::load(&prefix).map_err(|error| error.to_string())?;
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

    /// Contigs of random bases, and their image.
    fn reference(names: &[&str], length: usize) -> (Vec<Vec<u8>>, Vec<u8>) {
        let mut state = 7u32;
        let mut random = || -> Vec<u8> {
            (0..length)
                .map(|_| {
                    state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                    b"ACGT"[(state >> 16) as usize & 3]
                })
                .collect()
        };
        let contigs: Vec<Vec<u8>> = names.iter().map(|_| random()).collect();
        let mut fasta = Vec::new();
        for (name, bases) in names.iter().zip(&contigs) {
            fasta.extend_from_slice(format!(">{name}\n").as_bytes());
            fasta.extend_from_slice(bases);
            fasta.push(b'\n');
        }
        let image = crate::bwa_index_image::build_image(&fasta).expect("an image");
        (contigs, image)
    }

    /// Two batches through one index: a read of no bases first, among and after the others, one that
    /// aligns nowhere, and a contig the header does not name.
    #[test]
    fn the_answers_come_back_in_the_order_of_the_reads() {
        let (contigs, image) = reference(&["one", "two"], 2_000);
        let elsewhere = b"ACCAGTTTGC".repeat(10);
        let named = |names: &[&str]| SamHeader {
            sequences: (names.iter())
                .map(|name| htsjdk_bam::header::SequenceRecord::new(name, 2_000))
                .collect(),
            ..SamHeader::default()
        };
        let read = |bases: &[u8]| BamRecord {
            read_bases: bases.to_vec(),
            base_qualities: vec![30; bases.len()],
            ..BamRecord::default()
        };
        let reads = [
            read(b""),
            read(&contigs[1][500..600]),
            read(b""),
            read(&elsewhere),
            read(&contigs[0][100..200]),
            read(b""),
        ];
        let align = |reads: &[BamRecord], paired, index: &Rc<Index>, header: &SamHeader| {
            align_for_pathseq(
                || Ok::<_, String>(reads.iter().cloned().map(Ok)),
                paired,
                || Ok(index.clone()),
                header,
                &AlignerOptions::default(),
                2,
            )
            .and_then(Iterator::collect::<Result<Vec<BamRecord>, _>>)
        };
        let index = Rc::new(Index::new(image.clone()));
        // The header has the contigs the other way round.
        let header = named(&["two", "one"]);
        for paired in [false, true] {
            let Ok(aligned) = align(&reads, paired, &index, &header) else {
                panic!("BWA refused the reads");
            };
            let places: Vec<(i32, i32)> = (aligned.iter())
                .map(|read| match read.flags & 0x4 {
                    0 => (read.reference_index, read.alignment_start),
                    _ => (-1, 0),
                })
                .collect();
            let none = (-1, 0);
            assert_eq!(places, [none, (0, 501), none, none, (1, 101), none]);
        }
        assert!(align(&[], false, &index, &header).is_ok_and(|none| none.is_empty()));
        let index = Rc::new(Index::new(image));
        let refusal = align(&reads[1..2], false, &index, &named(&["one"]));
        assert!(
            matches!(refusal, Err(AlignError::Aligner(message)) if message.contains("'two'")),
            "a contig the header does not name"
        );
    }

    /// Batches of more than one chunk, whose reads are to find their own alignments on any number of
    /// threads.
    #[test]
    fn a_batch_of_many_pieces_is_numbered_throughout() {
        let (contigs, image) = reference(&["one"], 9_000);
        let index = ImageIndex::from_image(image).unwrap().index;
        let mut opts = AlignerOptions::default().mem_opts().unwrap();
        let starts: Vec<usize> = (0..4 * bwa_mem3_rs::kernel_batch_size() + 100)
            .map(|read| read / 2 % 8_000 + read % 2 * 200)
            .collect();
        let reads: Vec<Vec<u8>> = (starts.iter().enumerate())
            .map(|(read, &start)| {
                let bases = &contigs[0][start..start + 70];
                match read % 2 {
                    0 => bases.to_vec(),
                    // The far read of a pair, on the other strand.
                    _ => (bases.iter().rev())
                        .map(|base| b"TGAC"[b"ACTG".iter().position(|of| of == base).unwrap()])
                        .collect(),
                }
            })
            .collect();
        let reads: Vec<&[u8]> = reads.iter().map(Vec::as_slice).collect();
        for paired in [false, true] {
            let mut align =
                |threads| align_sequences(&index, &mut opts, &reads, paired, threads).unwrap();
            let one = align(1);
            for (start, lines) in starts.iter().zip(&one) {
                let found: Vec<i32> = lines.iter().map(|line| line.alignment_start).collect();
                assert_eq!(found, [*start as i32 + 1]);
                assert_eq!(lines[0].flags & 0x2 != 0, paired);
            }
            assert!(one == align(3));
        }
        assert!(align_sequences(&index, &mut opts, &reads[1..], true, 1).is_err());
    }
}
