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

use std::io::{BufRead, BufReader, Write};
use std::sync::Mutex;

use bwa_mem3_rs::{
    AlignScratch, AlnRegs, BwaIndex, IdBases, MemOpts, MemPeStat, ReadBatch, ReadPair, RecordBody,
    RecordOrigin, RecordSink, SingleRead,
};
#[cfg(target_arch = "x86_64")]
use gatk_engine::pair_hmm::Kernel;
use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

use crate::in_order::map_in_order;

/// The files both aligners load an index from, which an image's is written out as.
fn write_index(image: &[u8], prefix: &std::path::Path) -> Result<(), String> {
    let image = crate::bwa_index_files::Image::new(image)?;
    image.write(prefix).map_err(|error| error.to_string())
}

/// The reference an image holds, loaded into bwa-mem3, which has no more use for the files then.
pub struct ImageIndex {
    index: BwaIndex,
    /// bwa-mem3's working memory, some 24 MB for each worker, kept for the calls to come.
    scratches: Mutex<Vec<AlignScratch>>,
}

impl ImageIndex {
    pub fn from_image(image: &[u8]) -> Result<ImageIndex, String> {
        // bwa-mem3-sys is compiled for SSE4.2 at least, a SIGILL and not an error without it, and AVX2
        // is the narrowest CPU this port asks about.
        #[cfg(target_arch = "x86_64")]
        if !Kernel::available().contains(&Kernel::Avx2) {
            return Err("BWA needs an x86-64 CPU with AVX2".to_string());
        }
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let prefix = directory.path().join("reference");
        write_index(image, &prefix)?;
        quiet();
        let index = BwaIndex::load(&prefix).map_err(|error| error.to_string())?;
        Ok(ImageIndex {
            index,
            scratches: Mutex::default(),
        })
    }

    /// The contigs, as the image numbers them.
    pub fn contigs(&self) -> Vec<String> {
        let name = |contig| self.index.contig_name(contig).to_string();
        (0..self.index.n_contigs()).map(name).collect()
    }

    /// Every record of each of `sequences`, aligned as one batch, with the contigs numbered as the
    /// image numbers them. A pair is two consecutive sequences.
    pub fn align_sequences(
        &self,
        opts: &mut MemOpts,
        sequences: &[Vec<u8>],
        paired: bool,
        threads: usize,
    ) -> Result<Vec<Vec<BamRecord>>, String> {
        let mut batch = Batch::new(paired);
        sequences.iter().for_each(|bases| batch.push(bases));
        let mut answers = vec![Vec::new(); sequences.len()];
        self.align(batch, opts, threads, |records| {
            let (mut records, mut packed) = (records.bytes.as_slice(), Vec::new());
            while let Some((read, record)) = next_record(&mut records, &mut packed)? {
                answers[read].push(record);
            }
            Ok(())
        })?;
        Ok(answers)
    }

    /// bwa-mem3 over a batch, whose records are handed to `give` in the order of its reads.
    ///
    /// The batch is cut in pieces for seeding and for pairing, with one insert-size model inferred
    /// over all of it in between, and the batch's own read numbers throughout, which is what makes
    /// the answer the same for any thread count. Reads that are no pairs wait for no model.
    fn align(
        &self,
        batch: Batch,
        opts: &mut MemOpts,
        threads: usize,
        mut give: impl FnMut(Records) -> Result<(), String>,
    ) -> Result<(), String> {
        let paired = batch.paired;
        if paired && !batch.count.is_multiple_of(2) {
            return Err("paired alignment of an odd number of sequences".to_string());
        }
        let opts = &*opts.set_pe(paired);
        let seed = |piece: Piece| -> Result<AlnRegs, String> {
            let reads = piece.reads();
            // A name only labels a record, and bwa-mem3 numbers reads itself: no name is needed.
            let (mut pairs, mut singles) = (Vec::new(), Vec::new());
            if paired {
                pairs.extend(reads.chunks(2).map(|pair| ReadPair {
                    name_r1: b"",
                    seq_r1: pair[0],
                    qual_r1: None,
                    name_r2: b"",
                    seq_r2: pair[1],
                    qual_r2: None,
                }));
            } else {
                singles.extend(reads.iter().map(|seq| SingleRead {
                    name: b"",
                    seq,
                    qual: None,
                }));
            }
            let reads = ReadBatch {
                pairs: &pairs,
                singles: &singles,
            };
            self.working(|scratch| bwa_mem3_rs::seed_extend(&self.index, opts, scratch, &reads))
        };
        let emit = |at: usize, regs: AlnRegs, pestat: Option<&MemPeStat>| {
            let first = at * PIECE;
            let bytes = Vec::new();
            let mut records = Records { first, bytes };
            let ids = IdBases {
                first_single_id: first as u64,
                first_pair_id: first as u64 / 2,
            };
            let index = &self.index;
            self.working(|scratch| {
                bwa_mem3_rs::pair_emit(index, opts, scratch, regs, pestat, ids, &mut records)
            })?;
            Ok::<_, String>(records)
        };
        let pieces = batch.pieces.into_iter();
        if !paired {
            let work = |(at, piece)| emit(at, seed(piece)?, None);
            return map_in_order(pieces.enumerate().map(Ok), threads, work, |records| {
                give(records?)
            });
        }
        let mut regs = Vec::with_capacity(pieces.len());
        map_in_order(pieces.map(Ok), threads, seed, |seeded| {
            regs.push(seeded?);
            Ok::<_, String>(())
        })?;
        let pestat = MemPeStat::infer_cohort(&self.index, opts, &regs);
        let pestat = pestat.map_err(|error| error.to_string())?;
        let work = |(at, regs)| emit(at, regs, Some(&pestat));
        let regs = regs.into_iter().enumerate().map(Ok);
        map_in_order(regs, threads, work, |records| give(records?))
    }

    fn working<T>(
        &self,
        work: impl FnOnce(&mut AlignScratch) -> bwa_mem3_rs::Result<T>,
    ) -> Result<T, String> {
        let scratches = || self.scratches.lock().expect("no worker panics holding it");
        let kept = scratches().pop();
        let mut scratch = match kept {
            Some(scratch) => scratch,
            None => AlignScratch::new().map_err(|error| error.to_string())?,
        };
        let done = work(&mut scratch).map_err(|error| error.to_string());
        scratches().push(scratch);
        done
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

/// How many reads a worker takes at a time: a multiple of the ones bwa-mem3's kernels do.
const PIECE: usize = 2048;

/// The reads `BwaMemAligner.alignSeqs` takes in one call. Paired, each two are a pair.
pub struct Batch {
    paired: bool,
    count: usize,
    pieces: Vec<Piece>,
}

/// The bases of some reads, end to end, and where those of each end.
#[derive(Default)]
struct Piece {
    bases: Vec<u8>,
    ends: Vec<usize>,
}

impl Piece {
    fn reads(&self) -> Vec<&[u8]> {
        let mut start = 0;
        let read = |&end| &self.bases[std::mem::replace(&mut start, end)..end];
        self.ends.iter().map(read).collect()
    }
}

impl Batch {
    pub fn new(paired: bool) -> Batch {
        Batch {
            paired,
            count: 0,
            pieces: Vec::new(),
        }
    }

    /// How many reads the batch holds.
    pub fn count(&self) -> usize {
        self.count
    }

    /// Adds a read, of which BWA looks at the bases alone.
    pub fn push(&mut self, bases: &[u8]) {
        if self.count.is_multiple_of(PIECE) {
            self.pieces.push(Piece::default());
        }
        self.count += 1;
        let piece = self.pieces.last_mut().expect("just pushed");
        piece.bases.extend_from_slice(bases);
        piece.ends.push(piece.bases.len());
    }

    /// `alignSeqs` itself.
    pub fn align(self, bwa: &mut Bwa) -> Result<Answers, String> {
        let mut answers = Answers::default();
        if self.count == 0 {
            return Ok(answers);
        }
        let error = |error: std::io::Error| error.to_string();
        let mut opts = bwa.options.mem_opts()?;
        let threads = bwa.threads;
        let (index, places) = bwa.index()?;
        let mut seen = vec![false; places.len()];
        let mut file = tempfile::NamedTempFile::new().map_err(error)?;
        index.align(self, &mut opts, threads, |mut records| {
            for body in records.bodies() {
                let primary = RecordBody::new(body).flags() & (0x4 | 0x100 | 0x800) == 0;
                for (at, own) in [(REFERENCE, true), (MATE_REFERENCE, false)] {
                    let number = &mut body[at..at + 4];
                    let contig = i32::from_le_bytes(number.try_into().expect("four bytes"));
                    let Ok(contig) = usize::try_from(contig) else {
                        continue;
                    };
                    let place = places[contig].clone()?;
                    number.copy_from_slice(&place.to_le_bytes());
                    if own && primary && !std::mem::replace(&mut seen[contig], true) {
                        answers.landed.push(place);
                    }
                }
            }
            file.write_all(&records.bytes).map_err(error)
        })?;
        answers.path = Some(file.into_temp_path());
        Ok(answers)
    }
}

/// Where a packed record has the numbers of its contig and of its mate's.
const REFERENCE: usize = 0;
const MATE_REFERENCE: usize = 20;

/// The records of a piece as bwa-mem3 gives them, packed as BAM packs them, each after the number of
/// its read in the batch. `first` is the piece's first read.
struct Records {
    first: usize,
    bytes: Vec<u8>,
}

impl RecordSink for Records {
    fn emit(&mut self, origin: RecordOrigin, body: &[u8]) {
        let read = match origin {
            RecordOrigin::Pair(pair) => {
                2 * pair + usize::from(RecordBody::new(body).flags() & 0x80 != 0)
            }
            RecordOrigin::Single(read) => read,
        };
        let read = (self.first + read) as u64;
        self.bytes.extend_from_slice(&read.to_le_bytes());
        self.bytes
            .extend_from_slice(&(body.len() as u32).to_le_bytes());
        self.bytes.extend_from_slice(body);
    }
}

impl Records {
    /// Each record, past its length.
    fn bodies(&mut self) -> impl Iterator<Item = &mut [u8]> {
        let mut rest = self.bytes.as_mut_slice();
        std::iter::from_fn(move || {
            let (head, tail) = std::mem::take(&mut rest).split_at_mut_checked(12)?;
            let length = u32::from_le_bytes(head[8..].try_into().expect("four bytes"));
            let (body, tail) = tail.split_at_mut(length as usize);
            rest = tail;
            Some(body)
        })
    }
}

/// The next of `records` and the number of its read, or nothing past the last.
fn next_record(
    records: &mut impl BufRead,
    packed: &mut Vec<u8>,
) -> Result<Option<(usize, BamRecord)>, String> {
    let error = |error: std::io::Error| error.to_string();
    if records.fill_buf().map_err(error)?.is_empty() {
        return Ok(None);
    }
    let (mut read, mut length) = ([0; 8], [0; 4]);
    records.read_exact(&mut read).map_err(error)?;
    records.read_exact(&mut length).map_err(error)?;
    packed.clear();
    packed.extend_from_slice(&length);
    packed.resize(4 + u32::from_le_bytes(length) as usize, 0);
    records.read_exact(&mut packed[4..]).map_err(error)?;
    let (record, _) = BamRecord::decode(packed)
        .map_err(|error| format!("{error:?}"))?
        .ok_or("bwa-mem3 answered with a truncated record")?;
    Ok(Some((u64::from_le_bytes(read) as usize, record)))
}

/// An index, with where the header has each of its contigs or the refusal of a record that is on it.
type PlacedIndex = (ImageIndex, Vec<Result<i32, String>>);

/// An image and how a tool asks BWA to use it, with the contigs of the answers numbered as `header`
/// numbers them. The index is loaded once, when the first batch that holds a read is aligned.
pub struct Bwa {
    image: Vec<u8>,
    options: AlignerOptions,
    threads: usize,
    contigs: std::collections::HashMap<String, i32>,
    index: Option<PlacedIndex>,
}

impl Bwa {
    pub fn new(image: Vec<u8>, options: AlignerOptions, threads: usize, header: &SamHeader) -> Bwa {
        let mut contigs = std::collections::HashMap::new();
        for (sequence, index) in header.sequences.iter().zip(0..) {
            contigs.entry(sequence.name.clone()).or_insert(index);
        }
        Bwa {
            image,
            options,
            threads,
            contigs,
            index: None,
        }
    }

    fn index(&mut self) -> Result<&PlacedIndex, String> {
        if self.index.is_none() {
            // The image has said all it has to once it is loaded.
            let index = ImageIndex::from_image(&std::mem::take(&mut self.image))?;
            // `applyAlignment` looks the contig up by its name, whatever the header holds.
            let place = |name: String| {
                self.contigs.get(&name).copied().ok_or_else(|| {
                    format!("Reference index for '{name}' not found in sequence dictionary.")
                })
            };
            let places = index.contigs().into_iter().map(place).collect();
            self.index = Some((index, places));
        }
        Ok(self.index.as_ref().expect("just loaded"))
    }
}

/// What BWA said of each read of a batch, in the reads' order, read back as it is asked for.
#[derive(Default)]
pub struct Answers {
    /// Where the records are, if there was a read to have any. Open from the first one asked for: a
    /// tool may hold more batches than it may open files.
    path: Option<tempfile::TempPath>,
    records: Option<BufReader<std::fs::File>>,
    packed: Vec<u8>,
    landed: Vec<i32>,
    /// The read whose records come next.
    read: usize,
    /// The first record of a later read, taken to see where those of the one before end.
    next: Option<(usize, BamRecord)>,
}

impl Answers {
    /// The contigs the reads' primary lines landed on, by where the header has them, in the order
    /// they first come up.
    pub fn landed(&self) -> &[i32] {
        &self.landed
    }

    fn record(&mut self) -> Result<Option<(usize, BamRecord)>, String> {
        if self.next.is_some() {
            return Ok(self.next.take());
        }
        if self.records.is_none() {
            let Some(path) = &self.path else {
                return Ok(None);
            };
            let file = std::fs::File::open(path).map_err(|error| error.to_string())?;
            self.records = Some(BufReader::new(file));
        }
        let records = self.records.as_mut().expect("just opened");
        next_record(records, &mut self.packed)
    }

    /// The lines of the next read. BWA answers in the order it was asked.
    pub fn next_read(&mut self) -> Result<Vec<BamRecord>, String> {
        let mut lines = Vec::new();
        while let Some((read, line)) = self.record()? {
            if read < self.read {
                return Err(format!(
                    "BWA answered for read {read} in the place of {}",
                    self.read
                ));
            }
            if read > self.read {
                self.next = Some((read, line));
                break;
            }
            lines.push(line);
        }
        self.read += 1;
        Ok(lines)
    }

    /// `PSBwaAligner.apply` on the read the next lines are of: its primary line and nothing else,
    /// with no `AS` or `XS` on one that stayed unmapped.
    pub fn primary(&mut self, read: BamRecord) -> Result<BamRecord, String> {
        let primary = self
            .next_read()?
            .into_iter()
            .find(|line| line.flags & (0x100 | 0x800) == 0);
        Ok(match primary {
            Some(line) => apply_alignment(&read, line, false),
            None => read,
        })
    }

    /// `ReadAligner.apply` on the read the next lines are of: every one of them.
    pub fn every(&mut self, read: &BamRecord) -> Result<Vec<BamRecord>, String> {
        let lines = self.next_read()?.into_iter();
        Ok(lines
            .map(|line| apply_alignment(read, line, true))
            .collect())
    }
}

/// `ReadAligner.apply`'s look at a pair before BWA sees it: the refusal, if the two names differ.
pub fn pair_refusal(first: &BamRecord, second: &BamRecord) -> Option<String> {
    (first.read_name != second.read_name).then(|| {
        format!(
            "Read pair has varying template name: {} .vs {}",
            first.read_name, second.read_name
        )
    })
}

/// `ReadAligner.apply` handed an odd number of reads to pair.
pub const ODD_READS: &str =
    "We're supposed to be aligning paired reads, but there are an odd number of them.";

/// `PSBwaFilter.apply`: the reads no line of which is a good enough match to the host. `keeps` is
/// `HostAlignmentReadFilter.test` over a line's CIGAR and `NM`.
pub fn host_filter(
    mut reads: Vec<BamRecord>,
    image: &[u8],
    min_seed_length: i32,
    keeps: impl Fn(&BamRecord) -> bool,
    threads: usize,
) -> Result<Vec<BamRecord>, String> {
    let options = AlignerOptions {
        max_xa_hits: Some(0),
        min_seed_length: Some(min_seed_length),
        score_threshold: Some(0),
    };
    let mut batch = Batch::new(false);
    reads.iter().for_each(|read| batch.push(&read.read_bases));
    let mut kept = vec![true; reads.len()];
    let index = ImageIndex::from_image(image)?;
    index.align(batch, &mut options.mem_opts()?, threads, |records| {
        let (mut records, mut packed) = (records.bytes.as_slice(), Vec::new());
        while let Some((read, line)) = next_record(&mut records, &mut packed)? {
            kept[read] &= line.cigar.is_empty() || keeps(&line);
        }
        Ok(())
    })?;
    let mut kept = kept.into_iter();
    reads.retain(|_| kept.next().expect("one for each read"));
    Ok(reads)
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

/// `BwaMemAligner` after `setIntraCtgOptions` and `setZDropOption`, for `FindBreakpointEvidenceSpark`.
///
/// `setIntraCtgOptions` writes its fields into the C struct through a `ByteBuffer`, and libbwa fills
/// its scoring matrix only once, when the options are initialized. So a mismatch still costs what
/// the matrix says, 4, while `b` is 9 for what reads it directly, the MAPQ's identity and the
/// near-tie window. `bwa mem -B 9` refills the matrix and could not give this, which is why this is
/// the library and not the command.
///
/// This is the one aligner still on bwa-mem4: `bwa-mem3-rs` 0.6.3 has no setter for the Z-dropoff,
/// and no way to set `b` without refilling the matrix (`docs/bwa-mem3.md`).
pub struct ContigAligner {
    fm: bwa_index::FmIndex,
    bns: bwa_index::BntSeq,
    options: bwa_mem4_core::MemOpt,
    _directory: tempfile::TempDir,
}

impl ContigAligner {
    pub fn from_image(image: &[u8], z_dropoff: i32) -> Result<ContigAligner, String> {
        // Off, bwa-mem4's skip of a seed inside a longer one, which takes the longer one to have been
        // extended first. Past some 690 bases the seeds are scored again, and it may not have been.
        std::env::set_var("BWA4_NO_SKIP_CONTAINED", "1");
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let prefix = directory.path().join("reference");
        write_index(image, &prefix)?;
        let fm = bwa_index::FmIndex::load(&prefix).map_err(|error| error.to_string())?;
        let bns = bwa_index::BntSeq::load(&prefix).map_err(|error| error.to_string())?;
        let options = bwa_mem4_core::MemOpt {
            o_del: 16,
            o_ins: 16,
            b: 9,
            pen_clip5: 5,
            pen_clip3: 5,
            zdrop: z_dropoff,
            ..bwa_mem4_core::MemOpt::default()
        };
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
                let alternates =
                    bwa_mem4_mem::alt::mem_gen_alt(fm, bns, options, &regions, length, &codes);
                let mut lines: Vec<ContigAlignment> = Vec::new();
                for (region, xa) in regions.iter().zip(alternates) {
                    if region.score < options.t || region.secondary >= 0 {
                        continue;
                    }
                    let aln = bwa_mem4_mem::reg2aln(fm, bns, options, length, &codes, region);
                    let mut mapq = bwa_mem4_mem::mem_approx_mapq_se(options, region);
                    if let Some(first) = lines.first() {
                        if !region.is_alt && mapq > first.mapq {
                            mapq = first.mapq;
                        }
                    }
                    lines.push(ContigAlignment {
                        ref_id: aln.rid,
                        start: aln.pos,
                        reverse: aln.is_rev,
                        supplementary: !lines.is_empty(),
                        mapq,
                        cigar: bwa_mem4_mem::cigar_string(&aln.cigar),
                        mismatches: aln.nm,
                        score: aln.score,
                        suboptimal: aln.sub,
                        md: aln.md,
                        xa,
                    });
                }
                if lines.is_empty() {
                    lines.push(ContigAlignment {
                        ref_id: -1,
                        start: -1,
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
        let options = AlignerOptions::default();
        // The header has the contigs the other way round.
        let mut bwa = Bwa::new(image.clone(), options, 2, &named(&["two", "one"]));
        for paired in [false, true] {
            let mut batch = Batch::new(paired);
            reads.iter().for_each(|read| batch.push(&read.read_bases));
            assert_eq!(batch.count(), 6);
            let mut answers = batch.align(&mut bwa).unwrap();
            assert_eq!(answers.landed(), [0, 1]);
            let places: Vec<(i32, i32)> = (reads.iter())
                .map(|read| answers.primary(read.clone()).unwrap())
                .map(|read| match read.flags & 0x4 {
                    0 => (read.reference_index, read.alignment_start),
                    _ => (-1, 0),
                })
                .collect();
            let none = (-1, 0);
            assert_eq!(places, [none, (0, 501), none, none, (1, 101), none]);
        }
        let empty = Batch::new(false).align(&mut bwa).unwrap();
        assert!(empty.landed().is_empty());
        let mut batch = Batch::new(false);
        batch.push(&reads[1].read_bases);
        let refusal = batch.align(&mut Bwa::new(image, options, 1, &named(&["one"])));
        assert!(refusal.err().expect("a refusal").contains("'two'"));
    }

    /// Batches of more than one piece, whose reads are to find their own alignments on any number of
    /// threads.
    #[test]
    fn a_batch_of_many_pieces_is_numbered_throughout() {
        assert!(PIECE.is_multiple_of(bwa_mem3_rs::kernel_batch_size()));
        let (contigs, image) = reference(&["one"], 9_000);
        let index = ImageIndex::from_image(&image).unwrap();
        let mut opts = AlignerOptions::default().mem_opts().unwrap();
        let starts: Vec<usize> = (0..2 * PIECE + 100)
            .map(|read| read / 2 + read % 2 * 200)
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
        for paired in [false, true] {
            let mut align = |threads| {
                let answers = index.align_sequences(&mut opts, &reads, paired, threads);
                answers.unwrap()
            };
            let one = align(1);
            for (start, lines) in starts.iter().zip(&one) {
                let found: Vec<i32> = lines.iter().map(|line| line.alignment_start).collect();
                assert_eq!(found, [*start as i32 + 1]);
                assert_eq!(lines[0].flags & 0x2 != 0, paired);
            }
            assert!(one == align(3));
        }
        assert!(index
            .align_sequences(&mut opts, &reads[1..], true, 1)
            .is_err());
    }
}
