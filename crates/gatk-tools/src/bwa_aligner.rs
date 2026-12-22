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

use std::path::PathBuf;

use bwa_mem3_rs::{AlignScratch, BwaIndex, IdBases, MemOpts, MemPeStat, ReadBatch, RecordOrigin};
#[cfg(target_arch = "x86_64")]
use gatk_engine::pair_hmm::Kernel;
use htsjdk_bam::cigar::Cigar;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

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
    pub fn from_image(image: &[u8]) -> Result<ImageIndex, String> {
        // bwa-mem3-sys is compiled for SSE4.2 at least, a SIGILL and not an error without it, and AVX2
        // is the narrowest CPU this port asks about.
        #[cfg(target_arch = "x86_64")]
        if !Kernel::available().contains(&Kernel::Avx2) {
            return Err("BWA needs an x86-64 CPU with AVX2".to_string());
        }
        let directory = tempfile::tempdir().map_err(|error| error.to_string())?;
        let fasta = directory.path().join("reference.fa");
        std::fs::write(&fasta, fasta_from_image(image)?).map_err(|error| error.to_string())?;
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

/// `BwaMemAligner.alignSeqs`: what BWA says of each read, a list of records per read, with the
/// contigs numbered as `header` numbers them.
pub fn alignments(
    reads: &[BamRecord],
    paired: bool,
    image: &[u8],
    header: &SamHeader,
    options: &AlignerOptions,
    threads: usize,
) -> Result<Vec<Vec<BamRecord>>, String> {
    if reads.is_empty() {
        return Ok(Vec::new());
    }
    let index = ImageIndex::from_image(image)?;
    // `applyAlignment` looks the contig up by its name, whatever the header holds.
    let contigs = (0..index.index.n_contigs())
        .map(|i| {
            let name = index.index.contig_name(i);
            header
                .sequences
                .iter()
                .position(|sequence| sequence.name == name)
                .map(|at| at as i32)
                .ok_or_else(|| {
                    format!("Reference index for '{name}' not found in sequence dictionary.")
                })
        })
        .collect::<Vec<_>>();
    let to_header = |id: i32| -> Result<i32, String> {
        if id < 0 {
            return Ok(id);
        }
        contigs[id as usize].clone()
    };
    let bases: Vec<&[u8]> = reads
        .iter()
        .map(|read| read.read_bases.as_slice())
        .collect();
    let mut answers = align_sequences(
        &index.index,
        &mut options.mem_opts()?,
        &bases,
        paired,
        threads,
    )?;
    for record in answers.iter_mut().flatten() {
        record.reference_index = to_header(record.reference_index)?;
        record.mate_reference_index = to_header(record.mate_reference_index)?;
    }
    Ok(answers)
}

/// bwa-mem3 over `sequences` as one batch: every record of each sequence, in its order, with the
/// contigs numbered as the index numbers them. A pair is two consecutive sequences.
///
/// The batch is split over `threads` for seeding and for pairing, with one insert-size model
/// inferred over all of it in between, and global read numbers throughout, which is what makes
/// the answer the same for any thread count.
pub fn align_sequences(
    index: &BwaIndex,
    opts: &mut MemOpts,
    sequences: &[&[u8]],
    paired: bool,
    threads: usize,
) -> Result<Vec<Vec<BamRecord>>, String> {
    let error = |error: bwa_mem3_rs::Error| error.to_string();
    opts.set_pe(paired);
    let opts = &*opts;
    if paired && !sequences.len().is_multiple_of(2) {
        return Err("paired alignment of an odd number of sequences".to_string());
    }
    // A name only labels a record, and bwa-mem3 numbers reads itself: no name is needed.
    let pairs: Vec<bwa_mem3_rs::ReadPair> = if paired {
        sequences
            .chunks(2)
            .map(|pair| bwa_mem3_rs::ReadPair {
                name_r1: b"",
                seq_r1: pair[0],
                qual_r1: None,
                name_r2: b"",
                seq_r2: pair[1],
                qual_r2: None,
            })
            .collect()
    } else {
        Vec::new()
    };
    let singles: Vec<bwa_mem3_rs::SingleRead> = if paired {
        Vec::new()
    } else {
        sequences
            .iter()
            .map(|seq| bwa_mem3_rs::SingleRead {
                name: b"",
                seq,
                qual: None,
            })
            .collect()
    };
    let items = if paired { pairs.len() } else { singles.len() };
    let unit = bwa_mem3_rs::kernel_batch_size();
    let chunk = items.div_ceil(threads.max(1)).div_ceil(unit).max(1) * unit;
    let starts: Vec<usize> = (0..items).step_by(chunk).collect();
    let batch = |start: usize| {
        let end = (start + chunk).min(items);
        if paired {
            ReadBatch {
                pairs: &pairs[start..end],
                singles: &[],
            }
        } else {
            ReadBatch {
                pairs: &[],
                singles: &singles[start..end],
            }
        }
    };
    let seeded: Vec<(AlignScratch, bwa_mem3_rs::AlnRegs)> = std::thread::scope(|scope| {
        let workers: Vec<_> = starts
            .iter()
            .map(|&start| {
                let work = batch(start);
                scope.spawn(move || -> Result<_, String> {
                    let mut scratch = AlignScratch::new().map_err(error)?;
                    let regs = bwa_mem3_rs::seed_extend(index, opts, &mut scratch, &work)
                        .map_err(error)?;
                    Ok((scratch, regs))
                })
            })
            .collect();
        workers
            .into_iter()
            .map(|worker| worker.join().expect("a seeding thread panicked"))
            .collect::<Result<_, _>>()
    })?;
    let (scratches, regs): (Vec<_>, Vec<_>) = seeded.into_iter().unzip();
    let pestat = if paired {
        Some(MemPeStat::infer_cohort(index, opts, &regs).map_err(error)?)
    } else {
        None
    };
    let emitted: Vec<bwa_mem3_rs::RecordVec> = std::thread::scope(|scope| {
        let workers: Vec<_> = scratches
            .into_iter()
            .zip(regs)
            .zip(&starts)
            .map(|((mut scratch, regs), &start)| {
                let pestat = pestat.as_ref();
                scope.spawn(move || -> Result<_, String> {
                    let mut sink = bwa_mem3_rs::RecordVec::default();
                    let ids = IdBases {
                        first_single_id: start as u64,
                        first_pair_id: start as u64,
                    };
                    bwa_mem3_rs::pair_emit(index, opts, &mut scratch, regs, pestat, ids, &mut sink)
                        .map_err(error)?;
                    Ok(sink)
                })
            })
            .collect();
        workers
            .into_iter()
            .map(|worker| worker.join().expect("an emitting thread panicked"))
            .collect::<Result<_, _>>()
    })?;
    let mut answers: Vec<Vec<BamRecord>> = vec![Vec::new(); sequences.len()];
    for (sink, &start) in emitted.into_iter().zip(&starts) {
        for (origin, body) in sink.records {
            let mut packed = Vec::with_capacity(body.len() + 4);
            packed.extend_from_slice(&(body.len() as u32).to_le_bytes());
            packed.extend_from_slice(&body);
            let (record, _) = BamRecord::decode(&packed)
                .map_err(|error| format!("{error:?}"))?
                .ok_or("bwa-mem3 answered with a truncated record")?;
            let read = match origin {
                RecordOrigin::Pair(i) => (start + i) * 2 + usize::from(record.flags & 0x80 != 0),
                RecordOrigin::Single(i) => start + i,
            };
            answers
                .get_mut(read)
                .ok_or_else(|| format!("BWA answered for read {read} of {}", sequences.len()))?
                .push(record);
        }
    }
    Ok(answers)
}

/// `ReadAligner.apply`: every alignment of every read, in the reads' order.
pub fn align(
    reads: &[BamRecord],
    paired: bool,
    image: &[u8],
    header: &SamHeader,
    threads: usize,
) -> Result<Vec<BamRecord>, String> {
    if paired {
        if !reads.len().is_multiple_of(2) {
            return Err(
                "We're supposed to be aligning paired reads, but there are an odd number of them."
                    .to_string(),
            );
        }
        for pair in reads.chunks(2) {
            if pair[0].read_name != pair[1].read_name {
                return Err(format!(
                    "Read pair has varying template name: {} .vs {}",
                    pair[0].read_name, pair[1].read_name
                ));
            }
        }
    }
    let answers = alignments(
        reads,
        paired,
        image,
        header,
        &AlignerOptions::default(),
        threads,
    )?;
    let mut aligned = Vec::with_capacity(reads.len());
    for (read, lines) in reads.iter().zip(answers) {
        for alignment in lines {
            aligned.push(apply_alignment(read, alignment, true));
        }
    }
    Ok(aligned)
}

/// `PSBwaAligner.apply`: each read takes its primary line and nothing else, under the aligner's own
/// options, and with no `AS` or `XS` on one that stayed unmapped.
pub fn align_for_pathseq(
    reads: &[BamRecord],
    paired: bool,
    image: &[u8],
    header: &SamHeader,
    options: &AlignerOptions,
    threads: usize,
) -> Result<Vec<BamRecord>, String> {
    let answers = alignments(reads, paired, image, header, options, threads)?;
    let mut aligned = Vec::with_capacity(reads.len());
    for (read, lines) in reads.iter().zip(answers) {
        let primary = lines
            .into_iter()
            .find(|line| line.flags & (0x100 | 0x800) == 0);
        aligned.push(match primary {
            Some(line) => apply_alignment(read, line, false),
            None => read.clone(),
        });
    }
    Ok(aligned)
}

/// `PSBwaFilter.apply`: the reads no line of which is a good enough match to the host. `keeps` is
/// `HostAlignmentReadFilter.test` over a line's CIGAR and `NM`.
pub fn host_filter(
    reads: Vec<BamRecord>,
    image: &[u8],
    header: &SamHeader,
    min_seed_length: i32,
    keeps: impl Fn(&BamRecord) -> bool,
    threads: usize,
) -> Result<Vec<BamRecord>, String> {
    let options = AlignerOptions {
        max_xa_hits: Some(0),
        min_seed_length: Some(min_seed_length),
        score_threshold: Some(0),
    };
    let answers = alignments(&reads, false, image, header, &options, threads)?;
    Ok(reads
        .into_iter()
        .zip(answers)
        .filter(|(_, lines)| {
            lines
                .iter()
                .all(|line| line.cigar.is_empty() || keeps(line))
        })
        .map(|(read, _)| read)
        .collect())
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
