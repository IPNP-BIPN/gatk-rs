//! `libbwa`'s JNI functions, symbol for symbol, so that `BwaMemIndex` and `BwaMemAligner`
//! (gatk-bwamem-jni 1.0.4) load this library when `LIBBWA_PATH` names it. The buffers are those of
//! `BwaMemIndex.java`, `BwaMemAligner.java` and `jnibwa.c`: `mem_opt_t` as 168 bytes the Java setters
//! write into, NUL-terminated sequences in, and `fmt_BAMish`'s flattened alignments out.
//!
//! The aligner is bwa-mem3 through `bwa-mem3-rs`, as `gatk_tools::bwa_aligner` drives it. `mem_opt_t`
//! becomes that crate's setters; a field it has no setter for is refused with an exception when it
//! differs from `mem_opt_init`, never ignored. One case is not a setter at all:
//! `setIntraCtgOptions` changes `b` without refilling the scoring matrix, and that is
//! `gatk_tools::bwa_aligner::ContigAligner`, which reproduces it for single-end contigs.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use bwa_mem3_rs::MemOpts;
use gatk_tools::bwa_aligner::{ContigAligner, ContigAlignment, ImageIndex};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use jni::objects::{JByteBuffer, JClass, JString};
use jni::strings::JNIString;
use jni::sys::{jboolean, jint, jlong, jobject, jstring, JNI_FALSE, JNI_TRUE};
use jni::{jni_str, Env, EnvUnowned};

use crate::fermi_lite::{direct_bytes, free_buffer, new_direct_buffer};
use crate::{guard, jni_error};

/// `sizeof(mem_opt_t)`, which `BwaMemAligner.getExpectedOptsSize` checks.
pub const MEM_OPT_SIZE: usize = 168;

const MEM_F_PE: i32 = 0x2;
const MEM_F_NO_MULTI: i32 = 0x10;
const MEM_F_SOFTCLIP: i32 = 0x200;
const MEM_F_SMARTPE: i32 = 0x400;

/// `mem_opt_t`, field for field, at the offsets `BwaMemAligner`'s setters write.
#[derive(Debug, Clone, PartialEq)]
pub struct MemOptT {
    pub a: i32,
    pub b: i32,
    pub o_del: i32,
    pub e_del: i32,
    pub o_ins: i32,
    pub e_ins: i32,
    pub pen_unpaired: i32,
    pub pen_clip5: i32,
    pub pen_clip3: i32,
    pub w: i32,
    pub zdrop: i32,
    pub max_mem_intv: u64,
    pub t: i32,
    pub flag: i32,
    pub min_seed_len: i32,
    pub min_chain_weight: i32,
    pub max_chain_extend: i32,
    pub split_factor: f32,
    pub split_width: i32,
    pub max_occ: i32,
    pub max_chain_gap: i32,
    pub n_threads: i32,
    pub chunk_size: i32,
    pub mask_level: f32,
    pub drop_ratio: f32,
    pub xa_drop_ratio: f32,
    pub mask_level_redun: f32,
    pub mapq_coef_len: f32,
    pub mapq_coef_fac: i32,
    pub max_ins: i32,
    pub max_matesw: i32,
    pub max_xa_hits: i32,
    pub max_xa_hits_alt: i32,
    pub mat: [i8; 25],
}

/// `bwa_fill_scmat`: `a` on the diagonal, `-b` off it, -1 against N.
pub fn fill_scmat(a: i32, b: i32) -> [i8; 25] {
    let mut mat = [0i8; 25];
    for i in 0..4 {
        for j in 0..4 {
            mat[i * 5 + j] = if i == j { a as i8 } else { -b as i8 };
        }
        mat[i * 5 + 4] = -1;
    }
    for j in 0..5 {
        mat[20 + j] = -1;
    }
    mat
}

impl Default for MemOptT {
    /// `mem_opt_init`.
    fn default() -> Self {
        MemOptT {
            a: 1,
            b: 4,
            o_del: 6,
            e_del: 1,
            o_ins: 6,
            e_ins: 1,
            pen_unpaired: 17,
            pen_clip5: 5,
            pen_clip3: 5,
            w: 100,
            zdrop: 100,
            max_mem_intv: 20,
            t: 30,
            flag: 0,
            min_seed_len: 19,
            min_chain_weight: 0,
            max_chain_extend: 1 << 30,
            split_factor: 1.5,
            split_width: 10,
            max_occ: 500,
            max_chain_gap: 10000,
            n_threads: 1,
            chunk_size: 10_000_000,
            mask_level: 0.5,
            drop_ratio: 0.5,
            xa_drop_ratio: 0.8,
            mask_level_redun: 0.95,
            mapq_coef_len: 50.0,
            // `(int)log(50)`.
            mapq_coef_fac: 3,
            max_ins: 10000,
            max_matesw: 50,
            max_xa_hits: 5,
            max_xa_hits_alt: 200,
            mat: fill_scmat(1, 4),
        }
    }
}

impl MemOptT {
    pub fn to_bytes(&self) -> [u8; MEM_OPT_SIZE] {
        let mut out = [0u8; MEM_OPT_SIZE];
        let mut int = |at: usize, v: i32| out[at..at + 4].copy_from_slice(&v.to_ne_bytes());
        for (at, v) in [
            (0, self.a),
            (4, self.b),
            (8, self.o_del),
            (12, self.e_del),
            (16, self.o_ins),
            (20, self.e_ins),
            (24, self.pen_unpaired),
            (28, self.pen_clip5),
            (32, self.pen_clip3),
            (36, self.w),
            (40, self.zdrop),
            (56, self.t),
            (60, self.flag),
            (64, self.min_seed_len),
            (68, self.min_chain_weight),
            (72, self.max_chain_extend),
            (80, self.split_width),
            (84, self.max_occ),
            (88, self.max_chain_gap),
            (92, self.n_threads),
            (96, self.chunk_size),
            (120, self.mapq_coef_fac),
            (124, self.max_ins),
            (128, self.max_matesw),
            (132, self.max_xa_hits),
            (136, self.max_xa_hits_alt),
        ] {
            int(at, v);
        }
        for (at, v) in [
            (76, self.split_factor),
            (100, self.mask_level),
            (104, self.drop_ratio),
            (108, self.xa_drop_ratio),
            (112, self.mask_level_redun),
            (116, self.mapq_coef_len),
        ] {
            out[at..at + 4].copy_from_slice(&v.to_ne_bytes());
        }
        out[48..56].copy_from_slice(&self.max_mem_intv.to_ne_bytes());
        for (i, v) in self.mat.iter().enumerate() {
            out[140 + i] = *v as u8;
        }
        out
    }

    pub fn from_bytes(bytes: &[u8]) -> Result<MemOptT, String> {
        if bytes.len() != MEM_OPT_SIZE {
            return Err(format!(
                "mem_opt_t is {MEM_OPT_SIZE} bytes, got {}",
                bytes.len()
            ));
        }
        let int = |at: usize| i32::from_ne_bytes(bytes[at..at + 4].try_into().expect("four"));
        let float = |at: usize| f32::from_ne_bytes(bytes[at..at + 4].try_into().expect("four"));
        let mut mat = [0i8; 25];
        for (i, v) in mat.iter_mut().enumerate() {
            *v = bytes[140 + i] as i8;
        }
        Ok(MemOptT {
            a: int(0),
            b: int(4),
            o_del: int(8),
            e_del: int(12),
            o_ins: int(16),
            e_ins: int(20),
            pen_unpaired: int(24),
            pen_clip5: int(28),
            pen_clip3: int(32),
            w: int(36),
            zdrop: int(40),
            max_mem_intv: u64::from_ne_bytes(bytes[48..56].try_into().expect("eight")),
            t: int(56),
            flag: int(60),
            min_seed_len: int(64),
            min_chain_weight: int(68),
            max_chain_extend: int(72),
            split_factor: float(76),
            split_width: int(80),
            max_occ: int(84),
            max_chain_gap: int(88),
            n_threads: int(92),
            chunk_size: int(96),
            mask_level: float(100),
            drop_ratio: float(104),
            xa_drop_ratio: float(108),
            mask_level_redun: float(112),
            mapq_coef_len: float(116),
            mapq_coef_fac: int(120),
            max_ins: int(124),
            max_matesw: int(128),
            max_xa_hits: int(132),
            max_xa_hits_alt: int(136),
            mat,
        })
    }

    /// bwa-mem3's options set to this `mem_opt_t`, or why they cannot be.
    ///
    /// Each field goes through its setter, as the JNI writes it, so a changed `a` rescales nothing
    /// (`bwa mem -A` would). `n_threads` and `chunk_size` are not passed: the batch is always the
    /// whole call, as `mem_process_seqs` makes it, and the answer does not depend on the thread count.
    pub fn mem_opts(&self) -> Result<MemOpts, String> {
        let d = MemOptT::default();
        let refuse = |name: &str| {
            Err(format!(
                "BWA option {name} cannot be expressed to the Rust aligner"
            ))
        };
        if self.mat != fill_scmat(self.a, self.b) {
            return refuse("scoring matrix (not the one a and b fill)");
        }
        // The fields bwa-mem3-rs 0.6.3 has no setter for.
        for (differs, name) in [
            (self.zdrop != d.zdrop, "zdrop"),
            (self.max_mem_intv != d.max_mem_intv, "max_mem_intv"),
            (
                self.min_chain_weight != d.min_chain_weight,
                "min_chain_weight",
            ),
            (self.split_factor != d.split_factor, "split_factor"),
            (self.split_width != d.split_width, "split_width"),
            (self.max_chain_gap != d.max_chain_gap, "max_chain_gap"),
            (self.mask_level != d.mask_level, "mask_level"),
            (self.drop_ratio != d.drop_ratio, "drop_ratio"),
            (
                self.mask_level_redun != d.mask_level_redun,
                "mask_level_redun",
            ),
            (self.mapq_coef_len != d.mapq_coef_len, "mapQ_coef_len"),
            (self.mapq_coef_fac != d.mapq_coef_fac, "mapQ_coef_fac"),
            (self.max_ins != d.max_ins, "max_ins"),
            (self.max_matesw != d.max_matesw, "max_matesw"),
            // `-N`; bwa-mem3's `set_max_extend_chains` is its own lever, not this one.
            (
                self.max_chain_extend != d.max_chain_extend,
                "max_chain_extend",
            ),
        ] {
            if differs {
                return refuse(name);
            }
        }
        let known = MEM_F_PE | MEM_F_SMARTPE | MEM_F_NO_MULTI | MEM_F_SOFTCLIP;
        if self.flag & !known != 0 {
            return refuse(&format!("flag {:#x}", self.flag & !known));
        }
        let mut o = MemOpts::new().map_err(|e| e.to_string())?;
        // Only what differs from `mem_opt_init` is set, so every default stays bwa-mem3's own.
        if self.a != d.a {
            o.set_match_score(self.a);
        }
        if self.b != d.b {
            o.set_mismatch_penalty(self.b);
        }
        if (self.o_del, self.o_ins) != (d.o_del, d.o_ins) {
            o.set_gap_open(self.o_del, self.o_ins);
        }
        if (self.e_del, self.e_ins) != (d.e_del, d.e_ins) {
            o.set_gap_extend(self.e_del, self.e_ins);
        }
        if (self.pen_clip5, self.pen_clip3) != (d.pen_clip5, d.pen_clip3) {
            o.set_clip_penalty(self.pen_clip5, self.pen_clip3);
        }
        if self.pen_unpaired != d.pen_unpaired {
            o.set_unpaired_penalty(self.pen_unpaired);
        }
        if self.t != d.t {
            o.set_minimum_score(self.t);
        }
        if self.w != d.w {
            o.set_band_width(self.w);
        }
        if self.min_seed_len != d.min_seed_len {
            o.set_min_seed_len(self.min_seed_len);
        }
        if self.max_occ != d.max_occ {
            o.set_max_occurrences(self.max_occ);
        }
        if (self.max_xa_hits, self.max_xa_hits_alt) != (d.max_xa_hits, d.max_xa_hits_alt) {
            o.set_xa_max_hits(self.max_xa_hits, self.max_xa_hits_alt);
        }
        if self.xa_drop_ratio != d.xa_drop_ratio {
            o.set_xa_drop_ratio(self.xa_drop_ratio);
        }
        o.set_mark_split_secondary(self.flag & MEM_F_NO_MULTI != 0)
            .set_soft_clip_supplementary(self.flag & MEM_F_SOFTCLIP != 0);
        Ok(o)
    }

    /// Whether this is `mem_opt_init` after `setIntraCtgOptions` and any `setZDropOption`, the one
    /// stale-matrix state [`ContigAligner`] reproduces.
    fn is_intra_contig(&self) -> bool {
        let expected = MemOptT {
            o_del: 16,
            o_ins: 16,
            b: 9,
            zdrop: self.zdrop,
            ..MemOptT::default()
        };
        *self == expected
    }
}

/// An opened image: the reference it holds, indexed for bwa-mem3 ([`ImageIndex`]).
pub struct Index {
    image: PathBuf,
    names: Vec<String>,
    index: ImageIndex,
    contig_aligners: Mutex<HashMap<i32, Arc<ContigAligner>>>,
}

impl Index {
    pub fn open(image: &Path) -> Result<Index, String> {
        let bytes = std::fs::read(image).map_err(|e| format!("{}: {e}", image.display()))?;
        let index = ImageIndex::from_image(&bytes)?;
        let names = (0..index.index.n_contigs())
            .map(|i| index.index.contig_name(i).to_string())
            .collect();
        Ok(Index {
            image: image.to_path_buf(),
            names,
            index,
            contig_aligners: Mutex::new(HashMap::new()),
        })
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// `jnibwa_createAlignments`: the flattened alignments of every sequence, in order.
    pub fn alignments(&self, options: &MemOptT, sequences: &[Vec<u8>]) -> Result<Vec<u8>, String> {
        let mut out: Vec<u8> = Vec::new();
        if options.mat != fill_scmat(options.a, options.b) && options.is_intra_contig() {
            let aligner = self.contig_aligner(options.zdrop)?;
            for lines in aligner.align(sequences) {
                put(&mut out, lines.len() as i32);
                for line in &lines {
                    contig_line(&mut out, line)?;
                }
            }
            return Ok(out);
        }
        let mut opts = options.mem_opts()?;
        let paired = options.flag & (MEM_F_PE | MEM_F_SMARTPE) != 0;
        let sequences: Vec<&[u8]> = sequences.iter().map(Vec::as_slice).collect();
        let reads = gatk_tools::bwa_aligner::align_sequences(
            &self.index.index,
            &mut opts,
            &sequences,
            paired,
            1,
        )?;
        for read in &reads {
            put(&mut out, read.len() as i32);
            for (which, record) in read.iter().enumerate() {
                record_line(&mut out, record, which)?;
            }
        }
        Ok(out)
    }

    fn contig_aligner(&self, zdrop: i32) -> Result<Arc<ContigAligner>, String> {
        let mut cache = self
            .contig_aligners
            .lock()
            .map_err(|_| "poisoned lock".to_string())?;
        if let Some(aligner) = cache.get(&zdrop) {
            return Ok(aligner.clone());
        }
        let image = std::fs::read(&self.image).map_err(|e| e.to_string())?;
        let aligner = Arc::new(ContigAligner::from_image(&image, zdrop)?);
        cache.insert(zdrop, aligner.clone());
        Ok(aligner)
    }
}

/// One record as `fmt_BAMish` writes the `mem_aln_t` behind it, its contigs numbered as the image
/// numbers them. `which` is the record's place among its read's: past the first, `mem_aln2sam`
/// turned soft clips into hard ones for the output only, and the JNI hands over the soft ones.
fn record_line(out: &mut Vec<u8>, record: &BamRecord, which: usize) -> Result<(), String> {
    let flag = i32::from(record.flags);
    put(
        out,
        (flag << 16) | (i32::from(record.mapping_quality) & 0xff),
    );
    let tag = |name: &[u8; 2]| record.tags.get(Tag::new(name));
    let int_tag = |name: &[u8; 2], missing: i32| match tag(name) {
        Some(TagValue::Int(value)) => Ok(*value as i32),
        None => Ok(missing),
        Some(other) => Err(format!("bad tag {other:?}")),
    };
    let text_tag = |name: &[u8; 2]| match tag(name) {
        Some(TagValue::Str(value)) => value.clone(),
        _ => String::new(),
    };
    let rid = record.reference_index;
    if flag & 0x4 == 0 {
        if rid < 0 {
            return Err("a mapped line without a contig".into());
        }
        put(out, rid);
        put(out, record.alignment_start - 1);
        put(out, int_tag(b"NM", 0)?);
        put(out, int_tag(b"AS", 0)?);
        put(out, int_tag(b"XS", -1)?);
        let ops = cigar_ops(&record.cigar.to_text(), which > 0)?;
        put(out, ops.len() as i32);
        for op in ops {
            put(out, op);
        }
        put_text(out, &text_tag(b"MD"));
        put_text(out, &text_tag(b"XA"));
    }
    if flag & 0x9 == 1 {
        let mate = record.mate_reference_index;
        put(out, mate);
        put(out, record.mate_alignment_start - 1);
        put(
            out,
            if flag & 0x4 != 0 || rid != mate {
                0
            } else {
                record.inferred_insert_size
            },
        );
    }
    Ok(())
}

fn put(out: &mut Vec<u8>, value: i32) {
    out.extend_from_slice(&value.to_ne_bytes());
}

/// `kput32(n)` then the text padded with NULs to a multiple of four, as `kputsn((n+3)&~3)` leaves it.
fn put_text(out: &mut Vec<u8>, text: &str) {
    put(out, text.len() as i32);
    out.extend_from_slice(text.as_bytes());
    out.resize(out.len() + (4 - text.len() % 4) % 4, 0);
}

/// BAM's `len<<4|op` for each element, hard clips back to soft for a line past the first.
fn cigar_ops(cigar: &str, soften: bool) -> Result<Vec<i32>, String> {
    if cigar == "*" {
        return Ok(Vec::new());
    }
    let mut ops = Vec::new();
    let mut length: i32 = 0;
    for c in cigar.bytes() {
        if c.is_ascii_digit() {
            length = length * 10 + i32::from(c - b'0');
            continue;
        }
        let op = match c {
            b'M' => 0,
            b'I' => 1,
            b'D' => 2,
            b'N' => 3,
            b'S' => 4,
            b'H' if soften => 4,
            b'H' => 5,
            other => return Err(format!("CIGAR op {} from BWA", other as char)),
        };
        ops.push(length << 4 | op);
        length = 0;
    }
    Ok(ops)
}

fn contig_line(out: &mut Vec<u8>, line: &ContigAlignment) -> Result<(), String> {
    let mut flag = 0;
    if line.ref_id < 0 {
        flag |= 0x4;
    }
    if line.reverse {
        flag |= 0x10;
    }
    if line.supplementary {
        flag |= 0x800;
    }
    put(out, (flag << 16) | (line.mapq as i32 & 0xff));
    if line.ref_id >= 0 {
        put(out, line.ref_id);
        put(out, line.start as i32);
        put(out, line.mismatches);
        put(out, line.score);
        put(out, line.suboptimal);
        let ops = cigar_ops(&line.cigar, true)?;
        put(out, ops.len() as i32);
        for op in ops {
            put(out, op);
        }
        put_text(out, &line.md);
        put_text(out, line.xa.as_deref().unwrap_or(""));
    }
    Ok(())
}

/// bwa-mem3 builds no index: `bwa-mem4-index` writes the `bwa-mem2 index` files bwa-mem3 loads.
fn run_index(fasta: &Path, prefix: &str) -> Result<(), String> {
    bwa_index::build_index_with_prefix(fasta, Path::new(prefix)).map_err(|e| e.to_string())
}

/// The sequences `alignSeqs` wrote: a count, then each NUL-terminated.
pub fn sequences(buffer: &[u8]) -> Result<Vec<Vec<u8>>, String> {
    let count = buffer
        .get(0..4)
        .map(|b| u32::from_ne_bytes(b.try_into().expect("four")))
        .ok_or("the sequence buffer has no count")?;
    let mut at = 4;
    let mut out = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let end = buffer[at..]
            .iter()
            .position(|&b| b == 0)
            .ok_or("a sequence runs off the buffer")?;
        out.push(buffer[at..at + end].to_vec());
        at += end + 1;
    }
    Ok(out)
}

/// Prefixes `createReferenceIndex` indexed, and the FASTA each came from: `createIndexImageFile`
/// builds the image from the FASTA, which is what `BwaMemIndex.createIndexImageFromFastaFile`
/// always has in hand between the two calls.
fn indexed_prefixes() -> &'static Mutex<HashMap<String, PathBuf>> {
    static PREFIXES: OnceLock<Mutex<HashMap<String, PathBuf>>> = OnceLock::new();
    PREFIXES.get_or_init(|| Mutex::new(HashMap::new()))
}

fn string(env: &mut Env<'_>, s: &JString<'_>) -> Result<String, String> {
    s.try_to_string(env).map_err(jni_error)
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_createReferenceIndex<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    reference: JString<'local>,
    prefix: JString<'local>,
    algorithm: JString<'local>,
) -> jboolean {
    guard(&mut env, JNI_FALSE, |env| {
        let reference = string(env, &reference)?;
        let prefix = string(env, &prefix)?;
        let algorithm = string(env, &algorithm)?;
        if !["auto", "is", "rb2"].contains(&algorithm.as_str()) {
            env.throw_new(
                jni_str!("java/lang/IllegalArgumentException"),
                JNIString::from(format!("wrong algorithm name '{algorithm}'")),
            )
            .map_err(jni_error)?;
            return Ok(JNI_FALSE);
        }
        // The algorithm changes how the suffix array is built, never what it is.
        run_index(Path::new(&reference), &prefix)?;
        indexed_prefixes()
            .lock()
            .map_err(|_| "poisoned lock")?
            .insert(prefix, PathBuf::from(reference));
        Ok(JNI_TRUE)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_createIndexImageFile<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    prefix: JString<'local>,
    image: JString<'local>,
) -> jboolean {
    guard(&mut env, JNI_FALSE, |env| {
        let prefix = string(env, &prefix)?;
        let image = string(env, &image)?;
        let known = indexed_prefixes()
            .lock()
            .map_err(|_| "poisoned lock")?
            .get(&prefix)
            .cloned();
        // An index made elsewhere: its prefix is the FASTA's own name when `bwa index` defaulted it.
        let fasta = known.unwrap_or_else(|| PathBuf::from(&prefix));
        let bytes = std::fs::read(&fasta).map_err(|_| {
            format!("the Rust BWA builds an image from the FASTA, and none was found for index prefix {prefix}")
        })?;
        let built =
            gatk_tools::bwa_index_image::build_image(&bytes).map_err(|e| format!("{e:?}"))?;
        std::fs::write(&image, built).map_err(|e| format!("{image}: {e}"))?;
        Ok(JNI_TRUE)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_openIndex<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    image: JString<'local>,
) -> jlong {
    guard(&mut env, 0, |env| {
        let image = string(env, &image)?;
        Ok(Box::into_raw(Box::new(Index::open(Path::new(&image))?)) as jlong)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_destroyIndex<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    address: jlong,
) -> jint {
    guard(&mut env, 0, |_| {
        if address != 0 {
            // SAFETY: `openIndex` returned it and `BwaMemIndex.close` destroys it once.
            drop(unsafe { Box::from_raw(address as *mut Index) });
        }
        Ok(0)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_createDefaultOptions<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
) -> jobject {
    guard(&mut env, std::ptr::null_mut(), |env| {
        new_direct_buffer(env, &MemOptT::default().to_bytes())
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_getRefContigNames<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    address: jlong,
) -> jobject {
    guard(&mut env, std::ptr::null_mut(), |env| {
        if address == 0 {
            return Ok(std::ptr::null_mut());
        }
        // SAFETY: a live index from `openIndex`; `BwaMemIndex` holds a reference while asking.
        let index = unsafe { &*(address as *const Index) };
        let mut out = Vec::new();
        put(&mut out, index.names().len() as i32);
        for name in index.names() {
            put(&mut out, name.len() as i32);
            out.extend_from_slice(name.as_bytes());
        }
        new_direct_buffer(env, &out)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_createAlignments<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    sequences_buffer: JByteBuffer<'local>,
    address: jlong,
    options_buffer: JByteBuffer<'local>,
) -> jobject {
    guard(&mut env, std::ptr::null_mut(), |env| {
        if address == 0 {
            return Err("no index".into());
        }
        // SAFETY: as in `getRefContigNames`; `alignSeqs` holds `refIndex` for the call.
        let index = unsafe { &*(address as *const Index) };
        let options = MemOptT::from_bytes(direct_bytes(env, &options_buffer)?)?;
        let seqs = sequences(direct_bytes(env, &sequences_buffer)?)?;
        let out = index.alignments(&options, &seqs)?;
        new_direct_buffer(env, &out)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_destroyByteBuffer<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
    buffer: JByteBuffer<'local>,
) {
    guard(&mut env, (), |env| {
        let address = env.get_direct_buffer_address(&buffer).map_err(jni_error)?;
        // SAFETY: every buffer handed to Java here came from `new_direct_buffer`.
        unsafe { free_buffer(address) };
        Ok(())
    })
}

#[no_mangle]
pub extern "system" fn Java_org_broadinstitute_hellbender_utils_bwa_BwaMemIndex_getVersion<
    'local,
>(
    mut env: EnvUnowned<'local>,
    _class: JClass<'local>,
) -> jstring {
    guard(&mut env, std::ptr::null_mut(), |env| {
        Ok(env
            .new_string("bwa-mem3 0.6.3 (gatk-native)")
            .map_err(jni_error)?
            .into_raw())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_default_options_survive_their_bytes_and_need_no_flag() {
        let d = MemOptT::default();
        assert_eq!(MemOptT::from_bytes(&d.to_bytes()).unwrap(), d);
        assert_eq!(
            d.mem_opts().unwrap().scoring_matrix(),
            MemOpts::new().unwrap().scoring_matrix()
        );
    }

    #[test]
    fn intra_contig_options_are_recognised_and_refused_as_flags() {
        let o = MemOptT {
            o_del: 16,
            o_ins: 16,
            b: 9,
            zdrop: 40,
            ..MemOptT::default()
        };
        assert!(o.is_intra_contig());
        assert!(o.mem_opts().is_err());
    }

    #[test]
    fn a_changed_match_score_rescales_nothing() {
        let o = MemOptT {
            a: 2,
            mat: fill_scmat(2, 4),
            ..MemOptT::default()
        };
        let opts = o.mem_opts().unwrap();
        assert_eq!(
            (
                opts.match_score(),
                opts.mismatch_penalty(),
                opts.minimum_score()
            ),
            (2, 4, 30)
        );
        assert_eq!(opts.scoring_matrix(), fill_scmat(2, 4));
    }

    #[test]
    fn an_option_without_a_setter_is_refused() {
        let o = MemOptT {
            drop_ratio: 0.2,
            ..MemOptT::default()
        };
        assert!(o.mem_opts().err().is_some_and(|e| e.contains("drop_ratio")));
    }

    /// `createAlignments` end to end: an image, a pair drawn from its reference, and the pair found
    /// where it was drawn, as `fmt_BAMish` writes it.
    #[test]
    fn a_pair_from_the_reference_aligns_where_it_came_from() {
        let mut state: u64 = 42;
        let reference: Vec<u8> = (0..20_000)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect();
        let mut fasta = b">chrT\n".to_vec();
        fasta.extend_from_slice(&reference);
        fasta.push(b'\n');
        let directory = tempfile::tempdir().unwrap();
        let image = directory.path().join("ref.img");
        std::fs::write(
            &image,
            gatk_tools::bwa_index_image::build_image(&fasta).unwrap(),
        )
        .unwrap();
        let index = Index::open(&image).unwrap();
        assert_eq!(index.names(), ["chrT"]);
        let first = reference[1000..1100].to_vec();
        let second: Vec<u8> = reference[1300..1400]
            .iter()
            .rev()
            .map(|&base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let options = MemOptT {
            flag: MEM_F_PE,
            ..MemOptT::default()
        };
        let out = index.alignments(&options, &[first, second]).unwrap();
        let ints: Vec<i32> = out
            .chunks(4)
            .map(|b| i32::from_ne_bytes(b.try_into().unwrap()))
            .collect();
        // One line for the first read: its flag and MAPQ, contig, start, NM and AS.
        assert_eq!(ints[0], 1);
        let flag = ints[1] >> 16;
        // Not 0x2: one pair is too few for an insert-size model, in bwa 0.7 as here.
        assert_eq!(
            flag & (0x1 | 0x10 | 0x20 | 0x40),
            0x1 | 0x20 | 0x40,
            "flag {flag:#x}"
        );
        assert_eq!(&ints[2..6], &[0, 1000, 0, 100]);
    }

    #[test]
    fn supplementary_hard_clips_go_back_to_soft() {
        assert_eq!(cigar_ops("5H10M", true).unwrap(), vec![5 << 4 | 4, 10 << 4]);
        assert_eq!(
            cigar_ops("5H10M", false).unwrap(),
            vec![5 << 4 | 5, 10 << 4]
        );
    }

    #[test]
    fn text_is_padded_to_four() {
        let mut out = Vec::new();
        put_text(&mut out, "10A5");
        put_text(&mut out, "7");
        assert_eq!(out.len(), 4 + 4 + 4 + 4);
    }

    #[test]
    fn sequences_are_read_as_alignseqs_writes_them() {
        let mut buf = 2u32.to_ne_bytes().to_vec();
        buf.extend_from_slice(b"ACGT\0\0");
        assert_eq!(sequences(&buf).unwrap(), vec![b"ACGT".to_vec(), Vec::new()]);
    }
}
