//! `libbwa`'s JNI functions, symbol for symbol, so that `BwaMemIndex` and `BwaMemAligner`
//! (gatk-bwamem-jni 1.0.4) load this library when `LIBBWA_PATH` names it. The buffers are those of
//! `BwaMemIndex.java`, `BwaMemAligner.java` and `jnibwa.c`: `mem_opt_t` as 168 bytes the Java setters
//! write into, NUL-terminated sequences in, and `fmt_BAMish`'s flattened alignments out.
//!
//! The aligner is `bwa-mem4`, the reimplementation `gatk-tools` already holds to the JNI
//! (`bwa_aligner.rs`: 6000 paired and 6205 single-end records, every field equal). It runs as its own
//! `mem` command does, so `mem_opt_t` becomes that command's flags; an option the command cannot
//! express is refused with an exception, never ignored. One case is not a command at all:
//! `setIntraCtgOptions` changes `b` without refilling the scoring matrix, and that is
//! `gatk_tools::bwa_aligner::ContigAligner`, which reproduces it for single-end contigs.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use clap::Parser;
use gatk_tools::bwa_aligner::{fasta_from_image, ContigAligner, ContigAlignment};
use jni::objects::{JByteBuffer, JClass, JString};
use jni::strings::JNIString;
use jni::sys::{jboolean, jint, jlong, jobject, jstring, JNI_FALSE, JNI_TRUE};
use jni::{jni_str, Env, EnvUnowned};

use crate::fermi_lite::{direct_bytes, free_buffer, new_direct_buffer};
use crate::{guard, jni_error};

#[derive(Parser)]
struct IndexCommand {
    #[command(flatten)]
    args: bwa_mem4::cmd_index::IndexArgs,
}

#[derive(Parser)]
struct MemCommand {
    #[command(flatten)]
    args: bwa_mem4::cmd_mem::MemArgs,
}

/// `sizeof(mem_opt_t)`, which `BwaMemAligner.getExpectedOptsSize` checks.
pub const MEM_OPT_SIZE: usize = 168;

const MEM_F_PE: i32 = 0x2;
const MEM_F_NOPAIRING: i32 = 0x4;
const MEM_F_ALL: i32 = 0x8;
const MEM_F_NO_MULTI: i32 = 0x10;
const MEM_F_NO_RESCUE: i32 = 0x20;
const MEM_F_SOFTCLIP: i32 = 0x200;
const MEM_F_SMARTPE: i32 = 0x400;
const MEM_F_PRIMARY5: i32 = 0x800;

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

    /// The `bwa mem` flags that make the command's `mem_opt_t` this one, or why none can.
    ///
    /// Only what differs from `mem_opt_init` is passed, except that a changed `a` passes every
    /// score: the command rescales the scores it was not given (`update_a`), the JNI does not.
    /// `n_threads` and `chunk_size` are not passed: the batch is always the whole call, as
    /// `mem_process_seqs` makes it, and the answer does not depend on the thread count.
    pub fn mem_flags(&self) -> Result<Vec<String>, String> {
        let d = MemOptT::default();
        let refuse = |name: &str| {
            Err(format!(
                "BWA option {name} cannot be expressed to the Rust aligner"
            ))
        };
        if self.mat != fill_scmat(self.a, self.b) {
            return refuse("scoring matrix (not the one a and b fill)");
        }
        if self.xa_drop_ratio != d.xa_drop_ratio {
            return refuse("XA_drop_ratio");
        }
        if self.mask_level_redun != d.mask_level_redun {
            return refuse("mask_level_redun");
        }
        if self.max_ins != d.max_ins {
            return refuse("max_ins");
        }
        if self.mapq_coef_len != d.mapq_coef_len || self.mapq_coef_fac != d.mapq_coef_fac {
            // `-Q` sets both, the second as `(int)log` of the first.
            let fac = (self.mapq_coef_len as f64).ln() as i32;
            if self.mapq_coef_len.fract() != 0.0 || fac != self.mapq_coef_fac {
                return refuse("mapQ_coef_len/mapQ_coef_fac");
            }
        }
        let known = MEM_F_PE
            | MEM_F_NOPAIRING
            | MEM_F_ALL
            | MEM_F_NO_MULTI
            | MEM_F_NO_RESCUE
            | MEM_F_SOFTCLIP
            | MEM_F_SMARTPE
            | MEM_F_PRIMARY5;
        if self.flag & !known != 0 {
            return refuse(&format!("flag {:#x}", self.flag & !known));
        }
        let mut out: Vec<String> = Vec::new();
        let mut pass = |differs: bool, flag: &str, value: String| {
            if differs {
                out.push(flag.to_string());
                out.push(value);
            }
        };
        let all = self.a != d.a;
        pass(all, "-A", self.a.to_string());
        pass(all || self.b != d.b, "-B", self.b.to_string());
        pass(
            all || self.o_del != d.o_del || self.o_ins != d.o_ins,
            "-O",
            format!("{},{}", self.o_del, self.o_ins),
        );
        pass(
            all || self.e_del != d.e_del || self.e_ins != d.e_ins,
            "-E",
            format!("{},{}", self.e_del, self.e_ins),
        );
        pass(
            all || self.pen_clip5 != d.pen_clip5 || self.pen_clip3 != d.pen_clip3,
            "-L",
            format!("{},{}", self.pen_clip5, self.pen_clip3),
        );
        pass(
            all || self.pen_unpaired != d.pen_unpaired,
            "-U",
            self.pen_unpaired.to_string(),
        );
        pass(all || self.t != d.t, "-T", self.t.to_string());
        pass(all || self.zdrop != d.zdrop, "-d", self.zdrop.to_string());
        pass(self.w != d.w, "-w", self.w.to_string());
        pass(
            self.max_mem_intv != d.max_mem_intv,
            "-y",
            self.max_mem_intv.to_string(),
        );
        pass(
            self.min_seed_len != d.min_seed_len,
            "-k",
            self.min_seed_len.to_string(),
        );
        pass(
            self.min_chain_weight != d.min_chain_weight,
            "-W",
            self.min_chain_weight.to_string(),
        );
        pass(
            self.max_chain_extend != d.max_chain_extend,
            "-N",
            self.max_chain_extend.to_string(),
        );
        pass(
            self.split_factor != d.split_factor,
            "-r",
            self.split_factor.to_string(),
        );
        pass(
            self.split_width != d.split_width,
            "-s",
            self.split_width.to_string(),
        );
        pass(self.max_occ != d.max_occ, "-c", self.max_occ.to_string());
        pass(
            self.max_chain_gap != d.max_chain_gap,
            "-G",
            self.max_chain_gap.to_string(),
        );
        pass(
            self.mask_level != d.mask_level,
            "-X",
            self.mask_level.to_string(),
        );
        pass(
            self.drop_ratio != d.drop_ratio,
            "-D",
            self.drop_ratio.to_string(),
        );
        pass(
            self.mapq_coef_len != d.mapq_coef_len,
            "-Q",
            (self.mapq_coef_len as i32).to_string(),
        );
        pass(
            self.max_matesw != d.max_matesw,
            "-m",
            self.max_matesw.to_string(),
        );
        pass(
            self.max_xa_hits != d.max_xa_hits || self.max_xa_hits_alt != d.max_xa_hits_alt,
            "-h",
            format!("{},{}", self.max_xa_hits, self.max_xa_hits_alt),
        );
        for (bit, flag) in [
            (MEM_F_NOPAIRING, "-P"),
            (MEM_F_ALL, "-a"),
            (MEM_F_NO_MULTI, "-M"),
            (MEM_F_NO_RESCUE, "-S"),
            (MEM_F_SOFTCLIP, "-Y"),
            (MEM_F_PRIMARY5, "-5"),
        ] {
            if self.flag & bit != 0 {
                out.push(flag.to_string());
            }
        }
        Ok(out)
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

/// An opened image: the FASTA it holds, indexed by `bwa-mem4` in a directory of its own.
///
/// shortcut: every JVM that opens an image re-indexes its reference from the FASTA, minutes for a
/// small genome and about an hour for a human one; reading the image's BWT and suffix array in
/// place (what `bwa_mem2idx` does) is the upgrade before any production-sized run.
pub struct Index {
    image: PathBuf,
    names: Vec<String>,
    fasta: PathBuf,
    _directory: tempfile::TempDir,
    contig_aligners: Mutex<HashMap<i32, Arc<ContigAligner>>>,
}

impl Index {
    pub fn open(image: &Path) -> Result<Index, String> {
        let bytes = std::fs::read(image).map_err(|e| format!("{}: {e}", image.display()))?;
        let fasta_bytes = fasta_from_image(&bytes)?;
        drop(bytes);
        let names = String::from_utf8_lossy(&fasta_bytes)
            .lines()
            .filter_map(|line| line.strip_prefix('>').map(str::to_string))
            .collect();
        let directory = tempfile::tempdir().map_err(|e| e.to_string())?;
        let fasta = directory.path().join("reference.fa");
        std::fs::write(&fasta, fasta_bytes).map_err(|e| e.to_string())?;
        run_index(&fasta, None)?;
        Ok(Index {
            image: image.to_path_buf(),
            names,
            fasta,
            _directory: directory,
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
        let flags = options.mem_flags()?;
        let paired = options.flag & (MEM_F_PE | MEM_F_SMARTPE) != 0;
        if paired && !sequences.len().is_multiple_of(2) {
            return Err("paired alignment of an odd number of sequences".into());
        }
        let sam = self.run_mem(sequences, paired, &flags)?;
        let mut lines: Vec<Vec<Vec<&str>>> = vec![Vec::new(); sequences.len()];
        for line in sam.lines().filter(|line| !line.starts_with('@')) {
            let fields: Vec<&str> = line.split('\t').collect();
            let flag: i32 = field(&fields, 1)?;
            let number: usize = field(&fields, 0)?;
            let read = if paired && flag & 0x80 != 0 {
                number + 1
            } else {
                number
            };
            lines
                .get_mut(read)
                .ok_or_else(|| format!("BWA answered for read {read} of {}", sequences.len()))?
                .push(fields);
        }
        for read in &lines {
            put(&mut out, read.len() as i32);
            for (which, fields) in read.iter().enumerate() {
                self.sam_line(&mut out, fields, which)?;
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

    fn run_mem(
        &self,
        sequences: &[Vec<u8>],
        paired: bool,
        flags: &[String],
    ) -> Result<String, String> {
        use std::io::Write;
        let io = |e: std::io::Error| e.to_string();
        let directory = tempfile::tempdir().map_err(io)?;
        let fastq = directory.path().join("reads.fq");
        let mut out = std::io::BufWriter::new(std::fs::File::create(&fastq).map_err(io)?);
        for (index, bases) in sequences.iter().enumerate() {
            // BWA reads no quality; a pair shares its first read's number, as `-p` wants.
            let name = if paired { index / 2 * 2 } else { index };
            writeln!(out, "@{name}").map_err(io)?;
            out.write_all(bases).map_err(io)?;
            writeln!(out, "\n+").map_err(io)?;
            out.write_all(&vec![b'I'; bases.len()]).map_err(io)?;
            out.write_all(b"\n").map_err(io)?;
        }
        out.flush().map_err(io)?;
        drop(out);
        let sam = directory.path().join("out.sam");
        let mut argv: Vec<String> = ["mem", "-v", "0", "-t", "1", "-K", "1000000000000", "-o"]
            .map(String::from)
            .to_vec();
        argv.push(sam.to_string_lossy().into_owned());
        if paired {
            argv.push("-p".into());
        }
        argv.extend(flags.iter().cloned());
        argv.push(self.fasta.to_string_lossy().into_owned());
        argv.push(fastq.to_string_lossy().into_owned());
        let mem = MemCommand::try_parse_from(&argv).map_err(|e| e.to_string())?;
        bwa_mem4::cmd_mem::run(mem.args, &argv).map_err(|e| e.to_string())?;
        std::fs::read_to_string(&sam).map_err(io)
    }

    fn contig(&self, name: &str) -> Result<i32, String> {
        self.names
            .iter()
            .position(|n| n == name)
            .map(|i| i as i32)
            .ok_or_else(|| format!("BWA named a contig the image does not hold: {name}"))
    }

    /// One SAM line as `fmt_BAMish` writes the `mem_aln_t` behind it. `which` is the line's place
    /// among its read's: past the first, `mem_aln2sam` turned soft clips into hard ones for the
    /// text only, and the JNI hands over the soft ones.
    fn sam_line(&self, out: &mut Vec<u8>, fields: &[&str], which: usize) -> Result<(), String> {
        let flag: i32 = field(fields, 1)?;
        let mapq: i32 = field(fields, 4)?;
        put(out, (flag << 16) | (mapq & 0xff));
        let tag = |name: &str| {
            fields[11.min(fields.len())..]
                .iter()
                .find_map(|t| t.strip_prefix(name))
        };
        let int_tag = |name: &str, missing: i32| -> Result<i32, String> {
            tag(name).map_or(Ok(missing), |v| {
                v.parse().map_err(|_| format!("bad tag {name}{v}"))
            })
        };
        let rid = if flag & 0x4 == 0 || fields.get(2).is_some_and(|r| *r != "*") {
            self.contig(fields.get(2).copied().unwrap_or("*")).ok()
        } else {
            None
        };
        if flag & 0x4 == 0 {
            let rid = rid.ok_or("a mapped line without a contig")?;
            let pos: i32 = field(fields, 3)?;
            put(out, rid);
            put(out, pos - 1);
            put(out, int_tag("NM:i:", 0)?);
            put(out, int_tag("AS:i:", 0)?);
            put(out, int_tag("XS:i:", -1)?);
            let ops = cigar_ops(fields.get(5).copied().unwrap_or("*"), which > 0)?;
            put(out, ops.len() as i32);
            for op in ops {
                put(out, op);
            }
            put_text(out, tag("MD:Z:").unwrap_or(""));
            put_text(out, tag("XA:Z:").unwrap_or(""));
        }
        if flag & 0x9 == 1 {
            let next = fields.get(6).copied().unwrap_or("*");
            let mate = if next == "=" {
                rid.ok_or("'=' with no contig")?
            } else {
                self.contig(next)?
            };
            let mate_pos: i32 = field(fields, 7)?;
            put(out, mate);
            put(out, mate_pos - 1);
            let tlen: i32 = field(fields, 8)?;
            put(
                out,
                if flag & 0x4 != 0 || rid != Some(mate) {
                    0
                } else {
                    tlen
                },
            );
        }
        Ok(())
    }
}

fn field<T: std::str::FromStr>(fields: &[&str], at: usize) -> Result<T, String> {
    fields
        .get(at)
        .and_then(|v| v.parse().ok())
        .ok_or_else(|| format!("bad SAM field {at} in {}", fields.join("\t")))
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

fn run_index(fasta: &Path, prefix: Option<&str>) -> Result<(), String> {
    let mut argv = vec!["index".to_string()];
    if let Some(prefix) = prefix {
        argv.extend(["-p".to_string(), prefix.to_string()]);
    }
    argv.push(fasta.to_string_lossy().into_owned());
    let index = IndexCommand::try_parse_from(&argv).map_err(|e| e.to_string())?;
    bwa_mem4::cmd_index::run(index.args).map_err(|e| e.to_string())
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
        run_index(Path::new(&reference), Some(&prefix))?;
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
            .new_string("bwa-mem4 41b46129 (gatk-native)")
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
        assert!(d.mem_flags().unwrap().is_empty());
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
        assert!(o.mem_flags().is_err());
    }

    #[test]
    fn a_changed_match_score_passes_every_score() {
        let o = MemOptT {
            a: 2,
            mat: fill_scmat(2, 4),
            ..MemOptT::default()
        };
        let flags = o.mem_flags().unwrap().join(" ");
        assert!(
            flags.contains("-A 2") && flags.contains("-B 4") && flags.contains("-T 30"),
            "{flags}"
        );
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
