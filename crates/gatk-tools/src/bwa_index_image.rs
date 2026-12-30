//! The BWA-MEM index image `BwaMemIndexImageCreator` writes, built from the FASTA the way BWA
//! builds it.
//!
//! GATK hands the FASTA to BWA through JNI: `bwa_idx_build` packs the sequence (`bns_fasta2bntseq`),
//! builds the Burrows-Wheeler transform of the forward strand followed by its reverse complement
//! (`bwt_pac2bwt`), interleaves the occurrence counts (`bwt_bwtupdate_core`), samples the suffix
//! array every 32 ranks (`bwt_cal_sa`), and `bwa_idx2mem` then lays the three structures out in one
//! block of memory which is written as it stands. Every byte of that block is a function of the
//! FASTA except the POINTERS the C structures carry, which are addresses of the process that wrote
//! them: see `docs/pointers-that-reach-the-output.md`.
//!
//! This builds the same block. Where BWA writes an address it writes zero, which is what BWA's own
//! loader (`bwa_mem2idx`) overwrites anyway: the image is usable, and comparing it with the
//! reference's means masking the fields [`pointer_fields`] names on both sides.
//!
//! Ported from `bwa/bntseq.c`, `bwa/bwtindex.c`, `bwa/bwt.c`, `bwa/bwa.c` and `bwa/kseq.h` of the
//! BWA that `gatk-bwamem-jni` 1.0.4 ships in GATK 4.6.2.0, each of which carries an MIT header.
//! The transform is NOT ported from `bwt_gen.c`: it is unique, and [`burrows_wheeler`] is an
//! independent construction of it.

use std::io::{BufRead, Write};

mod burrows_wheeler;

use burrows_wheeler::{Strands, Transform};

/// `sizeof(bwt_t)`: primary, `L2[5]`, `seq_len`, `bwt_size`, the `bwt` pointer, `cnt_table[256]`,
/// `sa_intv` with its padding, `n_sa` and the `sa` pointer.
pub const BWT_STRUCT_BYTES: usize = 1120;
/// `sizeof(bntseq_t)`.
pub const BNS_STRUCT_BYTES: usize = 48;
/// `sizeof(bntann1_t)`.
pub const ANN_STRUCT_BYTES: usize = 40;
/// `sizeof(bntamb1_t)`.
pub const AMB_STRUCT_BYTES: usize = 16;
/// `bwa_idx_build`'s suffix-array sampling interval.
pub const SA_INTERVAL: usize = 32;
/// The seed `bns_fasta2bntseq` hands `srand48` before replacing ambiguous bases.
pub const BNS_SEED: u32 = 11;

/// `ks_getuntil2` with `KS_SEP_LINE` drops a trailing carriage return, so a CRLF file reads as the
/// same bases.
fn strip_carriage_return(line: &[u8]) -> &[u8] {
    if line.len() > 1 && line[line.len() - 1] == b'\r' {
        &line[..line.len() - 1]
    } else {
        line
    }
}

/// C's `isspace` in the "C" locale.
fn is_c_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `nst_nt4_table`: the four bases in either case, and four for everything else.
fn nt4(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// POSIX `drand48`'s generator, which is what `lrand48` draws from.
struct Rand48 {
    state: u64,
}

impl Rand48 {
    /// `srand48(seed)`.
    fn new(seed: u32) -> Self {
        Self {
            state: ((seed as u64) << 16) | 0x330e,
        }
    }

    /// `lrand48()`: the high 31 bits of the next 48-bit state.
    fn next(&mut self) -> u64 {
        self.state =
            (0x5_DEEC_E66D_u64.wrapping_mul(self.state).wrapping_add(0xB)) & ((1u64 << 48) - 1);
        self.state >> 17
    }
}

/// One contig of `bntseq_t`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Annotation {
    pub offset: i64,
    pub length: i32,
    pub ambiguous_runs: i32,
    pub name: Vec<u8>,
    pub annotation: Vec<u8>,
}

/// One run of ambiguous bases, `bntamb1_t`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hole {
    pub offset: i64,
    pub length: i32,
    pub base: u8,
}

/// What `bns_fasta2bntseq` makes of the records: the bases as 2-bit codes, ambiguous ones replaced
/// by `lrand48() & 3`, and the contigs and holes the `.ann` and `.amb` files hold.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Packed {
    /// Four bases a byte, the first in the high bits, `length / 4 + 1` bytes.
    pub pac: Vec<u8>,
    pub length: usize,
    pub annotations: Vec<Annotation>,
    pub holes: Vec<Hole>,
}

/// What BWA refuses once the FASTA has been read, and a FASTA that cannot be read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum BuildError {
    /// `bns_restore_core` cannot read back an `.amb` line whose base is white space, and calls
    /// `err_fatal`, which exits the process with status one.
    AmbiguousBaseIsWhiteSpace,
    Unreadable(std::io::ErrorKind),
}

impl BuildError {
    /// What BWA prints before it exits, or what the system says of the FASTA.
    pub fn message(&self) -> String {
        match self {
            BuildError::AmbiguousBaseIsWhiteSpace => {
                "[bns_restore_core] Parse error reading the .amb file: an ambiguous base is white space"
                    .to_string()
            }
            BuildError::Unreadable(kind) => kind.to_string(),
        }
    }
}

impl From<std::io::Error> for BuildError {
    fn from(error: std::io::Error) -> Self {
        BuildError::Unreadable(error.kind())
    }
}

/// `bns_fasta2bntseq` over `kseq_read`'s records, forward strand only, followed by the
/// `.ann`/`.amb` round trip `bwa_idx_load_from_disk` makes. The FASTA is read a line at a time and
/// a base is kept as its two bits.
///
/// A record starts at the first `>` or `@` anywhere, its name runs to the first white-space
/// character, and the comment is what follows it on the line. Sequence lines are read whole until a
/// line starting with `>`, `+` or `@`; empty lines are skipped, anything else, spaces included, is a
/// sequence character. A `+` line ends the record the way a FASTQ quality line would, and what
/// follows it up to the next header is skipped here, which is where kseq's quality reading leaves
/// the stream for a FASTA record.
pub fn pack(mut text: impl BufRead) -> Result<Packed, BuildError> {
    let mut random = Rand48::new(BNS_SEED);
    let mut packed = Packed {
        pac: Vec::new(),
        length: 0,
        annotations: Vec::new(),
        holes: Vec::new(),
    };
    let mut line = Vec::new();
    // The line without its `\n`; `false` at the end of the text.
    let next_line = |text: &mut dyn BufRead, line: &mut Vec<u8>| -> std::io::Result<bool> {
        line.clear();
        let read = text.read_until(b'\n', line)?;
        if line.last() == Some(&b'\n') {
            line.pop();
        }
        Ok(read > 0)
    };
    while skip_to_header(&mut text)? {
        next_line(&mut text, &mut line)?;
        let header = &line[1..];
        let end = header.iter().position(|&c| is_c_space(c));
        let comment = end.map_or(&[][..], |end| strip_carriage_return(&header[end + 1..]));
        let (name, annotation) =
            restored_name_and_annotation(&header[..end.unwrap_or(header.len())], comment);
        // What a record dropped below takes back.
        let (start, holes) = (packed.length, packed.holes.len());
        let mut last = 0u8;
        let quality_follows = loop {
            match text.fill_buf()?.first() {
                None | Some(b'>' | b'@') => break false,
                Some(b'+') => break true,
                Some(_) => next_line(&mut text, &mut line)?,
            };
            for &c in strip_carriage_return(&line) {
                let mut code = nt4(c);
                if code >= 4 {
                    match packed.holes.last_mut() {
                        Some(hole) if last == c => hole.length += 1,
                        _ if last == c => {}
                        _ => packed.holes.push(Hole {
                            offset: packed.length as i64,
                            length: 1,
                            base: c,
                        }),
                    }
                    code = (random.next() & 3) as u8;
                }
                last = c;
                if packed.length.is_multiple_of(4) {
                    packed.pac.push(0);
                }
                packed.pac[packed.length >> 2] |= code << ((!packed.length & 3) << 1);
                packed.length += 1;
            }
        };
        let length = packed.length - start;
        if quality_follows {
            // kseq reads a quality string: the rest of the `+` line is skipped, then whole lines
            // are taken until there are as many characters as bases. A different count is an
            // error, and `bns_fasta2bntseq` stops reading at the first one, record dropped.
            next_line(&mut text, &mut line)?;
            let mut quality = 0;
            while quality < length && next_line(&mut text, &mut line)? {
                quality += strip_carriage_return(&line).len();
            }
            if quality != length {
                packed.length = start;
                packed.pac.truncate(start.div_ceil(4));
                if !start.is_multiple_of(4) {
                    packed.pac[start >> 2] &= !0u8 << (8 - 2 * (start & 3));
                }
                packed.holes.truncate(holes);
                break;
            }
        }
        packed.annotations.push(Annotation {
            offset: start as i64,
            length: length as i32,
            ambiguous_runs: (packed.holes.len() - holes) as i32,
            name,
            annotation,
        });
    }
    if packed.holes.iter().any(|hole| is_c_space(hole.base)) {
        return Err(BuildError::AmbiguousBaseIsWhiteSpace);
    }
    packed.pac.resize(packed.length / 4 + 1, 0);
    Ok(packed)
}

/// Reads up to the next `>` or `@`; `false` at the end of the text.
fn skip_to_header(text: &mut impl BufRead) -> std::io::Result<bool> {
    loop {
        let buffer = text.fill_buf()?;
        if buffer.is_empty() {
            return Ok(false);
        }
        if let Some(at) = buffer.iter().position(|&c| c == b'>' || c == b'@') {
            text.consume(at);
            return Ok(true);
        }
        let read = buffer.len();
        text.consume(read);
    }
}

/// The name and comment as `bns_restore_core` reads them back from the `.ann` line `bns_dump`
/// wrote, which is `<gi> <name>` followed by ` <comment>` when there is one, `(null)` standing for
/// none. The name is read with `%s`, which skips white space first and stops at the next, so a
/// header whose name is empty (`>  chr1 c`) comes back as `chr1` with the comment `c`; the comment
/// is the rest of the line without its first character, and ` (null)` is read as empty.
fn restored_name_and_annotation(name: &[u8], comment: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let mut line = name.to_vec();
    let written: &[u8] = if comment.is_empty() {
        b"(null)"
    } else {
        comment
    };
    line.push(b' ');
    line.extend_from_slice(written);
    let mut at = 0;
    while at < line.len() && is_c_space(line[at]) {
        at += 1;
    }
    let start = at;
    while at < line.len() && !is_c_space(line[at]) {
        at += 1;
    }
    let restored = line[start..at].to_vec();
    let rest = &line[at..];
    let annotation = if rest.len() > 1 && rest != b" (null)" {
        rest[1..].to_vec()
    } else {
        Vec::new()
    };
    (restored, annotation)
}

/// `bwt_gen_cnt_table`: for each byte of four 2-bit bases, how many of each base it holds.
fn count_table() -> [u32; 256] {
    let mut table = [0u32; 256];
    for (i, entry) in table.iter_mut().enumerate() {
        let mut x = 0u32;
        for j in 0..4usize {
            let hits = ((i & 3) == j) as u32
                + ((i >> 2 & 3) == j) as u32
                + ((i >> 4 & 3) == j) as u32
                + ((i >> 6) == j) as u32;
            x |= hits << (j << 3);
        }
        *entry = x;
    }
    table
}

/// The whole image for a FASTA: `bwa_idx_build`, `bwa_idx_load_from_disk` and `bwa_idx2mem`, with
/// zero where BWA writes an address.
pub struct Image {
    packed: Packed,
    transform: Transform,
    /// `sa`: the position of every 32nd suffix.
    positions: Vec<u64>,
}

impl Image {
    pub fn build(fasta: impl BufRead) -> Result<Image, BuildError> {
        let packed = pack(fasta)?;
        let strands = Strands {
            pac: &packed.pac,
            forward: packed.length,
        };
        let (transform, landmarks) = Transform::of(strands);
        let positions = transform.sampled_positions(SA_INTERVAL, &landmarks);
        Ok(Image {
            packed,
            transform,
            positions,
        })
    }

    pub fn write(&self, out: &mut impl Write) -> std::io::Result<()> {
        let u64le = |out: &mut dyn Write, v: u64| out.write_all(&v.to_le_bytes());
        let u32le = |out: &mut dyn Write, v: u32| out.write_all(&v.to_le_bytes());
        // bwt_t
        u64le(out, self.transform.primary() as u64)?;
        for v in self.transform.cumulative() {
            u64le(out, v)?;
        }
        u64le(out, 2 * self.packed.length as u64)?;
        u64le(out, self.transform.word_count() as u64)?;
        u64le(out, 0)?; // the `bwt` pointer, which `bwa_idx2mem` clears before the copy
        for v in count_table() {
            u32le(out, v)?;
        }
        u32le(out, SA_INTERVAL as u32)?;
        u32le(out, 0)?; // padding
        u64le(out, self.positions.len() as u64)?;
        u64le(out, 0)?; // the `sa` pointer
        for word in self.transform.words() {
            out.write_all(&word.to_le_bytes())?;
        }
        for position in &self.positions {
            out.write_all(&position.to_le_bytes())?;
        }
        // bntseq_t
        u64le(out, self.packed.length as u64)?;
        u32le(out, self.packed.annotations.len() as u32)?;
        u32le(out, BNS_SEED)?;
        u64le(out, 0)?; // anns
        u32le(out, self.packed.holes.len() as u32)?;
        u32le(out, 0)?; // padding
        u64le(out, 0)?; // ambs
        u64le(out, 0)?; // fp_pac
        for hole in &self.packed.holes {
            u64le(out, hole.offset as u64)?;
            u32le(out, hole.length as u32)?;
            out.write_all(&[hole.base, 0, 0, 0])?;
        }
        for ann in &self.packed.annotations {
            u64le(out, ann.offset as u64)?;
            u32le(out, ann.length as u32)?;
            u32le(out, ann.ambiguous_runs as u32)?;
            u32le(out, 0)?; // gi
            u32le(out, 0)?; // is_alt
            u64le(out, 0)?; // name
            u64le(out, 0)?; // anno
        }
        for ann in &self.packed.annotations {
            for text in [&ann.name, &ann.annotation] {
                out.write_all(text)?;
                out.write_all(&[0])?;
            }
        }
        out.write_all(&self.packed.pac)
    }
}

/// [`Image`] in memory.
pub fn build_image(fasta: &[u8]) -> Result<Vec<u8>, BuildError> {
    let mut out = Vec::new();
    Image::build(fasta)?.write(&mut out)?;
    Ok(out)
}

/// The byte ranges of an image that hold an address or a structure's padding, which are the bytes
/// no two runs of the reference agree on. `None` when the bytes are not an image this layout reads.
pub fn pointer_fields(image: &[u8]) -> Option<Vec<std::ops::Range<usize>>> {
    let read64 = |at: usize| -> Option<u64> {
        image
            .get(at..at + 8)
            .map(|b| u64::from_le_bytes(b.try_into().unwrap()))
    };
    let read32 = |at: usize| -> Option<u32> {
        image
            .get(at..at + 4)
            .map(|b| u32::from_le_bytes(b.try_into().unwrap()))
    };
    let bwt_size = read64(56)? as usize;
    let n_sa = read64(1104)? as usize;
    let mut fields = vec![64..72, 1100..1104, 1112..1120];
    let bns = BWT_STRUCT_BYTES
        .checked_add(bwt_size.checked_mul(4)?)?
        .checked_add(n_sa.checked_mul(8)?)?;
    let n_seqs = read32(bns + 8)? as usize;
    let n_holes = read32(bns + 24)? as usize;
    fields.extend([bns + 16..bns + 24, bns + 28..bns + 48]);
    let holes = bns + BNS_STRUCT_BYTES;
    for h in 0..n_holes {
        let at = holes + h * AMB_STRUCT_BYTES;
        fields.push(at + 13..at + 16);
    }
    let anns = holes + n_holes * AMB_STRUCT_BYTES;
    for a in 0..n_seqs {
        let at = anns + a * ANN_STRUCT_BYTES;
        fields.push(at + 24..at + 40);
    }
    if fields.iter().any(|range| range.end > image.len()) {
        return None;
    }
    Some(fields)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_image_is_the_size_bwa_writes() {
        // Five repeats of eight bases, one contig named chr1: 1333 bytes in the golden.
        let fasta = format!(">chr1\n{}\n", "ACGTTGCA".repeat(5));
        assert_eq!(build_image(fasta.as_bytes()).unwrap().len(), 1333);
        let fasta = format!(">chr1\n{}\n", "ACGTTGCA".repeat(20));
        assert_eq!(build_image(fasta.as_bytes()).unwrap().len(), 1551);
    }
    #[test]
    fn an_ambiguous_base_that_is_white_space_is_what_bwa_stops_at() {
        let refused = build_image(b">chr1\nACGT\x0bACGT\n").unwrap_err();
        assert!(refused.message().contains("ambiguous base is white space"));
    }
}
