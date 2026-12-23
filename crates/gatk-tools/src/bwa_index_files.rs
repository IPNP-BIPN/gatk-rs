//! The files `bwa-mem3` and `bwa-mem4` load an index from, written out of the image GATK's tools are
//! given.
//!
//! Both hold the FM-index of the reference followed by its reverse complement, and differ in how. The
//! image leaves the row of the whole text out of the transform, and has the place in the text of every
//! 32nd row. The file keeps that row, which has no base, and has the place of every eighth. So
//! nothing is to be sorted: the transform is copied, and the places between those of the image come
//! from following it, a base back in the text at a time.
//!
//! These are the files `bwa-mem4 index` writes for the reference, less the `.0123`, which neither
//! loads, and with the holes under their own letters.

use std::io::{BufWriter, Write};
use std::ops::Range;
use std::path::Path;
use std::sync::atomic::{AtomicU32, AtomicU8, Ordering::Relaxed};

use crate::bwa_index_image::{
    AMB_STRUCT_BYTES, ANN_STRUCT_BYTES, BNS_SEED, BNS_STRUCT_BYTES, BWT_STRUCT_BYTES, SA_INTERVAL,
};

/// The parts of an image, `bwa_idx2mem`'s block.
pub struct Image<'a> {
    bytes: &'a [u8],
    /// The bases of the reference.
    length: usize,
    /// `(name, offset, length, holes)`.
    contigs: Vec<(&'a [u8], u64, u32, u32)>,
    /// `(offset, length, letter)`.
    holes: Vec<(u64, u32, u8)>,
    pac: &'a [u8],
}

fn number<const N: usize>(bytes: &[u8], at: usize) -> Option<[u8; N]> {
    bytes.get(at..at.checked_add(N)?)?.try_into().ok()
}

fn read64(bytes: &[u8], at: usize) -> Option<u64> {
    number(bytes, at).map(u64::from_le_bytes)
}

fn read32(bytes: &[u8], at: usize) -> Option<u32> {
    number(bytes, at).map(u32::from_le_bytes)
}

impl<'a> Image<'a> {
    pub fn new(bytes: &'a [u8]) -> Result<Image<'a>, String> {
        Image::read(bytes).ok_or_else(|| "not a BWA-MEM index image".to_string())
    }

    fn read(bytes: &'a [u8]) -> Option<Image<'a>> {
        let words = read64(bytes, 56)? as usize;
        let places = read64(bytes, 1104)? as usize;
        let bns = BWT_STRUCT_BYTES
            .checked_add(words.checked_mul(4)?)?
            .checked_add(places.checked_mul(8)?)?;
        let length = read64(bytes, bns)? as usize;
        // The transform is of both strands, with counts of 32 bytes before every 128 bases.
        let blocks = length.checked_mul(2)?.div_ceil(128);
        if read64(bytes, 48)? as usize != length * 2
            || words < length.div_ceil(8) + blocks * 8
            || read32(bytes, 1096)? as usize != SA_INTERVAL
            || places != length * 2 / SA_INTERVAL + 1
        {
            return None;
        }
        let holes_at = bns + BNS_STRUCT_BYTES;
        let holes = (0..read32(bytes, bns + 24)? as usize)
            .map(|hole| {
                let at = holes_at + hole * AMB_STRUCT_BYTES;
                Some((
                    read64(bytes, at)?,
                    read32(bytes, at + 8)?,
                    *bytes.get(at + 12)?,
                ))
            })
            .collect::<Option<Vec<_>>>()?;
        let contigs_at = holes_at + holes.len() * AMB_STRUCT_BYTES;
        let count = read32(bytes, bns + 8)? as usize;
        let mut text = bytes.get(contigs_at + count.checked_mul(ANN_STRUCT_BYTES)?..)?;
        let mut contigs = Vec::new();
        for contig in 0..count {
            let at = contigs_at + contig * ANN_STRUCT_BYTES;
            let mut next = || {
                let (one, rest) =
                    text.split_at_checked(text.iter().position(|byte| *byte == 0)?)?;
                text = &rest[1..];
                Some(one)
            };
            let (name, _annotation) = (next()?, next()?);
            contigs.push((
                name,
                read64(bytes, at)?,
                read32(bytes, at + 8)?,
                read32(bytes, at + 12)?,
            ));
        }
        Some(Image {
            bytes,
            length,
            contigs,
            holes,
            pac: text.get(..length / 4 + 1)?,
        })
    }

    pub fn contigs(&self) -> Vec<String> {
        let name = |(name, ..): &(&[u8], _, _, _)| String::from_utf8_lossy(name).into_owned();
        self.contigs.iter().map(name).collect()
    }

    /// The files under a prefix.
    pub fn write(&self, prefix: &Path) -> std::io::Result<()> {
        let create = |extension: &str| {
            let mut path = prefix.as_os_str().to_owned();
            path.push(extension);
            std::fs::File::create(path).map(BufWriter::new)
        };

        let mut pac = create(".pac")?;
        pac.write_all(&self.pac[..self.length.div_ceil(4)])?;
        if self.length.is_multiple_of(4) {
            pac.write_all(&[0])?;
        }
        pac.write_all(&[(self.length % 4) as u8])?;
        pac.flush()?;

        let mut ann = create(".ann")?;
        writeln!(ann, "{} {} {BNS_SEED}", self.length, self.contigs.len())?;
        for (name, offset, length, holes) in &self.contigs {
            ann.write_all(b"0 ")?;
            ann.write_all(name)?;
            writeln!(ann, " (null)\n{offset} {length} {holes}")?;
        }
        ann.flush()?;

        let mut amb = create(".amb")?;
        let (contigs, holes) = (self.contigs.len(), self.holes.len());
        writeln!(amb, "{} {contigs} {holes}", self.length)?;
        for (offset, length, letter) in &self.holes {
            writeln!(amb, "{offset} {length} {}", char::from(*letter))?;
        }
        amb.flush()?;

        let transform = Transform::of(self);
        let mut out = create(".bwt.2bit.64")?;
        out.write_all(&(transform.rows as u64).to_le_bytes())?;
        for below in transform.below {
            out.write_all(&below.to_le_bytes())?;
        }
        for block in &transform.blocks {
            for number in block.before.iter().chain(&block.bases) {
                out.write_all(&number.to_le_bytes())?;
            }
        }
        let (low, high) = transform.places(crate::in_order::threads());
        drop(transform.blocks);
        for high in high {
            out.write_all(&[high.into_inner()])?;
        }
        for low in low {
            out.write_all(&low.into_inner().to_le_bytes())?;
        }
        out.write_all(&(transform.whole as u64).to_le_bytes())?;
        out.flush()
    }

    /// Sixteen bases of the transform from one on, two bits to each, the first in the high ones.
    /// Past the end there are zeros.
    fn sixteen(&self, from: usize) -> u32 {
        let word = |at: usize| {
            let word = at / 8 * 16 + 8 + at % 8;
            u64::from(read32(self.bytes, BWT_STRUCT_BYTES + 4 * word).unwrap_or(0))
        };
        let both = word(from / 16) << 32 | word(from / 16 + 1);
        (both << (2 * (from % 16)) >> 32) as u32
    }

    /// The high and the low bits of 64 bases of the transform.
    fn planes(&self, from: usize) -> [u64; 2] {
        // Every other bit, side by side.
        let half = |word: u32| {
            let word = word & 0x5555_5555;
            let word = (word | word >> 1) & 0x3333_3333;
            let word = (word | word >> 2) & 0x0f0f_0f0f;
            let word = (word | word >> 4) & 0x00ff_00ff;
            u64::from((word | word >> 8) & 0xffff)
        };
        (0..4).fold([0; 2], |[high, low], quarter| {
            let bases = self.sixteen(from + 16 * quarter);
            [high << 16 | half(bases >> 1), low << 16 | half(bases)]
        })
    }
}

/// `CP_OCC`: how many of each base come before 64 rows, and which of these have it, the first row in
/// the highest bit.
#[repr(C, align(64))]
struct Block {
    before: [u64; 4],
    bases: [u64; 4],
}

struct Transform<'a> {
    image: &'a Image<'a>,
    rows: usize,
    /// How many bases of the text are below each, and all.
    below: [u64; 5],
    /// The row of the whole text.
    whole: usize,
    blocks: Vec<Block>,
}

/// The highest bits, up to 63 of them.
fn first(bits: usize) -> u64 {
    !(u64::MAX >> bits)
}

impl Transform<'_> {
    fn of<'a>(image: &'a Image<'a>) -> Transform<'a> {
        let at = |at| read64(image.bytes, at).unwrap_or(0);
        let (whole, rows) = (at(0) as usize, image.length * 2 + 1);
        let mut blocks = Vec::with_capacity(rows / 64 + 1);
        let mut before = [0u64; 4];
        for start in (0..=rows).step_by(64) {
            // The image has the rows after the whole text's one place earlier.
            let (mut planes, mut held) = (image.planes(start - usize::from(start > whole)), !0);
            if (start..start + 64).contains(&whole) {
                let ahead = first(whole - start);
                planes = planes.map(|plane| plane & ahead | (plane & !ahead) >> 1);
                held = !(1 << 63 >> (whole - start));
            }
            if rows - start < 64 {
                held &= first(rows - start);
            }
            let [high, low] = planes;
            let bases = [!high & !low, !high & low, high & !low, high & low].map(|has| has & held);
            blocks.push(Block { before, bases });
            for (before, bases) in before.iter_mut().zip(bases) {
                *before += u64::from(bases.count_ones());
            }
        }
        Transform {
            image,
            rows,
            below: std::array::from_fn(|base| at(8 + 8 * base)),
            whole,
            blocks,
        }
    }

    /// The row of the text from one base earlier on.
    #[inline]
    fn back(&self, row: usize) -> usize {
        let block = &self.blocks[row / 64];
        let has = |base: usize| (block.bases[base] << (row % 64) >> 63) as usize;
        let base = (has(1) + 2 * has(2) + 3 * has(3)) & 3;
        let ahead = (block.bases[base] & first(row % 64)).count_ones();
        (self.below[base] + block.before[base]) as usize + ahead as usize + 1
    }

    /// Where in the text each eighth row starts, the low 32 bits and the rest.
    fn places(&self, threads: usize) -> (Vec<AtomicU32>, Vec<AtomicU8>) {
        let count = self.rows / 8 + 1;
        let low: Vec<_> = (0..count).map(|_| AtomicU32::new(0)).collect();
        let high: Vec<_> = (0..count).map(|_| AtomicU8::new(0)).collect();
        let set = |row: usize, place: usize| {
            low[row / 8].store(place as u32, Relaxed);
            high[row / 8].store((place >> 32) as u8, Relaxed);
        };
        let samples = self.rows.div_ceil(SA_INTERVAL);
        let share = samples.div_ceil(threads);
        std::thread::scope(|scope| {
            for from in (0..samples).step_by(share) {
                scope.spawn(move || self.follow(from..samples.min(from + share), &set));
            }
        });
        (low, high)
    }

    /// Hands `set` the eighth rows met on the way from each of these known rows, itself included, to
    /// the next that is known; from all of them, that is every row once.
    fn follow(&self, samples: Range<usize>, set: &impl Fn(usize, usize)) {
        let known = BWT_STRUCT_BYTES + read64(self.image.bytes, 56).unwrap_or(0) as usize * 4;
        let mut starts = samples
            .map(|sample| match sample {
                0 => (0, self.rows - 1),
                _ => {
                    let place = read64(self.image.bytes, known + sample * 8).unwrap_or(0);
                    (sample * SA_INTERVAL, place as usize)
                }
            })
            .inspect(|(row, place)| set(*row, *place))
            .filter(|(_, place)| *place != 0);
        let mut walks: Vec<_> = starts.by_ref().take(256).collect();
        while !walks.is_empty() {
            // Nearly every step is out of the cache, so a round's blocks are all asked for first.
            let blocks = walks.iter().map(|(row, _)| self.blocks[row / 64].before[0]);
            std::hint::black_box(blocks.fold(0, |all, one| all ^ one));
            let mut at = 0;
            while let Some(walk) = walks.get_mut(at) {
                let (row, place) = (self.back(walk.0), walk.1 - 1);
                *walk = (row, place);
                at += 1;
                if row % 8 != 0 && place != 0 {
                    continue;
                }
                let known = row % SA_INTERVAL == 0;
                if row % 8 == 0 && !known {
                    set(row, place);
                }
                if known || place == 0 {
                    if let Some(start) = starts.next() {
                        *walk = start;
                    } else {
                        at -= 1;
                        walks.swap_remove(at);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Over lengths that end a byte, a block and a sample or do not, and with the whole text's row
    /// wherever it falls.
    #[test]
    fn the_files_are_those_of_the_reference() {
        let mut state = 3u32;
        let mut random = |below: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % below
        };
        for length in [70, 95, 96, 97, 128, 500, 1023, 1024, 5001, 20_000] {
            let mut fasta = b">one a comment\n".to_vec();
            for at in 0..length {
                if at == length / 2 {
                    fasta.extend(b"\n>two\nNNN");
                }
                fasta.push(b"ACGT"[random(4) as usize]);
                if at % 977 == 800 {
                    fasta.extend(b"NNNNN");
                }
            }
            fasta.push(b'\n');
            let image = crate::bwa_index_image::build_image(&fasta).expect("an image");
            let directory = tempfile::tempdir().expect("a directory");
            let whole = directory.path().join("whole.fa");
            std::fs::write(&whole, &fasta).expect("written");
            bwa_index::build_index(&whole).expect("an index");
            let ours = directory.path().join("ours.fa");
            let image = Image::new(&image).expect("read");
            assert_eq!(image.contigs(), ["one", "two"]);
            image.write(&ours).expect("written");
            for extension in ["pac", "amb", "ann", "bwt.2bit.64"] {
                let read = |of: &str| {
                    let path = directory.path().join(format!("{of}.fa.{extension}"));
                    std::fs::read(path).expect("there")
                };
                let mut whole = read("whole");
                if extension == "ann" {
                    // An index of the reference has the comments as well.
                    let text = String::from_utf8(whole).expect("text");
                    whole = text.replace("a comment", "(null)").into_bytes();
                }
                assert!(read("ours") == whole, ".{extension} of {length} bases");
            }
        }
    }

    #[test]
    fn what_is_cut_short_is_not_an_image() {
        let image =
            crate::bwa_index_image::build_image(b">one\nACGTACGGTTACG\n").expect("an image");
        assert!(Image::new(&image).is_ok());
        for length in [0, 60, 1200, image.len() - 1] {
            assert!(Image::new(&image[..length]).is_err());
        }
    }
}
