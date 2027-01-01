//! `org.broadinstitute.hellbender.utils.io.BlockCompressedIntervalStream$Writer` and its
//! `IndexEntry` (GATK 4.7.0.0): the `.bci` container the `*BCICodec`s write.
//!
//! One BGZF stream through a `DataOutputStream`, so every number is big-endian:
//!
//! - the `SVFeaturesHeader`: `writeUTF(className)`, `writeUTF(version)`, `writeInt(#samples)` and a
//!   `writeUTF` per sample, `writeInt(#contigs)` and per contig `writeInt(length)`,
//!   `writeUTF(name)`; then a flush, so the header is a block of its own;
//! - the records, each whatever its codec's `encode` writes;
//! - a flush, then the index: `writeInt(#entries)` and per entry `writeInt(contig)`,
//!   `writeInt(start)`, `writeInt(end)`, `writeLong(virtual offset)`; another flush;
//! - in place of the terminator, `EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER`: an empty block whose extra
//!   field carries an `IP` subfield, the virtual offset of the index, little-endian.
//!
//! An index entry covers the records of one compressed block on one contig: it opens at the first
//! record, at the virtual offset before it, and closes when the contig changes or when a record
//! that is not the first of its entry ends in a later block than it began.

use htsjdk_bam::header::SequenceRecord;
use std::io::{self, Write};

/// `BlockCompressedIntervalStream.EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER`, bytes 22..30 zero.
pub(crate) const EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER: [u8; 40] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 18, 0, 66, 67, 2, 0, 39, 0, 73, 80, 8, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];
pub(crate) const FILE_POINTER_OFFSET: usize = 22;

/// `SVFeaturesHeader`: what the container's header block holds.
pub struct SvFeaturesHeader<'a> {
    /// The feature's `Class.getSimpleName()`.
    pub class_name: &'a str,
    pub version: &'a str,
    pub samples: &'a [String],
    pub dictionary: &'a [SequenceRecord],
}

/// `DataOutputStream.writeUTF`: a big-endian length, then modified UTF-8 (NUL as two bytes, a
/// supplementary character as its two surrogates).
// shortcut: a string over 65535 encoded bytes is a UTFDataFormatException in the reference; here
// its length wraps, upgrade if a contig or sample name ever gets that long.
pub fn write_utf(out: &mut impl Write, text: &str) -> io::Result<()> {
    let mut bytes = Vec::with_capacity(text.len());
    for unit in text.encode_utf16() {
        match unit {
            0x0001..=0x007f => bytes.push(unit as u8),
            0x0000 | 0x0080..=0x07ff => {
                bytes.extend([0xc0 | (unit >> 6) as u8, 0x80 | (unit & 0x3f) as u8]);
            }
            _ => bytes.extend([
                0xe0 | (unit >> 12) as u8,
                0x80 | ((unit >> 6) & 0x3f) as u8,
                0x80 | (unit & 0x3f) as u8,
            ]),
        }
    }
    out.write_all(&(bytes.len() as u16).to_be_bytes())?;
    out.write_all(&bytes)
}

/// `IndexEntry`: an `SVInterval` and where its first record starts.
#[derive(Clone, Copy)]
struct IndexEntry {
    contig: i32,
    start: i32,
    end: i32,
    file_position: u64,
}

/// `isNewBlock`: the two virtual offsets name different compressed blocks.
pub(crate) fn is_new_block(before: u64, after: u64) -> bool {
    (before ^ after) & !0xffff != 0
}

/// `BlockCompressedIntervalStream$Writer`, streaming into `W`.
pub struct IntervalStreamWriter<W: Write> {
    bgzf: htsjdk_bgzf::BgzfWriter<W>,
    entries: Vec<IndexEntry>,
    /// `lastInterval`'s contig, as a dictionary index: two names match exactly when their indices do.
    last_contig: Option<i32>,
    block: IndexEntry,
    first_block_member: bool,
}

impl<W: Write> IntervalStreamWriter<W> {
    /// The constructor: the stream at `level`, and the header written and flushed.
    pub fn new(
        out: W,
        header: &SvFeaturesHeader,
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> io::Result<Self> {
        let mut bgzf = htsjdk_bgzf::BgzfWriter::with_deflater(out, level, deflater);
        write_utf(&mut bgzf, header.class_name)?;
        write_utf(&mut bgzf, header.version)?;
        bgzf.write_all(&(header.samples.len() as i32).to_be_bytes())?;
        for sample in header.samples {
            write_utf(&mut bgzf, sample)?;
        }
        bgzf.write_all(&(header.dictionary.len() as i32).to_be_bytes())?;
        for sequence in header.dictionary {
            bgzf.write_all(&sequence.length.to_be_bytes())?;
            write_utf(&mut bgzf, &sequence.name)?;
        }
        bgzf.flush()?;
        Ok(Self {
            bgzf,
            entries: Vec::new(),
            last_contig: None,
            block: IndexEntry {
                contig: 0,
                start: 0,
                end: 0,
                file_position: 0,
            },
            first_block_member: true,
        })
    }

    /// `write`: one record, already encoded, of the feature at `contig` (its dictionary index),
    /// `start..=end` one-based.
    pub fn write(&mut self, contig: i32, start: i32, end: i32, record: &[u8]) -> io::Result<()> {
        let before = self.bgzf.file_pointer()?;
        self.bgzf.write_all(record)?;
        match self.last_contig {
            Some(last) if !self.first_block_member => {
                if last != contig {
                    self.add_index_entry();
                    self.start_block(before, contig, start, end);
                    return Ok(());
                }
                self.block.end = self.block.end.max(end);
                self.last_contig = Some(contig);
                if is_new_block(before, self.bgzf.file_pointer()?) {
                    self.add_index_entry();
                    self.first_block_member = true;
                }
            }
            _ => self.start_block(before, contig, start, end),
        }
        Ok(())
    }

    fn start_block(&mut self, position: u64, contig: i32, start: i32, end: i32) {
        self.block = IndexEntry {
            contig,
            start,
            end,
            file_position: position,
        };
        self.last_contig = Some(contig);
        self.first_block_member = false;
    }

    fn add_index_entry(&mut self) {
        self.entries.push(self.block);
    }

    /// `close`: the last entry, the index, and the pointer block in place of the terminator.
    pub fn finish(mut self) -> io::Result<W> {
        if !self.first_block_member {
            self.add_index_entry();
        }
        self.bgzf.flush()?;
        let index_position = self.bgzf.file_pointer()?;
        self.bgzf
            .write_all(&(self.entries.len() as i32).to_be_bytes())?;
        for entry in &self.entries {
            self.bgzf.write_all(&entry.contig.to_be_bytes())?;
            self.bgzf.write_all(&entry.start.to_be_bytes())?;
            self.bgzf.write_all(&entry.end.to_be_bytes())?;
            self.bgzf.write_all(&entry.file_position.to_be_bytes())?;
        }
        let mut out = self.bgzf.into_inner_without_terminator()?;
        let mut tail = EMPTY_GZIP_BLOCK_WITH_INDEX_POINTER;
        tail[FILE_POINTER_OFFSET..FILE_POINTER_OFFSET + 8]
            .copy_from_slice(&index_position.to_le_bytes());
        out.write_all(&tail)?;
        out.flush()?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn writes_the_header_records_index_and_pointer_block() {
        let samples = ["s".to_string()];
        let dictionary = [SequenceRecord::new("c", 100)];
        let header = SvFeaturesHeader {
            class_name: "X",
            version: "1.0",
            samples: &samples,
            dictionary: &dictionary,
        };
        let mut writer =
            IntervalStreamWriter::new(Vec::new(), &header, 4, htsjdk_bgzf::Deflater::Jdk).unwrap();
        writer.write(0, 5, 5, &[1, 2]).unwrap();
        writer.write(0, 7, 9, &[3]).unwrap();
        let out = writer.finish().unwrap();
        // The header block is 18 + 24 framing bytes around its payload's deflate.
        let header_payload = b"\x00\x01X\x00\x031.0\x00\x00\x00\x01\x00\x01s\x00\x00\x00\x01\x00\x00\x00\x64\x00\x01c";
        let mut expected = header_payload.to_vec();
        expected.extend([1, 2, 3]);
        // One entry: contig 0, 5..9, at the start of the second block.
        expected.extend([0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 9]);
        let header_block = u16::from_le_bytes([out[16], out[17]]) as u64 + 1;
        expected.extend((header_block << 16).to_be_bytes());
        // The pointer block's extra field is not BGZF's, so it is read apart from the rest.
        let (blocks, tail) = out.split_at(out.len() - 40);
        assert_eq!(htsjdk_bgzf::read::decompress_all(blocks).unwrap(), expected);
        let records_block = u16::from_le_bytes([
            out[header_block as usize + 16],
            out[header_block as usize + 17],
        ]) as u64
            + 1;
        assert_eq!(
            u64::from_le_bytes(tail[22..30].try_into().unwrap()),
            (header_block + records_block) << 16
        );
    }

    #[test]
    fn modified_utf8_spells_nul_in_two_bytes() {
        let mut out = Vec::new();
        write_utf(&mut out, "a\0é").unwrap();
        assert_eq!(out, [0, 5, b'a', 0xc0, 0x80, 0xc3, 0xa9]);
    }
}
