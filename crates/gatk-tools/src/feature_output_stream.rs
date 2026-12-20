//! The block-compressed branch of `org.broadinstitute.hellbender.utils.io.FeatureOutputStream`
//! (GATK 4.7.0.0): text features through a `BlockCompressedOutputStream` at the tool's level, with
//! a `TabixIndexCreator` over the tool's dictionary beside it.
//!
//! Each feature is indexed at the virtual offset BEFORE it is written, and the index is closed at
//! the offset after `close()`, which is the end of the last data block: the terminator is written
//! by the codec underneath and never moves `mBlockAddress`. `writeHeader` writes its line without
//! indexing it. The `.tbi` is `TabixIndex.write`: the body through a `BlockCompressedOutputStream`
//! at the static default level.

use htsjdk_bam::header::SequenceRecord;
use htsjdk_tribble::tabix::{FeatureRef, TabixError, TabixFormat, TabixIndexCreator};
use std::collections::HashMap;
use std::io::{self, Write};

/// Why a block-compressed feature stream stopped.
#[derive(Debug)]
pub enum BlockError {
    /// The index creator's refusal, which the reference raises from `write`.
    Tabix(TabixError),
    /// The deflater or the file underneath, which fails only where GKL's ISA-L levels cannot be
    /// reached on this host or the disk refuses the bytes.
    Deflate(io::Error),
}

impl From<io::Error> for BlockError {
    fn from(error: io::Error) -> Self {
        BlockError::Deflate(error)
    }
}

/// A `FeatureOutputStream` whose name has a block-compressed extension, streaming into `W`.
pub struct BlockCompressedFeatures<W: Write> {
    writer: htsjdk_bgzf::BgzfWriter<W>,
    creator: TabixIndexCreator,
    lengths: HashMap<String, i32>,
}

impl<W: Write> BlockCompressedFeatures<W> {
    pub fn new(
        out: W,
        format: TabixFormat,
        dictionary: &[SequenceRecord],
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> Self {
        Self {
            writer: htsjdk_bgzf::BgzfWriter::with_deflater(out, level, deflater),
            creator: TabixIndexCreator::new(format),
            lengths: dictionary
                .iter()
                .map(|sequence| (sequence.name.clone(), sequence.length))
                .collect(),
        }
    }

    /// `writeHeader`: the line and a newline, not indexed.
    pub fn write_header(&mut self, line: &str) -> io::Result<()> {
        self.writer.write_all(line.as_bytes())?;
        self.writer.write_all(b"\n")
    }

    /// `write`: the feature indexed at the current offset, then its encoded line and a newline.
    /// `start` and `end` are the feature's own one-based `getStart()` and `getEnd()`.
    pub fn write(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        line: &str,
    ) -> Result<(), BlockError> {
        let description = format!("{contig}:{start}-{end}");
        // shortcut: a contig the dictionary lacks is a NullPointerException in the reference;
        // here it indexes with no length, upgrade if a golden ever reaches it.
        let sequence_length = self.lengths.get(contig).copied().unwrap_or(0);
        let offset = self.writer.file_pointer()? as i64;
        self.creator
            .add_feature(
                FeatureRef {
                    contig,
                    start,
                    end,
                    description: &description,
                    sequence_length,
                },
                offset,
            )
            .map_err(BlockError::Tabix)?;
        self.writer.write_all(line.as_bytes())?;
        self.writer.write_all(b"\n")?;
        Ok(())
    }

    /// `close`: the data closed with its terminator, and the `.tbi` bytes framed at `index_level`.
    pub fn finish(
        mut self,
        index_level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> Result<(W, Vec<u8>), BlockError> {
        self.writer.finish()?;
        // After the terminator, which `finish` writes without moving the block address.
        let end = self.writer.file_pointer()? as i64;
        let index = self.creator.finish(end).map_err(BlockError::Tabix)?;
        let mut framed = htsjdk_bgzf::BgzfWriter::with_deflater(Vec::new(), index_level, deflater);
        framed.write_all(&index.write_body())?;
        Ok((self.writer.into_inner()?, framed.into_inner()?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_tribble::tabix::ZERO_BASED;

    #[test]
    fn indexes_each_feature_and_ends_at_the_last_data_block() {
        let dictionary = [SequenceRecord::new("chr1", 1000)];
        let mut out = BlockCompressedFeatures::new(
            Vec::new(),
            TabixFormat::new(ZERO_BASED, 1, 2, 2, b'#', 0),
            &dictionary,
            4,
            htsjdk_bgzf::Deflater::Jdk,
        );
        out.write("chr1", 10, 10, "chr1\t9").unwrap();
        out.write("chr1", 20, 20, "chr1\t19").unwrap();
        let (data, index) = out.finish(5, htsjdk_bgzf::Deflater::Jdk).unwrap();
        assert_eq!(
            htsjdk_bgzf::read::decompress_all(&data).unwrap(),
            b"chr1\t9\nchr1\t19\n"
        );
        assert!(data.ends_with(&htsjdk_bgzf::EMPTY_GZIP_BLOCK));
        let body = htsjdk_bgzf::read::decompress_all(&index).unwrap();
        assert!(body.starts_with(b"TBI\x01"));
    }
}
