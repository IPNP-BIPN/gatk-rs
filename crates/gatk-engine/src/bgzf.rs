//! BGZF through noodles-bgzf, deflate through flate2 (`docs/a-library-first-and-gatks-rules-on-top.md`).
//!
//! What is here is only what the tools ask of BGZF that noodles-bgzf 0.54 does not hand out:
//! the whole-buffer inflate every caller wants, the terminator block, and htsjdk's
//! `BlockCompressedInputStream.checkTermination`, which `CheckTerminatorBlock`, `GatherBamFiles`
//! and `AddCommentsToBam` answer from.

use std::io::{self, Read, Write};

pub use noodles_bgzf::io::{Reader, Writer};
pub use noodles_bgzf::VirtualPosition;

/// The empty block that ends a BGZF file (SAM spec 4.1.2).
///
/// shortcut: noodles-bgzf keeps its own copy `pub(crate)` (`io::writer::BGZF_EOF`); use it once
/// it is public (issue draft in the PR that brought this module).
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// The default level of a GATK tool, `GATKConfig.codec_packages`' `compression_level = 2`.
pub const GATK_COMPRESSION_LEVEL: u32 = 2;

/// htsjdk's own default, `Defaults.COMPRESSION_LEVEL`, which Picard tools write at.
pub const HTSJDK_COMPRESSION_LEVEL: u32 = 5;

/// A BGZF writer at a deflate level, 0 to 9 as htsjdk numbers them.
pub fn writer<W: Write>(inner: W, level: u32) -> Writer<W> {
    let level = u8::try_from(level.min(9)).unwrap_or(9);
    noodles_bgzf::io::writer::Builder::default()
        .set_compression_level(
            noodles_bgzf::io::writer::CompressionLevel::new(level)
                .unwrap_or(noodles_bgzf::io::writer::CompressionLevel::default()),
        )
        .build_from_writer(inner)
}

/// What the tools ask of a writer beyond noodles': htsjdk's virtual pointer as a `u64`, and the
/// blocks without their terminator, for output that is concatenated before it is terminated.
pub trait WriterExt<W> {
    fn file_pointer(&self) -> io::Result<u64>;
    fn into_inner_without_terminator(self) -> io::Result<W>;
}

impl<W: Write> WriterExt<W> for Writer<W> {
    fn file_pointer(&self) -> io::Result<u64> {
        Ok(u64::from(self.virtual_position()))
    }

    fn into_inner_without_terminator(mut self) -> io::Result<W> {
        self.flush()?;
        // `into_inner` takes the sink before `Drop` could append the terminator.
        Ok(self.into_inner())
    }
}

/// `data` compressed whole, terminator included.
pub fn compress(data: &[u8], level: u32) -> io::Result<Vec<u8>> {
    let mut writer = writer(Vec::new(), level);
    writer.write_all(data)?;
    writer.finish()
}

/// Every block of `bytes` inflated in order. Refuses what is not BGZF, a plain gzip member
/// included; a missing terminator block is not an error.
pub fn decompress_all(bytes: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    // Past a few blocks, noodles' threaded reader; it owns its input, hence the copy.
    match std::thread::available_parallelism() {
        Ok(workers) if bytes.len() > 1 << 22 && workers.get() > 1 => {
            let reader = io::Cursor::new(bytes.to_vec());
            noodles_bgzf::io::MultithreadedReader::with_worker_count(workers, reader)
                .read_to_end(&mut out)?;
        }
        _ => {
            Reader::new(bytes).read_to_end(&mut out)?;
        }
    }
    // noodles reads a header shorter than 18 bytes as the end of the stream; htsjdk refuses it.
    if let Some(tail) = trailing_fragment(bytes) {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("{tail} bytes after the last BGZF block"),
        ));
    }
    Ok(out)
}

/// One block of data as noodles hands it out: where it starts in the file, where the next one
/// starts, and its inflated bytes.
pub struct Block {
    pub address: u64,
    pub end: u64,
    pub data: Vec<u8>,
}

/// Every block of `bytes` that carries data, in order, and the address after the last block read
/// (the end of the file when it is terminated). Refuses what [`decompress_all`] refuses.
pub fn blocks(bytes: &[u8]) -> io::Result<(Vec<Block>, u64)> {
    use std::io::BufRead;
    let mut reader = Reader::new(bytes);
    let mut out = Vec::new();
    loop {
        let data = reader.fill_buf()?.to_vec();
        if data.is_empty() {
            break;
        }
        out.push(Block {
            address: reader.virtual_position().compressed(),
            end: reader.position(),
            data,
        });
        reader.consume(out.last().map_or(0, |block| block.data.len()));
    }
    if let Some(tail) = trailing_fragment(bytes) {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("{tail} bytes after the last BGZF block"),
        ));
    }
    Ok((out, reader.position()))
}

/// Length of a partial block header after the last whole block, if any.
fn trailing_fragment(bytes: &[u8]) -> Option<usize> {
    let mut at = 0usize;
    while bytes.len() - at >= 18 {
        let size = u16::from_le_bytes([bytes[at + 16], bytes[at + 17]]) as usize + 1;
        at += size;
        if at > bytes.len() {
            return None;
        }
    }
    (at < bytes.len()).then_some(bytes.len() - at)
}

/// `BlockCompressedInputStream.FileTermination`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FileTermination {
    HasTerminatorBlock,
    HasHealthyLastBlock,
    Defective,
}

/// `BlockCompressedInputStream.checkTermination`: the terminator block at the end, else whether
/// the last block preamble in the final 64 KiB declares a size that reaches the end exactly.
///
/// shortcut: noodles-bgzf has no tail check; replace this when it gains one (issue draft in the
/// PR that brought this module).
pub fn check_termination(data: &[u8]) -> FileTermination {
    const PREAMBLE: [u8; 16] = [
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0,
    ];
    if data.len() < EOF_BLOCK.len() {
        return FileTermination::Defective;
    }
    if data.ends_with(&EOF_BLOCK) {
        return FileTermination::HasTerminatorBlock;
    }
    let tail = &data[data.len() - data.len().min(1 << 16)..];
    // Same preamble as htsjdk's, whose 5th to 9th bytes (MTIME, XFL) are zero and OS is 0xff.
    (0..=tail.len() - EOF_BLOCK.len())
        .rev()
        .find(|&i| tail[i..i + PREAMBLE.len()] == PREAMBLE)
        .map_or(FileTermination::Defective, |i| {
            let at = i + PREAMBLE.len();
            let declared = u16::from_le_bytes([tail[at], tail[at + 1]]) as usize + 1;
            if tail.len() - i == declared {
                FileTermination::HasHealthyLastBlock
            } else {
                FileTermination::Defective
            }
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_compressed_buffer_reads_back_and_ends_with_the_terminator() {
        let data: Vec<u8> = (0..200_000u32).map(|i| (i * 7 % 251) as u8).collect();
        let bytes = compress(&data, 2).unwrap();
        assert!(bytes.ends_with(&EOF_BLOCK));
        assert_eq!(decompress_all(&bytes).unwrap(), data);
        assert_eq!(
            check_termination(&bytes),
            FileTermination::HasTerminatorBlock
        );
        let without = &bytes[..bytes.len() - EOF_BLOCK.len()];
        assert_eq!(decompress_all(without).unwrap(), data);
        assert_eq!(
            check_termination(without),
            FileTermination::HasHealthyLastBlock
        );
        let (blocks, end) = blocks(&bytes).unwrap();
        assert!(blocks.len() > 1);
        assert_eq!(end, bytes.len() as u64);
        assert_eq!(blocks[0].address, 0);
        assert!(blocks.windows(2).all(|w| w[0].end == w[1].address));
        assert_eq!(
            blocks
                .iter()
                .flat_map(|b| b.data.clone())
                .collect::<Vec<_>>(),
            data
        );
    }

    #[test]
    fn a_large_buffer_takes_the_threaded_reader_and_is_refused_the_same_way() {
        // Incompressible, so the compressed size passes the 4 MiB threshold.
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let data: Vec<u8> = (0..6 << 20)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state as u8
            })
            .collect();
        let bytes = compress(&data, 2).unwrap();
        assert!(bytes.len() > 1 << 22);
        assert_eq!(decompress_all(&bytes).unwrap(), data);
        assert!(decompress_all(&bytes[..bytes.len() - EOF_BLOCK.len() - 100]).is_err());
        assert!(decompress_all(&bytes[..bytes.len() - EOF_BLOCK.len() + 5]).is_err());
    }

    #[test]
    fn what_is_not_whole_bgzf_is_refused() {
        let bytes = compress(b"ACGT\n", 5).unwrap();
        assert!(decompress_all(&bytes[..bytes.len() - 3]).is_err());
        assert!(decompress_all(&bytes[..bytes.len() - EOF_BLOCK.len() + 5]).is_err());
        assert_eq!(
            check_termination(&bytes[..bytes.len() - 3]),
            FileTermination::Defective
        );
        let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(5));
        gzip.write_all(b"ACGT\n").unwrap();
        assert!(decompress_all(&gzip.finish().unwrap()).is_err());
    }
}
