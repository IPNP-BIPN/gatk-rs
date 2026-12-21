//! `AddCommentsToBam.doWork`, over [`gatk_tools::add_comments_to_bam`].
//!
//! `BamFileIoUtils.reheaderBamFile` asserts the INPUT writable before it copies a block, because
//! the copy is written for the in-place case too: a corpus mounted read-only refuses every BAM.

use std::io::{BufRead, Read, Seek, SeekFrom, Write};

use gatk_barclay::Parser;
use gatk_engine::bgzf::{check_termination, FileTermination, WriterExt as _};
use gatk_tools::add_comments_to_bam::{is_refused_by_name, CommentError};
use gatk_tools::main_entry::{Thrown, PORT_FAILURE};

use super::{absolute, assert_readable, assert_writable, thrown};
use crate::runners::{argument, arguments, flag, is_coordinate_sorted, output_compression};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    let comments = arguments(parser, "COMMENT");
    assert_readable(&input)?;
    assert_writable(&output)?;
    let refuse = |error: CommentError| thrown(error.java_class(), error.message());
    if is_refused_by_name(&absolute(&input)) {
        return Err(refuse(CommentError::SamNotSupported));
    }
    if comments.iter().any(|comment| comment.contains('\n')) {
        return Err(refuse(CommentError::ContainsNewline));
    }
    // `reheaderBamFile`'s own two assertions, the second of them on the INPUT.
    assert_readable(&input)?;
    assert_writable(&input)?;
    let failed = |path: &str, error: std::io::Error| {
        Thrown::non_user(PORT_FAILURE, format!("{path}: {error}"))
    };
    let mut bam = std::fs::File::open(&input).map_err(|error| failed(&input, error))?;
    let end = match termination(&mut bam).map_err(|error| failed(&input, error))? {
        (_, FileTermination::Defective) => {
            let path = absolute(&input);
            return Err(refuse(CommentError::NotBlockCompressed { path }));
        }
        (length, _) => length,
    };
    // In place, the open file outlives its name, which the output then takes.
    if std::fs::canonicalize(&input).ok() == std::fs::canonicalize(&output).ok() {
        std::fs::remove_file(&output).map_err(|error| failed(&output, error))?;
    }
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(&output).map_err(|error| failed(&output, error))?,
    );
    reheader(
        &mut bam,
        end,
        &comments,
        output_compression(parser),
        &mut out,
    )
    .map_err(|error| Thrown::non_user(PORT_FAILURE, error))?;
    out.flush().map_err(|error| failed(&output, error))?;
    drop(out);
    // shortcut: CREATE_MD5_FILE and CREATE_INDEX are only reachable on a writable input, which the
    // read-only corpus never is; the index is the output's whole-file one, named `<output>.bai`.
    if flag(parser, "CREATE_MD5_FILE") {
        std::fs::write(
            format!("{output}.md5"),
            std::fs::File::open(&output)
                .and_then(gatk_tools::gather_bam_files::md5_of_reader)
                .map_err(|error| failed(&output, error))?,
        )
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{output}.md5: {error}")))?;
    }
    if flag(parser, "CREATE_INDEX") {
        let written = std::fs::read(&output).map_err(|error| failed(&output, error))?;
        if is_coordinate_sorted(&written) {
            if let Ok(bai) = htsjdk_bam::build_index::build_bam_index(&written) {
                let path = format!("{output}.bai");
                std::fs::write(&path, bai).map_err(|error| failed(&path, error))?;
            }
        }
    }
    Ok(0)
}

/// The file's length, and how it ends: `check_termination` looks no further back than 64 KiB.
pub(super) fn termination(bam: &mut std::fs::File) -> std::io::Result<(u64, FileTermination)> {
    let length = bam.metadata()?.len();
    let mut tail = vec![0u8; length.min(1 << 16) as usize];
    bam.seek(SeekFrom::Start(length - tail.len() as u64))?;
    bam.read_exact(&mut tail)?;
    Ok((length, check_termination(&tail)))
}

/// `BamFileIoUtils.reheaderBamFile`: the new header compressed as the run compresses, then the
/// input's records block-copied, up to `end`.
fn reheader(
    bam: &mut std::fs::File,
    end: u64,
    comments: &[String],
    compression: (u32, htsjdk_bgzf::Deflater),
    out: &mut impl Write,
) -> Result<(), String> {
    let head = Head::read(bam)?;
    let mut header = head.header()?;
    for comment in comments {
        header.add_comment(comment);
    }
    let block =
        htsjdk_bam::writer::write_bam_header_block(&header).map_err(|e| format!("{e:?}"))?;
    let header_plain = gatk_engine::bgzf::decompress_all(&block).map_err(|e| format!("{e:?}"))?;
    out.write_all(&compress(&header_plain, compression)?)
        .map_err(|e| format!("{e:?}"))?;
    head.copy_records(bam, end, compression, out)
}

/// One flushed run of BGZF blocks, compressed with the run's level and deflater.
pub(super) fn compress(
    data: &[u8],
    (level, _): (u32, htsjdk_bgzf::Deflater),
) -> Result<Vec<u8>, String> {
    let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
    writer.write_all(data).map_err(|e| format!("{e:?}"))?;
    writer
        .into_inner_without_terminator()
        .map_err(|e| format!("{e:?}"))
}

/// The start of a BAM: the blocks up to and including the one its first record starts in.
pub(super) struct Head {
    /// Those blocks, inflated.
    plain: Vec<u8>,
    /// Where the first record starts in `plain`, which is its end when there is no record.
    first_record: usize,
    /// Where the next block is in the file.
    next_block: u64,
}

impl Head {
    pub(super) fn read(bam: &mut std::fs::File) -> Result<Head, String> {
        let failed = |error: std::io::Error| format!("{error:?}");
        bam.seek(SeekFrom::Start(0)).map_err(failed)?;
        let mut reader = gatk_engine::bgzf::Reader::new(std::io::BufReader::new(bam));
        let mut plain = Vec::new();
        let mut next_block = 0;
        loop {
            let data = reader.fill_buf().map_err(failed)?;
            let read = data.len();
            plain.extend_from_slice(data);
            reader.consume(read);
            // At the end the reader is past the terminator, which is still to be copied.
            if read > 0 {
                next_block = reader.position();
            }
            // A record at a block's very end starts the next one.
            let first_record = header_length(&plain).filter(|&length| length < plain.len());
            if read == 0 || first_record.is_some() {
                return Ok(Head {
                    first_record: first_record.unwrap_or(plain.len()),
                    next_block,
                    plain,
                });
            }
        }
    }

    fn header(&self) -> Result<htsjdk_bam::header::SamHeader, String> {
        let reader =
            htsjdk_bam::reader::BamReader::new(&self.plain).map_err(|e| format!("{e:?}"))?;
        Ok(reader.header.text.clone())
    }

    /// `BamFileIoUtils.blockCopyBamFile` past the termination check and without the header: the
    /// rest of the block the first record starts in is recompressed with the run's setting
    /// (htsjdk-rs's own `block_copy` uses htsjdk's defaults), and every later block is copied
    /// untouched, up to `end`.
    pub(super) fn copy_records(
        &self,
        bam: &mut std::fs::File,
        end: u64,
        compression: (u32, htsjdk_bgzf::Deflater),
        out: &mut impl Write,
    ) -> Result<(), String> {
        let failed = |error: std::io::Error| format!("{error:?}");
        let records = &self.plain[self.first_record..];
        if !records.is_empty() {
            out.write_all(&compress(records, compression)?)
                .map_err(failed)?;
        }
        bam.seek(SeekFrom::Start(self.next_block)).map_err(failed)?;
        let rest = end.saturating_sub(self.next_block);
        std::io::copy(&mut bam.take(rest), out).map_err(failed)?;
        Ok(())
    }
}

/// The length of a BAM header from its first bytes, once they hold all of its lengths.
fn header_length(plain: &[u8]) -> Option<usize> {
    let int = |at: usize| {
        plain
            .get(at..at + 4)
            .map(|b| i32::from_le_bytes(b.try_into().unwrap()).max(0) as usize)
    };
    let mut at = 8 + int(4)?;
    let references = int(at)?;
    at += 4;
    for _ in 0..references {
        at += 4 + int(at)? + 4;
    }
    Some(at)
}
