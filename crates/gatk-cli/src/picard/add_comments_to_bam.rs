//! `AddCommentsToBam.doWork`, over [`gatk_tools::add_comments_to_bam`].
//!
//! `BamFileIoUtils.reheaderBamFile` asserts the INPUT writable before it copies a block, because
//! the copy is written for the in-place case too: a corpus mounted read-only refuses every BAM.

use std::io::{Read, Seek, SeekFrom, Write};

use gatk_barclay::Parser;
use gatk_engine::bgzf::{check_termination, FileTermination, WriterExt as _};
use gatk_tools::add_comments_to_bam::{is_refused_by_name, CommentError};
use gatk_tools::main_entry::{Thrown, PORT_FAILURE};
use gatk_tools::read_walker_refusal::RUNTIME_EOF;

use super::{absolute, assert_readable, assert_writable, thrown};
use crate::runners::reads_input::{open_reads_against, stringency};
use crate::runners::{
    argument, arguments, damaged_reads, flag, is_coordinate_sorted, output_compression,
    reads_traversal_error,
};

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
    // `getFileHeader`, which validates the header. What is no BAM is refused further down.
    let path = std::path::Path::new(&input);
    let start = match gatk_engine::reads::inflated_start(path) {
        Ok(start) => start,
        Err(_) => damaged_reads(&input).map_or(Ok(Vec::new()), Err)?,
    };
    if start.starts_with(&gatk_tools::read_walker_refusal::BAM_MAGIC) {
        open_reads_against(path, None, stringency(parser))?;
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
    // Before the output is touched, which may be the input.
    let head = Head::read(&input)?;
    // In place, the open file outlives its name, which the output then takes.
    if std::fs::canonicalize(&input).ok() == std::fs::canonicalize(&output).ok() {
        std::fs::remove_file(&output).map_err(|error| failed(&output, error))?;
    }
    let mut out = std::io::BufWriter::new(
        std::fs::File::create(&output).map_err(|error| failed(&output, error))?,
    );
    let compression = output_compression(parser);
    reheader(head, &mut bam, end, &comments, compression, &mut out)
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
    mut head: Head,
    bam: &mut std::fs::File,
    end: u64,
    comments: &[String],
    compression: (u32, htsjdk_bgzf::Deflater),
    out: &mut impl Write,
) -> Result<(), String> {
    for comment in comments {
        head.header.add_comment(comment);
    }
    let block =
        htsjdk_bam::writer::write_bam_header_block(&head.header).map_err(|e| format!("{e}"))?;
    let header_plain = gatk_engine::bgzf::decompress_all(&block).map_err(|e| format!("{e}"))?;
    out.write_all(&compress(&header_plain, compression)?)
        .map_err(|e| format!("{e}"))?;
    head.copy_records(bam, end, compression, out)
}

/// One flushed run of BGZF blocks, compressed with the run's level and deflater.
pub(super) fn compress(
    data: &[u8],
    (level, _): (u32, htsjdk_bgzf::Deflater),
) -> Result<Vec<u8>, String> {
    let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
    writer.write_all(data).map_err(|e| format!("{e}"))?;
    writer
        .into_inner_without_terminator()
        .map_err(|e| format!("{e}"))
}

/// The start of a BAM: its header, and what the block its first record starts in holds past it.
pub(super) struct Head {
    header: htsjdk_bam::header::SamHeader,
    /// Inflated; empty when there is no record.
    records: Vec<u8>,
    /// Where the next block is in the file.
    next_block: u64,
}

impl Head {
    /// Refuses what has no whole header in the words of `findVirtualOffsetOfFirstRecordInBam`, so
    /// that it is never taken for a BAM without records.
    pub(super) fn read(path: &str) -> Result<Head, Thrown> {
        use gatk_engine::reads::{bam_header, ReadsError};
        // Read there without a word on what is wrong with it.
        let (header, _, first_record) =
            bam_header(std::path::Path::new(path)).map_err(|error| match error {
                // Its `catch` of an `IOException`.
                ReadsError::Thrown {
                    class: class @ "java.io.IOException",
                    message,
                } => thrown(RUNTIME_EOF, format!("{class}: {message}")),
                error => reads_traversal_error(error),
            })?;
        let failed = |error: String| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}"));
        let bam = std::fs::File::open(path).map_err(|error| failed(error.to_string()))?;
        let mut blocks = htsjdk_bgzf::BgzfReader::new(std::io::BufReader::new(bam));
        let (mut inflated, mut records, mut next_block) = (0, Vec::new(), 0);
        // A header that fills its block leaves the first record to the next one.
        while inflated <= first_record {
            let Some(block) = blocks.next_block().map_err(|e| failed(format!("{e}")))? else {
                break;
            };
            // The terminator, which is still to be copied.
            if block.data.is_empty() {
                continue;
            }
            next_block = block.block_address + block.block_compressed_size as u64;
            let header = (first_record - inflated).min(block.data.len());
            inflated += block.data.len();
            records = block.data[header..].to_vec();
        }
        Ok(Head {
            header,
            records,
            next_block,
        })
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
        let failed = |error: std::io::Error| format!("{error}");
        if !self.records.is_empty() {
            out.write_all(&compress(&self.records, compression)?)
                .map_err(failed)?;
        }
        bam.seek(SeekFrom::Start(self.next_block)).map_err(failed)?;
        let rest = end.saturating_sub(self.next_block);
        std::io::copy(&mut bam.take(rest), out).map_err(failed)?;
        Ok(())
    }
}
