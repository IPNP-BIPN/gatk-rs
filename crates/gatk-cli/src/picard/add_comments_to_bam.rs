//! `AddCommentsToBam.doWork`, over [`gatk_tools::add_comments_to_bam`].
//!
//! `BamFileIoUtils.reheaderBamFile` asserts the INPUT writable before it copies a block, because
//! the copy is written for the in-place case too: a corpus mounted read-only refuses every BAM.

use gatk_barclay::Parser;
use gatk_engine::bgzf::WriterExt as _;
use gatk_tools::add_comments_to_bam::{add_comments, is_refused_by_name, CommentError};
use gatk_tools::main_entry::{Thrown, PORT_FAILURE};

use super::{absolute, assert_readable, assert_writable, thrown};
use crate::runners::reads_input::{open_reads_against, stringency};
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
    // `getFileHeader`, which validates the header. What is no BAM is refused further down.
    let path = std::path::Path::new(&input);
    let start = gatk_engine::reads::inflated_start(path).unwrap_or_default();
    if start.starts_with(&gatk_tools::read_walker_refusal::BAM_MAGIC) {
        open_reads_against(path, None, stringency(parser))?;
    }
    if comments.iter().any(|comment| comment.contains('\n')) {
        return Err(refuse(CommentError::ContainsNewline));
    }
    // `reheaderBamFile`'s own two assertions, the second of them on the INPUT.
    assert_readable(&input)?;
    assert_writable(&input)?;
    let bam = std::fs::read(&input)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{input}: {error}")))?;
    // The library answers every refusal and the block copy; its two recompressed stretches are
    // htsjdk's defaults, and `reheaderBamFile` writes them with the run's level and deflater.
    add_comments(&bam, &absolute(&input), &comments).map_err(refuse)?;
    let written = reheader(&bam, &comments, output_compression(parser))
        .map_err(|error| Thrown::non_user(PORT_FAILURE, error))?;
    std::fs::write(&output, &written)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{output}: {error}")))?;
    // shortcut: CREATE_MD5_FILE and CREATE_INDEX are only reachable on a writable input, which the
    // read-only corpus never is; the index is the output's whole-file one, named `<output>.bai`.
    if flag(parser, "CREATE_MD5_FILE") {
        std::fs::write(
            format!("{output}.md5"),
            gatk_tools::gather_bam_files::md5_file(&written),
        )
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{output}.md5: {error}")))?;
    }
    if flag(parser, "CREATE_INDEX") && is_coordinate_sorted(&written) {
        if let Ok(bai) = htsjdk_bam::build_index::build_bam_index(&written) {
            std::fs::write(format!("{output}.bai"), bai).map_err(|error| {
                Thrown::non_user(PORT_FAILURE, format!("{output}.bai: {error}"))
            })?;
        }
    }
    Ok(0)
}

/// `BamFileIoUtils.reheaderBamFile`: the new header compressed as the run compresses, then the
/// input's records block-copied.
fn reheader(
    bam: &[u8],
    comments: &[String],
    compression: (u32, htsjdk_bgzf::Deflater),
) -> Result<Vec<u8>, String> {
    let plain = gatk_engine::bgzf::decompress_all(bam).map_err(|e| format!("{e:?}"))?;
    let reader = htsjdk_bam::reader::BamReader::new(&plain).map_err(|e| format!("{e:?}"))?;
    let decoded = gatk_engine::read_validation::decode_header(&reader.header.raw_text, None);
    let (mut header, _) = decoded.map_err(|error| format!("{error:?}"))?;
    for comment in comments {
        header.add_comment(comment);
    }
    let block =
        htsjdk_bam::writer::write_bam_header_block(&header).map_err(|e| format!("{e:?}"))?;
    let header_plain = gatk_engine::bgzf::decompress_all(&block).map_err(|e| format!("{e:?}"))?;
    let mut out = compress(&header_plain, compression)?;
    block_copy(bam, true, false, compression, &mut out)?;
    Ok(out)
}

/// One flushed run of BGZF blocks, compressed with the run's level and deflater.
pub(super) fn compress(
    data: &[u8],
    (level, _): (u32, htsjdk_bgzf::Deflater),
) -> Result<Vec<u8>, String> {
    let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
    std::io::Write::write_all(&mut writer, data).map_err(|e| format!("{e:?}"))?;
    writer
        .into_inner_without_terminator()
        .map_err(|e| format!("{e:?}"))
}

/// `BamFileIoUtils.blockCopyBamFile` past the termination check: without its header, the rest of
/// the block the first record starts in is recompressed with the run's setting (htsjdk-rs's own
/// `block_copy` uses htsjdk's defaults), and every later block is copied untouched.
pub(super) fn block_copy(
    bam: &[u8],
    skip_header: bool,
    skip_terminator: bool,
    compression: (u32, htsjdk_bgzf::Deflater),
    out: &mut impl std::io::Write,
) -> Result<(), String> {
    use std::io::BufRead;
    let written = |result: std::io::Result<()>| result.map_err(|e| format!("{e:?}"));
    let terminated = gatk_engine::bgzf::check_termination(bam)
        == gatk_engine::bgzf::FileTermination::HasTerminatorBlock;
    let end = if terminated && skip_terminator {
        bam.len() - gatk_engine::bgzf::EOF_BLOCK.len()
    } else {
        bam.len()
    };
    if !skip_header {
        return written(out.write_all(&bam[..end]));
    }
    // Blocks are inflated only until the one the first record starts in; a record at a block's
    // very end starts the next one.
    let mut reader = gatk_engine::bgzf::Reader::new(bam);
    let mut plain = Vec::new();
    let mut first_record = None;
    loop {
        let data = reader.fill_buf().map_err(|e| format!("{e:?}"))?.to_vec();
        if data.is_empty() {
            break;
        }
        let start = plain.len();
        plain.extend_from_slice(&data);
        if first_record.is_none() && header_length(&plain).is_some_and(|n| n <= plain.len()) {
            first_record = Some(
                htsjdk_bam::reader::BamReader::new(&plain)
                    .map_err(|e| format!("{e:?}"))?
                    .records_start(),
            );
        }
        if let Some(first) = first_record.filter(|&first| first < plain.len()) {
            written(out.write_all(&compress(&data[first - start..], compression)?))?;
            let copy_from = reader.position() as usize;
            if copy_from < end {
                written(out.write_all(&bam[copy_from..end]))?;
            }
            return Ok(());
        }
        reader.consume(data.len());
    }
    if first_record.is_none() {
        // The header never completed: the reader's own refusal of what there is.
        htsjdk_bam::reader::BamReader::new(&plain).map_err(|e| format!("{e:?}"))?;
    }
    // No record at all: what follows the header is only the terminator, if it is kept.
    if !skip_terminator && terminated {
        written(out.write_all(&gatk_engine::bgzf::EOF_BLOCK))?;
    }
    Ok(())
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
