//! `GatherVcfs.doWork`, over [`gatk_tools::picard_gather_vcfs`].
//!
//! Everything after the dictionary check runs inside a `try` that catches any `RuntimeException`:
//! the tool logs it, deletes the output and returns 1, which GATK turns into status 4. What it
//! logs is a Picard `Log` line, and its timestamp is the run's own.
//!
//! When every input and the output carry a block-compressed extension the records are not read
//! at all: the first file's blocks are copied, each later file's header is cut out of the block it
//! ends in, the rest of that block is recompressed as one new block, and the remaining blocks are
//! copied as they are. No index is written on that path, whatever `CREATE_INDEX` says.

use gatk_barclay::Parser;
use gatk_engine::bgzf::WriterExt as _;
use gatk_tools::main_entry::{Thrown, PORT_FAILURE};
use gatk_tools::picard_gather_vcfs::{
    assert_same_dictionary, checked_order, comparator_of, dictionary, gather, gathered_header,
    Arguments, Failure, Input,
};

use super::{
    absolute, assert_readable, assert_writable, in_turn, read_refusal, thrown, unroll_paths,
    vcf_lines, vcf_prefix, vcf_text, write_vcf, VcfStream,
};
use crate::runners::{argument, arguments, flag, java_path_uri, output_compression, unread_vcf};

pub(super) fn run(parser: &Parser, stderr: &mut String) -> Result<i32, Thrown> {
    stderr.push_str(&log("INFO", "Checking inputs."));
    let paths = unroll_paths(&arguments(parser, "INPUT"))?;
    for path in &paths {
        assert_readable(path)?;
    }
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    assert_writable(&output)?;

    let block_copy = paths.iter().chain(std::iter::once(&output)).all(|path| {
        let lower = path.to_lowercase();
        !lower.ends_with(".bcf")
            && [".gz", ".gzip", ".bgz", ".bgzf"]
                .iter()
                .any(|extension| lower.ends_with(extension))
    });
    let args = Arguments {
        comments: arguments(parser, "COMMENT"),
        create_index: flag(parser, "CREATE_INDEX"),
        reorder_input_by_first_variant: flag(parser, "REORDER_INPUT_BY_FIRST_VARIANT"),
    };
    if !block_copy && streamed(parser, &paths, &output, &args).is_some() {
        return Ok(0);
    }
    // Block copying reads each file's first record, which `VCFFileReader` decodes with the one
    // after it; the records past those are copied as bytes and never decoded.
    let texts = paths.iter().map(|path| match block_copy {
        true => vcf_prefix(path, 2),
        false => vcf_text(path),
    });
    let texts: Vec<String> = match texts.collect::<Result<_, _>>() {
        Ok(texts) => texts,
        // Read inside the `try`, unless it is a header, or the port's own refusal.
        Err(error)
            if error.exception == gatk_engine::java_exception::PORT_LIMITATION
                || (error.message.as_deref())
                    .is_some_and(|message| message.starts_with("Unable to parse header")) =>
        {
            return Err(error)
        }
        Err(error) => {
            stderr.push_str(&problem(error));
            return Ok(1);
        }
    };
    let inputs: Vec<Input> = paths
        .iter()
        .zip(&texts)
        .map(|(path, text)| Input { path, text })
        .collect();

    // The first header is read before the `try`.
    let header = &texts[0][..crate::vcf_stream::header_end(&texts[0]).unwrap_or(texts[0].len())];
    gatk_engine::feature_reader::read_vcf(header)
        .map_err(|failure| unread_vcf(&java_path_uri(&paths[0]), header, failure))?;

    let gathered = if block_copy {
        checked_order(&inputs, &args).and_then(|order| {
            block_copied(parser, &order, &output).map_err(|error| Failure::Exit {
                class: error.exception.to_string(),
                message: error.message.unwrap_or_default(),
            })
        })
    } else {
        gather(&inputs, &args).and_then(|text| {
            write_vcf(parser, &output, &text, flag(parser, "CREATE_INDEX")).map_err(|error| {
                Failure::Exit {
                    class: error.exception.to_string(),
                    message: error.message.unwrap_or_default(),
                }
            })
        })
    };
    match gathered {
        Ok(()) => Ok(0),
        // The dictionary check before the `try`, and an `AssertionError`, which is no
        // `RuntimeException` and escapes it.
        Err(Failure::Thrown { class, message }) => {
            if class == "java.lang.AssertionError" {
                // `log.error("File #1: ...")` and `"File #2: ..."` before the rethrow.
                // shortcut: the culprit is looked for in the order given, which is the gathered
                // order unless REORDER_INPUT_BY_FIRST_VARIANT moved the files.
                let headers: Vec<_> = texts
                    .iter()
                    .map(|text| {
                        gatk_engine::feature_reader::read_vcf(text)
                            .ok()
                            .map(|file| file.header)
                    })
                    .collect();
                let first = headers[0].as_ref().and_then(dictionary);
                let culprit = headers.iter().position(|header| {
                    match (&first, header.as_ref().and_then(dictionary)) {
                        (Some(first), Some(found)) => {
                            assert_same_dictionary(first, &found).is_err()
                        }
                        _ => false,
                    }
                });
                stderr.push_str(&log("ERROR", &format!("File #1: {}", paths[0])));
                if let Some(culprit) = culprit {
                    stderr.push_str(&log("ERROR", &format!("File #2: {}", paths[culprit])));
                }
            }
            Err(thrown(&class, message))
        }
        Err(Failure::Exit { class, message }) => {
            let refusal = read_refusal(&paths, thrown(&class, message));
            stderr.push_str(&problem(refusal));
            let _ = std::fs::remove_file(&output);
            Ok(1)
        }
    }
}

/// What the tool logs of an exception before it ends with a code of its own.
fn problem(refusal: Thrown) -> String {
    let message = refusal.message.unwrap_or_default();
    log(
        "ERROR",
        &format!(
            "There was a problem with gathering the INPUT.{}: {message}",
            refusal.exception
        ),
    )
}

/// The conventional gathering, a record at a time. `None` on any refusal, having written nothing, so
/// the run above refuses in its own words and order.
fn streamed(parser: &Parser, paths: &[String], output: &str, args: &Arguments) -> Option<()> {
    // Each input is opened twice.
    let plain = |path: &String| {
        !crate::bcf::is_bcf(path) && std::fs::metadata(path).is_ok_and(|file| file.is_file())
    };
    if !paths.iter().all(plain) {
        return None;
    }
    let texts: Vec<String> = (paths.iter())
        .map(|path| vcf_prefix(path, 2).ok())
        .collect::<Option<_>>()?;
    let inputs: Vec<Input> = (paths.iter().zip(&texts))
        .map(|(path, text)| Input { path, text })
        .collect();
    let order = checked_order(&inputs, args).ok()?;
    let (text, _) = vcf_lines(&order[0])?.read_header().ok()?;
    let first = gatk_engine::feature_reader::read_vcf(&text).ok()?;
    let header = gathered_header(first.header, args);
    let comparator = comparator_of(&header);
    let mut out = VcfStream::create(parser, output, &header, args.create_index, None)?;
    in_turn(
        &order,
        |next, last| comparator.compare(next, last).is_ok_and(|order| order > 0),
        |record| out.write(record),
    )?;
    out.finish(parser)
}

fn log(level: &str, message: &str) -> String {
    super::log_line(level, "GatherVcfs", message)
}

/// `gatherWithBlockCopying`, into a scratch file put in place at the end, so a refusal leaves none.
/// An output that cannot be written is refused after the inputs.
fn block_copied(parser: &Parser, paths: &[String], output: &str) -> Result<(), Thrown> {
    let failed =
        |error: std::io::Error| Thrown::non_user(PORT_FAILURE, format!("{output}: {error}"));
    let output = std::path::Path::new(output);
    let (scratch, file) = match gatk_tools::output_file::Scratch::create(output) {
        Ok(made) => made,
        Err(error) => {
            gather_blocks(parser, paths, &mut std::io::sink())?;
            return Err(failed(error));
        }
    };
    let mut out = std::io::BufWriter::new(file);
    gather_blocks(parser, paths, &mut out)?;
    out.into_inner()
        .map_err(|error| failed(error.into_error()))?;
    scratch.put_in_place(output).map_err(failed)
}

/// The gathered bytes into `out`, each input read a block at a time.
fn gather_blocks(
    parser: &Parser,
    paths: &[String],
    out: &mut dyn std::io::Write,
) -> Result<(), Thrown> {
    use gatk_engine::bgzf::FileTermination;
    use gatk_tools::check_terminator_block::check;
    use std::io::{Read, Seek};

    let unreadable = |path: &str, error: std::io::Error| {
        Thrown::non_user(PORT_FAILURE, format!("{path}: {error}"))
    };
    let unwritable = |error: std::io::Error| Thrown::non_user(PORT_FAILURE, format!("{error}"));
    for (index, path) in paths.iter().enumerate() {
        let mut file = std::fs::File::open(path).map_err(|error| unreadable(path, error))?;
        let length = file
            .metadata()
            .map_err(|error| unreadable(path, error))?
            .len() as usize;
        let end_bytes = super::last_block_bytes(&mut file)
            .and_then(|bytes| file.seek(std::io::SeekFrom::Start(0)).map(|_| bytes))
            .map_err(|error| unreadable(path, error))?;
        let (termination, _) = check(&end_bytes);
        if termination == FileTermination::Defective {
            return Err(thrown(
                "picard.PicardException",
                format!(
                    "{} does not have a valid GZIP block at the end of the file.",
                    absolute(path)
                ),
            ));
        }
        let mut file = std::io::BufReader::new(file);
        let mut position = 0;
        if index > 0 {
            let mut last_byte_newline = true;
            let mut block = Vec::new();
            while let Some(size) = next_block(&mut file, position, length, &mut block)
                .map_err(|error| unreadable(path, error))?
            {
                let block = gatk_engine::bgzf::decompress_all(&block)
                    .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}")))?;
                position += size;
                if block.is_empty() {
                    break;
                }
                let mut first_record = None;
                for (at, &byte) in block.iter().enumerate() {
                    let newline = byte == b'\n' || byte == b'\r';
                    if last_byte_newline && !newline && byte != b'#' {
                        first_record = Some(at);
                        break;
                    }
                    last_byte_newline = newline;
                }
                if let Some(at) = first_record {
                    // `new BlockCompressedOutputStream(out, null)`, written and flushed, never
                    // closed: the default level and deflater, and no terminator.
                    let (level, _) = output_compression(parser);
                    let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
                    std::io::Write::write_all(&mut writer, &block[at..]).map_err(unwritable)?;
                    out.write_all(&writer.into_inner_without_terminator().map_err(unwritable)?)
                        .map_err(unwritable)?;
                    break;
                }
            }
        }
        let skip = if termination == FileTermination::HasTerminatorBlock {
            gatk_engine::bgzf::EOF_BLOCK.len()
        } else {
            0
        };
        let end = length.saturating_sub(skip);
        if position < end {
            let copied = std::io::copy(&mut (&mut file).take((end - position) as u64), out)
                .map_err(unwritable)?;
            if copied != (end - position) as u64 {
                return Err(unreadable(
                    path,
                    std::io::Error::from(std::io::ErrorKind::UnexpectedEof),
                ));
            }
        }
    }
    out.write_all(&gatk_engine::bgzf::EOF_BLOCK)
        .map_err(unwritable)
}

/// The BGZF block at `at` of a file `length` bytes long into `block`, and its length, by its
/// `BSIZE`: `None` when the file has no whole block there, which leaves the reader at `at`.
fn next_block(
    file: &mut std::io::BufReader<std::fs::File>,
    at: usize,
    length: usize,
    block: &mut Vec<u8>,
) -> std::io::Result<Option<usize>> {
    if at + 18 > length {
        return Ok(None);
    }
    block.resize(18, 0);
    std::io::Read::read_exact(file, block)?;
    let size = usize::from(u16::from_le_bytes([block[16], block[17]])) + 1;
    if at + size > length {
        file.seek_relative(-18)?;
        return Ok(None);
    }
    block.resize(size, 0);
    std::io::Read::read_exact(file, &mut block[18..])?;
    Ok(Some(size))
}
