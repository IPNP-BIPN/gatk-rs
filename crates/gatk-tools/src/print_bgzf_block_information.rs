//! `PrintBGZFBlockInformation`, ported from
//! `org.broadinstitute.hellbender.tools.PrintBGZFBlockInformation` (GATK 4.6.2.0).
//!
//! A bgzf file walked block by block. The tool reads the framing itself, adapted from
//! `BlockCompressedInputStream` rather than using it, so nothing here decompresses anything: the
//! report is offsets, sizes and the terminator check.
//!
//! # A premature terminator is reported twice, and always one block late
//!
//! ```java
//! if ( previousBlockInfo != null && previousBlockInfo.uncompressedSize == 0 ) {
//!     nonFinalTerminatorBlockIndices.add(blockNumber - 1);
//! ```
//!
//! The check fires while printing the block AFTER the terminator, so the banner is printed above
//! that block and names `blockNumber - 1`, which is the terminator's own number. The same numbers
//! come back at the end joined with a comma and no space.
//!
//! # The first line names the file and every refusal names the path
//!
//! `bgzfPath.getFileName()` reaches the report, while the `UserException`s carry the whole path,
//! which is why [`report`] takes the name and [`Refusal`] takes the path.

use gatk_engine::bgzf::EOF_BLOCK as EMPTY_GZIP_BLOCK;
use std::io::{self, BufRead, Write};

/// `BlockCompressedStreamConstants.BLOCK_HEADER_LENGTH` and `MAX_COMPRESSED_BLOCK_SIZE`, which the
/// tool's own parser reads blocks by (SAM spec 4.1).
const BLOCK_HEADER_LENGTH: usize = 18;
const MAX_COMPRESSED_BLOCK_SIZE: usize = 1 << 16;

/// One block, as the tool's own parser reads it.
struct Block {
    /// The framed length, `BSIZE + 1`.
    compressed_size: usize,
    /// The `ISIZE` trailer, which a terminator block leaves at 0.
    uncompressed_size: i32,
}

/// What the run refuses, all of them `UserException.CouldNotReadInputFile`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// `onStartup`, before anything is opened.
    DoesNotExist { path: String },
    /// `IOUtil.isBlockCompressed` said no, which a regular gzip and a plain file both earn.
    NotBlockCompressed { path: String },
    /// The parser ran out of file inside a block.
    PrematureEndOfFile { path: String },
    /// A header that is present but too short.
    IncorrectHeaderSize { path: String },
    /// A BSIZE that cannot be a block.
    UnexpectedBlockLength { length: usize, path: String },
}

impl Refusal {
    pub fn java_class(&self) -> &str {
        "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile"
    }

    pub fn message(&self) -> String {
        match self {
            Refusal::DoesNotExist { path } => format!("File {path} does not exist"),
            Refusal::NotBlockCompressed { path } => format!(
                "Couldn't read file file://{path}. Error was: File is not a valid BGZF file. Could \
                 be a regular GZIP file, or some other non-BGZF format."
            ),
            Refusal::PrematureEndOfFile { path } => format!(
                "Couldn't read file. Error was: Error while parsing BGZF file. with exception: \
                 Premature end of file: {path}"
            ),
            Refusal::IncorrectHeaderSize { path } => format!(
                "Couldn't read file. Error was: Error while parsing BGZF file. with exception: \
                 Incorrect header size for file: {path}"
            ),
            Refusal::UnexpectedBlockLength { length, path } => format!(
                "Couldn't read file. Error was: Error while parsing BGZF file. with exception: \
                 Unexpected compressed block length: {length} for {path}"
            ),
        }
    }
}

/// `IOUtil.isBlockCompressed`, which is the startup check: a gzip whose extra field carries the
/// `BC` subfield of length 2.
pub fn is_block_compressed(file: &[u8]) -> bool {
    if file.len() < 18 {
        return false;
    }
    if file[0] != 31 || file[1] != 139 || file[2] != 8 || file[3] & 4 == 0 {
        return false;
    }
    let extra_length = u16::from_le_bytes([file[10], file[11]]) as usize;
    if extra_length < 6 || 12 + extra_length > file.len() {
        return false;
    }
    // Walk the extra subfields looking for `BC` with a payload of two bytes.
    let mut position = 12;
    let end = 12 + extra_length;
    while position + 4 <= end {
        let id = (file[position], file[position + 1]);
        let payload = u16::from_le_bytes([file[position + 2], file[position + 3]]) as usize;
        if id == (b'B', b'C') && payload == 2 {
            return true;
        }
        position += 4 + payload;
    }
    false
}

/// `readBytes`: `into` filled as far as the file goes, and how far that was.
fn read_up_to(file: &mut dyn BufRead, into: &mut [u8]) -> io::Result<usize> {
    let mut filled = 0;
    while filled < into.len() {
        match file.read(&mut into[filled..]) {
            Ok(0) => break,
            Ok(read) => filled += read,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(filled)
}

/// `processNextBlock`: the next block's frame, `None` at the end of the file, or the refusal the
/// walk earned. `block` is room for one.
fn next_block(
    file: &mut dyn BufRead,
    path: &str,
    block: &mut [u8; MAX_COMPRESSED_BLOCK_SIZE],
) -> io::Result<Result<Option<Block>, Refusal>> {
    let path = || path.to_string();
    match read_up_to(file, &mut block[..BLOCK_HEADER_LENGTH])? {
        0 => return Ok(Ok(None)),
        BLOCK_HEADER_LENGTH => {}
        // Something short of a header, which is not EOF.
        _ => return Ok(Err(Refusal::IncorrectHeaderSize { path: path() })),
    }
    let length = u16::from_le_bytes([block[16], block[17]]) as usize + 1;
    if length < BLOCK_HEADER_LENGTH {
        return Ok(Err(Refusal::UnexpectedBlockLength {
            length,
            path: path(),
        }));
    }
    let body = &mut block[BLOCK_HEADER_LENGTH..length];
    if read_up_to(file, body)? < body.len() {
        return Ok(Err(Refusal::PrematureEndOfFile { path: path() }));
    }
    let trailer = block[..length].last_chunk().expect("a header's length");
    Ok(Ok(Some(Block {
        compressed_size: length,
        uncompressed_size: i32::from_le_bytes(*trailer),
    })))
}

/// `doWork()`: the whole report, written as the blocks are read, given the file's own name as the
/// first line quotes it. A refusal comes after the blocks already printed, and those stay.
pub fn report(
    file: &mut dyn BufRead,
    file_name: &str,
    path: &str,
    out: &mut dyn Write,
) -> io::Result<Option<Refusal>> {
    writeln!(out, "BGZF block information for file: {file_name}\n")?;
    // `doWork` asks `BlockCompressedInputStream.isValidFile` BEFORE it walks anything, so a file
    // that is not block compressed is refused for what it is rather than for how its first bytes
    // frame: a long plain file has enough bytes for a header and frames as a premature end, which
    // is the refusal the walk earns and not the one the tool gives.
    if !is_block_compressed(file.fill_buf()?) {
        return Ok(Some(Refusal::NotBlockCompressed {
            path: path.to_string(),
        }));
    }

    let mut room = Box::new([0u8; MAX_COMPRESSED_BLOCK_SIZE]);
    let mut premature: Vec<String> = Vec::new();
    let mut last_was_empty = false;
    let mut number = 0;
    let mut offset = 0;
    loop {
        let block = match next_block(file, path, &mut room)? {
            Ok(Some(block)) => block,
            Ok(None) => break,
            // A run that failed mid-file never reaches the banners: the exception leaves doWork.
            Err(refusal) => return Ok(Some(refusal)),
        };
        // The check runs while printing the block AFTER the terminator, and names that one's
        // predecessor.
        if last_was_empty {
            premature.push(number.to_string());
            out.write_all(b"*******************************************************\n")?;
            out.write_all(b"ERROR: Premature BGZF 0-byte terminator block was found\n")?;
            writeln!(out, "at block number: {number}")?;
            out.write_all(b"*******************************************************\n\n")?;
        }
        number += 1;
        writeln!(out, "Block #{number} at file offset {offset}")?;
        writeln!(out, "\t- compressed size: {}", block.compressed_size)?;
        writeln!(out, "\t- uncompressed size: {}\n", block.uncompressed_size)?;
        last_was_empty = block.uncompressed_size == 0;
        offset += block.compressed_size as u64;
    }

    if last_was_empty {
        let stars = "*".repeat(75);
        writeln!(
            out,
            "{stars}\nFinal BGZF 0-byte terminator block FOUND as expected at block number \
             {number}\n{stars}\n"
        )?;
    } else {
        let stars = "*".repeat(54);
        writeln!(
            out,
            "{stars}\nERROR: Final BGZF 0-byte terminator block was MISSING!\n{stars}\n"
        )?;
    }
    if !premature.is_empty() {
        let stars = "*".repeat(59);
        writeln!(
            out,
            "{stars}\nERROR: Premature BGZF 0-byte terminator block(s) were found\n\
             at block number(s): {}\n{stars}\n",
            premature.join(",")
        )?;
    }
    Ok(None)
}

/// The terminator block's own length, which the report prints as a compressed size of 28.
pub const TERMINATOR_LENGTH: usize = EMPTY_GZIP_BLOCK.len();
