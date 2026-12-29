//! What htsjdk says of a block compressed file that is cut or altered.
//!
//! A feature file has two readers. With a tabix index beside it, `TabixFeatureReader` goes through
//! `BlockCompressedInputStream`, which asks each block for its size. Without one,
//! `TribbleIndexedFeatureReader` goes through Java's `GZIPInputStream`, which does not know of
//! blocks, checks the CRC, and takes a member it cannot read for the end of the file.
//!
//! The port reads both with readers of its own, whose errors do not say all of that, so a file they
//! refuse is walked again here, on the way to a refusal only.

use std::io::Read as _;
use std::path::Path;

use crate::java_exception::PORT_LIMITATION;

const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
const SAM_FORMAT: &str = "htsjdk.samtools.SAMFormatException";

/// The length of a block's header, and of the CRC and the size after its data.
const HEADER: usize = 18;
const FOOTER: usize = 8;

/// `PositionalBufferedStream`'s buffer, filled before the header is looked at.
pub const FIRST_FILL: usize = 512_000;

/// Where a file stops being readable, and what is thrown there.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Damage {
    /// How many inflated bytes come before it.
    pub inflated: usize,
    pub class: &'static str,
    pub message: String,
}

/// What a feature file's reader throws.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// As the reader opens the file, `Unable to parse header with error: ` and this.
    Opening(String),
    /// As it reads the records.
    Reading {
        class: &'static str,
        message: String,
    },
    /// The member at this byte is no gzip member: Java takes it for the end of the file, and says
    /// nothing of what follows.
    Lost(usize),
}

/// The size a block's header declares.
fn block_size(header: &[u8]) -> usize {
    usize::from(u16::from_le_bytes([header[16], header[17]])) + 1
}

/// What `BlockCompressedInputStream` reads of the file that it names `name`, and the first block it
/// refuses.
pub fn of_blocks(bytes: &[u8], name: &str) -> (Vec<u8>, Option<Damage>) {
    let (mut at, mut text) = (0, Vec::new());
    while at < bytes.len() {
        match block(&bytes[at..], name) {
            Ok((size, data)) => {
                at += size;
                text.extend_from_slice(&data);
            }
            Err((class, message)) => {
                let damage = Damage {
                    inflated: text.len(),
                    class,
                    message,
                };
                return (text, Some(damage));
            }
        }
    }
    (text, None)
}

/// What `BlockGunzipper` throws on a block whose `size` leaves its data no byte.
fn without_data(size: usize) -> Option<(&'static str, &'static str)> {
    const WHOLE: usize = HEADER + FOOTER;
    match size {
        HEADER..WHOLE => Some((
            "java.lang.ArrayIndexOutOfBoundsException",
            "Length value is less than zero",
        )),
        WHOLE => Some(("java.lang.NullPointerException", "Input buffer is null")),
        _ => None,
    }
}

/// The block that `bytes` start with: its size, and what it holds.
pub(crate) fn block(bytes: &[u8], name: &str) -> Result<(usize, Vec<u8>), (&'static str, String)> {
    let io = |what: String| (RUNTIME_IO, format!("java.io.IOException: {what}"));
    if bytes.len() < HEADER {
        return Err(io(format!("Incorrect header size for file: {name}")));
    }
    let size = block_size(bytes);
    if size < HEADER {
        let what = format!("Unexpected compressed block length: {size} for {name}");
        return Err(io(what));
    }
    let block = bytes.get(..size).ok_or_else(|| {
        let class = "htsjdk.samtools.FileTruncatedException";
        (class, format!("Premature end of file: {name}"))
    })?;
    let declared = i32::from_le_bytes(block[size - 4..].try_into().expect("four bytes"));
    if declared < 0 {
        let message = format!("{name} has invalid uncompressedLength: {declared}");
        return Err((RUNTIME_IO, message));
    }
    if block[..4] != [31, 139, 8, 4] || block[10..16] != [6, 0, b'B', b'C', 2, 0] {
        return Err((SAM_FORMAT, "Invalid GZIP header".to_string()));
    }
    if let Some((class, message)) = without_data(size) {
        return Err((class, message.to_string()));
    }
    let data = &block[HEADER..size - FOOTER];
    let mut out = vec![0; declared as usize];
    let mut inflater = flate2::Decompress::new(false);
    let ended = inflater.decompress(data, &mut out, flate2::FlushDecompress::Finish);
    let whole = inflater.total_out() == declared as u64;
    if whole && matches!(ended, Ok(flate2::Status::StreamEnd)) {
        return Ok((size, out));
    }
    match crate::igzip_refusal::walk(data) {
        Err(words) => Err(("java.lang.RuntimeException", words.to_string())),
        Ok(written) if written < declared as usize => {
            Err((SAM_FORMAT, "Did not inflate expected amount".to_string()))
        }
        // igzip stops once it has what the block declares.
        Ok(_) if whole => Ok((size, out)),
        Ok(_) => Err((
            PORT_LIMITATION,
            format!("{name} has a damaged block that igzip reads and zlib refuses"),
        )),
    }
}

/// What `GZIPInputStream` reads of a file, and what stops it before the end.
pub(crate) fn gunzip(bytes: &[u8]) -> (Vec<u8>, Option<Refusal>) {
    let eof = "java.io.EOFException";
    let mut text = Vec::new();
    let stopped = |cause: String| {
        Some(Refusal::Reading {
            class: RUNTIME_IO,
            message: cause,
        })
    };
    let mut at = 0;
    loop {
        let Some(header) = member_header(&bytes[at..]) else {
            // The constructor reads the first header, and its exception's message stands alone.
            let refusal = match (at, bytes.len()) {
                (0, 0 | 1) => Refusal::Opening("null".to_string()),
                (0, _) if bytes[..2] != [31, 139] => {
                    Refusal::Opening("Not in GZIP format".to_string())
                }
                (0, _) => Refusal::Opening("null".to_string()),
                // A tail of zeros is padding.
                _ if bytes[at..].iter().all(|&byte| byte == 0) => return (text, None),
                _ => Refusal::Lost(at),
            };
            return (text, Some(refusal));
        };
        at += header;
        let mut inflater = flate2::Decompress::new(false);
        let mut crc = flate2::Crc::new();
        loop {
            let from = text.len();
            text.reserve(1 << 16);
            let before = inflater.total_in();
            let flush = flate2::FlushDecompress::None;
            let status = inflater.decompress_vec(&bytes[at..], &mut text, flush);
            let read = (inflater.total_in() - before) as usize;
            at += read;
            crc.update(&text[from..]);
            match status {
                Err(error) => {
                    let why = error.message().unwrap_or("Invalid ZLIB data format");
                    let cause = format!("java.util.zip.ZipException: {why}");
                    return (text, stopped(cause));
                }
                Ok(flate2::Status::StreamEnd) => break,
                Ok(_) if read == 0 && text.len() == from => {
                    let cause = format!("{eof}: Unexpected end of ZLIB input stream");
                    return (text, stopped(cause));
                }
                Ok(_) => {}
            }
        }
        let Some(footer) = bytes.get(at..at + FOOTER) else {
            return (text, stopped(eof.to_string()));
        };
        let own = [crc.sum().to_le_bytes(), crc.amount().to_le_bytes()].concat();
        if footer != own {
            let cause = "java.util.zip.ZipException: Corrupt GZIP trailer";
            return (text, stopped(cause.to_string()));
        }
        at += FOOTER;
        if at == bytes.len() {
            return (text, None);
        }
    }
}

/// The length of the gzip header `bytes` start with, `None` where Java's `readHeader` throws.
fn member_header(bytes: &[u8]) -> Option<usize> {
    let fixed = bytes.get(..10)?;
    if fixed[..3] != [31, 139, 8] {
        return None;
    }
    let (flags, mut at) = (fixed[3], 10);
    if flags & 4 != 0 {
        let length = bytes.get(at..at + 2)?;
        at += 2 + usize::from(u16::from_le_bytes([length[0], length[1]]));
    }
    for flag in [8, 16] {
        if flags & flag != 0 {
            at += bytes.get(at..)?.iter().position(|&byte| byte == 0)? + 1;
        }
    }
    if flags & 2 != 0 {
        let mut crc = flate2::Crc::new();
        crc.update(bytes.get(..at)?);
        if bytes.get(at..at + 2)? != &crc.sum().to_le_bytes()[..2] {
            return None;
        }
        at += 2;
    }
    (at <= bytes.len()).then_some(at)
}

/// Whether the CRC each block of `bytes` ends with is that of its part of `inflated`, what the
/// blocks hold.
pub fn crcs_match(bytes: &[u8], inflated: &[u8]) -> bool {
    let (mut at, mut from) = (0, 0);
    while let Some(header) = bytes.get(at..at + HEADER) {
        let end = at + block_size(header);
        let Some(footer) = bytes
            .get(end - FOOTER.min(end)..end)
            .filter(|foot| foot.len() == 8)
        else {
            return false;
        };
        let (sum, length) = footer.split_at(4);
        let number = |four: &[u8]| u32::from_le_bytes(four.try_into().expect("four bytes"));
        let Some(data) = inflated.get(from..from + number(length) as usize) else {
            return false;
        };
        let mut crc = flate2::Crc::new();
        crc.update(data);
        if crc.sum() != number(sum) {
            return false;
        }
        at = end;
        from += data.len();
    }
    true
}

/// The start of what a feature file holds, as `GZIPInputStream` gives it to the codecs that are asked
/// whether the file is theirs.
pub fn probed(bytes: &[u8]) -> Vec<u8> {
    gunzip(bytes).0
}

/// Whether the reader of a text codec ends on the file at `path` as it opens it: it reads the first
/// 8,192 characters before it looks for a header.
// shortcut: a longer header damaged past them is not seen here, and the file is refused for its
// missing index instead; upgrade if a golden holds one.
pub fn ends_as_it_opens(path: &Path) -> bool {
    let mut start = Vec::new();
    let read =
        std::fs::File::open(path).and_then(|file| file.take(1 << 16).read_to_end(&mut start));
    let (text, stopped) = gunzip(&start);
    let ends = stopped.is_some_and(|refusal| !matches!(refusal, Refusal::Lost(_)));
    read.is_err() || ends && text.len() < 8192
}

/// The text of the feature file at `path`, whose bytes are blocks: refused where its own reader in
/// htsjdk refuses it, for a reason that [`feature_text`] then finds.
pub fn inflated(path: &str, bytes: &[u8]) -> std::io::Result<Vec<u8>> {
    let text = crate::bgzf::decompress_all(bytes)?;
    if !has_tabix(path) && !crcs_match(bytes, &text) {
        return Err(std::io::ErrorKind::InvalidData.into());
    }
    Ok(text)
}

/// [`inflated`] a block at a time.
pub fn reader<R: std::io::Read>(path: &str, file: R) -> htsjdk_bgzf::read::BgzfReader<Blocks<R>> {
    let mut reader = htsjdk_bgzf::read::BgzfReader::new(Blocks::new(file));
    reader.set_check_crcs(!has_tabix(path));
    reader
}

/// A file of blocks, refused at one too short to hold any data: htsjdk throws there, where the reader
/// of the htsjdk-rs pin panics below `HEADER + FOOTER` bytes, and takes that many for an empty block.
// shortcut: goes with the pin bump that brings the two checks to `BgzfReader`.
pub struct Blocks<R> {
    inner: R,
    /// How far in its block the file is, the low byte of the block's size, and that size once read.
    at: usize,
    low: u8,
    size: usize,
    refused: bool,
}

impl<R> Blocks<R> {
    pub fn new(inner: R) -> Self {
        Blocks {
            inner,
            at: 0,
            low: 0,
            size: 0,
            refused: false,
        }
    }
}

impl<R: std::io::Read> std::io::Read for Blocks<R> {
    fn read(&mut self, into: &mut [u8]) -> std::io::Result<usize> {
        let read = match self.refused {
            true => 0,
            false => self.inner.read(into)?,
        };
        let mut left = &into[..read];
        while let Some(&byte) = left.first() {
            let passed = match self.at {
                0..HEADER => 1,
                _ => left.len().min(self.size - self.at),
            };
            match self.at {
                16 => self.low = byte,
                17 => {
                    self.size = usize::from(u16::from_le_bytes([self.low, byte])) + 1;
                    self.refused = without_data(self.size).is_some();
                }
                _ => {}
            }
            self.at += passed;
            left = &left[passed..];
            if self.at >= HEADER && self.at >= self.size {
                self.at = 0;
            }
            if self.refused {
                break;
            }
        }
        match self.refused {
            true => Err(std::io::ErrorKind::InvalidData.into()),
            false => Ok(read),
        }
    }
}

/// To the start of a block, which is where `BgzfReader` seeks.
impl<R: std::io::Seek> std::io::Seek for Blocks<R> {
    fn seek(&mut self, to: std::io::SeekFrom) -> std::io::Result<u64> {
        (self.at, self.refused) = (0, false);
        self.inner.seek(to)
    }
}

/// Whether the reader of the feature file at `path` is the one of a tabix index.
pub fn has_tabix(path: &str) -> bool {
    Path::new(&format!("{path}.tbi")).exists()
}

/// The text of the feature file `bytes`, read at `path` and named for a block compressed one, as
/// htsjdk's own reader of it goes through it: for a file that the port's readers refuse.
pub fn feature_text(path: &str, bytes: &[u8]) -> Result<Vec<u8>, Refusal> {
    if has_tabix(path) {
        let absolute = std::path::absolute(path).unwrap_or_else(|_| path.into());
        return match of_blocks(bytes, &absolute.display().to_string()) {
            (_, Some(damage)) if damage.inflated < FIRST_FILL => {
                Err(Refusal::Opening(damage.message))
            }
            (_, Some(Damage { class, message, .. })) => Err(Refusal::Reading { class, message }),
            (text, None) => Ok(text),
        };
    }
    match gunzip(bytes) {
        (text, None) => Ok(text),
        // The header is read a piece at a time, so only what comes before its end is in its way.
        (text, Some(Refusal::Reading { message, .. })) if !has_header(&text) => {
            Err(Refusal::Opening(message))
        }
        (_, Some(refusal)) => Err(refusal),
    }
}

/// Whether the text holds a line past those that start with `##`.
fn has_header(text: &[u8]) -> bool {
    let mut lines = text.split_inclusive(|&byte| byte == b'\n');
    lines.any(|line| !line.starts_with(b"##") && line.ends_with(b"\n"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blocks(texts: &[&[u8]]) -> Vec<u8> {
        let blocks = texts.iter().flat_map(|text| {
            let whole = crate::bgzf::compress(text, 5).expect("a block");
            whole[..whole.len() - htsjdk_bgzf::EMPTY_GZIP_BLOCK.len()].to_vec()
        });
        blocks.chain(htsjdk_bgzf::EMPTY_GZIP_BLOCK).collect()
    }

    #[test]
    fn a_whole_file_has_no_damage() {
        let file = blocks(&[b"##a\n", b"#b\nc\n"]);
        assert_eq!(of_blocks(&file, "f"), (b"##a\n#b\nc\n".to_vec(), None));
        assert_eq!(gunzip(&file), (b"##a\n#b\nc\n".to_vec(), None));
        assert!(crcs_match(&file, b"##a\n#b\nc\n"));
        assert!(!crcs_match(&file, b"##a\n#b\nd\n"));
        let padded = [&file[..], &[0; 7]].concat();
        assert_eq!(gunzip(&padded).1, None);
    }

    #[test]
    fn each_reader_has_its_own_words() {
        let file = blocks(&[b"##a\n", b"#b\nc\n"]);
        let second = block_size(&file);
        let mut magic = file.clone();
        magic[second] = 0;
        assert_eq!(gunzip(&magic).1, Some(Refusal::Lost(second)));
        let damage = of_blocks(&magic, "f").1.expect("a damage");
        assert_eq!(
            (damage.inflated, &*damage.message),
            (4, "Invalid GZIP header")
        );
        // The size of a block means nothing to gzip, nor its CRC to htsjdk.
        let mut size = file.clone();
        size[second + 16] = 3;
        assert_eq!(gunzip(&size).1, None);
        assert_eq!(
            of_blocks(&size, "f").1.expect("a damage").message,
            "java.io.IOException: Unexpected compressed block length: 4 for f"
        );
        let mut crc = file.clone();
        crc[second - 8] ^= 1;
        assert_eq!(of_blocks(&crc, "f").1, None);
        assert!(!crcs_match(&crc, b"##a\n#b\nc\n"));
        assert!(matches!(gunzip(&crc).1, Some(Refusal::Reading { .. })));
        for (cut, words) in [(0, "null"), (1, "null"), (9, "null")] {
            let refusal = Some(Refusal::Opening(words.to_string()));
            assert_eq!(gunzip(&file[..cut]).1, refusal, "{cut}");
        }
        let refusal = Some(Refusal::Opening("Not in GZIP format".to_string()));
        assert_eq!(gunzip(b"text").1, refusal);
    }
}
