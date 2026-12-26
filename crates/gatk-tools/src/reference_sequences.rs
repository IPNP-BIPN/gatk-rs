//! The sequences of a FASTA, one after the other, as `ReferenceSequenceFileFactory
//! .getReferenceSequenceFile` and `nextSequence` give them (htsjdk 5.0.0).
//!
//! Which file is read, and how, is decided by what stands beside the FASTA:
//!
//!  * **a `.fai`, and for a BGZF file a `.gzi`**: the sequences are the index's, at the index's
//!    offsets, whatever the file holds there. A gzip that is not BGZF is read so too, compressed
//!    as it is, and an index that describes another file gives other bases, with no message;
//!  * **otherwise** the file is read from its start, inflated if its name ends in `.gz`.
//!
//! The dictionary beside the FASTA is checked against the index, or bounds each sequence read.
//! `AbstractIndexedFastaSequenceFile.getSubsequenceAt` is ported with its buffer, because what it
//! answers past the end of the file is what the buffer still held.

use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use htsjdk_bgzf::{BgzfError, BgzfReader};

use crate::igzip_refusal::walk;
use crate::main_entry::{Failure, Thrown, PORT_LIMITATION};
use crate::sv_bci::{refused, BciError};

const SAM_EXCEPTION: &str = "htsjdk.samtools.SAMException";
const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";

/// `Defaults.NON_ZERO_BUFFER_SIZE`.
const BUFFER_SIZE: i64 = 131_072;

fn sam<T>(message: impl Into<String>) -> Result<T, Thrown> {
    Err(Thrown::non_user(SAM_EXCEPTION, message))
}

fn limitation(what: String) -> Thrown {
    Thrown::non_user(PORT_LIMITATION, what)
}

#[derive(Clone)]
struct Entry {
    contig: String,
    size: i64,
    location: i64,
    bases_per_line: i64,
    bytes_per_line: i64,
}

/// The blocks a `.gzi` names, each by its compressed and its uncompressed offset.
type Blocks = Vec<(i64, i64)>;

pub struct ReferenceSequences {
    path: PathBuf,
    /// `getSource()`, the absolute path.
    source: String,
    dictionary: Option<Vec<(String, i64)>>,
    index: Option<(Vec<Entry>, Option<Blocks>)>,
}

fn beside(path: &Path, extension: &str) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(extension);
    name.into()
}

/// The dictionary `findSequenceDictionary` finds: `stem.dict`, else the FASTA's name and `.dict`.
pub fn dictionary_of(path: &str, stem_dictionary: &str) -> Option<String> {
    [stem_dictionary.to_string(), format!("{path}.dict")]
        .into_iter()
        .find(|dictionary| Path::new(dictionary).exists())
}

impl ReferenceSequences {
    /// `dictionary` is the contigs of the dictionary beside the FASTA, `None` where it names none.
    pub fn open(
        path: &str,
        source: String,
        dictionary: Option<Vec<(String, i64)>>,
    ) -> Result<Self, Thrown> {
        let path = Path::new(path);
        let unreadable = |error| limitation(format!("could not read {}: {error}", path.display()));
        let mut sequences = ReferenceSequences {
            path: path.to_path_buf(),
            source,
            dictionary,
            index: None,
        };
        let (fai, gzi) = (beside(path, ".fai"), beside(path, ".gzi"));
        if !fai.exists() {
            return Ok(sequences);
        }
        let mut header = Vec::new();
        File::open(path)
            .and_then(|file| file.take(18).read_to_end(&mut header))
            .map_err(unreadable)?;
        let blocks = sequences.is_gz() && htsjdk_bgzf::read::is_valid_block_header(&header);
        if blocks && !gzi.exists() {
            return Ok(sequences);
        }
        let text = std::fs::read(&fai).map_err(unreadable)?;
        let entries = parse_index(&String::from_utf8_lossy(&text))?;
        let blocks = match blocks {
            true => Some(parse_gzi(&std::fs::read(&gzi).map_err(unreadable)?, path)?),
            false => None,
        };
        sequences.check_dictionary(&entries)?;
        sequences.index = Some((entries, blocks));
        Ok(sequences)
    }

    /// Of the extensions a reference may have, `.gz` is the one that says it is compressed.
    fn is_gz(&self) -> bool {
        self.path.to_string_lossy().ends_with(".gz")
    }

    /// `sanityCheckDictionaryAgainstIndex`.
    fn check_dictionary(&self, entries: &[Entry]) -> Result<(), Thrown> {
        let Some(dictionary) = &self.dictionary else {
            return Ok(());
        };
        if dictionary.len() != entries.len() {
            return sam("Sequence dictionary and index contain different numbers of contigs");
        }
        for ((name, length), entry) in dictionary.iter().zip(entries) {
            if *name != entry.contig {
                return sam(format!(
                    "Mismatch between sequence dictionary fasta index for {}, sequence '{name}' != \
                     '{}'.",
                    self.source, entry.contig
                ));
            }
            if *length != entry.size {
                return sam(format!(
                    "Index length does not match dictionary length for contig: {name}"
                ));
            }
        }
        Ok(())
    }

    /// Hand `each` the bases of every sequence, in runs, with the sequence's place in the file.
    /// The answer is the sequences' names.
    pub fn read(&self, each: &mut dyn FnMut(usize, &[u8])) -> Result<Vec<String>, Thrown> {
        match &self.index {
            Some((entries, blocks)) => self.read_indexed(entries, blocks.as_deref(), each),
            None => self.read_through(each),
        }
    }

    fn read_indexed(
        &self,
        entries: &[Entry],
        blocks: Option<&[(i64, i64)]>,
        each: &mut dyn FnMut(usize, &[u8]),
    ) -> Result<Vec<String>, Thrown> {
        let open = || {
            File::open(&self.path)
                .map_err(|error| limitation(format!("could not read {}: {error}", self.source)))
        };
        let mut file = open()?;
        let mut stream = BgzfReader::new(open()?);
        let mut names = Vec::new();
        for (at, entry) in entries.iter().enumerate() {
            // `(int) entry.getSize()`.
            let entry = &Entry {
                size: i64::from(entry.size as i32),
                ..entry.clone()
            };
            let unloaded = || {
                format!(
                    "Unable to load {}(1, {}) from {}",
                    entry.contig, entry.size, self.source
                )
            };
            // `readFromPosition` of the two readers.
            let mut read = |into: &mut [u8], position: i64| -> Result<i64, Thrown> {
                let Some(blocks) = blocks else {
                    let n = file
                        .seek(SeekFrom::Start(position as u64))
                        .and_then(|_| fill(&mut file, into))
                        .map_err(|_| Thrown::non_user(SAM_EXCEPTION, unloaded()))?;
                    return Ok(if n == 0 { -1 } else { n as i64 });
                };
                let pointer = virtual_offset(blocks, position)?;
                into.fill(0);
                let into_len = into.len();
                let mut fill = |check: bool| {
                    stream.set_check_crcs(check);
                    stream.seek_virtual(pointer).map_err(std::io::Error::from)?;
                    stream.read(into)
                };
                // GATK checks no checksum: a wrong one only tells which blocks to look at again.
                let filled = match fill(true) {
                    Err(error) if is_damage(&error) => {
                        damage(open()?, pointer, into_len)?;
                        fill(false)
                    }
                    filled => filled,
                };
                let n = filled.map_err(|error| {
                    let block = error.get_ref().and_then(|inner| inner.downcast_ref());
                    if let Some(BgzfError::PrematureEnd) = block {
                        return Thrown::non_user(
                            "htsjdk.samtools.FileTruncatedException",
                            format!("Premature end of file: {}", self.source),
                        );
                    }
                    if let Some(BgzfError::Inflate(_)) = block {
                        return limitation(format!(
                            "{} has a damaged block that igzip reads and zlib refuses",
                            self.source
                        ));
                    }
                    let io = BciError::Java(SAM_EXCEPTION, unloaded());
                    match refused(error, io) {
                        BciError::Java(class, message) => Thrown::non_user(class, message),
                        BciError::User(message) => Thrown::non_user(SAM_EXCEPTION, message),
                    }
                })?;
                Ok(if n == 0 { -1 } else { n as i64 })
            };
            whole_sequence(entry, &mut read, &mut |bases| each(at, bases))?;
            check_interval(&entry.contig, entry.size)?;
            names.push(entry.contig.clone());
        }
        Ok(names)
    }

    /// `FastaSequenceFile.nextSequence`, to the end of the file.
    fn read_through(&self, each: &mut dyn FnMut(usize, &[u8])) -> Result<Vec<String>, Thrown> {
        let unopened = |_| {
            let path = self.path.display();
            Thrown::non_user(SAM_EXCEPTION, format!("Error opening file: {path}"))
        };
        let file = BufReader::new(File::open(&self.path).map_err(unopened)?);
        let mut lines: Box<dyn BufRead> = if self.is_gz() {
            Box::new(BufReader::new(Members::new(file).map_err(unopened)?))
        } else {
            Box::new(file)
        };
        let mut names: Vec<String> = Vec::new();
        let mut length = 0;
        // The length the dictionary gives the sequence, and whether it has been reached.
        let (mut known, mut full) = (None, true);
        let mut line = Vec::new();
        let unread = |_| Thrown::non_user(SAM_EXCEPTION, "Exception reading InputStream");
        loop {
            line.clear();
            // What starts a sequence is looked at before the rest of its line is read.
            let first = lines.fill_buf().map_err(unread)?.first().copied();
            let n = match first {
                Some(first) if full && !matches!(first, b'>' | b'\n' | b'\r') => {
                    line.push(first);
                    1
                }
                _ => lines.read_until(b'\n', &mut line).map_err(unread)?,
            };
            for run in line.split(|byte| matches!(byte, b'\n' | b'\r')) {
                let Some(&first) = run.first() else { continue };
                if first == b'>' {
                    if let Some(name) = names.last() {
                        check_interval(name, length)?;
                    }
                    names.push(self.name(run)?);
                    known = self.known_length(names.len() - 1)?;
                    (length, full) = (0, false);
                    continue;
                }
                if full {
                    if let Some(name) = names.last() {
                        check_interval(name, length)?;
                    }
                    return sam(format!(
                        "Format exception reading FASTA {}.  Expected > but saw chr({}) at start \
                         of sequence with index {}",
                        self.source,
                        first as i8,
                        names.len()
                    ));
                }
                let room = known.map_or(run.len(), |known| {
                    run.len().min((known - length).max(0) as usize)
                });
                let mut bases = &run[..room];
                // `Character.isWhitespace` of a byte.
                while let Some((9..=13 | 28..=32, rest)) = bases.split_last() {
                    bases = rest;
                }
                each(names.len() - 1, bases);
                length += bases.len() as i64;
                full = known == Some(length);
            }
            if n == 0 {
                break;
            }
        }
        if let Some(name) = names.last() {
            check_interval(name, length)?;
        }
        Ok(names)
    }

    /// `readSequenceName` of the line `run`, truncated at its first white space.
    fn name(&self, run: &[u8]) -> Result<String, Thrown> {
        let name = &run[1..];
        if name.is_empty() {
            return sam(format!("Missing sequence name in FASTA {}", self.source));
        }
        if name.len() > 4096 {
            return sam(format!("Sequence name too long in FASTA {}", self.source));
        }
        // `StringUtil.bytesToString`: a byte is a character.
        let name: String = name.iter().map(|&byte| char::from(byte)).collect();
        let name = name.trim_matches(|c| c <= ' ');
        Ok(truncated(name).to_string())
    }

    fn known_length(&self, index: usize) -> Result<Option<i64>, Thrown> {
        let Some(dictionary) = &self.dictionary else {
            return Ok(None);
        };
        match dictionary.get(index) {
            Some((_, length)) => Ok(Some(*length)),
            None => Err(Thrown::non_user(
                "java.lang.NullPointerException",
                "Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because \
                 the return value of \"htsjdk.samtools.SAMSequenceDictionary.getSequence(int)\" is \
                 null",
            )),
        }
    }
}

/// The records of a map from their names, which `getAllReferenceBases` collects them into: each
/// name at its first place, with the last record of that name.
pub fn kept(names: &[String]) -> Vec<usize> {
    let mut seen = HashSet::new();
    let first = names.iter().filter(|name| seen.insert(name.as_str()));
    first
        .filter_map(|name| names.iter().rposition(|other| other == name))
        .collect()
}

/// `SAMSequenceRecord.truncateSequenceName`.
fn truncated(name: &str) -> &str {
    name.split([' ', '\t', '\n', '\x0b', '\x0c', '\r'])
        .next()
        .unwrap_or_default()
}

/// `new SimpleInterval(name, 1, length)`.
fn check_interval(name: &str, length: i64) -> Result<(), Thrown> {
    if length < 1 {
        return Err(Thrown::non_user(
            ILLEGAL_ARGUMENT,
            format!("Invalid interval. Contig:{name} start:1 end:{length}"),
        ));
    }
    Ok(())
}

/// Whether what a block holds is not what its end says.
fn is_damage(error: &std::io::Error) -> bool {
    let block = error.get_ref().and_then(|inner| inner.downcast_ref());
    matches!(
        block,
        Some(
            BgzfError::Inflate(_)
                | BgzfError::BlockSizeDisagreement { .. }
                | BgzfError::CrcMismatch { .. }
        )
    )
}

/// How `BlockGunzipper` refuses the first block it does not take, of those that hold the `wanted`
/// bytes from `pointer` on.
fn damage(mut file: File, pointer: u64, wanted: usize) -> Result<(), Thrown> {
    let unread = |error| limitation(format!("could not read a damaged block again: {error}"));
    let mut rest = Vec::new();
    file.seek(SeekFrom::Start(pointer >> 16))
        .and_then(|_| file.read_to_end(&mut rest))
        .map_err(unread)?;
    let (mut at, mut wanted) = (0, wanted + (pointer & 0xffff) as usize);
    while wanted > 0 {
        // The size of the block, less one, is the last field of the header; a checksum and the length
        // of what it holds follow the data.
        let size = rest.get(at + 16..at + 18).map_or(0, |size| {
            usize::from(u16::from_le_bytes([size[0], size[1]])) + 1
        });
        let Some((data, end)) = (rest.get(at + 18..at + size)).and_then(|it| it.split_last_chunk())
        else {
            return Ok(());
        };
        let [.., a, b, c, d]: [u8; 8] = *end;
        let declared = u32::from_le_bytes([a, b, c, d]) as usize;
        let refused = |class, message| Err(Thrown::non_user(class, message));
        match walk(data) {
            _ if data.is_empty() => {
                return refused("java.lang.NullPointerException", "Input buffer is null");
            }
            Err(words) => return refused("java.lang.RuntimeException", words),
            Ok(written) if written < declared => {
                let format = "htsjdk.samtools.SAMFormatException";
                return refused(format, "Did not inflate expected amount");
            }
            _ => {}
        }
        at += size;
        wanted = wanted.saturating_sub(declared);
    }
    Ok(())
}

/// As much of `into` as the file still has.
fn fill(file: &mut File, into: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < into.len() {
        match file.read(&mut into[n..])? {
            0 => break,
            more => n += more,
        }
    }
    Ok(n)
}

/// `FastaSequenceIndex.parseIndexFile`.
fn parse_index(text: &str) -> Result<Vec<Entry>, Thrown> {
    let line_of = regex::Regex::new(r"(.+)\t+([0-9]+)[ \t]+([0-9]+)[ \t]+([0-9]+)[ \t]+([0-9]+)")
        .expect("the pattern is sound");
    let mut entries = Vec::new();
    let mut seen = HashSet::new();
    let mut rest = text;
    while !rest.trim().is_empty() {
        let whole = rest.len();
        let (line, after) = rest.split_once('\n').unwrap_or((rest, ""));
        rest = after;
        let ended = line.len() < whole;
        let line = line.strip_suffix('\r').unwrap_or(line);
        let Some(columns) = line_of.captures(line) else {
            return sam(format!("Found invalid line in index file:{line}"));
        };
        // `Scanner.nextLine`, past the columns, with nothing left.
        if !ended
            && columns
                .get(0)
                .is_some_and(|found| found.end() == line.len())
        {
            return Err(Thrown::non_user(
                "java.util.NoSuchElementException",
                "No line found",
            ));
        }
        let number = |at: usize, most: i64| {
            let text = &columns[at];
            text.parse().ok().filter(|n| *n <= most).ok_or_else(|| {
                Thrown::non_user(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{text}\""),
                )
            })
        };
        let entry = Entry {
            contig: truncated(&columns[1]).to_string(),
            size: number(2, i64::MAX)?,
            location: number(3, i64::MAX)?,
            bases_per_line: number(4, i64::from(i32::MAX))?,
            bytes_per_line: number(5, i64::from(i32::MAX))?,
        };
        if !seen.insert(entry.contig.clone()) {
            return sam(format!(
                "Contig '{}' already exists in fasta index.",
                entry.contig
            ));
        }
        entries.push(entry);
    }
    Ok(entries)
}

/// `GZIIndex.loadIndex`, whose `IOException` the FASTA's reader wraps.
fn parse_gzi(bytes: &[u8], fasta: &Path) -> Result<Blocks, Thrown> {
    let unloaded = || sam(format!("Error loading GZI index for {}", fasta.display()));
    let Some((count, rest)) = bytes.split_first_chunk::<8>() else {
        return unloaded();
    };
    let count = i64::from_le_bytes(*count);
    let Ok(count) = i32::try_from(count) else {
        return unloaded();
    };
    if count < 0 {
        return Err(Thrown::non_user(
            ILLEGAL_ARGUMENT,
            format!("Illegal Capacity: {count}"),
        ));
    }
    if count > 1 << 26 {
        // The buffer's size wraps, or the heap decides.
        return Err(limitation(format!(
            "a .gzi that announces {count} blocks is not ported"
        )));
    }
    let mut blocks = Blocks::new();
    for at in 0..count as usize {
        let Some(entry) = rest.get(16 * at..16 * at + 16) else {
            return Err(Thrown {
                failure: Failure::Other,
                exception: "java.nio.BufferUnderflowException",
                message: None,
            });
        };
        let number = |at: usize| i64::from_le_bytes(entry[at..at + 8].try_into().expect("eight"));
        let block = (number(0), number(8));
        let sound = match blocks.last() {
            None => block != (0, 0),
            Some(last) => last.0 < block.0 && last.1 < block.1,
        };
        if block.0 < 0 || block.1 < 0 || !sound {
            return unloaded();
        }
        blocks.push(block);
    }
    Ok(blocks)
}

/// `GZIIndex.getVirtualOffsetForSeek`.
fn virtual_offset(blocks: &[(i64, i64)], position: i64) -> Result<u64, Thrown> {
    let (block, start) = match blocks.partition_point(|block| block.1 <= position) {
        0 => (0, 0),
        after => blocks[after - 1],
    };
    let offset = position - start;
    let refusal = |message: String| Err(Thrown::non_user(ILLEGAL_ARGUMENT, message));
    if offset > i64::from(i32::MAX) {
        return refusal(format!(
            "Cannot handle offsets within blocks larger than {}",
            i32::MAX
        ));
    }
    if offset > 0xffff {
        return refusal(format!("blockOffset {offset} too large."));
    }
    if block > 0xffff_ffff_ffff {
        return refusal(format!("blockAddress {block} too large."));
    }
    Ok((block as u64) << 16 | offset as u64)
}

/// Fills a buffer from an offset and says how much it filled.
type ReadAt<'a> = dyn FnMut(&mut [u8], i64) -> Result<i64, Thrown> + 'a;

/// `getSubsequenceAt(contig, 1, size)`, whose `ByteBuffer` is `buffer`, `position` and `limit`.
fn whole_sequence(
    entry: &Entry,
    read: &mut ReadAt<'_>,
    each: &mut dyn FnMut(&[u8]),
) -> Result<(), Thrown> {
    let (length, bases, bytes) = (entry.size, entry.bases_per_line, entry.bytes_per_line);
    if length < 0 {
        let what = format!("Malformed query; start point 1 lies after end point {length}");
        return Err(Thrown::non_user(SAM_EXCEPTION, what));
    }
    // The longest array the JVM makes is two short of the longest an int counts.
    if length > i64::from(i32::MAX - 2) {
        return Err(Thrown::non_user(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    if bases == 0 || (bytes == 0 && length > 0) {
        return Err(Thrown::non_user(
            "java.lang.ArithmeticException",
            "/ by zero",
        ));
    }
    let terminator = bytes - bases;
    let mut buffer = vec![0u8; BUFFER_SIZE.min((length / bases + 2) * bytes) as usize];
    let capacity = buffer.len() as i64;
    let (mut limit, mut offset, mut done) = (capacity, 0i64, 0i64);
    while done < length {
        offset += (offset % bytes - bases + 1).max(0);
        offset += read(&mut buffer[..limit as usize], entry.location + offset)?;
        // Flipped, the buffer is limited by what is wanted of it, not by what was read.
        let mut position = 0;
        limit = capacity.min((bases - done % bases).min(length - done));
        while position < limit {
            if limit - position > length - done {
                return Err(Thrown {
                    failure: Failure::Other,
                    exception: "java.nio.BufferOverflowException",
                    message: None,
                });
            }
            each(&buffer[position as usize..limit as usize]);
            done += limit - position;
            position = limit;
            // A line whose bases are more than its bytes moves the buffer back.
            let refused = |what: &str, place: i64| {
                let message = format!("new{what} < 0: ({place} < 0)");
                Err(Thrown::non_user(ILLEGAL_ARGUMENT, message))
            };
            limit = capacity.min(position + bases.min(length - done) + terminator);
            if limit < 0 {
                return refused("Limit", limit);
            }
            position = capacity.min(position.min(limit) + terminator);
            if position < 0 {
                return refused("Position", position);
            }
        }
        limit = position;
    }
    Ok(())
}

/// `GZIPInputStream`: member after member, up to what is no member.
struct Members(Option<flate2::bufread::GzDecoder<BufReader<File>>>);

impl Members {
    fn new(file: BufReader<File>) -> std::io::Result<Self> {
        let first = flate2::bufread::GzDecoder::new(file);
        match first.header() {
            Some(_) => Ok(Members(Some(first))),
            None => Err(std::io::ErrorKind::InvalidData.into()),
        }
    }
}

impl Read for Members {
    fn read(&mut self, into: &mut [u8]) -> std::io::Result<usize> {
        while let Some(member) = &mut self.0 {
            let n = member.read(into)?;
            if n > 0 || into.is_empty() {
                return Ok(n);
            }
            self.0 = self
                .0
                .take()
                .and_then(|member| Members::new(member.into_inner()).ok())
                .and_then(|next| next.0);
        }
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A set of them is read by GATK given the memory: the refusal is of the length alone.
    #[test]
    fn only_a_contig_longer_than_an_array_can_be_is_out_of_memory() {
        let class = |size: i64| {
            let entry = Entry {
                contig: "c".to_string(),
                size,
                location: 3,
                bases_per_line: 60,
                bytes_per_line: 61,
            };
            let mut read = |_: &mut [u8], _: i64| Err(Thrown::non_user("read", ""));
            let ended = whole_sequence(&entry, &mut read, &mut |_| ());
            ended.expect_err("nothing is read").exception
        };
        assert_eq!(class(i64::from(i32::MAX) - 2), "read");
        assert_eq!(class(i64::from(i32::MAX) - 1), "java.lang.OutOfMemoryError");
    }
}
