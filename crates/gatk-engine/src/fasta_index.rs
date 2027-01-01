//! A `.fai` and what it says of its FASTA (htsjdk 5.0.0): `FastaSequenceIndex` and
//! `AbstractIndexedFastaSequenceFile`.
//!
//! `getSubsequenceAt` is ported with its buffer, because what it answers past the end of the file
//! is what the buffer still held.

use std::collections::HashSet;

use crate::java_exception::{JavaException, PORT_LIMITATION};

const SAM_EXCEPTION: &str = "htsjdk.samtools.SAMException";

/// `Defaults.NON_ZERO_BUFFER_SIZE`.
const BUFFER_SIZE: i64 = 131_072;

fn refused(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}

fn sam<T>(message: impl Into<String>) -> Result<T, JavaException> {
    Err(refused(SAM_EXCEPTION, message))
}

/// A line of a `.fai`.
#[derive(Clone)]
pub struct Entry {
    pub contig: String,
    pub size: i64,
    pub location: i64,
    pub bases_per_line: i64,
    pub bytes_per_line: i64,
}

/// `SAMSequenceRecord.truncateSequenceName`.
pub fn truncated(name: &str) -> &str {
    name.split([' ', '\t', '\n', '\x0b', '\x0c', '\r'])
        .next()
        .unwrap_or_default()
}

/// `sanityCheckDictionaryAgainstIndex`.
pub fn check_dictionary(
    dictionary: &[(String, i64)],
    entries: &[Entry],
    source: &str,
) -> Result<(), JavaException> {
    if dictionary.len() != entries.len() {
        return sam("Sequence dictionary and index contain different numbers of contigs");
    }
    for ((name, length), entry) in dictionary.iter().zip(entries) {
        if *name != entry.contig {
            return sam(format!(
                "Mismatch between sequence dictionary fasta index for {}, sequence '{name}' != \
                 '{}'.",
                source, entry.contig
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

/// `FastaSequenceIndex.parseIndexFile`.
pub fn parse(text: &str) -> Result<Vec<Entry>, JavaException> {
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
            return Err(refused("java.util.NoSuchElementException", "No line found"));
        }
        let number = |at: usize, most: i64| {
            let text = &columns[at];
            text.parse().ok().filter(|n| *n <= most).ok_or_else(|| {
                refused(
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

/// Fills a buffer from an offset and says how much it filled.
pub type ReadAt<'a> = dyn FnMut(&mut [u8], i64) -> Result<i64, JavaException> + 'a;

/// `getSubsequenceAt(contig, start, stop)` of a query inside the contig, whose `ByteBuffer` is
/// `buffer`, `position` and `limit`.
pub fn subsequence(
    entry: &Entry,
    start: i64,
    stop: i64,
    read: &mut ReadAt<'_>,
    each: &mut dyn FnMut(&[u8]),
) -> Result<(), JavaException> {
    let (length, bases, bytes) = (stop - start + 1, entry.bases_per_line, entry.bytes_per_line);
    // The longest array the JVM makes is two short of the longest an int counts.
    if (i64::from(i32::MAX - 1)..=i64::from(i32::MAX)).contains(&length) {
        let what = "Requested array size exceeds VM limit";
        return Err(refused("java.lang.OutOfMemoryError", what));
    }
    if bases == 0 || (bytes == 0 && length > 0) {
        return Err(refused("java.lang.ArithmeticException", "/ by zero"));
    }
    if length > i64::from(i32::MAX) {
        return Err(refused(
            PORT_LIMITATION,
            format!(
                "a .fai whose line for {} has these sizes is not ported",
                entry.contig
            ),
        ));
    }
    let terminator = bytes - bases;
    let mut buffer = vec![0u8; BUFFER_SIZE.min((length / bases + 2) * bytes) as usize];
    let capacity = buffer.len() as i64;
    let mut offset = (start - 1) / bases * bytes + (start - 1) % bases;
    let (mut limit, mut done) = (capacity, 0i64);
    while done < length {
        offset += (offset % bytes - bases + 1).max(0);
        offset += read(&mut buffer[..limit as usize], entry.location + offset)?;
        // Flipped, the buffer is limited by what is wanted of it, not by what was read.
        let mut position = 0;
        limit = capacity.min((bases - (start - 1 + done) % bases).min(length - done));
        while position < limit {
            if limit - position > length - done {
                return Err(JavaException {
                    class: "java.nio.BufferOverflowException",
                    message: None,
                });
            }
            each(&buffer[position as usize..limit as usize]);
            done += limit - position;
            position = limit;
            // A line whose bases are more than its bytes moves the buffer back.
            let negative = |what: &str, place: i64| {
                let message = format!("new{what} < 0: ({place} < 0)");
                Err(refused("java.lang.IllegalArgumentException", message))
            };
            limit = capacity.min(position + bases.min(length - done) + terminator);
            if limit < 0 {
                return negative("Limit", limit);
            }
            position = capacity.min(position.min(limit) + terminator);
            if position < 0 {
                return negative("Position", position);
            }
        }
        limit = position;
    }
    Ok(())
}

/// As much of `into` as the file still has.
pub fn fill(file: &mut impl std::io::Read, into: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < into.len() {
        match file.read(&mut into[n..])? {
            0 => break,
            more => n += more,
        }
    }
    Ok(n)
}

/// `IOUtil.isBlockCompressed(path, true)`: by its name, then by its first bytes.
pub fn is_block_compressed(path: &std::path::Path) -> std::io::Result<bool> {
    if !path.to_string_lossy().ends_with(".gz") {
        return Ok(false);
    }
    let mut header = [0; 18];
    let n = fill(&mut std::fs::File::open(path)?, &mut header)?;
    Ok(htsjdk_bgzf::read::is_valid_block_header(&header[..n]))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read_from(
        file: &[u8],
        sizes: (i64, i64),
        start: i64,
        stop: i64,
    ) -> Result<Vec<u8>, JavaException> {
        let entry = Entry {
            contig: "c".to_string(),
            size: stop,
            location: 0,
            bases_per_line: sizes.0,
            bytes_per_line: sizes.1,
        };
        let mut out = Vec::new();
        let mut read = |into: &mut [u8], at: i64| {
            let left = &file[(at as usize).min(file.len())..];
            let held = left.len().min(into.len());
            into[..held].copy_from_slice(&left[..held]);
            Ok(held as i64)
        };
        subsequence(&entry, start, stop, &mut read, &mut |bases| {
            out.extend_from_slice(bases)
        })?;
        Ok(out)
    }

    /// Wherever the first buffer ends in a line, the second goes on from the next base; but where it
    /// ends within a terminator of two bytes htsjdk skips one too few or one too many, and the bases
    /// after are off by one (run on GATK 4.7.0.0's `IndexedFastaSequenceFile`).
    #[test]
    fn a_second_buffer_goes_on_as_htsjdk_s_does() {
        let bases: Vec<u8> = (0..140_100u64)
            .map(|at| b"ACGT"[(at * at / 7 % 4) as usize])
            .collect();
        let wrong = |end: &str| {
            let lines = bases.chunks(60);
            let file: Vec<u8> = lines
                .flat_map(|line| [line, end.as_bytes()].concat())
                .collect();
            let of = |start: i64| {
                let sizes = (60, 60 + end.len() as i64);
                let read = read_from(&file, sizes, start, start + 139_999).unwrap();
                let pairs = || read.iter().zip(&bases[start as usize - 1..]);
                let first = pairs().position(|(ours, true_one)| ours != true_one)?;
                let count = pairs().filter(|(ours, true_one)| ours != true_one).count();
                Some((start, count, first, read[first]))
            };
            (1..=62).filter_map(of).collect::<Vec<_>>()
        };
        assert_eq!(wrong("\n"), []);
        let off = [(57, 9461, 126_844, b'\n'), (58, 9460, 126_843, b'T')];
        assert_eq!(wrong("\r\n"), off);
    }

    /// `ByteBuffer` takes a limit and a position of 0, and refuses only what is below.
    #[test]
    fn a_buffer_is_moved_back_to_its_start_and_no_further() {
        let refusal = |start, stop| read_from(&[b'A'; 40], (5, 2), start, stop).unwrap_err();
        assert_eq!(refusal(1, 3).message.unwrap(), "newPosition < 0: (-3 < 0)");
        assert_eq!(refusal(3, 12).class, "java.nio.BufferOverflowException");
    }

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
            let mut read = |_: &mut [u8], _: i64| Err(refused("read", ""));
            let ended = subsequence(&entry, 1, size, &mut read, &mut |_| ());
            ended.expect_err("nothing is read").class
        };
        assert_eq!(class(i64::from(i32::MAX) - 2), "read");
        assert_eq!(class(i64::from(i32::MAX) - 1), "java.lang.OutOfMemoryError");
        assert_eq!(class(i64::from(i32::MAX) + 1), PORT_LIMITATION);
    }
}
