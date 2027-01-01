//! The index beside a feature file, as htsjdk reads it when the file is opened.
//!
//! `FeatureDataSource` asks for the index of every file it opens, whether or not the file is queried
//! by it: one that htsjdk does not read ends the tool. One that is cut may not. `TabixReader` does
//! not look at how much it was given, so a `.tbi` that stops short is to it one that lists fewer
//! lines, and the port refuses to query that.

use crate::damaged_input;
use crate::feature_reader::has_block_compressed_extension;
use crate::java_exception::{JavaException, PORT_FAILURE, PORT_LIMITATION};
use htsjdk_tribble::index::{self, TribbleIndex};
use std::collections::HashMap;
use std::path::Path;

const TRIBBLE: &str = "htsjdk.tribble.TribbleException";

fn thrown(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}

/// `path` as Java makes it absolute, which leaves `.` and `..` in it.
fn absolute(path: &str) -> String {
    let absolute = std::env::current_dir().unwrap_or_default().join(path);
    absolute.display().to_string()
}

/// A contig of a `.tbi`: each bin's chunks, from a virtual offset to another, and the offset of the
/// first line over each window, 0 for an empty one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TabixContig {
    pub bins: HashMap<i64, Vec<(u64, u64)>>,
    pub windows: Vec<u64>,
}

/// Bytes as `TabixReader` takes them: what lies past the end reads as zeros, without a word.
struct Lenient<'a> {
    text: &'a [u8],
    /// What is wrong with the block the text stops at.
    damage: Option<JavaException>,
    at: usize,
}

impl Lenient<'_> {
    /// Whether something was read past the end.
    fn cut(&self) -> bool {
        self.at > self.text.len()
    }

    fn bytes<const N: usize>(&mut self) -> Result<[u8; N], JavaException> {
        let mut read = [0; N];
        self.fill(&mut read)?;
        Ok(read)
    }

    fn fill(&mut self, into: &mut [u8]) -> Result<(), JavaException> {
        let left = self.text.get(self.at..).unwrap_or_default();
        let held = left.len().min(into.len());
        into[..held].copy_from_slice(&left[..held]);
        self.at = self.at.saturating_add(into.len());
        match held < into.len() {
            true => self.damage.take().map_or(Ok(()), Err),
            false => Ok(()),
        }
    }

    fn integer(&mut self) -> Result<i32, JavaException> {
        self.bytes().map(i32::from_le_bytes)
    }

    fn long(&mut self) -> Result<u64, JavaException> {
        self.bytes().map(u64::from_le_bytes)
    }

    /// The length of a Java array of things of `width` bytes.
    fn length(&mut self, width: usize) -> Result<usize, JavaException> {
        let length = self.integer()?;
        let count = usize::try_from(length)
            .map_err(|_| thrown("java.lang.NegativeArraySizeException", format!("{length}")))?;
        self.worth(count, width)
    }

    /// `count`, unless the file is too short by far for that many things of `width` bytes: GATK
    /// reads as many zeros, for hours or until its memory is full.
    fn worth(&self, count: usize, width: usize) -> Result<usize, JavaException> {
        const LONG: usize = 1 << 20;
        let left = self.text.len().saturating_sub(self.at) / width;
        if count > left.saturating_add(LONG) {
            return Err(thrown(
                PORT_LIMITATION,
                format!(
                    "the tabix index is damaged: it announces {count} entries where {left} are \
                     left. GATK goes on past its end without a message. This message is the \
                     port's own; index the file again"
                ),
            ));
        }
        Ok(count)
    }
}

/// `new TabixReader(path)`: the contigs of the `.tbi` at `index`, in the order its file holds them,
/// or what htsjdk says of an index it does not read. `None` for one that is cut, which GATK takes
/// for one of fewer lines and says nothing.
///
/// shortcut: a hand parse of the `.tbi`, since the htsjdk-rs pin's reader keeps the chunks and the
/// offsets to itself; htsjdk-rs #327 (perf/sprint-io) hands them over, and the pin bump replaces
/// this.
pub fn tabix(index: &str) -> Result<Option<Vec<(String, TabixContig)>>, JavaException> {
    let bytes = std::fs::read(index).map_err(|error| {
        let refused = format!("the tabix index {index} cannot be read: {error}");
        thrown(PORT_FAILURE, refused)
    })?;
    let (text, damage) = damaged_input::of_blocks(&bytes, &absolute(index));
    let damage = damage.map(
        |damage| match damage.message.contains("java.io.IOException: ") {
            // `AbstractFeatureReader` makes a `TribbleException` of it, and `FeatureDataSource` this.
            true => {
                let path = absolute(index.strip_suffix(".tbi").unwrap_or(index));
                thrown(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!("Error initializing feature reader for path {path}"),
                )
            }
            false => thrown(damage.class, damage.message),
        },
    );
    let mut file = Lenient {
        text: &text,
        damage,
        at: 0,
    };
    // Its magic is read and not looked at.
    file.integer()?;
    let references = file.length(1)?;
    // format, col_seq, col_beg, col_end, meta, skip
    file.bytes::<24>()?;
    let mut names = vec![0; file.length(1)?];
    file.fill(&mut names)?;
    let names: Vec<_> = names.split_inclusive(|byte| *byte == 0).collect();
    let names = names.iter().filter_map(|name| name.strip_suffix(&[0]));
    let names: Vec<_> = names.map(String::from_utf8_lossy).collect();
    if names.len() > references {
        return Err(thrown(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {references} out of bounds for length {references}"),
        ));
    }
    let mut cut = file.cut();
    let mut contigs = Vec::with_capacity(names.len());
    for at in 0..references {
        let bins_held = file.integer()?;
        let count = usize::try_from(bins_held).map_err(|_| {
            thrown(
                "java.lang.IllegalArgumentException",
                format!("Illegal initial capacity: {bins_held}"),
            )
        })?;
        let mut bins = HashMap::new();
        for _ in 0..file.worth(count, 8)? {
            let bin = file.integer()?.into();
            let chunks = file.length(16)?;
            let chunks = (0..chunks).map(|_| Ok((file.long()?, file.long()?)));
            bins.insert(bin, chunks.collect::<Result<_, JavaException>>()?);
        }
        let windows = file.length(8)?;
        let windows = (0..windows).map(|_| file.long());
        let windows = windows.collect::<Result<_, JavaException>>()?;
        // Contigs past the names have none, and nothing asks for them.
        if let Some(name) = names.get(at) {
            cut |= file.cut();
            contigs.push((name.to_string(), TabixContig { bins, windows }));
        }
    }
    Ok((!cut).then_some(contigs))
}

/// The refusal of a query through a `.tbi` that is cut.
pub fn cut(index: &str) -> JavaException {
    thrown(
        PORT_LIMITATION,
        format!(
            "the tabix index {index} is cut. GATK takes it for one that lists fewer lines, and \
             leaves out the rest without a message. This message is the port's own; index the \
             file again"
        ),
    )
}

/// `IndexFactory.loadIndex` of the bytes of a `.idx`.
pub fn tribble(bytes: &[u8]) -> Result<TribbleIndex, JavaException> {
    let word = |at: usize| Some(i32::from_le_bytes(bytes.get(at..at + 4)?.try_into().ok()?));
    let (Some(magic), Some(kind)) = (word(0), word(4)) else {
        return Err(thrown(TRIBBLE, "Problem detecting index type"));
    };
    if magic != index::MAGIC_NUMBER || ![index::LINEAR, index::INTERVAL_TREE].contains(&kind) {
        return Err(thrown(
            "htsjdk.tribble.TribbleException$UnableToCreateCorrectIndexType",
            format!("Unknown index type.  magic number: 0x{magic:x}; type {kind}"),
        ));
    }
    let failed = || thrown(TRIBBLE, "Failed to create index from stream.");
    if word(8).ok_or_else(failed)? < 3 {
        let current = without_dictionary(bytes).ok_or_else(failed)??;
        return TribbleIndex::read(&current).map_err(|_| failed());
    }
    TribbleIndex::read(bytes).map_err(|_| failed())
}

/// `AbstractIndex.readHeader` for the first two versions of the format, which have no properties:
/// the same index with a count of none, and without the sequence dictionary the flags may announce,
/// which htsjdk reads and drops.
fn without_dictionary(bytes: &[u8]) -> Option<Result<Vec<u8>, JavaException>> {
    const DICTIONARY: i32 = 0x8000;
    let word = |at: usize| Some(i32::from_le_bytes(bytes.get(at..at + 4)?.try_into().ok()?));
    let after_text = |at: usize| {
        let length = bytes.get(at..)?.iter().position(|&byte| byte == 0)?;
        Some(at + length + 1)
    };
    // The path, two longs, the digest and the flags.
    let flags = after_text(after_text(12)? + 16)?;
    let mut at = flags + 4;
    if word(flags)? & DICTIONARY != 0 {
        let Ok(contigs) = u32::try_from(word(at)?) else {
            let what = "Size of the sequence dictionary entries is negative";
            return Some(Err(thrown("java.lang.IllegalStateException", what)));
        };
        at += 4;
        for _ in 0..contigs {
            at = after_text(at)? + 4;
        }
    }
    let mut current = bytes.get(..flags + 4)?.to_vec();
    current.extend(0i32.to_le_bytes());
    current.extend(bytes.get(at..)?);
    Some(Ok(current))
}

/// What the index beside the feature file at `path`, if there is one, ends the opening of it with.
pub fn refusal(path: &str) -> Result<(), JavaException> {
    if has_block_compressed_extension(path) && damaged_input::has_tabix(path) {
        return tabix(&format!("{path}.tbi")).map(drop);
    }
    let read = |index: &str| {
        std::fs::read(index).map_err(|error| {
            let refused = format!("the index {index} cannot be read: {error}");
            thrown(PORT_FAILURE, refused)
        })
    };
    let index = format!("{path}.idx");
    if Path::new(&index).exists() {
        return tribble(&read(&index)?).map(drop);
    }
    let index = format!("{index}.gz");
    if Path::new(&index).exists() {
        let (inflated, damage) = damaged_input::gunzip(&read(&index)?);
        if damage.is_some() {
            return Err(thrown(
                PORT_LIMITATION,
                format!(
                    "the index {index} is damaged. This message is the port's own; index the \
                     file again"
                ),
            ));
        }
        return tribble(&inflated).map(drop);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What is wrong with the file's end is told by the first read that needs it, not by the one that
    /// ends there.
    #[test]
    fn the_damage_is_told_by_the_read_that_goes_past_the_end() {
        let damage = thrown("java.io.IOException", "cut".to_string());
        let mut text = Lenient {
            text: &[1, 0, 0, 0, 2, 0],
            damage: Some(damage.clone()),
            at: 0,
        };
        assert_eq!(text.integer(), Ok(1));
        assert_eq!(text.bytes(), Ok([2u8, 0]));
        assert_eq!(text.integer(), Err(damage));
        assert_eq!(text.integer(), Ok(0));
        // A count a little past the end is taken, and read as zeros.
        assert_eq!(text.worth(1 << 20, 4), Ok(1 << 20));
        assert_eq!(
            text.worth((1 << 20) + 1, 4).unwrap_err().class,
            PORT_LIMITATION
        );
    }
}
