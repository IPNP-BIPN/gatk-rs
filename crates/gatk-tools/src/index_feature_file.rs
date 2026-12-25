//! `IndexFeatureFile`, ported from `org.broadinstitute.hellbender.tools.IndexFeatureFile`
//! (GATK 4.6.2.0).
//!
//! The tool every dump in this repository's harness already calls to make its fixtures. What it
//! builds is decided by the file's NAME, three ways, and the index writing itself is htsjdk-rs's
//! [`htsjdk_tribble::index_write`], already measured against htsjdk.
//!
//! # The extension chooses the index, and the same records give different bytes
//!
//! ```java
//! if (IOUtil.hasBlockCompressedExtension(featurePath.toPath())) { ... TABIX ... }
//! else if (featurePath.getURIString().endsWith(GVCF_FILE_EXTENSION)) { ... createLinearIndex(128000) }
//! else { ... createDynamicIndex(FOR_SEEK_TIME) }
//! ```
//!
//! So one file copied to `reads.vcf` and to `reads.g.vcf` indexes to two different files: a dynamic
//! index that chose its own layout, and a linear index with a bin width of 128000.
//!
//! # The index carries the source file's identity, mtime included
//!
//! The header holds the file's URI, its size and its `lastModified` in milliseconds, so indexing
//! the same bytes twice never gives the same file. The golden zeroes those eight bytes, and so does
//! [`Source::timestamp`] by default: a caller that wants the reference's own bytes has to supply
//! the real mtime.
//!
//! # Tabix is a different index in a different space
//!
//! A block compressed input takes the tabix branch, and it is not the same index with a different
//! header: it is the BAM's binning scheme, written by [`htsjdk_tribble::tabix`], and its positions
//! are BGZF VIRTUAL offsets rather than byte offsets into the text. [`build_tabix`] is therefore
//! handed the file's own bytes, decompresses them once, and maps each feature's offset in the text
//! back to the pointer a reader would report for it.
//!
//! That mapping is `BlockCompressedInputStream.getFilePointer`'s rule, which is not the obvious
//! one: a pointer never dangles past the end of a block, so an offset sitting exactly at a block
//! boundary is the NEXT block's address with offset zero. The file's end is the same rule reached
//! at the terminator block.
//!
//! # The `.tbi` is a BGZF file, so the deflater and the level decide its bytes
//!
//! `TabixIndex.write` block compresses through `BlockCompressedOutputStream`, and two things about
//! it are GATK's rather than htsjdk's.
//!
//! The DEFLATER is a static factory GATK replaces: the reference's `.tbi` is Intel's GKL and not
//! the JDK's zlib unless `--use-jdk-deflater` says otherwise.
//!
//! The LEVEL is `samjdk.compression_level`, which [`crate::gatk_config`] installs as **two** where
//! htsjdk's own default is five. Two is the one level pair GKL routes through igzip rather than
//! zlib, so the difference is not a few bytes of ratio, it is a different compressor.
//!
//! Both were found the same way, and neither from reading: the `index-feature-file` golden calls
//! `instanceMain` directly and never installs the config, so its block is GKL at five; the
//! covering array runs `Main`, which does, so its block is GKL at two. The same eighty-one bytes
//! deflate to 43 and to 49 (#1032). [`build_tabix`] therefore takes both as arguments and assumes
//! neither.

// `VCFCodec.decodeLoc` and `BEDCodec.decodeLoc` are the codec's rather than this tool's, and two
// tools reach them now, so they live in [`crate::feature_codec`]. They are re-exported here
// because a caller that indexes a file names this module, not the codec.
pub use crate::feature_codec::{codec_for, feature_of_line, features, Codec};

use gatk_engine::feature_reader::Sites;
use htsjdk_tribble::bed;
use htsjdk_tribble::index::{IntervalChrIndex, TribbleIndex, INTERVAL_TREE, LINEAR, VERSION};
use htsjdk_tribble::index_write::{
    BalanceApproach, BuiltIndex, DynamicIndexCreator, Feature, LinearIndexCreator,
};
use htsjdk_tribble::tabix::{FeatureRef, TabixFormat, TabixIndex, TabixIndexCreator};

use crate::convert_counts_to_depth_file as counts;
use crate::sv_evidence_text::{self as evidence, Kind};

/// `OPTIMAL_GVCF_INDEX_BIN_SIZE`.
pub const OPTIMAL_GVCF_INDEX_BIN_SIZE: i32 = 128_000;
/// `GVCF_FILE_EXTENSION`.
pub const GVCF_FILE_EXTENSION: &str = ".g.vcf";

/// Which index the file's name asks for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IndexKind {
    /// `createDynamicIndex(FOR_SEEK_TIME)`, which is everything not named otherwise.
    Dynamic,
    /// `createLinearIndex(OPTIMAL_GVCF_INDEX_BIN_SIZE)`.
    Linear,
    /// `IndexType.TABIX`, whose bytes this port does not write.
    Tabix,
}

/// What the run refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// The input is not readable, which for the reference means it does not exist.
    CouldNotReadInputFile { path: String },
    /// `FeatureManager.getCodecForFile` found nothing.
    NoSuitableCodecs { path: String },
    /// A block compressed input with an output that is not a `.tbi`.
    WrongIndexExtension { path: String },
    /// The features are not in order, which Tribble raises and the tool wraps.
    CouldNotIndexFile { path: String, detail: String },
    /// The bytes handed to [`build_tabix`] are not a BGZF stream, which a name ending `.gz` had
    /// promised they were.
    NotBlockCompressed { path: String, detail: String },
    /// The codec does not read the file's header or a line of it, and throws no `TribbleException`,
    /// which is all the tool wraps.
    Unread {
        class: &'static str,
        message: String,
    },
}

impl Refusal {
    pub fn java_class(&self) -> &'static str {
        match self {
            Refusal::CouldNotReadInputFile { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile"
            }
            Refusal::NoSuitableCodecs { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$NoSuitableCodecs"
            }
            Refusal::WrongIndexExtension { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException"
            }
            Refusal::CouldNotIndexFile { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$CouldNotIndexFile"
            }
            // htsjdk's own words for a stream whose first block is not one: GATK does not wrap it.
            Refusal::NotBlockCompressed { .. } => "htsjdk.samtools.SAMFormatException",
            Refusal::Unread { class, .. } => class,
        }
    }

    /// Whether `handleUserException` is the handler this reaches, which decides the status.
    ///
    /// `SAMFormatException` is no `UserException`, so a stream that promised to be block compressed
    /// and was not exits three rather than two, and neither is a malformed number.
    pub fn is_user(&self) -> bool {
        self.java_class()
            .starts_with(crate::main_entry::USER_EXCEPTION)
    }

    pub fn message(&self) -> String {
        match self {
            Refusal::CouldNotReadInputFile { path } => {
                format!("Couldn't read file file://{path}")
            }
            Refusal::NoSuitableCodecs { path } => {
                format!("Cannot read file://{path} because no suitable codecs found")
            }
            Refusal::WrongIndexExtension { path } => {
                format!("The index for {path} must be written to a file with a \".tbi\" extension")
            }
            Refusal::CouldNotIndexFile { path, detail } => {
                format!("Error while trying to create index for {path}. Error was: {detail}")
            }
            Refusal::NotBlockCompressed { path, detail } => {
                format!("{path} is not a block compressed file: {detail}")
            }
            Refusal::Unread { message, .. } => message.clone(),
        }
    }
}

/// How the tool renders a wrapped Tribble exception: `UserException.CouldNotIndexFile` builds its
/// message from the cause's class NAME WITH DOTS, so the nested class comes out
/// `htsjdk.tribble.TribbleException.MalformedFeatureFile` and not with the `$` a JVM would print.
fn wrapped(error: &htsjdk_tribble::index_write::CreateError) -> String {
    format!("{}: {}", error.class().replace('$', "."), error.message())
}

/// The file whose identity the index header records.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Source {
    /// The path, whose [`file_uri`](crate::gatk_path::file_uri) is in the header: htsjdk refuses an index with any other.
    pub path: String,
    /// `lastModified()` in milliseconds. The golden masks it, so this defaults to zero and a
    /// caller that wants the reference's bytes supplies the real one.
    pub timestamp: i64,
}

impl Source {
    pub fn new(path: &str) -> Self {
        Source {
            path: path.to_string(),
            timestamp: 0,
        }
    }
}

/// The codec a file is indexed with: the walkers' own, or one known by the file's name alone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum IndexCodec {
    Walker(Codec),
    /// [`crate::gtf_codec`]: one feature a gene, with the lines under it.
    Gtf,
    /// `SAMPileupCodec`: one feature a line, of one base. Its `decodeLoc` reads the locus alone, so
    /// bases and qualities that disagree are indexed, and refused by whoever reads the line.
    Pileup,
    /// The codecs of structural variant evidence as text.
    Evidence(Kind),
    /// `SimpleCountCodec`.
    Counts,
}

impl IndexCodec {
    fn for_file(file_name: &str) -> Option<IndexCodec> {
        let lower = file_name.to_lowercase();
        let plain = [".gz", ".gzip", ".bgz", ".bgzf"]
            .iter()
            .find_map(|extension| lower.strip_suffix(extension))
            .unwrap_or(&lower);
        if let Some(codec) = codec_for(file_name) {
            Some(IndexCodec::Walker(codec))
        } else if lower.ends_with(".gtf") {
            Some(IndexCodec::Gtf)
        } else if plain.ends_with(".pileup") || plain.ends_with(".mpileup") {
            Some(IndexCodec::Pileup)
        } else if counts::can_decode(file_name) {
            Some(IndexCodec::Counts)
        } else {
            let codec = crate::sv_feature_codecs::find(file_name)?;
            match codec.encoding {
                crate::sv_feature_codecs::Encoding::Text { .. } => {
                    Kind::of(codec.feature_type).map(IndexCodec::Evidence)
                }
                crate::sv_feature_codecs::Encoding::Bci => None,
            }
        }
    }

    /// The feature on a line of a codec that refuses one it cannot read.
    fn checked(self, line: &str) -> Result<Option<Feature>, Refusal> {
        let place = |contig, start, end| Feature { contig, start, end };
        match self {
            IndexCodec::Evidence(kind) => evidence::decode(kind, line)
                .map(|record| record.map(|one| place(one.contig, one.start, one.end)))
                .map_err(|(class, message)| Refusal::Unread { class, message }),
            IndexCodec::Counts => counts::decode_line(line)
                .map(|count| count.map(|one| place(one.contig, one.start, one.end)))
                .map_err(|refused| Refusal::Unread {
                    class: refused.java_class,
                    message: refused.message,
                }),
            _ => unreachable!("[`LineFeatures::feature`] reads the others itself"),
        }
    }

    /// What `readActualHeader` refuses of the file's text.
    fn header_refusal(self, text: &str) -> Option<Refusal> {
        let mut lines = text.lines();
        match self {
            IndexCodec::Evidence(Kind::Depth) => {
                let (class, message) = match lines.next().map(|line| line.split('\t').count()) {
                    None => (
                        "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                        "Bad input: Depth evidence file did not have a header line".to_string(),
                    ),
                    Some(columns @ 0..3) => (
                        "java.lang.IllegalArgumentException",
                        format!("fromIndex(3) > toIndex({columns})"),
                    ),
                    Some(_) => return None,
                };
                Some(Refusal::Unread { class, message })
            }
            IndexCodec::Counts => {
                let next = |line: &mut String| {
                    let read = lines.next();
                    line.clear();
                    line.push_str(read.unwrap_or_default());
                    Ok(read.is_some())
                };
                counts::read_counts(next)
                    .err()
                    .map(|error| Refusal::Unread {
                        class: error.java_class(),
                        message: error.message(),
                    })
            }
            _ => None,
        }
    }

    /// `getTabixFormat`. A `.gtf` name is never block compressed, so its codec is never asked.
    fn tabix_format(self) -> TabixFormat {
        match self {
            IndexCodec::Walker(Codec::Vcf) => TabixFormat::VCF,
            IndexCodec::Walker(Codec::Bed) => TabixFormat::BED,
            IndexCodec::Gtf | IndexCodec::Pileup => TabixFormat::new(0, 1, 2, 0, b'#', 0),
            IndexCodec::Evidence(kind) => kind.tabix(),
            IndexCodec::Counts => TabixFormat::new(0, 1, 2, 3, b'@', 0),
        }
    }
}

/// `IndexFactory.FeatureIterator`: the codec's header, then where the feature of each line is, the
/// lines handed over in the file's order.
struct LineFeatures<'a> {
    codec: IndexCodec,
    path: &'a str,
    /// The header read so far, a VCF's as its text; `None` past it.
    header: Option<String>,
    sites: Option<Sites>,
    /// Where the reader was after the last feature: a line without one counts with the next.
    position: Option<i64>,
}

impl<'a> LineFeatures<'a> {
    fn new(codec: IndexCodec, path: &'a str) -> Self {
        LineFeatures {
            codec,
            path,
            header: Some(String::new()),
            sites: None,
            position: None,
        }
    }

    /// The feature of the line at `offset` with the position it is indexed at.
    fn feature(&mut self, line: &str, offset: i64) -> Result<Option<(Feature, i64)>, Refusal> {
        let line = line.trim_end_matches(['\n', '\r']);
        let found = match self.codec {
            IndexCodec::Walker(Codec::Vcf) => {
                if let Some(header) = &mut self.header {
                    header.push_str(line);
                    header.push('\n');
                    if !line.starts_with("##") {
                        self.sites = Some(self.vcf_header()?);
                        self.header = None;
                    }
                    return Ok(None);
                }
                let sites = self.sites.as_mut().expect("the header was read");
                sites
                    .span(line)
                    .map_err(|error| self.refused(error.class(), error.message().to_string()))?
                    .map(|(contig, start, end)| Feature {
                        contig: contig.to_string(),
                        start: start as i32,
                        end: end as i32,
                    })
            }
            IndexCodec::Walker(Codec::Bed) => {
                if self.header.is_some() && bed::is_header_line(line) {
                    return Ok(None);
                }
                self.header = None;
                bed::decode(line, bed::StartOffset::One)
                    .map_err(|error| self.refused(error.class(), error.message()))?
                    .map(|feature| Feature {
                        contig: feature.contig,
                        start: feature.start,
                        end: feature.end,
                    })
            }
            IndexCodec::Gtf => unreachable!("[`genes`] reads a `.gtf`, which is never compressed"),
            IndexCodec::Pileup => {
                let (contig, start) = gatk_engine::sam_pileup::decode_loc(line)
                    .map_err(|error| self.refused(error.java_class(), error.message()))?;
                let end = start;
                Some(Feature { contig, start, end })
            }
            IndexCodec::Evidence(_) | IndexCodec::Counts => {
                if let Some(header) = &mut self.header {
                    header.push_str(line);
                    header.push('\n');
                    // A counts file's goes on to the first line that is none of a SAM header.
                    if line.starts_with('@') {
                        return Ok(None);
                    }
                    self.finish()?;
                    self.header = None;
                    // The codecs of the other kinds read none.
                    if matches!(
                        self.codec,
                        IndexCodec::Evidence(Kind::Depth) | IndexCodec::Counts
                    ) {
                        return Ok(None);
                    }
                }
                self.codec.checked(line)?
            }
        };
        let position = *self.position.get_or_insert(offset);
        Ok(found.map(|feature| {
            self.position = None;
            (feature, position)
        }))
    }

    fn read(mut self, text: &str, found: &mut Vec<(Feature, i64)>) -> Result<(), Refusal> {
        let mut offset = 0;
        for line in text.split_inclusive('\n') {
            found.extend(self.feature(line, offset)?);
            offset += line.len() as i64;
        }
        self.finish()
    }

    /// What the codec refuses of the header read, which may end the file.
    fn finish(&self) -> Result<(), Refusal> {
        let Some(header) = &self.header else {
            return Ok(());
        };
        match self.codec {
            IndexCodec::Walker(Codec::Vcf) => self.vcf_header().map(drop),
            codec => codec.header_refusal(header).map_or(Ok(()), Err),
        }
    }

    fn vcf_header(&self) -> Result<Sites, Refusal> {
        Sites::after(self.header.as_deref().unwrap_or_default())
            .map_err(|error| self.refused(error.class(), error.message()))
    }

    /// What the tool makes of what its codec throws.
    fn refused(&self, class: &'static str, message: String) -> Refusal {
        if class.starts_with("htsjdk.tribble.TribbleException") {
            Refusal::CouldNotIndexFile {
                path: self.path.to_string(),
                detail: format!("{}: {message}", class.replace('$', ".")),
            }
        } else {
            Refusal::Unread { class, message }
        }
    }
}

/// [`read_features`] of a `.gtf`: each gene at the line after the gene before it, which is the first
/// one of a gene that a comment lost.
fn genes(
    text: &str,
    path: &str,
    found: &mut Vec<(Feature, i64)>,
) -> Result<(), crate::main_entry::Thrown> {
    let mut codec = crate::gtf_codec::GtfCodec::open(path, text)?;
    let lines = text.split_inclusive('\n');
    let mut position: usize = lines.clone().take(codec.header).map(str::len).sum();
    // Where the last line read begins and ends: a gene is read when the next one's line is.
    let read = std::cell::Cell::new((position, position));
    let lines = lines.skip(codec.header).map(|line| {
        let (_, end) = read.get();
        read.set((end, end + line.len()));
        line.trim_end_matches(['\n', '\r'])
    });
    for gene in codec.genes(lines) {
        let line = gene?.line;
        let feature = Feature {
            contig: line.contig.to_string(),
            start: line.start,
            end: line.end,
        };
        found.push((feature, position as i64));
        position = read.get().0;
    }
    Ok(())
}

/// The features of the whole text and the positions they are indexed at. Where the codec refuses a
/// line, `check` is first asked for what the indexer refused before it.
fn read_features(
    codec: IndexCodec,
    text: &str,
    path: &str,
    check: impl FnOnce(&[(Feature, i64)]) -> Result<(), Refusal>,
) -> Result<Vec<(Feature, i64)>, Refusal> {
    let mut found = Vec::new();
    let read = match codec {
        IndexCodec::Gtf => genes(text, path, &mut found).map_err(|refused| Refusal::Unread {
            class: refused.exception,
            message: refused.message.unwrap_or_default(),
        }),
        _ => LineFeatures::new(codec, path).read(text, &mut found),
    };
    if let Err(refusal) = read {
        // The iterator reads a feature ahead: the last one was not checked yet.
        found.pop();
        check(&found)?;
        return Err(refusal);
    }
    Ok(found)
}

/// `createAppropriateIndexInMemory`'s choice, made from the name alone.
pub fn index_kind(file_name: &str) -> IndexKind {
    if crate::sv_feature_codecs::has_block_compressed_extension(file_name) {
        IndexKind::Tabix
    } else if file_name.ends_with(GVCF_FILE_EXTENSION) {
        IndexKind::Linear
    } else {
        IndexKind::Dynamic
    }
}

/// `determineFileName` with no OUTPUT given: `Tribble.indexPath` or `Tribble.tabixIndexPath`, both
/// of which APPEND to the whole name rather than replacing anything.
pub fn default_output(file_name: &str) -> String {
    match index_kind(file_name) {
        IndexKind::Tabix => format!("{file_name}.tbi"),
        _ => format!("{file_name}.idx"),
    }
}

/// `BlockCompressedFilePointerUtil.makeFilePointer`, 0 where it would refuse.
fn pointer(address: u64, offset: u32) -> u64 {
    u16::try_from(offset)
        .ok()
        .and_then(|offset| gatk_engine::bgzf::VirtualPosition::try_from((address, offset)).ok())
        .map_or(0, u64::from)
}

/// Where each block of a BGZF stream begins, on both sides of the decompression.
///
/// `(block address in the file, offset of the block's first byte in the decompressed text)`, plus
/// the address one past the last data block, which is where the terminator sits.
struct BlockMap {
    blocks: Vec<(u64, usize)>,
    text_length: usize,
    end_address: u64,
}

impl BlockMap {
    /// `BlockCompressedInputStream.getFilePointer` for an offset into the decompressed text.
    ///
    /// The rule is not "the block holding this byte, and the offset within it": a pointer never
    /// dangles past the end of a block, so an offset sitting exactly on a boundary belongs to the
    /// NEXT block at offset zero. The end of the text is that same rule reached at the terminator.
    fn virtual_offset(&self, offset: usize) -> i64 {
        if offset >= self.text_length {
            return pointer(self.end_address, 0) as i64;
        }
        // The last block whose text begins at or before this offset, which is the one holding it.
        let holding = self.blocks.partition_point(|(_, start)| *start <= offset);
        let (address, start) = self.blocks[holding
            .checked_sub(1)
            .expect("a block for every offset of the text")];
        pointer(address, (offset - start) as u32) as i64
    }
}

/// The text of `bytes`, each byte that is not UTF-8 being a `?`: what an index says of a line is where
/// its bytes are.
pub fn text_in_place(bytes: Vec<u8>) -> String {
    String::from_utf8(bytes).unwrap_or_else(|error| {
        let mut bytes = error.into_bytes();
        let mut from = 0;
        while let Err(error) = std::str::from_utf8(&bytes[from..]) {
            let bad = from + error.valid_up_to();
            from = error.error_len().map_or(bytes.len(), |length| bad + length);
            bytes[bad..from].fill(b'?');
        }
        String::from_utf8(bytes).expect("what was not UTF-8 is replaced")
    })
}

/// Decompress the stream and record where each block began on both sides of it.
fn block_map(compressed: &[u8], path: &str) -> Result<(String, BlockMap), Refusal> {
    let refused = |detail: String| Refusal::NotBlockCompressed {
        path: path.to_string(),
        detail,
    };
    // A terminator block carries no data, and it is where the file's end pointer lands rather
    // than a block any offset falls inside: noodles hands out only the blocks that carry data.
    let (found, end_address) =
        gatk_engine::bgzf::blocks(compressed).map_err(|error| refused(format!("{error}")))?;
    let mut text = Vec::new();
    let mut blocks = Vec::new();
    for block in found {
        blocks.push((block.address, text.len()));
        text.extend_from_slice(&block.data);
    }
    if blocks.is_empty() && text.is_empty() && compressed.is_empty() {
        return Err(refused("the file is empty".to_string()));
    }
    let text_length = text.len();
    Ok((
        text_in_place(text),
        BlockMap {
            blocks,
            text_length,
            end_address,
        },
    ))
}

/// Ends the lines of `text` where `BlockCompressedInputStream.readLine` does: at an empty block too,
/// which it takes for the end of the file. Whether there is one before the end.
fn split_lines(compressed: &[u8], text: &mut String) -> bool {
    let (mut at, mut offset, mut added, mut found) = (0, 0, 0, false);
    while let Some(header) = compressed.get(at..at + 18) {
        at += usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
        let size =
            (compressed.get(at - 4..at)).map_or([0; 4], |size| size.try_into().expect("four"));
        let size = u32::from_le_bytes(size) as usize;
        if size == 0 && offset + added < text.len() {
            found = true;
            if !text.as_bytes()[..offset + added].ends_with(b"\n")
                && text.is_char_boundary(offset + added)
            {
                text.insert(offset + added, '\n');
                added += 1;
            }
        }
        offset += size;
    }
    found
}

/// `IndexFactory.createTabixIndex`, then `index.write(path)`: the `.tbi` a block compressed input
/// gets where a plain one gets a `.idx`.
///
/// The bytes are the FILE's, not its text, because a tabix index's positions are the pointers a
/// BGZF reader would report and those cannot be recovered from the decompressed bytes alone.
pub fn build_tabix(
    compressed: &[u8],
    source: &Source,
    file_name: &str,
    level: u32,
) -> Result<Vec<u8>, Refusal> {
    let codec = IndexCodec::for_file(file_name).ok_or_else(|| Refusal::NoSuitableCodecs {
        path: source.path.clone(),
    })?;
    let (mut text, map) = block_map(compressed, &source.path)?;
    let ends_early = split_lines(compressed, &mut text);
    let indexed = |found: &[(Feature, i64)]| {
        let mut tabix = TabixStream::with_format(codec.tabix_format(), &source.path);
        for (feature, offset) in found {
            tabix.add(feature.clone(), map.virtual_offset(*offset as usize));
        }
        tabix
    };
    let found = read_features(codec, &text, &source.path, |found| indexed(found).refusal())?;
    if ends_early {
        return Err(Refusal::Unread {
            class: gatk_engine::java_exception::PORT_LIMITATION,
            message: format!(
                "{} has the block that marks the end of a file before its end, as files put end to \
                 end have. GATK stops there and leaves out the rest without a message. This message \
                 is the port's own and not GATK's.",
                source.path
            ),
        });
    }
    indexed(&found).finish(map.virtual_offset(map.text_length), level)
}

/// [`build_tabix`] of a VCF this run wrote, which is not read to see what it is: a pipe has nothing
/// to read.
pub fn build_vcf_tabix(compressed: &[u8], source: &Source, level: u32) -> Result<Vec<u8>, Refusal> {
    let (text, map) = block_map(compressed, &source.path)?;
    let mut tabix = TabixStream::new(Codec::Vcf, &source.path);
    for (feature, offset) in features(&text, Codec::Vcf) {
        tabix.add(feature, map.virtual_offset(offset as usize));
    }
    tabix.finish(map.virtual_offset(map.text_length), level)
}

/// [`build_tabix`] a feature at a time, for a writer that knows each record's virtual offset as it
/// writes it: what `IndexingVariantContextWriter` does with a `TabixIndexCreator`.
///
/// Tribble checks the order of every feature before the creator sees any, so a creator's refusal
/// is reported only when no ordering refusal follows it.
pub struct TabixStream {
    path: String,
    creator: TabixIndexCreator,
    /// `checkSorted`'s last feature, and the feature that opened each contig seen.
    last: Option<Feature>,
    visited: Vec<Feature>,
    ordering: Option<Refusal>,
    creating: Option<Refusal>,
}

impl TabixStream {
    pub fn new(codec: Codec, path: &str) -> TabixStream {
        TabixStream::with_format(IndexCodec::Walker(codec).tabix_format(), path)
    }

    fn with_format(format: TabixFormat, path: &str) -> TabixStream {
        TabixStream {
            path: path.to_string(),
            creator: TabixIndexCreator::new(format),
            last: None,
            visited: Vec::new(),
            ordering: None,
            creating: None,
        }
    }

    pub fn add(&mut self, feature: Feature, virtual_offset: i64) {
        if self.ordering.is_some() {
            return;
        }
        if let Some(error) = self.out_of_order(&feature) {
            self.ordering = Some(Refusal::CouldNotIndexFile {
                path: self.path.clone(),
                detail: wrapped(&error),
            });
            return;
        }
        let same_contig =
            (self.last.as_ref()).is_some_and(|previous| previous.contig == feature.contig);
        if self.creating.is_none() {
            // `featToString`, which is what the reference's own refusal quotes: that of a contig
            // met before, so never of a feature on the last one's.
            let description = match same_contig {
                true => String::new(),
                false => format!("{}:{}-{}", feature.contig, feature.start, feature.end),
            };
            let entry = FeatureRef {
                contig: &feature.contig,
                start: feature.start,
                end: feature.end,
                description: &description,
                // No sequence dictionary: `IndexFeatureFile` passes one only when
                // `--sequence-dictionary` is given, and it decides an allocation rather than any
                // byte.
                sequence_length: 0,
            };
            if let Err(error) = self.creator.add_feature(entry, virtual_offset) {
                self.creating = Some(Refusal::CouldNotIndexFile {
                    path: self.path.clone(),
                    detail: format!("{}: {}", error.java_class(), error.message()),
                });
            }
        }
        if !same_contig {
            self.visited.push(feature.clone());
        }
        self.last = Some(feature);
    }

    /// `check_ordering`'s verdict on this feature after the ones before it.
    fn out_of_order(&self, feature: &Feature) -> Option<htsjdk_tribble::index_write::CreateError> {
        let previous = self.last.as_ref()?;
        if previous.contig == feature.contig && previous.start <= feature.start {
            return None;
        }
        let mut witness: Vec<Feature> = Vec::new();
        if previous.contig == feature.contig {
            witness.push(previous.clone());
        } else {
            let opened = self.visited.iter().find(|f| f.contig == feature.contig)?;
            witness.extend([opened.clone(), previous.clone()]);
        }
        witness.push(feature.clone());
        htsjdk_tribble::index_write::check_ordering(&witness, &self.path).err()
    }

    /// What was refused of the features added so far.
    fn refusal(&mut self) -> Result<(), Refusal> {
        match self.ordering.take().or(self.creating.take()) {
            Some(refusal) => Err(refusal),
            None => Ok(()),
        }
    }

    /// The index, its end the virtual offset where the text ends.
    pub fn finish(mut self, end: i64, level: u32) -> Result<Vec<u8>, Refusal> {
        self.refusal()?;
        let index = self
            .creator
            .finish(end)
            .map_err(|error| Refusal::CouldNotIndexFile {
                path: self.path.clone(),
                detail: format!("{}: {}", error.java_class(), error.message()),
            })?;
        Ok(written(&index, level))
    }
}

/// `TabixIndex.write` composes the body and hands it to a `BlockCompressedOutputStream`; the
/// framing is done here rather than through `write_with` because the level is the RUN's and not
/// htsjdk's, and htsjdk's own writer answers for htsjdk's default.
fn written(index: &TabixIndex, level: u32) -> Vec<u8> {
    let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
    std::io::Write::write_all(&mut writer, &index.write_body())
        .expect("a vector never fails to be written to");
    writer
        .finish()
        .expect("a vector never fails to be written to")
}

/// The index that Disq gives a VCF. `AllRefsTabixIndexCreator` makes it of the records alone, over
/// the contigs of the header, and `TabixIndexMerger` moves it behind the header.
/// shortcut: one part; of several, the first that has a window gives its pointer.
pub struct DisqTabix {
    contigs: Vec<String>,
    creator: TabixIndexCreator,
    /// The first contig that has a record, by its place.
    first: usize,
    /// The last record: its contig's place, its start, its end and its offset.
    last: Option<(usize, i32, i32, i64)>,
    refusal: Option<String>,
}

impl DisqTabix {
    pub fn new(contigs: Vec<String>) -> DisqTabix {
        DisqTabix {
            refusal: (contigs.is_empty()).then(|| "object cannot be null.".to_string()),
            contigs,
            creator: TabixIndexCreator::new(TabixFormat::VCF),
            first: 0,
            last: None,
        }
    }

    /// `offset` is counted from where the records start.
    pub fn add(&mut self, feature: &Feature, offset: i64) {
        if self.refusal.is_some() {
            return;
        }
        let Feature {
            contig, start, end, ..
        } = feature;
        let last = self.last.map(|(place, ..)| place);
        let place = (last.filter(|&place| self.contigs[place] == *contig))
            .or_else(|| self.contigs.iter().position(|name| name == contig));
        let next = place.filter(|&place| last.is_none_or(|last| [last, last + 1].contains(&place)));
        let Some(next) = next else {
            let number = |place: Option<usize>| place.map_or(-1, |place| place as i64);
            // shortcut: GATK names the whole `VariantContext`.
            self.refusal = Some(format!(
                "Sequence {contig}:{start}-{end} added out of order currentReferenceIndex: {}, \
                 referenceIndex:{}",
                number(last),
                number(place),
            ));
            return;
        };
        let this = (next, *start, *end, offset);
        if let Some(last) = self.last.filter(|last| (last.0, last.1) > (next, *start)) {
            let [previous, next] = [last, this].map(|(place, start, end, offset)| {
                format!(
                    "TabixFeature{{referenceIndex={place}, start={start}, end={end}, \
                     featureStartFilePosition={offset}, featureEndFilePosition=-1}}"
                )
            });
            self.refusal = Some(format!(
                "Features added out of order: previous ({previous}) > next ({next})"
            ));
            return;
        }
        let entry = FeatureRef {
            contig,
            start: *start,
            end: *end,
            description: contig,
            sequence_length: 0,
        };
        self.refusal = (self.creator.add_feature(entry, offset).err()).map(|error| error.message());
        self.first = last.map_or(next, |_| self.first);
        self.last = Some(this);
    }

    /// Why a task cannot make this index.
    pub fn refusal(&self) -> Option<&str> {
        self.refusal.as_deref()
    }

    /// The index of records that start at `records` and take up `length`.
    pub fn finish(self, records: u64, length: i64, level: u32) -> Result<Vec<u8>, String> {
        if let Some(refusal) = self.refusal {
            return Err(refusal);
        }
        let made = self.creator.finish(length);
        let mut index = made.map_err(|error| error.message())?;
        // An empty window before the first record is moved with the others.
        index.resolve_pointers(|pointer| records + pointer);
        let mut contents = index.indices.into_iter().flatten();
        index.indices = (0..self.contigs.len())
            .map(|place| {
                let empty = htsjdk_bam::index::IndexContent {
                    reference_sequence: place as i32,
                    bins: Vec::new(),
                    linear_index: Vec::new(),
                };
                let content = (place >= self.first).then(|| contents.next()).flatten();
                Some(content.unwrap_or(empty))
            })
            .collect();
        index.sequence_names = self.contigs;
        Ok(written(&index, level))
    }
}

/// [`build_tabix`] in one pass over the blocks, holding a line at a time rather than the text and
/// every feature. `None` wherever `build_tabix` would refuse (a block that does not decode, an empty
/// file, a line the codec refuses, features out of order, a feature the creator refuses), so the
/// caller then runs the whole one, which refuses in its own words and order.
///
/// Each line's pointer is the block its first byte is in and that byte's offset there, as
/// `BlockMap` gives it, and the end is the address past the last block.
pub fn build_tabix_streamed(
    compressed: &[u8],
    source: &Source,
    file_name: &str,
    level: u32,
) -> Option<Vec<u8>> {
    let codec = IndexCodec::for_file(file_name)?;
    let mut creator = TabixIndexCreator::new(codec.tabix_format());
    let mut lines = LineFeatures::new(codec, &source.path);
    // `check_ordering`'s state: each contig met, and the last feature.
    let mut visited: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut last: Option<Feature> = None;
    let mut add = |line: &[u8], pointer: i64| -> Option<()> {
        let line = &*String::from_utf8_lossy(line);
        let Some((feature, pointer)) = lines.feature(line, pointer).ok()? else {
            return Some(());
        };
        let same_contig = last
            .as_ref()
            .is_some_and(|previous| previous.contig == feature.contig);
        if same_contig && feature.start < last.as_ref()?.start {
            return None;
        }
        if !same_contig && !visited.insert(feature.contig.clone()) {
            return None;
        }
        let description = format!("{}:{}-{}", feature.contig, feature.start, feature.end);
        let entry = FeatureRef {
            contig: &feature.contig,
            start: feature.start,
            end: feature.end,
            description: &description,
            sequence_length: 0,
        };
        creator.add_feature(entry, pointer).ok()?;
        last = Some(feature);
        Some(())
    };

    let mut reader = htsjdk_bgzf::read::BgzfReader::new(compressed);
    // The line read so far, and the pointer of its first byte.
    let (mut line, mut line_start): (Vec<u8>, Option<i64>) = (Vec::new(), None);
    let (mut end_address, mut any_data) = (0u64, false);
    while let Some(block) = reader.next_block().ok()? {
        end_address = block.block_address + block.block_compressed_size as u64;
        // One before the end is left to the whole file's reading, which refuses it.
        if block.data.is_empty() && (end_address as usize) < compressed.len() {
            return None;
        }
        any_data |= !block.data.is_empty();
        let mut from = 0;
        while from < block.data.len() {
            if line_start.is_none() {
                line_start = Some(pointer(block.block_address, from as u32) as i64);
            }
            match block.data[from..].iter().position(|&byte| byte == b'\n') {
                Some(at) => {
                    line.extend_from_slice(&block.data[from..=from + at]);
                    add(&line, line_start.take()?)?;
                    line.clear();
                    from += at + 1;
                }
                None => {
                    line.extend_from_slice(&block.data[from..]);
                    from = block.data.len();
                }
            }
        }
    }
    if !any_data && compressed.is_empty() {
        return None;
    }
    if let Some(start) = line_start {
        add(&line, start)?;
    }
    lines.finish().ok()?;
    let end = pointer(end_address, 0) as i64;
    write_tabix(creator, end, source, level).ok()
}

/// A tabix creator finished at `end` and its index written, block compressed at the run's level.
pub fn write_tabix(
    creator: TabixIndexCreator,
    end: i64,
    source: &Source,
    level: u32,
) -> Result<Vec<u8>, Refusal> {
    let index = creator
        .finish(end)
        .map_err(|error| Refusal::CouldNotIndexFile {
            path: source.path.clone(),
            detail: format!("{}: {}", error.java_class(), error.message()),
        })?;
    // `TabixIndex.write` composes the body and hands it to a `BlockCompressedOutputStream`; the
    // framing is done here rather than through `write_with` because the level is the RUN's and not
    // htsjdk's, and htsjdk's own writer answers for htsjdk's default.
    let mut writer = gatk_engine::bgzf::writer(Vec::new(), level);
    std::io::Write::write_all(&mut writer, &index.write_body())
        .expect("a vector never fails to be written to");
    Ok(writer
        .finish()
        .expect("a vector never fails to be written to"))
}

/// `IndexFactory.createIndex` for the two branches that write a `.idx`, then `index.write(path)`.
pub fn build(text: &str, source: &Source, file_name: &str) -> Result<Vec<u8>, Refusal> {
    let codec = IndexCodec::for_file(file_name).ok_or_else(|| Refusal::NoSuitableCodecs {
        path: source.path.clone(),
    })?;
    let found = read_features(codec, text, &source.path, |found| {
        check_ordering(found, source)
    })?;
    build_from(&found, text.len() as i64, source, file_name)
}

/// `createIndex`'s refusal of features out of order.
fn check_ordering(found: &[(Feature, i64)], source: &Source) -> Result<(), Refusal> {
    let ordered: Vec<Feature> = found.iter().map(|(feature, _)| feature.clone()).collect();
    // Tribble's own complaint names the plain path here, where the index header holds a URI.
    htsjdk_tribble::index_write::check_ordering(&ordered, &source.path).map_err(|error| {
        Refusal::CouldNotIndexFile {
            path: source.path.clone(),
            detail: wrapped(&error),
        }
    })
}

/// [`build`] over features already placed, each at the file offset its record starts at, in a
/// file `file_size` long: what a BCF is indexed from, whose offsets are not its text's.
pub fn build_from(
    found: &[(Feature, i64)],
    file_size: i64,
    source: &Source,
    file_name: &str,
) -> Result<Vec<u8>, Refusal> {
    check_ordering(found, source)?;

    let indexed_path = crate::gatk_path::file_uri(&source.path);
    let (index_type, properties, contigs, interval_contigs) = match index_kind(file_name) {
        IndexKind::Tabix => {
            // A tabix index is not a Tribble index with a different header, and it is not built
            // from text: its positions are virtual offsets into the file that was handed in.
            // [`build_tabix`] takes those bytes; this function only ever sees the text.
            return Err(Refusal::CouldNotIndexFile {
                path: source.path.clone(),
                detail: "a block compressed input takes build_tabix, which is handed the file's \
                         own bytes. This message is the port's own and not GATK's."
                    .to_string(),
            });
        }
        IndexKind::Linear => {
            let mut creator = LinearIndexCreator::new(OPTIMAL_GVCF_INDEX_BIN_SIZE);
            for (feature, position) in found {
                creator.add_feature(feature, *position);
            }
            let contigs = creator.finalize(file_size, Vec::new()).map_err(|error| {
                Refusal::CouldNotIndexFile {
                    path: source.path.clone(),
                    detail: wrapped(&error),
                }
            })?;
            (LINEAR, Vec::new(), contigs, Vec::new())
        }
        IndexKind::Dynamic => {
            let mut creator = DynamicIndexCreator::new(BalanceApproach::ForSeekTime);
            for (feature, position) in found {
                creator.add_feature(feature, *position);
            }
            let properties = creator.properties();
            let built =
                creator
                    .finalize(file_size)
                    .map_err(|error| Refusal::CouldNotIndexFile {
                        path: source.path.clone(),
                        detail: wrapped(&error),
                    })?;
            match built {
                BuiltIndex::Linear(contigs) => (LINEAR, properties, contigs, Vec::new()),
                BuiltIndex::IntervalTree(contigs) => {
                    (INTERVAL_TREE, properties, Vec::new(), contigs)
                }
            }
        }
    };

    let index = TribbleIndex {
        index_type,
        version: VERSION,
        indexed_path,
        indexed_file_size: file_size,
        indexed_file_timestamp: source.timestamp,
        indexed_file_md5: String::new(),
        flags: 0,
        properties,
        contigs,
        interval_contigs,
    };
    index.write().map_err(|_| Refusal::Unread {
        class: gatk_engine::java_exception::PORT_FAILURE,
        message: format!("the index of {} does not write", source.path),
    })
}

/// The codec of a block compressed name is looked for before [`check_output`], and none reads a BCF
/// there: its codec takes the file's first bytes as they are.
pub fn check_codec(file_name: &str, path: &str) -> Result<(), Refusal> {
    if index_kind(file_name) == IndexKind::Tabix && IndexCodec::for_file(file_name).is_none() {
        return Err(Refusal::NoSuitableCodecs {
            path: path.to_string(),
        });
    }
    Ok(())
}

/// The two lists a caller needs when it holds an explicit output: a block compressed input refuses
/// anything that does not end `.tbi`, and a plain one takes whatever it is given.
pub fn check_output(file_name: &str, output_name: &str, path: &str) -> Result<(), Refusal> {
    if index_kind(file_name) == IndexKind::Tabix && !output_name.ends_with(".tbi") {
        return Err(Refusal::WrongIndexExtension {
            path: path.to_string(),
        });
    }
    Ok(())
}

/// Kept so a caller can name the types the golden's rows carry.
pub fn is_interval_tree(index: &[u8]) -> bool {
    index.len() > 8 && i32::from_le_bytes([index[4], index[5], index[6], index[7]]) == INTERVAL_TREE
}

/// The interval-tree contigs of an index this port built, for a caller that wants to look inside
/// without re-reading the file.
pub fn interval_contigs(index: &TribbleIndex) -> &[IntervalChrIndex] {
    &index.interval_contigs
}
