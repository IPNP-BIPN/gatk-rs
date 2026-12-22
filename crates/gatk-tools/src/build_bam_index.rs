//! `BuildBamIndex`, ported from `picard.sam.BuildBamIndex` (Picard 3.4.0).
//!
//! The `.bai` of a coordinate-sorted BAM. The index itself is [`BamIndexer`], already byte-identical
//! to htsjdk's `BAMIndexer`; what this module carries is the feeding of it a read at a time, and the
//! tool's own behaviour around it, which is two refusals and a naming rule with a trap in it.
//!
//! # The default output lands beside the process, not beside the input
//!
//! ```java
//! final String baseFileName = inputPath.getFileName().toString();
//! OUTPUT = new File(baseFileName.substring(0, index) + FileExtensions.BAI_INDEX);
//! ```
//!
//! `getFileName()` drops the directory and `new File(name)` resolves against the working
//! directory, so indexing `shards/sorted.bam` with no OUTPUT writes `./sorted.bai` and leaves the
//! shard directory untouched. [`default_output`] answers the file name alone, and the caller is
//! the one that resolves it, which is where the reference resolves it too.
//!
//! # And the extension is replaced only for a name that ends `.bam`
//!
//! Anything else keeps its whole name and gains `.bai`, so `sorted.bam.copy` indexes to
//! `sorted.bam.copy.bai`.
//!
//! # The sort order is read from the header's claim and nothing else
//!
//! A header saying `queryname` and one saying `unsorted` are refused by the same message, and no
//! record is looked at. A file whose header says `coordinate` over records that are not is
//! indexed without complaint, which htsjdk's own writer will not produce and this port does not
//! guard against either.

use std::io::Read;

use gatk_engine::bgzf::decompress_all;
use gatk_engine::lean_record::{Fields, Lean};
use htsjdk_bam::build_index::BuildIndexError;
use htsjdk_bam::index::{BamIndexer, Chunk};
use htsjdk_bam::reader::{BamStreamError, BamStreamReader};
use htsjdk_bam::record::BamRecord;

/// What the tool refuses, both as the `SAMException` the reference raises.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IndexError {
    /// The reader's type is not BAM, which a `.sam` reaches whatever its name is.
    NotBam,
    /// The header's `SO` is not `coordinate`.
    NotCoordinateSorted,
    /// The file is a BAM the reader could not finish. No run in the golden reaches it: what the
    /// reference does with a truncated BAM is not measured here.
    Unreadable(String),
}

impl IndexError {
    pub fn java_class(&self) -> &str {
        match self {
            IndexError::NotBam | IndexError::NotCoordinateSorted => "htsjdk.samtools.SAMException",
            IndexError::Unreadable(_) => "htsjdk.samtools.SAMFormatException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            IndexError::NotBam => "Input file must be bam file, not sam file.".to_string(),
            IndexError::NotCoordinateSorted => {
                "Input bam file must be sorted by coordinate".to_string()
            }
            IndexError::Unreadable(detail) => detail.clone(),
        }
    }
}

/// `FileExtensions.BAI_INDEX`.
pub const BAI_INDEX: &str = ".bai";

/// The file name the tool writes when `OUTPUT` is not given, which is resolved against the
/// working directory and not against the input's.
pub fn default_output(input_file_name: &str) -> String {
    if let Some(stem) = input_file_name.strip_suffix(".bam") {
        format!("{stem}{BAI_INDEX}")
    } else {
        format!("{input_file_name}{BAI_INDEX}")
    }
}

/// Whether the bytes are a BAM at all, which is what `bam.type()` answers. A sam file, however it
/// is named, is not one.
pub fn is_bam(file: &[u8]) -> bool {
    match decompress_all(file) {
        Ok(plain) => plain.starts_with(b"BAM\x01"),
        Err(_) => false,
    }
}

/// `doWork()`: the index of one file, its reads indexed as they are read, or the refusal it earns.
pub fn build(file: impl Read) -> Result<Vec<u8>, IndexError> {
    let unreadable = |error: BuildIndexError| IndexError::Unreadable(format!("{error:?}"));
    // `bam.type()` is decided by what the reader could open, so a file that is not bgzf at all is
    // not a BAM either: a sam file fails to decompress and earns the same refusal as one that
    // decompresses without the magic.
    let mut reader = htsjdk_bgzf::BgzfReader::new(std::io::BufReader::with_capacity(1 << 17, file));
    let mut magic = [0u8; 4];
    if reader.read_exact(&mut magic).is_err() || &magic != b"BAM\x01" {
        return Err(IndexError::NotBam);
    }
    let header = BamStreamReader::new(Read::chain(&magic[..], &mut reader))
        .map_err(|error| match error {
            BamStreamError::Read(error) => IndexError::Unreadable(format!("{error:?}")),
            BamStreamError::Io(error) => IndexError::Unreadable(format!("{error:?}")),
        })?
        .header;
    // `getSortOrder()` reads `SO` and defaults to `unsorted` when the header has none.
    if header.text.attributes.get("SO") != Some("coordinate") {
        return Err(IndexError::NotCoordinateSorted);
    }
    index_reads(&mut reader, header.binary_sequences).map_err(unreadable)
}

/// `BAMIndexer` over the reads `reader` stands at the first of, as
/// [`htsjdk_bam::build_index::build_bam_index`] feeds it from a whole file, refusals included.
fn index_reads(
    reader: &mut htsjdk_bgzf::BgzfReader<impl Read>,
    sequences: Vec<(String, i32)>,
) -> Result<Vec<u8>, BuildIndexError> {
    let truncated = |_| BuildIndexError::Truncated;
    let (names, lengths): (Vec<String>, Vec<i32>) = sequences.into_iter().unzip();
    let mut indexer = BamIndexer::new(lengths);
    let mut bytes = Vec::new();
    // Of a read, the index takes where it lies.
    let mut lean = Lean::new(Fields {
        bases: false,
        tags: &[],
    });
    loop {
        // The chunk spans the record's own bytes, its length word included.
        let start = reader.virtual_pos();
        bytes.resize(4, 0);
        match reader.read(&mut bytes).map_err(truncated)? {
            0 => break,
            read => reader.read_exact(&mut bytes[read..]).map_err(truncated)?,
        }
        let size = i32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        // A negative length is `decode`'s to refuse.
        bytes.resize(4 + size.max(0) as usize, 0);
        reader.read_exact(&mut bytes[4..]).map_err(truncated)?;
        let end = reader.virtual_pos();
        let whole = || -> Result<BamRecord, BuildIndexError> {
            let (record, _) = BamRecord::decode(&bytes)?.ok_or(BuildIndexError::Truncated)?;
            Ok(record)
        };
        let decoded;
        let record = match lean.decode(&bytes) {
            Some(record) => record.as_ref(),
            None => {
                decoded = whole()?;
                &decoded
            }
        };
        indexer
            .process(
                record.reference_index,
                record.alignment_start,
                record.alignment_end(),
                record.read_unmapped(),
                Chunk { start, end },
            )
            .or_else(|_| {
                Err(BuildIndexError::Index(format!(
                    "Exception creating BAM index for record {}",
                    htsjdk_bam::text::sam_string(&whole()?, &names)
                )))
            })?;
    }
    Ok(indexer.finish())
}
