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
//! record is looked at. A file whose header says `coordinate` over records that are not is indexed
//! until a read goes back to an earlier reference, which [`Indexer`] refuses; two reads out of
//! order on one reference are indexed without complaint.

use std::io::Read;

use gatk_engine::bgzf::decompress_all;
use gatk_engine::lean_record::{Fields, Lean};
use gatk_engine::read_validation::{decode_header, report, Validation};
use gatk_engine::reads::{ask_for_cigar, decoded, ends_early, ReadsError, SAM_FORMAT};
use htsjdk_bam::index::{BamIndexer, Chunk};
use htsjdk_bam::reader::BamStreamReader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::text_parse::ValidationStringency;

/// What the tool refuses, both as the `SAMException` the reference raises.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IndexError {
    /// The reader's type is not BAM, which a `.sam` reaches whatever its name is.
    NotBam,
    /// The header's `SO` is not `coordinate`.
    NotCoordinateSorted,
    /// A read that cannot be indexed, by the class of what htsjdk raises.
    Read(&'static str, String),
    /// The file is a BAM the reader could not finish. No run in the golden reaches it: what the
    /// reference does with a truncated BAM is not measured here.
    Unreadable(String),
}

impl IndexError {
    pub fn java_class(&self) -> &str {
        match self {
            IndexError::NotBam | IndexError::NotCoordinateSorted => "htsjdk.samtools.SAMException",
            IndexError::Read(class, _) => class,
            IndexError::Unreadable(_) => "htsjdk.samtools.SAMFormatException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            IndexError::NotBam => "Input file must be bam file, not sam file.".to_string(),
            IndexError::NotCoordinateSorted => {
                "Input bam file must be sorted by coordinate".to_string()
            }
            IndexError::Read(_, detail) | IndexError::Unreadable(detail) => detail.clone(),
        }
    }
}

/// `BAMIndexer`, which refuses a read of any reference but the one it has come to, or none, as well
/// as a read past the binning scheme.
pub struct Indexer {
    indexer: BamIndexer,
    reference: i32,
}

impl Indexer {
    pub fn new(sequence_lengths: Vec<i32>) -> Self {
        Indexer {
            indexer: BamIndexer::new(sequence_lengths),
            reference: 0,
        }
    }

    /// `processAlignment` of a read that lies from `start` to `end`. `None` where it is refused.
    pub fn process(
        &mut self,
        reference: i32,
        (start, end): (i32, i32),
        unmapped: bool,
        chunk: Chunk,
    ) -> Option<()> {
        self.reference = self.reference.max(reference);
        if reference < self.reference && start != htsjdk_bam::bin::NO_ALIGNMENT_START {
            return None;
        }
        self.indexer
            .process(reference, start, end, unmapped, chunk)
            .ok()
    }

    /// What `processAlignment` says of a read it has just refused, with the cause where that is a
    /// read of another reference than the one it has come to.
    pub fn refusal(&self, record: &BamRecord, names: &[String]) -> String {
        let read = htsjdk_bam::text::sam_string(record, names);
        let mut refusal = format!("Exception creating BAM index for record {read}");
        if record.reference_index < self.reference {
            refusal += &format!(
                "\nCaused by: htsjdk.samtools.SAMException: Unexpected reference {} when \
                 constructing index for {} for record {read}",
                record.reference_index, self.reference
            );
        }
        refusal
    }

    pub fn finish(self) -> Vec<u8> {
        self.indexer.finish()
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
///
/// Unless `stringency` is SILENT the header is validated, and every read, its tags with it. `name`
/// is what a refusal of the header calls the file.
pub fn build(
    file: impl Read,
    name: &str,
    stringency: ValidationStringency,
) -> Result<Vec<u8>, IndexError> {
    // `bam.type()` is decided by what the reader could open, so a file that is not bgzf at all is
    // not a BAM either: a sam file fails to decompress and earns the same refusal as one that
    // decompresses without the magic.
    let mut reader = htsjdk_bgzf::BgzfReader::new(std::io::BufReader::with_capacity(1 << 17, file));
    let mut magic = [0u8; 4];
    if reader.read_exact(&mut magic).is_err() || &magic != b"BAM\x01" {
        return Err(IndexError::NotBam);
    }
    let header = BamStreamReader::new(Read::chain(&magic[..], &mut reader))
        .map_err(|_| IndexError::Unreadable("the header of the BAM does not read".to_string()))?
        .header;
    let text = decode_header(&header.raw_text)
        .and_then(|(text, errors)| report(&errors, Some(name), stringency).map(|()| text))
        .map_err(refused)?;
    // `getSortOrder()` reads `SO` and defaults to `unsorted` when the header has none.
    if text.attributes.get("SO") != Some("coordinate") {
        return Err(IndexError::NotCoordinateSorted);
    }
    let validation = Validation::new(&text, stringency, false);
    index_reads(
        &mut reader,
        name,
        header.binary_sequences,
        validation.as_deref(),
    )
}

fn refused(error: ReadsError) -> IndexError {
    match error {
        ReadsError::Thrown { class, message } => IndexError::Read(class, message),
        error => IndexError::Unreadable(format!("{error}")),
    }
}

/// `BAMIndexer` over the reads `reader` stands at the first of, as
/// [`htsjdk_bam::build_index::build_bam_index`] feeds it from a whole file, refusals included.
fn index_reads(
    reader: &mut htsjdk_bgzf::BgzfReader<impl Read>,
    name: &str,
    sequences: Vec<(String, i32)>,
    validation: Option<&Validation>,
) -> Result<Vec<u8>, IndexError> {
    let unreadable = || IndexError::Unreadable("a read of the BAM is cut".to_string());
    let truncated = |_| unreadable();
    let (names, lengths): (Vec<String>, Vec<i32>) = sequences.into_iter().unzip();
    let mut indexer = Indexer::new(lengths);
    let mut bytes = Vec::new();
    // Of a read, the index takes where it lies, and its validation the read group.
    let mut lean = Lean::new(Fields {
        bases: false,
        tags: validation.map_or(&[], |_| const { &[*b"RG"] }),
    });
    let mut read = 0;
    // What refuses a read, which the iterator hands out once it has read the next.
    let mut refusal = None;
    loop {
        // The chunk spans the record's own bytes, its length word included.
        let start = reader.virtual_pos();
        bytes.resize(4, 0);
        match reader.read(&mut bytes).map_err(truncated)? {
            0 => break,
            read => reader.read_exact(&mut bytes[read..]).map_err(truncated)?,
        }
        // The block that was next is not the one read: it was empty.
        // shortcut: so is a block of the length's four bytes alone, which no writer makes.
        let block = |pointer| htsjdk_bgzf::vfp::block_address(pointer);
        if block(reader.virtual_pos()) != block(start) && htsjdk_bgzf::vfp::block_offset(start) == 0
        {
            return Err(refused(ends_early(name)));
        }
        let size = i32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        // A negative length is `decode`'s to refuse.
        bytes.resize(4 + size.max(0) as usize, 0);
        reader.read_exact(&mut bytes[4..]).map_err(truncated)?;
        let end = reader.virtual_pos();
        let whole = || match decoded(&bytes) {
            Ok(Some(record)) => Ok(record),
            Ok(None) => Err(unreadable()),
            Err(error) => Err(refused(error)),
        };
        let decoded;
        let record = match lean.decode(&bytes) {
            Some(record) => record.as_ref(),
            None => {
                decoded = whole()?;
                ask_for_cigar(&decoded);
                &decoded
            }
        };
        for index in [record.reference_index, record.mate_reference_index] {
            if usize::try_from(index).is_ok_and(|index| index >= names.len()) {
                return Err(IndexError::Read(
                    "java.lang.IllegalArgumentException",
                    format!("Reference name for '{index}' not found in sequence dictionary."),
                ));
            }
        }
        if let Some(validation) = validation {
            read += 1;
            validation
                .check(record, read, true)
                .map_err(|refusal| IndexError::Read(SAM_FORMAT, refusal))?;
        }
        if refusal.is_some() {
            break;
        }
        let indexed = indexer.process(
            record.reference_index,
            (record.alignment_start, record.alignment_end()),
            record.read_unmapped(),
            Chunk { start, end },
        );
        if indexed.is_none() {
            let message = indexer.refusal(&whole()?, &names);
            refusal = Some(IndexError::Read("htsjdk.samtools.SAMException", message));
        }
    }
    refusal.map_or_else(|| Ok(indexer.finish()), Err)
}
