//! Every BAM and SAM file gatk-rs reads or writes goes through here, so that the library underneath
//! (htsjdk-bam today, noodles-bam and noodles-sam next, as planned in IPNP-BIPN/gatk-rs#1727)
//! changes in this one module. The records and headers are still htsjdk-bam's types; the in-memory
//! type moves on its own, later.
//!
//! Errors are the library's own, so a caller formats them as it did before.

use std::io::Write;

use htsjdk_bam::{BamRecord, SamHeader};

pub use htsjdk_bam::reader::ReadError;
pub use htsjdk_bam::writer::WriteError;

/// A BAM's records, one at a time, from its inflated bytes, with its header.
pub struct BamRecords<'a>(htsjdk_bam::reader::BamReader<'a>);

impl<'a> BamRecords<'a> {
    pub fn new(inflated: &'a [u8]) -> Result<Self, ReadError> {
        htsjdk_bam::reader::BamReader::new(inflated).map(Self)
    }

    pub fn header(&self) -> &SamHeader {
        &self.0.header.text
    }

    pub fn into_header(self) -> SamHeader {
        self.0.header.text
    }

    /// Where the first record starts in the inflated bytes.
    pub fn records_start(&self) -> usize {
        self.0.records_start()
    }
}

impl Iterator for BamRecords<'_> {
    type Item = Result<BamRecord, ReadError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.0.next()
    }
}

/// A BAM's header and every record, from its inflated bytes.
pub fn read_bam(inflated: &[u8]) -> Result<(SamHeader, Vec<BamRecord>), ReadError> {
    let mut reader = BamRecords::new(inflated)?;
    let records = reader.by_ref().collect::<Result<_, _>>()?;
    Ok((reader.into_header(), records))
}

/// A SAM text file's header and records.
pub fn read_sam(
    text: &str,
) -> Result<(SamHeader, Vec<BamRecord>), htsjdk_bam::text_parse::ParseError> {
    htsjdk_bam::sam_file::read_sam(text)
}

/// A SAM text file; `None` when a record names a reference the header lacks.
pub fn write_sam(header: &SamHeader, records: &[BamRecord]) -> Option<String> {
    htsjdk_bam::sam_file::write_sam(header, records)
}

/// A SAM header from its text (the `@` lines).
pub fn parse_header_text(text: &str) -> SamHeader {
    htsjdk_bam::reader::parse_header_text(text)
}

/// The `.bai` of a coordinate-sorted BAM.
pub fn build_bai(bam: &[u8]) -> Result<Vec<u8>, htsjdk_bam::build_index::BuildIndexError> {
    htsjdk_bam::build_index::build_bam_index(bam)
}

/// A BAM writer: the header on creation, then records, then [`BamOut::finish`].
pub struct BamOut<W: Write>(htsjdk_bam::writer::BamWriter<W>);

impl<W: Write> BamOut<W> {
    /// At GATK's default compression.
    pub fn new(inner: W, header: &SamHeader) -> std::io::Result<Self> {
        htsjdk_bam::writer::BamWriter::new(inner, header).map(Self)
    }

    pub fn with_compression(
        inner: W,
        header: &SamHeader,
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> std::io::Result<Self> {
        htsjdk_bam::writer::BamWriter::with_compression(inner, header, level, deflater).map(Self)
    }

    /// Build the `.bai` while writing, returned by [`BamOut::finish_with_index`].
    pub fn with_index(self) -> Self {
        Self(self.0.with_index())
    }

    pub fn write(&mut self, record: &BamRecord) -> Result<(), WriteError> {
        self.0.write(record)
    }

    pub fn finish(self) -> std::io::Result<W> {
        self.0.finish()
    }

    pub fn finish_with_index(self) -> std::io::Result<(W, Vec<u8>)> {
        self.0.finish_with_index()
    }
}

/// A BAM's header as BGZF blocks of its own, at htsjdk's default level, for a file whose records
/// are copied from another (`SAMFileHeader` reheading and headerless shards).
pub fn header_block(header: &SamHeader) -> std::io::Result<Vec<u8>> {
    htsjdk_bam::writer::write_bam_header_block(header)
}

/// [`header_block`] at a level and deflater.
pub fn header_block_with(
    header: &SamHeader,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> std::io::Result<Vec<u8>> {
    htsjdk_bam::writer::write_bam_header_block_with(header, level, deflater)
}

/// One record as BAM bytes, its block size first, for a writer that places records itself (the
/// Spark part files and their `.sbi`).
pub fn encode_record(
    record: &BamRecord,
    out: &mut Vec<u8>,
) -> Result<(), htsjdk_bam::record::EncodeError> {
    record.encode_into(out)
}
