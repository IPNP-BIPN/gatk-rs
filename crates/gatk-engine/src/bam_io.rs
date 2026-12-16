//! Every BAM and SAM file gatk-rs reads or writes goes through here, so that the library underneath
//! changes in this one module (IPNP-BIPN/gatk-rs#1727). BAM is read by noodles-bam; its records
//! and headers are moved into htsjdk-bam's in-memory types by [`crate::bam_convert`], until the
//! gatk-engine `Read` type replaces them. Writing is still htsjdk-bam's.

use std::io::Write;

use htsjdk_bam::{BamRecord, SamHeader};

pub use htsjdk_bam::writer::WriteError;

/// Why a BAM could not be read: noodles' error, with a header cut short told apart, since a
/// caller that inflates block by block reads more and tries again.
#[derive(Debug)]
pub enum ReadError {
    /// The inflated bytes end inside the header.
    Truncated,
    /// What noodles refused, or what the in-memory type cannot hold.
    Invalid(String),
}

fn invalid(error: impl std::fmt::Display) -> ReadError {
    ReadError::Invalid(error.to_string())
}

/// Where a BAM's header ends (magic, text, reference dictionary; SAM spec 4.2), or `None` while
/// `inflated` holds less than that or a length is negative.
fn header_end(inflated: &[u8]) -> Option<usize> {
    let word = |at: usize| -> Option<usize> {
        let bytes = inflated.get(at..at.checked_add(4)?)?;
        usize::try_from(i32::from_le_bytes(bytes.try_into().ok()?)).ok()
    };
    let mut at = 8usize.checked_add(word(4)?)?;
    let references = word(at)?;
    at += 4;
    for _ in 0..references {
        at = at.checked_add(4 + word(at)? + 4)?;
    }
    (at <= inflated.len()).then_some(at)
}

/// A BAM's header from its inflated bytes, and where its first record starts.
pub fn read_header(inflated: &[u8]) -> Result<(SamHeader, usize), ReadError> {
    let mut rest = inflated;
    let header = noodles::bam::io::Reader::from(&mut rest)
        .read_header()
        .map_err(|error| {
            // shortcut: noodles-bam 0.100 parses the text through `Take`, so text cut short reads
            // as a bad line, not as the end of the stream; the header's length is checked here,
            // until noodles reports the end itself (zaeleus/noodles#541).
            if error.kind() == std::io::ErrorKind::UnexpectedEof || header_end(inflated).is_none() {
                ReadError::Truncated
            } else {
                invalid(error)
            }
        })?;
    Ok((
        crate::bam_convert::header(&header),
        inflated.len() - rest.len(),
    ))
}

/// One record from its bytes, block size first, and how many bytes it took; `None` at the end.
pub fn decode_record(bytes: &[u8]) -> Result<Option<(BamRecord, usize)>, ReadError> {
    thread_local! {
        // noodles decodes into a buffer it clears, so one per thread keeps its allocations.
        static RECORD: std::cell::RefCell<noodles::sam::alignment::RecordBuf> = Default::default();
    }
    // `BAMRecordCodec.decode` answers null only where the length word itself is missing.
    if bytes.len() < 4 {
        return Ok(None);
    }
    let empty = noodles::sam::Header::default();
    RECORD.with_borrow_mut(|record| {
        match noodles::bam::io::Reader::from(bytes).read_record_buf(&empty, record) {
            // noodles reads a block size of 0 as the end of the stream; here it is a record
            // shorter than its fixed part, which htsjdk refuses.
            Ok(0) => Err(ReadError::Invalid(
                "invalid record block size: 0".to_string(),
            )),
            Ok(size) => crate::bam_convert::record(record)
                .map(|record| Some((record, 4 + size)))
                .map_err(ReadError::Invalid),
            Err(error) => Err(invalid(error)),
        }
    })
}

/// A BAM's records, one at a time, from its inflated bytes, with its header.
pub struct BamRecords<'a> {
    header: SamHeader,
    records_start: usize,
    rest: &'a [u8],
}

impl<'a> BamRecords<'a> {
    pub fn new(inflated: &'a [u8]) -> Result<Self, ReadError> {
        let (header, records_start) = read_header(inflated)?;
        Ok(Self {
            header,
            records_start,
            rest: &inflated[records_start..],
        })
    }

    pub fn header(&self) -> &SamHeader {
        &self.header
    }

    pub fn into_header(self) -> SamHeader {
        self.header
    }

    /// Where the first record starts in the inflated bytes.
    pub fn records_start(&self) -> usize {
        self.records_start
    }
}

impl Iterator for BamRecords<'_> {
    type Item = Result<BamRecord, ReadError>;

    fn next(&mut self) -> Option<Self::Item> {
        match decode_record(self.rest) {
            Ok(Some((record, used))) => {
                self.rest = &self.rest[used..];
                Some(Ok(record))
            }
            Ok(None) => None,
            Err(error) => {
                self.rest = &[];
                Some(Err(error))
            }
        }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_record_length_is_refused_below_the_fixed_part_and_missing_only_at_the_end() {
        for missing in [&[][..], &[1], &[1, 0, 0]] {
            assert!(matches!(decode_record(missing), Ok(None)), "{missing:?}");
        }
        for short in [0i32, 5, 31, -1] {
            let mut bytes = short.to_le_bytes().to_vec();
            bytes.resize(64, 0);
            assert!(decode_record(&bytes).is_err(), "block size {short}");
            assert!(
                htsjdk_bam::BamRecord::decode(&bytes).is_err(),
                "block size {short}"
            );
        }
    }

    #[test]
    fn a_header_cut_anywhere_is_truncated_and_whole_is_read() {
        let text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:50\n";
        let mut bam = b"BAM\x01".to_vec();
        bam.extend_from_slice(&(text.len() as i32).to_le_bytes());
        bam.extend_from_slice(text);
        bam.extend_from_slice(&2i32.to_le_bytes());
        for (name, length) in [(&b"chr1\0"[..], 100i32), (&b"chr2\0"[..], 50)] {
            bam.extend_from_slice(&(name.len() as i32).to_le_bytes());
            bam.extend_from_slice(name);
            bam.extend_from_slice(&length.to_le_bytes());
        }
        for cut in 0..bam.len() {
            assert!(
                matches!(read_header(&bam[..cut]), Err(ReadError::Truncated)),
                "cut at {cut}"
            );
        }
        let (header, start) = read_header(&bam).unwrap();
        assert_eq!(start, bam.len());
        assert_eq!(header.sequences.len(), 2);
        assert_eq!(header.attributes.get("SO"), Some("coordinate"));
    }
}
