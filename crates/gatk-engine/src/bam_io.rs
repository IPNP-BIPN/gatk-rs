//! Every BAM and SAM file gatk-rs reads or writes goes through here, so that the library underneath
//! changes in this one module (IPNP-BIPN/gatk-rs#1727). BAM is read by noodles-bam; its records
//! and headers are moved into htsjdk-bam's in-memory types by [`crate::bam_convert`], until the
//! gatk-engine `Read` type replaces them, and moved back by the same module to be written by
//! noodles-bam. The header text and the GATK rules on it (sort order, version) are htsjdk's.

use std::io::Write;

use htsjdk_bam::{BamRecord, SamHeader};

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

/// Why a record was not written.
#[derive(Debug)]
pub enum WriteError {
    /// A record the SAM specification forbids, named, with the rule it breaks. htsjdk writes these
    /// and GATK with it; noodles refuses them, and so does gatk-rs (IPNP-BIPN/gatk-rs#1727,
    /// docs/known-limits.md).
    Refused(String),
    Io(std::io::Error),
    /// The indexer refused the record (`BAMFileWriter.writeAlignment`): the record is written, the
    /// index is not.
    Index(String),
}

impl std::fmt::Display for WriteError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            WriteError::Refused(why) | WriteError::Index(why) => f.write_str(why),
            WriteError::Io(error) => write!(f, "{error}"),
        }
    }
}

impl std::error::Error for WriteError {}

/// `SAMFileWriterImpl.setHeader`: a recognised `SO` is kept, anything else becomes `unsorted`.
fn stamp_sort_order(header: &SamHeader) -> SamHeader {
    const RECOGNISED: [&str; 5] = [
        "unsorted",
        "queryname",
        "coordinate",
        "duplicate",
        "unknown",
    ];
    let mut stamped = header.clone();
    let order = match header.attributes.get("SO") {
        Some(value) if RECOGNISED.contains(&value) => value.to_string(),
        _ => "unsorted".to_string(),
    };
    stamped.set_sort_order(&order);
    stamped
}

/// `BAMFileWriter.writeHeader`: magic, the length-prefixed text, then the dictionary again in
/// binary (SAM spec 4.2). The text is htsjdk's, version replaced unless `keep_version`, as GATK
/// writes it; noodles would write its own serialisation of the header.
fn header_bytes(header: &SamHeader, keep_version: bool) -> Vec<u8> {
    let text = if keep_version {
        header.encode()
    } else {
        header.encode_replacing_version()
    };
    let text = crate::bam_convert::latin1_bytes(&text);
    let mut out = b"BAM\x01".to_vec();
    out.extend_from_slice(&(text.len() as i32).to_le_bytes());
    out.extend_from_slice(&text);
    out.extend_from_slice(&(header.sequences.len() as i32).to_le_bytes());
    for sequence in &header.sequences {
        let name = crate::bam_convert::latin1_bytes(&sequence.name);
        out.extend_from_slice(&((name.len() + 1) as i32).to_le_bytes());
        out.extend_from_slice(&name);
        out.push(0);
        out.extend_from_slice(&sequence.length.to_le_bytes());
    }
    out
}

/// The reference dictionary alone, which is what noodles' record encoder checks a record against.
fn dictionary(header: &SamHeader) -> noodles::sam::Header {
    use noodles::sam::header::record::value::{map::ReferenceSequence, Map};
    let mut builder = noodles::sam::Header::builder();
    for sequence in &header.sequences {
        // shortcut: a 0-length @SQ is read as length 1 here; only the count is checked on write.
        let length = std::num::NonZero::new(usize::try_from(sequence.length).unwrap_or(0))
            .unwrap_or(std::num::NonZero::<usize>::MIN);
        builder = builder.add_reference_sequence(
            crate::bam_convert::latin1_bytes(&sequence.name),
            Map::<ReferenceSequence>::new(length),
        );
    }
    builder.build()
}

/// What the SAM specification forbids and htsjdk writes anyway, refused here with the read named.
fn check(record: &BamRecord, references: usize) -> Result<(), WriteError> {
    let name = &record.read_name;
    let consumed = record.cigar.read_length() as usize;
    if !record.cigar.elements.is_empty()
        && !record.read_bases.is_empty()
        && consumed != record.read_bases.len()
    {
        return Err(WriteError::Refused(format!(
            "Read {name}: its CIGAR consumes {consumed} read bases and its SEQ holds {}; the SAM \
             specification (1.4, CIGAR) requires them equal, and the port does not write such a \
             record, which GATK does",
            record.read_bases.len()
        )));
    }
    for (what, index) in [
        ("reference", record.reference_index),
        ("mate reference", record.mate_reference_index),
    ] {
        if index < -1 || index >= references as i32 {
            return Err(WriteError::Refused(format!(
                "Read {name}: its {what} index {index} names no @SQ line of the header's \
                 {references}; the SAM specification (4.2, refID) requires -1 <= refID < n_ref, \
                 and the port does not write such a record, which GATK does"
            )));
        }
    }
    Ok(())
}

/// A BAM writer: the header on creation, then records, then [`BamOut::finish`]. noodles-bam
/// encodes the records.
///
/// shortcut: the BGZF stream and the `.bai` are still htsjdk-rs's, whose writer deflates blocks
/// in parallel and resolves the index's pointers at the end. noodles-bgzf's multithreaded writer
/// needs a `'static` sink and gives no virtual position, and its single-threaded one made
/// PrintReads on NA12878 chr20 take 41 s of wall time instead of 17 s. Move them when noodles has
/// both, or when the output sinks are owned.
pub struct BamOut<W: Write> {
    writer: noodles::bam::io::Writer<htsjdk_bgzf::BgzfWriter<W>>,
    dictionary: noodles::sam::Header,
    names: Vec<String>,
    lengths: Vec<i32>,
    record: noodles::sam::alignment::RecordBuf,
    indexer: Option<htsjdk_bam::index::BamIndexer>,
    index_dropped: bool,
}

impl<W: Write> BamOut<W> {
    /// At htsjdk's default compression.
    pub fn new(inner: W, header: &SamHeader) -> std::io::Result<Self> {
        Self::with_compression(
            inner,
            header,
            crate::bgzf::HTSJDK_COMPRESSION_LEVEL,
            htsjdk_bgzf::Deflater::default(),
        )
    }

    pub fn with_compression(
        inner: W,
        header: &SamHeader,
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> std::io::Result<Self> {
        let mut bgzf = htsjdk_bgzf::BgzfWriter::with_deflater(inner, level, deflater);
        bgzf.write_all(&header_bytes(&stamp_sort_order(header), false))?;
        Ok(Self {
            writer: noodles::bam::io::Writer::from(bgzf),
            dictionary: dictionary(header),
            names: header.sequences.iter().map(|s| s.name.clone()).collect(),
            lengths: header.sequences.iter().map(|s| s.length).collect(),
            record: Default::default(),
            indexer: None,
            index_dropped: false,
        })
    }

    /// Build the `.bai` while writing, returned by [`BamOut::finish_with_index`].
    pub fn with_index(mut self) -> Self {
        self.indexer = Some(htsjdk_bam::index::BamIndexer::new(self.lengths.clone()));
        self
    }

    /// `BAMFileWriter.writeAlignment`, after [`check`].
    pub fn write(&mut self, record: &BamRecord) -> Result<(), WriteError> {
        use noodles::sam::alignment::io::Write as _;
        check(record, self.names.len())?;
        crate::bam_convert::record_buf(record, &mut self.record)
            .map_err(|e| WriteError::Refused(format!("Read {}: {e}", record.read_name)))?;
        // Asked only when indexing: the pointer waits for no block in flight, and is resolved at
        // the end.
        let indexing = self.indexer.is_some();
        let pointer = |writer: &mut noodles::bam::io::Writer<htsjdk_bgzf::BgzfWriter<W>>| {
            if indexing {
                writer
                    .get_mut()
                    .logical_file_pointer()
                    .map_err(WriteError::Io)
            } else {
                Ok(0)
            }
        };
        let start = pointer(&mut self.writer)?;
        self.writer
            .write_alignment_record(&self.dictionary, &self.record)
            .map_err(|e| match e.kind() {
                std::io::ErrorKind::InvalidInput | std::io::ErrorKind::InvalidData => {
                    WriteError::Refused(format!("Read {}: {e}", record.read_name))
                }
                _ => WriteError::Io(e),
            })?;
        let end = pointer(&mut self.writer)?;
        if let Some(indexer) = &mut self.indexer {
            let chunk = htsjdk_bam::index::Chunk { start, end };
            let indexed = indexer.process(
                record.reference_index,
                record.alignment_start,
                record.alignment_end(),
                record.read_unmapped(),
                chunk,
            );
            if indexed.is_err() {
                // `BAMFileWriter.writeAlignment`: the record stays written, the index is dropped
                // and the error rethrown, so no index is written at all.
                self.indexer = None;
                self.index_dropped = true;
                return Err(WriteError::Index(format!(
                    "Exception when processing alignment for BAM index {}",
                    htsjdk_bam::text::sam_string(record, &self.names)
                )));
            }
        }
        Ok(())
    }

    pub fn finish(self) -> std::io::Result<W> {
        self.writer.into_inner().into_inner()
    }

    /// The file and its `.bai`; an empty `.bai` after [`WriteError::Index`], as htsjdk leaves.
    pub fn finish_with_index(self) -> std::io::Result<(W, Vec<u8>)> {
        let mut bgzf = self.writer.into_inner();
        if self.index_dropped {
            return Ok((bgzf.into_inner()?, Vec::new()));
        }
        let indexer = self.indexer.expect("with_index was not called");
        bgzf.finish()?;
        let index = indexer.finish_resolving(|pointer| bgzf.resolve_file_pointer(pointer));
        Ok((bgzf.into_inner()?, index))
    }
}

/// A BAM's header as BGZF blocks of its own, at htsjdk's default level, for a file whose records
/// are copied from another (`SAMFileHeader` reheading and headerless shards).
pub fn header_block(header: &SamHeader) -> std::io::Result<Vec<u8>> {
    header_block_with(
        header,
        crate::bgzf::HTSJDK_COMPRESSION_LEVEL,
        htsjdk_bgzf::Deflater::default(),
    )
}

/// [`header_block`] at a level: the header as htsjdk's reheader path writes it (version kept, no
/// sort order stamped), and no terminator, since the copied blocks follow.
pub fn header_block_with(
    header: &SamHeader,
    level: u32,
    _deflater: htsjdk_bgzf::Deflater,
) -> std::io::Result<Vec<u8>> {
    use crate::bgzf::WriterExt as _;
    let mut bgzf = crate::bgzf::writer(Vec::new(), level);
    bgzf.write_all(&header_bytes(header, true))?;
    bgzf.into_inner_without_terminator()
}

/// Records as BAM bytes, each with its block size first, for a writer that places records itself
/// (the Spark part files and their `.sbi`).
pub struct RecordEncoder {
    dictionary: noodles::sam::Header,
    references: usize,
    record: noodles::sam::alignment::RecordBuf,
}

impl RecordEncoder {
    pub fn new(header: &SamHeader) -> Self {
        Self {
            dictionary: dictionary(header),
            references: header.sequences.len(),
            record: Default::default(),
        }
    }

    pub fn encode(&mut self, record: &BamRecord, out: &mut Vec<u8>) -> Result<(), WriteError> {
        use noodles::sam::alignment::io::Write as _;
        check(record, self.references)?;
        crate::bam_convert::record_buf(record, &mut self.record)
            .map_err(|e| WriteError::Refused(format!("Read {}: {e}", record.read_name)))?;
        noodles::bam::io::Writer::from(out)
            .write_alignment_record(&self.dictionary, &self.record)
            .map_err(|e| WriteError::Refused(format!("Read {}: {e}", record.read_name)))
    }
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
