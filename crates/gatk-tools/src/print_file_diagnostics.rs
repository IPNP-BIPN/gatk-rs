//! `PrintFileDiagnostics`, ported from
//! `org.broadinstitute.hellbender.tools.PrintFileDiagnostics` and the analyzers under
//! `org.broadinstitute.hellbender.tools.filediagnostics` (GATK 4.6.2.0).
//!
//! An index printed as text. The BAI branch is `htsjdk.samtools.TextualBAMIndexWriter`, which no
//! other tool in this repository reaches, and it is the only place a `.bai` is written as anything
//! but bytes.
//!
//! # The analyzer is chosen by the name
//!
//! ```java
//! if (inputPath.isCram()) { ... } else if (hasExtension(CRAM_INDEX)) { ... }
//! else if (hasExtension(BAI_INDEX)) { ... } else { throw new RuntimeException(...); }
//! ```
//!
//! Nothing reads the file to decide, and the refusal quotes the RAW argument.
//!
//! # An empty reference is printed with different spacing
//!
//! `writeNullContent` writes `n_bin=0` and `n_intv=0` with no space after the `=`, where every
//! other line writes `n_bin= 4` with one. A port that formatted both the same way would differ
//! from the reference on any file with an unused contig.
//!
//! # The metadata bin is counted with the others and printed apart
//!
//! `n_bin` is the real bins plus one whenever the pseudo-bin is there, and the pseudo-bin is then
//! printed after every real bin, out of numeric order, always claiming two chunks: the first pair
//! is offsets, the second is the aligned and unaligned counts printed in the same hexadecimal.
//!
//! # A CRAM is walked, not decoded
//!
//! Every container, slice and block is described from its header. Only the SAM header's block and
//! the compression headers are opened, so the memory a run needs is one block's.

use std::io::{Read, Write};
use std::ops::Range;

use htsjdk_bam::index::{read_bai, BaiParseError, BamIndex};
use htsjdk_bam::tag::{TagReadError, Tags};
use htsjdk_cram::block::{BlockHeader, CompressionMethod, ContentType};
use htsjdk_cram::compression_header::CompressionHeader;
use htsjdk_cram::container::{ContainerHeader, FILE_DEFINITION_LENGTH, MAGIC};
use htsjdk_cram::encoding_factory::{create_encoding, DataSeriesType, Encoding};
use htsjdk_cram::encoding_map::{DataSeries, EncodingDescriptor, DATA_SERIES};
use htsjdk_cram::file::{decompress, FileError};
use htsjdk_cram::slice_header::{
    SliceHeader, EMBEDDED_REFERENCE_ABSENT, MULTIPLE_REFERENCE_ID, UNMAPPED_UNPLACED_ID,
};
use htsjdk_cram::tag_encoding_map::int_to_name_type_4;
use md5::{Digest, Md5};

use crate::htsget_reader::java_base64_encode;

/// Which analyzer the name selects.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Analyzer {
    Cram,
    Crai,
    Bai,
}

/// What the run refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DiagnosticsError {
    /// An extension no analyzer claims, which quotes the raw argument.
    Unsupported { raw: String },
    /// The `.bai` could not be read.
    Unreadable { detail: String },
    /// What htsjdk throws on a CRAM or an index it cannot walk, by class and message.
    Thrown {
        class: &'static str,
        message: Option<String>,
    },
}

fn thrown(class: &'static str, message: impl Into<String>) -> DiagnosticsError {
    // `htsjdk-cram` names some of its refusals without their package.
    let class = match class {
        "ArrayIndexOutOfBoundsException" => "java.lang.ArrayIndexOutOfBoundsException",
        "CRAMException" => "htsjdk.samtools.cram.CRAMException",
        "IllegalArgumentException" => "java.lang.IllegalArgumentException",
        "NegativeArraySizeException" => "java.lang.NegativeArraySizeException",
        "NumberFormatException" => "java.lang.NumberFormatException",
        "RuntimeEOFException" => "htsjdk.samtools.util.RuntimeEOFException",
        "RuntimeException" => "java.lang.RuntimeException",
        "RuntimeIOException" => "htsjdk.samtools.util.RuntimeIOException",
        "SAMFormatException" => "htsjdk.samtools.SAMFormatException",
        qualified => qualified,
    };
    DiagnosticsError::Thrown {
        class,
        message: Some(message.into()),
    }
}

impl From<FileError> for DiagnosticsError {
    fn from(error: FileError) -> Self {
        match error {
            FileError::Truncated => DiagnosticsError::Thrown {
                class: error.java_exception(),
                message: None,
            },
            _ => thrown(error.java_exception(), error.message()),
        }
    }
}

impl From<TagReadError> for DiagnosticsError {
    fn from(error: TagReadError) -> Self {
        match error {
            TagReadError::BufferUnderflow => DiagnosticsError::Thrown {
                class: "java.nio.BufferUnderflowException",
                message: None,
            },
            _ => thrown(error.java_exception(), error.message()),
        }
    }
}

impl From<std::io::Error> for DiagnosticsError {
    fn from(error: std::io::Error) -> Self {
        thrown("htsjdk.samtools.util.RuntimeIOException", error.to_string())
    }
}

impl DiagnosticsError {
    pub fn java_class(&self) -> &'static str {
        match self {
            DiagnosticsError::Unsupported { .. } => "java.lang.RuntimeException",
            DiagnosticsError::Unreadable { .. } => "htsjdk.samtools.SAMException",
            DiagnosticsError::Thrown { class, .. } => class,
        }
    }

    /// `getMessage()`, which an end of file reached mid-structure does not have.
    pub fn message(&self) -> Option<String> {
        match self {
            DiagnosticsError::Unsupported { raw } => {
                Some(format!("Unsupported diagnostic file type: {raw}"))
            }
            DiagnosticsError::Unreadable { detail } => Some(detail.clone()),
            DiagnosticsError::Thrown { message, .. } => message.clone(),
        }
    }
}

/// `HTSAnalyzerFactory.getFileAnalyzer`, which reads the name and nothing else.
pub fn analyzer_for(raw: &str) -> Result<Analyzer, DiagnosticsError> {
    if raw.ends_with(".cram") {
        Ok(Analyzer::Cram)
    } else if raw.ends_with(".crai") {
        Ok(Analyzer::Crai)
    } else if raw.ends_with(".bai") {
        Ok(Analyzer::Bai)
    } else {
        Err(DiagnosticsError::Unsupported {
            raw: raw.to_string(),
        })
    }
}

/// `BAIAnalyzer.doAnalysis`: the whole report of one `.bai`.
pub fn bai_report(bai: &[u8]) -> Result<String, DiagnosticsError> {
    let index = read_bai(bai).map_err(|error| DiagnosticsError::Unreadable {
        detail: match error {
            BaiParseError::NotABai => "Not a BAM index file".to_string(),
            BaiParseError::Truncated => "Truncated BAM index file".to_string(),
        },
    })?;
    Ok(render(&index))
}

/// `TextualBAMIndexWriter` over an index already read.
///
/// The renderer moved to `htsjdk-bam::textual_index`: the format is htsjdk's, not this tool's, and
/// it is measured there against the reference over the same `.bai` files the index suite measures
/// as bytes. This tool keeps the analyzer that chooses it and the refusal that names the argument.
pub fn render(index: &BamIndex) -> String {
    htsjdk_bam::textual_index::render(index)
}

/// The `DataSeries` constants' own names, in declaration order.
const SERIES_NAMES: [&str; 32] = [
    "BF_BitFlags",
    "CF_CompressionBitFlags",
    "RI_RefId",
    "RL_ReadLength",
    "AP_AlignmentPositionOffset",
    "RG_ReadGroup",
    "RN_ReadName",
    "NF_RecordsToNextFragment",
    "MF_MateBitFlags",
    "NS_NextFragmentReferenceSequenceID",
    "NP_NextFragmentAlignmentStart",
    "TS_InsertSize",
    "TL_TagIdList",
    "TC_TagCount",
    "TN_TagNameAndType",
    "MQ_MappingQualityScore",
    "FN_NumberOfReadFeatures",
    "FP_FeaturePosition",
    "FC_FeatureCode",
    "BB_Bases",
    "QQ_scores",
    "BA_Base",
    "QS_QualityScore",
    "BS_BaseSubstitutionCode",
    "IN_Insertion",
    "DL_DeletionLength",
    "RS_RefSkip",
    "SC_SoftClip",
    "PD_padding",
    "HC_HardClip",
    "TM_TestMark",
    "TV_TestMark",
];

/// `CRAIAnalyzer.doAnalysis`: every entry of a `.crai`, which is gzipped text.
pub fn crai_report(crai: impl Read, out: &mut impl Write) -> Result<(), DiagnosticsError> {
    let unreadable = |_| {
        thrown(
            "RuntimeIOException",
            "Error reading CRAI index from output stream",
        )
    };
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(crai)
        .read_to_string(&mut text)
        .map_err(unreadable)?;
    let entries = text
        .lines()
        .map(htsjdk_cram::crai::CraiEntry::parse)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|error| thrown(error.java_exception(), error.message()))?;
    writeln!(
        out,
        "\nSeqId AlignmentStart AlignmentSpan ContainerOffset SliceOffset SliceSize\n"
    )?;
    for entry in entries {
        writeln!(out, "{}", entry.serialize())?;
    }
    writeln!(out)?;
    Ok(())
}

/// The file, read forward, with a window on what comes next.
struct Stream<R> {
    input: R,
    ahead: Vec<u8>,
    position: u64,
}

impl<R: Read> Stream<R> {
    /// The next `size` bytes, or as many as the file still has.
    fn peek(&mut self, size: usize) -> std::io::Result<&[u8]> {
        if let Some(missing) = size.checked_sub(self.ahead.len()) {
            (&mut self.input)
                .take(missing as u64)
                .read_to_end(&mut self.ahead)?;
        }
        Ok(&self.ahead[..size.min(self.ahead.len())])
    }

    fn skip(&mut self, size: usize) {
        self.ahead.drain(..size.min(self.ahead.len()));
        self.position += size as u64;
    }

    fn container_header(&mut self, major: u8) -> Result<ContainerHeader, DiagnosticsError> {
        let mut window = 4096;
        loop {
            let bytes = self.peek(window)?;
            let whole = bytes.len() < window;
            match ContainerHeader::read(bytes, major) {
                // A header cut by the window reads as one cut by the end of the file.
                Ok(header) if whole || header.byte_length <= window => {
                    self.skip(header.byte_length);
                    check_context(header.reference_context_id)?;
                    return Ok(header);
                }
                Err(_) if whole => return Err(FileError::Truncated.into()),
                _ => window *= 2,
            }
        }
    }

    /// The header and the compressed content of the next block.
    fn block(&mut self, major: u8) -> Result<(BlockHeader, Vec<u8>), DiagnosticsError> {
        // Two bytes and three ITF8 integers of five at most.
        let header = BlockHeader::read(self.peek(17)?);
        let total = header.map_or(17, |header| header.total_length(major));
        let bytes = self.peek(total)?;
        let (header, content) = read_block(bytes, major)?;
        let content = bytes[content].to_vec();
        self.skip(total);
        Ok((header, content))
    }
}

/// `Block.read` over what follows in the file, no less of it than the block: its header and where its
/// compressed content lies, whose checksum is verified.
pub fn read_block(
    bytes: &[u8],
    major: u8,
) -> Result<(BlockHeader, Range<usize>), DiagnosticsError> {
    // `InputStream.read()` answers -1 past the end, and that is what htsjdk looks up.
    let id = |at: usize| bytes.get(at).map_or(-1, |byte| i32::from(*byte));
    for (kind, id, known) in [
        (
            "BlockCompressionMethod",
            id(0),
            CompressionMethod::from_id(id(0)).is_some(),
        ),
        (
            "BlockContentType",
            id(1),
            ContentType::from_id(id(1)).is_some(),
        ),
    ] {
        if !known {
            return Err(thrown(
                "CRAMException",
                format!("Could not find {kind} for: {id}"),
            ));
        }
    }
    let header = BlockHeader::read(bytes).map_err(FileError::from)?;
    let content = header.byte_length..header.byte_length + header.compressed_size.max(0) as usize;
    if bytes.len() < content.end {
        // htsjdk's checksum stream counts the -1 of the end of the file as a length.
        return Err(match major {
            ..3 => FileError::Truncated.into(),
            _ => DiagnosticsError::Thrown {
                class: "java.lang.ArrayIndexOutOfBoundsException",
                message: None,
            },
        });
    }
    if major >= 3 {
        let mut expected = flate2::Crc::new();
        expected.update(&bytes[..content.end]);
        let expected = expected.sum();
        // A checksum cut short is not an end of file either: its missing bytes read as -1.
        let mut found = [0xff; 4];
        let checksum = &bytes[content.end..bytes.len().min(content.end + 4)];
        found[..checksum.len()].copy_from_slice(checksum);
        let found = u32::from_le_bytes(found);
        if found != expected {
            return Err(thrown(
                "RuntimeException",
                format!("Block CRC32 mismatch, actual: {found:04x} expected: {expected:04x}"),
            ));
        }
    }
    if header.content_type() != Some(ContentType::External) && header.content_id != 0 {
        return Err(thrown(
            "CRAMException",
            "Cannot set a Content ID for non-external blocks.",
        ));
    }
    Ok((header, content))
}

/// `Block.getRawContent`, which a compressed block refuses.
fn check_raw(block: &BlockHeader) -> Result<(), DiagnosticsError> {
    match block.method() {
        Some(CompressionMethod::Raw) => Ok(()),
        _ => Err(thrown(
            "IllegalArgumentException",
            "getRawContent should only be called on blocks with RAW compression method",
        )),
    }
}

/// `new ReferenceContext(int)`.
fn check_context(reference: i32) -> Result<(), DiagnosticsError> {
    match reference < MULTIPLE_REFERENCE_ID {
        true => Err(thrown(
            "CRAMException",
            format!("Invalid reference sequence ID: {reference}"),
        )),
        false => Ok(()),
    }
}

/// `CRAMAnalyzer.doAnalysis`: the header, then up to `count_limit` containers, then the totals.
///
/// What was written before a refusal stays written, as the reference's unbuffered stream leaves it.
pub fn cram_report(
    name: &str,
    cram: impl Read,
    count_limit: i64,
    out: &mut impl Write,
) -> Result<(), DiagnosticsError> {
    let mut cram = Stream {
        input: cram,
        ahead: Vec::new(),
        position: 0,
    };
    let major = write_file_header(name, &mut cram, out)?;
    let mut totals = Totals::default();
    let mut containers = 0;
    while containers < count_limit {
        containers += 1;
        if !write_container(&mut cram, major, containers, &mut totals, out)? {
            break;
        }
    }

    writeln!(out, "\nTotal Record Count: {}", totals.records)?;
    writeln!(out, "\nCore Block(s) Total: {}\n", grouped(totals.core))?;
    writeln!(out, "External Data Series Totals (external block resolution - all core data encodings accrue to the core block):\n")?;
    for (series, size) in &totals.series {
        writeln!(out, "{}: {}", SERIES_NAMES[series.0], grouped(*size))?;
    }
    writeln!(out, "\nTag Series Distribution:\n")?;
    for (id, size) in &totals.tags {
        writeln!(out, "{id} ({}): {}", tag_name(*id), grouped(*size))?;
    }
    writeln!(out)?;
    Ok(())
}

/// Bytes per kind of block, each list in the order its first block came.
#[derive(Default)]
struct Totals {
    records: i64,
    core: i64,
    series: Vec<(DataSeries, i64)>,
    tags: Vec<(i32, i64)>,
}

fn accrue<K: PartialEq>(sizes: &mut Vec<(K, i64)>, key: K, size: i64) {
    match sizes.iter_mut().find(|(held, _)| *held == key) {
        Some((_, total)) => *total += size,
        None => sizes.push((key, size)),
    }
}

/// `CramIO.readCramHeader`: the version at the start of a CRAM, of which `definition` is all there
/// is when it is shorter than a definition.
pub fn read_cram_version(definition: &[u8]) -> Result<(u8, u8), DiagnosticsError> {
    if !definition.starts_with(MAGIC) {
        return Err(thrown(
            "RuntimeException",
            "Input does not have a valid CRAM header.",
        ));
    }
    let version = |at: usize| definition.get(at).map_or(-1, |byte| i32::from(*byte));
    let (major, minor) = (version(4), version(5));
    if !matches!((major, minor), (2, 1) | (3, 0) | (3, 1)) {
        return Err(thrown(
            "RuntimeException",
            format!("CRAM version {major}.{minor} is not supported"),
        ));
    }
    if definition.len() < FILE_DEFINITION_LENGTH {
        return Err(thrown("RuntimeIOException", "java.io.EOFException"));
    }
    Ok((major as u8, minor as u8))
}

/// `analyzeCRAMHeader`, which returns the major version the blocks are read by.
fn write_file_header(
    name: &str,
    cram: &mut Stream<impl Read>,
    out: &mut impl Write,
) -> Result<u8, DiagnosticsError> {
    let definition = cram.peek(FILE_DEFINITION_LENGTH)?.to_vec();
    let (major, minor) = read_cram_version(&definition)?;
    cram.skip(FILE_DEFINITION_LENGTH);
    writeln!(out, "\nCRAM File: {name}")?;
    writeln!(out, "CRAM Version: {major}.{minor}")?;
    writeln!(
        out,
        "CRAM ID Contents: {}",
        java_base64_encode(&definition[6..])
    )?;

    let container = cram.container_header(major)?;
    let end = cram.position + container.blocks_byte_size.max(0) as u64;
    // From version 3 the container is read whole. A 2.1 file's size can be short, so there the
    // block alone says where the container ends.
    let size = container.blocks_byte_size.max(0) as usize;
    if major >= 3 && cram.peek(size)?.len() < size {
        return Err(FileError::Truncated.into());
    }
    let (block, content) = cram.block(major)?;
    if major >= 3 {
        // samtools pads the container after the block.
        cram.skip(end.saturating_sub(cram.position) as usize);
    }
    let method = block.method().ok_or(FileError::UnsupportedCompression {
        method: block.method,
    })?;
    let text = decompress(method, &content, block.uncompressed_size)?;
    let (length, text) = text.split_at_checked(4).ok_or(FileError::Truncated)?;
    let length = i32::from_le_bytes(length.try_into().expect("four bytes")).max(0) as usize;
    let text = text.get(..length).ok_or(FileError::Truncated)?;
    let header = htsjdk_bam::reader::parse_header_text(&String::from_utf8_lossy(text));

    // `new SAMFileHeader()` sets the version before the text is read, so it leads and is always there.
    let given = header.attributes.get("VN").unwrap_or("1.6");
    let mut attributes = format!("VN={given}");
    for (key, value) in header.attributes.iter().filter(|(key, _)| *key != "VN") {
        attributes += &format!(", {key}={value}");
    }
    writeln!(out, "\nSAMFileHeader{{{attributes}}}")?;

    let mut md5 = Md5::new();
    for (index, sequence) in header.sequences.iter().enumerate() {
        if index > 0 {
            md5.update(b" ");
        }
        match sequence.attributes.get("M5") {
            Some(own) => md5.update(own),
            None => md5.update(format!("{}{}", sequence.name, sequence.length)),
        }
    }
    let md5 = match header.sequences.is_empty() {
        true => String::new(),
        false => hex(&md5.finalize()),
    };
    writeln!(
        out,
        "SAMSequenceDictionary:( sequences:{} length:{}  md5:{md5})",
        header.sequences.len(),
        header
            .sequences
            .iter()
            .map(|sequence| i64::from(sequence.length))
            .sum::<i64>(),
    )?;
    for (index, sequence) in header.sequences.iter().enumerate() {
        let mut others: Vec<&str> = Vec::new();
        for other in sequence
            .attributes
            .get("AN")
            .iter()
            .flat_map(|names| names.split(','))
        {
            if !others.contains(&other) {
                others.push(other);
            }
        }
        writeln!(
            out,
            "SAMSequenceRecord(name={},length={},dict_index={index},assembly={},alternate_names=[{}])",
            sequence.name,
            sequence.length,
            sequence.attributes.get("AS").unwrap_or("null"),
            others.join(", "),
        )?;
    }
    Ok(major)
}

/// `analyzeContainer`, which is false at the end-of-file container.
fn write_container(
    cram: &mut Stream<impl Read>,
    major: u8,
    number: i64,
    totals: &mut Totals,
    out: &mut impl Write,
) -> Result<bool, DiagnosticsError> {
    let offset = cram.position;
    let header = cram.container_header(major)?;
    let title = format!(
        "\n***Container #:{number} {}, nRecords={}, nBlocks={}, nBases={}, globalCounter={} byteOffset={offset}",
        alignment(header.reference_context_id, header.alignment_start, header.alignment_span),
        header.record_count,
        header.block_count,
        header.base_count,
        header.global_record_counter,
    );
    // The library asks for two of the five things htsjdk does.
    if header.is_eof()
        && matches!(header.blocks_byte_size, 11 | 15)
        && header.reference_context_id == UNMAPPED_UNPLACED_ID
        && header.block_count == 1
    {
        writeln!(out, "{title}")?;
        return Ok(false);
    }

    // The reference reads the container whole before it prints a line of it.
    let mut report = Vec::new();
    let (block, content) = cram.block(major)?;
    if block.content_type() != Some(ContentType::CompressionHeader) {
        return Err(thrown(
            "RuntimeIOException",
            format!(
                "Compression header block expected, found: {}",
                content_type_name(&block)
            ),
        ));
    }
    check_raw(&block)?;
    let compression = CompressionHeader::read_content(&content)
        .map_err(|error| thrown(error.java_exception(), error.message()))?;
    let series = write_encodings(&compression, &mut report)?;
    let mut single = None;
    for (index, landmark) in header.landmarks.iter().enumerate() {
        let next = header.landmarks.get(index + 1);
        let size = next.unwrap_or(&header.blocks_byte_size) - landmark;
        let place = (index, *landmark, size);
        let reference = write_slice(cram, major, place, &series, totals, &mut report)?;
        if reference != MULTIPLE_REFERENCE_ID {
            single = single.or(Some(reference));
        }
    }
    if let (MULTIPLE_REFERENCE_ID, Some(id)) = (header.reference_context_id, single) {
        return Err(thrown(
            "CRAMException",
            format!("Found slice with reference context ({id}). Multi-reference container can only contain multi-ref slices."),
        ));
    }
    writeln!(out, "{title}")?;
    out.write_all(&report)?;
    Ok(true)
}

/// `analyzeCompressionHeader`, which returns the data series each external block belongs to.
fn write_encodings(
    header: &CompressionHeader,
    out: &mut impl Write,
) -> Result<Vec<(i32, DataSeries)>, DiagnosticsError> {
    writeln!(
        out,
        "Requires reference ({}); Preserved read names ({}); APDelta ({})",
        header.preservation.reference_required,
        header.preservation.preserve_read_names,
        header.preservation.ap_delta
    )?;
    writeln!(out, "\nData Series Encodings:\n")?;
    let mut by_content_id = Vec::new();
    for (index, (canonical, value_type, _)) in DATA_SERIES.iter().enumerate() {
        let series = DataSeries(index);
        let label = format!("DataSeries ({canonical}/{})", SERIES_NAMES[index]);
        let Some(descriptor) = header.encodings.get(series) else {
            writeln!(out, "{label:<50} not present")?;
            continue;
        };
        let value_type = match value_type.name() {
            "BYTE" => DataSeriesType::Byte,
            "INT" => DataSeriesType::Int,
            "LONG" => DataSeriesType::Long,
            _ => DataSeriesType::ByteArray,
        };
        let encoding = encoding(value_type, descriptor)?;
        // The other encodings write to the core block, in part or in full.
        match encoding {
            Encoding::ExternalByte(id)
            | Encoding::ExternalInteger(id)
            | Encoding::ExternalLong(id)
            | Encoding::ExternalByteArray(id)
            | Encoding::ByteArrayStop { content_id: id, .. } => by_content_id.push((id, series)),
            _ => {}
        }
        writeln!(
            out,
            "{label:<50} {} ({})",
            descriptor.id.name(),
            encoding.describe()
        )?;
    }
    writeln!(out, "\nTag Encodings:")?;
    for id in header.tag_encodings.keys() {
        let descriptor = header.tag_encodings.get(id).expect("a key of the map");
        let encoding = encoding(DataSeriesType::ByteArray, descriptor)?;
        writeln!(
            out,
            "{:<50} {} ({})",
            format!("Content ID/Tag ({id}/{})", tag_name(id)),
            descriptor.id.name(),
            encoding.describe()
        )?;
    }
    Ok(by_content_id)
}

fn encoding(
    value_type: DataSeriesType,
    descriptor: &EncodingDescriptor,
) -> Result<Encoding, DiagnosticsError> {
    create_encoding(value_type, descriptor.id, &descriptor.parameters)
        .map_err(|error| thrown(error.java_exception(), error.message()))
}

/// `analyzeSlice`, given the slice's index, landmark and size in its container. Returns its
/// reference context.
fn write_slice(
    cram: &mut Stream<impl Read>,
    major: u8,
    (index, landmark, size): (usize, i32, i32),
    series: &[(i32, DataSeries)],
    totals: &mut Totals,
    out: &mut impl Write,
) -> Result<i32, DiagnosticsError> {
    let (header_block, content) = cram.block(major)?;
    if header_block.content_type() != Some(ContentType::MappedSlice) {
        return Err(thrown(
            "RuntimeException",
            format!(
                "Slice Header Block expected, found:  {}",
                content_type_name(&header_block)
            ),
        ));
    }
    check_raw(&header_block)?;
    let slice = SliceHeader::read(&content).map_err(FileError::from)?;
    check_context(slice.reference_context_id)?;
    if major >= 3 {
        // Nothing of the tags is printed, but the reference decodes them.
        Tags::read(&slice.tags)?;
    }
    let mut core = None;
    let mut externals = std::collections::BTreeMap::new();
    for _ in 0..slice.block_count {
        let (block, _) = cram.block(major)?;
        match block.content_type() {
            Some(ContentType::Core) if core.is_some() => {
                return Err(thrown(
                    "IllegalArgumentException",
                    "Can't reset slice core block",
                ))
            }
            Some(ContentType::Core) => core = Some(block),
            Some(ContentType::External) => {
                let id = block.content_id;
                if externals.insert(id, block).is_some() {
                    return Err(thrown(
                        "CRAMException",
                        format!("Attempt to add a duplicate block (id {id} of type EXTERNAL) to compression header encoding map. Existing block is of type EXTERNAL."),
                    ));
                }
            }
            _ => {
                return Err(thrown(
                    "RuntimeException",
                    format!(
                        "Not a slice block, content type id {}",
                        content_type_name(&block)
                    ),
                ))
            }
        }
    }
    let core = core.ok_or_else(|| {
        thrown(
            "CRAMException",
            "A core block is required in a CRAM stream but none was found.",
        )
    })?;
    if slice.embedded_reference_content_id != EMBEDDED_REFERENCE_ABSENT
        && !externals.contains_key(&slice.embedded_reference_content_id)
    {
        return Err(thrown(
            "IllegalArgumentException",
            "Embedded reference block must be non-null cannot be null.",
        ));
    }

    // The three counts are only ever set on a slice built from records, so a slice read has none.
    writeln!(
        out,
        "\n******Slice #: {} slice: {} globalRecordCounter={}, nRecords={}, sliceHeaderOffset={landmark}, sizeOfBlocks={size}, landmark={index}, mapped/unmapped/unplaced: 0/0/0, md5={}",
        index + 1,
        alignment(slice.reference_context_id, slice.alignment_start, slice.alignment_span),
        slice.global_record_counter,
        slice.record_count,
        hex(&slice.reference_md5),
    )?;
    writeln!(out, "{:<50} {}", "Header block ", describe(&header_block))?;
    writeln!(out, "{:<50} {}", "Core block ", describe(&core))?;
    if slice.embedded_reference_content_id != EMBEDDED_REFERENCE_ABSENT {
        writeln!(
            out,
            "Embedded reference block ID {}",
            slice.embedded_reference_content_id
        )?;
    }
    totals.core += i64::from(core.compressed_size);
    totals.records += i64::from(slice.record_count);
    for (id, block) in &externals {
        let size = i64::from(block.compressed_size);
        // Two series can share a block: the map keeps the last one put.
        let label = match series.iter().rfind(|(held, _)| held == id) {
            Some((_, series)) => {
                accrue(&mut totals.series, *series, size);
                series.canonical_name().to_string()
            }
            None => {
                accrue(&mut totals.tags, *id, size);
                id.to_string()
            }
        };
        writeln!(
            out,
            "{:<50} {}",
            format!("External Block ({label}):"),
            describe(block)
        )?;
    }
    Ok(slice.reference_context_id)
}

/// `AlignmentContext.toString`.
fn alignment(reference: i32, start: i32, span: i32) -> String {
    let sequence = match reference {
        MULTIPLE_REFERENCE_ID => "MULTIPLE_REFERENCE".to_string(),
        UNMAPPED_UNPLACED_ID => "UNMAPPED_UNPLACED".to_string(),
        id => format!("SINGLE_REFERENCE: {id}"),
    };
    format!("sequenceId={sequence}, start={start}, span={span}")
}

/// `Block.toString`.
fn describe(block: &BlockHeader) -> String {
    format!(
        "method={}, type={}, id={}, raw size={}, compressed size={}",
        block.method().map_or("null", |method| method.name()),
        content_type_name(block),
        block.content_id,
        block.uncompressed_size,
        block.compressed_size
    )
}

/// The `BlockContentType` constant's name.
fn content_type_name(block: &BlockHeader) -> &'static str {
    match block.content_type() {
        Some(ContentType::FileHeader) => "FILE_HEADER",
        Some(ContentType::CompressionHeader) => "COMPRESSION_HEADER",
        Some(ContentType::MappedSlice) => "MAPPED_SLICE",
        Some(ContentType::Reserved) => "RESERVED",
        Some(ContentType::External) => "EXTERNAL",
        Some(ContentType::Core) => "CORE",
        None => "null",
    }
}

/// `ReadTag.intToNameType4Bytes`.
fn tag_name(id: i32) -> String {
    int_to_name_type_4(id).iter().map(|b| *b as char).collect()
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// `%,d`.
fn grouped(value: i64) -> String {
    let digits = value.to_string();
    let mut text = String::new();
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            text.push(',');
        }
        text.push(digit);
    }
    text
}
