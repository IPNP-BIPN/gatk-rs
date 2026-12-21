//! Reads outputs written as `GATKTool.createSAMWriter` writes them: SAM, BAM or CRAM by the
//! output's name.
//!
//! The walkers here build their output as a finished BAM, in memory or in a scratch file, so this
//! module takes that BAM and writes what htsjdk 5.0.0's `SAMFileWriterFactory.makeWriter` would
//! have written instead: the BAM as it is, its records as SAM text for a `.sam` name, or as
//! htsjdk's CRAM 3.1 for a `.cram` name, a record at a time. Re-reading the BAM costs a decode, and
//! keeps every tool's own writer as it is; the header and records the BAM carries are the ones
//! `createSAMWriter` was handed.
//!
//! # What `createSAMWriter` checks, in its order
//!
//! * a `.cram` output without `-R` is `MISSING_REFERENCE_FOR_CRAM`, before any file exists;
//! * `ReadUtils.getCRAMVersion` reads `--output-cram-version` for EVERY output, so a value that
//!   is neither `3.0` nor `3.1` refuses a BAM run too;
//! * `createCommonSAMWriter` drops the index of a header that is not `SO:coordinate`.
//!
//! # Where the companions go
//!
//! * a BAM's index: `BAMFileWriter.createBamIndex` strips a trailing `.bam` and appends `.bai`,
//!   so `out.bam` is indexed by `out.bai` but `out.tmp` by `out.tmp.bai`;
//! * a CRAM's index: `IOUtil.addExtension(output, ".bai")`, `out.cram.bai`, built by
//!   `CRAMBAIIndexer` from the containers;
//! * a SAM text file has no index of any kind;
//! * the digest, for all three: `Md5CalculatingOutputStream` over the bytes written, in
//!   `<output>.md5`.

use super::*;

/// `MISSING_REFERENCE_FOR_CRAM`: `MissingReference(message, true)` appends where `-R` goes.
const MISSING_REFERENCE_FOR_CRAM: &str = "A reference file is required when using CRAM files.  \
     A reference is specified with the -R command line argument.";

/// The CRAM minor version `ReadUtils.getCRAMVersion` returns for `--output-cram-version`, or its
/// `BadInput` refusal. The default is `GATKConfig.outputCramVersion()`, which is `3.1`.
pub(super) fn cram_minor_version(parser: &Parser) -> Result<u8, Thrown> {
    let version = argument(parser, "output-cram-version").unwrap_or_else(|| "3.1".to_string());
    match version.trim() {
        "3.0" => Ok(0),
        "3.1" => Ok(1),
        _ => Err(Thrown::user(format!(
            "Bad input: Unsupported CRAM version '{version}'. Supported values are '3.0' and '3.1'."
        ))),
    }
}

/// The index `BAMFileWriter` writes beside a BAM named `output`.
pub(super) fn bam_index_path(output: &str) -> String {
    format!("{}.bai", output.strip_suffix(".bam").unwrap_or(output))
}

/// `Path.toUri().toString()`, the id `SAMFileWriterFactory` gives a CRAM it writes to a file.
fn file_id(output: &str) -> String {
    funcotator::java_file_uri(output)
}

pub(crate) fn write_file(path: &str, bytes: &[u8]) -> Result<(), Thrown> {
    std::fs::write(path, bytes)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("could not write {path}: {error}")))
}

/// The writer options every CRAM here is written under: `minor_version` from
/// `--output-cram-version`, and the GZIP blocks deflated by `java.util.zip.Deflater`, which is what
/// htsjdk 5.0.0's `new DeflaterFactory()` returns under `-Dsamjdk.use_libdeflate=false`, the
/// property the pinned oracle runs every tool under (`default_java_props` in the manifest).
/// `--use-jdk-deflater` does not reach it: GATK's flag only swaps the BGZF factory. The SAM header
/// block is at `samjdk.compression_level`, which GATK's configuration sets to 2.
pub(crate) fn cram_options(minor_version: u8) -> htsjdk_cram::writer::WriterOptions {
    let level = std::env::var(gatk_tools::gatk_config::COMPRESSION_LEVEL).ok();
    htsjdk_cram::writer::WriterOptions {
        minor_version,
        gzip: htsjdk_cram::gzip::Deflater::Jdk,
        header_gzip_level: gatk_tools::gatk_config::compression_level(level.as_deref()) as i32,
    }
}

/// `header` and `records` as htsjdk's `CRAMFileWriter` writes them to `output` against the
/// reference `reference`, with the `.bai` `CRAMBAIIndexer` builds when `index` is set. A writer
/// that refuses leaves both files there and empty, as the streams it opened first do in Java.
///
/// With no reference, which only a Picard tool reaches, the writer has htsjdk's
/// `CRAMLazyReferenceSource`, which refuses the first mapped record in its own words.
pub(crate) fn write_cram(
    output: &str,
    reference: Option<&str>,
    header: &SamHeader,
    records: &[BamRecord],
    index: bool,
    minor_version: u8,
) -> Result<Vec<u8>, Thrown> {
    let index_path = format!("{output}.bai");
    let mut source: Box<dyn htsjdk_cram::reader::ReferenceSource> = match reference {
        Some(path) => Box::new(htsjdk_cram::reader::FastaReference::open(
            std::path::Path::new(path),
        )),
        None => Box::new(htsjdk_cram::reader::LazyReference),
    };
    let written = htsjdk_cram::writer::write_cram_with(
        header,
        records,
        &file_id(output),
        source.as_mut(),
        cram_options(minor_version),
        index,
    );
    let (cram, bai) = match written {
        Ok(written) => written,
        Err(error) => {
            if index {
                write_file(&index_path, &[])?;
            }
            write_file(output, &[])?;
            return Err(Thrown::non_user(error.java_exception(), error.message()));
        }
    };
    write_file(output, &cram)?;
    if let Some(bai) = bai {
        write_file(&index_path, &bai)?;
    }
    Ok(cram)
}

/// [`write_cram`] a container at a time, over records that are not all in memory.
fn write_cram_stream(
    output: &str,
    reference: &str,
    source: &ReadsDataSource,
    index: bool,
    minor_version: u8,
) -> Result<(), Thrown> {
    let index_path = format!("{output}.bai");
    let mut fasta = htsjdk_cram::reader::FastaReference::open(std::path::Path::new(reference));
    let mut writer = htsjdk_cram::writer::CramWriter::with_options(
        source.header(),
        &file_id(output),
        &mut fasta,
        cram_options(minor_version),
    );
    if index {
        writer = writer.with_index();
    }
    let mut out = OutputFile::create(output)?;
    let refused = |error: htsjdk_cram::reader::CramError| {
        if index {
            write_file(&index_path, &[])?;
        }
        write_file(output, &[])?;
        Err(Thrown::non_user(error.java_exception(), error.message()))
    };
    for record in source.records_all().map_err(reads_traversal_error)? {
        if let Err(error) = writer.write(record.map_err(reads_traversal_error)?) {
            return refused(error);
        }
        out.write(&writer.take_output())?;
    }
    let bai = match writer.finish() {
        Ok((rest, bai)) => {
            out.write(&rest)?;
            bai
        }
        Err(error) => return refused(error),
    };
    out.finish()?;
    if let Some(bai) = bai {
        write_file(&index_path, &bai)?;
    }
    Ok(())
}

/// The records of `source` as SAM text, a line at a time.
fn write_sam_stream(output: &str, source: &ReadsDataSource) -> Result<(), Thrown> {
    let mut header = source.header().clone();
    // `SAMTextHeaderCodec.encode(.., false)`: the text writer prints the current version.
    header.attributes.set(
        htsjdk_bam::header::VERSION_TAG,
        htsjdk_bam::header::CURRENT_VERSION,
    );
    let name_of = |index: i32| {
        usize::try_from(index)
            .ok()
            .and_then(|index| header.sequences.get(index))
            .map_or("*", |sequence| sequence.name.as_str())
    };
    let mut out = OutputFile::create(output)?;
    out.write(header.encode().as_bytes())?;
    let mut line = String::new();
    for record in source.records_all().map_err(reads_traversal_error)? {
        let record = record.map_err(reads_traversal_error)?;
        line.clear();
        htsjdk_bam::text::write_alignment_into(
            &record,
            name_of(record.reference_index),
            name_of(record.mate_reference_index),
            &mut line,
        )
        .ok_or_else(|| {
            Thrown::non_user(PORT_FAILURE, format!("could not write {output} as SAM"))
        })?;
        line.push('\n');
        out.write(line.as_bytes())?;
    }
    out.finish()
}

/// An output written as it is made, refused in [`write_file`]'s words.
struct OutputFile<'a> {
    path: &'a str,
    file: std::io::BufWriter<std::fs::File>,
}

impl<'a> OutputFile<'a> {
    fn create(path: &'a str) -> Result<Self, Thrown> {
        let file = std::fs::File::create(path).map_err(|error| could_not_write(path, error))?;
        Ok(OutputFile {
            path,
            file: std::io::BufWriter::with_capacity(1 << 20, file),
        })
    }

    fn write(&mut self, bytes: &[u8]) -> Result<(), Thrown> {
        std::io::Write::write_all(&mut self.file, bytes)
            .map_err(|error| could_not_write(self.path, error))
    }

    fn finish(mut self) -> Result<(), Thrown> {
        std::io::Write::flush(&mut self.file).map_err(|error| could_not_write(self.path, error))
    }
}

/// A walker's reads, written to `output` as `createSAMWriter`'s writer writes them, with the index
/// and digest beside it, so that neither the reads nor the output are held.
///
/// `write` writes the BAM to the path it is given, at the level and with the deflater given, digested
/// when the last says so. For a `.sam` or `.cram` output that BAM is a scratch file, and the text or
/// the CRAM is made from it a record at a time.
pub(super) fn write_walked(
    parser: &Parser,
    output: &str,
    write: impl FnOnce(
        &std::path::Path,
        u32,
        htsjdk_bgzf::Deflater,
        bool,
    ) -> Result<gatk_tools::sam_output::Written, Thrown>,
) -> Result<Option<String>, Thrown> {
    // `createSAMWriter` checks these before the file exists, and the version for a BAM too.
    cram_arguments(parser, output)?;
    if is_transcoded(output) {
        let scratch = reads_input::Scratch::new();
        let written = write(&scratch.0, 1, htsjdk_bgzf::Deflater::Gkl, false)?;
        let source = ReadsDataSource::open_unindexed(&scratch.0).map_err(reads_traversal_error)?;
        drop(scratch);
        return write_transcoded(parser, output, &source, written.index.is_some());
    }
    let (level, deflater) = output_compression(parser);
    let md5 = flag(parser, "create-output-bam-md5");
    let written = write(std::path::Path::new(output), level, deflater, md5)?;
    write_bam_companions(parser, output, written)
}

/// Whether `output` is text or CRAM, made from a finished BAM.
fn is_transcoded(output: &str) -> bool {
    output.ends_with(".sam") || output.ends_with(".cram")
}

/// The reference and minor version of a `.cram` output, none for another; refused as
/// `createSAMWriter` refuses them, before any file exists.
fn cram_arguments(parser: &Parser, output: &str) -> Result<Option<(String, u8)>, Thrown> {
    let reference = output
        .ends_with(".cram")
        .then(|| {
            argument(parser, "reference")
                .ok_or_else(|| Thrown::user(MISSING_REFERENCE_FOR_CRAM.to_string()))
        })
        .transpose()?;
    let minor_version = cram_minor_version(parser)?;
    Ok(reference.map(|reference| (reference, minor_version)))
}

/// The records of `source`, a finished BAM, as the SAM text or CRAM that `output` names.
fn write_transcoded(
    parser: &Parser,
    output: &str,
    source: &ReadsDataSource,
    index: bool,
) -> Result<Option<String>, Thrown> {
    match cram_arguments(parser, output)? {
        Some((reference, minor_version)) => {
            // htsjdk's writer builds an index only for a `SO:coordinate` file, whatever
            // `--create-output-bam-index` says.
            let index = index && gatk_tools::sam_output::indexes(source.header());
            write_cram_stream(output, &reference, source, index, minor_version)?;
        }
        None => write_sam_stream(output, source)?,
    }
    if flag(parser, "create-output-bam-md5") {
        let digest = std::fs::File::open(output)
            .and_then(gatk_tools::gather_bam_files::md5_of_reader)
            .map_err(|error| could_not_write(output, error))?;
        write_file(&format!("{output}.md5"), digest.as_bytes())?;
    }
    Ok(None)
}

/// A finished BAM written to `output` as `createSAMWriter`'s writer would have written its header
/// and records, with the index and digest beside it.
pub(super) fn write_reads(
    parser: &Parser,
    output: &str,
    bam: &[u8],
    bai: Option<Vec<u8>>,
) -> Result<Option<String>, Thrown> {
    if is_transcoded(output) {
        let source = ReadsDataSource::from_bam_bytes(std::path::Path::new(output), bam)
            .map_err(reads_traversal_error)?;
        return write_transcoded(parser, output, &source, bai.is_some());
    }
    cram_minor_version(parser)?;
    // htsjdk's writer builds an index only for a `SO:coordinate` file, whatever
    // `--create-output-bam-index` says: an unsorted or queryname file is written without one.
    let bai = bai.filter(|_| is_coordinate_sorted(bam));
    write_file(output, bam)?;
    if let Some(bai) = &bai {
        write_file(&bam_index_path(output), bai)?;
    }
    if flag(parser, "create-output-bam-md5") {
        let digest = format!("{output}.md5");
        write_file(
            &digest,
            gatk_tools::gather_bam_files::md5_file(bam).as_bytes(),
        )?;
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bam_index_replaces_only_a_bam_extension() {
        assert_eq!(bam_index_path("out/x.bam"), "out/x.bai");
        assert_eq!(bam_index_path("out/x.tmp"), "out/x.tmp.bai");
        assert_eq!(bam_index_path("out/x"), "out/x.bai");
    }
}
