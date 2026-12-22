//! `GatherBamFiles.doWork`.
//!
//! Two paths, chosen by the inputs' NAMES (`BamFileIoUtils.isBamFile` reads the extension): every
//! input a `.bam` is `gatherWithBlockCopying`, the first file's header and every file's blocks;
//! anything else is `gatherNormally`, every record written again under the first file's header,
//! in the format the OUTPUT's name asks for.
//!
//! The reading and writing of records here is shared with `SetNmMdAndUqTags`.

use std::io::{Read, Seek, Write};

use gatk_barclay::Parser;
use gatk_engine::reads::{ReadsDataSource, ReadsError};
use gatk_tools::main_entry::{Thrown, PORT_FAILURE};
use gatk_tools::sam_output;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use super::add_comments_to_bam::block_copy;
use super::{absolute, assert_readable, assert_writable, thrown};
use crate::runners::reads_input::{open_reads_against, stringency};
use crate::runners::{
    argument, arguments, flag, is_coordinate_sorted, output_compression, reads_output,
    reads_traversal_error, rewrite_failure,
};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let inputs = unroll(&arguments(parser, "INPUT"))?;
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    for input in &inputs {
        assert_readable(input)?;
    }
    assert_writable(&output)?;
    let create_index = flag(parser, "CREATE_INDEX");
    let create_md5 = flag(parser, "CREATE_MD5_FILE");

    if !inputs.iter().all(|input| input.ends_with(".bam")) {
        let sources = inputs.iter().map(|input| read_reads(parser, input));
        let sources = sources.collect::<Result<Vec<_>, _>>()?;
        let records = sources.iter().flat_map(|source| {
            let (records, refused) = match source.records_all() {
                Ok(records) => (Some(records), None),
                Err(refused) => (None, Some(Err(refused))),
            };
            records.into_iter().flatten().chain(refused)
        });
        write_reads(parser, &output, sources[0].header(), records, |_| Ok(()))?;
        return Ok(0);
    }

    let compression = output_compression(parser);
    let failed = |path: &str, error: std::io::Error| {
        Thrown::non_user(PORT_FAILURE, format!("{path}: {error}"))
    };
    // Written as it is gathered, as `gatherWithBlockCopying` does: no input is held whole but one
    // past the first, whose header block has to be cut from its records.
    let mut out = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&output).map_err(|error| failed(&output, error))?,
    );
    for (index, input) in inputs.iter().enumerate() {
        let mut file = std::fs::File::open(input).map_err(|error| failed(input, error))?;
        let length = file.metadata().map_err(|error| failed(input, error))?.len();
        // `check_termination` looks no further back than the last 64 KiB.
        let tail_length = length.min(1 << 16);
        let mut tail = vec![0u8; tail_length as usize];
        file.seek(std::io::SeekFrom::Start(length - tail_length))
            .and_then(|_| file.read_exact(&mut tail))
            .map_err(|error| failed(input, error))?;
        let termination = gatk_engine::bgzf::check_termination(&tail);
        if termination == gatk_engine::bgzf::FileTermination::Defective {
            return Err(thrown(
                "htsjdk.samtools.SAMException",
                format!(
                    "file://{} does not have a valid GZIP block at the end of the file.",
                    absolute(input)
                ),
            ));
        }
        if index == 0 {
            // `block_copy` with no header to skip: the bytes up to the terminator, as they are.
            let end = if termination == gatk_engine::bgzf::FileTermination::HasTerminatorBlock {
                length - gatk_engine::bgzf::EOF_BLOCK.len() as u64
            } else {
                length
            };
            file.seek(std::io::SeekFrom::Start(0))
                .and_then(|_| std::io::copy(&mut (&mut file).take(end), &mut out))
                .map_err(|error| failed(&output, error))?;
        } else {
            let bam = std::fs::read(input).map_err(|error| failed(input, error))?;
            block_copy(&bam, true, true, compression, &mut out)
                .map_err(|error| Thrown::non_user(PORT_FAILURE, error))?;
        }
    }
    out.write_all(&gatk_engine::bgzf::EOF_BLOCK)
        .and_then(|()| out.flush())
        .map_err(|error| failed(&output, error))?;
    drop(out);
    if create_md5 {
        let digest = std::fs::File::open(&output)
            .and_then(gatk_tools::gather_bam_files::md5_of_reader)
            .map_err(|error| failed(&output, error))?;
        write(&format!("{output}.md5"), digest.as_bytes())?;
    }
    // `StreamInflatingIndexingOutputStream`, which indexes what went through it, and only under a
    // coordinate header: its `BAMIndexer` refuses anything else in a thread nobody joins.
    // shortcut: inputs whose concatenation goes back to an earlier reference kill that thread
    // mid-index, leaving only the references it finished; this writes the whole index. Truncate it
    // the same way if an array ever gathers out-of-order shards with CREATE_INDEX.
    if create_index {
        let out = std::fs::read(&output).map_err(|error| failed(&output, error))?;
        if is_coordinate_sorted(&out) {
            if let Ok(bai) = htsjdk_bam::build_index::build_bam_index(&out) {
                write(&index_path(&output), &bai)?;
            }
        }
    }
    Ok(0)
}

/// `IOUtil.unrollFiles(inputs, ".bam", ".sam", ".cram")`: an input of any other name is a list
/// of paths, one per line.
fn unroll(inputs: &[String]) -> Result<Vec<String>, Thrown> {
    let mut out = Vec::new();
    for input in inputs {
        if [".bam", ".sam", ".cram"]
            .iter()
            .any(|ext| input.ends_with(ext))
        {
            out.push(input.clone());
            continue;
        }
        let text = std::fs::read_to_string(input).map_err(|_| {
            thrown(
                "java.lang.IllegalArgumentException",
                format!("had trouble reading from file://{}", absolute(input)),
            )
        })?;
        let listed: Vec<String> = text
            .lines()
            .map(str::trim)
            .filter(|line| !line.is_empty())
            .map(str::to_string)
            .collect();
        out.extend(unroll(&listed)?);
    }
    Ok(out)
}

/// `SamReaderFactory.open` with the run's reference and stringency.
pub(super) fn read_reads(parser: &Parser, path: &str) -> Result<ReadsDataSource, Thrown> {
    // `new ReferenceSource(null)` finds no sequence, as one over a FASTA that is not there.
    let reference = argument(parser, "REFERENCE_SEQUENCE").unwrap_or_default();
    let path = std::path::Path::new(path);
    open_reads_against(path, Some(reference), stringency(parser))
}

/// `SAMFileWriterFactory.makeWriter(header, true, output, reference)` and each of `records` written
/// to it once `rewrite` has changed it: SAM text for a `.sam` name, a CRAM for a `.cram`, a BAM for
/// anything else, its `.bai` only when the header says `coordinate`.
pub(super) fn write_reads(
    parser: &Parser,
    output: &str,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    mut rewrite: impl FnMut(&mut BamRecord) -> Result<(), Thrown>,
) -> Result<(), Thrown> {
    let create_index = flag(parser, "CREATE_INDEX");
    let create_md5 = flag(parser, "CREATE_MD5_FILE");
    let path = std::path::Path::new(output);
    if output.ends_with(".cram") {
        // `CRAMFileWriter` with `CREATE_INDEX`: the factory opens `<output>.bai` whatever the
        // order, and `CRAMBAIIndexer` refuses a header that is not coordinate-sorted, leaving
        // both files there and empty.
        if create_index && !sam_output::indexes(header) {
            write(&format!("{output}.bai"), &[])?;
            write(output, &[])?;
            return Err(thrown(
                "htsjdk.samtools.SAMException",
                "CRAM file mut be coordinate-sorted for indexing.".to_string(),
            ));
        }
        let mut order = sam_output::SortCheck::new(header, path);
        let records = records.into_iter().map(|record| {
            let mut record = record.map_err(reads_traversal_error)?;
            rewrite(&mut record)?;
            order.check(&record).map_err(reads_traversal_error)?;
            Ok(record)
        });
        let reference = argument(parser, "REFERENCE_SEQUENCE");
        reads_output::write_cram(
            output,
            reference.as_deref(),
            header,
            records,
            create_index,
            1,
        )?;
        return match create_md5 {
            true => reads_output::write_md5(output),
            false => Ok(()),
        };
    }
    let (level, deflater) = output_compression(parser);
    let written = sam_output::rewrite_to(
        path,
        header,
        records,
        rewrite,
        create_index,
        level,
        deflater,
        create_md5,
    )
    .map_err(|error| rewrite_failure(output, error, reads_traversal_error, |refusal| refusal))?;
    if let Some(bai) = written.index {
        write(&index_path(output), &bai)?;
    }
    if let Some(md5) = written.md5 {
        write(&format!("{output}.md5"), md5.as_bytes())?;
    }
    Ok(())
}

/// `IOUtil.basename(output) + ".bai"` beside the output: its last extension replaced.
fn index_path(output: &str) -> String {
    std::path::Path::new(output)
        .with_extension("bai")
        .display()
        .to_string()
}

fn write(path: &str, bytes: &[u8]) -> Result<(), Thrown> {
    std::fs::write(path, bytes)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}")))
}
