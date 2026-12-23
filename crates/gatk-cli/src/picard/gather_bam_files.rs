//! `GatherBamFiles.doWork`.
//!
//! Two paths, chosen by the inputs' NAMES (`BamFileIoUtils.isBamFile` reads the extension): every
//! input a `.bam` is `gatherWithBlockCopying`, the first file's header and every file's blocks;
//! anything else is `gatherNormally`, every record written again under the first file's header,
//! in the format the OUTPUT's name asks for.
//!
//! The SAM/BAM reading and writing here is shared with `SetNmMdAndUqTags`.

use std::io::{Read, Seek, Write};

use gatk_barclay::Parser;
use gatk_tools::main_entry::{Thrown, PORT_FAILURE, PORT_LIMITATION};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::text_parse::ValidationStringency;

use super::add_comments_to_bam::{termination, Head};
use super::{absolute, assert_readable, assert_writable, thrown};
use crate::runners::{argument, arguments, flag, is_coordinate_sorted, output_compression};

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
        let (header, _) = read_reads(&inputs[0])?;
        let mut records = Vec::new();
        for input in &inputs {
            records.extend(read_reads(input)?.1);
        }
        return write_reads(parser, &output, &header, &records, create_index, create_md5)
            .map(|()| 0);
    }

    let compression = output_compression(parser);
    let failed = |path: &str, error: std::io::Error| {
        Thrown::non_user(PORT_FAILURE, format!("{path}: {error}"))
    };
    // Written as it is gathered, as `gatherWithBlockCopying` does: no input is held whole.
    let mut out = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&output).map_err(|error| failed(&output, error))?,
    );
    for (index, input) in inputs.iter().enumerate() {
        let mut file = std::fs::File::open(input).map_err(|error| failed(input, error))?;
        let (length, ending) = termination(&mut file).map_err(|error| failed(input, error))?;
        if ending == gatk_engine::bgzf::FileTermination::Defective {
            return Err(thrown(
                "htsjdk.samtools.SAMException",
                format!(
                    "file://{} does not have a valid GZIP block at the end of the file.",
                    absolute(input)
                ),
            ));
        }
        let end = if ending == gatk_engine::bgzf::FileTermination::HasTerminatorBlock {
            length - gatk_engine::bgzf::EOF_BLOCK.len() as u64
        } else {
            length
        };
        if index == 0 {
            // No header to skip: the bytes up to the terminator, as they are.
            file.seek(std::io::SeekFrom::Start(0))
                .and_then(|_| std::io::copy(&mut (&mut file).take(end), &mut out))
                .map_err(|error| failed(&output, error))?;
        } else {
            // `findVirtualOffsetOfFirstRecordInBam` reads the header SILENT.
            Head::read(input, ValidationStringency::Silent)?
                .copy_records(&mut file, end, compression, &mut out)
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

/// `SamReaderFactory.open` over a BAM or a SAM text file: the header and every record.
pub(super) fn read_reads(path: &str) -> Result<(SamHeader, Vec<BamRecord>), Thrown> {
    let malformed = |error: String| thrown("htsjdk.samtools.SAMFormatException", error);
    let raw = std::fs::read(path)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}")))?;
    if path.ends_with(".cram") {
        return Err(Thrown::non_user(
            PORT_LIMITATION,
            "A CRAM input to a Picard tool is not read by this port yet. This message is the port's own.",
        ));
    }
    if !raw.starts_with(&[0x1f, 0x8b]) {
        return htsjdk_bam::sam_file::read_sam(&String::from_utf8_lossy(&raw))
            .map_err(|error| malformed(format!("{error:?}")));
    }
    let plain = gatk_engine::bgzf::decompress_all(&raw).map_err(|e| malformed(format!("{e:?}")))?;
    let reader =
        htsjdk_bam::reader::BamReader::new(&plain).map_err(|e| malformed(format!("{e:?}")))?;
    let header = reader.header.text.clone();
    let records = reader
        .map(|record| record.map_err(|e| malformed(format!("{e:?}"))))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((header, records))
}

/// `SAMFileWriterFactory.makeWriter(header, true, output, reference)`: SAM text for a `.sam`
/// name, a BAM for anything but a `.cram`, its `.bai` only when the header says `coordinate`.
pub(super) fn write_reads(
    parser: &Parser,
    output: &str,
    header: &SamHeader,
    records: &[BamRecord],
    create_index: bool,
    create_md5: bool,
) -> Result<(), Thrown> {
    // `SAMFileWriterImpl.assertPresorted`, which refuses at the first record out of the header's
    // order. The SAM text writer has no file name to print, the BAM one prints the output's URI.
    let name = if output.ends_with(".sam") {
        "null".to_string()
    } else {
        format!("file://{}", absolute(output))
    };
    let mut order = PresortCheck::new(header, &name);
    records.iter().try_for_each(|record| order.check(record))?;
    let bytes = if output.ends_with(".sam") {
        records
            .iter()
            .for_each(gatk_engine::read::ask_for_quality_string);
        htsjdk_bam::sam_file::write_sam(header, records)
            .ok_or_else(|| Thrown::non_user(PORT_FAILURE, "records failed to encode as SAM"))?
            .into_bytes()
    } else if output.ends_with(".cram") {
        // `CRAMFileWriter` with `CREATE_INDEX`: the factory opens `<output>.bai` whatever the
        // order, and `CRAMBAIIndexer` refuses a header that is not coordinate-sorted, leaving
        // both files there and empty.
        if create_index && header.attributes.get("SO") != Some("coordinate") {
            write(&format!("{output}.bai"), &[])?;
            write(output, &[])?;
            return Err(thrown(
                "htsjdk.samtools.SAMException",
                "CRAM file mut be coordinate-sorted for indexing.".to_string(),
            ));
        }
        let reference = argument(parser, "REFERENCE_SEQUENCE");
        crate::runners::reads_output::write_cram(
            output,
            reference.as_deref(),
            header,
            records,
            create_index,
            1,
        )?
    } else {
        let (level, deflater) = output_compression(parser);
        let index = create_index && header.attributes.get("SO") == Some("coordinate");
        let (bam, bai) =
            gatk_tools::sam_output::write_records_with(header, records, index, level, deflater)
                .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{error:?}")))?;
        if let Some(bai) = bai {
            write(&index_path(output), &bai)?;
        }
        bam
    };
    write(output, &bytes)?;
    if create_md5 {
        write(
            &format!("{output}.md5"),
            gatk_tools::gather_bam_files::md5_file(&bytes).as_bytes(),
        )?;
    }
    Ok(())
}

/// [`read_reads`] for a BAM, its records left in the file until they are asked for; `None` for
/// anything else, or a header that does not read, which [`read_reads`] answers for.
#[allow(clippy::type_complexity)]
pub(super) fn stream_reads(
    path: &str,
) -> Option<(SamHeader, impl Iterator<Item = Result<BamRecord, Thrown>>)> {
    use std::io::BufRead;
    let mut file = std::io::BufReader::new(std::fs::File::open(path).ok()?);
    if path.ends_with(".cram") || !file.fill_buf().ok()?.starts_with(&[0x1f, 0x8b]) {
        return None;
    }
    let blocks = htsjdk_bgzf::BgzfReader::new(file);
    let reader = htsjdk_bam::reader::BamStreamReader::from_file(blocks).ok()?;
    let header = reader.header.text.clone();
    let records = reader.map(|record| {
        record.map_err(|error| {
            thrown(
                "htsjdk.samtools.SAMFormatException",
                match error {
                    htsjdk_bam::reader::BamStreamError::Read(error) => format!("{error:?}"),
                    htsjdk_bam::reader::BamStreamError::Io(error) => format!("{error:?}"),
                },
            )
        })
    });
    Some((header, records))
}

/// [`write_reads`] to a BAM, a record at a time as `records` makes them. The first refusal, its
/// own or the writer's, leaves `output` as it was.
pub(super) fn write_bam_stream(
    parser: &Parser,
    output: &str,
    header: &SamHeader,
    records: impl Iterator<Item = Result<BamRecord, Thrown>>,
    create_index: bool,
    create_md5: bool,
) -> Result<(), Thrown> {
    let name = format!("file://{}", absolute(output));
    let mut order = PresortCheck::new(header, &name);
    let mut refusal = None;
    let records = records.map(|record| {
        record
            .and_then(|record| order.check(&record).map(|()| record))
            .map_err(|error| {
                refusal = Some(error);
                // Only stops the writer; the refusal itself is the one kept above.
                gatk_engine::reads::ReadsError::Malformed(String::new())
            })
    });
    let (level, deflater) = output_compression(parser);
    let written = gatk_tools::sam_output::write_bam_file(
        std::path::Path::new(output),
        header,
        records,
        create_index,
        level,
        deflater,
        create_md5,
    );
    if let Some(refusal) = refusal {
        return Err(refusal);
    }
    let written = written
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{error:?}")))?
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{output}: {error}")))?;
    if let Some(bai) = written.index {
        write(&index_path(output), &bai)?;
    }
    if let Some(md5) = written.md5 {
        write(&format!("{output}.md5"), md5.as_bytes())?;
    }
    Ok(())
}

/// `SAMSortOrderChecker` over the records, for the two orders it has a comparator for.
struct PresortCheck<'a> {
    header: &'a SamHeader,
    name: &'a str,
    order: &'a str,
    /// What the comparators read of the last record: its place, or its name.
    last: Option<(i32, i32, String)>,
}

impl<'a> PresortCheck<'a> {
    fn new(header: &'a SamHeader, name: &'a str) -> Self {
        PresortCheck {
            header,
            name,
            order: header.attributes.get("SO").unwrap_or("unsorted"),
            last: None,
        }
    }

    fn check(&mut self, record: &BamRecord) -> Result<(), Thrown> {
        use std::cmp::Ordering::Greater;
        // `fileOrderCompare`: an unmapped read, whose reference index is -1, after every other.
        let place = |reference: i32, start: i32| match reference {
            -1 => (u32::MAX, 0),
            reference => (reference as u32, start),
        };
        let by_name = self.order == "queryname";
        if !by_name && self.order != "coordinate" {
            return Ok(());
        }
        if let Some((reference, start, name)) = &mut self.last {
            let out_of_order = if by_name {
                htsjdk_bam::query_name::compare_read_names(name, &record.read_name) == Greater
            } else {
                place(*reference, *start) > place(record.reference_index, record.alignment_start)
            };
            if out_of_order {
                return Err(self.refusal(record));
            }
            (*reference, *start) = (record.reference_index, record.alignment_start);
            if by_name {
                name.clone_from(&record.read_name);
            }
        } else {
            let name = if by_name {
                record.read_name.clone()
            } else {
                String::new()
            };
            self.last = Some((record.reference_index, record.alignment_start, name));
        }
        Ok(())
    }

    fn refusal(&self, record: &BamRecord) -> Thrown {
        let key = if self.order == "queryname" {
            record.read_name.clone()
        } else {
            let contig = usize::try_from(record.reference_index)
                .ok()
                .and_then(|index| self.header.sequences.get(index))
                .map_or("*", |sequence| sequence.name.as_str());
            format!("{contig}:{}", record.alignment_start)
        };
        thrown(
            "java.lang.IllegalArgumentException",
            format!(
                // `isSorted` has already made the offending record the previous one, so the
                // reference prints that record's key twice.
                "Alignments added out of order in SAMFileWriterImpl.addAlignment for {}. Sort \
                 order is {}. Offending records are at [{key}] and [{key}]",
                self.name, self.order
            ),
        )
    }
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
