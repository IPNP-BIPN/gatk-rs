//! `SetNmMdAndUqTags.doWork`, over [`gatk_tools::set_nm_md_and_uq_tags`].
//!
//! The header's sort order is checked before the writer exists, every record is fixed against the
//! contig the walker hands over BY INDEX, and the records are written presorted under the input's
//! header. `SetNmAndUqTags` is a deprecated subclass that overrides nothing, so it runs this too.

use gatk_barclay::Parser;
use gatk_tools::main_entry::Thrown;
use gatk_tools::sam_output::in_batches;
use gatk_tools::set_nm_md_and_uq_tags::{check_sort_order, fix_record, Arguments};
use htsjdk_bam::fasta::ReferenceSequence;
use htsjdk_bam::fasta_index::{IndexedFasta, PositionalFile};

use super::gather_bam_files::{read_reads, write_reads};
use super::{assert_readable, assert_writable, thrown};
use crate::runners::{argument, flag, reads_traversal_error};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    let reference = argument(parser, "REFERENCE_SEQUENCE").unwrap_or_default();
    assert_readable(&input)?;
    assert_writable(&output)?;
    let arguments = Arguments {
        is_bisulfite_sequence: flag(parser, "IS_BISULFITE_SEQUENCE"),
        set_only_uq: flag(parser, "SET_ONLY_UQ"),
    };
    let source = read_reads(parser, &input)?;
    check_sort_order(source.header().attributes.get("SO"))
        .map_err(|error| thrown(error.java_class(), error.message()))?;
    let (mut indexed, whole) = open(&reference)?;
    let is_indexed = indexed.is_some();
    let reads = source.records_all().map_err(reads_traversal_error)?;
    in_batches(
        reads.undecoded(true),
        None,
        |read, held: &Held| {
            let index = held.as_ref().map(|(index, _)| *index);
            is_indexed && read.flags & READ_UNMAPPED == 0 && index != Some(read.reference_index)
        },
        |read| {
            let fasta = indexed.as_mut().expect("asked for only then");
            contig(fasta, read.reference_index).map(Some)
        },
        |read, held| {
            if read.flags & READ_UNMAPPED == 0 {
                let bases = match held {
                    Some((_, bases)) => bases,
                    None => {
                        &usize::try_from(read.reference_index)
                            .ok()
                            .and_then(|index| whole.get(index))
                            .ok_or_else(|| missing(read.reference_index))?
                            .bases
                    }
                };
                fix_record(read, bases, &arguments);
            }
            Ok(true)
        },
        |records, refusal| write_reads(parser, &output, source.header(), records, |_| refusal()),
    )?;
    Ok(0)
}

/// What a FASTA read whole throws.
fn fasta_refused(reference: &str, error: htsjdk_bam::fasta::FastaError) -> Thrown {
    use htsjdk_bam::fasta::FastaError;
    let path = super::absolute(reference);
    let message = match error {
        FastaError::Io(error) => {
            return Thrown::non_user(
                gatk_engine::java_exception::PORT_FAILURE,
                format!("{path}: {error}"),
            )
        }
        FastaError::ExpectedHeader(byte) => format!(
            "Format exception reading FASTA {path}.  Expected > but saw chr({}) at start of \
             sequence with index 0",
            byte as i8
        ),
        FastaError::MissingName => format!("Missing sequence name in FASTA {path}"),
    };
    thrown("htsjdk.samtools.SAMException", message)
}

const READ_UNMAPPED: u16 = 0x4;

/// What `ReferenceSequenceFileWalker` holds of a FASTA with its `.fai`: the last contig it was asked
/// for, by INDEX.
type Held = Option<(i32, Vec<u8>)>;

/// The reference, by its `.fai`, or else all of its contigs.
#[allow(clippy::type_complexity)]
fn open(
    reference: &str,
) -> Result<(Option<IndexedFasta<PositionalFile>>, Vec<ReferenceSequence>), Thrown> {
    if let Ok(fasta) = IndexedFasta::open(std::path::Path::new(reference)) {
        return Ok((Some(fasta), Vec::new()));
    }
    htsjdk_bam::fasta::read_fasta_file(reference)
        .map(|contigs| (None, contigs))
        .map_err(|error| fasta_refused(reference, error))
}

fn refused(message: String) -> Thrown {
    thrown("htsjdk.samtools.SAMException", message)
}

fn missing(index: i32) -> Thrown {
    refused(format!("No reference sequence for index {index}"))
}

fn contig(fasta: &mut IndexedFasta<PositionalFile>, index: i32) -> Result<(i32, Vec<u8>), Thrown> {
    let entry = usize::try_from(index).ok();
    let entry = entry.and_then(|index| fasta.index().entries.get(index));
    let entry = entry.ok_or_else(|| missing(index))?;
    let (name, size) = (entry.name.clone(), entry.size as i64);
    let bases = fasta.query(&name, 1, size);
    Ok((index, bases.map_err(|error| refused(error.message()))?))
}
