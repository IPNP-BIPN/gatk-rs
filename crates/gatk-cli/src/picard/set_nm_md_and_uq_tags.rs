//! `SetNmMdAndUqTags.doWork`, over [`gatk_tools::set_nm_md_and_uq_tags`].
//!
//! The header's sort order is checked before the writer exists, every record is fixed against the
//! contig the walker hands over BY INDEX, and the records are written presorted under the input's
//! header. `SetNmAndUqTags` is a deprecated subclass that overrides nothing, so it runs this too.

use gatk_barclay::Parser;
use gatk_tools::main_entry::Thrown;
use gatk_tools::set_nm_md_and_uq_tags::{check_sort_order, fix_record, Arguments};
use htsjdk_bam::fasta::ReferenceSequence;
use htsjdk_bam::fasta_index::{IndexedFasta, PositionalFile};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use super::gather_bam_files::{read_reads, stream_reads, write_bam_stream, write_reads};
use super::{assert_readable, assert_writable, thrown};
use crate::runners::{argument, flag};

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
    let create_index = flag(parser, "CREATE_INDEX");
    let create_md5 = flag(parser, "CREATE_MD5_FILE");
    let sorted = |header: &SamHeader| {
        check_sort_order(header.attributes.get("SO"))
            .map_err(|error| thrown(error.java_class(), error.message()))
    };

    if !output.ends_with(".sam") && !output.ends_with(".cram") {
        if let Some((header, records)) = stream_reads(&input) {
            sorted(&header)?;
            let mut contigs = Contigs::open(&reference)?;
            let fixed = records.map(|record| {
                let mut record = record?;
                contigs.fix(&mut record, &arguments)?;
                Ok(record)
            });
            write_bam_stream(parser, &output, &header, fixed, create_index, create_md5)?;
            return Ok(0);
        }
    }
    let (header, mut records) = read_reads(&input)?;
    sorted(&header)?;
    let mut contigs = Contigs::open(&reference)?;
    for record in &mut records {
        contigs.fix(record, &arguments)?;
    }
    write_reads(parser, &output, &header, &records, create_index, create_md5)?;
    Ok(0)
}

/// `ReferenceSequenceFileWalker`, which hands contigs over by INDEX and holds the last one.
enum Contigs {
    /// A FASTA with its `.fai`, and the contig held.
    Indexed(IndexedFasta<PositionalFile>, Option<(usize, Vec<u8>)>),
    Whole(Vec<ReferenceSequence>),
}

impl Contigs {
    fn open(reference: &str) -> Result<Contigs, Thrown> {
        if let Ok(fasta) = IndexedFasta::open(std::path::Path::new(reference)) {
            return Ok(Contigs::Indexed(fasta, None));
        }
        htsjdk_bam::fasta::read_fasta_file(reference)
            .map(Contigs::Whole)
            .map_err(|error| {
                thrown(
                    "htsjdk.samtools.SAMException",
                    format!("{reference}: {error:?}"),
                )
            })
    }

    fn fix(&mut self, record: &mut BamRecord, arguments: &Arguments) -> Result<(), Thrown> {
        if record.flags & 0x4 != 0 {
            return Ok(());
        }
        let refused = |message| thrown("htsjdk.samtools.SAMException", message);
        let missing = || {
            refused(format!(
                "No reference sequence for index {}",
                record.reference_index
            ))
        };
        let index = usize::try_from(record.reference_index).map_err(|_| missing())?;
        let bases = match self {
            Contigs::Whole(contigs) => &contigs.get(index).ok_or_else(missing)?.bases,
            Contigs::Indexed(fasta, held) => {
                if held.as_ref().is_none_or(|(at, _)| *at != index) {
                    let entry = fasta.index().entries.get(index).ok_or_else(missing)?;
                    let (name, size) = (entry.name.clone(), entry.size as i64);
                    // The one held goes before the next is read.
                    *held = None;
                    let bases = fasta
                        .query(&name, 1, size)
                        .map_err(|error| refused(error.message()))?;
                    *held = Some((index, bases));
                }
                &held.as_ref().expect("the contig just read").1
            }
        };
        fix_record(record, bases, arguments);
        Ok(())
    }
}
