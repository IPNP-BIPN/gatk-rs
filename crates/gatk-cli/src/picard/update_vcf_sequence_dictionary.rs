//! `UpdateVcfSequenceDictionary.doWork`, over [`gatk_tools::picard_update_vcf_dictionary`].
//!
//! `SAMSequenceDictionaryExtractor` reads the dictionary by the file's kind: a FASTA's is the
//! `.dict` beside it, a VCF's is its contig lines (none at all is `null`), and anything else is a
//! SAM header's `@SQ` lines. A `null` dictionary is refused by the builder when it is to write a
//! Tribble index, and by `setSequenceDictionary` otherwise.

use gatk_barclay::Parser;
use gatk_tools::main_entry::Thrown;
use gatk_tools::picard_update_vcf_dictionary::{update, updated_header, Sequence};
use htsjdk_bam::header::SequenceRecord;

use super::{
    assert_readable, assert_writable, header_as_read, index_needs_dictionary, output_type,
    read_refusal, thrown, vcf_lines, vcf_text, write_vcf, VcfStream,
};
use crate::runners::reads_input::stringency;
use crate::runners::{argument, extracted_dictionary, flag};
use crate::vcf_stream::{Body, Records};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    let source = argument(parser, "SEQUENCE_DICTIONARY").unwrap_or_default();
    assert_readable(&input)?;
    assert_readable(&source)?;
    assert_writable(&output)?;
    header_as_read(&input, &[&output])?;

    let sequence = |record: SequenceRecord| Sequence {
        length: record.length.into(),
        assembly: record.attributes.get("AS").map(str::to_string),
        name: record.name,
    };
    let dictionary: Option<Vec<Sequence>> = extracted_dictionary(&source, stringency(parser))?
        .map(|sequences| sequences.into_iter().map(sequence).collect());
    if let Some(sequences) = &dictionary {
        if streamed(parser, &input, &output, sequences).is_some() {
            return Ok(0);
        }
    }
    let text = vcf_text(&input)?;
    let format = output_type(&output)?;
    if flag(parser, "CREATE_INDEX") && dictionary.is_none() && index_needs_dictionary(format) {
        return Err(thrown(
            "java.lang.IllegalArgumentException",
            "A reference dictionary is required for creating Tribble indices on the fly"
                .to_string(),
        ));
    }
    let Some(dictionary) = dictionary else {
        return Err(thrown(
            "java.lang.NullPointerException",
            "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \
             \"dictionary\" is null"
                .to_string(),
        ));
    };
    let updated = update(&text, &dictionary).map_err(|error| {
        read_refusal(
            std::slice::from_ref(&input),
            thrown(error.java_class(), error.message()),
        )
    })?;
    write_vcf(parser, &output, &updated, flag(parser, "CREATE_INDEX"))?;
    Ok(0)
}

/// `update` and [`write_vcf`] a record at a time. `None` on any refusal, having written nothing,
/// so the run above refuses in its own words and order.
fn streamed(parser: &Parser, input: &str, output: &str, dictionary: &[Sequence]) -> Option<()> {
    let mut lines = vcf_lines(input)?;
    let (text, header_lines) = lines.read_header().ok()?;
    let file = gatk_engine::feature_reader::read_vcf(&text).ok()?;
    let header = updated_header(&file.header, dictionary);
    let mut out = VcfStream::create(parser, output, &header, flag(parser, "CREATE_INDEX"), None)?;
    for record in Records::new(Body::Stream(lines), &file, header_lines).deferring(&file) {
        out.write(&record.ok()?)?;
    }
    out.finish(parser)
}
