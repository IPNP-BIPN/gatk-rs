//! `FixVcfHeader.doWork`, after `customCommandLineValidation`.

use gatk_barclay::Parser;
use gatk_tools::fix_vcf_header::{fix, fix_with_header, Invented};
use gatk_tools::main_entry::Thrown;
use gatk_tools::output_file::{variant_format, VariantFormat};

use super::{assert_readable, read_refusal, thrown, vcf_lines, vcf_text, write_vcf, VcfStream};
use crate::runners::{argument, flag, scalar};
use crate::vcf_stream::{Body, Records};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    let header = argument(parser, "HEADER").filter(|header| header != "null");
    let check_first_n_records = scalar(parser, "CHECK_FIRST_N_RECORDS")
        .and_then(|value| value.parse::<i32>().ok())
        .unwrap_or(-1);
    assert_readable(&input)?;
    if let Some(header) = &header {
        assert_readable(header)?;
    }
    if header.is_none() {
        if let Some(written) = streamed(parser, &input, &output, check_first_n_records) {
            return written.map(|()| 0);
        }
    }
    let text = vcf_text(&input)?;
    let fixed = match &header {
        Some(header) => fix_with_header(
            &text,
            &vcf_text(header)?,
            flag(parser, "ENFORCE_SAME_SAMPLES"),
        ),
        None => fix(&text, check_first_n_records),
    }
    .map_err(|error| {
        read_refusal(
            &[Some(input), header]
                .into_iter()
                .flatten()
                .collect::<Vec<_>>(),
            thrown(error.java_class(), error.message()),
        )
    })?;

    write_indexed_vcf(parser, &output, &fixed)?;
    Ok(0)
}

/// `fix` and [`write_indexed_vcf`] with the file read twice, as `doWork` reads it: once for the
/// lines its records use and its header lacks, then again for the records written under the
/// fixed header. `None` on any refusal, having written nothing, so the run above refuses in its
/// own words and order; but a BCF writer's refusal is returned, since only these records, an
/// undeclared bare key still a Boolean, give it.
fn streamed(
    parser: &Parser,
    input: &str,
    output: &str,
    check_first_n_records: i32,
) -> Option<Result<(), Thrown>> {
    let mut lines = vcf_lines(input)?;
    let (text, header_lines) = lines.read_header().ok()?;
    let file = gatk_engine::feature_reader::read_vcf(&text).ok()?;
    let mut invented = Invented::new(&file.header);
    for (index, record) in Records::new(Body::Stream(lines), &file, header_lines).enumerate() {
        // The scan stops at the limit, but every record is read: the whole file is decoded first.
        let record = record.ok()?;
        if check_first_n_records <= 0 || (index as i32) < check_first_n_records {
            invented.look(&record);
        }
    }
    let (mut header, samples) = invented.header();
    header.samples = samples;

    let mut lines = vcf_lines(input)?;
    let (text, header_lines) = lines.read_header().ok()?;
    let file = gatk_engine::feature_reader::read_vcf(&text).ok()?;
    let mut out = VcfStream::create(parser, output, &header, true, None)?;
    let bcf = variant_format(output) == Some(VariantFormat::Bcf);
    let mut records = Records::new(Body::Stream(lines), &file, header_lines);
    if !bcf {
        records = records.deferring(&file);
    }
    for record in records {
        let record = record.ok()?;
        out.write(&record)?;
        if bcf {
            // The BCF is encoded from the record as the input's header decoded it, an undeclared
            // bare key a Boolean whatever type the invented line gives it.
            crate::bcf::keep_as(&header, record, htsjdk_vcf::bcf2::writer::Origin::VcfCodec);
        }
    }
    if bcf {
        Some(out.finish_or_refuse(parser))
    } else {
        out.finish(parser).map(Ok)
    }
}

/// `write_vcf` for a writer built with htsjdk's default options, which hold `INDEX_ON_THE_FLY`:
/// Picard's `CREATE_INDEX` reaches only `SAMFileWriterFactory`, so the VCF is indexed whatever it
/// says.
pub(super) fn write_indexed_vcf(parser: &Parser, output: &str, text: &str) -> Result<(), Thrown> {
    write_vcf(parser, output, text, true)
}
