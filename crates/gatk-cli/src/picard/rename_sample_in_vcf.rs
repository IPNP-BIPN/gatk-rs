//! `RenameSampleInVcf.doWork`, over [`gatk_tools::rename_sample_in_vcf`].

use gatk_barclay::Parser;
use gatk_tools::main_entry::Thrown;
use gatk_tools::rename_sample_in_vcf::{rename, rename_record, renamed_header, RenameError};
use std::sync::Arc;

use super::{
    assert_readable, assert_writable, read_refusal, thrown, vcf_lines, vcf_text, write_vcf,
    VcfStream,
};
use crate::runners::{argument, flag};
use crate::vcf_stream::{Body, Records};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    assert_readable(&input)?;
    assert_writable(&output)?;
    let old = argument(parser, "OLD_SAMPLE_NAME");
    let new = argument(parser, "NEW_SAMPLE_NAME").unwrap_or_default();
    if streamed(parser, &input, &output, &new, old.as_deref()).is_some() {
        return Ok(0);
    }
    let text = vcf_text(&input)?;
    let written = rename(&text, &new, old.as_deref()).map_err(|error| match error {
        // `getGenotypeSamples().get(0)` of a file with no sample at all.
        RenameError::UnexpectedSample { contained }
            if contained.is_empty() && no_samples(&text) =>
        {
            thrown(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0".to_string(),
            )
        }
        other => read_refusal(
            std::slice::from_ref(&input),
            thrown(other.java_class(), other.message()),
        ),
    })?;
    write_vcf(parser, &output, &written, flag(parser, "CREATE_INDEX"))?;
    Ok(0)
}

/// [`rename`] and [`write_vcf`] a record at a time. `None` on any refusal, having written nothing,
/// so the whole-text path refuses in its own words.
fn streamed(
    parser: &Parser,
    input: &str,
    output: &str,
    new: &str,
    old: Option<&str>,
) -> Option<()> {
    let mut lines = vcf_lines(input)?;
    let (header_text, header_lines) = lines.read_header().ok()?;
    let file = gatk_engine::feature_reader::read_vcf(&header_text).ok()?;
    let header = renamed_header(&file.header, new, old).ok()?;
    let renamed = Arc::from(header.samples.clone());
    let mut out = VcfStream::create(parser, output, &header, flag(parser, "CREATE_INDEX"), None)?;
    for record in Records::new(Body::Stream(lines), &file, header_lines) {
        let mut record = record.ok()?;
        rename_record(&mut record, &renamed);
        out.write(&record)?;
    }
    out.finish(parser)
}

fn no_samples(text: &str) -> bool {
    text.lines()
        .find(|line| line.starts_with("#CHROM"))
        .is_none_or(|line| line.split('\t').count() <= 9)
}
