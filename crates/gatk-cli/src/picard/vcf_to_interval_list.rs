//! `VcfToIntervalList.doWork`, over [`gatk_tools::vcf_to_interval_list`].

use gatk_barclay::Parser;
use gatk_tools::main_entry::Thrown;
use gatk_tools::vcf_to_interval_list::{
    convert, dictionary, list_header, to_interval, write_interval, IdMethod, Merger,
};
use std::io::Write;

use super::{assert_readable, assert_writable, read_refusal, thrown, vcf_lines, vcf_text};
use crate::runners::{argument, flag, scalar, write_file};
use crate::vcf_stream::{Body, Records};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    assert_readable(&input)?;
    assert_writable(&output)?;
    let method = match scalar(parser, "VARIANT_ID_METHOD").as_deref() {
        Some("USE_FIRST") => IdMethod::UseFirst,
        _ => IdMethod::ConcatAll,
    };
    let include_filtered = flag(parser, "INCLUDE_FILTERED");
    if let Some(written) = streamed(&input, &output, include_filtered, method) {
        return written.map(|()| 0).map_err(|_| trouble(&output));
    }
    let list = convert(&vcf_text(&input)?, include_filtered, method).map_err(|error| {
        read_refusal(
            std::slice::from_ref(&input),
            thrown(error.java_class(), error.message()),
        )
    })?;
    write_file(&output, list.as_bytes())?;
    Ok(0)
}

/// `doWork`'s `catch (IOException)`: an output that took no more is renamed or deleted.
fn trouble(output: &str) -> Thrown {
    // Not `/dev/stdout` and the like, which are not this run's alone.
    if !output.starts_with("/dev/")
        && std::fs::rename(output, format!("{output}.incomplete")).is_err()
    {
        let _ = std::fs::remove_file(output);
    }
    Thrown::non_user(
        "picard.PicardException",
        "Trouble writing IntervalList. Renamed <OUTPUT> to <OUTPUT>.incomplete to avoid misuse.",
    )
}

/// [`convert`] a record at a time, into a scratch file put in place at the end.
///
/// `None` when anything is refused or fails before that: nothing is written, so the whole-text path
/// refuses in its own words. The text is the one [`vcf_text`] reads ([`vcf_lines`]).
fn streamed(
    input: &str,
    output: &str,
    include_filtered: bool,
    method: IdMethod,
) -> Option<std::io::Result<()>> {
    let mut lines = vcf_lines(input)?;
    let (header, header_lines) = lines.read_header().ok()?;
    let vcf = gatk_engine::feature_reader::read_vcf(&header).ok()?;
    let sequences = dictionary(&vcf.header)?;

    let output = std::path::Path::new(output);
    let (scratch, file) = gatk_tools::output_file::Scratch::create(output).ok()?;
    let mut out = std::io::BufWriter::new(file);
    out.write_all(list_header(&sequences).as_bytes()).ok()?;
    let (mut count, mut merger) = (0, Merger::new(method.concatenates()));
    for record in Records::new(Body::Stream(lines), &vcf, header_lines).deferring(&vcf) {
        let record = record.ok()?;
        if let Some(interval) = to_interval(&record, include_filtered, &mut count) {
            if let Some(merged) = merger.push(interval) {
                write_interval(&mut out, &merged).ok()?;
            }
        }
    }
    if let Some(merged) = merger.finish() {
        write_interval(&mut out, &merged).ok()?;
    }
    out.into_inner().ok()?;
    Some(scratch.put_in_place(output))
}
