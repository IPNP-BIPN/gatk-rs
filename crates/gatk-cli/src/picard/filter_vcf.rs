//! `FilterVcf.doWork`.

use gatk_barclay::Parser;
use gatk_engine::feature_reader::{read_vcf, ReadError, ReadFailure};
use gatk_tools::filter_vcf::{
    filter_stream, filter_to, in_insertion_order, FilterError, ScriptFilter, Thresholds,
};
use gatk_tools::javascript_variant_filter::{JavascriptVariantFilter, SCRIPT_ERROR};
use gatk_tools::main_entry::{Thrown, PORT_FAILURE};
use gatk_tools::output_file::{variant_format, VariantFormat};
use htsjdk_vcf::bcf2::writer::Origin;

use super::{
    assert_readable, assert_writable, header_as_read, line_writer, read_refusal, thrown, vcf_lines,
    vcf_text, write_vcf,
};
use crate::runners::{argument, flag, scalar, StreamedVcf};

pub(super) fn run(parser: &Parser, _stderr: &mut String) -> Result<i32, Thrown> {
    let input = argument(parser, "INPUT").unwrap_or_default();
    let output = argument(parser, "OUTPUT").unwrap_or_default();
    assert_readable(&input)?;
    assert_writable(&output)?;
    header_as_read(&input, &[&output])?;
    let defaults = Thresholds::default();
    let number = |name: &str, default: f64| {
        scalar(parser, name)
            .and_then(|value| value.parse::<f64>().ok())
            .unwrap_or(default)
    };
    let integer = |name: &str, default: i32| {
        scalar(parser, name)
            .and_then(|value| value.parse::<i32>().ok())
            .unwrap_or(default)
    };
    let thresholds = Thresholds {
        min_ab: number("MIN_AB", defaults.min_ab),
        max_fs: number("MAX_FS", defaults.max_fs),
        min_qd: number("MIN_QD", defaults.min_qd),
        min_gq: integer("MIN_GQ", defaults.min_gq),
        min_dp: integer("MIN_DP", defaults.min_dp),
    };
    let file_name = output.rsplit('/').next().unwrap_or_default();
    let vcf_or_bcf = file_name.ends_with(".vcf") || file_name.ends_with(".bcf");
    let javascript = argument(parser, "JAVASCRIPT_FILE").is_some_and(|file| file != "null");
    // A BCF input, even an uncompressed one, is read through `vcf_text`.
    if !javascript && output.ends_with(".vcf") && !crate::bcf::is_bcf(&input) {
        if let Some(lines) = PlainLines::open(&input)? {
            return streamed(
                lines,
                &input,
                &output,
                &thresholds,
                flag(parser, "CREATE_INDEX"),
            );
        }
    }
    if !javascript
        && (output.ends_with(".vcf") || output.ends_with(".vcf.gz"))
        && !crate::bcf::is_bcf(&input)
        && streamed_or_none(parser, &input, &output, &thresholds, vcf_or_bcf).is_some()
    {
        return Ok(0);
    }
    let text = vcf_text(&input)?;
    // The script filter is built once `new VCFFileReader` has read the header, before the first
    // record is read and before the dictionary check: only a header failure comes first.
    let header_fails = || {
        matches!(
            read_vcf(&text),
            Err(ReadFailure {
                error: ReadError::Header(_) | ReadError::HeaderLine(_),
                ..
            })
        )
    };
    let mut script = match argument(parser, "JAVASCRIPT_FILE").filter(|file| file != "null") {
        Some(file) if !header_fails() => Some(script_filter(&file)?),
        _ => None,
    };
    let filtered = filter_to(&text, &thresholds, vcf_or_bcf, script.as_mut()).map_err(|error| {
        read_refusal(
            std::slice::from_ref(&input),
            thrown(error.java_class(), error.message()),
        )
    })?;
    // Picard 3.5.0 sets or unsets `INDEX_ON_THE_FLY` from `CREATE_INDEX` (b976447cf); 3.4.0 kept
    // the builder's default and indexed whatever it said.
    let to_bcf = variant_format(&output) == Some(VariantFormat::Bcf);
    if crate::bcf::is_bcf(&input) && to_bcf {
        write_bcf(&input, &output, &filtered, flag(parser, "CREATE_INDEX"))?;
    } else {
        if to_bcf {
            // The VCF codec's records, under the filters in the order the iterator adds them.
            if let Ok(file) = read_vcf(&filtered) {
                for mut record in file.records {
                    if let Some(filters) = record.filters.as_mut() {
                        in_insertion_order(filters);
                    }
                    crate::bcf::keep_as(&file.header, record, Origin::VcfCodec);
                }
            }
        }
        write_vcf(parser, &output, &filtered, flag(parser, "CREATE_INDEX"))?;
    }
    Ok(0)
}

/// A BCF filtered into a BCF, as `FilterApplyingVariantIterator.next` builds each record: the BCF
/// codec's own, with its INFO order and its 32-bit floats, under the filters the text gives it.
///
/// The text does not say how Java holds the site's filters, and a BCF codec record writes them in
/// the order it holds them: a `HashSet`, or `passFilters()`'s empty set. A genotype's `PASS` is no
/// filter to `BCF2Writer` as it is to the VCF codec, so the text's genotype filters are the
/// record's. A VCF input is the VCF codec's records, which `run` keeps for the text path.
fn write_bcf(input: &str, output: &str, filtered: &str, index: bool) -> Result<(), Thrown> {
    use htsjdk_vcf::bcf2::java_hash::{order_through, Fill};

    let file = read_vcf(filtered)
        .map_err(|failure| thrown(failure.error.class(), failure.error.message()))?;
    // FilterVcf keeps every record, in order, so the n-th filtered line is the n-th record read.
    let sources = crate::bcf::read(input)?.records;
    let mut records = Vec::with_capacity(sources.len());
    for (mut record, out) in sources.into_iter().zip(&file.records) {
        record.filters = out.filters.as_ref().map(|filters| {
            let mut filters = filters.clone();
            in_insertion_order(&mut filters);
            let order = order_through(&filters, &[Fill::Put]);
            order.into_iter().map(|at| filters[at].clone()).collect()
        });
        let genotypes = record
            .genotypes
            .try_get_mut()
            .map_err(|error| thrown(error.class, error.message))?;
        for genotype in genotypes {
            genotype.filters = out
                .genotype(&genotype.sample_name)
                .and_then(|filtered| filtered.filters.clone());
        }
        records.push((record, Origin::Bcf2Codec, Origin::Bcf2Codec));
    }
    let dictionary: Vec<(String, i32)> = file
        .header
        .lines
        .iter()
        .filter_map(|line| match line {
            htsjdk_vcf::header::HeaderLine::Contig { fields, .. } => {
                let field = |key: &str| fields.iter().find(|(k, _)| k == key).map(|(_, v)| v);
                Some((
                    field("ID")?.clone(),
                    field("length").and_then(|v| v.parse().ok()).unwrap_or(0),
                ))
            }
            _ => None,
        })
        .collect();
    if index && dictionary.is_empty() {
        return Err(thrown(
            "java.lang.IllegalArgumentException",
            "A reference dictionary is required for creating Tribble indices on the fly"
                .to_string(),
        ));
    }
    crate::bcf::write(
        output,
        &file.header,
        &records,
        index.then_some(dictionary.as_slice()),
        false,
    )
}

/// `new VariantContextJavascriptFilter(JAVASCRIPT_FILE, header)`: the file read, the script
/// compiled, and the filter named after `IOUtil.basename`, or `JSFILTER` when that is empty.
fn script_filter(file: &str) -> Result<ScriptFilter, Thrown> {
    // `new FileReader(scriptFile)`, whose IOException Picard wraps.
    let bytes = std::fs::read(file).map_err(|_| {
        thrown(
            "picard.PicardException",
            "javascript-related error".to_string(),
        )
    })?;
    let script = JavascriptVariantFilter::new(&String::from_utf8_lossy(&bytes)).map_err(|_| {
        thrown(
            "htsjdk.samtools.util.RuntimeScriptException",
            SCRIPT_ERROR.to_string(),
        )
    })?;
    let file_name = file.rsplit('/').next().unwrap_or_default();
    let name = match file_name.rfind('.') {
        Some(dot) if dot > 0 => &file_name[..dot],
        _ => file_name,
    };
    Ok(ScriptFilter {
        name: if name.is_empty() { "JSFILTER" } else { name }.to_string(),
        // shortcut: `File.toString()` also collapses `//` and drops a trailing `/`; a path given
        // that way is written as given.
        path: file.to_string(),
        script,
    })
}

/// A plain-text `.vcf` input to a `.vcf` output, a record at a time: what the whole-file path
/// writes, without the file, its records or the output ever held whole.
fn streamed(
    mut lines: PlainLines,
    input: &str,
    output: &str,
    thresholds: &Thresholds,
    create_index: bool,
) -> Result<i32, Thrown> {
    let mut sink = StreamedVcf::create(output, create_index)?;
    let mut write_error = None;
    let result = filter_stream(&mut lines, thresholds, true, |text| {
        sink.write(text).map_err(|error| {
            write_error = Some(error);
            FilterError::Vcf(String::new(), String::new())
        })
    });
    let failure = if let Some(error) = lines.error.take() {
        Thrown::non_user(PORT_FAILURE, format!("{input}: {error}"))
    } else if let Some(error) = write_error {
        Thrown::non_user(PORT_FAILURE, format!("could not write {output}: {error}"))
    } else if let Err(error) = result {
        let refusal = thrown(error.java_class(), error.message());
        read_refusal(&[input.to_string()], refusal)
    } else {
        sink.finish()?;
        return Ok(0);
    };
    Err(failure)
}

/// [`streamed`] for a gzipped input or output: `None` on any refusal, having written nothing, so the
/// whole-file path refuses in its own words.
fn streamed_or_none(
    parser: &Parser,
    input: &str,
    output: &str,
    thresholds: &Thresholds,
    vcf_or_bcf: bool,
) -> Option<()> {
    let mut lines = vcf_lines(input)?;
    let mut unread = false;
    let mut writer = None;
    let stop = || FilterError::Vcf(String::new(), String::new());
    let lines = std::iter::from_fn(|| {
        let mut line = String::new();
        let more = lines.next_line(&mut line);
        unread |= more.is_err();
        more.unwrap_or(false).then_some(line)
    });
    let index = flag(parser, "CREATE_INDEX");
    filter_stream(lines, thresholds, vcf_or_bcf, |text| match &mut writer {
        None => {
            // The header comes first, and alone unless the file has no column line.
            if !text.lines().all(|line| line.starts_with('#')) {
                return Err(stop());
            }
            writer = Some(line_writer(parser, output, text, index, None).ok_or_else(stop)?);
            Ok(())
        }
        Some(writer) => writer.write_line(text).map_err(|_| stop()),
    })
    .ok()?;
    if unread {
        return None;
    }
    writer?.finish(parser).ok()
}

/// The lines of a file that is not gzipped, as `vcf_text(path).lines()` gives them: decoded
/// lossily, without their `\n` or `\r\n`. A read failure ends the lines and is kept in `error`.
struct PlainLines {
    reader: std::io::BufReader<std::fs::File>,
    line: Vec<u8>,
    error: Option<std::io::Error>,
}

impl PlainLines {
    /// `None` for a gzipped file, which is [`streamed_or_none`]'s.
    fn open(path: &str) -> Result<Option<Self>, Thrown> {
        use std::io::BufRead;
        let failed =
            |error: std::io::Error| Thrown::non_user(PORT_FAILURE, format!("{path}: {error}"));
        let file = std::fs::File::open(path).map_err(failed)?;
        let mut reader = std::io::BufReader::with_capacity(1 << 20, file);
        if reader
            .fill_buf()
            .map_err(failed)?
            .starts_with(&[0x1f, 0x8b])
        {
            return Ok(None);
        }
        Ok(Some(PlainLines {
            reader,
            line: Vec::new(),
            error: None,
        }))
    }
}

impl Iterator for PlainLines {
    type Item = String;

    fn next(&mut self) -> Option<String> {
        use std::io::BufRead;
        self.line.clear();
        match self.reader.read_until(b'\n', &mut self.line) {
            Ok(0) => return None,
            Ok(_) => {}
            Err(error) => {
                self.error = Some(error);
                return None;
            }
        }
        // `str::lines`: a `\r` goes only with the `\n` after it.
        if self.line.ends_with(b"\n") {
            self.line.pop();
            if self.line.ends_with(b"\r") {
                self.line.pop();
            }
        }
        Some(String::from_utf8_lossy(&self.line).into_owned())
    }
}
