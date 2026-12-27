//! `NVScoreVariants`: the Python half of the tool, without Python.
//!
//! `nvscorevariants.py` encodes each variant, runs a pickled PyTorch model on batches of them, writes
//! a score for each to a temporary file with `%.3f`, and has `create_output_vcf.py` put that text
//! into a copy of the VCF through pysam. This is that, in pure Rust.
//!
//! What it does and does not reproduce is measured in `docs/nvscorevariants.md`: the printed scores
//! are what the conformance suite compares. The reference's own intermediate bits move with its
//! thread count and batch size, so they are a target only at one thread and one batch size.

pub mod bcf;
pub mod encode;
pub mod kernels;
pub mod model;
pub mod vcf;
pub mod weights;

use self::encode::{Fasta, ReadTensorEncoder};
use self::model::Trace;
use self::vcf::{Header, Record};
use self::weights::Weights;
use crate::output_file::Scratch;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::reads::ReadsDataSource;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// The arguments the Java half hands to the script.
#[derive(Clone, Debug)]
pub struct Arguments {
    pub output: String,
    pub variant: String,
    pub reference: String,
    pub input: Option<String>,
    pub read_tensor: bool,
    pub batch_size: i32,
    pub tmp_file: Option<String>,
    pub accelerator: String,
    pub weights_directory: String,
}

/// How the script ends other than well.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Stop {
    /// An exception or `sys.exit` in the reference: the Java half reports `Tool returned: 1`.
    Python(String),
    /// The reference's Python dies of a segmentation fault: `Tool returned: 139`.
    Crash(String),
    /// Something this port does not do, in its own words.
    Limitation(String),
}

impl From<String> for Stop {
    fn from(message: String) -> Stop {
        Stop::Python(message)
    }
}

/// The description `create_output_vcf.py` gives, with its source line's continuation in it.
const SCORE_DESCRIPTION: &str = "Log odds of being a true variant versus                     \
                                 being false under the trained Convolutional Neural Network";

/// `'%.3f' % float`, which is a correctly rounded decimal and spells the non-numbers its own way.
pub fn format_score(score: f32) -> String {
    if score.is_nan() {
        // Python prints no sign on a NaN.
        "nan".to_string()
    } else if score.is_infinite() {
        if score > 0.0 { "inf" } else { "-inf" }.to_string()
    } else {
        format!("{:.3}", f64::from(score))
    }
}

/// `float(text)`, into the float the record holds.
fn parse_score(text: &str) -> f32 {
    match text {
        "nan" => f32::NAN,
        "inf" => f32::INFINITY,
        "-inf" => f32::NEG_INFINITY,
        // What `format_score` wrote always parses.
        _ => text.parse::<f64>().unwrap_or(f64::NAN) as f32,
    }
}

/// `VariantFile(path)`: the header of a VCF or a BCF, then its records as they are asked for.
struct Variants {
    path: String,
    header: Header,
    binary: bool,
    compressed: bool,
    reader: Box<dyn BufRead>,
}

fn failed(path: &str, error: std::io::Error) -> Stop {
    Stop::Python(format!("OSError: {path}: {error}"))
}

/// One line with no newline, or `None` at the end.
fn read_line(path: &str, reader: &mut dyn BufRead) -> Result<Option<String>, Stop> {
    let mut line = Vec::new();
    if (reader.read_until(b'\n', &mut line)).map_err(|error| failed(path, error))? == 0 {
        return Ok(None);
    }
    if line.pop_if(|byte| *byte == b'\n').is_some() {
        line.pop_if(|byte| *byte == b'\r');
    }
    Ok(Some(String::from_utf8_lossy(&line).into_owned()))
}

/// `count` bytes, or fewer at the end of the file.
fn read_bytes(reader: &mut dyn BufRead, count: u32) -> std::io::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    reader.take(count.into()).read_to_end(&mut bytes)?;
    Ok(bytes)
}

/// `tbx_seqnames` of the index `tbx_index_load3` finds beside a file: none where it cannot be read.
fn index_names(path: &str) -> Vec<String> {
    let names = |index: PathBuf| -> Option<Vec<String>> {
        let mut text = Vec::new();
        let blocks = BufReader::new(File::open(index).ok()?);
        (htsjdk_bgzf::read::BgzfReader::new(blocks).read_to_end(&mut text)).ok()?;
        // Past the magic, and a CSI's shift, depth and length: the format's six numbers, after
        // the count of the contigs in a TBI, and the length of the names.
        let at = match text.get(..4)? {
            b"TBI\x01" => 32,
            b"CSI\x01" => 40,
            _ => return None,
        };
        let length = u32::from_le_bytes(text.get(at..at + 4)?.try_into().ok()?) as usize;
        let names = String::from_utf8_lossy(text.get(at + 4..at + 4 + length)?).into_owned();
        Some(names.split_terminator('\0').map(str::to_string).collect())
    };
    let beside = ["csi", "tbi"].into_iter().flat_map(|extension| {
        [
            PathBuf::from(format!("{path}.{extension}")),
            Path::new(path).with_extension(extension),
        ]
    });
    let index = { beside }.find(|index| index.exists());
    index.and_then(names).unwrap_or_default()
}

impl Variants {
    fn open(path: &str) -> Result<Variants, Stop> {
        let failed = |error| failed(path, error);
        let mut reader: Box<dyn BufRead> =
            Box::new(BufReader::new(File::open(path).map_err(failed)?));
        let start = reader.fill_buf().map_err(failed)?;
        let compressed = start.starts_with(&[0x1f, 0x8b]);
        if compressed {
            if start.get(12..14) != Some(b"BC") {
                return Err(Stop::Python(format!(
                    "NotImplementedError: seek not implemented in files compressed by method 1: {path}"
                )));
            }
            reader = Box::new(BufReader::new(htsjdk_bgzf::read::BgzfReader::new(reader)));
        }
        let invalid = || {
            Stop::Python(format!(
                "ValueError: file `{path}` does not have valid header (mode=`r`) - is it VCF/BCF format?"
            ))
        };
        let binary = reader.fill_buf().map_err(failed)?.starts_with(b"BCF");
        let mut text = Vec::new();
        if binary {
            // htslib reads the one version, and GATK's own BCF is 2.1.
            let start = read_bytes(&mut reader, 9).map_err(failed)?;
            let length = start
                .strip_prefix(bcf::MAGIC)
                .and_then(|length| length.try_into().ok());
            let length = u32::from_le_bytes(length.ok_or_else(invalid)?);
            text = read_bytes(&mut reader, length).map_err(failed)?;
            if text.len() != length as usize {
                return Err(invalid());
            }
            let end = text.iter().position(|byte| *byte == 0);
            text.truncate(end.unwrap_or(text.len()));
        }
        let mut lines: Box<dyn BufRead> = if binary {
            Box::new(&text[..])
        } else {
            Box::new(&mut reader)
        };
        let mut meta: Vec<String> = Vec::new();
        let mut header = loop {
            let line = read_line(path, &mut lines)?.ok_or_else(invalid)?;
            // `hts_detect_format`.
            if !binary && meta.is_empty() && !line.starts_with("##fileformat=VCF") {
                return Err(invalid());
            }
            if line.starts_with("#CHROM\t") {
                let meta: Vec<&str> = meta.iter().map(String::as_str).collect();
                break Header::parse(&meta, &line)?;
            }
            // `bcf_hdr_parse` goes on without any other line, which `vcf_hdr_read` stops at.
            if line.starts_with("##") || binary {
                meta.push(line);
            } else if !line.is_empty() {
                return Err(invalid());
            }
        };
        drop(lines);
        if !binary {
            header.add_contigs(&index_names(path))?;
        }
        Ok(Variants {
            path: path.to_string(),
            compressed,
            header,
            binary,
            reader,
        })
    }

    /// `bcf_read`.
    fn binary_record(&mut self) -> Result<Option<Record>, Stop> {
        let at_fault = |error| failed(&self.path, error);
        let lengths = read_bytes(&mut self.reader, 8).map_err(at_fault)?;
        if lengths.is_empty() {
            return Ok(None);
        }
        if !self.compressed {
            return Err(Stop::Crash(format!(
                "GATK's Python ends in a segmentation fault on {}, a BCF that is not compressed",
                self.path
            )));
        }
        let truncated = || Stop::Python("OSError: truncated file".to_string());
        let word = |at: usize| {
            lengths
                .get(at..at + 4)?
                .try_into()
                .ok()
                .map(u32::from_le_bytes)
        };
        let (shared, each) = word(0).zip(word(4)).ok_or_else(truncated)?;
        let mut part = |length: u32| {
            let bytes = read_bytes(&mut self.reader, length).map_err(at_fault)?;
            let whole = bytes.len() == length as usize;
            whole.then_some(bytes).ok_or_else(truncated)
        };
        let (shared, each) = (part(shared)?, part(each)?);
        let record = bcf::parse(&self.header, &shared, &each).ok_or_else(|| {
            Stop::Python(format!(
                "OSError: unable to parse next record of {}",
                self.path
            ))
        })?;
        Ok(Some(record))
    }

    /// What `DataLoader` puts in one batch: no record at the end of the file.
    fn batch(&mut self, size: i32) -> Result<Vec<Record>, Stop> {
        self.by_ref().take(size as usize).collect()
    }
}

impl Iterator for Variants {
    type Item = Result<Record, Stop>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.binary {
            return self.binary_record().transpose();
        }
        let line = read_line(&self.path, &mut self.reader).transpose()?;
        Some(line.and_then(|line| Record::parse(&self.header, &line).map_err(Stop::Python)))
    }
}

/// `htslib`'s two names for a BAM's index, in the order it looks.
fn find_index(bam: &str) -> Option<String> {
    let beside = format!("{bam}.bai");
    if Path::new(&beside).exists() {
        return Some(beside);
    }
    let without = bam.strip_suffix(".bam").map(|stem| format!("{stem}.bai"));
    without.filter(|path| Path::new(path).exists())
}

/// `AlignmentFile.fetch(contig, start, stop)`.
fn fetch(
    reads: &ReadsDataSource,
    record: &Record,
) -> Result<Vec<htsjdk_bam::record::BamRecord>, Stop> {
    let (begin, end) = (record.pos - 1, record.stop());
    let contig_exists = reads
        .header()
        .sequences
        .iter()
        .any(|s| s.name == record.contig);
    if !contig_exists {
        return Err(Stop::Python(format!(
            "ValueError: invalid contig `{}`",
            record.contig
        )));
    }
    // One position wider than asked: `bam_endpos` gives a read with nothing on the reference one
    // position and htsjdk gives it none, and `overlaps` is the test that decides.
    let interval = SimpleInterval {
        contig: record.contig.clone(),
        start: begin.max(1) as i32,
        end: end as i32,
    };
    let fetched = reads
        .query(std::slice::from_ref(&interval))
        .map_err(|e| Stop::Python(format!("OSError: {e:?}")))?;
    Ok(fetched
        .into_iter()
        .filter(|read| encode::overlaps(read, begin, end))
        .collect())
}

/// One batch's tensors.
pub struct Batch {
    pub types: Vec<i64>,
    pub best_practices: Vec<f32>,
    pub tensor: Vec<f32>,
}

/// The two ways to encode a variant.
enum Encoder {
    Reference,
    Reads {
        reads: Option<Box<ReadsDataSource>>,
        encoder: Box<ReadTensorEncoder>,
    },
}

/// The logits, then the softmax and the score, for one batch. With `trace.keep`, every layer.
pub fn score_batch(
    weights: &Weights,
    read_tensor: bool,
    batch: &Batch,
    threads: usize,
    trace: &mut Trace,
) -> Vec<f32> {
    let logits = if read_tensor {
        model::forward_2d(
            weights,
            &batch.tensor,
            &batch.best_practices,
            threads,
            trace,
        )
    } else {
        model::forward_1d(
            weights,
            &batch.tensor,
            &batch.best_practices,
            threads,
            trace,
        )
    };
    let probabilities = kernels::softmax(&logits);
    if trace.keep {
        trace
            .layers
            .insert("softmax".to_string(), probabilities.clone());
    }
    let scores = kernels::scores(&probabilities, &batch.types);
    if trace.keep {
        trace.layers.insert("score".to_string(), scores.clone());
    }
    scores
}

/// `variant_representation` for each record of a batch.
fn encode_batch(
    encoder: &mut Encoder,
    reference: &mut Fasta,
    header: &Header,
    records: &[Record],
) -> Result<Batch, Stop> {
    let mut batch = Batch {
        types: Vec::with_capacity(records.len()),
        best_practices: Vec::with_capacity(records.len() * 7),
        tensor: Vec::new(),
    };
    for record in records {
        batch.types.push(encode::variant_type(record));
        batch
            .best_practices
            .extend_from_slice(&encode::annotations(record, &header.info)?);
        match encoder {
            Encoder::Reference => {
                batch
                    .tensor
                    .extend(encode::reference_tensor(reference, record)?);
            }
            Encoder::Reads { reads, encoder } => {
                let Some(reads) = reads else {
                    return Err(Stop::Python(
                        "ValueError: fetch called on bamfile without index".to_string(),
                    ));
                };
                let fetched = fetch(reads, record)?;
                batch
                    .tensor
                    .extend(encoder.encode(reference, record, fetched)?);
            }
        }
    }
    Ok(batch)
}

/// `main` of `nvscorevariants.py`.
pub fn run(arguments: &Arguments) -> Result<(), Stop> {
    // `TensorReader.from_files`, in its order.
    let variants = Variants::open(&arguments.variant)?;
    let mut reference = Fasta::open(&arguments.reference)?;
    let mut encoder = if arguments.read_tensor {
        let input = arguments.input.clone().unwrap_or_default();
        if !Path::new(&input).exists() {
            return Err(Stop::Python(format!(
                "FileNotFoundError: [Errno 2] could not open alignment file `{input}`"
            )));
        }
        let reads = match find_index(&input) {
            Some(index) => Some(Box::new(
                ReadsDataSource::open(Path::new(&input), Path::new(&index))
                    .map_err(|e| Stop::Python(format!("OSError: {input}: {e:?}")))?,
            )),
            None => None,
        };
        Encoder::Reads {
            reads,
            encoder: Box::new(ReadTensorEncoder::new()),
        }
    } else {
        Encoder::Reference
    };

    // `get_model`, which is where the reference would load its pickle.
    let pinned = if arguments.read_tensor {
        weights::TWO_D
    } else {
        weights::ONE_D
    };
    let weights = Weights::load(&arguments.weights_directory, pinned).map_err(Stop::Limitation)?;

    // `LightningWrapper` opens it. Whatever becomes of this file, the run goes on.
    let tmp_file = arguments.tmp_file.as_ref();
    let mut tmp_file = tmp_file.and_then(|path| File::create(path).map(BufWriter::new).ok());

    // `pl.Trainer(accelerator=...)`. The GPU backends are not ported, and on the machines this is
    // measured on they are not there for the reference either.
    if !matches!(arguments.accelerator.as_str(), "auto" | "cpu") {
        return Err(Stop::Python(format!(
            "MisconfigurationException: accelerator {} is not available",
            arguments.accelerator
        )));
    }
    // `ReferenceDataset` goes over all of the variants once, so that a record it cannot read stops
    // it here.
    for record in variants {
        record?;
    }
    // `DataLoader(batch_size=...)`.
    if arguments.batch_size <= 0 {
        return Err(Stop::Python(format!(
            "ValueError: batch_size should be a positive integer value, but got batch_size={}",
            arguments.batch_size
        )));
    }

    let threads = crate::in_order::threads();
    let mut variants = Variants::open(&arguments.variant)?;
    let mut printed = Vec::new();
    loop {
        let records = variants.batch(arguments.batch_size)?;
        if records.is_empty() {
            break;
        }
        let batch = encode_batch(&mut encoder, &mut reference, &variants.header, &records)?;
        let mut trace = Trace::default();
        let scores = score_batch(&weights, arguments.read_tensor, &batch, threads, &mut trace);
        for (record, score) in records.iter().zip(&scores) {
            let text = format_score(*score);
            if let Some(tmp_file) = &mut tmp_file {
                let _ = writeln!(
                    tmp_file,
                    "{}\t{}\t{}\t[{}]\t{}",
                    record.contig,
                    record.pos,
                    record.reference,
                    record.alternates.join(", "),
                    text
                );
            }
            printed.push(parse_score(&text));
        }
    }
    drop(tmp_file);

    create_output_vcf(arguments, &printed)
}

/// `create_output_vcf.py`: the VCF once more, with the score each record was printed with.
fn create_output_vcf(arguments: &Arguments, printed: &[f32]) -> Result<(), Stop> {
    let label = if arguments.read_tensor {
        "CNN_2D"
    } else {
        "CNN_1D"
    };
    let variants = Variants::open(&arguments.variant)?;
    let mut header = variants.header.clone();
    if !header.add_info(label, SCORE_DESCRIPTION) {
        return Err(Stop::Python(format!(
            "ValueError: Header already exists for id={label}"
        )));
    }

    // pysam's mode "w" goes by the name.
    let output = Path::new(&arguments.output);
    let binary = arguments.output.ends_with(".bcf");
    let failed = |error| failed(&arguments.output, error);
    let (scratch, file) = Scratch::create(output).map_err(failed)?;
    let mut plain = None;
    let mut blocks = None;
    let file: &mut dyn Write = if binary || arguments.output.ends_with(".gz") {
        blocks.insert(htsjdk_bgzf::BgzfWriter::new(file))
    } else {
        plain.insert(BufWriter::new(file))
    };
    let start = if binary {
        bcf::header(&header)
    } else {
        header.format_text().into_bytes()
    };
    file.write_all(&start).map_err(failed)?;
    let mut stop = None;
    if printed.is_empty() {
        // `next(scoredVariants)` on nothing, and the header is all that was written.
        stop = Some("StopIteration".to_string());
    }
    for (record, score) in variants.zip(printed) {
        let mut record = record?;
        // `re.sub('[\[\]]', '', ...)` takes a breakend's brackets out of one side of the test.
        if record.alternates.iter().any(|alt| alt.contains(['[', ']'])) {
            stop = Some(format!(
                "Score file out of sync with original VCF at {}:{}",
                record.contig, record.pos
            ));
            break;
        }
        record.set_float(label, *score);
        if binary && record.rewritten {
            return Err(Stop::Limitation(format!(
                "{}:{} of {} is not encoded as htslib encodes it, and this port writes a BCF of its \
                 own encoding",
                record.contig, record.pos, arguments.variant
            )));
        }
        let written = if binary {
            (record.ready(&header, true)).and_then(|()| bcf::record(&header, &record))
        } else {
            record.format_line(&header).map(String::into_bytes)
        };
        match written {
            Ok(bytes) => file.write_all(&bytes).map_err(failed)?,
            Err(why) => {
                stop = Some(format!("OSError: {why}"));
                break;
            }
        }
    }
    file.flush().map_err(failed)?;
    if let Some(mut blocks) = blocks {
        blocks.finish().map_err(failed)?;
    }
    scratch.put_in_place(output).map_err(failed)?;
    match stop {
        Some(why) => Err(Stop::Python(why)),
        None => Ok(()),
    }
}

/// The directory the weights are in: the variable, or beside the executable.
pub fn weights_directory() -> Option<String> {
    if let Some(directory) = std::env::var_os(weights::DIRECTORY_VARIABLE) {
        return directory.into_string().ok();
    }
    let executable = std::env::current_exe().ok()?;
    let directory = executable.parent()?;
    directory
        .join(weights::ONE_D.0)
        .exists()
        .then(|| directory.to_string_lossy().into_owned())
}

/// `encode_batch`, for the comparison with the reference's dump.
pub fn encode_for_comparison(arguments: &Arguments) -> Result<Vec<(Vec<Record>, Batch)>, Stop> {
    let mut variants = Variants::open(&arguments.variant)?;
    let mut reference = Fasta::open(&arguments.reference)?;
    let mut encoder = match (&arguments.input, arguments.read_tensor) {
        (Some(input), true) => {
            let index = find_index(input).ok_or_else(|| Stop::Python("no index".to_string()))?;
            Encoder::Reads {
                reads: Some(Box::new(
                    ReadsDataSource::open(Path::new(input), Path::new(&index))
                        .map_err(|e| Stop::Python(format!("{e:?}")))?,
                )),
                encoder: Box::new(ReadTensorEncoder::new()),
            }
        }
        _ => Encoder::Reference,
    };
    let mut out = Vec::new();
    loop {
        let records = variants.batch(arguments.batch_size)?;
        if records.is_empty() {
            return Ok(out);
        }
        let batch = encode_batch(&mut encoder, &mut reference, &variants.header, &records)?;
        out.push((records, batch));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_score_prints_as_percent_three_f_does() {
        assert_eq!(format_score(-14.168865), "-14.169");
        assert_eq!(format_score(0.0625), "0.062");
        assert_eq!(format_score(0.1875), "0.188");
        assert_eq!(format_score(-0.0001), "-0.000");
        assert_eq!(format_score(f32::NAN), "nan");
        assert_eq!(format_score(f32::INFINITY), "inf");
        assert_eq!(format_score(f32::NEG_INFINITY), "-inf");
    }
}
