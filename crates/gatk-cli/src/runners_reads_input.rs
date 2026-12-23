//! `SamReaderFactory.open` for the tools that open their reads themselves rather than through
//! [`super::read_walker_startup`]: a BAM is opened as it is, SAM text is parsed a line at a time
//! and a CRAM decoded a container at a time, where the source is traversed, and into a scratch BAM
//! only for the callers that seek about in it. Nothing holds the file.

use super::*;
use gatk_engine::read_validation::{decode_header, report, HeaderError, Validation};
use gatk_engine::reads::{named_path, unknown_contig, QueryInterval};
use gatk_tools::read_walker_refusal::{ILLEGAL_ARGUMENT, SAM_FORMAT};
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_bam::text_parse::{self, ParseError, ValidationStringency};
use std::io::{BufRead, Read};
use std::path::Path;

/// `--read-validation-stringency`, or a Picard-style tool's own argument, which defaults to STRICT
/// where the engine's defaults to SILENT.
pub(crate) fn stringency(parser: &Parser) -> ValidationStringency {
    let given = |name| argument(parser, name);
    match given("read-validation-stringency")
        .or_else(|| given("VALIDATION_STRINGENCY"))
        .as_deref()
    {
        Some("STRICT") => ValidationStringency::Strict,
        Some("LENIENT") => ValidationStringency::Lenient,
        _ => ValidationStringency::Silent,
    }
}

/// The reads at `path` as a [`ReadsDataSource`], `index` being what the caller found beside them.
///
/// For a BAM, `index` is its `.bai`, opened as [`ReadsDataSource::open`] does; for a CRAM, its
/// `.crai` or `.bai`, refused here when it is neither. SAM text has no index. Text that does
/// not start as SAM, and anything else that is not CRAM, goes to the BAM open, so its refusal is
/// the one it was. A CRAM or a SAM line that does not decode is refused where the traversal reaches
/// it.
pub(crate) fn open_reads(
    parser: &Parser,
    path: &Path,
    index: Option<&Path>,
) -> Result<ReadsDataSource, Thrown> {
    open_reads_at(parser, path, index, stringency(parser))
}

/// [`open_reads`] for a tool that opens them with a factory of its own.
pub(crate) fn open_reads_at(
    parser: &Parser,
    path: &Path,
    index: Option<&Path>,
    stringency: ValidationStringency,
) -> Result<ReadsDataSource, Thrown> {
    open(path, index, stringency, || {
        argument(parser, "reference").map(Some).ok_or_else(|| {
            Thrown::user(
                "A reference file is required when using CRAM files.  A reference is specified \
                 with the -R command line argument.",
            )
        })
    })
}

/// [`open_reads`] for a tool that may give htsjdk no `reference`, as a bare
/// `new ReadsPathDataSource(path)` does: a CRAM then decodes until a slice needs it, and is refused
/// there.
pub(crate) fn open_reads_against(
    path: &Path,
    reference: Option<String>,
    stringency: ValidationStringency,
) -> Result<ReadsDataSource, Thrown> {
    open(path, None, stringency, || Ok(reference))
}

fn open(
    path: &Path,
    index: Option<&Path>,
    stringency: ValidationStringency,
    cram_reference: impl FnOnce() -> Result<Option<String>, Thrown>,
) -> Result<ReadsDataSource, Thrown> {
    let as_bam = || {
        match index {
            Some(index) => ReadsDataSource::open(path, index),
            None => ReadsDataSource::open_unindexed(path),
        }
        .and_then(|source| source.validating(&named_path(path), stringency))
        .map_err(reads_traversal_error)
    };
    if magic(path).is_ok_and(|magic| magic == b"CRAM") {
        return cram_source(path, cram_reference()?, index, stringency, false);
    }
    if !is_sam_text(path) {
        return as_bam();
    }
    sam_source(path, stringency, false, false)?.map_or_else(as_bam, Ok)
}

/// The first four bytes of the file at `path`, or as many as it has.
fn magic(path: &Path) -> std::io::Result<Vec<u8>> {
    let mut magic = Vec::new();
    let file = gatk_engine::reads::open_path(path)?;
    file.take(4).read_to_end(&mut magic)?;
    Ok(magic)
}

/// The file at `path`, inflated when it is compressed, and whether it is.
pub(crate) fn text(path: &Path) -> std::io::Result<(Box<dyn BufRead + Send>, bool)> {
    let file = gatk_engine::reads::open_path(path)?;
    let mut file = std::io::BufReader::with_capacity(1 << 20, file);
    if !gatk_tools::read_walker_refusal::is_block_compressed(file.fill_buf()?) {
        return Ok((Box::new(file), false));
    }
    let inflated = flate2::bufread::MultiGzDecoder::new(file);
    let inflated = std::io::BufReader::with_capacity(1 << 20, inflated);
    Ok((Box::new(inflated), true))
}

thread_local! {
    /// Where each CRAM or SAM text opened by this thread's tool leaves the refusal its decode ended
    /// with.
    static DECODE_REFUSALS: std::cell::RefCell<Vec<Refusal>> = const { std::cell::RefCell::new(Vec::new()) };
}

type Refusal = std::sync::Arc<std::sync::Mutex<Option<Thrown>>>;

/// The refusal of the CRAMs and SAM texts opened since the last call, if a traversal reached one: what the tool
/// ends with, whatever it made of the read error, since nothing in GATK catches htsjdk's.
pub(crate) fn take_decode_refusal() -> Option<Thrown> {
    DECODE_REFUSALS
        .take()
        .into_iter()
        .find_map(|refusal| refusal.lock().ok()?.take())
}

/// The CRAM at `path` as a source, queried by `index` when there is one. Only its header and the
/// index are read here, and each read is validated at `stringency` as it is decoded. `disq` reads
/// the containers its index gives, which need none after them to end the file.
pub(crate) fn cram_source(
    path: &Path,
    reference: Option<String>,
    index: Option<&Path>,
    stringency: ValidationStringency,
    disq: bool,
) -> Result<ReadsDataSource, Thrown> {
    let header = open_cram(path)?;
    let validation = Validation::new(&header, stringency, true);
    let index = index.map(|index| cram_index(index, &header)).transpose()?;
    let indexed = index.is_some();
    let at = path.to_path_buf();
    Ok(decoded_source(
        path,
        header,
        indexed,
        validation,
        move |intervals, counted, validation| {
            let query = index.as_ref().zip(intervals);
            let query = query.map(|(index, intervals)| Query::new(index, intervals));
            let needs_end = !(disq && index.is_some());
            let reference = reference.as_deref();
            // What is wrong with a read is said with its name.
            let counted = counted && validation.is_none();
            let records = cram_records(&at, reference, query, needs_end, counted);
            let records = records.zip(1..).map(move |(record, number)| {
                let record = record?;
                if let Some(validation) = &validation {
                    let checked = validation.check(&record, number, true);
                    checked.map_err(|refusal| Thrown::non_user(SAM_FORMAT, refusal))?;
                }
                Ok(record)
            });
            Ok(records.map(move |record| record.map_err(|thrown| refused_by(disq, thrown))))
        },
    ))
}

/// A decode's refusal as the tool ends with it. Disq's driver finds a CRAM's containers, and the end
/// of a cut file with them; its tasks decode the reads.
fn refused_by(disq: bool, thrown: Thrown) -> Thrown {
    match thrown.exception {
        gatk_tools::read_walker_refusal::RUNTIME_EOF => thrown,
        _ if disq => super::spark_runners::task_failed(thrown),
        _ => thrown,
    }
}

/// The SAM text at `path` as a source, `None` when its header is not text or its first line is
/// neither one of a header nor a record. Only those are read here. `disq` reads it for a Spark tool:
/// any line that starts with `@` is of the header, and the lines have lost their numbers; `to_text`
/// is one that writes SAM text.
pub(crate) fn sam_source(
    path: &Path,
    stringency: ValidationStringency,
    disq: bool,
    to_text: bool,
) -> Result<Option<ReadsDataSource>, Thrown> {
    let mut text = SamText::open(path, stringency)?;
    report(&text.header_errors, None, stringency).map_err(reads_traversal_error)?;
    if text.number == 1 && matches!(text.next(), Some(Err(_))) {
        return Ok(None);
    }
    let at = path.to_path_buf();
    Ok(Some(decoded_source(
        path,
        text.header,
        false,
        None,
        move |_, _, _| {
            let text = SamText::open(&at, stringency)?;
            let text = SamText {
                disq,
                to_text,
                ..text
            };
            Ok(text.map(move |record| record.map_err(|thrown| refused_by(disq, thrown))))
        },
    )))
}

/// The file at `path` as a source: decoded where it is traversed, and transcoded to a scratch BAM
/// when it is asked for more than one traversal of its intervals. `records` is asked for the reads
/// that the intervals need, whether they are only counted, and for them to be validated, which
/// those of a scratch BAM are as a traversal reaches them.
fn decoded_source<I, F>(
    path: &Path,
    header: SamHeader,
    indexed: bool,
    validation: Option<std::sync::Arc<Validation>>,
    records: F,
) -> ReadsDataSource
where
    F: Fn(Option<&[QueryInterval]>, bool, Option<std::sync::Arc<Validation>>) -> Result<I, Thrown>
        + Send
        + Sync
        + 'static,
    I: Iterator<Item = Result<htsjdk_bam::record::BamRecord, Thrown>> + 'static,
{
    let refusal = Refusal::default();
    DECODE_REFUSALS.with_borrow_mut(|refusals| refusals.push(refusal.clone()));
    let refused = move |thrown: Thrown| {
        let error = gatk_engine::reads::ReadsError::Malformed(format!("{thrown:?}"));
        *refusal.lock().expect("no decode panicked") = Some(thrown);
        error
    };
    let records = std::sync::Arc::new(records);
    let (decoded, decode_refused) = (records.clone(), refused.clone());
    let each = validation.clone();
    let decode = move |intervals: Option<&[QueryInterval]>, counted| {
        let refused = decode_refused.clone();
        let records = decoded(intervals, counted, each.clone()).map_err(&refused)?;
        Ok(
            Box::new(records.map(move |record| record.map_err(&refused)))
                as gatk_engine::reads::DecodedRecords,
        )
    };
    let own_header = header.clone();
    let transcode = move || {
        let mut refusal = None;
        let records = records(None, false, None)
            .map_err(&refused)?
            .map_while(|record| record.map_err(|error| refusal = Some(error)).ok());
        let (scratch, bai) = write_scratch(&own_header, records, indexed).map_err(&refused)?;
        if let Some(refusal) = refusal {
            return Err(refused(refusal));
        }
        let mut source = ReadsDataSource::open_unindexed(&scratch.0)?;
        if let Some(bai) = bai {
            source.load_index_bytes(&bai)?;
        }
        Ok(source)
    };
    ReadsDataSource::decoded(path, header, indexed, Box::new(decode), Box::new(transcode))
        .validated_by(validation)
}

/// Whether `path` is SAM text, which `SamReaderFactory.open` takes any file for that is no BAM and
/// no CRAM, one in BGZF or gzip too, and an empty one. htsjdk cannot query it, and it has no index
/// whatever sits beside it.
pub(crate) fn is_sam_text(path: &Path) -> bool {
    use gatk_tools::read_walker_refusal::{is_block_compressed, BAM_MAGIC};
    let magic = magic(path).and_then(|magic| {
        if !is_block_compressed(&magic) {
            return Ok(magic);
        }
        let mut inflated = Vec::new();
        let file = gatk_engine::reads::open_path(path)?;
        let file = flate2::read::MultiGzDecoder::new(file);
        file.take(4).read_to_end(&mut inflated)?;
        Ok(inflated)
    });
    magic.is_ok_and(|magic| magic != BAM_MAGIC && magic != b"CRAM")
}

/// `ReadsPathDataSource.isQueryableByInterval` for one file: an index found beside it, which SAM
/// text never has.
pub(crate) fn is_indexed(path: &Path) -> bool {
    !is_sam_text(path) && gatk_engine::reads::find_index(path).is_some()
}

/// The inputs no index was given for or found beside, which SAM text always is.
pub(crate) fn unindexed_inputs(parser: &Parser) -> Vec<String> {
    let given = !arguments(parser, "read-index").is_empty();
    let mut inputs = arguments(parser, "input");
    inputs.retain(|path| {
        let path = Path::new(path);
        is_sam_text(path) || !(given || is_indexed(path))
    });
    inputs
}

/// `ReadsPathDataSource.raiseExceptionForMissingIndex`, which names them.
pub(crate) fn missing_index(parser: &Parser, reason: &str) -> Thrown {
    let commands: String = unindexed_inputs(parser)
        .iter()
        .map(|path| format!("\nsamtools index {}", java_absolute_path(path)))
        .collect();
    Thrown::user(format!(
        "{reason}\nPlease index all input files:\n{commands}\n"
    ))
}

/// `GATKTool.validateSequenceDictionaries` for reads, a reference and a master dictionary, which
/// the argument turns off wholesale. A CRAM input asks more of both: the master and the reference
/// must hold every contig the reads do.
pub(crate) fn validate_reads_dictionaries(
    parser: &Parser,
    master: Option<&SamHeader>,
    reference: Option<&SamHeader>,
    reads: &SamHeader,
    cram: bool,
) -> Result<(), Thrown> {
    if flag(parser, "disable-sequence-dictionary-validation") {
        return Ok(());
    }
    let check = |name1: &str, dict1: &SamHeader, name2: &str, dict2: &SamHeader, superset: bool| {
        gatk_tools::sequence_dictionary::validate(
            name1,
            &dict1.sequences,
            name2,
            &dict2.sequences,
            superset,
            false,
        )
        .map_err(|refusal| Thrown {
            failure: Failure::User,
            exception: refusal.java_class(),
            message: Some(refusal.message()),
        })
    };
    if let Some(master) = master {
        check("master sequence dictionary", master, "reads", reads, cram)?;
        if let Some(reference) = reference {
            check(
                "master sequence dictionary",
                master,
                "reference",
                reference,
                cram,
            )?;
        }
    }
    if let Some(reference) = reference {
        check("reference", reference, "reads", reads, cram)?;
    }
    Ok(())
}

/// A scratch BAM in the temporary directory, removed when dropped. The source has opened it by
/// then, and holds what it needs of it.
pub(crate) struct Scratch(pub(crate) std::path::PathBuf);

impl Scratch {
    /// A name of its own in `directory`, where nothing is yet.
    pub(crate) fn new(directory: &Path) -> Self {
        static NEXT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        Scratch(directory.join(format!(
            ".gatk-rs-reads.{}.{}.bam",
            std::process::id(),
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        )))
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// The scratch BAM, written from `records`. Level one: it is read once, right away, so time beats
/// size. Its `.bai`, when asked for, is built as it is written.
pub(crate) fn write_scratch(
    header: &SamHeader,
    records: impl Iterator<Item = htsjdk_bam::record::BamRecord>,
    indexed: bool,
) -> Result<(Scratch, Option<Vec<u8>>), Thrown> {
    use std::io::Write;
    let failure = |error: String| Thrown::non_user(PORT_FAILURE, error);
    let scratch = Scratch::new(&std::env::temp_dir());
    let file = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&scratch.0).map_err(|error| failure(error.to_string()))?,
    );
    let (mut file, bai) = gatk_tools::sam_output::write_stream(
        file,
        header,
        records.map(Ok),
        indexed,
        1,
        htsjdk_bgzf::Deflater::Gkl,
    )
    .map_err(|error| failure(format!("{error:?}")))?;
    file.flush().map_err(|error| failure(error.to_string()))?;
    Ok((scratch, bai))
}

/// The header of the CRAM at `path`.
pub(crate) fn open_cram(path: &Path) -> Result<SamHeader, Thrown> {
    let containers = Containers::open(path, None)?;
    if containers.major > 0 {
        return super::cram_header(&containers.sam_header);
    }
    // What it starts with is not whole, which htsjdk-cram says.
    let reader = htsjdk_cram::reader::CramReader::from_read(containers);
    Ok(reader.map_err(cram_refusal)?.header)
}

pub(crate) fn cram_refusal(error: htsjdk_cram::reader::CramError) -> Thrown {
    Thrown {
        // The crate prints an exception with no message as Java's string concatenation does.
        message: Some(error.message()).filter(|message| message != "null"),
        ..Thrown::non_user(error.java_exception(), "")
    }
}

/// The threads that decode a CRAM, and the containers decoded at once. Two keep up with a walker, and
/// htsjdk-cram's reader, which holds as many as the pool of the thread it is on has threads, held
/// eight on rayon's own, in twice the memory.
const CRAM_THREADS: usize = 2;

/// A CRAM decoded against `reference` one container at a time, ending with its refusal if it has
/// one. Reads that are only `counted` may hold no more than `ReadsDataSource::only_count` says.
///
/// [`cram_decode`](super::cram_decode) decodes the containers of one reference it is certain of,
/// and htsjdk-cram the others, and the rest of the file once they are more: what makes a container
/// uncertain is most often how the whole file was written.
fn cram_records(
    path: &Path,
    reference: Option<&str>,
    query: Option<Query>,
    needs_end: bool,
    counted: bool,
) -> impl Iterator<Item = Result<htsjdk_bam::record::BamRecord, Thrown>> {
    let (path, reference) = (path.to_path_buf(), reference.map(str::to_string));
    let (sender, containers) = std::sync::mpsc::sync_channel(1);
    let decode = move || -> Result<(), Thrown> {
        let _pool = rayon::ThreadPoolBuilder::new()
            .num_threads(rayon::current_num_threads().min(CRAM_THREADS))
            .use_current_thread()
            .build()
            .map_err(|error| Thrown::non_user(PORT_FAILURE, error.to_string()))?;
        let unreadable = |error: std::io::Error| Thrown::user(error.to_string());
        let mut containers = Containers::open(&path, query)?;
        let mut fasta: Box<dyn htsjdk_cram::reader::ReferenceSource> = match &reference {
            Some(reference) => cram_reference(reference),
            // `CRAMLazyReferenceSource`, which throws for the first sequence a slice needs.
            None => Box::new(htsjdk_cram::reader::LazyReference),
        };
        let mut preamble = Vec::new();
        let mut decoders = None;
        if let (Some(reference), 3) = (&reference, containers.major) {
            preamble = containers.take_kept().map_err(unreadable)?;
            let header = htsjdk_cram::reader::CramReader::from_read(&preamble[..])
                .map_err(cram_refusal)?
                .header;
            let decoder =
                || super::cram_decode::Decoder::new(&header, Path::new(reference), counted);
            decoders = decoder().zip(decoder());
        }
        let (mut certain, mut uncertain) = (0, 0);
        loop {
            // The containers left to htsjdk-cram.
            let mut left = Vec::new();
            while let Some((one, other)) = &mut decoders {
                let Some(first) = containers.take_single().map_err(unreadable)? else {
                    break;
                };
                let second = containers.take_single().map_err(unreadable)?;
                let decoded = rayon::join(
                    || one.decode(&first),
                    || second.as_deref().and_then(|second| other.decode(second)),
                );
                for (bytes, records) in [(Some(first), decoded.0), (second, decoded.1)] {
                    match records {
                        Some(records) if left.is_empty() => {
                            certain += 1;
                            if sender.send(records).is_err() {
                                // The traversal ended before the file.
                                return Ok(());
                            }
                        }
                        _ => {
                            let bytes = bytes.unwrap_or_default();
                            if !containers.intact(&bytes) {
                                break;
                            }
                            left.extend(bytes);
                        }
                    }
                }
                if !left.is_empty() {
                    uncertain += 1;
                    break;
                }
            }
            if uncertain > certain {
                decoders = None;
            }
            containers.stops_at_single = decoders.is_some();
            let input = preamble.chain(&left[..]).chain(&mut containers);
            let mut reader =
                htsjdk_cram::reader::CramReader::from_read(input).map_err(cram_refusal)?;
            while let Some(records) = reader
                .next_container(fasta.as_mut())
                .map_err(cram_refusal)?
            {
                if sender.send(records).is_err() {
                    return Ok(());
                }
            }
            drop(reader);
            if !containers.stopped() {
                break;
            }
        }
        if let Some(damaged) = containers.damaged {
            return Err(damaged);
        }
        if containers.cut && needs_end {
            // The end of the file where `CramContainerIterator` reads a container's header.
            return Err(cram_refusal(htsjdk_cram::file::FileError::Truncated.into()));
        }
        Ok(())
    };
    let mut decoding = Some(std::thread::spawn(decode));
    let mut container = Vec::new().into_iter();
    std::iter::from_fn(move || loop {
        if let Some(record) = container.next() {
            return Some(Ok(record));
        }
        match containers.recv() {
            Ok(records) => container = records.into_iter(),
            Err(_) => {
                return match decoding.take()?.join() {
                    Ok(ended) => ended.err().map(Err),
                    Err(panic) => std::panic::resume_unwind(panic),
                }
            }
        }
    })
}

/// A CRAM's bytes: all of them, or for a query the containers `CRAMFileReader.query` decodes, those
/// the index gives whose headers say that a read of theirs may overlap an interval. From the first
/// header that does not parse on, every byte, so that the reader refuses what it refuses of the
/// whole file.
struct Containers {
    file: htsjdk_nio::Input,
    length: u64,
    query: Option<Query>,
    /// Zero for a file whose start does not parse.
    major: u8,
    /// The content of the block that holds the SAM header.
    sam_header: Vec<u8>,
    /// Where the next container starts, and the bytes before it still to hand over.
    at: u64,
    kept: std::ops::Range<u64>,
    /// Whether `kept` is a container, and a whole one of one reference, or of none.
    container: bool,
    single: bool,
    /// Whether reading ends before such a container.
    stops_at_single: bool,
    /// Whether no container is left to read, and whether the file ended where one was expected.
    done: bool,
    cut: bool,
    /// The container [`Read`] is handing over, and the refusal of one that is damaged: the last,
    /// after whose predecessors the reads end.
    loaded: std::io::Cursor<Vec<u8>>,
    damaged: Option<Thrown>,
}

/// `CRAMFileReader.query` over optimized intervals: what `CramSpanContainerIterator` walks.
struct Query {
    intervals: Vec<QueryInterval>,
    chunks: std::vec::IntoIter<htsjdk_bam::index::Chunk>,
    /// The offset of the last container of the chunk being read.
    last: u64,
}

impl Query {
    fn new(index: &htsjdk_bam::index::BamIndex, intervals: &[QueryInterval]) -> Self {
        let chunks: Vec<_> = intervals
            .iter()
            .filter_map(|interval| {
                let reference = index.references.get(interval.reference_index as usize)?;
                htsjdk_bam::query::chunks_overlapping(
                    &reference.bins,
                    &reference.linear_index,
                    interval.start,
                    interval.end,
                )
            })
            .flatten()
            .collect();
        Query {
            intervals: intervals.to_vec(),
            chunks: htsjdk_bam::query::optimize_chunk_list(&chunks, 0).into_iter(),
            last: 0,
        }
    }

    /// The container to read at or after `at`.
    fn next(&mut self, at: u64) -> Option<u64> {
        let mut next = at;
        while next > self.last {
            let chunk = self.chunks.next()?;
            next = next.max(chunk.start >> 16);
            self.last = chunk.end >> 16;
        }
        Some(next)
    }

    /// `CRAMIterator.containerMatchesQuery`. The unmapped reads placed at their mates are outside
    /// the span a header gives, so a query that reaches nothing else of a container misses them.
    fn matches(&self, header: &htsjdk_cram::container::ContainerHeader) -> bool {
        let container = QueryInterval {
            reference_index: header.reference_context_id,
            start: header.alignment_start,
            end: header.alignment_start + header.alignment_span - 1,
        };
        header.reference_context_id < 0
            || self
                .intervals
                .iter()
                .any(|interval| container.overlaps(interval))
    }
}

/// `SamIndexes.asBaiSeekableStreamOrNull`: the index at `path`, a `.bai` as it is and a `.crai` as
/// `CRAIIndex.openCraiFileAsBaiStream` makes one of it, or `CRAMFileReader`'s refusal of it.
fn cram_index(path: &Path, header: &SamHeader) -> Result<htsjdk_bam::index::BamIndex, Thrown> {
    let bytes = gatk_engine::reads::open_path(path)
        .and_then(|file| {
            let mut bytes = Vec::new();
            std::io::BufReader::new(file).read_to_end(&mut bytes)?;
            Ok(bytes)
        })
        .map_err(|error| Thrown::user(error.to_string()))?;
    let bai = if bytes.starts_with(b"BAI\x01") {
        bytes
    } else if bytes.starts_with(&[0x1f, 0x8b]) {
        let refused = |message| Thrown::non_user("htsjdk.samtools.cram.CRAMException", message);
        let mut decoder = flate2::read::MultiGzDecoder::new(&bytes[..]);
        if decoder.header().is_none() {
            return Err(Thrown::non_user(
                "htsjdk.samtools.util.RuntimeIOException",
                "Error reading CRAI index from output stream",
            ));
        }
        let mut text = Vec::new();
        // GATK's `Scanner` takes a stream that fails for one that has ended, and forgets what it had
        // read ahead: by where the cut is, all the reads, a refusal, or none of them without a word.
        decoder.read_to_end(&mut text).map_err(|error| {
            let path = path.display();
            refused(format!("The CRAI index {path} is cut or damaged: {error}"))
        })?;
        let mut entries = Vec::new();
        for line in String::from_utf8_lossy(&text).lines() {
            let entry = htsjdk_cram::crai::CraiEntry::parse(line)
                .map_err(|error| refused(error.message()))?;
            // `BAIEntry`'s own refusals, of what indexes a slice of several references or none.
            let (start, span) = (entry.alignment_start, entry.alignment_span);
            if entry.sequence_id == -2 {
                let message = "Attempt to create BAI entry from a multi ref context";
                return Err(refused(message.to_string()));
            }
            if entry.sequence_id == -1 && !(matches!(start, -1 | 0) && matches!(span, 0 | 1)) {
                return Err(refused(format!(
                    "Attempt to create a bai entry for an unmapped slice with unexpected \
                     alignment start ({start}) or span ({span}) values"
                )));
            }
            entries.push(htsjdk_cram::bai::BaiEntry {
                reference: entry.sequence_id,
                alignment_start: entry.alignment_start,
                alignment_span: entry.alignment_span,
                mapped: 0,
                unmapped: 0,
                unplaced: 0,
                container_offset: entry.container_start_byte_offset,
                slice_offset: i64::from(entry.slice_byte_offset_from_compression_header_start),
                landmark_index: 0,
            });
        }
        let lengths = header.sequences.iter().map(|sequence| sequence.length);
        let mut indexer = htsjdk_cram::bai::CramBaiIndexer::new(lengths.collect());
        indexer.process_container(entries).map_err(cram_refusal)?;
        indexer.finish()
    } else {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "CRAM index must be a BAI or CRAI stream",
        ));
    };
    htsjdk_bam::index::read_bai(&bai)
        .map_err(|error| Thrown::non_user("htsjdk.samtools.SAMException", format!("{error:?}")))
}

impl Containers {
    fn open(path: &Path, query: Option<Query>) -> Result<Self, Thrown> {
        let mut containers = gatk_engine::reads::open_path(path)
            .and_then(|file| Self::new(file, query))
            .map_err(|error| Thrown::user(error.to_string()))?;
        containers.damaged.take().map_or(Ok(containers), Err)
    }

    fn new(file: htsjdk_nio::Input, query: Option<Query>) -> std::io::Result<Self> {
        let length = file.len()?;
        let mut containers = Containers {
            file,
            length,
            query,
            major: 0,
            sam_header: Vec::new(),
            at: length,
            kept: 0..length,
            container: false,
            single: false,
            stops_at_single: false,
            done: true,
            cut: false,
            loaded: std::io::Cursor::default(),
            damaged: None,
        };
        match containers.parse(0, |bytes| super::cram_preamble(bytes).ok())? {
            Some(Ok((definition, sam_header, at))) => {
                containers.major = definition.major;
                containers.sam_header = sam_header;
                containers.at = at as u64;
                containers.kept = 0..containers.at.min(length);
                containers.done = false;
            }
            Some(Err(damaged)) => containers.damaged = Some(super::cram_damage(damaged)),
            None => {}
        }
        Ok(containers)
    }

    /// Whether the blocks of a container are the ones their checksums were made of, as `Block.read`
    /// asks and htsjdk-cram does not.
    fn intact(&mut self, container: &[u8]) -> bool {
        let header = htsjdk_cram::container::ContainerHeader::read(container, self.major).ok();
        let damaged =
            header.and_then(|header| super::damaged_cram_block(container, &header, self.major));
        if let Some(damaged) = damaged {
            self.damaged = Some(super::cram_damage(damaged));
            self.done = true;
            self.kept = 0..0;
        }
        self.damaged.is_none()
    }

    /// What `parse` makes of the bytes from `at`, given more of them until it makes something.
    fn parse<T>(&self, at: u64, parse: impl Fn(&[u8]) -> Option<T>) -> std::io::Result<Option<T>> {
        let mut bytes = Vec::new();
        loop {
            let read = bytes.len() as u64;
            let wanted = (read * 4).max(1 << 10).min(self.length - at);
            if wanted == read {
                return Ok(None);
            }
            bytes.resize(wanted as usize, 0);
            self.file
                .read_exact_at(&mut bytes[read as usize..], at + read)?;
            if let Some(parsed) = parse(&bytes) {
                return Ok(Some(parsed));
            }
        }
    }

    /// Moves `kept`, once handed over, to the next container to read.
    fn advance(&mut self) -> std::io::Result<()> {
        while self.kept.is_empty() && !self.done {
            if let Some(query) = &mut self.query {
                let Some(next) = query.next(self.at) else {
                    self.done = true;
                    break;
                };
                self.at = next;
            }
            (self.container, self.single) = (false, false);
            if self.at >= self.length {
                (self.done, self.cut) = (true, true);
                break;
            }
            let header = self.parse(self.at, |bytes| {
                htsjdk_cram::container::ContainerHeader::read(bytes, self.major).ok()
            })?;
            let Some(header) = header else {
                self.done = true;
                self.kept = self.at..self.length;
                break;
            };
            if header.is_eof() {
                self.done = true;
                break;
            }
            let end = self.at + header.byte_length as u64 + header.blocks_byte_size.max(0) as u64;
            self.kept = self.at..end.min(self.length);
            self.at = end;
            let query = self.query.as_ref();
            if query.is_none_or(|query| query.matches(&header)) {
                self.container = true;
                self.single = header.reference_context_id >= -1 && end <= self.length;
            } else {
                // One that a query passes over is read all the same.
                let passed = self.take_kept()?;
                self.intact(&passed);
            }
        }
        Ok(())
    }

    /// The bytes kept, all at once.
    fn take_kept(&mut self) -> std::io::Result<Vec<u8>> {
        let mut bytes = vec![0; (self.kept.end - self.kept.start) as usize];
        self.file.read_exact_at(&mut bytes, self.kept.start)?;
        self.kept.start = self.kept.end;
        Ok(bytes)
    }

    /// The next container, if it is one of one reference or of none.
    fn take_single(&mut self) -> std::io::Result<Option<Vec<u8>>> {
        self.advance()?;
        if self.kept.is_empty() || !self.single {
            return Ok(None);
        }
        self.take_kept().map(Some)
    }

    /// Whether reading ended before a container of one reference, and not at the end.
    fn stopped(&self) -> bool {
        self.stops_at_single && self.single && !self.kept.is_empty()
    }
}

impl Read for Containers {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        let read = self.loaded.read(buffer)?;
        if read > 0 {
            return Ok(read);
        }
        self.advance()?;
        if self.stopped() {
            return Ok(0);
        }
        if self.container && !self.kept.is_empty() {
            let container = self.take_kept()?;
            if !self.intact(&container) {
                return Ok(0);
            }
            self.loaded = std::io::Cursor::new(container);
            return self.loaded.read(buffer);
        }
        let wanted = (self.kept.end - self.kept.start).min(buffer.len() as u64) as usize;
        let read = self.file.read_at(&mut buffer[..wanted], self.kept.start)?;
        self.kept.start += read as u64;
        Ok(read)
    }
}

/// The records of SAM text read a line at a time: the header is the leading `@` lines. A line that
/// does not parse ends them.
struct SamText {
    reader: Box<dyn BufRead + Send>,
    /// The file its refusals name, which a compressed one has lost by then.
    file: Option<String>,
    header: SamHeader,
    header_errors: Vec<HeaderError>,
    contigs: std::collections::HashMap<String, i32>,
    stringency: ValidationStringency,
    validation: Option<std::sync::Arc<Validation>>,
    /// Whether it is read as [`sam_source`] says of Disq.
    disq: bool,
    /// Whether Disq writes the reads as text again.
    to_text: bool,
    /// The next line, empty at the end, and its number from one.
    line: Vec<u8>,
    number: usize,
}

impl SamText {
    fn open(path: &Path, stringency: ValidationStringency) -> Result<SamText, Thrown> {
        let (mut reader, compressed) = text(path).map_err(not_inflated)?;
        let mut line = Vec::new();
        let text = leading_header_lines(&mut reader, &mut line).map_err(not_inflated)?;
        let text = String::from_utf8_lossy(&text);
        let (header, header_errors) = decode_header(&text).map_err(reads_traversal_error)?;
        let contigs = (0..)
            .zip(&header.sequences)
            .map(|(index, sequence)| (sequence.name.clone(), index))
            .collect();
        Ok(SamText {
            reader,
            file: (!compressed).then(|| path.display().to_string()),
            validation: Validation::new(&header, stringency, false),
            header,
            header_errors,
            contigs,
            stringency,
            disq: false,
            to_text: false,
            line,
            number: text.lines().count() + 1,
        })
    }

    /// What a sequence is called without its description, and its index.
    fn place<'a>(&self, name: &'a str) -> (Option<&'a str>, i32) {
        let blank = [' ', '\x0b', '\x0c', '\r'];
        let name = name.split(blank).next().unwrap_or(name);
        let index = self.contigs.get(name).copied();
        (Some(name), index.unwrap_or_else(|| unknown_contig(name)))
    }

    /// `SAMLineParser.parseLine`: the record of the line, or why there is none. For most of what is
    /// wrong with one only STRICT refuses it: LENIENT prints it and reads on, as SILENT does.
    fn parsed(&self) -> Result<BamRecord, Thrown> {
        // A byte that is not UTF-8 is read as U+FFFD.
        let line = String::from_utf8_lossy(&self.line);
        let line = line.trim_end_matches('\n').trim_end_matches('\r');
        let refused = |(class, reason): (&'static str, String)| {
            if class != SAM_FORMAT {
                return Thrown::non_user(class, reason);
            }
            let refusal = gatk_tools::read_walker_refusal::Refusal::NotSamText {
                reason,
                file: self.file.clone().filter(|_| !self.disq),
                number: (!self.disq).then_some(self.number),
                line: line.to_string(),
            };
            Thrown::non_user(refusal.exception(), refusal.message())
        };
        // Disq writes it as UTF-8, where the BAM that the reads pass through here has a byte for a
        // character, as a BAM that GATK writes has.
        if self.to_text && line.chars().any(|each| each > '\u{ff}') {
            let reason = "a character past U+00FF, or a byte that is not UTF-8, in a read";
            return Err(refused((ILLEGAL_ARGUMENT, format!("{reason}: {line}"))));
        }
        let format = |reason: &str| refused((SAM_FORMAT, reason.to_string()));
        // `reportErrorParsingLine`.
        let wrong = |reason: &str| match self.stringency {
            ValidationStringency::Silent => Ok(()),
            ValidationStringency::Strict => Err(format(reason)),
            ValidationStringency::Lenient => {
                let message = format(reason).message.unwrap_or_default();
                eprintln!("Ignoring SAM validation error due to lenient parsing:\n{message}");
                Ok(())
            }
        };
        let silent = self.stringency == ValidationStringency::Silent;

        // `StringUtil.split` drops one empty field from the end.
        let mut fields = line.strip_suffix('\t').unwrap_or(line).split('\t');
        let all = fields.clone();
        let mut column = || fields.next().ok_or_else(|| format("Not enough fields"));
        let (name, flags, contig) = (column()?, column()?, column()?);
        let (start, mapping_quality, cigar) = (column()?, column()?, column()?);
        let (mate, mate_start, insert_size) = (column()?, column()?, column()?);
        let (bases, qualities) = (column()?, column()?);
        if !silent {
            for (at, _) in all.enumerate().filter(|(_, field)| field.is_empty()) {
                wrong(&format!("Empty field at position {at} (zero-based)"))?;
            }
        }

        let not_numeric = |column| format(&format!("Non-numeric value in {column} column"));
        let int = |field: &str, column| field.parse::<i32>().map_err(|_| not_numeric(column));
        // shortcut: GATK keeps any number until the read is written to a BAM.
        let flags = flag_field(flags).map_err(|reason| format(&reason))?;
        let flags = u16::try_from(flags).map_err(|_| not_numeric("FLAG"))?;
        let flag = |mask| flags & mask != 0;
        let known = |column: &str, (name, index): (Option<&str>, i32)| match name {
            Some(name) if index as usize >= self.contigs.len() && !self.contigs.is_empty() => {
                wrong(&format!("{column} '{name}' not found in any SQ record"))
            }
            _ => Ok(()),
        };
        let (reference, reference_index) = match contig {
            "*" => {
                if !flag(0x4) {
                    wrong("RNAME is not specified but flags indicate mapped")?;
                }
                (None, -1)
            }
            _ => {
                if contig == "=" {
                    wrong("= is not a valid value for RNAME field.")?;
                }
                let place = self.place(contig);
                known("RNAME", place)?;
                place
            }
        };
        let alignment_start = int(start, "POS")?;
        let mapping_quality = int(mapping_quality, "MAPQ")?;
        for (is_wrong, reason) in match reference {
            Some(_) => [
                (
                    alignment_start == 0,
                    "POS must be non-zero if RNAME is specified",
                ),
                (
                    !flag(0x4) && cigar == "*",
                    "CIGAR must not be '*' if RNAME is specified",
                ),
                (false, ""),
            ],
            None => [
                (
                    alignment_start != 0,
                    "POS must be zero if RNAME is not specified",
                ),
                (
                    mapping_quality != 0,
                    "MAPQ must be zero if RNAME is not specified",
                ),
                (cigar != "*", "CIGAR must be '*' if RNAME is not specified"),
            ],
        } {
            if is_wrong {
                wrong(reason)?;
            }
        }
        let (mate, mate_reference_index) = match mate {
            "*" => {
                if flag(0x1) && !flag(0x8) {
                    wrong("MRNM not specified but flags indicate mate mapped")?;
                }
                (None, -1)
            }
            _ => {
                if !flag(0x1) {
                    wrong("MRNM specified but flags indicate unpaired")?;
                }
                if mate == "=" {
                    (reference, reference_index)
                } else {
                    let place = self.place(mate);
                    known("MRNM", place)?;
                    place
                }
            }
        };
        let mate_alignment_start = int(mate_start, "MPOS")?;
        let inferred_insert_size = int(insert_size, "ISIZE")?;
        if mate.is_some() {
            if mate_alignment_start == 0 {
                wrong("MPOS must be non-zero if MRNM is specified")?;
            }
        } else {
            if mate_alignment_start != 0 {
                wrong("MPOS must be zero if MRNM is not specified")?;
            }
            if inferred_insert_size != 0 {
                wrong("ISIZE must be zero if MRNM is not specified")?;
            }
        }
        let mut record = BamRecord {
            read_name: name.to_string(),
            flags,
            reference_index,
            alignment_start,
            // shortcut: GATK keeps any number until the read is written to a BAM.
            mapping_quality: u8::try_from(mapping_quality)
                .map_err(|_| format("MAPQ should be < 256."))?,
            mate_reference_index,
            mate_alignment_start,
            inferred_insert_size,
            ..BamRecord::default()
        };
        if bases != "*" {
            if !silent && !bases.bytes().all(text_parse::is_valid_read_base) {
                wrong("Invalid character in read bases")?;
            }
            // `StringUtil.stringToBytes`, the low byte of each character, and
            // `SAMUtils.normalizeBases`.
            let bases = bases.chars().map(|base| base as u32 as u8);
            let normal = bases.map(|base| match base.to_ascii_uppercase() {
                b'.' => b'N',
                base => base,
            });
            record.read_bases.extend(normal);
        }
        if qualities != "*" {
            if bases == "*" {
                wrong("QUAL should not be specified if SEQ is not specified")?;
            }
            // The string of no bases is `*`.
            if qualities.len() != record.read_bases.len().max(1) {
                wrong("length(QUAL) != length(SEQ)")?;
            }
            if let Some(bad) = qualities.chars().find(|bad| !('!'..='~').contains(bad)) {
                let reason = format!("Invalid fastq character: {bad}");
                return Err(refused((ILLEGAL_ARGUMENT, reason)));
            }
            record.base_qualities = text_parse::fastq_to_phred(qualities);
        }
        for field in fields {
            match tag(field) {
                Ok((name, value)) => record.tags.insert(name, value),
                // The tag is left out.
                Err((SAM_FORMAT, reason)) => wrong(&reason)?,
                Err(refusal) => return Err(refused(refusal)),
            }
        }
        // shortcut: GATK looks at it once it is asked for, which SILENT may never do.
        record.cigar =
            text_parse::parse_cigar(cigar).map_err(|error| refused(line_refusal(error)))?;
        // Java's lengths are signed.
        for element in &record.cigar.elements {
            let length = element.length as i32;
            if length < 0 {
                let op = element.op.to_char() as char;
                return Err(refused((
                    ILLEGAL_ARGUMENT,
                    format!(
                        "Cigar element being constructed with negative length: {length} and \
                         operation: {op}"
                    ),
                )));
            }
        }

        if let Some(validation) = &self.validation {
            let errors = validation.errors_as_named(&record, [reference, mate], true, false);
            let (of_cigar, errors): (Vec<_>, Vec<_>) =
                errors.into_iter().partition(|error| error.of_cigar);
            validation
                .process(&record, 0, &of_cigar)
                .map_err(|refusal| Thrown::non_user(SAM_FORMAT, refusal))?;
            for error in errors {
                wrong(&error.message)?;
            }
        }
        Ok(record)
    }
}

/// `SamFlagField.parseDefault`: a flag in decimal, in hexadecimal after `0x`, in octal after another
/// `0`, or as the letters of its bits, which old versions of samtools write.
fn flag_field(flag: &str) -> Result<i32, String> {
    let number = |digits, radix| {
        i32::from_str_radix(digits, radix).map_err(|_| "Non-numeric value in FLAG column".into())
    };
    let unknown = |reason: String| Err(format!("Error in FLAG column: {reason}"));
    match flag.as_bytes() {
        [] => unknown("Could not determine flag field type; saw an empty flag field".into()),
        [b'0', b'x' | b'X', ..] => number(&flag[2..], 16),
        [b'0', _, ..] => number(flag, 8),
        [b'0'..=b'9', ..] => number(flag, 10),
        _ => flag
            .chars()
            .try_fold(0, |bits, letter| match "pPuUrR12sxdS".find(letter) {
                Some(bit) => Ok(bits | 1 << bit),
                None if "fFmM_".contains(letter) => Ok(bits),
                None => unknown(format!(
                    "Unknown flag character '{letter}' in flag '{flag}'"
                )),
            }),
    }
}

/// `TextTagCodec.decode`: the parser's, which has no words for a tag without a type or a name of two
/// letters, takes `nan` and `inf` for numbers, and wraps a value around where the array it is in has
/// no place for it.
fn tag(field: &str) -> Result<(Tag, TagValue), (&'static str, String)> {
    let format = |reason: String| Err((SAM_FORMAT, reason));
    let Some((name, typed)) = field.split_once(':') else {
        return format(format!("Not enough fields in tag '{field}'"));
    };
    if name.len() != 2 {
        // `SAMTag.makeBinaryTag`, which is asked once the value is read.
        tag(&format!("XX:{typed}"))?;
        let reason = format!("String tag does not have length() == 2: {name}");
        return Err((ILLEGAL_ARGUMENT, reason));
    }
    // `String.split` leaves out the last values of an array that are empty.
    let field = match typed.starts_with("B:") {
        true => field.trim_end_matches(','),
        false => field,
    };
    let array = field[3..].strip_prefix("B:f,");
    if let Some(floats) = array.or(field[3..].strip_prefix("f:")) {
        let mut read = Vec::new();
        for text in floats.split(',') {
            match java_parse_float(text) {
                Ok(Some(value)) => read.push(value),
                Ok(None) => {
                    let tag = array.map_or("Tag", |_| "Array tag");
                    return format(format!(
                        "{tag} of type f should have single-precision floating point value"
                    ));
                }
                // Under every stringency: GATK keeps this tag.
                Err(()) => {
                    let reason = format!("Tag {field} has more digits than gatk-rs reads");
                    return Err((ILLEGAL_ARGUMENT, reason));
                }
            }
        }
        let name = Tag::new(field.as_bytes()[..2].try_into().expect("two bytes"));
        let value = array.map_or(TagValue::Float(read[0]), |_| TagValue::FloatArray(read));
        return Ok((name, value));
    }
    let tag = text_parse::parse_tag(field).map_err(line_refusal)?;
    let range = match field.get(2..7) {
        Some(":B:c,") => -128..=127,
        Some(":B:C,") => 0..=255,
        Some(":B:s,") => -32_768..=32_767,
        Some(":B:S,") => 0..=65_535,
        Some(":B:i,") => i64::from(i32::MIN)..=i64::from(i32::MAX),
        Some(":B:I,") => 0..=i64::from(u32::MAX),
        _ => return Ok(tag),
    };
    let fits = |value: &&str| {
        value
            .parse::<i64>()
            .is_ok_and(|value| range.contains(&value))
    };
    match field[7..].split(',').find(|value| !fits(value)) {
        Some(value) => format(format!(
            "Value for element of array tag of type {} is out of allowed range: {value}",
            &field[5..6]
        )),
        None => Ok(tag),
    }
}

/// `Float.parseFloat`: blanks around it, `NaN`, `Infinity`, a suffix of `f` or `d`, hexadecimal. `None`
/// is no number to Java either.
/// shortcut: a hexadecimal one of more than 52 bits or an exponent past a double's is refused, `Err`,
/// until somebody writes one.
fn java_parse_float(text: &str) -> Result<Option<f32>, ()> {
    let text = text.trim_matches(|each| each <= ' ');
    let (sign, number) = match text.as_bytes() {
        [b'-', ..] => (-1.0, &text[1..]),
        [b'+', ..] => (1.0, &text[1..]),
        _ => (1.0, text),
    };
    match number {
        "NaN" => return Ok(Some(f32::NAN)),
        "Infinity" => return Ok(Some(sign * f32::INFINITY)),
        _ => {}
    }
    let number = number.strip_suffix(['f', 'F', 'd', 'D']).unwrap_or(number);
    let Some(hexadecimal) = number.strip_prefix("0x").or(number.strip_prefix("0X")) else {
        let decimal = |each: u8| each.is_ascii_digit() || b".eE+-".contains(&each);
        let starts = number.starts_with(|first: char| first.is_ascii_digit() || first == '.');
        let read = (starts && number.bytes().all(decimal)).then(|| number.parse::<f32>().ok());
        return Ok(read.flatten().map(|value| sign * value));
    };
    let Some((digits, exponent)) = hexadecimal.split_once(['p', 'P']) else {
        return Ok(None);
    };
    let (whole, part) = digits.split_once('.').unwrap_or((digits, ""));
    let digits = format!("{whole}{part}");
    let power = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    if digits.is_empty()
        || !digits.bytes().all(|each| each.is_ascii_hexdigit())
        || power.is_empty()
        || !power.bytes().all(|each| each.is_ascii_digit())
    {
        return Ok(None);
    }
    // Exact as a double, so that it is rounded once.
    let digits = digits.trim_start_matches('0');
    if digits.len() > 13 {
        return Err(());
    }
    let digits = u64::from_str_radix(digits, 16).unwrap_or(0);
    let exponent = exponent.parse::<i64>().map_err(|_| ())? - 4 * part.len() as i64;
    if !(-1022..=900).contains(&exponent) {
        return Err(());
    }
    let power = f64::from_bits(((exponent + 1023) as u64) << 52);
    Ok(Some(sign * (digits as f64 * power) as f32))
}

/// What `SAMLineParser` throws for a line the parser refuses: the class and, where that is its own,
/// the reason its message gives.
fn line_refusal(error: ParseError) -> (&'static str, String) {
    let reason = match error {
        ParseError::NotEnoughFields(_) => "Not enough fields".to_string(),
        ParseError::EmptyField(at) => format!("Empty field at position {at} (zero-based)"),
        ParseError::BadInteger { field, .. } => format!("Non-numeric value in {field} column"),
        ParseError::InvalidReadBase(_) => "Invalid character in read bases".to_string(),
        ParseError::Inconsistent(reason) | ParseError::BadTag(reason) => reason,
        ParseError::BadCigar(cigar) => return (ILLEGAL_ARGUMENT, cigar_refusal(&cigar)),
    };
    (SAM_FORMAT, reason)
}

/// Why `TextCigarCodec.decode` refuses `cigar`: its first element without a length, or without an
/// operator there is.
fn cigar_refusal(cigar: &str) -> String {
    let mut rest = cigar;
    while let Some(at) = rest.find(|byte: char| !byte.is_ascii_digit()) {
        let operator = rest[at..].chars().next().expect("what was found");
        if at == 0 {
            break;
        }
        if !"MIDNSHP=X".contains(operator) {
            return format!("Unrecognized CigarOperator: {}", u32::from(operator));
        }
        rest = &rest[at + 1..];
    }
    format!("Malformed CIGAR string: {cigar}")
}

impl Iterator for SamText {
    type Item = Result<htsjdk_bam::record::BamRecord, Thrown>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut parsed = None;
        while !self.line.is_empty() && parsed.is_none() {
            if !(self.disq && self.line.starts_with(b"@")) {
                parsed = Some(self.parsed());
            }
            self.line.clear();
            self.number += 1;
            if !matches!(parsed, Some(Err(_))) {
                if let Err(error) = self.reader.read_until(b'\n', &mut self.line) {
                    return Some(Err(not_inflated(error)));
                }
            }
        }
        parsed
    }
}

/// What reading SAM text throws where its compressed bytes end too soon or are damaged.
fn not_inflated(error: std::io::Error) -> Thrown {
    let cause = match error.kind() {
        std::io::ErrorKind::UnexpectedEof => {
            "java.io.EOFException: Unexpected end of ZLIB input stream".to_string()
        }
        std::io::ErrorKind::InvalidInput => {
            "java.util.zip.ZipException: Corrupt GZIP trailer".to_string()
        }
        _ => format!("java.io.IOException: {error}"),
    };
    Thrown::non_user("htsjdk.samtools.util.RuntimeIOException", cause)
}

/// The leading `@` lines of SAM text, each ended by a bare `\n`; `line` is left holding the first
/// line past them, empty at the end of the text.
fn leading_header_lines(reader: &mut impl BufRead, line: &mut Vec<u8>) -> std::io::Result<Vec<u8>> {
    let mut text = Vec::new();
    loop {
        line.clear();
        reader.read_until(b'\n', line)?;
        if !line.starts_with(b"@") {
            return Ok(text);
        }
        let end = line
            .iter()
            .rposition(|byte| !b"\r\n".contains(byte))
            .map_or(0, |last| last + 1);
        text.extend_from_slice(&line[..end]);
        text.push(b'\n');
    }
}

/// The header of the reads at `path`, without reading past it. A CRAM takes a `--reference` to open,
/// like `ReadsPathDataSource`.
pub(crate) fn reads_header(parser: &Parser, path: &Path) -> Result<SamHeader, Thrown> {
    if argument(parser, "reference").is_none() && magic(path).is_ok_and(|magic| magic == b"CRAM") {
        return Err(Thrown::user(
            "A reference file is required when using CRAM files.  A reference is specified \
             with the -R command line argument.",
        ));
    }
    file_header(path, stringency(parser))
}

/// `SamReaderFactory.getFileHeader`: a BAM's, a CRAM's, or the leading `@` lines of any other file,
/// so a VCF's or a BED's is empty.
pub(crate) fn file_header(
    path: &Path,
    stringency: ValidationStringency,
) -> Result<SamHeader, Thrown> {
    let unopened = |reason| {
        Thrown::non_user(
            "htsjdk.samtools.util.RuntimeIOException",
            format!(
                "java.io.FileNotFoundException: {} ({reason})",
                path.display()
            ),
        )
    };
    if path.is_dir() {
        return Err(unopened("Is a directory"));
    }
    if !path.exists() {
        return Err(unopened("No such file or directory"));
    }
    if !is_sam_text(path) {
        let source = open_reads_against(path, None, stringency)?;
        return Ok(source.header().clone());
    }
    let unreadable = |error: std::io::Error| Thrown::user(error.to_string());
    let (text, _) = text(path).map_err(unreadable)?;
    super::text_header(text, stringency).map_err(unreadable)?
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_float_is_read_as_java_reads_it() {
        for (text, value) in [
            ("1.5", 1.5),
            ("1.5f", 1.5),
            (" 1.5D ", 1.5),
            ("+.5e1", 5.0),
            ("-Infinity", f32::NEG_INFINITY),
            ("1e40", f32::INFINITY),
            ("0x1p3", 8.0),
            ("-0X.8P-2f", -0.125),
            ("0x1.000001p0", 1.0),
            ("0x1.0000018p0", 1.0 + f32::EPSILON),
            ("0x1p-149", f32::from_bits(1)),
        ] {
            assert_eq!(java_parse_float(text), Ok(Some(value)), "{text}");
        }
        assert!(java_parse_float("NaN").unwrap().unwrap().is_nan());
        for text in [
            "", "f", "1.5ff", "1.5 f", "inf", "nan", "NaNf", "+-1", "0x1", "0xp3", "1_0",
        ] {
            assert_eq!(java_parse_float(text), Ok(None), "{text}");
        }
        for text in ["0x1.00000000000001p0", "0x1p99999999999999999999"] {
            assert_eq!(java_parse_float(text), Err(()), "{text}");
        }
        let array = tag("XX:B:f,1.5f, 2,-3D").unwrap().1;
        assert_eq!(array, TagValue::FloatArray(vec![1.5, 2.0, -3.0]));
    }

    #[test]
    fn a_cut_crai_is_refused() {
        use std::io::Write;
        let (header, _) = decode_header("@SQ\tSN:chr1\tLN:100000\n").unwrap();
        let gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        let mut gzip = std::io::BufWriter::new(gzip);
        for slice in 0..100 {
            writeln!(
                gzip,
                "0\t{}\t500\t{}\t200\t900",
                1 + 500 * slice,
                1000 * slice
            )
            .unwrap();
        }
        let whole = gzip.into_inner().unwrap().finish().unwrap();
        let name = format!("gatk-rs-cut-{}.crai", std::process::id());
        let path = std::env::temp_dir().join(name);
        for kept in [
            whole.len(),
            whole.len() - 1,
            whole.len() - 9,
            whole.len() / 2,
        ] {
            std::fs::write(&path, &whole[..kept]).unwrap();
            let read = cram_index(&path, &header);
            assert_eq!(read.is_ok(), kept == whole.len(), "{kept}");
        }
        std::fs::remove_file(&path).unwrap();
    }

    /// SAM text read a line at a time, decoded or transcoded, is the records and the header
    /// `read_sam` reads whole, `\r\n` included, up to a line that is not SAM.
    #[test]
    fn sam_text_is_the_records_read_sam_reads() {
        let text = "@HD\tVN:1.6\tSO:coordinate\r\n@SQ\tSN:chr1\tLN:100000\n@RG\tID:0\tSM:s\n\
                    a\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:0\r\n\
                    b\t16\tchr1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:0\n\
                    c\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII";
        let path =
            std::env::temp_dir().join(format!("gatk-rs-reads-input-{}.sam", std::process::id()));
        std::fs::write(&path, text).unwrap();
        let strict = || sam_source(&path, ValidationStringency::Strict, false, false).unwrap();
        let source = strict().expect("SAM text");
        let (expected_header, expected) =
            htsjdk_bam::sam_file::read_sam(&text.replace('\r', "")).unwrap();
        assert_eq!(source.header(), &expected_header);
        assert_eq!(source.iter_all().unwrap(), expected);
        assert_eq!(source.iter_all().unwrap(), expected);
        assert_eq!(take_decode_refusal(), None);

        // A mapping quality without a contig, and a comment in Latin-1.
        let lax = format!(
            "{}\nd\t0\t*\t0\t60\t*\t*\t0\t0\tACGT\tIIII\tCO:Z:",
            text.replace('\r', "")
        );
        std::fs::write(&path, [lax.as_bytes(), b"\xe9"].concat()).unwrap();
        assert!(strict().expect("SAM text").iter_all().is_err());
        assert!(take_decode_refusal().is_some());
        let silent = ValidationStringency::Silent;
        let source = sam_source(&path, silent, false, false)
            .unwrap()
            .expect("SAM text");
        let expected = htsjdk_bam::sam_file::read_sam_with(&format!("{lax}\u{fffd}"), silent);
        assert_eq!(source.iter_all().unwrap(), expected.unwrap().1);

        std::fs::write(&path, format!("{text}\nd\t4\n")).unwrap();
        let source = strict().expect("SAM text");
        assert!(source.iter_all().is_err());
        let _ = std::fs::remove_file(&path);
        let refusal = take_decode_refusal().unwrap();
        assert_eq!(refusal.exception, "htsjdk.samtools.SAMFormatException");
        assert_eq!(
            refusal.message.unwrap(),
            format!(
                "Error parsing text SAM file. Not enough fields; File {}; Line 7\nLine: d\t4",
                path.display()
            )
        );
    }

    /// Two contigs and unplaced reads, over the four containers htsjdk's writer makes of them.
    fn cram(name: &str) -> (std::path::PathBuf, std::path::PathBuf, Vec<u8>) {
        let dir = std::env::temp_dir().join(format!("gatk-rs-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("r.fasta");
        let bases = |length: usize| -> String {
            (0..length)
                .map(|i| ['A', 'C', 'G', 'T'][i * i % 7 % 4])
                .collect()
        };
        let (one, two) = (bases(200_000), bases(1_000));
        std::fs::write(&fasta, format!(">chr1\n{one}\n>chr2\n{two}\n")).unwrap();
        std::fs::write(
            dir.join("r.fasta.fai"),
            "chr1\t200000\t6\t200000\t200001\nchr2\t1000\t200013\t1000\t1001\n",
        )
        .unwrap();
        let mut text = String::from(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200000\n@SQ\tSN:chr2\tLN:1000\n",
        );
        for i in 0..12_000 {
            // Every tenth is unmapped at its mate's place.
            let (flag, cigar) = if i % 10 == 9 { (4, "*") } else { (0, "8M") };
            text += &format!(
                "a{i}\t{flag}\tchr1\t{}\t60\t{cigar}\t*\t0\t0\tACGTACGT\tIIIIIIII\n",
                1 + i * 10
            );
        }
        text += "b\t0\tchr2\t10\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\n";
        text += "c\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII\n";
        let (header, records) = htsjdk_bam::sam_file::read_sam(&text).unwrap();
        let mut reference = htsjdk_cram::reader::FastaReference::open(&fasta);
        let (cram, bai) = htsjdk_cram::writer::write_cram_with(
            &header,
            &records,
            "id",
            &mut reference,
            htsjdk_cram::writer::WriterOptions::default(),
            true,
        )
        .unwrap();
        let path = dir.join("r.cram");
        std::fs::write(&path, &cram).unwrap();
        std::fs::write(path.with_extension("bai"), bai.unwrap()).unwrap();
        (path, fasta, cram)
    }

    fn opened(path: &Path, fasta: &Path) -> ReadsDataSource {
        let fasta = fasta.to_str().map(String::from);
        let index = path.with_extension("bai");
        cram_source(
            path,
            fasta,
            Some(&index),
            ValidationStringency::Silent,
            false,
        )
        .unwrap()
    }

    /// The first query of a source decodes the containers its intervals reach, and the next is
    /// answered by the BAM the whole file transcodes to: the same records, fewer bytes read.
    #[test]
    fn a_cram_query_decoded_is_the_query_of_its_bam() {
        let (path, fasta, cram) = cram("cram-query");
        let open = || opened(&path, &fasta);
        let of = |contig: &str, start, end| gatk_engine::interval::SimpleInterval {
            contig: contig.to_string(),
            start,
            end,
        };
        let all = open().iter_all().unwrap();
        assert_eq!(all.len(), 12_002);
        for (intervals, expected) in [
            (vec![of("chr1", 101, 200)], Some(10)),
            (vec![of("chr1", 95, 95), of("chr1", 99_000, 101_000)], None),
            (
                vec![of("chr1", 119_985, 200_000), of("chr2", 1, 1_000)],
                None,
            ),
            (vec![of("chr2", 900, 1_000)], Some(0)),
            (
                vec![of("chr1", 1, 200_000), of("chr2", 1, 1_000)],
                Some(12_001),
            ),
        ] {
            let source = open();
            let decoded = source.query(&intervals).unwrap();
            assert_eq!(decoded, source.query(&intervals).unwrap(), "{intervals:?}");
            assert!(
                expected.is_none_or(|count| count == decoded.len()),
                "{intervals:?}"
            );
            // The BAM is there now, and holds every record.
            assert_eq!(source.iter_all().unwrap(), all);
        }
        // An unmapped read at its mate's place, past the span of its container: GATK misses it too.
        let edge = [of("chr1", 119_990, 200_000)];
        assert_eq!(open().query(&edge).unwrap(), []);
        let mut bytes = Vec::new();
        let index = cram_index(&path.with_extension("bai"), open().header()).unwrap();
        let query = Query::new(
            &index,
            &[QueryInterval {
                reference_index: 1,
                start: 1,
                end: 1_000,
            }],
        );
        Containers::new(gatk_engine::reads::open_path(&path).unwrap(), Some(query))
            .unwrap()
            .read_to_end(&mut bytes)
            .unwrap();
        assert!(
            bytes.len() < cram.len() / 2,
            "{} of {}",
            bytes.len(),
            cram.len()
        );
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    /// A container that does not decode is refused by the traversal that reaches it, and by no
    /// other, in htsjdk's words whatever the tool makes of the error.
    #[test]
    fn a_damaged_container_is_refused_where_it_is_read() {
        let (path, fasta, cram) = cram("cram-damaged");
        let cut = cram.len() - 60;
        std::fs::write(&path, &cram[..cut]).unwrap();
        let open = || opened(&path, &fasta);
        let early = gatk_engine::interval::SimpleInterval {
            contig: "chr1".to_string(),
            start: 1,
            end: 50,
        };
        assert_eq!(open().query(std::slice::from_ref(&early)).unwrap().len(), 5);
        assert_eq!(take_decode_refusal(), None);
        assert!(open().iter_all().is_err());
        assert!(take_decode_refusal().is_some());
        assert_eq!(take_decode_refusal(), None);
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    /// Text that is not SAM is left to the BAM open, whose refusal it was.
    #[test]
    fn a_flag_has_four_notations() {
        for flag in ["1171", "0x493", "0X493", "02223", "pPrM12x_"] {
            let expected = if flag.starts_with('p') { 0x2d3 } else { 1171 };
            assert_eq!(flag_field(flag), Ok(expected), "{flag}");
        }
        for (flag, reason) in [
            ("", "Error in FLAG column: Could not determine flag field type; saw an empty flag field"),
            ("+4", "Error in FLAG column: Unknown flag character '+' in flag '+4'"),
            ("08", "Non-numeric value in FLAG column"),
        ] {
            assert_eq!(flag_field(flag), Err(reason.to_string()));
        }
    }

    #[test]
    fn text_that_is_not_sam_is_not_a_source() {
        let path =
            std::env::temp_dir().join(format!("gatk-rs-reads-input-{}.vcf", std::process::id()));
        std::fs::write(&path, "##fileformat=VCFv4.2\n#CHROM\tPOS\n").unwrap();
        let source = sam_source(&path, ValidationStringency::Silent, false, false).unwrap();
        let _ = std::fs::remove_file(&path);
        assert!(source.is_none());
    }
}
