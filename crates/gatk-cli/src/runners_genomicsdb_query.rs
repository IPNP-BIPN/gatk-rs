//! A `gendb://` workspace as the driving variants of `GenotypeGVCFs`, `GnarlyGenotyper` and
//! `SelectVariants`: `FeatureDataSource.getGenomicsDBFeatureReader` with the VCF codec, or with
//! `BCF2Codec` under `--genomicsdb-use-bcf-codec`, whose records are re-encoded as that codec
//! decodes them.
//!
//! Two forms of the same startup: [`genomicsdb_startup`] runs every query before the traversal
//! and hands back the whole text, and [`genomicsdb_startup_streamed`] runs them on a thread of
//! their own while the traversal reads, so the workspace's records are never all in memory. The
//! text the traversal reads is the same either way.
//!
//! The text the native query streams is [`gatk_tools::genomicsdb_query`]'s; what is here is the
//! startup around it, in `GATKTool.onStartup`'s order (the reference, then the reader, then the
//! dictionaries and `-L`), and the queries `FeatureDataSource` makes: one per traversal interval
//! over each array it overlaps, or every array in `ChrArrayFolderComparator` order without `-L`.
//!
//! # Reading this file without reading Rust
//!
//! - `Option<T>` is a value or nothing; `?` after one returns nothing from the function when
//!   there is no value, and after a `Result` it returns the error, Java's `throws`;
//! - `let Some(x) = y else { return ...; };` unwraps the value or takes the early exit;
//! - `|what: String| ...` is a closure, Java's lambda; one declared `let mut` may change what
//!   it captured (here, the reference reader it reads bases through);
//! - `x.max(0) as u32` clamps at zero and then converts; `as` never fails, so the clamp is what
//!   keeps a negative count from wrapping to a huge unsigned one;
//! - `std::sync::mpsc::sync_channel(n)` is a queue between two threads that holds at most `n`
//!   messages, Java's `ArrayBlockingQueue`: a sender blocks while it is full, and a receiver
//!   whose sender is gone gets an error instead of waiting forever;
//! - `std::thread::spawn(move || ...)` starts a thread that owns what the closure captured.
use super::*;
use gatk_tools::genomicsdb_query::{ExportOptions, Workspace};

/// `IOUtils.getGenomicsDBPath`: what follows `gendb://`, or `scheme://...` for `gendb.scheme://`,
/// and `None` for an input that is not a GenomicsDB URI.
///
/// ```java
/// Pattern.compile("^" + GENOMIC_DB_URI_SCHEME + "(\\.?)(.*)(://)(.*)");
/// ```
///
/// ```java
/// if (!matcher.group(1).isEmpty()) { // path has a period after gendb, so it is a URI
///     if (!matcher.group(2).isEmpty()) { //path has a scheme, so it is valid URI for GenomicsDB
///         genomicsdbPath = matcher.group(2) + matcher.group(3) + matcher.group(4);
///     }
/// } else if (matcher.group(2).isEmpty()) {
///     genomicsdbPath = matcher.group(4);
/// }
/// ```
///
/// So `gendb.://x` (a dot and no scheme) and `gendbx://x` (no dot and a scheme) are both not
/// GenomicsDB paths; the tests below pin each case.
pub(super) fn genomicsdb_path(input: &str) -> Option<String> {
    // ^gendb(\.?)(.*)(://)(.*), whose greedy second group ends at the LAST `://`.
    let rest = input.strip_prefix("gendb")?;
    let (dotted, rest) = match rest.strip_prefix('.') {
        Some(rest) => (true, rest),
        None => (false, rest),
    };
    let at = rest.rfind("://")?;
    let (scheme, path) = (&rest[..at], &rest[at + 3..]);
    match (dotted, scheme.is_empty()) {
        (true, false) => Some(format!("{scheme}://{path}")),
        (false, true) => Some(path.to_string()),
        _ => None,
    }
}

/// `getGenomicsDBOptions` as each of the three tools overrides it, and the check the
/// `GenomicsDBOptions` constructor makes on the result.
///
/// ```java
/// genomicsdbArgs.maxDiploidAltAllelesThatCanBeGenotyped - 1 < genotypeCalcArgs.maxAlternateAlleles
/// ```
///
/// `SelectVariants` calls `new GenomicsDBOptions(referenceArguments.getReferencePath(),
/// genomicsdbArgs)`, which passes a fresh `GenotypeCalculationArgumentCollection`, so its check
/// and its genotype count use the defaults, `DEFAULT_MAX_ALTERNATE_ALLELES = 6` and
/// `DEFAULT_MAX_GENOTYPE_COUNT = 1024`, whatever the command line says.
fn export_options(parser: &Parser, tool: &str) -> Result<ExportOptions, Thrown> {
    let max_alternate_alleles = number_or(parser, "max-alternate-alleles", 6);
    let max_genotype_count = number_or(parser, "max-genotype-count", 1024);
    let (produce_gt, max_diploid) = match tool {
        // `genomicsdbArgs.maxDiploidAltAllelesThatCanBeGenotyped = maxAlternateAlleles + 1`.
        "GnarlyGenotyper" => (true, max_alternate_alleles + 1),
        // `genomicsdbArgs.callGenotypes = true;` before the options are built.
        "GenotypeGVCFs" => (
            true,
            number_or(parser, "genomicsdb-max-alternate-alleles", 50),
        ),
        // `new GenomicsDBOptions(reference, genomicsdbArgs)`: the default genotype arguments.
        _ => (
            flag(parser, "call-genotypes"),
            number_or(parser, "genomicsdb-max-alternate-alleles", 50),
        ),
    };
    let (checked_alternates, max_genotype_count) = if tool == "SelectVariants" {
        (6, 1024)
    } else {
        (max_alternate_alleles, max_genotype_count)
    };
    // The non-ref allele is one of GenomicsDB's alternates, so it must hold one more than the
    // genotyper may keep.
    if max_diploid - 1 < checked_alternates {
        return Err(bad_input(
            "GenomicsDB max alternate alleles (genomicsdb-max-alternate-alleles) must be at least \
             one greater than genotype calculation max alternate alleles (max-alternate-alleles), \
             accounting for the non-ref allele"
                .to_string(),
        ));
    }
    Ok(ExportOptions {
        produce_gt,
        max_diploid_alt_alleles: max_diploid.max(0) as u32,
        max_genotype_count: max_genotype_count.max(0) as u32,
        // Every line kept until a streamed reader says otherwise (see [`PlainDecision`]).
        drop_plain_reference_blocks: None,
    })
}

/// Whether the streamed query drops plain reference block lines, and for how many samples: the
/// reader says so once, before it reads; a reader that never does keeps every line.
///
/// GenotypeGVCFs answers it once it knows whether a plain reference block can change any output
/// (`plain_reference_blocks_are_inert`): when it cannot, the query need not write those lines at
/// all. The answer changes what is read, never what is written.
pub(super) type PlainDecision = std::sync::mpsc::SyncSender<Option<usize>>;

/// A variant walker's startup over a GenomicsDB workspace: the header and dictionary the reader
/// reports, the usual validation, and the text of every query the traversal makes.
pub(super) fn genomicsdb_startup(
    parser: &Parser,
    tool: &str,
    input: String,
) -> Result<VariantWalkerStart, Thrown> {
    let Opened {
        workspace,
        mut start,
        traversal,
        options,
        mut source,
        bcf,
    } = genomicsdb_open(parser, tool, input)?;
    // The reference bases the export fills each record's REF from.
    let mut bases = ReferenceBases(&mut source);
    let mut records = String::new();
    // Every query into one string. The flush does nothing, so the text stays in `records`.
    query_all(
        &workspace,
        traversal.as_deref(),
        &options,
        &mut bases,
        &mut records,
        &mut |_| Ok(()),
    )
    .map_err(limitation)?;
    // The records after the header text the walker's startup already holds; through the BCF
    // codec they are first re-encoded as it decodes them.
    match bcf {
        Some(header) => start
            .text
            .push_str(&gatk_tools::genomicsdb_query::as_bcf2_decoded(
                &header, &records,
            )),
        None => start.text.push_str(&records),
    }
    Ok(start)
}

/// [`genomicsdb_startup`] with the records read as the traversal reaches them: the query runs on
/// its own thread, and its text comes through a reader of its lines, the header's line count
/// beside it. A refusal of the query is a read error of that reader, at the point it was met.
pub(super) fn genomicsdb_startup_streamed(
    parser: &Parser,
    tool: &str,
    input: String,
) -> Result<
    (
        VariantWalkerStart,
        (crate::vcf_stream::LineReader, usize),
        PlainDecision,
    ),
    Thrown,
> {
    let Opened {
        workspace,
        start,
        traversal,
        mut options,
        source,
        bcf,
    } = genomicsdb_open(parser, tool, input)?;
    // The reference reader stays on this thread: the query thread opens its own from the same
    // path, so the two never share one. The open above has already checked that it opens.
    drop(source);
    let reference = argument(parser, "reference").expect("a reference, checked at the open");
    // So far `start.text` is the header alone; the reader needs its length to know where the
    // records begin.
    let header_lines = start.text.lines().count();
    // Text to the reader, at most four flushes ahead of it: the query waits rather than fill
    // memory faster than the traversal reads.
    let (sender, receiver) = std::sync::mpsc::sync_channel::<Message>(4);
    // The one answer the caller gives before the first record is read.
    let (decide, decision) = std::sync::mpsc::sync_channel::<Option<usize>>(1);
    std::thread::spawn(move || {
        // A caller that drops `decide` without answering keeps every line: `recv` errs, and
        // `.ok().flatten()` makes that `None`.
        options.drop_plain_reference_blocks = decision.recv().ok().flatten();
        // The queries, as a closure so that every failure lands in one `Result` below.
        let run = || -> Result<(), String> {
            let mut source =
                gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(&reference))
                    .map_err(|error| format!("{error:?}"))?;
            let mut bases = ReferenceBases(&mut source);
            let mut records = String::new();
            query_all(
                &workspace,
                traversal.as_deref(),
                &options,
                &mut bases,
                &mut records,
                // The flush: take what the export has written so far, leave it an empty buffer
                // of the same size to go on with, and send the taken text to the reader.
                &mut |text| {
                    let capacity = text.capacity();
                    let taken = std::mem::replace(text, String::with_capacity(capacity));
                    // Each flush holds whole records, so each is re-encoded on its own.
                    let taken = match &bcf {
                        Some(header) => {
                            gatk_tools::genomicsdb_query::as_bcf2_decoded(header, &taken)
                        }
                        None => taken,
                    };
                    // A send fails only when the reader is gone, which ends the query.
                    sender
                        .send(Message::Text(taken))
                        .map_err(|_| "the reader of the query stopped.".to_string())
                },
            )
        };
        // The last message says how the query ended. `let _ =` ignores a reader already gone,
        // which has nothing left to tell.
        let _ = sender.send(match run() {
            Ok(()) => Message::Done,
            Err(reason) => Message::Refused(reason),
        });
    });
    // The reader starts with nothing to read; its first `fill_buf` waits for the first flush.
    let reader = QueryReader {
        receiver,
        text: Vec::new(),
        at: 0,
        done: false,
    };
    // `true`: the text is UTF-8 or refused, as for a block-compressed file, since the export
    // writes only UTF-8.
    Ok((
        start,
        (
            crate::vcf_stream::LineReader::new(Box::new(reader), true),
            header_lines,
        ),
        decide,
    ))
}

/// What the query thread hands the reader.
enum Message {
    /// Whole records, in query order, to be read before the next message.
    Text(String),
    /// The query failed; the reason becomes the reader's read error at this point in the text.
    Refused(String),
    /// Every query finished; the text ends here.
    Done,
}

/// The query's text as it is made. A thread that ends without saying it is done is an error, not
/// the end of the records.
struct QueryReader {
    /// The query thread's messages, in the order it sent them.
    receiver: std::sync::mpsc::Receiver<Message>,
    /// The text being read, the last `Message::Text`.
    text: Vec<u8>,
    /// How much of `text` has been read.
    at: usize,
    /// `Message::Done` has arrived: once `text` is read, the reader is at its end.
    done: bool,
}

impl std::io::Read for QueryReader {
    // `read` in terms of the buffered pair below: copy what is available, at most `buf`'s
    // length, and mark it read. A count of 0 is the end of the text, as `Read` requires.
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let available = std::io::BufRead::fill_buf(self)?;
        let count = available.len().min(buf.len());
        buf[..count].copy_from_slice(&available[..count]);
        std::io::BufRead::consume(self, count);
        Ok(count)
    }
}

impl std::io::BufRead for QueryReader {
    // The unread rest of the current text, waiting for the next message when it is used up.
    // A `while`, because a `Text` may be empty and must not read as the end.
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.at == self.text.len() && !self.done {
            match self.receiver.recv() {
                Ok(Message::Text(text)) => {
                    self.text = text.into_bytes();
                    self.at = 0;
                }
                Ok(Message::Done) => self.done = true,
                Ok(Message::Refused(reason)) => return Err(std::io::Error::other(reason)),
                // The sender is gone without `Done` or `Refused`: the thread panicked.
                Err(_) => {
                    return Err(std::io::Error::other(
                        "the GenomicsDB query ended without finishing.",
                    ))
                }
            }
        }
        Ok(&self.text[self.at..])
    }

    fn consume(&mut self, amount: usize) {
        self.at += amount;
    }
}

/// The port's own refusal, for a workspace this reader does not handle; never GATK's text.
fn limitation(what: String) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!("{what} This message is the port's own and not GATK's."),
    )
}

/// The workspace opened and its header through the walker's validation, the traversal and the
/// export options resolved, and the reference open: everything before the query.
struct Opened {
    workspace: Workspace,
    start: VariantWalkerStart,
    traversal: Option<Vec<gatk_engine::interval::SimpleInterval>>,
    options: ExportOptions,
    source: gatk_engine::reference::ReferenceFileSource,
    /// The workspace's header text under `--genomicsdb-use-bcf-codec`, which the records are
    /// re-encoded against as `BCF2Codec` decodes them.
    bcf: Option<String>,
}

/// The query: every array over its whole span, or each interval's arrays clipped to it.
fn query_all(
    workspace: &Workspace,
    traversal: Option<&[gatk_engine::interval::SimpleInterval]>,
    options: &ExportOptions,
    bases: &mut dyn gatk_tools::gvcf_blocks::ReferenceBase,
    records: &mut String,
    flush: &mut dyn FnMut(&mut String) -> Result<(), String>,
) -> Result<(), String> {
    match traversal {
        // `GenomicsDBFeatureReader.iterator`: every array over its whole span.
        None => {
            for array in workspace.arrays() {
                workspace.stream_with(
                    array,
                    array.start,
                    array.end,
                    options,
                    bases,
                    records,
                    flush,
                )?;
            }
        }
        // `GenomicsDBFeatureReader.query`: each array of the contig the interval overlaps,
        // clipped to it.
        Some(list) => {
            for interval in list {
                // `as i64` widens the interval's coordinates to the arrays' type; it cannot lose
                // a value.
                let (begin, end) = (interval.start as i64, interval.end as i64);
                for array in workspace.arrays().iter().filter(|array| {
                    array.contig == interval.contig && begin <= array.end && end >= array.start
                }) {
                    workspace.stream_with(
                        array,
                        begin.max(array.start),
                        end.min(array.end),
                        options,
                        bases,
                        records,
                        flush,
                    )?;
                }
            }
        }
    }
    Ok(())
}

/// Everything both startups do before the first query, in `onStartup`'s order: the URI, the
/// reference's dictionary, the export options, the reference argument, the workspace and its
/// header, the walker's validation, the traversal intervals, and last the reference reader.
fn genomicsdb_open(parser: &Parser, tool: &str, input: String) -> Result<Opened, Thrown> {
    // The caller only routes a `gendb` input here, so the URI parses; `expect` panics otherwise.
    let path = genomicsdb_path(&input).expect("a GenomicsDB URI");
    if path.contains("://") {
        return Err(limitation(format!(
            "GenomicsDB workspace {input} is not on a local file system, which this port's \
             GenomicsDB reader does not read."
        )));
    }
    // `initializeReference` runs before `initializeFeatures` opens the reader.
    let _ = reference_dictionary(parser)?;
    // `getGenomicsDBOptions()` is an argument of `addToFeatureSources`, so its `BadInput` comes
    // before the reader is opened and before the reference check inside it.
    let options = export_options(parser, tool)?;
    // `throw new UserException.MissingReference("You must provide a reference if you want to load
    // from GenomicsDB");` (`FeatureDataSource.getFeatureReader`).
    let Some(reference) = argument(parser, "reference") else {
        return Err(Thrown {
            failure: Failure::User,
            exception: "org.broadinstitute.hellbender.exceptions.UserException$MissingReference",
            message: Some(
                "You must provide a reference if you want to load from GenomicsDB".into(),
            ),
        });
    };
    let directory = java_absolute_path(&path);
    if !std::path::Path::new(&directory).exists() {
        // The `FeatureInput` is named, its path made an absolute `gendb://` URI:
        // `throw new UserException("GenomicsDB workspace " + path + " does not exist");`
        return Err(Thrown::user(format!(
            "GenomicsDB workspace drivingVariantFile:gendb://{directory} does not exist"
        )));
    }
    let workspace = Workspace::open(std::path::Path::new(&directory)).map_err(limitation)?;
    let header = workspace.header().map_err(limitation)?;
    // `then` makes `Some(header)` only when the flag is set: the header text to re-encode by.
    let bcf = flag(parser, "genomicsdb-use-bcf-codec").then(|| header.clone());
    let dictionary = vcf_dictionary(&header);
    let start = variant_walker_validation(
        parser,
        input,
        header,
        gatk_tools::feature_codec::Codec::Vcf,
        dictionary,
    )?;

    // `transformTraversalIntervals`: `--merge-input-intervals` spans each contig's intervals,
    // `IntervalUtils.getSpanningIntervals`. Only `GenotypeGVCFs` and `GnarlyGenotyper` declare the
    // flag. The spans are kept in first-seen contig order, which for traversal intervals already
    // sorted by the dictionary is the order the reference sorts them back into.
    let traversal: Option<Vec<gatk_engine::interval::SimpleInterval>> =
        start.intervals.as_ref().map(|list| {
            if !flag(parser, "merge-input-intervals") {
                return list.clone();
            }
            let mut spanning: Vec<gatk_engine::interval::SimpleInterval> = Vec::new();
            for interval in list {
                match spanning
                    .iter_mut()
                    .find(|span| span.contig == interval.contig)
                {
                    Some(span) => {
                        span.start = span.start.min(interval.start);
                        span.end = span.end.max(interval.end);
                    }
                    None => spanning.push(interval.clone()),
                }
            }
            spanning
        });
    let source =
        gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(&reference))
            .map_err(|error| Thrown::user(format!("{error:?}")))?;
    Ok(Opened {
        workspace,
        start,
        traversal,
        options,
        source,
        bcf,
    })
}

#[cfg(test)]
mod tests {
    use super::genomicsdb_path;

    #[test]
    fn genomicsdb_uris_resolve_as_ioutils_does() {
        // Plain `gendb://`: the rest is the path, relative or absolute.
        assert_eq!(genomicsdb_path("gendb://ws").as_deref(), Some("ws"));
        assert_eq!(
            genomicsdb_path("gendb:///abs/ws").as_deref(),
            Some("/abs/ws")
        );
        // `gendb.` names a scheme, which is kept on the path.
        assert_eq!(
            genomicsdb_path("gendb.gs://b/ws").as_deref(),
            Some("gs://b/ws")
        );
        // A period with no scheme, a longer word than `gendb`, and no URI at all: not GenomicsDB.
        assert_eq!(genomicsdb_path("gendb.://ws"), None);
        assert_eq!(genomicsdb_path("gendbx://ws"), None);
        assert_eq!(genomicsdb_path("ws.g.vcf"), None);
    }
}
