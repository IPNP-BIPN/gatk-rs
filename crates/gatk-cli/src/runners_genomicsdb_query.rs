//! A `gendb://` workspace as the driving variants of a variant walker, or as a track of
//! `SelectVariants`: `FeatureDataSource.getGenomicsDBFeatureReader`.
//!
//! The text the native query streams is [`gatk_tools::genomicsdb_query`]'s; what is here is the
//! startup around it, in `GATKTool.onStartup`'s order (the reference, then the reader, then the
//! dictionaries and `-L`), and the queries `FeatureDataSource` makes: one per traversal interval
//! over each array it overlaps, or every array in `ChrArrayFolderComparator` order without `-L`.
use super::*;
use gatk_tools::genomicsdb_query::{ExportOptions, Workspace};

/// `IOUtils.getGenomicsDBPath`: what follows `gendb://`, or `scheme://...` for `gendb.scheme://`,
/// and `None` for an input that is not a GenomicsDB URI.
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

/// GATK reads a workspace wherever it reads variants. The port does so for the driving variants of
/// a `VariantWalker` and for the feature inputs that come through [`genomicsdb_feature_text`].
pub(super) fn unread_workspace(input: &str) -> Option<Thrown> {
    genomicsdb_path(input).map(|_| {
        limitation(format!(
            "GenomicsDB workspace {input} is given to an argument for which this port does not \
             read a workspace; SelectVariants writes its records to a VCF."
        ))
    })
}

/// The tools that override `getGenomicsDBOptions` make the options, and so check them, whatever
/// file they read.
pub(super) fn check_options(parser: &Parser, tool: &str) -> Result<(), Thrown> {
    match tool {
        "GenotypeGVCFs" | "SelectVariants" | "CreateSomaticPanelOfNormals" => {
            export_options(parser, tool).map(drop)
        }
        _ => Ok(()),
    }
}

/// `getGenomicsDBOptions` as the tool overrides it.
fn export_options(parser: &Parser, tool: &str) -> Result<ExportOptions, Thrown> {
    let max_alternate_alleles = number_or(parser, "max-alternate-alleles", 6);
    let max_genotype_count = number_or(parser, "max-genotype-count", 1024);
    let (produce_gt, max_diploid) = match tool {
        // `genomicsdbArgs.maxDiploidAltAllelesThatCanBeGenotyped = maxAlternateAlleles + 1`.
        "GnarlyGenotyper" => (true, max_alternate_alleles + 1),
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
        drop_plain_reference_blocks: None,
    })
}

/// Whether the streamed query drops plain reference block lines, and for how many samples: the
/// reader says so once, before it reads; a reader that never does keeps every line.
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
        reference,
        bcf,
    } = genomicsdb_open(parser, tool, input)?;
    query_all(
        gatk_tools::in_order::threads(),
        &workspace,
        traversal.as_deref(),
        &options,
        &reference,
        &mut |text| {
            let records = decoded(bcf.as_deref(), std::mem::take(text));
            start.text.push_str(&records);
            Ok(())
        },
    )
    .map_err(limitation)?;
    Ok(start)
}

/// The threads of a streamed query, out of those of the run: it is somewhat more work than calling
/// what it reads.
pub(super) fn query_threads() -> usize {
    (gatk_tools::in_order::threads() * 3 / 5).max(1)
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
        reference,
        bcf,
    } = genomicsdb_open(parser, tool, input)?;
    let header_lines = start.text.lines().count();
    let (sender, receiver) = std::sync::mpsc::sync_channel::<Message>(4);
    let (decide, decision) = std::sync::mpsc::sync_channel::<Option<usize>>(1);
    std::thread::spawn(move || {
        options.drop_plain_reference_blocks = decision.recv().ok().flatten();
        let made = query_all(
            query_threads(),
            &workspace,
            traversal.as_deref(),
            &options,
            &reference,
            &mut |text| {
                sender
                    .send(Message::Text(decoded(bcf.as_deref(), std::mem::take(text))))
                    .map_err(|_| "the reader of the query stopped.".to_string())
            },
        );
        let _ = sender.send(match made {
            Ok(()) => Message::Done,
            Err(reason) => Message::Refused(reason),
        });
    });
    let reader = QueryReader {
        receiver,
        text: Vec::new(),
        at: 0,
        done: false,
    };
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
    Text(String),
    Refused(String),
    Done,
}

/// The query's text as it is made. A thread that ends without saying it is done is an error, not
/// the end of the records.
struct QueryReader {
    receiver: std::sync::mpsc::Receiver<Message>,
    text: Vec<u8>,
    at: usize,
    done: bool,
}

impl std::io::Read for QueryReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let available = std::io::BufRead::fill_buf(self)?;
        let count = available.len().min(buf.len());
        buf[..count].copy_from_slice(&available[..count]);
        std::io::BufRead::consume(self, count);
        Ok(count)
    }
}

impl std::io::BufRead for QueryReader {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.at == self.text.len() && !self.done {
            match self.receiver.recv() {
                Ok(Message::Text(text)) => {
                    self.text = text.into_bytes();
                    self.at = 0;
                }
                Ok(Message::Done) => self.done = true,
                Ok(Message::Refused(reason)) => return Err(std::io::Error::other(reason)),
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

fn limitation(what: String) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!("{what} This message is the port's own and not GATK's."),
    )
}

/// The workspace opened and its header through the walker's validation, the traversal and the
/// export options resolved, and the reference's path, which opens: everything before the query.
struct Opened {
    workspace: Workspace,
    start: VariantWalkerStart,
    traversal: Option<Vec<gatk_engine::interval::SimpleInterval>>,
    options: ExportOptions,
    reference: String,
    /// The workspace's header, when `--genomicsdb-use-bcf-codec` has `BCF2Codec` read the records.
    bcf: Option<String>,
}

/// The query's records as the codec asked for decodes them.
fn decoded(bcf: Option<&str>, records: String) -> String {
    match bcf {
        Some(header) => gatk_tools::genomicsdb_query::as_bcf2_decoded(header, &records),
        None => records,
    }
}

/// The reference's bases, for one thread of a query.
struct Bases(gatk_engine::reference::ReferenceFileSource);

impl gatk_tools::gvcf_blocks::ReferenceBase for Bases {
    /// GenomicsDB asks htslib, not the engine: `N` for a contig that the reference lacks, and the
    /// contig's last base past its end.
    fn base(&mut self, contig: &str, position: i64) -> u8 {
        match self.0.sequence_length(contig) {
            Some(length) if length > 0 => self.0.base(contig, position.min(length as i64) as i32),
            _ => b'N',
        }
    }
}

/// The query: every array over its whole span, or each interval's arrays clipped to it.
fn query_all(
    threads: usize,
    workspace: &Workspace,
    traversal: Option<&[gatk_engine::interval::SimpleInterval]>,
    options: &ExportOptions,
    reference: &str,
    flush: &mut dyn FnMut(&mut String) -> Result<(), String>,
) -> Result<(), String> {
    let bases = || {
        gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(reference))
            .map(Bases)
            .map_err(|thrown| thrown.message.unwrap_or_default())
    };
    match traversal {
        // `GenomicsDBFeatureReader.iterator`: every array over its whole span.
        None => {
            for array in workspace.arrays() {
                let (begin, end) = (array.start, array.end);
                workspace.stream_on(threads, array, begin, end, options, bases, flush)?;
            }
        }
        // `GenomicsDBFeatureReader.query`: each array of the contig the interval overlaps,
        // clipped to it.
        Some(list) => {
            for interval in list {
                let (begin, end) = (interval.start as i64, interval.end as i64);
                for array in workspace.arrays().iter().filter(|array| {
                    array.contig == interval.contig && begin <= array.end && end >= array.start
                }) {
                    let (begin, end) = (begin.max(array.start), end.min(array.end));
                    workspace.stream_on(threads, array, begin, end, options, bases, flush)?;
                }
            }
        }
    }
    Ok(())
}

/// A workspace opened with its header, and the path of the reference: the reference, then the
/// workspace, each refused in turn. `display` is the feature input's name as a message carries it.
fn workspace_open(
    parser: &Parser,
    tool: &str,
    input: &str,
    display: &str,
) -> Result<(Workspace, String, ExportOptions, String), Thrown> {
    let path = genomicsdb_path(input).expect("a GenomicsDB URI");
    if path.contains("://") {
        return Err(limitation(format!(
            "GenomicsDB workspace {input} is not on a local file system, which this port's \
             GenomicsDB reader does not read."
        )));
    }
    // `initializeReference` runs before `initializeFeatures` opens the reader.
    let _ = reference_dictionary(parser)?;
    let options = export_options(parser, tool)?;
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
        return Err(Thrown::user(format!(
            "GenomicsDB workspace {display}gendb://{directory} does not exist"
        )));
    }
    let workspace = Workspace::open(std::path::Path::new(&directory)).map_err(limitation)?;
    let header = workspace.header().map_err(limitation)?;
    open_reference(&reference)?;
    Ok((workspace, header, options, reference))
}

/// The header of the workspace `input` names, when it opens.
pub(super) fn genomicsdb_header(input: &str) -> Option<String> {
    let directory = java_absolute_path(&genomicsdb_path(input)?);
    Workspace::open(std::path::Path::new(&directory))
        .ok()?
        .header()
        .ok()
}

/// A workspace given to an auxiliary `FeatureInput` (`--concordance gendb://...`): its header and
/// every record, which is what the overlap queries of the traversal pick from.
pub(super) fn genomicsdb_feature_text(
    parser: &Parser,
    tool: &str,
    input: &str,
) -> Result<String, Thrown> {
    let (workspace, mut text, options, reference) = workspace_open(parser, tool, input, "")?;
    query_all(
        gatk_tools::in_order::threads(),
        &workspace,
        None,
        &options,
        &reference,
        &mut |records| {
            text.push_str(records);
            records.clear();
            Ok(())
        },
    )
    .map_err(limitation)?;
    Ok(text)
}

fn genomicsdb_open(parser: &Parser, tool: &str, input: String) -> Result<Opened, Thrown> {
    // The `FeatureInput` is named, its path made an absolute `gendb://` URI.
    let (workspace, header, options, reference) =
        workspace_open(parser, tool, &input, "drivingVariantFile:")?;
    let bcf = flag(parser, "genomicsdb-use-bcf-codec").then(|| header.clone());
    let dictionary = vcf_dictionary(&header);
    let start = variant_walker_validation(parser, input, header, dictionary)?;

    // `transformTraversalIntervals`: `--merge-input-intervals` spans each contig's intervals.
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
    Ok(Opened {
        workspace,
        start,
        traversal,
        options,
        reference,
        bcf,
    })
}

#[cfg(test)]
mod tests {
    use super::genomicsdb_path;

    /// A contig without a base has no last one to answer with past its end.
    #[test]
    fn a_contig_without_bases_or_unknown_is_n() {
        use gatk_tools::gvcf_blocks::ReferenceBase;
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("r.fasta");
        std::fs::write(&fasta, ">a\nACGT\n>empty\n").unwrap();
        std::fs::write(
            dir.path().join("r.fasta.fai"),
            "a\t4\t3\t4\t5\nempty\t0\t15\t0\t0\n",
        )
        .unwrap();
        std::fs::write(
            dir.path().join("r.dict"),
            "@HD\tVN:1.6\n@SQ\tSN:a\tLN:4\n@SQ\tSN:empty\tLN:0\n",
        )
        .unwrap();
        let mut bases =
            super::Bases(gatk_engine::reference::ReferenceFileSource::open(&fasta).unwrap());
        assert_eq!([2, 9].map(|at| bases.base("a", at)), [b'C', b'T']);
        assert_eq!(
            ["empty", "lacking"].map(|contig| bases.base(contig, 1)),
            [b'N'; 2]
        );
    }

    #[test]
    fn genomicsdb_uris_resolve_as_ioutils_does() {
        assert_eq!(genomicsdb_path("gendb://ws").as_deref(), Some("ws"));
        assert_eq!(
            genomicsdb_path("gendb:///abs/ws").as_deref(),
            Some("/abs/ws")
        );
        assert_eq!(
            genomicsdb_path("gendb.gs://b/ws").as_deref(),
            Some("gs://b/ws")
        );
        assert_eq!(genomicsdb_path("gendb.://ws"), None);
        assert_eq!(genomicsdb_path("gendbx://ws"), None);
        assert_eq!(genomicsdb_path("ws.g.vcf"), None);
    }
}
