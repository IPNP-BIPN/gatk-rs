//! The Spark tools (X.1), run as the `--spark-master local[1]` reference runs them.
//!
//! A `GATKSparkTool` is not a walker. `SparkCommandLineProgram.doWork` builds the Spark context
//! first, then `runPipeline` initialises the reference, the reads, the features and the intervals in
//! that order, validates the dictionaries, and hands the tool an RDD of reads. The port has no
//! context and no partitions: what it reproduces is what a single-partition run observes, which is
//! the claim X.1 makes first, and every refusal on the way in the order the reference reaches it.
//!
//! Four things separate this startup from [`read_walker_startup`]:
//!
//! * the Spark arguments are read before anything is opened: a `--conf` that is not
//!   `name=value` and a master URL Spark cannot parse are refused while the context is built;
//! * the reads header comes from Disq, which picks the format by EXTENSION and wraps whatever it
//!   throws in `Failed to read bam header from <path>`;
//! * the best available dictionary is the reference's, then the reads'; there is no master
//!   dictionary, because a Spark tool declares no `--sequence-dictionary`;
//! * one input only, for the tools that do not merge, and `--read-index` names nothing: Disq finds
//!   the index beside the BAM itself.
use super::*;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::lean_record::{self, AsRead, Fields, Lean};
use gatk_engine::reads::{ask_for_contigs, ReadsError, Records};
use gatk_engine::two_bit::{TwoBitError, TwoBitReference};
use gatk_tools::external_sort::{file_order, Placed, SortedRead};
use gatk_tools::filter_resolution::ResolvedFilter;
use gatk_tools::sam_output::not_written;
use gatk_tools::{sv_breakpoints, sv_evidence};
use htsjdk_bam::writer::WriteError;
use std::borrow::Borrow;
use std::cell::RefCell;
use std::rc::Rc;

/// `ReferenceTwoBitSparkSource`, opened.
fn two_bit(path: &str) -> Result<TwoBitReference, Thrown> {
    TwoBitReference::open(std::path::Path::new(path)).map_err(|error| match error {
        TwoBitError::User(message) => Thrown::user(message),
        TwoBitError::Short => Thrown {
            failure: Failure::Other,
            exception: "java.nio.BufferUnderflowException",
            message: None,
        },
    })
}

/// [`reference_dictionary`] for a Spark tool, whose `ReferenceFileSparkSource` names a FASTA by the
/// path as given rather than by its `file://` URI, and never asks for its index. A `.2bit` file has
/// its contigs in itself, whatever stands beside it.
fn spark_reference_dictionary(parser: &Parser) -> Result<Option<SamHeader>, Thrown> {
    let Some(path) = argument(parser, "reference") else {
        return Ok(None);
    };
    let refused = |exception, message| Thrown {
        failure: Failure::User,
        exception,
        message: Some(message),
    };
    if path.ends_with(".2bit") {
        let mut header = SamHeader::default();
        header.sequences = (two_bit(&path)?.sequences())
            .map(|(name, length)| htsjdk_bam::header::SequenceRecord::new(name, length as i32))
            .collect();
        return Ok(Some(header));
    }
    let Ok(dictionary) = dictionary_path(&path) else {
        return Err(Thrown::user(format!(
            "Couldn't read the given reference, reference must be a .fasta or .2bit file.\n \
             Reference provided was: {path}"
        )));
    };
    if !std::path::Path::new(&path).exists() {
        return Err(refused(
            "org.broadinstitute.hellbender.exceptions.UserException$MissingReference",
            format!("The specified fasta file ({path}) does not exist."),
        ));
    }
    // `AbstractFastaSequenceFile.findSequenceDictionary`, which takes either name.
    let beside = [dictionary, format!("{path}.dict")];
    let found = (beside.iter()).find(|name| std::path::Path::new(name).exists());
    let header = (found.map(|dictionary| dictionary_at(&path, dictionary))).transpose()?;
    // One that names no contig is no dictionary.
    let Some(header) = header.filter(|header| !header.sequences.is_empty()) else {
        return Err(refused(
            "org.broadinstitute.hellbender.exceptions.UserException$MissingReferenceDictFile",
            format!(
                "Fasta dict file for reference {path} does not exist. Please see \
                 https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format \
                 for help creating it."
            ),
        ));
    };
    Ok(Some(header))
}

/// `LibraryIdGenerator.UNKNOWN_LIBRARY`.
const UNKNOWN_LIBRARY: &str = "Unknown Library";

/// What `runPipeline` hands `runTool`: the reads, their header, the traversal intervals and the
/// resolved filter chain.
pub(super) struct SparkStart {
    pub(super) source: ReadsDataSource,
    pub(super) header: SamHeader,
    pub(super) intervals: Vec<gatk_engine::interval::SimpleInterval>,
    pub(super) filters: Vec<gatk_tools::filter_resolution::ResolvedFilter>,
}

/// The threads BWA gets: the one parallel path a Spark tool has here. `RAYON_NUM_THREADS` is the
/// knob that governs the rest of bwa-mem4's pool, so one variable moves all of it, which is what
/// `tools/coverage/thread_independence.py` turns to show the output does not move with it.
fn bwa_threads() -> usize {
    std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|text| text.parse().ok())
        .filter(|threads| *threads > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |count| count.get()))
}

/// `SparkContext.parseMasterUrl`'s accepted shapes, for the masters that run in this process.
///
/// `local`, `local[N]`, `local[*]`, `local[N,F]` and `local[*,F]` all run the tool here, and the
/// port answers each the same way because a count does not depend on the thread count. A cluster
/// master would submit the job elsewhere, which the port does not do, and anything else is the
/// `SparkException` the context refuses with.
fn spark_master(parser: &Parser) -> Result<(), Thrown> {
    // `SparkContextFactory.DEFAULT_SPARK_MASTER`.
    let master = scalar(parser, "spark-master").unwrap_or_else(|| "local[*]".to_string());
    let threads = |text: &str| text == "*" || text.parse::<u32>().is_ok_and(|n| n > 0);
    let local = master == "local"
        || master
            .strip_prefix("local[")
            .and_then(|rest| rest.strip_suffix(']'))
            .is_some_and(|inside| match inside.split_once(',') {
                Some((n, failures)) => threads(n) && failures.parse::<u32>().is_ok(),
                None => threads(inside),
            });
    if local {
        return Ok(());
    }
    let cluster = ["spark://", "mesos://", "k8s://", "local-cluster["]
        .iter()
        .any(|prefix| master.starts_with(prefix))
        || master == "yarn";
    if cluster {
        return Err(Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "--spark-master {master} submits the job to a cluster, which this port does not \
                 do: it runs a Spark tool as a local master does. This message is the port's own \
                 and not GATK's."
            ),
        ));
    }
    Err(Thrown::non_user(
        "org.apache.spark.SparkException",
        format!("Could not parse Master URL: '{master}'"),
    ))
}

/// `SparkCommandLineArgumentCollection.getSparkProperties`, for its refusal.
///
/// The split is Java's `String.split("=")`, which drops TRAILING empty strings: `a=` is one piece
/// and refused, `a=b=c` is three and refused, `=b` is two with an empty name and refused.
fn spark_properties(parser: &Parser) -> Result<(), Thrown> {
    for property in arguments(parser, "conf") {
        let mut pieces: Vec<&str> = property.split('=').collect();
        while pieces.len() > 1 && pieces.last() == Some(&"") {
            pieces.pop();
        }
        if pieces.len() != 2 || pieces[0].is_empty() || pieces[1].is_empty() {
            return Err(Thrown::command_line(format!(
                "Argument conf has a bad value: {property}. Expected a value of the form \
                 spark.property.name=value"
            )));
        }
    }
    Ok(())
}

/// `SparkContext.setLogLevel`, which upper-cases the level and requires it to be one of Log4j's.
///
/// The message lists `VALID_LOG_LEVELS` in the order the Scala `Set` iterates it, which is neither
/// alphabetical nor Log4j's; measured on the reference.
fn spark_verbosity(parser: &Parser) -> Result<(), Thrown> {
    const VALID: [&str; 8] = [
        "ALL", "DEBUG", "ERROR", "WARN", "INFO", "OFF", "FATAL", "TRACE",
    ];
    let Some(level) = scalar(parser, "spark-verbosity") else {
        return Ok(());
    };
    if VALID.contains(&level.to_uppercase().as_str()) {
        return Ok(());
    }
    Err(Thrown::non_user(
        "java.lang.IllegalArgumentException",
        format!(
            "requirement failed: Supplied level {level} did not match one of: {}",
            VALID.join(",")
        ),
    ))
}

/// `ReadsSparkSource.getHeader` for a local path: Disq's format by extension, then the file.
fn spark_reads_header(parser: &Parser, input: &str) -> Result<ReadsDataSource, Thrown> {
    spark_reads_open(parser, input, false)
}

/// `spark_reads_header`, where the tools that take a BAM a partition at a time ask for no more of it
/// than the header's blocks.
fn spark_reads_open(
    parser: &Parser,
    input: &str,
    splits_by_itself: bool,
) -> Result<ReadsDataSource, Thrown> {
    let failed = |cause: String| {
        Thrown::user(format!(
            "Failed to read bam header from {input}\n Caused by:{cause}"
        ))
    };
    // `ReadsSparkSource.getHeader` catches an `IOException` and an `IllegalArgumentException`.
    let caught = |thrown: Thrown| match thrown.exception {
        "java.io.IOException"
        | "java.lang.IllegalArgumentException"
        | "java.lang.NumberFormatException" => failed(thrown.message.unwrap_or_default()),
        _ => thrown,
    };
    let lower = input.to_ascii_lowercase();
    let path = std::path::Path::new(input);
    // An empty file, by Disq's extension: htsjdk's BAM codec and CRAM header reader throw their own,
    // unwrapped; SAM text reads as no header and no reads, below.
    if std::fs::metadata(path).is_ok_and(|meta| meta.is_file() && meta.len() == 0) {
        if lower.ends_with(".cram") {
            return Err(Thrown::non_user(
                "java.lang.RuntimeException",
                "Input does not have a valid CRAM header.",
            ));
        }
        if !lower.ends_with(".sam") {
            return Err(Thrown::non_user(
                "htsjdk.samtools.util.RuntimeEOFException",
                "Premature EOF. Expected 4 but only received 0; BinaryCodec in readmode; streamed \
                 file (filename not available)",
            ));
        }
    }
    // SAM text, and CRAM decoded against `--reference`, are read as the BAM they transcode to.
    if lower.ends_with(".sam") || lower.ends_with(".cram") {
        if let Some(mut transcoded) = transcode_reads(parser, path, None).map_err(caught)? {
            // Disq reads all the lines of a SAM, under intervals too, and asks for no index.
            if lower.ends_with(".sam") {
                transcoded.source.scan();
            }
            return Ok(transcoded.source);
        }
    }
    if lower.ends_with(".cram") {
        return Err(Thrown::non_user(
            PORT_LIMITATION,
            "A CRAM input to a Spark tool is a GATK feature that this port does not carry yet. \
             This message is the port's own and not GATK's.",
        ));
    }
    if !(lower.ends_with(".bam") || lower.ends_with(".sam")) {
        return Err(failed(format!("Cannot find format extension for {input}")));
    }
    if !path.exists() {
        return Err(failed(format!("File {input} does not exist")));
    }
    let source = if splits_by_itself {
        ReadsDataSource::open_for_splits(path, None)
    } else {
        ReadsDataSource::open_as_disq(path, input)
    };
    source
        // Disq's reader has the path as it was given.
        .and_then(|source| source.validating(input, reads_input::stringency(parser)))
        .map_err(|error| match error {
            ReadsError::Thrown { .. } => caught(super::reads_traversal_error(error)),
            error => failed(format!("{error}")),
        })
}

/// `SparkContextFactory.getSparkContext(name, getSparkProperties(), master)`: the properties are
/// parsed as the call's argument, before the master is, and the log level is set on the context.
fn spark_context(parser: &Parser) -> Result<(), Thrown> {
    spark_properties(parser)?;
    spark_master(parser)?;
    spark_verbosity(parser)
}

/// `validateSequenceDictionaries`: the reference against the reads, and nothing else.
fn validate_reference_against_reads(
    parser: &Parser,
    reference: &SamHeader,
    reads: &SamHeader,
) -> Result<(), Thrown> {
    gatk_tools::sequence_dictionary::validate(
        "reference",
        &reference.sequences,
        "reads",
        &reads.sequences,
        cram_input(parser),
        false,
    )
    .map_err(Thrown::from)
}

/// `SparkCommandLineProgram.doWork` up to `runTool`, for a tool that reads one input.
pub(super) fn spark_startup(parser: &Parser, tool: &str) -> Result<SparkStart, Thrown> {
    // The plugin descriptor validates while the command line is parsed.
    let filters = resolve_read_filters(parser, tool)?;
    spark_context(parser)?;

    // `initializeReference`, before the reads.
    let reference = spark_reference_dictionary(parser)?;

    // `initializeReads`: `doNotMerge` is the default policy, and these tools keep it.
    let inputs = arguments(parser, "input");
    if inputs.len() > 1 {
        return Err(Thrown::user(
            "Sorry, we only support a single reads input for for this spark tool.",
        ));
    }
    let Some(input) = inputs.into_iter().next() else {
        // The reads are optional to the parser, so with none `initializeIntervals` still runs:
        // with no reference either, `-L` has no dictionary to resolve against.
        if intervals_specified(parser) {
            match &reference {
                Some(reference) => {
                    interval_arguments(parser, reference)?;
                }
                None => {
                    return Err(Thrown::user(
                        "We require at least one input source that has a sequence dictionary \
                         (reference or reads) when intervals are specified",
                    ))
                }
            }
        }
        // These three leave `requiresReads` false, so the parser lets no reads through and
        // `runTool` opens with `getReads`, whose `makeReadFilter` hands the plugin a null header.
        if matches!(
            tool,
            "MeanQualityByCycleSpark"
                | "QualityScoreDistributionSpark"
                | "CollectBaseDistributionByCycleSpark"
        ) {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "Null object is not allowed here.",
            ));
        }
        return Err(Thrown::command_line(
            "Argument input was missing: Argument 'input' is required",
        ));
    };
    let splits_by_itself = matches!(
        tool,
        "FindBreakpointEvidenceSpark" | "StructuralVariationDiscoveryPipelineSpark"
    );
    let source = spark_reads_open(parser, &input, splits_by_itself)?;
    let header = source.header().clone();
    // Disq reads the header at `--read-validation-stringency`, and STRICT refuses this line.
    if let Some(group) = header.read_groups.iter().find(|group| {
        group.attributes.get("SM").is_none()
            && argument(parser, "read-validation-stringency").as_deref() == Some("STRICT")
    }) {
        return Err(Thrown::non_user(
            "htsjdk.samtools.SAMFormatException",
            format!(
                "Error parsing SAM header. @RG line missing SM tag. Line:\n@RG\tID:{}",
                group.id
            ),
        ));
    }
    // `createHeaderMerger().getMergedHeader()`, one input included: `@RG` and `@PG` come out in
    // the order of their ids, and `GO` as `none`.
    let header = gatk_tools::sam_file_header_merger::merge(&[header])
        .map_err(|message| Thrown::non_user("htsjdk.samtools.SAMException", message))?
        .header;

    // `initializeIntervals`, against `getBestAvailableSequenceDictionary`: the reference's, then
    // the reads'.
    let best = reference.clone().unwrap_or_else(|| header.clone());
    let (intervals, traverse_unmapped) = match interval_arguments(parser, &best)? {
        Some(parameters) => (parameters.intervals, parameters.traverse_unmapped),
        None => (Vec::new(), false),
    };

    // The aligners' `validateSequenceDictionaries`: unaligned reads need no dictionary.
    let aligning = matches!(tool, "BwaSpark" | "BwaAndMarkDuplicatesPipelineSpark")
        || (tool == "ReadsPipelineSpark" && flag(parser, "align"));
    if !aligning && !flag(parser, "disable-sequence-dictionary-validation") {
        if let Some(reference) = &reference {
            validate_reference_against_reads(parser, reference, &header)?;
        }
    }

    let mut source = if splits_by_itself {
        spark_split_source(parser, &input, source)?
    } else {
        spark_traversal_source(parser, &input, source, tool == "HaplotypeCallerSpark")
            // The first job of these is the one that writes.
            .map_err(|thrown| match tool {
                "ApplyBQSRSpark"
                | "ExtractOriginalAlignmentRecordsByNameSpark"
                | "PrintReadsSpark"
                | "SortSamSpark" => write_job(thrown),
                "RevertSamSpark" if !flag(parser, "sanitize") => write_job(thrown),
                _ => thrown,
            })?
    };
    // `getUnfilteredReads` hands Disq the traversal parameters, unmapped bit included, whatever
    // kind of Spark tool asks.
    source.set_traverse_unmapped(traverse_unmapped);
    source.read_by_disq(&input);
    first_name(&source, &intervals)?;
    // None of these asks for a CIGAR, and htsjdk refuses one that its `CG` tag belies only when it
    // is asked for, as an interval or a filter may still do.
    let counts = matches!(
        tool,
        "CollectBaseDistributionByCycleSpark"
            | "CollectQualityYieldMetricsSpark"
            | "CountBasesSpark"
            | "CountReadsSpark"
            | "FlagStatSpark"
            | "MeanQualityByCycleSpark"
            | "QualityScoreDistributionSpark"
    );
    let every_read = |filter: &ResolvedFilter| filter.name == "AllowAllReadsReadFilter";
    if counts && intervals.is_empty() && filters.iter().all(every_read) {
        source.leave_cigars();
    }

    // `addReferenceFilesForSpark`, which looks for the dictionary beside a FASTA: no `.2bit` here.
    let ships = [
        "BaseRecalibratorSpark",
        "BQSRPipelineSpark",
        "HaplotypeCallerSpark",
        "PileupSpark",
        "ReadsPipelineSpark",
    ];
    if let (true, Some(path)) = (ships.contains(&tool), argument(parser, "reference")) {
        dictionary_path(&path)?;
    }

    Ok(SparkStart {
        source,
        header,
        intervals,
        filters,
    })
}

/// [`spark_startup`] for a tool that needs no `--input` but is still a `GATKSparkTool`: one given is
/// read before the tool's own arguments are looked at.
fn spark_startup_without_reads(parser: &Parser, tool: &str) -> Result<(), Thrown> {
    if arguments(parser, "input").is_empty() {
        resolve_read_filters(parser, tool)?;
        spark_context(parser)?;
    } else {
        spark_startup(parser, tool)?;
    }
    Ok(())
}

/// `getUnfilteredReads` with intervals is a Disq traversal, which needs the index beside the BAM.
/// Without one the reference fails inside the first executor task.
pub(super) fn no_spark_index(input: &str) -> Thrown {
    task_failed(Thrown::non_user(
        "java.lang.IllegalArgumentException",
        format!(
            "Intervals set but no index file found for {}",
            gatk_engine::reads::hadoop_path(input)
        ),
    ))
}

/// `AbstractSamSource.findIndex`: `x.bam.bai` before `x.bai`, and `.crai` alone for a CRAM. Disq
/// knows no `.csi`, and does not look beside what a link leads to.
fn disq_index(input: &str) -> Option<std::path::PathBuf> {
    let (extension, index) = match input.to_ascii_lowercase().ends_with(".cram") {
        true => (".cram", ".crai"),
        false => (".bam", ".bai"),
    };
    let replaced = input.strip_suffix(extension).unwrap_or(input);
    [input, replaced]
        .map(|name| std::path::PathBuf::from(format!("{name}{index}")))
        .into_iter()
        .find(|path| path.exists())
}

/// A `.sam` or `.cram` input, which [`spark_reads_open`] read as the BAM it transcodes to: a
/// source that is reopened by its path would read the text or the CRAM as a BAM.
fn is_transcoded(input: &str) -> bool {
    let lower = input.to_ascii_lowercase();
    lower.ends_with(".sam") || lower.ends_with(".cram")
}

/// The BAM a tool takes a partition at a time, with its index under intervals.
fn spark_split_source(
    parser: &Parser,
    input: &str,
    source: ReadsDataSource,
) -> Result<ReadsDataSource, Thrown> {
    if !intervals_specified(parser) || source.scans() {
        return Ok(source);
    }
    let path = std::path::Path::new(input);
    let index = disq_index(input).ok_or_else(|| no_spark_index(input))?;
    if is_transcoded(input) {
        return Ok(source);
    }
    ReadsDataSource::open_for_splits(path, Some(&index))
        .and_then(|source| source.validating(input, reads_input::stringency(parser)))
        .map_err(super::reads_traversal_error)
}

/// What `getUnfilteredReads` traverses: the BAM with its index under intervals, from Disq's first
/// record. An `AssemblyRegionWalkerSpark` is always under intervals: with no `-L`, `editIntervals`
/// gives it every contig.
fn spark_traversal_source(
    parser: &Parser,
    input: &str,
    source: ReadsDataSource,
    region_walker: bool,
) -> Result<ReadsDataSource, Thrown> {
    let mut source = disq_traversal_source(parser, input, source, region_walker)?;
    source.read_by_disq(input);
    Ok(source)
}

fn disq_traversal_source(
    parser: &Parser,
    input: &str,
    source: ReadsDataSource,
    region_walker: bool,
) -> Result<ReadsDataSource, Thrown> {
    if source.scans() {
        return Ok(source);
    }
    let given = intervals_specified(parser);
    let source = if given || region_walker {
        let path = std::path::Path::new(input);
        match disq_index(input) {
            // The transcoded source already carries the index its CRAM's `.crai` gave it.
            Some(_) if is_transcoded(input) => source,
            Some(index) => ReadsDataSource::open_as_disq(path, input)
                .and_then(|mut source| {
                    source.load_index_as_disq(&index)?;
                    source.validating(input, reads_input::stringency(parser))
                })
                .map_err(super::reads_traversal_error)?,
            // Refused once the region walker has checked its arguments.
            None if !given => source,
            None => return Err(no_spark_index(input)),
        }
    } else {
        source
    };
    // Only a BAM's splits are guessed at: Disq cuts SAM text at its lines and a CRAM at its
    // containers.
    if is_transcoded(input) {
        return Ok(source);
    }
    // Disq reads from the record its guesser accepts, which is not always the first.
    Ok(source.with_disq_split_start())
}

/// `CountVariantsSpark.runTool`: Disq's variants over `-L`, counted and printed like the reads.
///
/// The tool replaces the plugin descriptors with none, so it has no read filter to resolve, and it
/// requires no reads: `-I` is opened only when given, for its dictionary. Disq queries a VCF over
/// intervals through its index and refuses one that has none, from inside the job, which surfaces
/// as the `IllegalArgumentException` itself rather than a GATK error.
pub fn count_variants_spark(parser: &Parser) -> Outcome {
    let (variant, intervals, _) = variant_spark_startup(parser, false)?;
    // What a traversal keeps is one feature's answer after another's, so they count one at a time.
    let count_of = |feature: htsjdk_tribble::index_write::Feature| {
        let feature = Locus {
            contig: feature.contig,
            start: feature.start,
            stop: feature.end,
        };
        gatk_engine::variant_source::traverse(&[feature], intervals.as_deref()).len()
    };
    let count: usize = if crate::bcf::is_bcf(&variant) {
        let (codec, text) = open_feature_input(&variant)?;
        text.split_inclusive('\n')
            .filter_map(|line| gatk_tools::feature_codec::feature_of_line(line, codec))
            .map(count_of)
            .sum()
    } else {
        let (codec, mut lines) = open_feature_stream(&variant)?;
        let (mut count, mut line) = (0, String::new());
        while lines
            .next_line(&mut line)
            .map_err(|_| not_block_compressed(&variant))?
        {
            if let Some(feature) = gatk_tools::feature_codec::feature_of_line(&line, codec) {
                count += count_of(feature);
            }
        }
        count
    };
    gatk_tools::tool_stdout::println(&count.to_string());
    spark_output(parser, &count.to_string())?;
    Ok(None)
}

/// The `-V` path, the traversal intervals and the dictionary of the reference or the reads.
type SparkVariants = (String, Option<Vec<SimpleInterval>>, Option<SamHeader>);

/// `GATKSparkTool`'s startup for a tool driven by `-V`, up to the variants: the context, the
/// reference, the optional reads for their dictionary, the intervals against the best dictionary,
/// and Disq's refusal of an interval query over a VCF with no index.
///
/// A `VariantWalkerSpark` asks its driving variants first: `getBestAvailableSequenceDictionary` is
/// overridden there, so `PrintVariantsSpark`'s intervals resolve against the VCF's contigs whatever
/// `--reference` says, unless the header has none or only lengths an index synthesized.
fn variant_spark_startup(parser: &Parser, variant_walker: bool) -> Result<SparkVariants, Thrown> {
    spark_context(parser)?;
    let reference = spark_reference_dictionary(parser)?;
    let inputs = arguments(parser, "input");
    if inputs.len() > 1 {
        return Err(Thrown::user(
            "Sorry, we only support a single reads input for for this spark tool.",
        ));
    }
    let reads = match inputs.first() {
        Some(input) => Some(spark_reads_header(parser, input)?.header().clone()),
        None => None,
    };

    // `getBestAvailableSequenceDictionary`: the reference's, then the reads', and with neither an
    // interval cannot be resolved at all.
    let driving = match argument(parser, "variant") {
        Some(variant) if variant_walker && intervals_specified(parser) => {
            let (_, text) = open_feature_input(&variant)?;
            let dictionary = vcf_dictionary(&text);
            dictionary
                .sequences
                .iter()
                .any(|sequence| sequence.length > 0)
                .then_some(dictionary)
        }
        _ => None,
    };
    let intervals =
        match driving.as_ref().or(reference.as_ref()).or(reads.as_ref()) {
            Some(best) => interval_arguments(parser, best)?.map(|parameters| parameters.intervals),
            None if intervals_specified(parser) => return Err(Thrown::user(
                "We require at least one input source that has a sequence dictionary (reference \
                 or reads) when intervals are specified",
            )),
            None => None,
        };
    if !flag(parser, "disable-sequence-dictionary-validation") {
        if let (Some(reference), Some(reads)) = (&reference, &reads) {
            validate_reference_against_reads(parser, reference, reads)?;
        }
    }

    let variant = argument(parser, "variant").ok_or_else(|| {
        Thrown::command_line("Argument variant was missing: Argument 'variant' is required")
    })?;
    if intervals.is_some() {
        let index = if variant.ends_with(".gz") || variant.ends_with(".bgz") {
            format!("{variant}.tbi")
        } else {
            format!("{variant}.idx")
        };
        if !std::path::Path::new(&index).exists() {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                format!("Intervals set but no index file found for {variant} at {index}"),
            ));
        }
    }
    Ok((variant, intervals, reference.or(reads)))
}

/// `PrintVariantsSpark.processVariants`: the variants `-L` selects, unsorted, through
/// `VariantsSparkSink` and Disq.
///
/// The header is the input's as htsjdk reads it, with no command line added. Disq refuses BCF by
/// name before it writes anything, writes a plain `.vcf` as text with NO index whatever
/// `--create-output-variant-index` says, and writes a block-compressed name as the header
/// compressed alone, the records' own stream and one terminator, with a `.tbi` APPENDED when
/// indexing is on.
pub fn print_variants_spark(parser: &Parser) -> Outcome {
    let (variant, intervals, other) = variant_spark_startup(parser, true)?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let shard_size = shard_size(parser, "variantShardSize", 10000)?;
    let shuffle = flag(parser, "shuffle");
    // With no `-L` every record is kept and the block question never arises: the header and the
    // records can go out as they are read.
    if intervals.is_none() && !shuffle && refuse_vcf_name(&output).is_ok() {
        let streamed = print_variants_streamed(parser, &variant, other.as_ref(), shard_size);
        if let Some(outcome) = streamed {
            return outcome;
        }
    }
    // Block compressed or not, as `CountVariantsSpark` opens it.
    let (_, text) = open_feature_input(&variant)?;
    let file = gatk_engine::feature_reader::read_vcf(&text).map_err(|failure| Thrown {
        failure: Failure::User,
        exception: failure.error.class(),
        message: Some(failure.error.message()),
    })?;
    let loci: Vec<Locus> = file
        .records
        .iter()
        .map(|record| Locus {
            contig: record.contig.clone(),
            start: record.start as i32,
            stop: record.stop as i32,
        })
        .collect();
    // Disq reads the file's lines in their order, and keeps those that an interval overlaps.
    let overlaps = |locus: &&Locus| {
        intervals.as_ref().is_none_or(|intervals| {
            (intervals.iter()).any(|at| at.overlaps(&locus.contig, locus.start, locus.stop))
        })
    };
    let kept: Vec<&Locus> = loci.iter().filter(overlaps).collect();
    let dictionary = variants_dictionary(&text, other.as_ref())
        .ok_or_else(|| Thrown::command_line("Failed to load reference dictionary"))?;
    let contigs = all_contigs(None, &dictionary);
    let places = places_of(&contigs);
    let place = |locus: &Locus| places.get(locus.contig.as_str()).copied();
    let whole = intervals.as_ref().unwrap_or(&contigs);

    // Nothing kept is not one answer but three, and which depends on the index. Disq keeps a split
    // only where a query touches one of the index's blocks: a tabix bin of 16384 bases, a Tribble
    // bin of 8000 (shortcut: the width `IndexFeatureFile` left this corpus's small VCF, which it
    // may optimise on a larger one). With no split at all the shard join without `--shuffle` asks
    // for no partitions, and a block-compressed output with an index has no part to merge.
    let touches_block = match &intervals {
        None => true,
        Some(intervals) => {
            let width = if variant.ends_with(".gz") || variant.ends_with(".bgz") {
                16384
            } else {
                8000
            };
            loci.iter().any(|locus| {
                intervals.iter().any(|interval| {
                    interval.contig == locus.contig
                        && (locus.start - 1) / width <= (interval.end - 1) / width
                        && (interval.start - 1) / width <= (locus.stop - 1) / width
                })
            })
        }
    };
    if kept.is_empty() && !touches_block && !shuffle {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "requirement failed: Number of partitions (0) must be positive.",
        ));
    }
    // A record with genotypes never reaches the writer: Kryo rebuilds its `LazyGenotypesContext`
    // without the parser, and the first `add` decodes through it. Without `--shuffle` that happens
    // where the driver collects the task's result, as the shards are cut; with it, inside the
    // executor's join. Measured over the whole covering array, the stage follows `--shuffle` alone.
    const KRYO: &str = "com.esotericsoftware.kryo.KryoException: \
         java.lang.NullPointerException: Cannot invoke \
         \"htsjdk.variant.variantcontext.LazyGenotypesContext$LazyParser.parse(Object)\" \
         because \"this.parser\" is null\nSerialization trace:\n\
         genotypes (htsjdk.variant.variantcontext.VariantContext)\n";
    let genotypes = !file.header.samples.is_empty() && !kept.is_empty();
    if genotypes && !shuffle {
        eprintln!("ERROR TaskResultGetter - Exception while getting task result");
        return Err(Thrown::non_user(
            "org.apache.spark.SparkException",
            format!(
                "Job aborted due to stage failure: Exception while getting task result: {KRYO}\
                 interval (org.broadinstitute.hellbender.engine.spark.SparkSharder$PartitionLocatable)"
            ),
        ));
    }
    let first = (kept.first()).map(|locus| (place(locus), locus.contig.as_str()));
    first_refusal(
        parser,
        first,
        whole,
        shard_size,
        input_splits(parser),
        (1, 1),
    )?;
    refuse_vcf_name(&output)?;
    if genotypes {
        // The covering array compares this line of the log.
        eprintln!("ERROR Executor - Exception in task 0.0 in stage 1.0 (TID 1)");
        return Err(job_aborted(KRYO));
    }
    if kept.is_empty()
        && !touches_block
        && !output.ends_with(".vcf")
        && flag(parser, "create-output-variant-index")
    {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Cannot merge zero tabix files",
        ));
    }
    let mut out = vcf_stream::VcfStream::open_spark(parser, &output, &file.header.write());
    let mut line = String::new();
    let encoder = htsjdk_vcf::encoder::VcfEncoder::new(&file.header);
    let at = |locus: &&Locus| (place(locus), locus.start, locus.stop);
    // shortcut: GATK names the whole `VariantContext`.
    let name = |locus: &&Locus| format!("{}:{}-{}", locus.contig, locus.start, locus.stop);
    let sizes = (shard_size, 0);
    let kept = kept.into_iter().map(Ok);
    for shard in per_shard(&contigs, whole, sizes, shuffle.then_some(1), kept, at, name) {
        // The shards are cut inside the job that writes them.
        let (shard, variants) =
            shard.map_err(|refused| job_aborted(&refused.message.unwrap_or_default()))?;
        // `getVariantsFunction`: a variant is written from the shard it starts in, if there is one.
        for locus in variants {
            if !(shard.start..=shard.end).contains(&locus.start) {
                continue;
            }
            // These are the loci themselves; their place is the record's.
            let index = (locus as *const Locus as usize - loci.as_ptr() as usize)
                / std::mem::size_of::<Locus>();
            line.clear();
            encoder
                .encode_into(&file.records[index], &mut line)
                .map_err(super::encode_refusal)?;
            line.push('\n');
            out.write_line(&line);
        }
    }
    out.finish().map(|()| None)
}

/// `VariantsSparkSink`'s refusal of a BCF, by its name.
pub(super) fn refuse_spark_bcf(output: &str) -> Result<(), Thrown> {
    if output.ends_with(".bcf") || output.ends_with(".bcf.gz") {
        return Err(Thrown {
            failure: Failure::User,
            exception:
                "org.broadinstitute.hellbender.exceptions.UserException$UnimplementedFeature",
            message: Some(
                "It is currently not possible to write a BCF file on spark.  See \
                 https://github.com/broadinstitute/gatk/issues/4303 for more details ."
                    .to_string(),
            ),
        });
    }
    Ok(())
}

/// What `VariantsSparkSink`, then Disq, refuse in the name of a VCF, before any task runs.
pub(super) fn refuse_vcf_name(output: &str) -> Result<(), Thrown> {
    refuse_spark_bcf(output)?;
    if ![".vcf", ".vcf.gz", ".vcf.bgz"]
        .iter()
        .any(|extension| output.ends_with(extension))
    {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Path does not end in VCF extension, and format not specified.",
        ));
    }
    Ok(())
}

/// `VariantWalkerSpark.getBestAvailableSequenceDictionary`: the VCF's own, else the reference's or
/// the reads', which also comes before one with no lengths.
fn variants_dictionary(text: &str, other: Option<&SamHeader>) -> Option<SamHeader> {
    let own = Some(vcf_dictionary(text)).filter(|own| !own.sequences.is_empty());
    match own {
        Some(own) if own.sequences.iter().any(|sequence| sequence.length > 0) => Some(own),
        own => other.cloned().or(own),
    }
}

/// [`print_variants_spark`] with no `-L`: each record encoded and written as it is read. `None`,
/// with nothing left behind, wherever the whole path answers otherwise than with the file: a
/// reader's refusal, samples (which the reference never writes), no record at all, one that no
/// shard holds or that is not in the order of the shards, or the encoder's refusal. The whole path
/// then gives that answer in its own words.
fn print_variants_streamed(
    parser: &Parser,
    variant: &str,
    other: Option<&SamHeader>,
    shard_size: i32,
) -> Option<Outcome> {
    let (codec, mut reader) = open_feature_stream(variant).ok()?;
    if codec != gatk_tools::feature_codec::Codec::Vcf {
        return None;
    }
    let (text, header_lines) = reader.read_header().ok()?;
    let file = gatk_engine::feature_reader::read_vcf(&text).ok()?;
    if !file.header.samples.is_empty() {
        return None;
    }
    let dictionary = variants_dictionary(&text, other)?;
    let contigs: std::collections::HashMap<_, _> = (dictionary.sequences.iter().enumerate())
        .map(|(place, sequence)| (&sequence.name, (place, i64::from(sequence.length))))
        .collect();
    let mut last = None;
    let output = argument(parser, "output")?;
    let mut out = vcf_stream::VcfStream::open_spark(parser, &output, &file.header.write());
    let encoder = htsjdk_vcf::encoder::VcfEncoder::new(&file.header);
    let mut line = String::new();
    let records = crate::vcf_stream::Records::new(
        crate::vcf_stream::Body::Stream(reader),
        &file,
        header_lines,
    );
    for record in records {
        line.clear();
        let record = record.ok()?;
        let (place, length) = *contigs.get(&record.contig)?;
        if last > Some((place, record.start))
            || !(1..=length).contains(&record.start)
            || record.stop - record.start >= i64::from(shard_size)
        {
            return None;
        }
        last = Some((place, record.start));
        encoder.encode_into(&record, &mut line).ok()?;
        line.push('\n');
        out.write_line(&line);
    }
    last.map(|_| out.finish().map(|()| None))
}

/// `PileupSpark.processAlignments`: `Pileup`'s line per locus, without its deletion filter, saved
/// with `saveAsTextFile`.
///
/// `LocusWalkerSpark.getAlignments` cuts each interval (the whole dictionary when there is none)
/// into shards of `--read-shard-size` bases and runs a fresh locus iterator per shard, so a
/// downsampler starts over at every shard boundary. Without `--shuffle` the reads are joined to
/// the shards through `SparkSharder.joinOverlapping`, which fails inside a task when the filtered
/// reads are empty: every partition is, so the shards are given partition `-1`.
pub fn pileup_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "PileupSpark")?;
    let mut metadata = super::open_pileup_metadata(parser)?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let mut reference = match argument(parser, "reference") {
        Some(path) => Some(open_reference(&path)?),
        None => None,
    };
    let contigs = all_contigs(reference.as_ref(), &header);
    let places = contig_places(&contigs, &header);

    let filter = read_filter(parser, &filters, &header)?;
    let shard_size = shard_size(parser, "read-shard-size", 10000)?;
    let shuffle = flag(parser, "shuffle");
    let whole = if intervals.is_empty() && !source.traverses_unmapped() {
        contigs.clone()
    } else {
        intervals.clone()
    };
    let options = gatk_tools::locus_walker::Options {
        max_depth_per_sample: number_or(parser, "max-depth-per-sample", 0),
        ..gatk_tools::locus_walker::Options::default()
    };
    let output_insert_length = flag(parser, "output-insert-length");
    let show_verbose = flag(parser, "show-verbose");
    let directory = std::path::Path::new(&output);
    let name = |part: usize| directory.join(format!("part-{part:05}"));

    // A shard on a contig that the reads' header lacks has no read, and so no locus.
    let known = |shard: &SimpleInterval| header_knows(&header, std::slice::from_ref(shard));
    let parts = Parts::new(
        parser,
        &source,
        &header,
        &contigs,
        &intervals,
        (shard_size, shuffle),
        &filter,
    )?;

    // A locus at a time over the shards, which are disjoint and in order, so their loci are each
    // shard's in turn. A run with no read, or with one that no shard takes, and any failure, drops
    // its scratch file and takes the whole-list path below, which refuses as it always did. So does
    // a run with `--metadata`, whose features that path looks up, one whose header has the contigs
    // in another order than the shards', and one that shuffles the shards.
    if !shuffle
        && gatk_tools::locus_walker::streams(&options)
        && metadata.is_empty()
        && !source.traverses_unmapped()
        && in_order(&places)
    {
        let scratch = format!("{output}.part-00000");
        let scratch = gatk_tools::output_file::Scratch::create(std::path::Path::new(&scratch));
        let reads = gatk_tools::read_walker::traverse_iter(
            &source,
            &intervals,
            false,
            |record: &BamRecord| filter(record),
        );
        if let (Ok(reads), Ok((scratch, file))) = (reads, scratch) {
            let shards: Vec<_> = shards_of(&whole, shard_size).filter(known).collect();
            let (any, unshardable) = (std::cell::Cell::new(false), std::cell::Cell::new(false));
            let reads = reads.take_while(|read| {
                if let Ok(record) = read {
                    any.set(true);
                    unshardable.set(is_unshardable(record, &places, &header, shard_size));
                }
                !unshardable.get()
            });
            let writer = |file| std::io::BufWriter::with_capacity(1 << 20, file);
            let mut out = writer(file);
            // The parts there are, the last of them being written, the shard the last locus was in
            // and its part.
            let mut written = vec![(0, scratch)];
            let mut own = shards.iter().peekable();
            let mut current = None;
            let done = gatk_tools::locus_walker::for_each_streamed(
                reads,
                &header,
                Some(&shards),
                options,
                &|_| true,
                |one| {
                    let locus = (&one.context.contig, one.context.position);
                    let past =
                        |shard: &&SimpleInterval| shard.contig != *locus.0 || shard.end < locus.1;
                    while own.next_if(past).is_some() {
                        current = None;
                    }
                    let part = *current.get_or_insert_with(|| {
                        own.peek().map_or(0, |shard| parts.partition(shard))
                    });
                    if written.last().is_some_and(|(last, _)| *last != part) {
                        let path = format!("{output}.part-{part:05}");
                        let path = std::path::Path::new(&path);
                        let Ok((scratch, file)) = gatk_tools::output_file::Scratch::create(path)
                        else {
                            return false;
                        };
                        if std::io::Write::flush(&mut out).is_err() {
                            return false;
                        }
                        out = writer(file);
                        written.push((part, scratch));
                    }
                    let base = super::base_under(reference.as_mut(), &one);
                    let mut line = gatk_tools::pileup::line_unfiltered(
                        &one.context.pileup,
                        base,
                        &[],
                        output_insert_length,
                        show_verbose,
                    );
                    line.push('\n');
                    std::io::Write::write_all(&mut out, line.as_bytes()).is_ok()
                },
            );
            let complete = done.is_ok()
                && any.get()
                && !unshardable.get()
                && std::io::Write::flush(&mut out).is_ok();
            drop(out);
            if complete {
                let mut written: std::collections::BTreeMap<_, _> = written.into_iter().collect();
                let mut gather = |(file, group): (usize, &Vec<usize>)| {
                    let mut own = group.iter().filter_map(|part| written.remove(part));
                    let Some(first) = own.next() else {
                        return std::fs::write(name(file), b"");
                    };
                    first.put_in_place(&name(file))?;
                    own.try_for_each(|next| {
                        let mut to = std::fs::File::options().append(true).open(name(file))?;
                        std::io::copy(&mut std::fs::File::open(next.path())?, &mut to).map(|_| ())
                    })
                };
                std::fs::create_dir_all(directory)
                    .and_then(|()| parts.files.iter().enumerate().try_for_each(&mut gather))
                    .and_then(|()| std::fs::write(directory.join("_SUCCESS"), b""))
                    .map_err(|error| {
                        Thrown::non_user(PORT_FAILURE, format!("{output}: {error}"))
                    })?;
                return Ok(None);
            }
        }
    }

    let records = gatk_tools::read_walker::traverse(&source, &intervals, &filter)
        .map_err(reads_traversal_error)?;
    let first = (records.first()).map(|read| place_of(read, &places, &header));
    first_refusal(
        parser,
        first,
        &whole,
        shard_size,
        input_splits(parser),
        (1, 1),
    )?;
    // `getDownsamplingInfo`, asked for once the shards are cut and before the tool's own work.
    options
        .downsampling_info()
        .map_err(super::locus_traversal_error)?;

    // A shuffle groups the shards of each partition apart.
    let groups: Vec<Vec<SimpleInterval>> = match shuffle {
        true => (0..parts.partitions)
            .map(|partition| {
                let own = |shard: &SimpleInterval| parts.partition(shard) == partition;
                shards_of(&whole, shard_size).filter(own).collect()
            })
            .collect(),
        false => vec![whole.clone()],
    };
    let shards = groups
        .iter()
        .map(|group| locus_shards(&contigs, group, shard_size, &header, &records, shuffle))
        .collect::<Result<Vec<_>, _>>()?;
    let mut texts = vec![String::new(); parts.partitions];
    for (shard, own) in shards.iter().flatten().filter(|(shard, _)| known(shard)) {
        let text = &mut texts[parts.partition(shard)];
        let applied = gatk_tools::locus_walker::traverse(
            own.as_ref().unwrap_or(&records),
            &header,
            None,
            Some(std::slice::from_ref(shard)),
            options,
            &|_| true,
        )
        .map_err(|error| locus_task_failure(shuffle, error))?;
        for one in &applied {
            let base = super::base_under(reference.as_mut(), one);
            // `saveAsTextFile` ends every record with a newline of its own, after the tool's.
            let (contig, position) = (&one.context.contig, one.context.position);
            // Every locus queries the metadata inside `saveAsTextFile`'s job, so a source that
            // refuses, as one without an index does, fails the job, which leaves the output
            // directory it had made, empty.
            let features =
                super::pileup_features(&mut metadata, contig, position).or_else(|refusal| {
                    if refusal.exception == PORT_LIMITATION {
                        return Err(refusal);
                    }
                    std::fs::create_dir_all(&output).map_err(|error| {
                        Thrown::non_user(PORT_FAILURE, format!("{output}: {error}"))
                    })?;
                    Err(Thrown::non_user(
                        "org.apache.spark.SparkException",
                        "Job aborted.",
                    ))
                })?;
            text.push_str(&gatk_tools::pileup::line_unfiltered(
                &one.context.pileup,
                base,
                &features,
                output_insert_length,
                show_verbose,
            ));
            text.push('\n');
        }
    }

    std::fs::create_dir_all(directory)
        .and_then(|()| {
            let mut files = parts.files.iter().enumerate();
            files.try_for_each(|(file, group)| {
                let own: Vec<_> = group.iter().map(|part| &texts[*part][..]).collect();
                std::fs::write(name(file), own.concat())
            })
        })
        .and_then(|()| std::fs::write(directory.join("_SUCCESS"), b""))
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{output}: {error}")))?;
    Ok(None)
}

/// `DefaultPartitionCoalescer`, which gathers `partitions` in at most `most` groups without a
/// shuffle: the partitions each group has, in the order it reads them.
///
/// Where the partitions are `held` in memory, all of them on this host, it deals them out by a
/// generator of its own seed, so even as many groups as partitions are not in their order.
/// Elsewhere it cuts them in even ranges.
fn coalesced(partitions: usize, most: usize, held: bool) -> Vec<Vec<usize>> {
    let count = partitions.min(most);
    if !held {
        let cut = |file: usize| file * partitions / count;
        return (0..count)
            .map(|file| (cut(file)..cut(file + 1)).collect())
            .collect();
    }
    let mut random = gatk_engine::java_random::JavaRandom::new(7919);
    let mut below = |bound: usize| random.next_int_bound(bound as i32) as usize;
    // `setupGroups`: the first partition, then one at random for each other group, which stays
    // empty where that one is taken.
    let mut taken = vec![false; partitions];
    let mut groups = vec![Vec::new(); count];
    for (at, group) in groups.iter_mut().enumerate() {
        let drawn = if at == 0 { 0 } else { below(partitions) };
        if !std::mem::replace(&mut taken[drawn], true) {
            group.push(drawn);
        }
    }
    // `throwBalls`: a partition for each group without one, and `pickBin` for the rest.
    for group in groups.iter_mut().filter(|group| group.is_empty()) {
        let free = taken.iter().position(|taken| !taken);
        let free = free.expect("there are as many partitions as groups");
        taken[free] = true;
        group.push(free);
    }
    let slack = partitions / 10;
    for partition in (0..partitions).filter(|at| !taken[*at]) {
        let size = |group: &usize| groups[*group].len();
        let least = (0..count).min_by_key(size).expect("a group");
        let (one, other) = (below(count), below(count));
        let lighter = if size(&one) < size(&other) {
            one
        } else {
            other
        };
        let even = size(&lighter) + slack <= size(&least);
        groups[if even { lighter } else { least }].push(partition);
    }
    groups
}

/// The `part-NNNNN` files `saveAsTextFile` writes, one per partition Disq cuts a BAM into, with
/// `--shuffle` too (`groupByKey` keeps its parent's count). `--num-reducers` is
/// `lines.coalesce(numReducers)`, which only ever lowers that count.
pub(super) struct Parts<'a> {
    pub(super) partitions: usize,
    /// The partitions each file has.
    files: Vec<Vec<usize>>,
    contigs: &'a [SimpleInterval],
    /// The partitions that have a read, with the place of their first.
    firsts: Vec<(usize, (usize, i32))>,
    shard_size: i32,
    shuffle: bool,
}

impl<'a> Parts<'a> {
    pub(super) fn new(
        parser: &Parser,
        source: &ReadsDataSource,
        header: &SamHeader,
        contigs: &'a [SimpleInterval],
        intervals: &[SimpleInterval],
        (shard_size, shuffle): (i32, bool),
        filter: &dyn Fn(&BamRecord) -> bool,
    ) -> Result<Self, Thrown> {
        let mut parts = Parts {
            partitions: 1,
            files: vec![vec![0]],
            contigs,
            firsts: Vec::new(),
            shard_size,
            shuffle,
        };
        let input = (arguments(parser, "input").into_iter().next()).unwrap_or_default();
        if !input.to_ascii_lowercase().ends_with(".bam") {
            return match input_splits(parser) {
                1 => Ok(parts),
                _ => Err(split_text(&input)),
            };
        }
        let reads = disq_reads(parser, source, intervals)?;
        parts.partitions = reads.chunks.len().max(1);
        parts.files = match number_or(parser, "num-reducers", 0) {
            // `SparkSharder` caches the shards' partitions, unless a shuffle makes them.
            reducers if reducers > 0 => coalesced(parts.partitions, reducers as usize, !shuffle),
            _ => (0..parts.partitions).map(|part| vec![part]).collect(),
        };
        if parts.partitions == 1 || parts.shuffle {
            return Ok(parts);
        }
        let places = contig_places(contigs, header);
        for partition in 0..parts.partitions {
            let own = reads.iter(partition, |records| records);
            for read in own.map_err(reads_traversal_error)? {
                let read = read.map_err(reads_traversal_error)?;
                if filter(&read) {
                    let place = place_of(&read, &places, header).0;
                    let first = place.map(|place| (partition, (place, read.alignment_start)));
                    parts.firsts.extend(first);
                    break;
                }
            }
        }
        Ok(parts)
    }

    /// Where `SparkSharder` has a shard: in the first partition whose reads can reach it, by their
    /// greatest length, and one before every read in the first; or where a shuffle's hash puts it.
    fn partition(&self, shard: &SimpleInterval) -> usize {
        if self.partitions == 1 {
            return 0;
        }
        if self.shuffle {
            return self.shuffled_to(&pending(shard.clone(), 0, 0, i32::MAX));
        }
        self.reached(shard)
    }

    /// Where the hash of a shard, its padding included, sends it.
    fn shuffled_to(&self, shard: &PendingShard<()>) -> usize {
        shard.hash().rem_euclid(self.partitions as i32) as usize
    }

    /// [`Parts::partition`] without a shuffle, by the shard's padded ends.
    fn reached(&self, shard: &SimpleInterval) -> usize {
        let mut contigs = self.contigs.iter();
        let place = contigs.position(|contig| contig.contig == shard.contig);
        let place = place.expect("a shard is on a contig");
        let reached = |(_, (contig, start)): &(usize, (usize, i32))| {
            (place, shard.start) <= (*contig, start.saturating_add(self.shard_size))
        };
        let later = self.firsts.get(1..).unwrap_or_default();
        match self
            .firsts
            .get(later.partition_point(|first| !reached(first)))
        {
            Some((partition, first)) if (place, shard.end) >= *first => *partition,
            _ => 0,
        }
    }
}

/// The partition HaplotypeCallerSpark makes the calls of a region in: its shard's, or in the strict
/// mode, whose `shards` are none, the region's own.
pub(super) struct CallCut<'a> {
    pub(super) parts: Parts<'a>,
    pub(super) padding: i32,
    pub(super) shards: Vec<SimpleInterval>,
}

impl CallCut<'_> {
    pub(super) fn partition(&self, region: &SimpleInterval) -> usize {
        let contigs = self.parts.contigs;
        let place = |contig: &str| contigs.iter().position(|known| known.contig == contig);
        let at = place(&region.contig).expect("a region is on a contig");
        let whole = match self.shards.is_empty() {
            true => region,
            false => {
                let before = |shard: &SimpleInterval| match shard.contig == region.contig {
                    true => shard.end < region.start,
                    false => place(&shard.contig) < Some(at),
                };
                &self.shards[self.shards.partition_point(before)]
            }
        };
        let padded: PendingShard<()> = pending(whole.clone(), at, self.padding, contigs[at].end);
        if self.parts.shuffle && !self.shards.is_empty() {
            return self.parts.shuffled_to(&padded);
        }
        self.parts.reached(&SimpleInterval {
            contig: padded.shard.contig,
            start: padded.start,
            end: padded.end,
        })
    }
}

/// `getAllIntervalsForReference` of the best dictionary: the reference's, else the reads'.
pub(super) fn all_contigs(
    reference: Option<&gatk_engine::reference::ReferenceFileSource>,
    header: &SamHeader,
) -> Vec<SimpleInterval> {
    let whole = |(name, length): (&String, i32)| SimpleInterval::new(name, 1, length);
    match reference {
        Some(reference) => (reference.sequences().iter())
            .filter_map(|(name, length)| whole((name, *length as i32)))
            .collect(),
        None => (header.sequences.iter())
            .filter_map(|sequence| whole((&sequence.name, sequence.length)))
            .collect(),
    }
}

/// The bases of a shard, which `Shard.divideIntervalIntoShards` refuses below one.
pub(super) fn shard_size(parser: &Parser, name: &str, default: i32) -> Result<i32, Thrown> {
    let size = number_or(parser, name, default);
    if size < 1 {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "shardSize must be >= 1",
        ));
    }
    Ok(size)
}

/// `Shard.divideIntervalIntoShards` with no padding.
pub(super) fn shards_of(
    whole: &[SimpleInterval],
    shard_size: i32,
) -> impl Iterator<Item = SimpleInterval> + '_ {
    whole.iter().flat_map(move |interval| {
        (interval.start..=interval.end)
            .step_by(shard_size as usize)
            .map(move |start| SimpleInterval {
                contig: interval.contig.clone(),
                start,
                end: (start + shard_size - 1).min(interval.end),
            })
    })
}

/// A read that cannot be piled up (a leading deletion, once WellformedReadFilter is disabled) fails
/// the task that piles it up, so Spark reports the task, not a user error. The rest is the
/// driver's. `--shuffle` groups the reads by shard first, a stage of its own.
fn locus_task_failure(shuffle: bool, error: gatk_tools::locus_walker::LocusWalkerError) -> Thrown {
    match error {
        gatk_tools::locus_walker::LocusWalkerError::States(error) => {
            let error = gatk_engine::assembly_region_walker::WalkerError::from(error);
            task_failure_in(
                shuffle.into(),
                &format!("{}: {}", error.class(), error.message()),
            )
        }
        error => super::locus_traversal_error(error),
    }
}

/// What `SparkSharder` refuses while the RDD is built, before the tool runs, and `--shuffle` does not:
/// `first` is the place in the best dictionary and the contig of the first read or variant. With none
/// `computePartitionReadExtents` leaves nothing, so the first shard's partition index is -1 in
/// whichever task `parallelize` gave that shard. `before` is the stages and the tasks that the tool's
/// jobs ran until then.
pub(super) fn first_refusal(
    parser: &Parser,
    first: Option<(Option<usize>, &str)>,
    intervals: &[SimpleInterval],
    shard_size: i32,
    partitions: usize,
    before: (usize, usize),
) -> Result<(), Thrown> {
    // `--strict` cuts the reads a second time, by its regions, and never shuffles that.
    let shuffle = flag(parser, "shuffle");
    if shuffle && !flag(parser, "strict") {
        return Ok(());
    }
    if let Some((None, contig)) = first {
        return Err(Thrown::non_user(
            "java.lang.IllegalStateException",
            format!("Contig not found in sequence dictionary: {contig}"),
        ));
    }
    // `-L unmapped` alone leaves no shard, and so no task.
    if !shuffle && first.is_none() && !intervals.is_empty() {
        let master = scalar(parser, "spark-master").unwrap_or_else(|| "local[*]".to_string());
        let slices = master
            .strip_prefix("local[")
            .and_then(|rest| rest.split([',', ']']).next())
            .map_or(1, |threads| {
                threads
                    .parse::<usize>()
                    .unwrap_or_else(|_| std::thread::available_parallelism().map_or(1, usize::from))
            });
        let shards: usize = intervals
            .iter()
            .map(|interval| ((interval.end - interval.start) / shard_size + 1) as usize)
            .sum();
        // `ParallelCollectionRDD.slice`: the slice `i` holds `i * n / p .. (i + 1) * n / p`.
        let task = (0..slices)
            .find(|i| i * shards / slices < (i + 1) * shards / slices)
            .unwrap_or(0);
        eprintln!(
            "ERROR Executor - Exception in task {task}.0 in stage {}.0 (TID {})",
            before.0,
            before.1 + task
        );
        return Err(Thrown::non_user(
            "org.apache.spark.SparkException",
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {partitions}"
            ),
        ));
    }
    Ok(())
}

/// `IntervalUtils.compareContigs`, given a contig that its dictionary lacks.
pub(super) const NO_COMPARISON: &str =
    "Can't do comparison because Locatables' contigs not found in sequence dictionary";

/// Whether the reads' own dictionary has the contig of every interval, by which the iterator that
/// gives the empty loci too compares each locus.
pub(super) fn header_knows(header: &SamHeader, intervals: &[SimpleInterval]) -> bool {
    intervals
        .chunk_by(|a, b| a.contig == b.contig)
        .all(|same| (header.sequences.iter()).any(|sequence| sequence.name == same[0].contig))
}

/// The place of each contig in `contigs`, the best dictionary's.
fn places_of(contigs: &[SimpleInterval]) -> std::collections::HashMap<&str, usize> {
    (contigs.iter().enumerate())
        .map(|(place, contig)| (contig.contig.as_str(), place))
        .collect()
}

/// The place in `contigs`, the best dictionary's, of each contig of the reads' header.
pub(super) fn contig_places(contigs: &[SimpleInterval], header: &SamHeader) -> Vec<Option<usize>> {
    let places = places_of(contigs);
    (header.sequences.iter())
        .map(|sequence| places.get(sequence.name.as_str()).copied())
        .collect()
}

/// Whether the reads' header has the contigs of the best dictionary in the dictionary's order, so
/// that the reads come in the order of the shards.
pub(super) fn in_order(places: &[Option<usize>]) -> bool {
    places.iter().flatten().is_sorted()
}

/// The place in the best dictionary of the contig `read` is on, and its name; an unmapped one is on
/// none.
pub(super) fn place_of<'a>(
    read: &BamRecord,
    places: &[Option<usize>],
    header: &'a SamHeader,
) -> (Option<usize>, &'a str) {
    match usize::try_from(read.reference_index) {
        Ok(contig) if !gatk_engine::read::is_unmapped(read) => {
            (places[contig], &header.sequences[contig].name)
        }
        _ => (None, "null"),
    }
}

/// Whether `SparkSharder` stops at `read`: it is longer than a shard, or its contig cannot be
/// compared with a shard's.
fn is_unshardable(
    read: &BamRecord,
    places: &[Option<usize>],
    header: &SamHeader,
    shard_size: i32,
) -> bool {
    place_of(read, places, header).0.is_none()
        || read.alignment_end() - read.alignment_start + 1 > shard_size
}

/// The shards with what is over each, or a refusal met on the way.
pub(super) type Shards<'a, T> =
    Box<dyn Iterator<Item = Result<(SimpleInterval, Vec<T>), Thrown>> + 'a>;

/// A shard with what is over it so far and, for the sharder to compare it by, its contig's place in
/// the best dictionary and its padded ends.
struct PendingShard<T> {
    shard: SimpleInterval,
    place: usize,
    start: i32,
    end: i32,
    items: Vec<T>,
}

impl<T> PendingShard<T> {
    fn ends_before(&self, place: usize, start: i32) -> bool {
        (self.place, self.end) < (place, start)
    }

    fn starts_by(&self, place: usize, end: i32) -> bool {
        (self.place, self.start) <= (place, end)
    }

    /// `ShardBoundary.hashCode`, of the interval and of the padded one.
    fn hash(&self) -> i32 {
        let contig = gatk_engine::java_hash::string_hash_code(&self.shard.contig);
        let next = |hash: i32, value: i32| hash.wrapping_mul(31).wrapping_add(value);
        let interval = |start, end| next(next(start, end), contig);
        next(
            next(1, interval(self.shard.start, self.shard.end)),
            interval(self.start, self.end),
        )
    }
}

/// `shard`, on the contig at `place` that ends at `end`, padded by so much.
fn pending<T>(shard: SimpleInterval, place: usize, padding: i32, end: i32) -> PendingShard<T> {
    PendingShard {
        place,
        start: (shard.start - padding).max(1),
        end: shard.end.saturating_add(padding).min(end),
        shard,
        items: Vec::new(),
    }
}

/// The `shards`, which are in the order of `contigs`, the best dictionary's.
fn pending_shards<'a, T: 'a>(
    contigs: &'a [SimpleInterval],
    shards: impl Iterator<Item = SimpleInterval> + 'a,
    padding: i32,
) -> impl Iterator<Item = PendingShard<T>> + 'a {
    let mut place = 0;
    shards.map(move |shard| {
        // Intervals are resolved against the best dictionary, and sorted by it.
        while contigs[place].contig != shard.contig {
            place += 1;
        }
        pending(shard, place, padding, contigs[place].end)
    })
}

/// The places among the `shards` of those over an item, in the order `OverlapDetector.getOverlaps`'
/// hash set gives them.
fn shards_over<T>(
    shards: &[PendingShard<T>],
    (place, start, end): (usize, i32, i32),
) -> Vec<usize> {
    if start > end {
        return Vec::new();
    }
    let first = shards.partition_point(|shard| shard.ends_before(place, start));
    let after = shards.partition_point(|shard| shard.starts_by(place, end));
    let over: Vec<_> = (first..after).map(|at| (at, shards[at].hash())).collect();
    gatk_engine::java_hash::hash_map_order(&over).unwrap_or_else(|_| (first..after).collect())
}

/// `SparkSharder.shard` over one partition: the shards of `intervals`, which are in the order of
/// `contigs`, the best dictionary's, each with the items over it and `padding` bases on either side.
/// `at` gives the place in `contigs` of an item's contig, if it has one, and the item's ends; `name`
/// is what a refusal calls it.
///
/// A shard is let go once an item after it has come, so where the items come in another order, one
/// can find its shard gone. `shuffle` loses none: it gives the shards that have an item, as
/// `groupByKey` leaves them.
///
/// shortcut: one partition, which is what a file under the split size gets. A larger file shares its
/// shards out among its partitions, which changes what is lost, and the order of a shuffle.
pub(super) fn per_shard<'a, T: Clone + 'a>(
    contigs: &'a [SimpleInterval],
    intervals: &'a [SimpleInterval],
    (shard_size, padding): (i32, i32),
    shuffle: Option<usize>,
    mut items: impl Iterator<Item = Result<T, Thrown>> + 'a,
    at: impl Fn(&T) -> (Option<usize>, i32, i32) + 'a,
    name: impl Fn(&T) -> String + 'a,
) -> Shards<'a, T> {
    // An exception that unwinds from an item is given as a refusal, in its place after the shards
    // before it, which can have one of their own.
    let items = std::iter::from_fn(move || {
        Thrown::catch(|| {
            let item = items.next().transpose()?;
            Ok(item.map(|item| (at(&item), item)))
        })
        .transpose()
    });
    let shards = pending_shards(contigs, shards_of(intervals, shard_size), padding);
    if let Some(partitions) = shuffle {
        let shards: Vec<PendingShard<T>> = shards.collect();
        let part = |at: usize| shards[at].hash().rem_euclid(partitions as i32) as usize;
        let mut pairs = vec![Vec::new(); partitions];
        for item in items {
            let ((place, start, end), item) = match item {
                Ok(item) => item,
                Err(error) => return Box::new(std::iter::once(Err(error))),
            };
            let Some(place) = place else {
                continue;
            };
            let over = shards_over(&shards, (place, start, end));
            for at in over {
                pairs[part(at)].push((at, item.clone()));
            }
        }
        let group = |pairs| {
            gatk_tools::sv_discovery::append_only_group(pairs, |&at: &usize| shards[at].hash())
        };
        let grouped: Vec<_> = pairs.into_iter().flat_map(group).collect();
        let mut shards: Vec<_> = shards.into_iter().map(|shard| Some(shard.shard)).collect();
        return Box::new(
            grouped
                .into_iter()
                .filter_map(move |(at, items)| shards[at].take().map(|shard| Ok((shard, items)))),
        );
    }
    let (mut items, mut shards) = (items.fuse(), shards.peekable());
    let mut pending = std::collections::VecDeque::<PendingShard<T>>::new();
    Box::new(std::iter::from_fn(move || {
        for item in items.by_ref() {
            let ((place, start, end), item) = match item {
                Ok(item) => item,
                Err(error) => return Some(Err(error)),
            };
            let size = end - start + 1;
            if size > shard_size {
                return Some(Err(Thrown::non_user(
                    "org.apache.spark.SparkException",
                    format!(
                        "Max size of locatable exceeded. Max size is {shard_size}, but locatable \
                         size is {size}. Try increasing shard size and/or padding. Locatable: {}",
                        name(&item)
                    ),
                )));
            }
            if pending.is_empty() && shards.peek().is_none() {
                continue;
            }
            let Some(place) = place else {
                return Some(Err(evidence_task_failure(NO_COMPARISON)));
            };
            while let Some(shard) = shards.next_if(|shard| shard.starts_by(place, end)) {
                pending.push_back(shard);
            }
            // The shards wait in order, so those over the item are together.
            let first = pending.partition_point(|shard| shard.ends_before(place, start));
            let after = pending.partition_point(|shard| shard.starts_by(place, end));
            let after = after.max(first);
            for shard in pending.range_mut(first..after).skip(1) {
                shard.items.push(item.clone());
            }
            if first < after {
                pending[first].items.push(item);
            }
            if let Some(shard) = pending.pop_front_if(|shard| shard.ends_before(place, start)) {
                return Some(Ok((shard.shard, shard.items)));
            }
        }
        let shard = pending.pop_front().or_else(|| shards.next())?;
        Some(Ok((shard.shard, shard.items)))
    }))
}

/// [`per_shard`] of reads.
pub(super) fn reads_per_shard<'a, R: Borrow<BamRecord> + Clone + 'a>(
    contigs: &'a [SimpleInterval],
    intervals: &'a [SimpleInterval],
    sizes: (i32, i32),
    shuffle: Option<usize>,
    header: &'a SamHeader,
    reads: impl Iterator<Item = Result<R, Thrown>> + 'a,
) -> Shards<'a, R> {
    use gatk_engine::read_utils::{end, start};
    let places = contig_places(contigs, header);
    let at = move |read: &R| {
        let read = read.borrow();
        (place_of(read, &places, header).0, start(read), end(read))
    };
    let name = move |read: &R| {
        let read = read.borrow();
        let contig = &header.sequences[read.reference_index as usize].name;
        format!("{} {contig}:{}-{}", read.read_name, start(read), end(read))
    };
    per_shard(contigs, intervals, sizes, shuffle, reads, at, name)
}

/// A shard and its reads, or `None` for all there are.
type LocusShard = (SimpleInterval, Option<Vec<BamRecord>>);

/// The shards of a tool that piles up `records`: all of these give the same loci as a shard's own
/// where they come in the shards' order.
fn locus_shards(
    contigs: &[SimpleInterval],
    intervals: &[SimpleInterval],
    shard_size: i32,
    header: &SamHeader,
    records: &[BamRecord],
    shuffle: bool,
) -> Result<Vec<LocusShard>, Thrown> {
    let all = !shuffle && in_order(&contig_places(contigs, header));
    let records = records.iter().map(Ok);
    reads_per_shard(
        contigs,
        intervals,
        (shard_size, 0),
        shuffle.then_some(1),
        header,
        records,
    )
    .map(|shard| {
        let (shard, reads) = shard?;
        Ok((shard, (!all).then(|| reads.into_iter().cloned().collect())))
    })
    .collect()
}

/// `CalcMetadataSpark.runTool`: every read, with no read filter, into one statistics block per
/// partition Disq cut.
pub fn calc_metadata_spark(parser: &Parser) -> Outcome {
    use gatk_tools::read_metadata::{MetadataArguments, MetadataBuilder};
    let SparkStart {
        source,
        header,
        intervals,
        ..
    } = spark_startup(parser, "CalcMetadataSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    // `new ReadMetadata(emptySet(), header, 10000, getUnfilteredReads(), new SVReadFilter(...))`:
    // one statistics block per partition Disq cut, a partition at a time.
    let reads = disq_reads(parser, &source, &intervals)?;
    let mut builder = MetadataBuilder::new(&header, MetadataArguments::default(), Vec::new());
    add_disq_partitions(&mut builder, &reads)?;
    let metadata = builder.finish().map_err(sv_metadata_failure)?;
    let bytes = if flag(parser, "write-as-binary") {
        metadata.flushed_binary()
    } else {
        metadata.text().into_bytes()
    };
    std::fs::write(&output, bytes).map_err(|error| {
        Thrown::user(format!(
            "Couldn't write file {output} because Could not create file at path:{output} due to \
             {output} ({})",
            java_io_reason(&error)
        ))
    })?;
    Ok(None)
}

/// `ExtractSVEvidenceSpark`: the metadata and the high-coverage regions first, whatever becomes of
/// the classification, then the evidence as a text file directory.
pub fn extract_sv_evidence_spark(parser: &Parser) -> Outcome {
    use gatk_tools::read_metadata::{fold_partition, MetadataArguments, ReadPartitions};
    let SparkStart {
        source,
        header,
        intervals,
        ..
    } = spark_startup(parser, "ExtractSVEvidenceSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let arguments_read = sv_evidence::EvidenceArguments {
        metadata: MetadataArguments {
            min_evidence_mapq: number_or(parser, "min-evidence-mapq", 20),
            min_evidence_match_length: i64::from(number_or(
                parser,
                "min-evidence-match-length",
                45,
            )),
            allowed_short_fragment_overhang: number_or(
                parser,
                "allowed-short-fragment-overhang",
                10,
            ),
            max_tracked_fragment_length: number_or(parser, "max-tracked-fragment-length", 2000),
        },
        high_depth_coverage_peak_factor: number_or(parser, "high-depth-coverage-peak-factor", 7),
        high_depth_coverage_factor: number_or(parser, "high-depth-coverage-factor", 3),
    };
    if header.attributes.get("SO") != Some("coordinate") {
        return Err(Thrown::non_user(
            "java.lang.IllegalStateException",
            "The reads must be coordinate sorted.",
        ));
    }
    // `getUnfilteredReads`, a partition at a time at each of the three stages.
    let reads = disq_reads(parser, &source, &intervals)?;
    let refused = reads_traversal_error;
    let metadata = sv_partitioned_metadata(parser, &header, &reads, &arguments_read.metadata)?;
    let write_text = |path: &str, text: String| {
        std::fs::write(path, text).map_err(|error| {
            Thrown::user(format!(
                "Couldn't write file {path} because Could not create file at path:{path} due to \
                 {path} ({})",
                java_io_reason(&error)
            ))
        })
    };
    if let Some(path) = argument(parser, "read-metadata") {
        write_text(&path, metadata.text())?;
    }
    let lengths: Vec<i32> = header
        .sequences
        .iter()
        .map(|sequence| sequence.length)
        .collect();
    let mut finder = sv_evidence::CoverageFinder::new(&metadata, &lengths, &arguments_read);
    for number in 0..reads.count() {
        fold_partition(&reads, number, |records| finder.add_partition(records)).map_err(refused)?;
    }
    let ignored = finder.finish();
    if let Some(path) = argument(parser, "high-coverage-intervals") {
        write_text(&path, sv_evidence::high_coverage_bed(&ignored, &metadata))?;
    }
    // `saveAsTextFile`: a file per partition, an empty one included.
    let directory = std::path::Path::new(&output);
    let failed = |error| Thrown::non_user(PORT_FAILURE, format!("{output}: {error}"));
    std::fs::create_dir_all(directory).map_err(failed)?;
    for number in 0..reads.count() {
        let lines = fold_partition(&reads, number, |records| {
            sv_evidence::classify(records, &metadata, &ignored, &arguments_read.metadata)
        })
        .map_err(refused)?
        .map_err(|message| evidence_task_failure(&message))?;
        let mut text = String::new();
        for line in lines {
            text.push_str(&line);
            text.push('\n');
        }
        std::fs::write(directory.join(format!("part-{number:05}")), &text).map_err(failed)?;
    }
    std::fs::write(directory.join("_SUCCESS"), b"").map_err(failed)?;
    Ok(None)
}

/// `FindBreakpointEvidenceSparkArgumentCollection.validate`, and the arguments it validated.
fn breakpoint_arguments(parser: &Parser) -> Result<sv_breakpoints::Arguments, Thrown> {
    use gatk_tools::read_metadata::MetadataArguments;
    let int = |name: &str, default: i32| number_or(parser, name, default);
    let double = |name: &str, default: f64| {
        scalar(parser, name)
            .and_then(|text| text.parse().ok())
            .unwrap_or(default)
    };
    let refused = |field: &str, value: String| {
        Thrown::non_user(
            "java.lang.IllegalArgumentException",
            format!("invalid value provided to {field}: {value}"),
        )
    };
    for (name, field, default, least) in [
        ("k-size", "kSize", 51, 1),
        ("kmer-max-dust-score", "maxDUSTScore", 49, 1),
        ("min-evidence-mapq", "minEvidenceMapQ", 20, 0),
        ("min-evidence-match-length", "minEvidenceMatchLength", 45, 1),
        (
            "allowed-short-fragment-overhang",
            "allowedShortFragmentOverhang",
            10,
            0,
        ),
        (
            "max-tracked-fragment-length",
            "maxTrackedFragmentLength",
            2000,
            1,
        ),
        (
            "high-depth-coverage-peak-factor",
            "highDepthCoveragePeakFactor",
            7,
            1,
        ),
    ] {
        let value = int(name, default);
        if value < least {
            return Err(refused(field, value.to_string()));
        }
    }
    let min_weight = double("min-evidence-coverage-ratio", 15.0 / 42.855164);
    let min_coherent = double("min-coherent-evidence-coverage-ratio", 7.0 / 42.855164);
    if min_weight.is_nan() || min_weight <= 0.0 {
        return Err(refused(
            "minEvidenceWeightPerCoverage",
            gatk_engine::tsv_table::java_double_to_string(min_weight),
        ));
    }
    if min_coherent.is_nan() || min_coherent <= 0.0 {
        return Err(refused(
            "minCoherentEvidenceWeightPerCoverage",
            gatk_engine::tsv_table::java_double_to_string(min_coherent),
        ));
    }
    for (name, field, default, least) in [
        ("min-kmers-per-interval", "minKmersPerInterval", 5, 1),
        ("cleaner-max-intervals", "cleanerMaxIntervals", 3, 1),
        ("cleaner-min-kmer-count", "cleanerMinKmerCount", 4, 1),
        ("cleaner-max-copy-number", "cleanerMaxCopyNumber", 4, 1),
        (
            "assembly-to-mapped-size-ratio-guess",
            "assemblyToMappedSizeRatioGuess",
            7,
            1,
        ),
        ("max-fastq-size", "maxFASTQSize", 3_000_000, 1),
        (
            "exclusion-interval-padding",
            "exclusionIntervalPadding",
            0,
            0,
        ),
        ("external-evidence-weight", "externalEvidenceWeight", 10, 1),
        (
            "external-evidence-uncertainty",
            "externalEvidenceUncertainty",
            150,
            1,
        ),
    ] {
        let value = int(name, default);
        if value < least {
            return Err(refused(field, value.to_string()));
        }
    }
    let order = scalar(parser, "assembled-contigs-output-order")
        .unwrap_or_else(|| "coordinate".to_string());
    if order != "coordinate" && order != "queryname" {
        return Err(Thrown::user(format!(
            "We currently support only coordinate or query name sort order for assembly alignment \
             SAM output. User provided sort order: {order}"
        )));
    }
    Ok(sv_breakpoints::Arguments {
        evidence: sv_evidence::EvidenceArguments {
            metadata: MetadataArguments {
                min_evidence_mapq: int("min-evidence-mapq", 20),
                min_evidence_match_length: i64::from(int("min-evidence-match-length", 45)),
                allowed_short_fragment_overhang: int("allowed-short-fragment-overhang", 10),
                max_tracked_fragment_length: int("max-tracked-fragment-length", 2000),
            },
            high_depth_coverage_peak_factor: int("high-depth-coverage-peak-factor", 7),
            high_depth_coverage_factor: int("high-depth-coverage-factor", 3),
        },
        k_size: int("k-size", 51),
        max_dust_score: int("kmer-max-dust-score", 49),
        min_evidence_weight_per_coverage: min_weight,
        min_coherent_evidence_weight_per_coverage: min_coherent,
        min_kmers_per_interval: int("min-kmers-per-interval", 5),
        cleaner_max_intervals: int("cleaner-max-intervals", 3),
        cleaner_min_kmer_count: int("cleaner-min-kmer-count", 4),
        cleaner_max_copy_number: int("cleaner-max-copy-number", 4),
        assembly_to_mapped_size_ratio_guess: int("assembly-to-mapped-size-ratio-guess", 7),
        max_fastq_size: int("max-fastq-size", 3_000_000),
        exclusion_interval_padding: int("exclusion-interval-padding", 0),
        include_mapping_location: flag(parser, "include-mapping-location"),
        interval_only_assembly: flag(parser, "interval-only-assembly"),
        adapter_sequence: argument(parser, "adapter-sequence"),
        write_gfas: flag(parser, "write-gfas"),
        pop_variant_bubbles: flag(parser, "pop-variant-bubbles"),
        remove_shadowed_contigs: flag(parser, "remove-shadowed-contigs"),
        expand_assembly_graph: flag(parser, "expand-assembly-graph"),
        z_dropoff: int("z-dropoff", 20),
        aligner_index_image: argument(parser, "aligner-index-image"),
        evidence_dir: argument(parser, "breakpoint-evidence-dir"),
        unfiltered_evidence_dir: argument(parser, "unfiltered-breakpoint-evidence-dir"),
        interval_file: argument(parser, "breakpoint-intervals"),
        qnames_mapped_file: argument(parser, "qname-intervals-mapped"),
        kmer_file: argument(parser, "kmer-intervals"),
        qnames_assembly_file: argument(parser, "qname-intervals-for-assembly"),
        fastq_dir: argument(parser, "fastq-dir"),
        target_link_file: argument(parser, "target-link-file"),
        exclusion_intervals_file: argument(parser, "exclusion-intervals"),
        kmers_to_ignore_file: argument(parser, "kmers-to-ignore"),
    })
}

/// How a stage of the assembly stops, in the runner's words.
fn breakpoint_failure(failure: sv_breakpoints::Failure) -> Thrown {
    use sv_breakpoints::Failure;
    match failure {
        Failure::Thrown { class, message } => Thrown::non_user(class, message),
        Failure::Task(message) => evidence_task_failure(&message),
        Failure::User(message) => Thrown::user(message),
        Failure::Create { path, error } => Thrown::user(format!(
            "Couldn't write file {path} because Could not create file at path:{path} due to \
             {path} ({})",
            java_io_reason(&error)
        )),
        Failure::CreateInTask { path, error } => evidence_task_failure(&format!(
            "org.broadinstitute.hellbender.exceptions.UserException$CouldNotCreateOutputFile: \
             Could not create file at path:{path} due to {path} ({})",
            java_io_reason(&error)
        )),
        Failure::Read { path, error } => Thrown::user(format!(
            "Couldn't read file {path}. Error was: {path} ({})",
            java_io_reason(&error)
        )),
        Failure::Limitation(message) => Thrown::non_user(
            PORT_LIMITATION,
            format!("{message} This message is the port's own and not GATK's."),
        ),
        Failure::Port(message) => Thrown::non_user(PORT_FAILURE, message),
    }
}

/// `readExternalEvidence`: each feature to the partition its start falls in, and the far end of a
/// long one to the partition its own start falls in.
fn external_evidence(
    parser: &Parser,
    metadata: &gatk_tools::read_metadata::ReadMetadata,
) -> Result<Vec<Vec<sv_evidence::Evidence>>, Thrown> {
    use sv_evidence::{fixed_width, Evidence, EvidenceKind, SvInterval};
    let partitions = metadata.partitions.len();
    let mut evidence: Vec<Vec<Evidence>> = vec![Vec::new(); partitions];
    let Some(path) =
        argument(parser, "external-evidence").or_else(|| argument(parser, "cnv-calls"))
    else {
        return Ok(evidence);
    };
    let weight = number_or(parser, "external-evidence-weight", 10);
    let uncertainty = number_or(parser, "external-evidence-uncertainty", 150);
    let external = |location: SvInterval| Evidence {
        location,
        weight,
        validated: false,
        kind: EvidenceKind::External,
        distal: None,
    };
    let mut boundaries: Vec<(i32, i32)> = metadata
        .partitions
        .iter()
        .map(|bounds| (bounds.first_contig, bounds.first_start))
        .collect();
    boundaries.push((i32::MAX, i32::MAX));
    if boundaries.windows(2).any(|pair| pair[0] > pair[1]) {
        return Err(Thrown::non_user(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            "Partition boundaries are not coordinate sorted.",
        ));
    }
    let (codec, text) = open_feature_input(&path)?;
    let mut previous = (0, 0);
    let mut partition = 0;
    for (feature, _) in gatk_tools::feature_codec::features(&text, codec) {
        let Some(&contig) = metadata.contig_ids.get(&feature.contig) else {
            return Err(Thrown::user(format!(
                "{path} contains a contig name not present in the BAM header: {}",
                feature.contig
            )));
        };
        let (start, end) = (feature.start, feature.end);
        if previous > (contig, start) {
            return Err(Thrown::user(format!(
                "Features in {path} are not coordinate sorted."
            )));
        }
        previous = (contig, start);
        while (contig, start) >= boundaries[partition + 1] {
            partition += 1;
        }
        if end - start <= uncertainty.wrapping_mul(2) {
            evidence[partition].push(external(SvInterval { contig, start, end }));
        } else {
            evidence[partition].push(external(fixed_width(contig, start, uncertainty)));
            let far = fixed_width(contig, end, uncertainty);
            let location = (far.contig, far.start);
            let far_partition = if location >= boundaries[partition + 1] {
                // `Arrays.binarySearch`, whose hit on equal boundaries is the one its halving meets.
                let (mut low, mut high) = (0i32, boundaries.len() as i32 - 1);
                let mut found = None;
                while low <= high {
                    let middle = (low + high) >> 1;
                    match boundaries[middle as usize].cmp(&location) {
                        std::cmp::Ordering::Less => low = middle + 1,
                        std::cmp::Ordering::Greater => high = middle - 1,
                        std::cmp::Ordering::Equal => {
                            found = Some(middle);
                            break;
                        }
                    }
                }
                match found {
                    Some(index) => index as usize,
                    None if low > 0 => low as usize - 1,
                    None => 0,
                }
            } else {
                partition
            };
            evidence[far_partition].push(external(far));
        }
    }
    Ok(evidence)
}

/// `getUnfilteredReads`, as Disq cut it: what each partition's iterator returns.
struct DisqReads<'a> {
    source: &'a ReadsDataSource,
    chunks: Vec<Option<gatk_engine::reads::Chunk>>,
    intervals: &'a [gatk_engine::interval::SimpleInterval],
}

impl gatk_tools::read_metadata::ReadPartitions for DisqReads<'_> {
    fn count(&self) -> usize {
        self.chunks.len()
    }

    fn reads(
        &self,
        partition: usize,
    ) -> Result<gatk_tools::read_metadata::PartitionReads<'_>, ReadsError> {
        Ok(Box::new(self.iter(partition, |records| records)?))
    }
}

impl<'a> DisqReads<'a> {
    /// A partition's reads as they are read, by `read`.
    fn iter<T: 'a, R: Iterator<Item = Result<T, ReadsError>> + 'a>(
        &self,
        partition: usize,
        read: impl Fn(Records<'a>) -> R + 'a,
    ) -> Result<impl Iterator<Item = Result<T, ReadsError>> + 'a, ReadsError> {
        let source = self.source;
        let unmapped = source.traverses_unmapped();
        let (mut mapped, mut tail) = (None, None);
        if let Some(chunk) = &self.chunks[partition] {
            // With traversal parameters, `-L unmapped` alone queries no mapped reads at all.
            if !self.intervals.is_empty() || (unmapped && source.scans()) {
                mapped = Some(source.query_within_iter(self.intervals, chunk.start, chunk.end)?);
            } else if !unmapped {
                mapped = Some(source.read_chunk_iter(chunk));
            }
            // The unplaced reads, whole, go to the one partition whose span holds the index's last
            // linear bin; a file with no such bin gives none to any partition.
            tail = source
                .start_of_last_linear_bin()?
                .filter(|last| unmapped && (chunk.start..chunk.end).contains(last));
        }
        let mapped = mapped.map(&read);
        // The tail is opened once the mapped reads have run out, whose refusals come first.
        let tail = tail.into_iter().flat_map(move |_| {
            let (reads, refusal) = match source.query_unmapped_iter() {
                Ok(reads) => (Some(read(reads)), None),
                Err(error) => (None, Some(Err(error))),
            };
            reads.into_iter().flatten().chain(refusal)
        });
        Ok(mapped.into_iter().flatten().chain(tail))
    }
}

/// `putReadsWithTheSameNameInTheSamePartition`, which `getReads` runs over reads grouped by name: a
/// job of its own, that reads up to the second name.
// shortcut: of the first partition alone; look at the others' when one is known to be cut there.
fn first_name(source: &ReadsDataSource, intervals: &[SimpleInterval]) -> Result<(), Thrown> {
    let attributes = &source.header().attributes;
    if attributes.get("SO") != Some("queryname") && attributes.get("GO") != Some("query") {
        return Ok(());
    }
    let every = |_: &BamRecord| true;
    let reads =
        gatk_tools::read_walker::traverse_with_ordered_tags(source, intervals, true, &every);
    let mut first = None;
    for read in reads.map_err(reads_traversal_error)? {
        let name = read.map_err(reads_traversal_error)?.read_name;
        if first.get_or_insert_with(|| name.clone()) != &name {
            break;
        }
    }
    Ok(())
}

/// `--bam-partition-size`, a `long` until `ReadsSparkSource` narrows it, and `--use-nio`, cut by
/// Disq. What the port cannot follow it through is refused here.
fn disq_reads<'a>(
    parser: &Parser,
    source: &'a ReadsDataSource,
    intervals: &'a [gatk_engine::interval::SimpleInterval],
) -> Result<DisqReads<'a>, Thrown> {
    use gatk_engine::reads::DisqSplitError;
    let size = scalar(parser, "bam-partition-size")
        .and_then(|text| text.parse::<i64>().ok())
        .unwrap_or(0);
    let chunks = source
        .disq_partitions(size as i32, flag(parser, "use-nio"))
        .map_err(|error| match error {
            DisqSplitError::Reads(error) => reads_traversal_error(error),
            DisqSplitError::Sbi(message) => {
                Thrown::non_user("htsjdk.samtools.SAMFormatException", message)
            }
            DisqSplitError::NotABlock(address) => Thrown::non_user(
                PORT_LIMITATION,
                format!(
                    "Disq's block guesser accepted bytes at {address} that are not a BGZF block, \
                     and this port does not read a file as if they were. This message is the \
                     port's own and not GATK's."
                ),
            ),
        })?;
    Ok(DisqReads {
        source,
        chunks,
        intervals,
    })
}

/// `gatherEvidenceAndWriteContigSamFile`, with the SAM file written if there is somewhere to write
/// it. `getUnfilteredReads` is what it says: the tool filters reads itself.
fn gather_breakpoints(
    parser: &Parser,
    source: &ReadsDataSource,
    header: &SamHeader,
    intervals: &[gatk_engine::interval::SimpleInterval],
    arguments_read: &sv_breakpoints::Arguments,
    output: Option<&str>,
) -> Result<
    (
        gatk_tools::read_metadata::ReadMetadata,
        sv_breakpoints::Results,
    ),
    Thrown,
> {
    if header.attributes.get("SO") != Some("coordinate") {
        return Err(Thrown::non_user(
            "java.lang.IllegalStateException",
            "The reads must be coordinate sorted.",
        ));
    }
    let reads = disq_reads(parser, source, intervals)?;
    let scan = &arguments_read.evidence;
    let metadata = sv_partitioned_metadata(parser, header, &reads, &scan.metadata)?;
    let write_text = |path: &str, text: String| {
        std::fs::write(path, text).map_err(|error| {
            Thrown::user(format!(
                "Couldn't write file {path} because Could not create file at path:{path} due to \
                 {path} ({})",
                java_io_reason(&error)
            ))
        })
    };
    if let Some(path) = argument(parser, "read-metadata") {
        write_text(&path, metadata.text())?;
    }
    let external = external_evidence(parser, &metadata)?;
    let lengths: Vec<i32> = header
        .sequences
        .iter()
        .map(|sequence| sequence.length)
        .collect();
    let mut finder = sv_evidence::CoverageFinder::new(&metadata, &lengths, scan);
    for partition in 0..reads.chunks.len() {
        gatk_tools::read_metadata::fold_partition(&reads, partition, |records| {
            finder.add_partition(records);
        })
        .map_err(reads_traversal_error)?;
    }
    let ignored = finder.finish();
    if let Some(path) = argument(parser, "high-coverage-intervals") {
        write_text(&path, sv_evidence::high_coverage_bed(&ignored, &metadata))?;
    }
    let results = sv_breakpoints::gather(
        &reads,
        arguments_read,
        &metadata,
        header,
        external,
        &ignored,
    )
    .map_err(breakpoint_failure)?;
    if !results.finished {
        return Ok((metadata, results));
    }
    if let Some(output) = output {
        write_contig_alignments(parser, header, &results, output)?;
    }
    Ok((metadata, results))
}

/// `AlignedAssemblyOrExcuse.writeAssemblySAMFile`.
fn write_contig_alignments(
    parser: &Parser,
    header: &SamHeader,
    results: &sv_breakpoints::Results,
    output: &str,
) -> Result<(), Thrown> {
    let sample = sv_sample_id(header)?;
    let order = scalar(parser, "assembled-contigs-output-order")
        .unwrap_or_else(|| "coordinate".to_string());
    let mut group = htsjdk_bam::header::ReadGroup::new(sv_breakpoints::CONTIG_READ_GROUP);
    group.attributes.set("SM", &sample);
    let mut clean = SamHeader {
        sequences: header.sequences.clone(),
        read_groups: vec![group],
        ..SamHeader::default()
    };
    clean.set_sort_order(&order);
    let names: Vec<String> = header
        .sequences
        .iter()
        .map(|sequence| sequence.name.clone())
        .collect();
    let mut records =
        sv_breakpoints::contig_records(&results.assemblies, &names).map_err(breakpoint_failure)?;
    if order == "coordinate" {
        records.sort_by(htsjdk_bam::coordinate::compare);
    } else {
        records.sort_by(htsjdk_bam::query_name::compare);
    }
    let failed = |error: String| Thrown::non_user(PORT_FAILURE, format!("{output}: {error}"));
    if !output.ends_with(".sam") {
        let (level, deflater) = output_compression(parser);
        let (bytes, index) = gatk_tools::sam_output::write_records_with(
            &clean,
            &records,
            order == "coordinate" && output.ends_with(".bam"),
            level,
            deflater,
        )
        .map_err(|error| failed(format!("{error}")))?;
        std::fs::write(output, bytes).map_err(|error| failed(error.to_string()))?;
        if let Some(index) = index {
            let companion = format!("{}.bai", output.strip_suffix(".bam").unwrap_or(output));
            std::fs::write(companion, index).map_err(|error| failed(error.to_string()))?;
        }
    } else {
        let text = htsjdk_bam::sam_file::write_sam(&clean, &records)
            .ok_or_else(|| failed("a record the SAM text cannot hold".to_string()))?;
        std::fs::write(output, text).map_err(|error| failed(error.to_string()))?;
    }
    Ok(())
}

/// `FindBreakpointEvidenceSpark`.
pub fn find_breakpoint_evidence_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        ..
    } = spark_startup(parser, "FindBreakpointEvidenceSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    if !(output.ends_with(".bam") || output.ends_with(".sam")) {
        return Err(Thrown::user(format!(
            "Output assembly alignments does not end with \".bam\" or \".sam\": {output}"
        )));
    }
    let arguments_read = breakpoint_arguments(parser)?;
    gather_breakpoints(
        parser,
        &source,
        &header,
        &intervals,
        &arguments_read,
        Some(&output),
    )?;
    Ok(None)
}

/// `StructuralVariationDiscoveryPipelineSpark`.
pub fn structural_variation_discovery_pipeline_spark(parser: &Parser) -> Outcome {
    use gatk_tools::sv_discovery;
    let tool = "StructuralVariationDiscoveryPipelineSpark";
    let SparkStart {
        source,
        header,
        intervals,
        ..
    } = spark_startup(parser, tool)?;
    let variants_dir = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let contigs = argument(parser, "contig-sam-file").ok_or_else(|| {
        Thrown::command_line(
            "Argument contig-sam-file was missing: Argument 'contig-sam-file' is required",
        )
    })?;
    let arguments_read = breakpoint_arguments(parser)?;
    validate_discover_stage(parser)?;
    let cnv_path = argument(parser, "cnv-calls");
    if argument(parser, "external-evidence").is_some() && cnv_path.is_some() {
        return Err(Thrown::non_user(
            "java.lang.IllegalStateException",
            "Please only specify one of externalEvidenceFile or cnvCallsFile",
        ));
    }
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let (metadata, results) = gather_breakpoints(
        parser,
        &source,
        &header,
        &intervals,
        &arguments_read,
        Some(&contigs),
    )?;
    if results.assemblies.is_empty() {
        return Ok(None);
    }
    let names: Vec<String> = header
        .sequences
        .iter()
        .map(|sequence| sequence.name.clone())
        .collect();
    let raw =
        sv_breakpoints::contig_records(&results.assemblies, &names).map_err(breakpoint_failure)?;
    // `filterAndConvertToAlignedContigViaSAM`, a contig's mapped lines together.
    let mut parsed: Vec<Vec<BamRecord>> = Vec::new();
    let mut held: Option<&str> = None;
    for record in &raw {
        if held != Some(record.read_name.as_str()) {
            held = Some(record.read_name.as_str());
            parsed.push(Vec::new());
        }
        if record.flags & 0x104 == 0 {
            parsed.last_mut().expect("just pushed").push(record.clone());
        }
    }
    parsed.retain(|lines| !lines.is_empty());
    if parsed.is_empty() {
        return Ok(None);
    }

    // `getSvDiscoveryInputData`.
    let sample = sv_sample_id(&header)?;
    let cnv_calls = match &cnv_path {
        Some(path) => Some(load_cnv_calls(path, &header, &sample)?),
        None => None,
    };
    if !std::path::Path::new(&variants_dir).exists() {
        std::fs::create_dir(&variants_dir).map_err(|error| {
            Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!(
                    "Failed to create output directory {variants_dir} though it does not yet \
                     exist: {variants_dir}: {}",
                    java_io_reason(&error)
                ),
            )
        })?;
    }
    let prefix = format!(
        "{variants_dir}{}{sample}_",
        if variants_dir.ends_with('/') { "" } else { "/" }
    );
    let canonical = sv_canonical_chromosomes(argument(parser, "cross-contigs-to-ignore"), &header)?;
    let mut reference = SparkReference::open(&reference_path)?;

    // `discoverVariantsFromChimeras`, whose order the links are used up in.
    let adjacencies = sv_discovery::adjacencies_of_contigs(&parsed, &header)
        .map_err(|message| evidence_task_failure(&message))?;
    check_sv_truth(parser, &header, |padding| {
        adjacencies.check_padded_breakpoints(padding)
    })?;
    let variants = adjacencies
        .unsorted_variants(&header, &mut reference, cnv_calls.as_deref())
        .map_err(|message| evidence_task_failure(&message))?;

    // `processEvidenceTargetLinks`.
    let annotated = sv_breakpoints::annotate_with_links(
        variants,
        &results.links,
        &metadata,
        &header,
        &mut reference,
        number_or(parser, "imprecise-variant-evidence-threshold", 7),
        number_or(parser, "max-callable-imprecise-deletion-size", 15000),
    )
    .map_err(breakpoint_failure)?;
    write_sv_vcf(
        parser,
        tool,
        &header,
        &sv_discovery::assembly::sorted(&annotated, &header),
        &format!("{prefix}inv_del_ins.vcf"),
    )?;

    // `experimentalInterpretation`, whose `if (expInterpret != null)` asks of a `Boolean` that
    // defaults to false: the flag is parsed and printed, and changes nothing.
    sv_assembly_interpretation(
        parser,
        tool,
        &header,
        &raw,
        &format!("{prefix}experimentalInterpretation_"),
        &canonical,
        cnv_calls.as_deref(),
        &mut reference,
        true,
        // The assemblies come from `parallelize`, taken here as one partition.
        1,
    )?;
    Ok(None)
}

/// `readCrossContigsToIgnoreFile`.
fn cross_contigs_to_ignore(parser: &Parser, header: &SamHeader) -> Result<Vec<i32>, Thrown> {
    let mut ignored_contigs = Vec::new();
    if let Some(path) = argument(parser, "cross-contigs-to-ignore") {
        let text = gatk_tools::text_input::open_file(&path).map_err(|error| {
            Thrown::user(format!(
                "Couldn't read file {path}. Error was: {path} ({})",
                java_io_reason(&error)
            ))
        })?;
        for line in text.lines() {
            match header
                .sequences
                .iter()
                .position(|sequence| sequence.name == line)
            {
                Some(contig) => ignored_contigs.push(contig as i32),
                None => {
                    return Err(Thrown::user(format!(
                        "crossContigToIgnoreFile contains an unrecognized contig name: {line}"
                    )))
                }
            }
        }
    }
    Ok(ignored_contigs)
}

fn sv_metadata_failure(failure: gatk_tools::read_metadata::MetadataFailure) -> Thrown {
    use gatk_tools::read_metadata::MetadataFailure;
    match failure {
        MetadataFailure::Unpaired => evidence_task_failure(
            "java.lang.IllegalStateException: Cannot get mate information for an unpaired read",
        ),
        MetadataFailure::NegativeTrackedLength => evidence_task_failure(
            "java.lang.IllegalArgumentException: maxTrackedValue must be non-negative",
        ),
        MetadataFailure::NoReads => Thrown::non_user("java.lang.ArithmeticException", "/ by zero"),
        MetadataFailure::Order(error) => Thrown::user(format!("{error}")),
    }
}

/// Every partition into `builder`, its reads taken as they come. A read refused anywhere in a
/// partition comes ahead of what the partition's statistics refuse.
fn add_disq_partitions(
    builder: &mut gatk_tools::read_metadata::MetadataBuilder,
    reads: &DisqReads<'_>,
) -> Result<(), Thrown> {
    let refused = reads_traversal_error;
    for partition in 0..reads.chunks.len() {
        let mut failure = None;
        let mut records = reads
            .iter(partition, |records| records.lean(NO_BASES))
            .map_err(refused)?
            .map_while(|record| record.map_err(|error| failure = Some(refused(error))).ok());
        let added = builder.add_partition(&mut records);
        records.by_ref().for_each(drop);
        drop(records);
        if let Some(thrown) = failure {
            return Err(thrown);
        }
        added.map_err(sv_metadata_failure)?;
    }
    Ok(())
}

/// `buildMetadata`, over as many partitions as Disq cut.
fn sv_partitioned_metadata(
    parser: &Parser,
    header: &SamHeader,
    reads: &DisqReads<'_>,
    arguments_read: &gatk_tools::read_metadata::MetadataArguments,
) -> Result<gatk_tools::read_metadata::ReadMetadata, Thrown> {
    use gatk_tools::read_metadata::MetadataBuilder;
    let ignored_contigs = cross_contigs_to_ignore(parser, header)?;
    let mut builder = MetadataBuilder::new(header, *arguments_read, ignored_contigs);
    add_disq_partitions(&mut builder, reads)?;
    builder.finish().map_err(sv_metadata_failure)
}

/// A failure of a task, which the log names once the run ends by it: one that was only read ahead of
/// what ended it is not in there, whatever the threads.
pub(super) fn evidence_task_failure(message: &str) -> Thrown {
    task_failure_in(0, message)
}

/// [`evidence_task_failure`] past the tool's first shuffles: `stage` is how many ran before, of one
/// task each, which is also the number of the task.
/// shortcut: a stage of several tasks counts as one, until a comparison reads the number there.
fn task_failure_in(stage: u32, message: &str) -> Thrown {
    Thrown::non_user(
        "org.apache.spark.SparkException",
        format!("{TASK_FAILED}{stage}{ONCE}{message}"),
    )
}

/// What a job whose task threw starts its message with, around the stage and over the exception's
/// class and message.
const TASK_FAILED: &str = "Job aborted due to stage failure: Task 0 in stage ";
const ONCE: &str = ".0 failed 1 times: ";

/// The stage and the cause of what [`task_failure_in`] made.
fn failed_stage(thrown: &Thrown) -> Option<(&str, &str)> {
    let message = thrown.message.as_deref()?;
    message.strip_prefix(TASK_FAILED)?.split_once(ONCE)
}

/// The executor's line for what ends the run, if that is a task's failure.
pub(crate) fn log_task_failure(thrown: &Thrown) {
    if let Some((stage, _)) = failed_stage(thrown) {
        eprintln!("ERROR Executor - Exception in task 0.0 in stage {stage}.0 (TID {stage})");
    }
}

/// What the driver throws over an exception of a task.
pub(super) fn task_failed(cause: Thrown) -> Thrown {
    // `Throwable.toString`.
    let message = cause.message.map(|message| format!(": {message}"));
    evidence_task_failure(&format!(
        "{}{}",
        cause.exception,
        message.unwrap_or_default()
    ))
}

/// [`task_failed`] over what a task was refused as it read the reads; a decode's own refusal is that
/// already.
pub(super) fn reads_traversal_error(error: ReadsError) -> Thrown {
    let cause = match error {
        // Disq's query, over a file that lacks a contig the intervals name.
        ReadsError::ContigNotInDictionary(contig) => Thrown::non_user(
            "java.lang.IllegalArgumentException",
            format!("Contig {contig} not present in reads sequence dictionary"),
        ),
        error => super::reads_traversal_error(error),
    };
    reads_input::take_decode_refusal().unwrap_or_else(|| task_failed(cause))
}

/// `SparkHadoopWriter.write` over a failure of its job: the task's exception stays in the log.
pub(super) fn write_job(thrown: Thrown) -> Thrown {
    // A decode's own refusal is what the run would end with otherwise.
    let thrown = reads_input::take_decode_refusal().unwrap_or(thrown);
    let Some((_, cause)) = failed_stage(&thrown) else {
        return thrown;
    };
    log_task_failure(&thrown);
    job_aborted(cause)
}

/// [`write_job`] over what was thrown as the writer pulled what it writes: the writer logs it, and
/// only then the executor.
pub(super) fn failed_as_written(cause: Thrown) -> Thrown {
    let failed = task_failed(cause);
    if let Some((_, cause)) = failed_stage(&failed) {
        eprintln!("{cause}");
    }
    write_job(failed)
}

/// What the driver throws over a failure in the job that writes, `cause` staying in the log.
pub(super) fn job_aborted(cause: &str) -> Thrown {
    eprintln!("ERROR Utils - Aborting task\n{cause}");
    Thrown::non_user("org.apache.spark.SparkException", "Job aborted.")
}

/// Whether a Spark `WARN` is printed, at `SparkCommandLineArgumentCollection.getSparkVerbosity`.
fn spark_logs_warnings(parser: &Parser) -> bool {
    let level = scalar(parser, "spark-verbosity").or_else(|| argument(parser, "verbosity"));
    let level = level.unwrap_or_default();
    !matches!(level.to_uppercase().as_str(), "ERROR" | "FATAL" | "OFF")
}

/// The partitions the first input is read in, whatever its format, which every shuffle after it
/// keeps.
pub(super) fn input_splits(parser: &Parser) -> usize {
    let inputs = arguments(parser, "input");
    inputs.first().map_or(1, |input| splits_of(parser, input))
}

fn splits_of(parser: &Parser, input: &str) -> usize {
    let length = std::fs::metadata(input).map_or(0, |file| file.len());
    let size = scalar(parser, "bam-partition-size").and_then(|text| text.parse::<i64>().ok());
    let nio = flag(parser, "use-nio");
    gatk_engine::reads::disq_path_splits(length as i64, size.unwrap_or(0) as i32, nio)
        .len()
        .max(1)
}

/// A task's failure in an assembly tool, whose contig alignments are a cached RDD: the block
/// manager logs what stopped that one first, under the number the tool's RDDs have reached. `stage`
/// is where the tool's jobs are by then.
fn assembly_task_failure(
    parser: &Parser,
    (cached_rdd, stage): (u32, u32),
    partitions: usize,
    message: &str,
) -> Thrown {
    let refused = message.strip_prefix("no primary alignment for read ");
    if let Some(name) = refused.filter(|_| spark_logs_warnings(parser)) {
        let partition = gatk_tools::sv_discovery::hash_partition(name, partitions);
        eprintln!(
            "WARN  BlockManager - Putting block rdd_{cached_rdd}_{partition} failed due to exception org.broadinstitute.hellbender.exceptions.GATKException: {message}."
        );
    }
    task_failure_in(stage, message)
}

/// `DiscoverVariantsFromContigAlignmentsSAMSpark.runTool`: the arguments, the external calls, the
/// output's path and the sample, then [`gatk_tools::sv_discovery`] and the VCF.
///
/// A BAM split over several partitions keeps every answer. The contigs are taken in GATK's order;
/// the later shuffles run as one partition, which only orders records that sort equal.
pub fn discover_variants_from_contig_alignments_sam_spark(parser: &Parser) -> Outcome {
    use gatk_tools::sv_discovery;
    let tool = "DiscoverVariantsFromContigAlignmentsSAMSpark";
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    // `getOutputPathInputs`' argument is required, and read after the arguments are validated.
    let prefix = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    validate_discover_stage(parser)?;

    let sample = sv_sample_id(&header)?;
    let cnv_calls = match argument(parser, "cnv-calls") {
        Some(path) => Some(load_cnv_calls(&path, &header, &sample)?),
        None => None,
    };
    // `getVcfOutputPath`.
    let output = match std::fs::metadata(&prefix) {
        Ok(found) if found.is_dir() => format!(
            "{prefix}{}{sample}_inv_del_ins.vcf",
            if prefix.ends_with('/') { "" } else { "/" }
        ),
        Ok(_) => {
            return Err(Thrown::user(format!(
                "Provided prefix for output is pointing to an existing file: {prefix}"
            )))
        }
        Err(_) => format!(
            "{prefix}{}{sample}_inv_del_ins.vcf",
            if prefix.ends_with('/') { "" } else { "_" }
        ),
    };

    let filter = read_filter(parser, &filters, &header)?;
    let records = gatk_tools::read_walker::traverse(&source, &intervals, &filter)
        .map_err(reads_traversal_error)?;
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let mut reference = SparkReference::open(&reference_path)?;
    // The reads are grouped by name in stage 0, and an assembly is read off its group in the next.
    let adjacencies = sv_discovery::adjacencies(&records, &header, input_splits(parser))
        .map_err(|message| task_failure_in(1, &message))?;

    check_sv_truth(parser, &header, |padding| {
        adjacencies.check_padded_breakpoints(padding)
    })?;

    let variants = adjacencies
        .variants(&header, &mut reference, cnv_calls.as_deref())
        .map_err(|message| evidence_task_failure(&message))?;

    write_sv_vcf(parser, tool, &header, &variants, &output)?;
    Ok(None)
}

/// `SvDiscoveryUtils.evaluateIntervalsAndNarls`, which only logs, once it has read the truth and
/// made its intervals.
fn check_sv_truth(
    parser: &Parser,
    header: &SamHeader,
    check_breakpoints: impl FnOnce(i32) -> Result<(), String>,
) -> Result<(), Thrown> {
    let Some(truth) = argument(parser, "truth-vcf") else {
        return Ok(());
    };
    let padding = number_or(parser, "truth-interval-padding", 50);
    let refused = |message: String| Thrown::non_user("java.lang.IllegalArgumentException", message);
    let file = sv_feature_file(&truth)?;
    for record in &file.records {
        let svtype = record
            .attributes
            .iter()
            .find(|(name, _)| name == "SVTYPE")
            .and_then(|(_, value)| value.format());
        // `getStructuralVariantType`: nothing without the attribute, and `valueOf` with it.
        let Some(svtype) = svtype else { continue };
        if !header
            .sequences
            .iter()
            .any(|sequence| sequence.name == record.contig)
        {
            return Err(Thrown::user(format!(
                "VCF contig {} does not appear in dictionary.",
                record.contig
            )));
        }
        if !["BND", "CNV", "DEL", "DUP", "INS", "INV"].contains(&svtype.as_str()) {
            return Err(refused(format!(
                "No enum constant htsjdk.variant.variantcontext.StructuralVariantType.{svtype}"
            )));
        }
        gatk_tools::sv_discovery::check_padded_start(record.start as i32 - padding)
            .map_err(refused)?;
    }
    check_breakpoints(padding).map_err(refused)
}

/// `SVVCFWriter.writeVariants`.
fn write_sv_vcf(
    parser: &Parser,
    tool: &str,
    header: &SamHeader,
    variants: &[htsjdk_vcf::variant::VariantContext],
    output: &str,
) -> Result<(), Thrown> {
    let mut vcf = htsjdk_vcf::header::VcfHeader::new();
    vcf.lines = gatk_tools::sv_discovery::header_lines();
    vcf.lines.extend(contig_lines(&header.sequences));
    vcf.lines
        .extend(default_tool_vcf_header_lines(parser, tool));
    let mut text = vcf.write();
    let encoder = htsjdk_vcf::encoder::VcfEncoder::new(&vcf);
    for variant in variants {
        encoder
            .encode_into(variant, &mut text)
            .map_err(super::encode_refusal)?;
        text.push('\n');
    }
    let text = gatk_engine::vcf_text::fill_text(&text);
    create_file(output, &gatk_engine::vcf_text::written(&text))
}

/// `DiscoverVariantsFromContigAlignmentsArgumentCollection.validate`.
fn validate_discover_stage(parser: &Parser) -> Result<(), Thrown> {
    for (name, field, default) in [
        ("min-align-length", "minAlignLength", 50),
        (
            "assembly-imprecise-evidence-overlap-uncertainty",
            "assemblyImpreciseEvidenceOverlapUncertainty",
            100,
        ),
        (
            "imprecise-variant-evidence-threshold",
            "impreciseVariantEvidenceThreshold",
            7,
        ),
        ("truth-interval-padding", "truthIntervalPadding", 50),
        (
            "max-callable-imprecise-deletion-size",
            "maxCallableImpreciseVariantDeletionSize",
            15000,
        ),
    ] {
        let value = number_or(parser, name, default);
        if value <= 0 {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                format!("invalid value provided to {field}: {value}"),
            ));
        }
    }
    Ok(())
}

/// `SvDiscoverFromLocalAssemblyContigAlignmentsSpark.runTool`.
///
/// A VCF that was written stays written when a later step of the job fails, as in the tool.
pub fn sv_discover_from_local_assembly_contig_alignments_spark(parser: &Parser) -> Outcome {
    let tool = "SvDiscoverFromLocalAssemblyContigAlignmentsSpark";
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    let prefix = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    validate_discover_stage(parser)?;
    // `broadcastCNVCalls`, whose sample comes from the same header.
    let cnv_calls = match argument(parser, "cnv-calls") {
        Some(path) => {
            let sample = sv_sample_id(&header)?;
            Some(load_cnv_calls(&path, &header, &sample)?)
        }
        None => None,
    };
    // `getOutputPrefix`.
    let prefix = match std::fs::metadata(&prefix) {
        Ok(found) if found.is_dir() => format!(
            "{prefix}{}{}_",
            if prefix.ends_with('/') { "" } else { "/" },
            sv_sample_id(&header)?
        ),
        Ok(_) => {
            return Err(Thrown::user(format!(
                "Provided prefix for output is pointing to an existing file: {prefix}"
            )))
        }
        Err(_) => format!(
            "{prefix}{}{}_",
            if prefix.ends_with('/') { "" } else { "_" },
            sv_sample_id(&header)?
        ),
    };
    let canonical =
        sv_canonical_chromosomes(argument(parser, "non-canonical-contig-names-file"), &header)?;
    sv_sample_id(&header)?;

    let filter = read_filter(parser, &filters, &header)?;
    let records = gatk_tools::read_walker::traverse(&source, &intervals, &filter)
        .map_err(reads_traversal_error)?;
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let mut reference = SparkReference::open(&reference_path)?;
    sv_assembly_interpretation(
        parser,
        tool,
        &header,
        &records,
        &prefix,
        &canonical,
        cnv_calls.as_deref(),
        &mut reference,
        flag(parser, "write-sam"),
        input_splits(parser),
    )?;
    Ok(None)
}

/// What `runTool` does from `preprocess` on, which the pipeline runs too under another prefix.
#[allow(clippy::too_many_arguments)]
fn sv_assembly_interpretation(
    parser: &Parser,
    tool: &str,
    header: &SamHeader,
    records: &[BamRecord],
    prefix: &str,
    canonical: &[String],
    cnv_calls: Option<&[gatk_tools::sv_discovery::CnvCall]>,
    reference: &mut SparkReference,
    write_sam: bool,
    partitions: usize,
) -> Result<(), Thrown> {
    use gatk_tools::sv_discovery::assembly;
    let in_task = |message: String| assembly_task_failure(parser, (23, 4), partitions, &message);

    let classified =
        assembly::preprocess(records, header, canonical, partitions).map_err(in_task)?;

    // `extractSimpleVariants`.
    let simple_calls = assembly::simple_calls(&classified, header, reference).map_err(in_task)?;
    check_sv_truth(parser, header, |padding| {
        simple_calls.check_padded_breakpoints(padding)
    })?;
    let simple = simple_calls.variants(header, cnv_calls).map_err(in_task)?;
    let write = |name: &str, variants: &[htsjdk_vcf::variant::VariantContext]| {
        write_sv_vcf(
            parser,
            tool,
            header,
            &assembly::sorted(variants, header),
            &format!("{prefix}{name}"),
        )
    };
    write("NonComplex.vcf", &simple)?;

    // `extractCpxVariants`.
    let complex = assembly::complex_calls(&classified, header, reference).map_err(in_task)?;
    write("Complex.vcf", &assembly::complex_variants(&complex))?;
    let one_segment =
        assembly::zero_or_one_segment_variants(&complex, reference).map_err(in_task)?;
    let from_segments = assembly::multi_segment_variants(&complex, reference).map_err(in_task)?;
    let pairs =
        assembly::pair_iteration_adjacencies(&complex, records, header, canonical, partitions)
            .map_err(in_task)?;
    check_sv_truth(parser, header, |padding| {
        pairs.check_padded_breakpoints(padding)
    })?;
    let from_pairs =
        assembly::pair_iteration_variants(&pairs, &complex, header, reference, cnv_calls)
            .map_err(in_task)?;
    let multi_segment = assembly::remove_duplicates(from_segments, from_pairs).map_err(in_task)?;
    write("cpx_reinterpreted_simple_1_seg.vcf", &one_segment)?;
    write("cpx_reinterpreted_simple_multi_seg.vcf", &multi_segment)?;

    // `writeSAMfilesForUnknown`.
    if write_sam {
        let sets = classified.unknown_reads(records).map_err(in_task)?;
        // What reaches the writer has no other `@HD` tag, whatever the input's line carried.
        let mut sorted_header = header.clone();
        sorted_header.attributes = SamHeader::default().attributes;
        sorted_header.set_group_order("none");
        sorted_header.set_sort_order("queryname");
        for (name, set) in ["AMBIGUOUS", "INCOMPLETE", "UNINFORMATIVE"]
            .iter()
            .zip(sets)
        {
            let path = format!("{prefix}{name}.bam");
            let failed = |error: String| {
                Thrown::non_user(PORT_FAILURE, format!("could not write {path}: {error}"))
            };
            let (level, deflater) = output_compression(parser);
            let mut writer = htsjdk_bam::writer::BamWriter::with_compression(
                Vec::new(),
                &sorted_header,
                level,
                deflater,
            )
            .map_err(|error| failed(error.to_string()))?;
            for record in set {
                writer
                    .write(record)
                    .map_err(|error| failed(error.to_string()))?;
            }
            let bytes = writer.finish().map_err(|error| failed(error.to_string()))?;
            std::fs::write(&path, bytes).map_err(|error| failed(error.to_string()))?;
        }
    }

    let mut merged = simple;
    merged.extend(one_segment);
    merged.extend(multi_segment);
    let filtered = assembly::filter_merged(
        merged,
        number_or(parser, "min-mq", 30),
        number_or(parser, "min-align-length", 50),
    );
    write("merged_simple.vcf", &filtered)
}

/// `StructuralVariantDiscoverer.onTraversalSuccess` where some contig is a complex event: what
/// [`sv_assembly_interpretation`] does, in one list and one file.
///
/// The walker compares no truth and stops on the classes' own exceptions, in no Spark task.
pub(crate) fn sv_discovery_with_complex(
    parser: &Parser,
    tool: &str,
    header: &SamHeader,
    records: &[BamRecord],
    canonical: &[String],
    output: &str,
) -> Result<(), Thrown> {
    use gatk_tools::sv_discovery::assembly;
    let failed = |message: String| {
        Thrown::non_user(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            message,
        )
    };
    let cnv_calls = match argument(parser, "cnv-calls") {
        Some(path) => Some(load_cnv_calls(&path, header, &sv_sample_id(header)?)?),
        None => None,
    };
    let reference = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let reference = &mut SparkReference::open(&reference)?;

    let classified = assembly::preprocess(records, header, canonical, 1).map_err(failed)?;
    let mut variants = assembly::simple_calls(&classified, header, reference)
        .and_then(|calls| calls.variants(header, cnv_calls.as_deref()))
        .map_err(failed)?;
    let complex = assembly::complex_calls(&classified, header, reference).map_err(failed)?;
    variants.extend(assembly::zero_or_one_segment_variants(&complex, reference).map_err(failed)?);
    let from_segments = assembly::multi_segment_variants(&complex, reference).map_err(failed)?;
    let from_pairs = assembly::pair_iteration_adjacencies(&complex, records, header, canonical, 1)
        .and_then(|pairs| {
            assembly::pair_iteration_variants(
                &pairs,
                &complex,
                header,
                reference,
                cnv_calls.as_deref(),
            )
        })
        .map_err(failed)?;
    variants.extend(assembly::remove_duplicates(from_segments, from_pairs).map_err(failed)?);
    let kept = assembly::filter_merged(
        variants,
        number_or(parser, "min-mq", 30),
        number_or(parser, "min-align-length", 50),
    );
    write_sv_vcf(
        parser,
        tool,
        header,
        &assembly::sorted(&kept, header),
        output,
    )
}

/// `SVUtils.getCanonicalChromosomes`.
fn sv_canonical_chromosomes(
    path: Option<String>,
    header: &SamHeader,
) -> Result<Vec<String>, Thrown> {
    let mut canonical: Vec<String> = header
        .sequences
        .iter()
        .map(|sequence| sequence.name.clone())
        .collect();
    if let Some(path) = path {
        let text = std::fs::read_to_string(&path).map_err(|_| {
            Thrown::user(format!(
                "Can't read nonCanonicalContigNamesFile file {path}"
            ))
        })?;
        for line in text.lines() {
            canonical.retain(|name| name != line);
        }
    }
    Ok(canonical)
}

/// `CpxVariantReInterpreterSpark.runTool`: the complex calls of a VCF, the reads of the contigs that
/// made them, and the two files of simple variants the assembly step derives from its own.
///
/// The header's dictionary is the VCF's, not the reads', and nothing here looks at a sample.
pub fn cpx_variant_re_interpreter_spark(parser: &Parser) -> Outcome {
    use gatk_tools::sv_discovery::assembly;
    let tool = "CpxVariantReInterpreterSpark";
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    let canonical =
        sv_canonical_chromosomes(argument(parser, "non-canonical-contig-names-file"), &header)?;
    let complex_vcf = argument(parser, "cpx-vcf").ok_or_else(|| {
        Thrown::command_line("Argument cpx-vcf was missing: Argument 'cpx-vcf' is required")
    })?;
    let prefix = argument(parser, "prefix-out-vcf").ok_or_else(|| {
        Thrown::command_line(
            "Argument prefix-out-vcf was missing: Argument 'prefix-out-vcf' is required",
        )
    })?;
    // Hadoop-BAM's input format, which reads the path before anything else does.
    if !std::path::Path::new(&complex_vcf).exists() {
        return Err(Thrown::non_user(
            "java.lang.RuntimeException",
            format!("File {complex_vcf} does not exist"),
        ));
    }
    let (_, text) = open_feature_input(&complex_vcf)?;
    let file = gatk_engine::feature_reader::read_vcf(&text).map_err(|failure| Thrown {
        failure: Failure::User,
        exception: failure.error.class(),
        message: Some(failure.error.message()),
    })?;
    let variants: Vec<_> = if intervals.is_empty() {
        file.records
    } else {
        let index = if complex_vcf.ends_with(".gz") || complex_vcf.ends_with(".bgz") {
            format!("{complex_vcf}.tbi")
        } else {
            format!("{complex_vcf}.idx")
        };
        if !std::path::Path::new(&index).exists() {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                format!("Intervals set but no index file found for {complex_vcf} at {index}"),
            ));
        }
        file.records
            .into_iter()
            .filter(|record| {
                intervals.iter().any(|interval| {
                    interval.contig == record.contig
                        && i64::from(interval.start) <= record.stop
                        && record.start <= i64::from(interval.end)
                })
            })
            .collect()
    };

    let filter = read_filter(parser, &filters, &header)?;
    let records = gatk_tools::read_walker::traverse(&source, &intervals, &filter)
        .map_err(reads_traversal_error)?;
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let mut reference = SparkReference::open(&reference_path)?;
    let partitions = input_splits(parser);
    let in_task = |message: String| assembly_task_failure(parser, (32, 7), partitions, &message);

    let complex = assembly::complex_calls_from_variants(variants).map_err(in_task)?;
    let one_segment =
        assembly::zero_or_one_segment_variants(&complex, &mut reference).map_err(in_task)?;
    let from_segments =
        assembly::multi_segment_variants(&complex, &mut reference).map_err(in_task)?;
    let pairs =
        assembly::pair_iteration_adjacencies(&complex, &records, &header, &canonical, partitions)
            .map_err(in_task)?;
    // The pairs go through the same interpreter as the discovery's, truth and all.
    check_sv_truth(parser, &header, |padding| {
        pairs.check_padded_breakpoints(padding)
    })?;
    let from_pairs =
        assembly::pair_iteration_variants(&pairs, &complex, &header, &mut reference, None)
            .map_err(in_task)?;
    let multi_segment = assembly::remove_duplicates(from_segments, from_pairs).map_err(in_task)?;

    let dictionary = vcf_dictionary(&text);
    // `getSequenceDictionary` is null with no `##contig`, and the writer refuses it however few
    // variants there are to sort.
    if dictionary.sequences.is_empty() {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Null object is not allowed here.",
        ));
    }
    for (suffix, variants) in [
        ("_1_seg.vcf", &one_segment),
        ("_multi_seg.vcf", &multi_segment),
    ] {
        write_sv_vcf(
            parser,
            tool,
            &dictionary,
            &assembly::sorted(variants, &dictionary),
            &format!("{prefix}{suffix}"),
        )?;
    }
    Ok(None)
}

/// `new FeatureDataSource<>(path, ...)` on a VCF, whose refusal of a missing file names it as a URI.
fn sv_feature_file(path: &str) -> Result<htsjdk_vcf::reader::VcfFile, Thrown> {
    let (_, text) = open_feature_input(path)?;
    gatk_engine::feature_reader::read_vcf(&text).map_err(|failure| Thrown {
        failure: Failure::User,
        exception: failure.error.class(),
        message: Some(failure.error.message()),
    })
}

/// `SVUtils.getSampleId`.
fn sv_sample_id(header: &SamHeader) -> Result<String, Thrown> {
    let mut samples: Vec<String> = Vec::new();
    for group in &header.read_groups {
        // A read group with no sample is `null` in the set, and in the path it builds.
        let sample = group
            .attributes
            .get("SM")
            .map_or_else(|| "null".to_string(), str::to_string);
        if !samples.contains(&sample) {
            samples.push(sample);
        }
    }
    if samples.len() == 1 {
        return Ok(samples.remove(0));
    }
    let shown = gatk_engine::java_hash::hash_set_order(&samples).unwrap_or(samples);
    Err(Thrown::non_user(
        "java.lang.IllegalStateException",
        format!(
            "Read groups must contain reads from one and only one sample, but we are finding the \
             following ones in the given header: \t[{}]",
            shown.join(", ")
        ),
    ))
}

/// `CNVInputReader.loadCNVCalls`, the tree's order being its intervals'.
fn load_cnv_calls(
    path: &str,
    header: &SamHeader,
    sample: &str,
) -> Result<Vec<gatk_tools::sv_discovery::CnvCall>, Thrown> {
    let state = |message: String| Thrown::non_user("java.lang.IllegalStateException", message);
    let file = sv_feature_file(path)?;
    if file.header.samples.len() != 1 {
        return Err(state("CNV call VCF should be single sample".to_string()));
    }
    if !file.header.samples.iter().any(|name| name == sample) {
        return Err(state(format!(
            "CNV call VCF does not contain calls for sample {sample}"
        )));
    }
    let contigs: Vec<(String, i64)> = file
        .header
        .lines
        .iter()
        .filter_map(|line| match line {
            htsjdk_vcf::header::HeaderLine::Contig { fields, .. } => {
                let field = |key: &str| {
                    fields
                        .iter()
                        .find(|(name, _)| name == key)
                        .map(|(_, value)| value.clone())
                };
                Some((
                    field("ID")?,
                    field("length")
                        .and_then(|text| text.parse().ok())
                        .unwrap_or(0),
                ))
            }
            _ => None,
        })
        .collect();
    if contigs.is_empty() {
        return Err(state(
            "CNV calls file does not have a valid sequence dictionary".to_string(),
        ));
    }
    let same = contigs.len() == header.sequences.len()
        && contigs
            .iter()
            .zip(&header.sequences)
            .all(|(one, two)| one.0 == two.name && one.1 == two.length as i64);
    if !same {
        return Err(state(
            "CNV calls file does not have the same sequence dictionary as the read evidence"
                .to_string(),
        ));
    }
    let mut calls: Vec<gatk_tools::sv_discovery::CnvCall> = Vec::new();
    for record in &file.records {
        let genotype = record
            .genotypes
            .iter()
            .find(|genotype| genotype.sample_name == sample);
        let field = |key: &str| {
            genotype
                .and_then(|genotype| genotype.extended.iter().find(|(name, _)| name == key))
                .and_then(|(_, value)| value.format())
                .unwrap_or_else(|| "null".to_string())
        };
        let call = gatk_tools::sv_discovery::CnvCall {
            contig: header
                .sequences
                .iter()
                .position(|sequence| sequence.name == record.contig)
                .map_or(-1, |index| index as i32),
            start: record.start as i32,
            end: record.stop as i32,
            annotation: format!("{}:{}:{}", record.id, field("CN"), field("CNQ")),
        };
        // `SVIntervalTree.put` replaces the value at an interval it already holds.
        match calls
            .iter_mut()
            .find(|held| (held.contig, held.start, held.end) == (call.contig, call.start, call.end))
        {
            Some(held) => *held = call,
            None => calls.push(call),
        }
    }
    calls.sort_by_key(|call| (call.contig, call.start, call.end));
    Ok(calls)
}

/// `ReferenceMultiSparkSource`: a `.2bit` reference by its name, or a FASTA.
enum SparkReference {
    Fasta(gatk_engine::reference::IndexedFasta),
    TwoBit(TwoBitReference),
}

impl SparkReference {
    fn open(path: &str) -> Result<SparkReference, Thrown> {
        let file = std::path::Path::new(path);
        if path.ends_with(".2bit") {
            return two_bit(path).map(SparkReference::TwoBit);
        }
        Ok(SparkReference::Fasta(
            gatk_engine::reference::IndexedFasta::open(file)?,
        ))
    }
}

impl gatk_tools::sv_discovery::Reference for SparkReference {
    fn bases(&mut self, contig: &str, start: i32, end: i32) -> Result<Vec<u8>, String> {
        match self {
            SparkReference::Fasta(fasta) => fasta
                .query(contig, i64::from(start), i64::from(end))
                .map_err(|thrown| thrown.message.unwrap_or_default()),
            SparkReference::TwoBit(two_bit) => two_bit.query(contig, start, end),
        }
    }
}

/// `PathSeqScoreSpark`, whose reads come from its own two arguments.
pub fn pathseq_score_spark(parser: &Parser) -> Outcome {
    use gatk_tools::pathseq_score as score;
    let tool = "PathSeqScoreSpark";
    resolve_read_filters(parser, tool)?;
    spark_context(parser)?;
    // `initializeToolInputs` runs before `runTool`: the reference, `--input` for its dictionary,
    // and the intervals against the best of the two, which none at all cannot resolve.
    let reference = spark_reference_dictionary(parser)?;
    let reads = match arguments(parser, "input").first() {
        Some(input) => Some(spark_reads_header(parser, input)?.header().clone()),
        None => None,
    };
    match reference.as_ref().or(reads.as_ref()) {
        Some(best) => {
            interval_arguments(parser, best)?;
        }
        None if intervals_specified(parser) => {
            return Err(Thrown::user(
                "We require at least one input source that has a sequence dictionary (reference \
                 or reads) when intervals are specified",
            ))
        }
        None => {}
    }
    if !flag(parser, "disable-sequence-dictionary-validation") {
        if let (Some(reference), Some(reads)) = (&reference, &reads) {
            validate_reference_against_reads(parser, reference, reads)?;
        }
    }
    if reads.is_some() {
        return Err(bad_input(
            "Please use --paired-input or --unpaired-input instead of --input".to_string(),
        ));
    }
    // `readInputWithHeader`, which skips a path that is not there.
    let read_input = |name: &str| -> Result<Option<ReadsDataSource>, Thrown> {
        match argument(parser, name).filter(|path| std::path::Path::new(path).exists()) {
            Some(path) => spark_reads_header(parser, &path).map(Some),
            None => Ok(None),
        }
    };
    let paired = read_input("paired-input")?;
    let unpaired = read_input("unpaired-input")?;
    if let Some(paired) = &paired {
        if paired.header().attributes.get("SO") != Some("queryname") {
            return Err(bad_input(
                "Paired input BAM must be sorted by queryname".to_string(),
            ));
        }
    }
    // `joinBamHeaders`: what the unpaired input adds, unless the two are equal.
    let header = match (&paired, &unpaired) {
        (Some(first), Some(second)) => {
            let (mut joined, second) = (first.header().clone(), second.header());
            for sequence in &second.sequences {
                if !joined
                    .sequences
                    .iter()
                    .any(|known| known.name == sequence.name)
                {
                    joined.sequences.push(sequence.clone());
                }
            }
            for group in &second.read_groups {
                if !joined.read_groups.iter().any(|known| known.id == group.id) {
                    joined.read_groups.push(group.clone());
                }
            }
            joined
        }
        (Some(only), None) | (None, Some(only)) => only.header().clone(),
        (None, None) => return Err(bad_input("No headers were loaded".to_string())),
    };
    let contigs: Vec<String> = header.sequences.iter().map(|s| s.name.clone()).collect();
    let database = pathseq_taxonomy(parser)?;
    let write = |path: &str, text: &str| create_file(path, text.as_bytes());
    if let Some(path) = argument(parser, "score-warnings") {
        write(&path, &score::missing_accessions(&contigs, &database))?;
    }
    // `primaryReads`.
    fn primary(source: &Option<ReadsDataSource>) -> Result<Reads<'_>, Thrown> {
        let is_primary = &|read: &BamRecord| read.flags & (0x100 | 0x800) == 0;
        Ok(match source {
            Some(source) => Box::new(traversed((source, &[], is_primary))?),
            None => Box::new(std::iter::empty()),
        })
    }
    // A SAMRecord finds its contig by name, so the second input's indices move to the join's.
    let own = unpaired
        .as_ref()
        .map_or(&[][..], |own| &own.header().sequences);
    let joined: Vec<i32> = own
        .iter()
        .map(|own| contigs.iter().position(|name| *name == own.name))
        .map(|at| at.map_or(-1, |at| at as i32))
        .collect();
    let moved = |index: i32| {
        let index = usize::try_from(index).ok();
        index
            .and_then(|index| joined.get(index))
            .map_or(-1, |at| *at)
    };
    let others = primary(&unpaired)?.map(|read| {
        let mut read = read?;
        read.reference_index = moved(read.reference_index);
        read.mate_reference_index = moved(read.mate_reference_index);
        Ok(read)
    });
    let scorer = RefCell::new(score::Scorer::new(pathseq_scoring(
        parser, &contigs, &database,
    )));
    let scored = pathseq_scored(&scorer, primary(&paired)?, true)
        .chain(pathseq_scored(&scorer, others, false));
    let output = argument(parser, "output");
    let scored = match &output {
        Some(output) => Some(take_reads(
            parser,
            header.attributes.get("SO"),
            scored,
            output,
        )?),
        None => {
            for read in scored {
                read?;
            }
            None
        }
    };
    let (scores, metrics) = scorer.into_inner().finish();
    write(
        &argument(parser, "scores-output").expect("a required argument"),
        &scores,
    )?;
    if let Some(path) = argument(parser, "score-metrics") {
        let headers = [
            crate::command_line::expanded(tool, parser),
            format!("Started on: {}", java_display_now()),
        ];
        write(&path, &score::metrics_file(&metrics, &headers))?;
    }
    // Not `writeReads`: the reducers are each input's own added up, this overload of the sink writes
    // both indices whatever the arguments say, and with no header merger there is no `GO` to add.
    if let (Some(output), Some(scored)) = (output, scored) {
        let mut reducers = 0;
        for input in ["paired-input", "unpaired-input"] {
            if let Some(path) = argument(parser, input) {
                if std::path::Path::new(&path).exists() {
                    reducers += pathseq_reducers(parser, &path);
                }
            }
        }
        write_pathseq_sorted(parser, &header, scored, &output, reducers)?;
    }
    Ok(None)
}

/// `PSUtils.pathseqGetRecommendedNumReducers`.
fn pathseq_reducers(parser: &Parser, path: &str) -> usize {
    let asked = number_or(parser, "num-reducers", 0).max(0) as usize;
    if asked != 0 {
        return asked;
    }
    let size = std::fs::metadata(path).map_or(0, |data| data.len());
    1 + (size / (10 * 1024 * 1024)) as usize
}

/// `ReadsSparkSink.writeReads`, sorting to the header's order and writing both indices.
fn write_pathseq_bam(
    parser: &Parser,
    header: &SamHeader,
    reads: impl Iterator<Item = Result<BamRecord, Thrown>>,
    output: &str,
    reducers: usize,
) -> Result<(), Thrown> {
    let sort_order = header.attributes.get("SO");
    let taken = take_reads(parser, sort_order, reads, output)?;
    write_pathseq_sorted(parser, header, taken, output, reducers)
}

/// [`write_pathseq_bam`] past the sort.
fn write_pathseq_sorted(
    parser: &Parser,
    header: &SamHeader,
    taken: Taken,
    output: &str,
    reducers: usize,
) -> Result<(), Thrown> {
    refuse_duplicate_order(header)?;
    let sort_order = header.attributes.get("SO");
    let parts = partition_reads(taken, reducers, None, output)?;
    write_spark_indexed(parser, header, sort_order, parts, output, (true, true))
}

/// `new PSFilter`'s arguments, over a dictionary `checkAndClearHeaderSequences` emptied.
fn pathseq_filter_arguments(
    parser: &Parser,
) -> Result<gatk_tools::pathseq_filter::FilterArguments, Thrown> {
    let contigs_to_ignore = arguments(parser, "ignore-alignment-contigs");
    let aligned_input = flag(parser, "is-host-aligned");
    if aligned_input {
        if let Some(contig) = contigs_to_ignore.first() {
            return Err(bad_input(format!(
                "Ignored sequence {contig} not found in input header."
            )));
        }
    }
    Ok(gatk_tools::pathseq_filter::FilterArguments {
        aligned_input,
        contigs_to_ignore,
        min_identity: number_or(parser, "host-min-identity", 30),
        skip_filters: flag(parser, "skip-quality-filters"),
        max_adapter_mismatches: number_or(parser, "max-adapter-mismatches", 1),
        min_adapter_length: number_or(parser, "min-adapter-length", 12),
        dust_mask: number_or(parser, "dust-mask-quality", 2),
        dust_window: number_or(parser, "dust-window", 64),
        dust_t: double_or(parser, "dust-t", 20.0),
        read_trim_threshold: number_or(parser, "quality-threshold", 15),
        min_read_length: number_or(parser, "min-clipped-read-length", 31),
        quality_threshold: number_or(parser, "min-base-quality", 15),
        max_ambiguous_bases: number_or(parser, "max-masked-bases", 2),
        host_kmer_threshold: number_or(parser, "host-kmer-thresh", 1),
        filter_duplicates: flag(parser, "filter-duplicates"),
        reads_per_partition: number_or(parser, "filter-reads-per-partition", 200000),
        partitions: input_splits(parser),
    })
}

/// `PSFilter.doFilter` and `PSFilterFileLogger.close`, which the try-with-resources runs before
/// anything is written.
fn pathseq_run_filter<P: Fn(usize, usize, usize) -> (u32, u32)>(
    parser: &Parser,
    tool: &str,
    records: Traversal<'_>,
    contigs: &[String],
    arguments: &gatk_tools::pathseq_filter::FilterArguments,
    place: impl FnOnce(gatk_tools::pathseq_filter::Counts) -> P,
) -> Result<gatk_tools::pathseq_filter::Filtered, Thrown> {
    use gatk_tools::bwa_aligner::{host_filter, image_contigs, Index, Sequences};
    use gatk_tools::pathseq_filter as filter;
    let kmer_file = argument(parser, "kmer-file");
    let load_kmers = kmer_file.as_ref().map(|path| {
        let path = path.clone();
        move || -> Result<filter::KmerLibrary, String> {
            if !path.ends_with(".hss") && !path.ends_with(".bfi") {
                return Err(format!(
                    "Bad input: Unknown kmer set extension in file name {path}"
                ));
            }
            let file = std::fs::File::open(&path)
                .and_then(|file| Ok((file.metadata()?, file)))
                .ok()
                .filter(|(data, _)| !data.is_dir());
            let (data, file) = file.ok_or_else(|| format!("{path} (No such file or directory)"))?;
            let file = std::io::BufReader::with_capacity(1 << 20, file);
            filter::read_kmer_library(&path, file, data.len())
        }
    });
    let load_kmers = load_kmers
        .as_ref()
        .map(|load| load as &dyn Fn() -> Result<filter::KmerLibrary, String>);
    let host_image = argument(parser, "filter-bwa-image");
    let min_identity = arguments.min_identity;
    let seed_length = number_or(parser, "filter-bwa-seed-length", 19);
    let host_filter = host_image.as_ref().map(|image| {
        move |reads: Sequences| -> Result<Vec<bool>, String> {
            // `new PSBwaFilter`, which every partition makes whatever it holds.
            let bytes = std::fs::read(image)
                .ok()
                .filter(|bytes| !bytes.is_empty())
                .ok_or_else(|| {
                    format!("cannot read the image file '{image}': is empty or is not readable")
                })?;
            if reads.is_empty() {
                return Ok(Vec::new());
            }
            // The lines name the image's contigs, which the header no longer holds.
            let contigs = image_contigs(&bytes)?;
            let names = SamHeader {
                sequences: contigs
                    .iter()
                    .map(|name| htsjdk_bam::header::SequenceRecord::new(name, 1))
                    .collect(),
                ..SamHeader::default()
            };
            host_filter(
                reads,
                &Index::new(bytes),
                &names,
                seed_length,
                |line| filter::host_alignment_keeps(line, min_identity),
                bwa_threads(),
            )
        }
    });
    let host_filter: Option<filter::HostFilter<'_>> = match &host_filter {
        Some(run) => Some((
            Sequences::create(false).map_err(|error| pathseq_task_failure(error.to_string()))?,
            run,
        )),
        None => None,
    };
    // A refusal of the traversal, wherever it is, comes before the filter's own.
    let mut records = traversed(records)?;
    let mut refused = None;
    let reads = records
        .by_ref()
        .map_while(|record| record.map_err(|error| refused = Some(error)).ok());
    let filtered = filter::do_filter(
        reads,
        contigs,
        arguments,
        load_kmers,
        host_filter,
        &tmp_dir(parser),
        place,
    );
    if let Some(error) = refused.or_else(|| match &filtered {
        Ok(_) => None,
        Err(_) => records.find_map(Result::err),
    }) {
        return Err(error);
    }
    let filtered = filtered.map_err(pathseq_task_failure)?;
    if let Some(path) = argument(parser, "filter-metrics") {
        let headers = [
            crate::command_line::expanded(tool, parser),
            format!("Started on: {}", java_display_now()),
        ];
        let text = filter::metrics_file(&filtered.metrics, &headers);
        create_file(&path, text.as_bytes())?;
    }
    Ok(filtered)
}

/// `PathSeqPipelineSpark.runTool`: the filter, the microbe alignment and the scores in one run.
pub fn pathseq_pipeline_spark(parser: &Parser) -> Outcome {
    use gatk_tools::bwa_aligner::{align_for_pathseq, Index};
    use gatk_tools::pathseq_filter::spark_repartition;
    use gatk_tools::pathseq_score::{self as score, Scorer};
    let tool = "PathSeqPipelineSpark";
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    if number_or(parser, "num-reducers", 0) > 0 {
        return Err(bad_input(
            "Use --readsPerPartitionOutput instead of --num-reducers.".to_string(),
        ));
    }
    let filter_arguments = pathseq_filter_arguments(parser)?;
    let filter_reads = read_filter(parser, &filters, &header)?;
    let contigs: Vec<String> = header.sequences.iter().map(|s| s.name.clone()).collect();
    // `repartition`, which moves pairs as a whole.
    let per_partition = number_or(parser, "pipeline-reads-per-partition", 5000) as usize;
    let partitions = |reads: usize| 1 + reads / per_partition;
    let filtered = pathseq_run_filter(
        parser,
        tool,
        (&source, &intervals, &filter_reads),
        &contigs,
        &filter_arguments,
        |counts| {
            let paired = partitions(counts.paired);
            let others = partitions(counts.unpaired);
            move |read, from, item| {
                let batch = match read < counts.paired {
                    true => spark_repartition(from, item / 2, paired),
                    false => paired + spark_repartition(from, item, others),
                };
                (batch as u32, read as u32)
            }
        },
    )?;
    let counts = filtered.counts;
    let paired_partitions = partitions(counts.paired);

    let mut microbe = header.clone();
    microbe.sequences = pathseq_microbe_dictionary(parser)?;
    let names: Vec<String> = microbe.sequences.iter().map(|s| s.name.clone()).collect();

    let database = pathseq_taxonomy(parser)?;
    let write = |path: &str, text: &str| create_file(path, text.as_bytes());
    if let Some(path) = argument(parser, "score-warnings") {
        write(&path, &score::missing_accessions(&names, &database))?;
    }

    let image = argument(parser, "microbe-bwa-image").expect("a required argument");
    let index = Rc::new(Index::new(bwa_image(&image)?));
    let options = pathseq_bwa_options(parser);
    let threads = bwa_threads();
    let mut used = UsedSequences::default();
    let align = |batch: &[BamRecord], paired: bool| -> Result<Vec<BamRecord>, Thrown> {
        let reads = || Ok(batch.iter().cloned().map(Ok));
        let index = || Ok(index.clone());
        align_for_pathseq(reads, paired, index, &microbe, &options, threads)
            .and_then(Iterator::collect)
            .map_err(pathseq_align_failure)
    };
    let mut filtered = filtered.reads.peekable();
    let scorer = RefCell::new(Scorer::new(pathseq_scoring(parser, &names, &database)));
    // A batch is a partition to the scorer too.
    let mut batch: Reads<'_> = Box::new(std::iter::empty());
    let scored = std::iter::from_fn(|| loop {
        if let Some(read) = batch.next() {
            return Some(read);
        }
        let number = filtered.peek()?.as_ref().map_or(0, |read| read.place.0);
        let in_batch = |next: &std::io::Result<Placed>| {
            next.as_ref().map_or(true, |next| next.place.0 == number)
        };
        let reads = std::iter::from_fn(|| filtered.next_if(in_batch));
        let reads: Result<Vec<_>, _> = reads
            .map(|read| pathseq_spooled(read).map(SortedRead::into_record))
            .collect();
        let paired = (number as usize) < paired_partitions;
        match reads.and_then(|reads| align(&reads, paired)) {
            Ok(aligned) => {
                let aligned = aligned.into_iter().map(Ok);
                batch = Box::new(pathseq_scored(&scorer, aligned, paired));
            }
            Err(thrown) => return Some(Err(thrown)),
        }
    });
    // The header names what they landed on, so they wait for it.
    let scored = scored.inspect(|read| {
        if let Ok(read) = read {
            used.see(read);
        }
    });
    let scored = take_reads(parser, None, scored, tool)?;
    drop(batch);
    let (scores, metrics) = scorer.into_inner().finish();
    write(
        &argument(parser, "scores-output").expect("a required argument"),
        &scores,
    )?;
    let moved = used.keep(
        &mut microbe,
        paired_partitions + partitions(counts.unpaired),
    );
    if let Some(path) = argument(parser, "score-metrics") {
        let headers = [
            crate::command_line::expanded(tool, parser),
            format!("Started on: {}", java_display_now()),
        ];
        write(&path, &score::metrics_file(&metrics, &headers))?;
    }
    if let Some(output) = argument(parser, "output") {
        let per_output = number_or(parser, "readsPerPartitionOutput", 1000000) as usize;
        let total = counts.paired + counts.unpaired;
        let reducers = (total / per_output).max(1);
        // The header went through a broadcast, and Kryo gives it a group order.
        let (microbe, _) = disq_header(&microbe);
        let scored = taken_records(scored, tool)?.map(|read| {
            let mut read = read?;
            moved(&mut read);
            Ok(read)
        });
        write_pathseq_bam(parser, &microbe, scored, &output, reducers)?;
    }
    Ok(None)
}

/// `PSBwaUtils.addReferenceSequencesToHeader`'s dictionary.
fn pathseq_microbe_dictionary(
    parser: &Parser,
) -> Result<Vec<htsjdk_bam::header::SequenceRecord>, Thrown> {
    let dictionary = argument(parser, "microbe-dict").expect("a required argument");
    // `ReferenceUtils.loadFastaDictionary` over a `GATKPath`, whose stream names the absolute path.
    let text = std::fs::read_to_string(&dictionary).map_err(|_| {
        let absolute = std::path::absolute(&dictionary)
            .map_or(dictionary.clone(), |path| path.display().to_string());
        Thrown::non_user("java.lang.RuntimeException", absolute)
    })?;
    Ok(htsjdk_bam::reader::parse_header_text(&text).sequences)
}

/// `PSScorer.readTaxonomyDatabase`.
fn pathseq_taxonomy(
    parser: &Parser,
) -> Result<gatk_tools::pathseq_score::TaxonomyDatabase, Thrown> {
    let database = argument(parser, "taxonomy-file").expect("a required argument");
    let bytes = std::fs::read(&database).map_err(|_| {
        Thrown::user(format!(
            "Couldn't read file. Error was: {database} (No such file or directory)"
        ))
    })?;
    gatk_tools::pathseq_score::read_taxonomy_database(&bytes)
        .map_err(|message| Thrown::non_user("com.esotericsoftware.kryo.KryoException", message))
}

/// `PathSeqFilterSpark.runTool`.
pub fn pathseq_filter_spark(parser: &Parser) -> Outcome {
    let tool = "PathSeqFilterSpark";
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    let arguments = pathseq_filter_arguments(parser)?;
    let filter_reads = read_filter(parser, &filters, &header)?;
    let contigs: Vec<String> = header.sequences.iter().map(|s| s.name.clone()).collect();
    let filtered = pathseq_run_filter(
        parser,
        tool,
        (&source, &intervals, &filter_reads),
        &contigs,
        &arguments,
        |counts| {
            move |read, from, _| {
                let partition = if read < counts.paired { 0 } else { from };
                (partition as u32, read as u32)
            }
        },
    )?;

    let mut cleared = header.clone();
    cleared.sequences.clear();
    let counts = filtered.counts;
    let mut reads = filtered.reads;
    if counts.paired > 0 {
        cleared.set_sort_order("queryname");
        let output = argument(parser, "paired-output").ok_or_else(null_spark_tool_output)?;
        let paired = reads.by_ref().take(counts.paired).map(pathseq_spooled);
        write_spark_sorted(parser, &cleared, paired, &output, None)?;
    }
    if counts.unpaired > 0 {
        cleared.set_sort_order("unsorted");
        let output = argument(parser, "unpaired-output").ok_or_else(null_spark_tool_output)?;
        refuse_spark_cram_3_0(parser, &output)?;
        let (cleared, sort_order) = disq_header(&cleared);
        // Nothing sorts them: each partition writes its own.
        let parts = reads.map(|read| {
            let partition = read.as_ref().map_or(0, |read| read.place.0 as usize);
            Ok((partition, Some(pathseq_spooled(read)?.into())))
        });
        let parts = std::iter::once(Ok((0, None)))
            .chain(parts)
            .chain(std::iter::once(Ok((arguments.partitions - 1, None))));
        write_spark_partitions(parser, &cleared, sort_order.as_deref(), parts, &output)?;
    }
    Ok(None)
}

/// A read back from the ones that waited on disk.
fn pathseq_spooled(placed: std::io::Result<Placed>) -> Result<SortedRead, Thrown> {
    let lost = |error: String| Thrown::non_user(PORT_FAILURE, error);
    let read = placed.map_err(|error| lost(error.to_string()))?.read;
    read.ok_or_else(|| lost("a place with no read".to_string()))
}

/// A refusal inside a task, which Spark's exception carries by message.
fn pathseq_task_failure(message: String) -> Thrown {
    eprintln!("ERROR Executor - Exception in task 0.0 in stage 0.0 (TID 0)");
    Thrown::non_user("org.apache.spark.SparkException", message)
}

/// The check `GATKSparkTool.writeReads` opens with since 4.7.0.0: Disq writes only CRAM 3.1, so a
/// `.cram` output asking for 3.0 is refused, and `getCRAMVersion` refuses any other value first.
fn refuse_spark_cram_3_0(parser: &Parser, output: &str) -> Result<(), Thrown> {
    if !output.ends_with(".cram") {
        return Ok(());
    }
    let version = argument(parser, "output-cram-version").unwrap_or_else(|| "3.1".to_string());
    match version.trim() {
        "3.1" => Ok(()),
        "3.0" => Err(Thrown::user(
            "CRAM 3.0 output is not supported by GATK Spark tools.\n\
             The Spark CRAM writer can only produce CRAM 3.1, but '3.0' was requested via \
             --output-cram-version.\n\
             To write CRAM 3.0, use the equivalent non-Spark tool (e.g. PrintReads instead of \
             PrintReadsSpark); otherwise omit --output-cram-version (or set it to 3.1) to write \
             CRAM 3.1."
                .to_string(),
        )),
        _ => Err(Thrown::user(format!(
            "Bad input: Unsupported CRAM version '{version}'. Supported values are '3.0' and '3.1'."
        ))),
    }
}

/// `GATKSparkTool.writeReads` handed the output nobody named: since 4.7.0.0 its first line asks
/// that output whether it ends in `.cram`.
fn null_spark_tool_output() -> Thrown {
    Thrown::non_user(
        "java.lang.NullPointerException",
        "Cannot invoke \"String.endsWith(String)\" because \"outputFile\" is null".to_string(),
    )
}

/// `ReadsSparkSink.writeReads` handed the output nobody named.
fn null_pathseq_output() -> Thrown {
    Thrown::non_user(
        "java.lang.IllegalArgumentException",
        "Null object is not allowed here.".to_string(),
    )
}

/// `FindBadGenomicKmersSpark.runTool`: no reads are needed, and the reference is read whole.
pub fn find_bad_genomic_kmers_spark(parser: &Parser) -> Outcome {
    use gatk_tools::find_bad_genomic_kmers as kmers;
    let tool = "FindBadGenomicKmersSpark";
    resolve_read_filters(parser, tool)?;
    spark_context(parser)?;
    let dictionary = spark_reference_dictionary(parser)?.ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let inputs = arguments(parser, "input");
    if inputs.len() > 1 {
        return Err(Thrown::user(
            "Sorry, we only support a single reads input for for this spark tool.",
        ));
    }
    let reads = match inputs.first() {
        Some(input) => Some(spark_reads_header(parser, input)?.header().clone()),
        None => None,
    };
    interval_arguments(parser, &dictionary)?;
    if !flag(parser, "disable-sequence-dictionary-validation") {
        if let Some(reads) = &reads {
            validate_reference_against_reads(parser, &dictionary, reads)?;
        }
    }
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let k = number_or(parser, "k-size", 51);
    let max_dust = number_or(parser, "kmer-max-dust-score", 49);

    let illegal =
        |message: &str| Thrown::non_user("java.lang.IllegalArgumentException", message.to_string());
    if k == 0 {
        return Err(illegal("provided kmer size is zero"));
    }
    if i64::from(k) > kmers::REF_RECORD_LEN as i64 {
        // `start += effectiveRecLen` does not advance: the reference fills the heap.
        return Err(Thrown::non_user(
            "java.lang.OutOfMemoryError",
            "Java heap space",
        ));
    }
    let reference_path = argument(parser, "reference").expect("the dictionary came from it");
    let mut reference = open_reference(&reference_path)?;
    let mut contigs = Vec::new();
    for sequence in &dictionary.sequences {
        let bases = reference.query(&sequence.name, 1, sequence.length);
        contigs.push(bases);
    }
    let mut chunks = Vec::new();
    for bases in &contigs {
        kmers::chunk_contig(bases, k, &mut chunks);
    }
    if k < 0 {
        return Err(illegal("provided kmer size is non positive"));
    }
    if max_dust <= 0 {
        return Err(illegal("provided DUST filter score is non positive"));
    }
    let task_failure = |message: String| evidence_task_failure(&message);
    if k < 4 {
        return Err(task_failure(
            "org.broadinstitute.hellbender.exceptions.GATKException: kmer size must be at least 4 \
             for this filter to work properly."
                .to_string(),
        ));
    }
    const EVEN: &str = "Kmer length must be odd to canonicalize.";
    let mut kill_list = kmers::collect_ubiquitous_kmers(k, max_dust, kmers::MAX_KMER_FREQ, &chunks)
        .map_err(|failure| match failure {
            kmers::KmerFailure::EvenSize => {
                task_failure(format!("java.lang.IllegalArgumentException: {EVEN}"))
            }
            kmers::KmerFailure::Table(failed) => task_failure(format!(
                "java.lang.IllegalStateException: {}",
                failed.message()
            )),
            // Of the high-copy FASTA alone, which is read below.
            kmers::KmerFailure::EmptyLine => unreachable!("a reference has no empty line"),
        })?;
    if let Some(fasta) = argument(parser, "high-copy-fasta") {
        let lines = high_copy_lines(&fasta)?;
        let extra = kmers::process_fasta(&lines, k, max_dust).map_err(|failure| match failure {
            kmers::KmerFailure::EvenSize => illegal(EVEN),
            kmers::KmerFailure::EmptyLine => Thrown::non_user(
                "java.lang.StringIndexOutOfBoundsException",
                "String index out of range: 0",
            ),
            kmers::KmerFailure::Table(failed) => {
                Thrown::non_user("java.lang.IllegalStateException", failed.message())
            }
        })?;
        kill_list = kmers::uniquify(&kill_list, &extra).map_err(|failed| {
            Thrown::non_user("java.lang.IllegalStateException", failed.message())
        })?;
    }
    std::fs::write(&output, kmers::kmers_file(&kill_list, k)).map_err(|error| {
        Thrown::user(format!(
            "Couldn't write file {output} because Could not create file at path:{output} due to \
             {output} ({})",
            java_io_reason(&error)
        ))
    })?;
    Ok(None)
}

/// `BucketUtils.openFile` then `readLine`: a block compressed name is inflated, and each UTF-16 unit
/// outside ASCII is one character that is not a base.
fn high_copy_lines(path: &str) -> Result<Vec<Vec<u8>>, Thrown> {
    let bytes = std::fs::read(path).map_err(|error| {
        Thrown::user(format!(
            "Couldn't read file {path}. Error was: {path} ({})",
            java_io_reason(&error)
        ))
    })?;
    let bytes = if path.ends_with(".gz") || path.ends_with(".bgz") || path.ends_with(".bgzf") {
        let mut inflated = Vec::new();
        std::io::Read::read_to_end(
            &mut flate2::read::MultiGzDecoder::new(bytes.as_slice()),
            &mut inflated,
        )
        .map_err(|error| Thrown::user(format!("Couldn't read file {path}. Error was: {error}")))?;
        inflated
    } else {
        bytes
    };
    let text = String::from_utf8_lossy(&bytes);
    let mut lines = Vec::new();
    let mut line = Vec::new();
    let mut chars = text.encode_utf16().peekable();
    let mut pending = false;
    while let Some(unit) = chars.next() {
        pending = true;
        match unit {
            0x0a => {
                lines.push(std::mem::take(&mut line));
                pending = false;
            }
            0x0d => {
                if chars.peek() == Some(&0x0a) {
                    chars.next();
                }
                lines.push(std::mem::take(&mut line));
                pending = false;
            }
            unit if unit < 0x80 => line.push(unit as u8),
            _ => line.push(b'?'),
        }
    }
    if pending {
        lines.push(line);
    }
    Ok(lines)
}

/// What `FileInputStream` puts in the parentheses of its `FileNotFoundException`.
pub(crate) fn java_io_reason(error: &std::io::Error) -> &'static str {
    match error.kind() {
        std::io::ErrorKind::NotFound => "No such file or directory",
        std::io::ErrorKind::PermissionDenied => "Permission denied",
        std::io::ErrorKind::ReadOnlyFilesystem => "Read-only file system",
        _ => "Is a directory",
    }
}

/// `CollectAllelicCountsSpark.processAlignments`: `CollectAllelicCounts`' table, every locus of
/// every interval, over `LocusWalkerSpark`'s shards as in [`pileup_spark`].
pub fn collect_allelic_counts_spark(parser: &Parser) -> Outcome {
    let tool = "CollectAllelicCountsSpark";
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let mut reference = open_reference(&reference_path)?;

    let filter = read_filter(parser, &filters, &header)?;
    let shard_size = shard_size(parser, "read-shard-size", 10000)?;
    let shuffle = flag(parser, "shuffle");
    let contigs = all_contigs(Some(&reference), &header);
    let places = contig_places(&contigs, &header);
    let options = gatk_tools::locus_walker::Options {
        max_depth_per_sample: number_or(parser, "max-depth-per-sample", 0),
        emit_empty_loci: true,
        ..gatk_tools::locus_walker::Options::default()
    };

    // A locus at a time when nothing needs the shards themselves: no `--shuffle`, which asks
    // each shard for its own reads, no downsampling, no unplaced reads and one order of contigs. A
    // pileup at a locus is the same whichever shard asks for it, so the shards' loci in order are
    // the intervals' loci. A run with no read, or with one that no shard takes, is refused by the
    // whole-list path below, as is any other refusal.
    if !shuffle
        && gatk_tools::locus_walker::streams(&options)
        && !source.traverses_unmapped()
        && in_order(&places)
        && header_knows(&header, &intervals)
    {
        let minimum_base_quality = number_or(parser, "minimum-base-quality", 20).max(0) as u8;
        use std::io::Write;
        let mut rows = allelic_count_rows(parser)?;
        let (any, unshardable) = (std::cell::Cell::new(false), std::cell::Cell::new(false));
        let reads = gatk_tools::read_walker::traverse_iter(&source, &intervals, false, &filter)
            .map_err(reads_traversal_error)?
            .take_while(|read| {
                if let Ok(record) = read {
                    any.set(true);
                    unshardable.set(is_unshardable(record, &places, &header, shard_size));
                }
                !unshardable.get()
            });
        let done = gatk_tools::locus_walker::for_each_streamed(
            reads,
            &header,
            Some(&intervals),
            options,
            &|_| true,
            |one| match allelic_count_at(&mut reference, minimum_base_quality, &one) {
                Ok(count) => count.is_none_or(|count| writeln!(rows, "{count}").is_ok()),
                Err(_) => false,
            },
        );
        if done.is_ok() && any.get() && !unshardable.get() {
            let sample = sample_name(&header)?;
            return write_allelic_counts(&header, &sample, rows, &output);
        }
    }

    let records = gatk_tools::read_walker::traverse(&source, &intervals, &filter)
        .map_err(reads_traversal_error)?;
    let first = (records.first()).map(|read| place_of(read, &places, &header));
    first_refusal(
        parser,
        first,
        &intervals,
        shard_size,
        input_splits(parser),
        (1, 1),
    )?;
    // `getDownsamplingInfo`, asked for once the shards are cut and before the tool's own work.
    options
        .downsampling_info()
        .map_err(super::locus_traversal_error)?;
    let sample = sample_name(&header)?;
    if !shuffle && !header_knows(&header, &intervals) {
        return Err(evidence_task_failure(NO_COMPARISON));
    }
    let mut shards = locus_shards(&contigs, &intervals, shard_size, &header, &records, shuffle)?;
    // `AbstractLocatableCollection.sortRecords`, by the reads' dictionary.
    shards.sort_by_cached_key(|(shard, _)| {
        let contig = (header.sequences.iter()).position(|known| known.name == shard.contig);
        (contig, shard.start)
    });
    let mut applied = Vec::new();
    for (shard, own) in &shards {
        applied.extend(
            gatk_tools::locus_walker::traverse(
                own.as_ref().unwrap_or(&records),
                &header,
                None,
                Some(std::slice::from_ref(shard)),
                options,
                &|_| true,
            )
            .map_err(|error| locus_task_failure(shuffle, error))?,
        );
    }
    allelic_counts_table(parser, &header, &mut reference, &applied, &sample, &output)
}

/// `PrintReadsSpark.runTool`: the filtered reads, unsorted, through `ReadsSparkSink` and Disq.
///
/// The header reaches the writer through Kryo, which rebuilds `@HD` with a group order: `GO:none`
/// when the input named none, placed before `SO`. Disq then writes one of two layouts:
///
/// * `--sharded-output`: a directory holding `part-r-00000.bam`, header and records in one BGZF
///   stream and its terminator, beside an empty `_SUCCESS`. No index is written for a directory.
/// * otherwise one file assembled from parts: the header compressed ALONE, then the records'
///   own stream, then a single terminator; `.bai` and `.sbi` are named by APPENDING to the output.
///
/// Both deflate at GATKConfig's level with the deflater `--use-jdk-deflater` chooses.
pub fn print_reads_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "PrintReadsSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let filter = read_filter(parser, &filters, &header)?;
    let traversal: Traversal = (&source, &intervals, &filter);
    refuse_spark_cram_3_0(parser, &output)?;
    // `writeReads(ctx, output, reads, header, false)`: PrintReadsSpark asks for no sort.
    if looks_at_no_more(&filters) {
        write_spark_untouched(parser, &header, traversal, &output)?;
    } else {
        let cuts = written_cuts(parser, traversal, &output)?;
        let records = traversed(traversal).map_err(write_job)?;
        write_spark_streamed(parser, &header, records, &output, cuts)?;
    }
    Ok(None)
}

/// `BwaSparkEngine`: its header, and BWA over one partition of reads.
///
/// `header` is the reads' when it has a dictionary, otherwise the reference's, and the image is
/// the one named, otherwise the reference's own. A paired run takes every read and refuses any
/// order but `queryname`.
fn bwa_engine(parser: &Parser, header: &SamHeader) -> Result<(SamHeader, String), Thrown> {
    let reference = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let mut aligned_header = header.clone();
    if aligned_header.sequences.is_empty() {
        if let Some(dictionary) = spark_reference_dictionary(parser)? {
            aligned_header.sequences = dictionary.sequences;
        }
    }
    let image = match argument(parser, "bwa-mem-index-image") {
        Some(image) => image,
        None => {
            // `ctx.addFile`, which looks before anything runs.
            let image = format!("{reference}.img");
            if !std::path::Path::new(&image).exists() {
                let absolute = std::path::absolute(&image)
                    .map_or(image.clone(), |path| path.display().to_string());
                return Err(Thrown::non_user(
                    "java.io.FileNotFoundException",
                    format!("File file:{absolute} does not exist"),
                ));
            }
            image
        }
    };
    Ok((aligned_header, image))
}

/// `new ReadAligner`, which the executor makes before it takes a read: the image, unless the
/// aligner refuses.
fn bwa_aligner(paired: bool, image: &str, header: &SamHeader) -> Result<Vec<u8>, Thrown> {
    // `BwaMemIndexCache.getInstance` comes first in the constructor, in the executor.
    let bytes = std::fs::read(image)
        .ok()
        .filter(|bytes| !bytes.is_empty())
        .ok_or_else(|| {
            evidence_task_failure(&format!(
                "cannot read the image file '{image}': is empty or is not readable"
            ))
        })?;
    if paired && header.attributes.get("SO") != Some("queryname") {
        return Err(evidence_task_failure(
            "Input must be queryname sorted unless you use single-ended alignment mode.",
        ));
    }
    Ok(bytes)
}

/// `ReadAligner`, past its construction.
///
/// Single-end alignment filters first. Paired alignment filters after, since a filter does not
/// know about pairs, which is how a supplementary line of a pair never reaches the output.
fn bwa_align<'a>(
    (source, intervals, filter): Traversal<'a>,
    paired: bool,
    aligner: Vec<u8>,
    header: &'a SamHeader,
) -> Result<impl Iterator<Item = Result<BamRecord, Thrown>> + 'a, Thrown> {
    use gatk_tools::bwa_aligner::{align, AlignError};
    let failure = |error| match error {
        AlignError::Read(thrown) => thrown,
        AlignError::Aligner(message) => evidence_task_failure(&message),
    };
    let reads = move || match paired {
        true => traversed((source, intervals, &|_| true)),
        false => traversed((source, intervals, filter)),
    };
    let aligned = align(reads, paired, aligner, header, bwa_threads()).map_err(failure)?;
    Ok(aligned
        .filter(move |read| !paired || read.as_ref().map_or(true, filter))
        .map(move |read| read.map_err(failure)))
}

/// `BwaSpark.runTool`: BWA over the reads, in one partition, sorted back to the header.
pub fn bwa_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "BwaSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let (aligned_header, image) = bwa_engine(parser, &header)?;
    let filter = read_filter(parser, &filters, &aligned_header)?;
    let paired = !flag(parser, "single-end-alignment");
    let aligner = bwa_aligner(paired, &image, &aligned_header)?;
    let traversal: Traversal = (&source, &intervals, &filter);
    let aligned = bwa_align(traversal, paired, aligner, &aligned_header)?;
    // The sink's argument after the parts directory is `shardedOutput`: a single file is not sorted,
    // which leaves each read's primary line ahead of the supplementary one the comparator would move.
    write_aligned_reads(
        parser,
        &aligned_header,
        aligned,
        &output,
        flag(parser, "sharded-output"),
    )?;
    Ok(None)
}

/// `BwaAndMarkDuplicatesPipelineSpark.runTool`: paired alignment, the tool's filter, and
/// `MarkDuplicatesSpark.mark` with a default `OpticalDuplicateFinder`, written in the header's own
/// order: this pipeline never sets it to coordinate, and removes nothing whatever it is asked.
pub fn bwa_and_mark_duplicates_pipeline_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "BwaAndMarkDuplicatesPipelineSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let (aligned_header, image) = bwa_engine(parser, &header)?;
    let filter = read_filter(parser, &filters, &aligned_header)?;
    let aligner = bwa_aligner(true, &image, &aligned_header)?;
    let traversal: Traversal = (&source, &intervals, &filter);
    let aligned = bwa_align(traversal, true, aligner, &aligned_header)?;
    let aligned = scratch_reads(parser, &aligned_header, false, aligned)?;
    let glance = |_, fields| -> Result<Glances<'_, Thrown>, Thrown> {
        let reads =
            glanced(&[], (&aligned, &[], &|_| true), fields).map_err(reads_traversal_error)?;
        Ok(Box::new(
            reads.map(|read| read.map_err(reads_traversal_error)),
        ))
    };
    let reads =
        |_| -> Result<Reads<'_>, Thrown> { Ok(Box::new(traversed((&aligned, &[], &|_| true))?)) };
    // One partition of names together.
    let (mut answers, _) = mark_verdicts(
        parser,
        &aligned_header,
        true,
        (1, &mut |at, _| at),
        (&glance, &reads),
        mark_arguments(parser, parser, false, None, 100),
        |failure| evidence_task_failure(&failure.message),
    )?;
    let marked = (0..).zip(reads(0)?).map(|(ordinal, record)| {
        let mut record = record?;
        answers.mark(ordinal, &mut record);
        Ok(record)
    });
    write_aligned_reads(
        parser,
        &aligned_header,
        marked,
        &output,
        !flag(parser, "sharded-output"),
    )?;
    Ok(None)
}

/// Why `PSBwaAligner.apply` failed, inside its task.
fn pathseq_align_failure(error: gatk_tools::bwa_aligner::AlignError<Thrown>) -> Thrown {
    match error {
        gatk_tools::bwa_aligner::AlignError::Read(thrown) => thrown,
        gatk_tools::bwa_aligner::AlignError::Aligner(message) => pathseq_task_failure(message),
    }
}

/// `PSBwaAligner`'s setters, as `bwa mem` spells them.
fn pathseq_bwa_options(parser: &Parser) -> gatk_tools::bwa_aligner::AlignerOptions {
    gatk_tools::bwa_aligner::AlignerOptions {
        max_xa_hits: Some(number_or(parser, "max-alternate-hits", 5000)),
        min_seed_length: Some(number_or(parser, "microbe-min-seed-length", 19)),
        score_threshold: Some(number_or(parser, "bwa-score-threshold", 30)),
    }
}

/// `BwaMemIndexCache.getInstance`, in the executor.
fn bwa_image(image: &str) -> Result<Vec<u8>, Thrown> {
    std::fs::read(image)
        .ok()
        .filter(|bytes| !bytes.is_empty())
        .ok_or_else(|| {
            pathseq_task_failure(format!(
                "cannot read the image file '{image}': is empty or is not readable"
            ))
        })
}

/// `PSBwaUtils.removeUnmappedHeaderSequences`: the contigs some read landed on, in the order they
/// were first met.
#[derive(Default)]
struct UsedSequences {
    seen: std::collections::HashSet<i32>,
    met: Vec<i32>,
}

impl UsedSequences {
    fn see(&mut self, read: &BamRecord) {
        if !gatk_engine::read::is_unmapped(read) && self.seen.insert(read.reference_index) {
            self.met.push(read.reference_index);
        }
    }

    /// Leaves `header` those contigs, in the order `distinct` over `partitions` partitions collects
    /// them, and moves a read to the shorter dictionary.
    fn keep(self, header: &mut SamHeader, partitions: usize) -> impl Fn(&mut BamRecord) {
        let hash = |name: &String| gatk_engine::java_hash::string_hash_code(name);
        let mut buckets: Vec<Vec<(String, usize)>> = vec![Vec::new(); partitions];
        for met in self.met {
            let at = usize::try_from(met).unwrap_or(usize::MAX);
            if let Some(sequence) = header.sequences.get(at) {
                let bucket = hash(&sequence.name).rem_euclid(partitions as i32) as usize;
                buckets[bucket].push((sequence.name.clone(), at));
            }
        }
        let kept: Vec<usize> = buckets
            .into_iter()
            .flat_map(|names| gatk_tools::sv_discovery::append_only_group(names, hash))
            .map(|(_, at)| at[0])
            .collect();
        let mut moved = vec![-1; header.sequences.len()];
        for (to, from) in kept.iter().enumerate() {
            moved[*from] = to as i32;
        }
        header.sequences = kept
            .into_iter()
            .map(|at| header.sequences[at].clone())
            .collect();
        let moved = move |index: i32| {
            let index = usize::try_from(index).ok();
            index
                .and_then(|index| moved.get(index))
                .map_or(-1, |to| *to)
        };
        move |read| {
            read.reference_index = moved(read.reference_index);
            read.mate_reference_index = moved(read.mate_reference_index);
        }
    }
}

/// A partition of `PathSeq`'s reads by the template, two reads of the paired ones, each scored on
/// its way.
fn pathseq_scored<'a, 'b, R: Iterator<Item = Result<BamRecord, Thrown>>>(
    scorer: &'a RefCell<gatk_tools::pathseq_score::Scorer<'b>>,
    mut reads: R,
    paired: bool,
) -> impl Iterator<Item = Result<BamRecord, Thrown>> + use<'a, 'b, R> {
    use gatk_tools::pathseq_score::ScoreError;
    let mut scored = Vec::new().into_iter();
    std::iter::from_fn(move || loop {
        if let Some(read) = scored.next() {
            return Some(Ok(read));
        }
        let template = reads.by_ref().take(1 + usize::from(paired)).collect();
        let mut template: Vec<BamRecord> = match template {
            Ok(template) => template,
            Err(thrown) => return Some(Err(thrown)),
        };
        if template.is_empty() {
            scorer.borrow_mut().end_partition();
            return None;
        }
        if let Err(error) = scorer.borrow_mut().score(&mut template, paired) {
            return Some(Err(pathseq_task_failure(match error {
                ScoreError::BadInput(message) => format!("Bad input: {message}"),
                ScoreError::Other { message, .. } => message,
            })));
        }
        scored = template.into_iter();
    })
}

/// What `PathSeqScoreSpark`'s arguments tell the scorer.
fn pathseq_scoring<'a>(
    parser: &Parser,
    contigs: &'a [String],
    database: &'a gatk_tools::pathseq_score::TaxonomyDatabase,
) -> gatk_tools::pathseq_score::Scoring<'a> {
    gatk_tools::pathseq_score::Scoring {
        contigs,
        database,
        min_identity: double_or(parser, "min-score-identity", 0.90),
        identity_margin: double_or(parser, "identity-margin", 0.02),
        divide_by_genome_length: flag(parser, "divide-by-genome-length"),
        not_normalized_by_kingdom: flag(parser, "not-normalized-by-kingdom"),
    }
}

/// `ParallelCopyGCSDirectoryIntoHDFSSpark.runTool`: what a machine with neither service can see.
pub fn parallel_copy_gcs_directory_into_hdfs_spark(parser: &Parser) -> Outcome {
    spark_startup_without_reads(parser, "ParallelCopyGCSDirectoryIntoHDFSSpark")?;
    let input = argument(parser, "input-gcs-path").expect("a required argument");
    if !input.starts_with("gs://") {
        return Err(Thrown::user(format!("Input path {input} is not a GCS URI")));
    }
    let output = argument(parser, "output-hdfs-directory").expect("a required argument");
    if !output.starts_with("hdfs://") {
        return Err(Thrown::user(format!(
            "Output directory {output} is not an HDFS URI"
        )));
    }
    Err(Thrown::non_user(
        PORT_LIMITATION,
        "ParallelCopyGCSDirectoryIntoHDFSSpark needs a Google Cloud Storage and an HDFS, which \
         this port does not reach. This message is the port's own and not GATK's.",
    ))
}

/// `PathSeqBwaSpark.runTool`: each input aligned on its own and written with only the contigs its
/// reads landed on.
pub fn pathseq_bwa_spark(parser: &Parser) -> Outcome {
    use gatk_tools::bwa_aligner::{align_for_pathseq, Index};
    let tool = "PathSeqBwaSpark";
    spark_startup_without_reads(parser, tool)?;
    if !arguments(parser, "input").is_empty() {
        return Err(bad_input(
            "Please use --paired-input or --unpaired-input instead of --input".to_string(),
        ));
    }
    for output in ["paired-output", "unpaired-output"] {
        if argument(parser, output).is_some_and(|path| !path.ends_with(".bam")) {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "Only BAM output is supported",
            ));
        }
    }
    let image = argument(parser, "microbe-bwa-image").expect("a required argument");
    let options = pathseq_bwa_options(parser);
    let mut index: Option<Rc<Index>> = None;
    let mut loaded = false;
    for (input, output, paired) in [
        ("paired-input", "paired-output", true),
        ("unpaired-input", "unpaired-output", false),
    ] {
        let Some(path) = argument(parser, input) else {
            continue;
        };
        if !std::path::Path::new(&path).exists() {
            continue;
        }
        loaded = true;
        let source = spark_reads_header(parser, &path)?;
        let mut header = source.header().clone();
        if !header.sequences.is_empty() {
            return Err(bad_input(
                "Input BAM should be unaligned, but found one or more sequences in the header."
                    .to_string(),
            ));
        }
        header.sequences = pathseq_microbe_dictionary(parser)?;
        if paired && header.attributes.get("SO") != Some("queryname") {
            return Err(bad_input(
                "Paired input BAM must be sorted by queryname".to_string(),
            ));
        }
        let index = || {
            if index.is_none() {
                index = Some(Rc::new(Index::new(bwa_image(&image)?)));
            }
            Ok(index.clone().expect("just made"))
        };
        let reads = || traversed((&source, &[], &|_| true));
        let threads = bwa_threads();
        let aligned = align_for_pathseq(reads, paired, index, &header, &options, threads)
            .map_err(pathseq_align_failure)?;
        // The header names what they landed on, so they wait for it.
        let mut used = UsedSequences::default();
        let aligned = aligned.map(|read| {
            let read = read.map_err(pathseq_align_failure)?;
            used.see(&read);
            Ok(read)
        });
        let aligned = take_reads(parser, None, aligned, &path)?;
        let moved = used.keep(&mut header, 1);
        let output = argument(parser, output).ok_or_else(null_pathseq_output)?;
        let reducers = pathseq_reducers(parser, &path);
        let aligned = taken_records(aligned, &path)?.map(|read| {
            let mut read = read?;
            moved(&mut read);
            Ok(read)
        });
        write_pathseq_bam(parser, &header, aligned, &output, reducers)?;
    }
    if !loaded {
        return Err(bad_input(
            "No reads were loaded. Ensure --paired-input and/or --unpaired-input are set and valid."
                .to_string(),
        ));
    }
    Ok(None)
}

/// `SortSamSpark.runTool`: every read, the header's `SO` set to `--sort-order`, then `writeReads`
/// asked to sort to the header.
///
/// The tool sorts nothing itself. `ReadsSparkSink` sorts the `SAMRecord`s with the comparator the
/// header's order names, `HeaderlessSAMRecordCoordinateComparator` or htsjdk's
/// `SAMRecordQueryNameComparator`, and the reads keep `ALLOW_ALL_READS`, so nothing is dropped.
pub fn sort_sam_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "SortSamSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let filter = read_filter(parser, &filters, &header)?;
    let filter: &dyn Fn(&BamRecord) -> bool = &filter;
    // `SparkSortOrder`'s two constants, which Barclay has already checked; an enum, so read as a
    // scalar rather than as text.
    let order = scalar(parser, "sort-order").unwrap_or_else(|| "coordinate".to_string());
    let mut sorted = header.clone();
    sorted.set_sort_order(&order);
    let traversal = (&source, &intervals[..], filter);
    let mut lean = looks_at_no_more(&filters).then(|| Lean::new(NO_BASES));
    let next = move |records: &mut Records| match &mut lean {
        Some(lean) => records.next_as_read(lean, lean_record::unchanged),
        None => (records.next_alone()).map(|record| record.map(AsRead::from)),
    };
    refuse_spark_cram_3_0(parser, &output)?;
    let (records, sketch) =
        sketched_reads(parser, &sorted, traversal, 15, next).map_err(write_job)?;
    write_spark_sorted(parser, &sorted, records, &output, Some(sketch))?;
    Ok(None)
}

/// `getOutputMap`: where each read group goes, or the one file for all of them under `None`.
///
/// `customCommandLineValidation` runs `validateOutputParams` over the same arguments and never looks
/// at the list it returns, so a bad combination only fails when the tool reaches this.
fn revert_output_files(
    parser: &Parser,
    groups: &[String],
    extension: &str,
) -> Result<Vec<(Option<String>, String)>, Thrown> {
    let output = argument(parser, "output");
    if !flag(parser, "output-by-readgroup") {
        // `IOUtils.getPath(null)`, on a command line that named only `--output-map`.
        let output = output.ok_or_else(|| {
            Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "Null object is not allowed here.",
            )
        })?;
        return Ok(vec![(None, output)]);
    }
    let Some(map) = argument(parser, "output-map") else {
        // Barclay's mutex guarantees one of the two, and `Paths.get(outputDir, fileName)` joins them.
        let directory = output.unwrap_or_default();
        return in_hash_map_order(
            groups
                .iter()
                .map(|id| {
                    let path = std::path::Path::new(&directory).join(format!("{id}{extension}"));
                    (Some(id.clone()), path.display().to_string())
                })
                .collect(),
        );
    };

    // `createOutputMapFromFile` through `TableCodec(null)`: the first line names the columns, any
    // white space separates them, and `#` and `track` lines are no rows.
    let text = std::fs::read_to_string(&map).map_err(|_| {
        Thrown::non_user(
            "htsjdk.tribble.TribbleException$MalformedFeatureFile",
            format!(
                "Unable to create BasicFeatureReader using feature file , for input source: {map}"
            ),
        )
    })?;
    let mut lines = text.lines();
    let columns: Vec<&str> = lines.next().unwrap_or("").split_whitespace().collect();
    let column = |name: &str| {
        columns
            .iter()
            .position(|column| *column == name)
            .ok_or_else(|| {
                Thrown::non_user(
                    "java.lang.IllegalArgumentException",
                    format!("We don't have a column named {name}"),
                )
            })
    };
    let mut files: Vec<(Option<String>, String)> = Vec::new();
    for line in lines.filter(|line| !line.starts_with('#') && !line.starts_with("track")) {
        let (id_at, output_at) = (column("READ_GROUP_ID")?, column("OUTPUT")?);
        let fields: Vec<&str> = line.split_whitespace().collect();
        // `row.get(name)` indexes the row's array, the group's column first.
        let field = |at: usize| {
            fields.get(at).ok_or_else(|| {
                Thrown::non_user(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {at} out of bounds for length {}", fields.len()),
                )
            })
        };
        let (id, file) = (field(id_at)?, field(output_at)?);
        // A `HashMap`, so a later row of the same group wins.
        // `HashMap.put` replaces the value and keeps the key where it was.
        match files
            .iter_mut()
            .find(|(group, _)| group.as_deref() == Some(*id))
        {
            Some(entry) => entry.1 = file.to_string(),
            None => files.push((Some(id.to_string()), file.to_string())),
        }
    }
    in_hash_map_order(files)
}

/// The groups' files in the order the reference's `HashMap` iterates them, which is the order
/// `outputMap` prints in and the order the files are written.
fn in_hash_map_order(
    files: Vec<(Option<String>, String)>,
) -> Result<Vec<(Option<String>, String)>, Thrown> {
    let keys: Vec<String> = files
        .iter()
        .map(|(group, _)| group.clone().unwrap_or_default())
        .collect();
    let order = gatk_engine::java_hash::hash_set_order(&keys).map_err(|error| {
        Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "a HashMap order this port has not measured: {error}. This message is the \
                 port's own and not GATK's."
            ),
        )
    })?;
    Ok(order
        .iter()
        .filter_map(|key| {
            files
                .iter()
                .find(|(group, _)| group.as_deref() == Some(key.as_str()))
                .cloned()
        })
        .collect())
}

/// `new SAMFileHeader()` with what `createOutHeader` carries over, and the read groups it is given.
fn revert_out_header(
    header: &SamHeader,
    sort_order: &str,
    groups: &[htsjdk_bam::header::ReadGroup],
    keep_alignment: bool,
) -> SamHeader {
    let mut out = SamHeader::default();
    out.set_sort_order(sort_order);
    if keep_alignment {
        out.sequences = header.sequences.clone();
        out.programs = header.programs.clone();
    }
    out.read_groups = groups.to_vec();
    out
}

/// `f` of the read group a record names, with its other tags left undecoded.
fn read_group_of<T>(record: &BamRecord, f: impl FnOnce(Option<&str>) -> T) -> T {
    record.tags.with_str(htsjdk_bam::tag::Tag::new(b"RG"), f)
}

const REVERSE: u16 = 0x10;
const DUPLICATE: u16 = 0x400;

/// The flags `RevertSamSpark` leaves a read whose alignment goes.
fn reverted_flags(flags: u16, keep_duplicates: bool) -> u16 {
    const PAIRED: u16 = 0x1;
    const PROPER_PAIR: u16 = 0x2;
    const UNMAPPED: u16 = 0x4;
    const MATE_UNMAPPED: u16 = 0x8;
    const MATE_REVERSE: u16 = 0x20;
    const SECONDARY: u16 = 0x100;

    let duplicate = if keep_duplicates { 0 } else { DUPLICATE };
    let cleared = REVERSE | SECONDARY | PROPER_PAIR | MATE_REVERSE | duplicate;
    (flags | UNMAPPED | PAIRED | MATE_UNMAPPED) & !cleared
}

/// `RevertSamSpark.revertReads`, one record.
///
/// Not Picard's `RevertSam`: `setMateIsUnplaced` marks every read paired on its way, and
/// supplementary reads are neither dropped nor unflagged.
fn revert_record(
    record: &mut BamRecord,
    restore_qualities: bool,
    keep_duplicates: bool,
    keep_alignment: bool,
    attributes: &[String],
) -> Result<(), Thrown> {
    use htsjdk_bam::tag::{Tag, TagValue};

    if restore_qualities {
        // An empty `OQ` is none, and stays on the read.
        let original = gatk_tools::spark_metrics::original_qualities(record)
            .map_err(|message| evidence_task_failure(&message))?;
        if let Some(original) = original {
            record.base_qualities = original;
            record.tags.remove(Tag::new(b"OQ"));
        }
    }
    let flags = record.flags;
    if keep_alignment {
        if !keep_duplicates {
            record.flags &= !DUPLICATE;
        }
        return Ok(());
    }
    if flags & REVERSE != 0 {
        // `SAMRecord.reverseComplement(true)`, whose default lists name these four tags.
        htsjdk_bam::sequence::reverse_complement(&mut record.read_bases);
        htsjdk_bam::sequence::reverse_qualities(&mut record.base_qualities);
        for name in [b"E2", b"SQ"] {
            let text = record.tags.with_str(Tag::new(name), |text| {
                text.map(|text| {
                    let mut bytes = text.as_bytes().to_vec();
                    htsjdk_bam::sequence::reverse_complement(&mut bytes);
                    String::from_utf8_lossy(&bytes).into_owned()
                })
            });
            if let Some(text) = text {
                record.tags.insert(Tag::new(name), TagValue::Str(text));
            }
        }
        for name in [b"OQ", b"U2"] {
            let text = record.tags.with_str(Tag::new(name), |text| {
                text.map(|text| text.chars().rev().collect::<String>())
            });
            if let Some(text) = text {
                record.tags.insert(Tag::new(name), TagValue::Str(text));
            }
        }
    }
    record.flags = reverted_flags(flags, keep_duplicates);
    record.reference_index = -1;
    record.alignment_start = 0;
    record.mapping_quality = 0;
    record.cigar = Default::default();
    // `setCigar` drops the bytes read, whether or not there was a cigar.
    record.tags.forget_raw();
    record.inferred_insert_size = 0;
    record.mate_reference_index = -1;
    record.mate_alignment_start = 0;
    for name in attributes {
        // `ReadUtils.assertAttributeNameIsLegal`, inside a task.
        let bytes = name.as_bytes();
        let legal =
            bytes.len() == 2 && bytes[0].is_ascii_alphabetic() && bytes[1].is_ascii_alphanumeric();
        if !legal {
            return Err(Thrown::non_user(
                PORT_LIMITATION,
                format!(
                    "Read attribute {name} invalid: the reference fails this inside a Spark task, \
                     which this port does not reproduce. This message is the port's own and not \
                     GATK's."
                ),
            ));
        }
        record.tags.remove(Tag::new(&[bytes[0], bytes[1]]));
    }
    Ok(())
}

/// `QualityEncodingDetector.detect` over one read group's first 10000 reads, for a SAM file:
/// whether its qualities need the Illumina offset taken off.
///
/// `generateBestGuess` reduces to this because the schemes' ranges cannot leave `Standard` beside
/// another format: it needs an ASCII value below 59, which Solexa and Illumina both exclude. All
/// `I` qualities therefore read as Illumina, and that is what the reference does with them.
struct QualityRange {
    reads: u32,
    lowest: u8,
    highest: u8,
    standard: bool,
    /// What [`not_shuffled`] says of the first read it refuses: the 10000 come to the driver encoded.
    refused: Option<String>,
}

impl QualityRange {
    const NONE: Self = QualityRange {
        reads: 0,
        lowest: u8::MAX,
        highest: 0,
        standard: false,
        refused: None,
    };

    fn is_whole(&self) -> bool {
        self.reads == 10000
    }

    fn observe(&mut self, qualities: &[u8]) {
        self.reads += 1;
        let mut see = |ascii: u8| {
            self.lowest = self.lowest.min(ascii);
            self.highest = self.highest.max(ascii);
            self.standard |= (33..=58).contains(&ascii);
        };
        // `getBaseQualityString`, where absent qualities are the one character `*`.
        if qualities.is_empty() {
            see(b'*');
        }
        qualities.iter().for_each(|quality| see(quality + 33));
    }

    fn offset_applies(&self) -> Result<bool, Thrown> {
        if self.reads == 0 {
            return Ok(false);
        }
        if let Some(message) = &self.refused {
            return Err(evidence_task_failure(message));
        }
        let in_range = |low: u8| self.lowest >= low && self.highest <= 126;
        if self.standard && in_range(33) {
            return Ok(false);
        }
        if in_range(59) {
            return Ok(true);
        }
        Err(Thrown::non_user(
            "htsjdk.samtools.SAMException",
            "The quality format cannot be determined: all formats were excluded.",
        ))
    }
}

/// `RevertSamSpark.sanitize` past its sort: each run of one name in a partition judged alone, and
/// the reads of the `illumina` read groups brought down to Phred.
fn sanitized(
    parts: impl Iterator<Item = Part>,
    keep_first: bool,
    illumina: std::collections::HashSet<String>,
) -> impl Iterator<Item = Part> {
    let mut parts = parts.peekable();
    let mut admitted = Vec::new().into_iter();
    let mut opened = None;
    std::iter::from_fn(move || loop {
        if let Some((partition, read)) = admitted.next() {
            return Some(lowered(read, &illumina).map(|read| (partition, Some(read))));
        }
        // A partition is opened by its first read, which may not be kept.
        let partition = match parts.peek()? {
            Ok((partition, Some(_))) => *partition,
            _ => return parts.next(),
        };
        if opened.replace(partition) != Some(partition) {
            return Some(Ok((partition, None)));
        }
        let mut run: Vec<SortedRead> = Vec::new();
        while let Some(Ok((_, Some(read)))) = parts.next_if(|part| match part {
            Ok((at, Some(Written::Sorted(read)))) => {
                *at == partition && run.first().is_none_or(|first| first.name() == read.name())
            }
            _ => false,
        }) {
            run.push(read.into());
        }
        let kept: Vec<_> = admit(run, keep_first)
            .into_iter()
            .map(|read| (partition, read))
            .collect();
        admitted = kept.into_iter();
    })
}

/// Which reads of one name `RevertSamSpark.sanitize` keeps.
fn admit(mut run: Vec<SortedRead>, keep_first: bool) -> Vec<SortedRead> {
    const FIRST: u16 = 0x40;
    const SECOND: u16 = 0x80;
    const PAIRED: u16 = 0x1;

    let is = |read: &SortedRead, flag: u16| read.flags() & PAIRED != 0 && read.flags() & flag != 0;
    let count = |flag: u16| run.iter().filter(|read| is(read, flag)).count();
    let (firsts, seconds) = (count(FIRST), count(SECOND));
    let unpaired = run.iter().filter(|read| read.flags() & PAIRED == 0).count();
    let first_of =
        |wanted: &dyn Fn(&SortedRead) -> bool| run.iter().find(|read| wanted(read)).cloned();
    if firsts > 0 || seconds > 0 {
        if firsts == 1 && seconds == 1 {
            return run;
        }
        if keep_first && firsts >= 1 && seconds >= 1 {
            return [FIRST, SECOND]
                .into_iter()
                .filter_map(|flag| first_of(&|read| is(read, flag)))
                .collect();
        }
        return Vec::new();
    }
    if unpaired > 1 {
        if !keep_first {
            return Vec::new();
        }
        run = first_of(&|read| read.flags() & PAIRED == 0)
            .into_iter()
            .collect();
    }
    run
}

/// `ILLUMINA_TO_PHRED_SUBTRAHEND` off the read's qualities, if its group is one of `illumina`.
/// Solexa's lowest values go negative, which `setBaseQualities` refuses inside a task.
fn lowered(
    read: SortedRead,
    illumina: &std::collections::HashSet<String>,
) -> Result<Written, Thrown> {
    if illumina.is_empty() {
        return Ok(Written::Sorted(read));
    }
    let mut record = read.into_record();
    if read_group_of(&record, |id| id.is_some_and(|id| illumina.contains(id))) {
        for quality in &mut record.base_qualities {
            *quality = quality.checked_sub(31).ok_or_else(|| {
                let below = i32::from(*quality) - 31;
                Thrown::non_user(
                    "org.apache.spark.SparkException",
                    format!("Base quality score {below} is invalid"),
                )
            })?;
        }
    }
    Ok(record.into())
}

/// `RevertSamSpark.runTool`.
///
/// Its `--remove-duplicate-information` KEEPS the flags, as the field behind it is named, and
/// without `--remove-default-attributes-to-clear` no default tag is cleared. With it the list is
/// the unmodifiable defaults, and the `addAll` that follows always throws.
pub fn revert_sam_spark(parser: &Parser) -> Outcome {
    // `customCommandLineValidation`, while the command line is parsed.
    let sanitize = flag(parser, "sanitize");
    let keep_first = flag(parser, "keep-first-duplicate");
    if !sanitize && keep_first {
        return Err(Thrown::command_line(
            "Command Line Validation failed:'keepFirstDuplicate' cannot be used without 'sanitize'",
        ));
    }

    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "RevertSamSpark")?;
    let filter = read_filter(parser, &filters, &header)?;

    // `validateHeaderOverrides`, then the overrides on the driver's header.
    let sample = argument(parser, "sample-alias");
    let library = argument(parser, "library-name");
    if sample.is_some() || library.is_some() {
        let groups = &header.read_groups;
        let same = |value: fn(&htsjdk_bam::header::ReadGroup) -> Option<&str>| {
            groups
                .windows(2)
                .all(|pair| value(&pair[0]) == value(&pair[1]))
        };
        if sample.is_some() && !same(|group| group.attributes.get("SM")) {
            return Err(Thrown::user(
                "Read groups have multiple values for sample.  A value for sampleAlias cannot be \
                 supplied.",
            ));
        }
        if library.is_some() && !same(|group| group.attributes.get("LB")) {
            return Err(Thrown::user(
                "Read groups have multiple values for library name.  A value for library name \
                 cannot be supplied.",
            ));
        }
    }
    let mut driver = header.clone();
    for group in &mut driver.read_groups {
        if let Some(sample) = &sample {
            group.attributes.set("SM", sample);
        }
        if let Some(library) = &library {
            group.attributes.set("LB", library);
        }
    }

    // `getDefaultExtension`, by the first input's name in either case, as `IOPath.hasExtension`.
    let extension = match scalar(parser, "output-by-readgroup-file-format").as_deref() {
        Some("sam") => ".sam",
        Some("bam") => ".bam",
        Some("cram") => ".cram",
        _ => match arguments(parser, "input")
            .first()
            .map(|input| input.to_lowercase())
        {
            Some(input) if input.ends_with(".sam") => ".sam",
            Some(input) if input.ends_with(".cram") => ".cram",
            _ => ".bam",
        },
    };
    let ids: Vec<String> = driver.read_groups.iter().map(|g| g.id.clone()).collect();
    let files = revert_output_files(parser, &ids, extension)?;

    let sort_order = scalar(parser, "sort-order").unwrap_or_else(|| "queryname".to_string());
    let keep_alignment = flag(parser, "keep-alignment-information");
    if flag(parser, "output-by-readgroup") && driver.read_groups.is_empty() {
        return Err(Thrown::user("The header is missing its read group map"));
    }
    if flag(parser, "output-by-readgroup") {
        // `assertAllReadGroupsMapped`.
        for id in &ids {
            if !files.iter().any(|(group, _)| group.as_ref() == Some(id)) {
                let map: Vec<String> = files
                    .iter()
                    .map(|(group, file)| format!("{}={file}", group.as_deref().unwrap_or("null")))
                    .collect();
                return Err(Thrown::non_user(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!(
                        "Read group id {id} not found in outputMap {{{}}}",
                        map.join(", ")
                    ),
                ));
            }
        }
    }
    if flag(parser, "remove-default-attributes-to-clear") {
        return Err(Thrown {
            failure: Failure::Other,
            exception: "java.lang.UnsupportedOperationException",
            message: None,
        });
    }

    let attributes = arguments(parser, "attributes-to-clear");
    let restore = !flag(parser, "dont-restore-original-qualities");
    let keep_duplicates = flag(parser, "remove-duplicate-information");
    let illegal = |name: &String| {
        let bytes = name.as_bytes();
        !(bytes.len() == 2 && bytes[0].is_ascii_alphabetic() && bytes[1].is_ascii_alphanumeric())
    };
    let revert = |mut record: BamRecord| {
        revert_record(
            &mut record,
            restore,
            keep_duplicates,
            keep_alignment,
            &attributes,
        )
        .map(|()| record)
    };
    let traversal = reads_traversal_error;
    // `--sanitize` has a job before the one that writes.
    let opening = |error| match sanitize {
        true => traversal(error),
        false => write_job(traversal(error)),
    };
    // One output and no read group lookup: each read is reverted, or judged, as it is written.
    let alone = match files.as_slice() {
        [(None, file)]
            if (file.ends_with(".bam") || file.ends_with(".sam"))
                && streams_spark_output(parser) =>
        {
            Some(file)
        }
        _ => None,
    };
    let out_header =
        || revert_out_header(&driver, &sort_order, &driver.read_groups, keep_alignment);
    // An illegal name fails the job only once a read exists.
    let illegal = attributes.iter().any(illegal);
    // `r.getReadGroup().equals(key)` is the first thing to touch a read when a group is looked up:
    // `--attributes-to-clear RG`, or a read that never had one, fails the first task.
    let looks_up_group =
        (sanitize && !driver.read_groups.is_empty()) || flag(parser, "output-by-readgroup");
    // Reverted in their bytes where they can be, which a SAM written as it is read would only
    // decode again.
    let in_bytes = !alone.is_some_and(|file| file.ends_with(".sam"))
        && !keep_alignment
        && !illegal
        && looks_at_no_more(&filters)
        && !(looks_up_group && attributes.iter().any(|name| name == "RG"));
    let records: Reads<'_, AsRead> = if in_bytes {
        let dropped: Vec<_> = attributes
            .iter()
            .map(|name| htsjdk_bam::tag::Tag::new(&[name.as_bytes()[0], name.as_bytes()[1]]))
            .collect();
        let reverted = move |bytes: &[u8], record: &BamRecord| {
            let flags = reverted_flags(record.flags, keep_duplicates);
            let reverse = record.flags & REVERSE != 0;
            lean_record::unplaced(bytes, flags, reverse, restore, &dropped)
        };
        let records = gatk_tools::read_walker::traverse_as_read(
            &source, &intervals, NO_BASES, reverted, &filter,
        );
        Box::new(
            records
                .map_err(opening)?
                .map(|record| record.map_err(traversal)),
        )
    } else {
        let records = gatk_tools::read_walker::traverse_with_ordered_tags(
            &source,
            &intervals,
            !keep_alignment,
            &filter,
        );
        let records = records.map_err(opening)?;
        Box::new(records.map(|record| record.map(AsRead::from).map_err(traversal)))
    };
    let revert = |read: AsRead| -> Result<Written, Thrown> {
        Ok(match read.into_parts() {
            Ok(bytes) => Written::Sorted(SortedRead::encoding(bytes)),
            Err(record) => Written::from(revert(*record)?),
        })
    };
    if let Some(file) = alone.filter(|_| !sanitize && !illegal) {
        let revert = |read| Ok((0, Some(revert(read)?)));
        write_reverted_streamed(parser, &out_header(), &sort_order, records, revert, file)?;
        return Ok(None);
    }

    // Otherwise no file is begun before every read is reverted: they wait in `--tmp-dir`, by name
    // for `--sanitize`, by file for more than one.
    let mut shelves = Placed::sorter(tmp_dir(parser));
    let output = argument(parser, "output").unwrap_or_default();
    let mut shelve = |(partition, read): (usize, Option<Written>)| {
        let shelved = |file: usize, read| Placed {
            place: (file as u32, partition as u32),
            read,
        };
        let Some(read) = read else {
            return (0..files.len()).try_for_each(|file| shelves.push(shelved(file, None)));
        };
        let file = match files.as_slice() {
            [(None, _)] => Some(0),
            files => {
                read.look(|group, _, _| files.iter().position(|(id, _)| id.as_deref() == group))
            }
        };
        match file {
            Some(file) => shelves.push(shelved(file, Some(read.into()))),
            None => Ok(()),
        }
    };

    let name_grouped = driver.attributes.get("SO") == Some("queryname")
        || driver.attributes.get("GO") == Some("query");
    let compare: Compare = if name_grouped {
        |_, _| std::cmp::Ordering::Equal
    } else {
        SortedRead::by_query_name
    };
    let mut by_name =
        gatk_tools::external_sort::ExternalSorter::new(compare, SORT_BUDGET, tmp_dir(parser));
    if !name_grouped {
        by_name = by_name.with_keys(SortedRead::name_keys);
    }
    // `createReadGroupFormatMap`, over the reads before any is dropped.
    let mut ranges: Vec<(&str, QualityRange)> = driver
        .read_groups
        .iter()
        .map(|group| (group.id.as_str(), QualityRange::NONE))
        .collect();
    let (mut any, mut refused, mut ungrouped) = (false, None, false);
    // What `querynameSortReadsIfNecessary` refuses, once the formats are known.
    let mut unsorted = None;
    if !sanitize {
        shelve((0, None)).map_err(sort_failure(&output))?;
    }
    for read in records {
        let read = read?;
        any = true;
        if refused.is_some() || (illegal && !sanitize) {
            continue;
        }
        let read = match revert(read) {
            Ok(read) => read,
            Err(thrown) => {
                refused = Some(thrown);
                continue;
            }
        };
        ungrouped |= looks_up_group && read.look(|id, _, _| id.is_none());
        if ungrouped {
            continue;
        }
        if !sanitize {
            shelve((0, Some(read))).map_err(sort_failure(&output))?;
            continue;
        }
        let of_equal_lengths = read.look(|id, qualities, bases| {
            let given = qualities.len();
            for (_, range) in ranges
                .iter_mut()
                .filter(|(group, range)| Some(*group) == id && !range.is_whole())
            {
                range.observe(qualities);
                if range.refused.is_none() {
                    range.refused = read.not_shuffled();
                }
            }
            given == bases
        });
        if of_equal_lengths {
            if unsorted.is_none() && !name_grouped {
                unsorted = read.not_shuffled();
            }
            by_name.push(read.into()).map_err(sort_failure(&output))?;
        }
    }
    // `assertAttributeNameIsLegal` runs inside the task that writes the first output, so without
    // `--sanitize` the failure is Hadoop's "Job aborted." and leaves that output's empty `.parts`
    // directory. With `--sanitize` an earlier task fails, whose message names the executor's host.
    if !sanitize && any && illegal {
        if let Some((_, first)) = files.first() {
            std::fs::create_dir_all(format!("{first}.parts"))
                .map_err(|error| Thrown::non_user(PORT_FAILURE, error.to_string()))?;
        }
        return Err(Thrown::non_user(
            "org.apache.spark.SparkException",
            "Job aborted.",
        ));
    }
    if let Some(thrown) = refused {
        return Err(thrown);
    }
    if ungrouped {
        return Err(evidence_task_failure(
            "java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because the \
             return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getReadGroup()\" \
             is null",
        ));
    }
    if sanitize {
        let mut illumina = std::collections::HashSet::new();
        for (group, range) in &ranges {
            if range.offset_applies()? {
                illumina.insert(group.to_string());
            }
        }
        if let Some(refusal) = unsorted {
            return Err(evidence_task_failure(&refusal));
        }
        let partitions = if name_grouped {
            1
        } else {
            recommended_reducers(parser)
        };
        let taken = Taken::Sorting(by_name, Some(compare));
        let parts = partition_reads(taken, partitions, None, &output)?;
        let mut parts = sanitized(parts, keep_first, illumina);
        if let Some(file) = alone {
            write_reverted_streamed(parser, &out_header(), &sort_order, parts, Ok, file)?;
            return Ok(None);
        }
        parts.try_for_each(|part| shelve(part?).map_err(sort_failure(&output)))?;
    }
    let mut shelved = shelves
        .finish()
        .map_err(sort_failure(&output))?
        .map(|shelved| shelved.map_err(sort_failure(&output)))
        .peekable();

    for (index, (group, file)) in files.iter().enumerate() {
        // The files come in their order, so what is left of the ones before is dropped here.
        let parts = std::iter::from_fn(|| {
            let own = |shelved: &Placed| shelved.place.0 as usize == index;
            shelved.next_if(|next| next.as_ref().map_or(true, own))
        })
        .map(|shelved| {
            let shelved = shelved?;
            Ok((shelved.place.1 as usize, shelved.read.map(Written::Sorted)))
        });
        let Some(id) = group else {
            write_reverted(parser, &out_header(), &sort_order, parts, file)?;
            continue;
        };
        let groups: Vec<_> = driver
            .read_groups
            .iter()
            .filter(|group| group.id == *id)
            .cloned()
            .collect();
        if groups.is_empty() {
            // `headerMap.get(id)` is null for a group only the map names. `writeReads` checks the
            // CRAM version and reference first, then the null header throws: inside a task when
            // sharded, on the driver otherwise, in the SAM text writer or the BAM/CRAM sink.
            refuse_spark_cram_3_0(parser, file)?;
            if file.ends_with(".cram") && argument(parser, "reference").is_none() {
                return Err(Thrown::user(
                    "A reference is required for CRAM input".to_string(),
                ));
            }
            if flag(parser, "sharded-output") {
                // `sanitize` runs jobs of its own first, one of whose stages is skipped.
                let (stage, task) = if sanitize { (5, 4) } else { (0, 0) };
                eprintln!("ERROR Executor - Exception in task 0.0 in stage {stage}.0 (TID {task})");
                return Err(Thrown::non_user(
                    "org.apache.spark.SparkException",
                    "Job aborted.",
                ));
            }
            return Err(Thrown::non_user(
                "java.lang.NullPointerException",
                if file.ends_with(".sam") {
                    "Cannot invoke \"htsjdk.samtools.SAMFileHeader.getAttributes()\" because \"this.mFileHeader\" is null"
                } else {
                    "Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSortOrder()\" because \"header\" is null"
                },
            ));
        }
        let out = revert_out_header(&driver, &sort_order, &groups, keep_alignment);
        write_reverted(parser, &out, &sort_order, parts, file)?;
    }
    Ok(None)
}

/// [`write_reverted`] of reads each written as it is read and passed through `revert`. The first
/// refusal ends the task that reads, reverts and writes them.
fn write_reverted_streamed<T>(
    parser: &Parser,
    header: &SamHeader,
    sort_order: &str,
    records: impl Iterator<Item = Result<T, Thrown>>,
    revert: impl Fn(T) -> Part,
    output: &str,
) -> Result<(), Thrown> {
    let parts =
        std::iter::once(Ok((0, None))).chain(records.map(|record| record.and_then(&revert)));
    write_spark_partitions(parser, header, Some(sort_order), parts, output)
}

/// `writeReads(ctx, path, reads, header, false)` for an output whose directory Hadoop would make.
fn write_reverted(
    parser: &Parser,
    header: &SamHeader,
    sort_order: &str,
    parts: impl Iterator<Item = Part>,
    output: &str,
) -> Result<(), Thrown> {
    refuse_spark_cram_3_0(parser, output)?;
    write_spark_partitions(parser, header, Some(sort_order), parts, output)
}

/// `ExtractOriginalAlignmentRecordsByNameSpark.runTool`: `getUnfilteredReads`, so `--read-filter`
/// is parsed and never applied, kept by name and written in the order read.
pub fn extract_original_alignment_records_by_name_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        ..
    } = spark_startup(parser, "ExtractOriginalAlignmentRecordsByNameSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let names_file = argument(parser, "read-name-file").ok_or_else(|| {
        Thrown::command_line(
            "Argument read-name-file was missing: Argument 'read-name-file' is required",
        )
    })?;
    // `parseReadNames`: `^@`, then `/1$`, then `/2$`, each off the line once.
    let text = gatk_tools::text_input::open_file(&names_file).map_err(|_| {
        Thrown::user(format!(
            "Couldn't read file {names_file}. Error was: {names_file} (No such file or directory)"
        ))
    })?;
    let names: std::collections::HashSet<String> = text
        .lines()
        .map(|line| {
            let line = line.strip_prefix('@').unwrap_or(line);
            let line = line.strip_suffix("/1").unwrap_or(line);
            line.strip_suffix("/2").unwrap_or(line).to_string()
        })
        .collect();
    let invert = flag(parser, "invert-match");
    // The name test is the traversal's filter, so only the kept reads are ever held.
    let by_name: Filter = Box::new(|record| names.contains(&record.read_name) != invert);
    write_spark_untouched(parser, &header, (&source, &intervals, &by_name), &output)?;
    Ok(None)
}

/// `MatchType`, in declaration order: the order `--throw-on-diff` looks for them in.
#[derive(Clone, Copy, PartialEq)]
enum MatchType {
    Equal,
    SizeUnequal,
    ReadMismatch,
    DiffNumDupes,
    DifferentRepresentativeRead,
}

const MATCH_TYPES: [(MatchType, &str); 5] = [
    (MatchType::Equal, "EQUAL"),
    (MatchType::SizeUnequal, "SIZE_UNEQUAL"),
    (MatchType::ReadMismatch, "READ_MISMATCH"),
    (MatchType::DiffNumDupes, "DIFF_NUM_DUPES"),
    (
        MatchType::DifferentRepresentativeRead,
        "DIFFERENT_REPRESENTATIVE_READ",
    ),
];

/// For each contig of a BAM's own dictionary, its index in the first BAM's, found by name.
fn contig_map(own: &SamHeader, first: &SamHeader) -> Vec<i32> {
    let mut by_name: std::collections::HashMap<&str, i32> = Default::default();
    for (index, contig) in first.sequences.iter().enumerate() {
        by_name.entry(contig.name.as_str()).or_insert(index as i32);
    }
    own.sequences
        .iter()
        .map(|contig| {
            by_name
                .get(contig.name.as_str())
                .copied()
                .unwrap_or(gatk_engine::read::NO_ALIGNMENT_REFERENCE_INDEX)
        })
        .collect()
}

/// `removeNonReadGroupAttributes`, then the read as the first BAM's header sees it: the tool
/// looks a read's contig up there by name, whichever BAM the read came from ([`contig_map`]).
fn compared_read(record: BamRecord, contigs: &[i32]) -> BamRecord {
    let mut record = with_group_alone(record);
    [record.reference_index, record.mate_reference_index] = reindexed(&record, contigs);
    record
}

fn with_group_alone(mut record: BamRecord) -> BamRecord {
    let group = htsjdk_bam::tag::Tag::new(b"RG");
    let kept = record.tags.get(group).cloned();
    record.tags = htsjdk_bam::tag::Tags::new();
    if let Some(value) = kept {
        record.tags.insert(group, value);
    }
    record
}

/// A read's contig and its mate's, by the first BAM's header.
fn reindexed(record: &BamRecord, contigs: &[i32]) -> [i32; 2] {
    [record.reference_index, record.mate_reference_index].map(|index| {
        usize::try_from(index)
            .ok()
            .and_then(|index| contigs.get(index).copied())
            .unwrap_or(gatk_engine::read::NO_ALIGNMENT_REFERENCE_INDEX)
    })
}

/// `ReadUtils.getStrandedUnclippedStart`.
fn stranded_unclipped_start(record: &BamRecord) -> i32 {
    if gatk_engine::read::is_reverse_strand(record) {
        gatk_engine::read_utils::unclipped_end(record)
    } else {
        gatk_engine::read_utils::unclipped_start(record)
    }
}

/// `ReadsKey.longKeyForFragment`, sign extension included: its mask keeps an int negative when
/// the reference index is, so an unmapped read's key loses its start.
fn fragment_key(start: i32, reverse: bool, reference_index: i32, library: u8) -> i64 {
    (i64::from(start) << 32)
        | i64::from((reference_index << 16) & 0xFFFF_0000_u32 as i32)
        | i64::from((i32::from(library as i8) << 8) & 0xFF00)
        | i64::from(reverse)
}

/// One read of a compared BAM, as much of it as `getDupes` looks at: its group, the fields
/// `ReadCoordinateComparator` orders a group by and its name. Only duplicates are kept whole,
/// encoded.
struct Compared {
    key: i64,
    start: i32,
    reference_index: i32,
    alignment_start: i32,
    mate_reference_index: i32,
    mate_alignment_start: i32,
    inferred_insert_size: i32,
    flags: u16,
    mapping_quality: u8,
    /// A BAM read name is at most 254 bytes, each of which may be two here.
    name_length: u16,
    /// The name, then a duplicate's BAM record; no record for any other read.
    bytes: Box<[u8]>,
}

impl Compared {
    fn group(&self) -> (i64, i32) {
        (self.key, self.start)
    }

    fn name(&self) -> &[u8] {
        &self.bytes[..usize::from(self.name_length)]
    }

    /// The read as `ReadCoordinateComparator` sees it: every field it reads, and nothing else.
    fn skeleton(&self) -> BamRecord {
        BamRecord {
            read_name: String::from_utf8_lossy(self.name()).into_owned(),
            flags: self.flags,
            reference_index: self.reference_index,
            alignment_start: self.alignment_start,
            mapping_quality: self.mapping_quality,
            mate_reference_index: self.mate_reference_index,
            mate_alignment_start: self.mate_alignment_start,
            inferred_insert_size: self.inferred_insert_size,
            ..BamRecord::default()
        }
    }

    /// A duplicate as `getDupes` sees it. Spark's shuffle hands it every read through
    /// `SAMRecordSparkCodec`, BAM encoding then decoding, and this is the same round trip.
    fn duplicate(&self) -> Option<BamRecord> {
        let bytes = &self.bytes[usize::from(self.name_length)..];
        (!bytes.is_empty()).then(|| {
            let (record, _) = gatk_engine::reads::decode_record(bytes)
                .ok()
                .flatten()
                .expect("a duplicate this run encoded decodes");
            record
        })
    }
}

impl gatk_tools::external_sort::Spill for Compared {
    fn footprint(&self) -> usize {
        // The bytes, and an allocator's header.
        self.bytes.len() + 16
    }

    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
        out.extend_from_slice(&(self.bytes.len() as u32).to_le_bytes());
        out.extend_from_slice(&self.key.to_le_bytes());
        for field in [
            self.start,
            self.reference_index,
            self.alignment_start,
            self.mate_reference_index,
            self.mate_alignment_start,
            self.inferred_insert_size,
        ] {
            out.extend_from_slice(&field.to_le_bytes());
        }
        out.extend_from_slice(&self.flags.to_le_bytes());
        out.extend_from_slice(&self.name_length.to_le_bytes());
        out.push(self.mapping_quality);
        out.extend_from_slice(&self.bytes);
        Ok(())
    }

    fn unspill(input: &mut impl std::io::BufRead) -> std::io::Result<Option<Self>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let mut fixed = [0u8; 41];
        input.read_exact(&mut fixed)?;
        let int = |at: usize| i32::from_le_bytes(std::array::from_fn(|byte| fixed[at + byte]));
        let mut bytes = vec![0; int(0) as usize].into_boxed_slice();
        input.read_exact(&mut bytes)?;
        Ok(Some(Compared {
            key: i64::from_le_bytes(std::array::from_fn(|byte| fixed[4 + byte])),
            start: int(12),
            reference_index: int(16),
            alignment_start: int(20),
            mate_reference_index: int(24),
            mate_alignment_start: int(28),
            inferred_insert_size: int(32),
            flags: u16::from_le_bytes([fixed[36], fixed[37]]),
            name_length: u16::from_le_bytes([fixed[38], fixed[39]]),
            mapping_quality: fixed[40],
            bytes,
        }))
    }
}

type CompareGroup = fn(&Compared, &Compared) -> std::cmp::Ordering;

/// One BAM's reads as [`Compared`], sorted by group: the key, then the start, a group's reads in
/// the order the traversal gave them, which is the order `cogroup` hands them to `getDupes`.
struct ComparedBam {
    reads: gatk_tools::external_sort::ExternalSorter<Compared, CompareGroup>,
    /// Every read the traversal gave, and how many of them are duplicates.
    count: usize,
    duplicates: usize,
    /// The first read whose group the first header cannot answer for: its name and its `RG`.
    refusal: Option<(String, Option<String>)>,
}

/// The next of `cogroup`'s groups, in key order; none once the reads have run out.
fn next_group(
    reads: &mut std::iter::Peekable<impl Iterator<Item = std::io::Result<Compared>>>,
) -> std::io::Result<Option<Vec<Compared>>> {
    let Some(first) = reads.next().transpose()? else {
        return Ok(None);
    };
    let at = first.group();
    let mut group = vec![first];
    while let Some(read) =
        reads.next_if(|read| read.as_ref().map_or(true, |read| read.group() == at))
    {
        group.push(read?);
    }
    Ok(Some(group))
}

/// The reads of one BAM by the MarkDuplicates key, then by start: `splitByStart` under `cogroup`.
///
/// A read whose group the first header cannot answer for fails `mapToPair` later, once the counts
/// are printed: the first such read is kept, and every read is still counted.
fn compared_bam(
    reads: Glances<ReadsError>,
    contigs: &[i32],
    header: &SamHeader,
    libraries: &[String],
    directory: std::path::PathBuf,
) -> Result<ComparedBam, Thrown> {
    let mut bam = ComparedBam {
        reads: gatk_tools::external_sort::ExternalSorter::new(
            |one, other| one.group().cmp(&other.group()),
            SORT_BUDGET,
            directory,
        ),
        count: 0,
        duplicates: 0,
        refusal: None,
    };
    let mut bytes = Vec::new();
    for record in reads {
        let mut record = record.map_err(reads_traversal_error)?;
        let places = reindexed(&record, contigs);
        // The same for two BAMs of one dictionary, where the read stays as it is.
        if places != [record.reference_index, record.mate_reference_index] {
            let record = Rc::make_mut(&mut record);
            [record.reference_index, record.mate_reference_index] = places;
        }
        let duplicate = gatk_engine::read::is_duplicate(&record);
        bam.count += 1;
        bam.duplicates += usize::from(duplicate);
        if bam.refusal.is_some() {
            continue;
        }
        let known = read_group_of(&record, |group| {
            group
                .and_then(|id| gatk_engine::read_group::position(header, id))
                .map(|known| &header.read_groups[known])
                .ok_or_else(|| group.map(str::to_string))
        });
        let known = match known {
            Ok(known) => known,
            Err(group) => {
                bam.refusal = Some((record.read_name.clone(), group));
                continue;
            }
        };
        let library = known.attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY);
        let index = libraries.iter().position(|l| l == library).unwrap_or(0);
        let start = stranded_unclipped_start(&record);
        let reference = if gatk_engine::read::is_unmapped(&record) {
            gatk_engine::read::NO_ALIGNMENT_REFERENCE_INDEX
        } else {
            record.reference_index
        };
        let key = fragment_key(
            start,
            gatk_engine::read::is_reverse_strand(&record),
            reference,
            index as u8,
        );
        bytes.clear();
        bytes.extend_from_slice(record.read_name.as_bytes());
        if duplicate {
            with_group_alone(BamRecord::clone(&record))
                .encode_into(&mut bytes)
                .map_err(|error| gatk_tools::sam_output::not_encoded(&record.read_name, error))
                .map_err(|(class, message)| Thrown::non_user(class, message))?;
        }
        bam.reads
            .push(Compared {
                key,
                start,
                reference_index: record.reference_index,
                alignment_start: record.alignment_start,
                mate_reference_index: record.mate_reference_index,
                mate_alignment_start: record.mate_alignment_start,
                inferred_insert_size: record.inferred_insert_size,
                flags: record.flags,
                mapping_quality: record.mapping_quality,
                name_length: record.read_name.len() as u16,
                bytes: bytes.as_slice().into(),
            })
            .map_err(unsorted_reads)?;
    }
    Ok(bam)
}

/// Reads whose sort could not spill to the temporary directory, or read back what it spilled.
fn unsorted_reads(error: std::io::Error) -> Thrown {
    Thrown::non_user(PORT_FAILURE, format!("could not sort the reads: {error}"))
}

/// `CompareDuplicatesSpark.getDupes`.
fn match_type(one: &[Compared], other: &[Compared]) -> MatchType {
    if one.len() != other.len() {
        return MatchType::SizeUnequal;
    }
    let sorted = |reads: &[Compared]| -> Vec<usize> {
        let mut order: Vec<usize> = (0..reads.len()).collect();
        if reads.len() > 1 {
            let skeletons: Vec<BamRecord> = reads.iter().map(Compared::skeleton).collect();
            order.sort_by(|&a, &b| {
                gatk_engine::read_utils::compare_read_coordinate(&skeletons[a], &skeletons[b])
            });
        }
        order
    };
    let (first_order, second_order) = (sorted(one), sorted(other));
    if first_order
        .iter()
        .zip(&second_order)
        .any(|(&a, &b)| one[a].name() != other[b].name())
    {
        return MatchType::ReadMismatch;
    }
    // Sets, so a read marked twice over counts once; equal is every field equal, as in `getDupes`.
    let marked = |reads: &[Compared], order: &[usize]| {
        let mut dupes: Vec<BamRecord> = Vec::new();
        for record in order.iter().filter_map(|&i| reads[i].duplicate()) {
            if !dupes.contains(&record) {
                dupes.push(record);
            }
        }
        dupes
    };
    let first_dupes = marked(one, &first_order);
    let second_dupes = marked(other, &second_order);
    if first_dupes.len() != second_dupes.len() {
        return MatchType::DiffNumDupes;
    }
    if first_dupes
        .iter()
        .any(|record| !second_dupes.contains(record))
    {
        return MatchType::DifferentRepresentativeRead;
    }
    MatchType::Equal
}

/// What `MarkDuplicatesSparkUtils.constructLibraryIndex` throws: it numbers the libraries with
/// signed bytes, and finds each one's name back by its number.
fn library_index_refusal(libraries: usize) -> Result<(), Thrown> {
    let (exception, message) = match libraries {
        0..=128 => return Ok(()),
        129..=255 => (
            "java.lang.IndexOutOfBoundsException",
            format!("Index -128 out of bounds for length {libraries}"),
        ),
        _ => (
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!(
                "Detected too many read libraries among read groups header, currently \
                 MarkDuplicatesSpark only supports up to 256 unique readgroup libraries but \
                 {libraries} were found"
            ),
        ),
    };
    Err(Thrown::non_user(exception, message))
}

/// `CompareDuplicatesSpark.runTool`: the same reads under the same marks, or which way they differ.
///
/// The filter chain is `getReads()`'s, so it holds only for the first BAM; the second is read
/// through a `ReadsSparkSource` of its own, under the same intervals and no filter at all.
pub fn compare_duplicates_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "CompareDuplicatesSpark")?;
    let (output, output2) = (argument(parser, "output"), argument(parser, "output2"));
    if output.is_some() != output2.is_some() {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Arguments '--output' and '--output2' must both be specified together in order to \
             write mismatch bams or not at all",
        ));
    }
    let input2 = argument(parser, "input2").ok_or_else(|| {
        Thrown::command_line("Argument input2 was missing: Argument 'input2' is required")
    })?;
    let second_source = spark_reads_header(parser, &input2)?;
    let second_header = second_source.header().clone();
    let mut second_source = spark_traversal_source(parser, &input2, second_source, false)?;
    second_source.set_traverse_unmapped(source.traverses_unmapped());
    first_name(&second_source, &intervals)?;

    let filter = read_filter(parser, &filters, &header)?;
    let keep_all: Filter = Box::new(|_| true);

    // `constructLibraryIndex`; refused further down, where the reference gets to it.
    let mut libraries: Vec<String> = Vec::new();
    for group in &header.read_groups {
        let library = group.attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY);
        if !libraries.iter().any(|known| known == library) {
            libraries.push(library.to_string());
        }
    }
    let traversal = reads_traversal_error;
    let compared = |source, filters: &[ResolvedFilter], filter: &Filter, own: &SamHeader| {
        let contigs = contig_map(own, &header);
        let fields = Fields {
            bases: true,
            ..NO_BASES
        };
        let reads = glanced(filters, (source, &intervals, filter), fields).map_err(traversal)?;
        compared_bam(reads, &contigs, &header, &libraries, tmp_dir(parser))
    };
    let first = compared(&source, &filters, &filter, &header)?;
    let second = compared(&second_source, &[], &keep_all, &second_header)?;
    if first.count != second.count {
        return Err(Thrown::user(format!(
            "input bams have different numbers of mapped reads: {},{}",
            first.count, second.count
        )));
    }
    gatk_tools::tool_stdout::println(&format!(
        "processing bams with {} mapped reads",
        first.count
    ));
    let (first_dupes, second_dupes) = (first.duplicates, second.duplicates);
    if first_dupes != second_dupes {
        gatk_tools::tool_stdout::println(&format!(
            "BAMs have different number of total duplicates: {first_dupes},{second_dupes}"
        ));
    }
    gatk_tools::tool_stdout::println(&format!("first and second: {first_dupes},{second_dupes}"));

    library_index_refusal(libraries.len())?;
    for (bam, stage) in [(&first, 4), (&second, 5)] {
        let Some((name, group)) = &bam.refusal else {
            continue;
        };
        eprintln!("ERROR Executor - Exception in task 0.0 in stage {stage}.0 (TID {stage})");
        return Err(Thrown::non_user(
            "org.apache.spark.SparkException",
            match group {
                None => format!(
                    "SAM/BAM/CRAM file (unknown) is malformed: Read {name} is missing the read \
                     group (RG) tag, which is required by the GATK.  Please use \
                     http://gatkforums.broadinstitute.org/discussion/59/\
                     companion-utilities-replacereadgroups to fix this problem"
                ),
                Some(id) => format!(
                    "SAM/BAM/CRAM file (unknown) is malformed: Read {name} contains an (RG) \
                     tag with the group {id} which is not found in the file header."
                ),
            },
        ));
    }

    // The cogroup, as a merge of the two key-ordered group lists. A key the second BAM lacks hands
    // `getDupes` a null, the first thing the cogroup's own stage does with it. With no
    // `--num-reducers` there is one partition, and otherwise `HashPartitioner` says which task
    // fails first: `Objects.hash` of the long key.
    let reducers = number_or(parser, "num-reducers", 0).max(1);
    let mut counts = [0usize; MATCH_TYPES.len()];
    // The names of the reads in a group that differs, which only the mismatch BAMs ask for.
    let mut names: std::collections::HashSet<Box<[u8]>> = std::collections::HashSet::new();
    let mut lost: Option<i64> = None;
    let mut ones = first.reads.finish().map_err(unsorted_reads)?.peekable();
    let mut others = second.reads.finish().map_err(unsorted_reads)?.peekable();
    let mut other = next_group(&mut others).map_err(unsorted_reads)?;
    while let Some(one) = next_group(&mut ones).map_err(unsorted_reads)? {
        let at = one[0].group();
        while other.as_ref().is_some_and(|other| other[0].group() < at) {
            other = next_group(&mut others).map_err(unsorted_reads)?;
        }
        match &other {
            Some(other) if other[0].group() == at => {
                let kind = match_type(&one, other);
                counts[kind as usize] += 1;
                if kind != MatchType::Equal && output.is_some() {
                    names.extend(one.iter().chain(other).map(|read| read.name().into()));
                }
            }
            _ => {
                let key = at.0;
                let hash = 31i32.wrapping_add((key ^ ((key as u64) >> 32) as i64) as i32);
                let task = i64::from(hash).rem_euclid(reducers as i64);
                lost = Some(lost.map_or(task, |known| known.min(task)));
            }
        }
    }
    if let Some(task) = lost {
        eprintln!(
            "ERROR Executor - Exception in task {task}.0 in stage 6.0 (TID {})",
            6 + task
        );
        return Err(Thrown {
            failure: Failure::Other,
            exception: "org.apache.spark.SparkException",
            message: None,
        });
    }

    if let (Some(output), Some(output2)) = (&output, &output2) {
        // `setAttribute("in", ...)` lands on the `@HD` the reads were read under, behind `SO`.
        let (mut written, sort_order) = disq_header(&header);
        written.attributes.set("in", "original read file source");
        // The differing reads are few: each BAM is read again for them alone.
        for ((source, filter, own), path) in [
            ((&source, &filter, &header), output),
            ((&second_source, &keep_all, &second_header), output2),
        ] {
            refuse_spark_cram_3_0(parser, path)?;
            refuse_duplicate_order(&header)?;
            let contigs = contig_map(own, &header);
            let kept = gatk_tools::read_walker::traverse_iter(
                source,
                &intervals,
                false,
                |r: &BamRecord| filter(r),
            )
            .map_err(traversal)?
            .filter_map(|read| match read {
                Ok(read) if !names.contains(read.read_name.as_bytes()) => None,
                read => Some(
                    read.map(|read| compared_read(read, &contigs))
                        .map_err(traversal),
                ),
            });
            let parts = sorted_partitions(parser, sort_order.as_deref(), kept, path)?;
            write_spark_partitions(parser, &written, sort_order.as_deref(), parts, path)?;
        }
    }

    let count = |kind: MatchType| counts[kind as usize];
    if count(MatchType::SizeUnequal) != 0 {
        return Err(Thrown::user(
            "The number of reads by the MarkDuplicates key were unequal, indicating that the BAMs \
             are not the same",
        ));
    }
    if count(MatchType::ReadMismatch) != 0 {
        return Err(Thrown::user(
            "The reads grouped by the MarkDuplicates key were not the same, indicating that the \
             BAMs are not the same",
        ));
    }
    if flag(parser, "print-summary") {
        // The reference walks a `HashSet` of the constants, whose order is their identity hashes
        // and so another on every JVM. Theirs in declaration order is one of the orders it prints.
        gatk_tools::tool_stdout::println("##############################");
        for (kind, name) in MATCH_TYPES {
            gatk_tools::tool_stdout::println(&format!("{name}: {}", count(kind)));
        }
    }
    if flag(parser, "throw-on-diff") {
        for (kind, name) in MATCH_TYPES {
            if kind != MatchType::Equal && count(kind) != 0 {
                return Err(Thrown::user(format!(
                    "found difference between the two BAMs: {name} with count {}",
                    count(kind)
                )));
            }
        }
    }
    Ok(None)
}

/// [`spark_metric_reads_of`] fed to `compute` a read at a time rather than held: the first refusal
/// of the traversal or of `compute`, or the text it made of every read.
fn spark_metric_text(
    parser: &Parser,
    tool: &str,
    fields: Fields,
    compute: impl FnOnce(&mut dyn Iterator<Item = Rc<BamRecord>>, &[String]) -> Result<String, String>,
) -> Result<(String, SamHeader), Thrown> {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, tool)?;
    if tool == "CollectQualityYieldMetricsSpark" {
        expect_coordinate_order(parser, &header)?;
    }
    let filter = read_filter(parser, &filters, &header)?;
    let headers = vec![
        crate::command_line::expanded(tool, parser),
        format!("Started on: {}", java_display_now()),
    ];
    let mut failure = None;
    let mut reads = glanced(&filters, (&source, &intervals, &filter), fields)
        .map_err(reads_traversal_error)?
        .map_while(|record| {
            record
                .map_err(|error| failure = Some(reads_traversal_error(error)))
                .ok()
        });
    let text = compute(&mut reads, &headers);
    drop(reads);
    match failure {
        Some(thrown) => Err(thrown),
        None => Ok((
            text.map_err(|message| evidence_task_failure(&message))?,
            header.clone(),
        )),
    }
}

/// `MetricsUtils.saveMetrics`. `-O` is optional and nothing checks it: without one,
/// `BucketUtils.createFile(null)` fails after the job has run.
fn save_spark_metrics(parser: &Parser, text: &str) -> Result<(), Thrown> {
    let Some(output) = argument(parser, "output") else {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Null object is not allowed here.",
        ));
    };
    create_file(&output, text.as_bytes())
}

/// The `saveResults` of the two Spark metrics tools that draw their `--chart`: the metrics, then the
/// chart, its title the input and the library of a single read group. The reference adds a histogram
/// to the file even when no base was counted, so its check for "no valid bases" never holds: the
/// script runs on a file without a table and fails. `CollectBaseDistributionByCycleSpark` adds
/// metrics and no histogram, so its chart is never drawn.
fn save_spark_metrics_and_chart(
    parser: &Parser,
    text: &str,
    header: &SamHeader,
    script: interpreter_tools_runner::RScript,
) -> Result<(), Thrown> {
    save_spark_metrics(parser, text)?;
    let Some(chart) = argument(parser, "chart") else {
        return Ok(());
    };
    let subtitle = match &header.read_groups[..] {
        [group] => group.attributes.get("LB").unwrap_or_default().to_string(),
        _ => String::new(),
    };
    interpreter_tools_runner::draw_metrics_chart(
        script,
        &[
            argument(parser, "output").unwrap_or_default(),
            java_absolute_path(&chart),
            arguments(parser, "input").join(","),
            subtitle,
        ],
    )
}

/// `MeanQualityByCycleSpark.runTool`.
pub fn mean_quality_by_cycle_spark(parser: &Parser) -> Outcome {
    let (pf, aligned) = (
        flag(parser, "pfReadsOnly"),
        flag(parser, "alignedReadsOnly"),
    );
    let text = spark_metric_text(
        parser,
        "MeanQualityByCycleSpark",
        QUALITIES,
        |reads, headers| {
            let kept = reads.filter(|record| {
                gatk_tools::spark_metrics::metrics_read_filter(record, pf, aligned)
            });
            gatk_tools::spark_metrics::mean_quality_by_cycle(kept, headers)
        },
    )?;
    save_spark_metrics_and_chart(
        parser,
        &text.0,
        &text.1,
        interpreter_tools_runner::MEAN_QUALITY_BY_CYCLE,
    )?;
    Ok(None)
}

/// `QualityScoreDistributionSpark.runTool`.
pub fn quality_score_distribution_spark(parser: &Parser) -> Outcome {
    let (pf, aligned) = (
        flag(parser, "pfReadsOnly"),
        flag(parser, "alignedReadsOnly"),
    );
    let no_calls = flag(parser, "includeNoCalls");
    let fields = Fields {
        bases: true,
        ..QUALITIES
    };
    let text = spark_metric_text(
        parser,
        "QualityScoreDistributionSpark",
        fields,
        |reads, headers| {
            let kept = reads.filter(|record| {
                gatk_tools::spark_metrics::metrics_read_filter(record, pf, aligned)
            });
            gatk_tools::spark_metrics::quality_score_distribution(kept, no_calls, headers)
        },
    )?;
    save_spark_metrics_and_chart(
        parser,
        &text.0,
        &text.1,
        interpreter_tools_runner::QUALITY_SCORE_DISTRIBUTION,
    )?;
    Ok(None)
}

/// `CollectBaseDistributionByCycleSpark.runTool`.
pub fn collect_base_distribution_by_cycle_spark(parser: &Parser) -> Outcome {
    let (pf, aligned) = (
        flag(parser, "pf-reads-only"),
        flag(parser, "aligned-reads-only"),
    );
    let text = spark_metric_text(
        parser,
        "CollectBaseDistributionByCycleSpark",
        Fields {
            bases: true,
            ..NO_BASES
        },
        |reads, headers| {
            let kept = reads.filter(|record| {
                gatk_tools::spark_metrics::metrics_read_filter(record, pf, aligned)
            });
            Ok(gatk_tools::spark_metrics::base_distribution_by_cycle(
                kept, headers,
            ))
        },
    )?;
    // No histogram, so no chart: see `save_spark_metrics_and_chart`.
    save_spark_metrics(parser, &text.0)?;
    Ok(None)
}

/// `MetricsCollectorSparkTool.runTool` around `QualityYieldMetricsCollectorSpark`, which requires
/// a coordinate-sorted input because the default `getExpectedSortOrder` says so and nothing it
/// computes depends on it.
pub fn collect_quality_yield_metrics_spark(parser: &Parser) -> Outcome {
    let original = flag(parser, "use-original-qualities");
    let text = spark_metric_text(
        parser,
        "CollectQualityYieldMetricsSpark",
        QUALITIES,
        |reads, headers| gatk_tools::spark_metrics::quality_yield(reads, original, headers),
    )?;
    save_spark_metrics(parser, &text.0)?;
    Ok(None)
}

/// `MetricsCollectorSparkTool`'s `validateExpectedSortOrder`, with `assumeSorted` false.
fn expect_coordinate_order(parser: &Parser, header: &SamHeader) -> Result<(), Thrown> {
    let order = header.attributes.get("SO").unwrap_or("unsorted");
    if order == "coordinate" {
        return Ok(());
    }
    let input = arguments(parser, "input").join(",");
    Err(Thrown::user(format!(
        "Input \"{input}\" has sort order \"{order}\" but \"coordinate\" is required.If you \
         believe the file to be sorted correctly, use assume-sorted=true"
    )))
}

/// The arguments of `InsertSizeMetricsArgumentCollection`, and `ALL_READS` without a level.
fn insert_size_settings(parser: &Parser) -> gatk_tools::spark_metrics::InsertSizeArguments {
    let mut levels = arguments(parser, "metric-accumulation-level");
    if levels.is_empty() {
        levels.push("ALL_READS".to_string());
    }
    gatk_tools::spark_metrics::InsertSizeArguments {
        minimum_pct: scalar(parser, "min-category-reads-percentage")
            .and_then(|text| text.parse().ok())
            .unwrap_or(0.05),
        deviations: double_or(parser, "histogram-plot-deviations-tolerance", 10.0),
        width: scalar(parser, "width").and_then(|text| text.parse().ok()),
        levels,
    }
}

/// `CollectMultipleMetricsSpark.runTool`: the collectors in the order asked for, each over the
/// reads through its own default filters. The command line's filters are parsed and validated and
/// then bypassed, and each collector's arguments are its defaults but for the accumulation levels,
/// which only the insert sizes read.
pub fn collect_multiple_metrics_spark(parser: &Parser) -> Outcome {
    let tool = "CollectMultipleMetricsSpark";
    let start = spark_startup(parser, tool)?;
    let base = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let mut collectors = arguments(parser, "collectors");
    if collectors.is_empty() {
        collectors = vec![
            "CollectInsertSizeMetrics".to_string(),
            "CollectQualityYieldMetrics".to_string(),
        ];
    }

    // `validateCollector`, naming the first enum constant's own class: every collector asks for the
    // same order of the same header.
    let insert_size = |collector: &String| collector == "CollectInsertSizeMetrics";
    let order = start.header.attributes.get("SO").unwrap_or("unsorted");
    if order != "coordinate" {
        let constant = if insert_size(&collectors[0]) { 1 } else { 2 };
        return Err(Thrown::user(format!(
            "Input \"org.broadinstitute.hellbender.tools.spark.pipelines.metrics.\
             CollectMultipleMetricsSpark$SparkCollectors${constant}\" has sort order \
             \"{order}\" but \"coordinate\" is required.If you believe the file to be \
             sorted correctly, use assume-sorted=true"
        )));
    }

    // One traversal feeds every collector asked for; what each writes or refuses comes after it, in
    // the order asked. `InsertSizeMetricsCollector.getDefaultReadFilters`; its
    // `MappingQualityReadFilter` is parameterised at nought and keeps every read.
    let chain = gatk_tools::plugin_ownership::default_filters("CollectInsertSizeMetricsSpark")
        .unwrap_or_default()
        .iter()
        .filter(|name| **name != "MappingQualityReadFilter")
        .map(|name| gatk_tools::filter_resolution::ResolvedFilter {
            name: name.to_string(),
            negated: false,
        })
        .collect::<Vec<_>>();
    let filter = read_filter(parser, &chain, &start.header)?;
    let headers = vec![
        crate::command_line::expanded(tool, parser),
        format!("Started on: {}", java_display_now()),
    ];
    let mut failure = None;
    let mut any = false;
    let mut yields = gatk_tools::spark_metrics::QualityYield::default();
    let mut no_quality = None;
    let mut reads = glanced(&[], (&start.source, &start.intervals, &|_| true), METRICS)
        .map_err(reads_traversal_error)?
        .map_while(|record| {
            record
                .map_err(|error| failure = Some(reads_traversal_error(error)))
                .ok()
        })
        // `useOriginalQualities` is true unless `CollectQualityYieldMetricsSpark` is told otherwise.
        .inspect(
            |read| match gatk_tools::spark_metrics::original_qualities(read) {
                Ok(original) => yields.add(read, original.as_deref()),
                Err(message) => no_quality = no_quality.take().or(Some(message)),
            },
        );
    let inserts = collectors.iter().any(insert_size).then(|| {
        gatk_tools::spark_metrics::insert_size(
            reads
                .by_ref()
                .filter(|read| filter(read))
                .inspect(|_| any = true),
            &start.header,
            &insert_size_settings(parser),
            &headers,
        )
    });
    reads.by_ref().for_each(drop);
    drop(reads);
    if let Some(thrown) = failure {
        return Err(thrown);
    }
    let yields = yields.finish(&headers);
    let yields = no_quality.map_or(Ok(yields), Err);

    // The stage and task the next job takes: an aggregate is one, and `isEmpty` one more.
    let mut stage = 0;
    for collector in &collectors {
        let Some(inserts) = inserts.as_ref().filter(|_| insert_size(collector)) else {
            let yields = yields
                .as_ref()
                .map_err(|message| evidence_task_failure(message))?;
            write_multiple_metrics(&format!("{base}.qualityYieldMetrics.txt"), yields)?;
            stage += 1;
            continue;
        };
        if !any {
            return Err(Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "No valid reads found in input file.",
            ));
        }
        let refused = |error: &_| insert_size_refusal(error, stage + 1);
        let text = inserts.as_ref().map_err(refused)?;
        if let Some(text) = text {
            write_multiple_metrics(&format!("{base}.insertSizeMetrics.txt"), text)?;
        }
        stage += 2;
    }
    Ok(None)
}

/// What the collector ends with, its tasks being those of stage `task`.
fn insert_size_refusal(error: &gatk_tools::spark_metrics::InsertSizeError, task: i32) -> Thrown {
    use gatk_tools::spark_metrics::InsertSizeError;
    match error {
        InsertSizeError::Read(message) => {
            eprintln!("ERROR Executor - Exception in task 0.0 in stage {task}.0 (TID {task})");
            Thrown::non_user("org.apache.spark.SparkException", message.clone())
        }
        InsertSizeError::EmptyCategory => Thrown::non_user(
            "java.lang.NullPointerException",
            "Cannot invoke \"java.util.Map$Entry.getValue()\" because the return value of \
             \"java.util.NavigableMap.lastEntry()\" is null",
        ),
    }
}

fn write_multiple_metrics(output: &str, text: &str) -> Result<(), Thrown> {
    create_file(output, text.as_bytes())
}

/// `CollectInsertSizeMetricsSpark.runTool`: `MetricsCollectorSparkTool`'s lifecycle over
/// `InsertSizeMetricsCollector`, which is GATK's own and not Picard's.
pub fn collect_insert_size_metrics_spark(parser: &Parser) -> Outcome {
    let tool = "CollectInsertSizeMetricsSpark";
    let start = spark_startup(parser, tool)?;
    expect_coordinate_order(parser, &start.header)?;
    // The reads a read at a time. The refusals keep their order: the traversal's first, then no
    // read at all, then the fold's, so a fold that stops early reads the rest for a refusal.
    let filter = read_filter(parser, &start.filters, &start.header)?;
    let headers = vec![
        crate::command_line::expanded(tool, parser),
        format!("Started on: {}", java_display_now()),
    ];
    let mut failure = None;
    let mut any = false;
    let mut reads = glanced(
        &start.filters,
        (&start.source, &start.intervals, &filter),
        INSERT_SIZES,
    )
    .map_err(reads_traversal_error)?
    .map_while(|record| {
        record
            .map_err(|error| failure = Some(reads_traversal_error(error)))
            .ok()
    })
    .inspect(|_| any = true);
    let settings = insert_size_settings(parser);
    let folded =
        gatk_tools::spark_metrics::insert_size(&mut reads, &start.header, &settings, &headers);
    reads.by_ref().for_each(drop);
    drop(reads);
    if let Some(thrown) = failure {
        return Err(thrown);
    }
    if !any {
        return Err(Thrown::non_user(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            "No valid reads found in input file.",
        ));
    }
    // `isEmpty` is stage 0, and `mapPartitions` the stage after it.
    let text = folded.map_err(|error| insert_size_refusal(&error, 1))?;
    if let Some(text) = text {
        save_spark_metrics(parser, &text)?;
        // `writeHistogramPDF`: `new File(histogramPlotFile)`, then the script on the metrics.
        if flag(parser, "produce-plot") {
            let Some(pdf) = argument(parser, "histogram-plot-file") else {
                return Err(Thrown {
                    failure: Failure::Other,
                    exception: "java.lang.NullPointerException",
                    message: None,
                });
            };
            let mut args = vec![
                argument(parser, "output").unwrap_or_default(),
                java_absolute_path(&pdf),
                arguments(parser, "input").join(","),
            ];
            args.extend(settings.width.map(|width| width.to_string()));
            interpreter_tools_runner::draw_metrics_chart(
                interpreter_tools_runner::INSERT_SIZE_HISTOGRAM,
                &args,
            )?;
        }
    }
    Ok(None)
}

/// `MarkDuplicatesSpark.runTool`.
///
/// One input, a queryname sort when the header does not promise the names are grouped, the marking,
/// the metrics, and the file coordinate-sorted whatever came in. Reads are one partition here: the
/// reducers only move the partition boundaries, which a name never spans.
pub fn mark_duplicates_spark(parser: &Parser, mode: &Parser) -> Outcome {
    use gatk_tools::mark_duplicates_spark as md;
    let tool = "MarkDuplicatesSpark";
    // `initializeReads`: `concatMerge`. The inputs are a map's keys, so a path given twice is read
    // once, and the checks below still see two.
    let filters = resolve_read_filters(parser, tool)?;
    spark_context(parser)?;
    let reference = spark_reference_dictionary(parser)?;
    let given = arguments(parser, "input");
    let mut inputs: Vec<String> = Vec::new();
    for input in &given {
        if !inputs.contains(input) {
            inputs.push(input.clone());
        }
    }
    if inputs.is_empty() {
        return Err(Thrown::command_line(
            "Argument input was missing: Argument 'input' is required",
        ));
    }
    let sources = inputs
        .iter()
        .map(|input| spark_reads_header(parser, input))
        .collect::<Result<Vec<ReadsDataSource>, Thrown>>()?;
    let own_headers: Vec<SamHeader> = sources.iter().map(|s| s.header().clone()).collect();
    let merged = gatk_tools::sam_file_header_merger::merge(&own_headers)
        .map_err(|message| Thrown::non_user("htsjdk.samtools.SAMException", message))?;
    let mut header = merged.header;
    let best = reference.clone().unwrap_or_else(|| header.clone());
    let (intervals, traverse_unmapped) = match interval_arguments(parser, &best)? {
        Some(parameters) => (parameters.intervals, parameters.traverse_unmapped),
        None => (Vec::new(), false),
    };
    if !flag(parser, "disable-sequence-dictionary-validation") {
        if let Some(reference) = &reference {
            validate_reference_against_reads(parser, reference, &header)?;
        }
    }
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;

    let treat_unsorted = flag(parser, "treat-unsorted-as-querygroup-ordered");
    let unsorted = |input: &SamHeader| {
        matches!(
            input.attributes.get("SO").unwrap_or("unsorted"),
            "unknown" | "unsorted"
        )
    };
    if given.len() > 1 {
        let allow = flag(parser, "allow-multiple-sort-orders-in-input");
        // `treatAsReadGroupOrdered`.
        let badly_sorted = given.iter().find(|input| {
            let at = inputs.iter().position(|known| known == *input).unwrap_or(0);
            let own = &own_headers[at];
            let grouped = own.attributes.get("SO") == Some("queryname")
                || own.attributes.get("GO") == Some("query");
            !(grouped || (treat_unsorted && unsorted(own)))
        });
        match badly_sorted {
            Some(input) if !allow => {
                let at = inputs.iter().position(|known| known == input).unwrap_or(0);
                return Err(Thrown::user(format!(
                    "Multiple inputs to MarkDuplicatesSpark detected. MarkDuplicatesSpark requires \
                     all inputs to be queryname sorted or querygroup-sorted for multi-input \
                     processing but input {input} was sorted in {} order",
                    gatk_tools::sam_file_header_merger::header_to_string(&own_headers[at])
                )));
            }
            None if !allow => header.set_group_order("query"),
            _ => {}
        }
    } else if treat_unsorted && unsorted(&header) {
        header.set_group_order("query");
    }

    let sources = inputs
        .iter()
        .zip(sources)
        .map(|(input, source)| {
            let mut source = spark_traversal_source(parser, input, source, false)?;
            source.set_traverse_unmapped(traverse_unmapped);
            first_name(&source, &intervals)?;
            Ok(source)
        })
        .collect::<Result<Vec<ReadsDataSource>, Thrown>>()?;
    let filter = read_filter(parser, &filters, &header)?;
    // `getReads`: a union, one partition an input, of the reads under the merged header. A read
    // holds its contig by name, which is what makes its index the merged dictionary's.
    let contigs: std::collections::HashMap<&str, i32> = header
        .sequences
        .iter()
        .enumerate()
        .map(|(index, sequence)| (sequence.name.as_str(), index as i32))
        .collect();
    let contigs = &contigs;
    let merged_index = |at: usize, old: i32| {
        let sequence = usize::try_from(old).ok();
        let sequence = sequence.and_then(|old| own_headers[at].sequences.get(old));
        sequence
            .and_then(|sequence| contigs.get(sequence.name.as_str()).copied())
            .unwrap_or(old)
    };
    // The reads of one input, as `getReads` gives them. The marking goes over them twice, once for
    // the names that are not duplicates and once to mark and write, so they are never all held.
    let translate = |at: usize| {
        move |record: &mut BamRecord| {
            record.reference_index = merged_index(at, record.reference_index);
            record.mate_reference_index = merged_index(at, record.mate_reference_index);
        }
    };
    let translating = merged.merged_dictionaries;
    let kept: Vec<_> = (0..sources.len())
        .map(|at| {
            let filter = &filter;
            move |record: &BamRecord| {
                if translating {
                    let mut record = record.clone();
                    translate(at)(&mut record);
                    filter(&record)
                } else {
                    filter(record)
                }
            }
        })
        .collect();
    let glance = |at: usize, fields: Fields| -> Result<Glances<'_, Thrown>, Thrown> {
        let records = glanced(&filters, (&sources[at], &intervals, &kept[at]), fields)
            .map_err(reads_traversal_error)?;
        Ok(Box::new(records.map(move |record| {
            let mut record = record.map_err(reads_traversal_error)?;
            if translating {
                translate(at)(Rc::make_mut(&mut record));
            }
            Ok(record)
        })))
    };
    let traversal = |at: usize| -> Result<Reads<'_>, Thrown> {
        let records = gatk_tools::read_walker::traverse_with_ordered_tags(
            &sources[at],
            &intervals,
            true,
            &kept[at],
        )
        .map_err(reads_traversal_error)?;
        Ok(Box::new(records.map(move |record| {
            let mut record = record.map_err(reads_traversal_error)?;
            if translating {
                translate(at)(&mut record);
            }
            Ok(record)
        })))
    };

    let (remove_all, remove_sequencing) = (
        flag(parser, "remove-all-duplicates"),
        flag(parser, "remove-sequencing-duplicates"),
    );
    let settings = mark_arguments(
        parser,
        mode,
        remove_sequencing,
        argument(parser, "read-name-regex").as_deref(),
        number_or(parser, "optical-duplicate-pixel-distance", 100),
    );
    // `querynameSortReadsIfNecessary`: one partition, sorted, unless the header promises the names
    // are grouped, when each input is one.
    let grouped = header.attributes.get("SO") == Some("queryname")
        || header.attributes.get("GO") == Some("query");
    let failure = |failure: gatk_tools::mark_duplicates_spark::TaskFailure| {
        // Measured on one partition: a queryname sort of its own takes two stages and a task,
        // and the zip comes two stages and a task after the grouping.
        let (stage, task) = match (grouped, failure.late) {
            (true, false) => (1, 1),
            (true, true) => (3, 3),
            (false, false) => (3, 2),
            (false, true) => (5, 4),
        };
        eprintln!("ERROR Executor - Exception in task 0.0 in stage {stage}.0 (TID {task})");
        Thrown::non_user("org.apache.spark.SparkException", failure.message)
    };
    let mut cuts = Vec::new();
    for (at, source) in sources.iter().enumerate() {
        let own = &own_headers[at].attributes;
        let together = own.get("SO") == Some("queryname") || own.get("GO") == Some("query");
        cuts.push(match grouped {
            true => Cuts::new(
                parser,
                (&inputs[at], source),
                &intervals,
                &kept[at],
                together,
            )?,
            false => Cuts::default(),
        });
        if translating {
            // The partitions are cut in the file, and the reads met under the merged header.
            for (_, place) in &mut cuts[at].firsts {
                place.2 = merged_index(at, place.2);
            }
        }
    }
    // The partitions of the inputs before each.
    let before: Vec<usize> = (cuts.iter())
        .scan(0, |sum, cuts| {
            Some(std::mem::replace(sum, *sum + cuts.partitions.max(1)))
        })
        .collect();
    let (mut answers, mut order) = mark_verdicts(
        parser,
        &header,
        grouped,
        (sources.len(), &mut |at, record| {
            cuts[at].partition(record) + before[at]
        }),
        (&glance, &traversal),
        settings,
        failure,
    )?;
    if let Some(refusal) = cuts.iter().find_map(Cuts::missed) {
        return Err(refusal);
    }

    // What is to be removed is not known yet, and [`streams_spark_output`] is what may be written
    // before the last read is marked.
    let removing = remove_all || remove_sequencing;
    if matches!(order, MarkedOrder::InPlace(_)) && (removing || !streams_spark_output(parser)) {
        order = MarkedOrder::Any;
    }

    // The second pass: each read marked, counted for the metrics, and kept unless removed.
    let metrics = RefCell::new(md::Metrics::default());
    let duplicate_type = htsjdk_bam::tag::Tag::new(&md::DUPLICATE_TYPE);
    let to_mark = |at: usize| -> Result<Reads<'_, AsRead>, Thrown> {
        if translating || !looks_at_no_more(&filters) {
            return Ok(Box::new(
                traversal(at)?.map(|record| record.map(AsRead::from)),
            ));
        }
        let kept = &kept[at];
        let records = gatk_tools::read_walker::traverse_as_read(
            &sources[at],
            &intervals,
            MARKED_BY,
            move |bytes, record| lean_record::without(duplicate_type, bytes, record),
            kept,
        );
        let records = records.map_err(reads_traversal_error)?;
        Ok(Box::new(
            records.map(|record| record.map_err(reads_traversal_error)),
        ))
    };
    let traversed = (0..sources.len())
        .flat_map(|at| to_mark(at).unwrap_or_else(|error| Box::new(std::iter::once(Err(error)))));
    let marked = (0..).zip(traversed).filter_map(|(ordinal, read)| {
        let mut read = match read {
            Ok(read) => read,
            Err(error) => return Some(Err(error)),
        };
        let mark = answers.verdict(ordinal, read.borrow());
        let duplicate = mark.is_duplicate();
        metrics
            .borrow_mut()
            .add(read.borrow(), duplicate, mark.optical, &header);
        let removed = match remove_all {
            true => duplicate,
            false => remove_sequencing && mark.kind == Some(md::SEQUENCING),
        };
        read.mark(mark.flags, duplicate_type, mark.kind);
        (!removed).then_some(Ok(read))
    });
    let mut sorted = header.clone();
    sorted.set_sort_order("coordinate");
    let (written, sort_order) = disq_header(&sorted);
    // The metrics follow the last read, and what refuses them leaves no reads written.
    let counted = std::iter::once_with(|| {
        let path = argument(parser, "metrics-file")?;
        let headers = vec![
            crate::command_line::expanded(tool, parser),
            format!("Started on: {}", java_display_now()),
        ];
        let file = metrics.take().file(&header, &headers);
        create_file(&path, file.as_bytes()).err().map(Err)
    });
    written_as_read(marked.chain(counted.flatten()), |marked| {
        let taken = sort_marked(parser, marked, order, &output)?;
        // `write_spark_sorted` past the sort.
        refuse_spark_cram_3_0(parser, &output)?;
        let parts = partition_reads(taken, recommended_reducers(parser), None, &output)?;
        write_spark_partitions(parser, &written, sort_order.as_deref(), parts, &output)
    })?;
    Ok(None)
}

/// The reads of a traversal, one at a time.
type Reads<'a, T = BamRecord> = Box<dyn Iterator<Item = Result<T, Thrown>> + 'a>;

/// The reads of an input, by its place among them: what is asked for of each, or each whole.
type Glance<'r, 'a> = &'r dyn Fn(usize, Fields) -> Result<Glances<'a, Thrown>, Thrown>;
type Traverse<'r, 'a> = &'r dyn Fn(usize) -> Result<Reads<'a>, Thrown>;

/// `SAMRecordSparkCodec.encode`, which every read that is shuffled goes through: what it says of
/// qualities that are not one a base, of a name longer than a BAM record's, and of a base that has
/// no code there.
fn not_shuffled(read: &BamRecord) -> Option<String> {
    use htsjdk_bam::bases::base_to_nibble;
    let (bases, quals) = (read.read_bases.len(), read.base_qualities.len());
    if quals != 0 && quals != bases {
        return Some(format!(
            "java.lang.RuntimeException: Mismatch between read length and quals length writing \
             read {}; read length: {bases}; quals length: {quals}",
            read.read_name
        ));
    }
    let length = read.read_name.len() + 1;
    if length > 255 {
        return Some(format!(
            "java.lang.IllegalArgumentException: Value ({length}) to large to be written as ubyte."
        ));
    }
    let bases = &read.read_bases;
    let bad = (bases.iter()).position(|base| base_to_nibble(*base).is_none())?;
    Some(format!(
        "java.lang.IllegalArgumentException: Bad base passed to charToCompressedBase{}: {}({})",
        ["High", "Low"][bad % 2],
        bases[bad] as char,
        bases[bad] as i8
    ))
}

/// The refusal of an input that is no BAM, where the reads each of its partitions has would show.
fn split_text(input: &str) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!(
            "Spark reads {input}, a SAM or CRAM, in several partitions, which show in what this \
             run writes: convert it to BAM, or give a --bam-partition-size above its size. This \
             message is the port's own and not GATK's."
        ),
    )
}

/// Where Disq cuts the reads of an input whose names are not grouped again, met as they pass.
#[derive(Default)]
struct Cuts {
    partitions: usize,
    /// The first read of each partition that has one past the first read of all.
    firsts: Vec<(usize, ReadPlace)>,
    next: usize,
    current: usize,
    /// `putReadsWithTheSameNameInTheSamePartition`: the first name of a partition goes to the one
    /// before it, and the reads after that name to the partition here.
    together: bool,
    moved: Option<(String, usize)>,
    moving: bool,
}

/// What tells a read from its neighbours.
// shortcut: two neighbours alike in all of it can be cut one read early, which only a name of
// secondary reads alone would show.
type ReadPlace = (String, u16, i32, i32);

fn read_place(read: &BamRecord) -> ReadPlace {
    let name = read.read_name.to_string();
    (name, read.flags, read.reference_index, read.alignment_start)
}

impl Cuts {
    fn new(
        parser: &Parser,
        (input, source): (&str, &ReadsDataSource),
        intervals: &[SimpleInterval],
        filter: &dyn Fn(&BamRecord) -> bool,
        together: bool,
    ) -> Result<Self, Thrown> {
        let mut cuts = Cuts {
            partitions: 1,
            together,
            ..Cuts::default()
        };
        if !input.to_ascii_lowercase().ends_with(".bam") {
            if !together && splits_of(parser, input) > 1 {
                return Err(split_text(input));
            }
            return Ok(cuts);
        }
        let reads = disq_reads(parser, source, intervals)?;
        cuts.partitions = reads.chunks.len().max(1);
        for partition in 0..reads.chunks.len() {
            for read in reads
                .iter(partition, |records| records)
                .map_err(reads_traversal_error)?
            {
                let read = read.map_err(reads_traversal_error)?;
                if filter(&read) {
                    cuts.firsts.push((partition, read_place(&read)));
                    break;
                }
            }
        }
        Ok(cuts)
    }

    /// What to say of a partition whose first read did not pass.
    fn missed(&self) -> Option<Thrown> {
        (self.next < self.firsts.len()).then(|| {
            Thrown::non_user(
                PORT_LIMITATION,
                "Spark reads this BAM in several partitions, and Disq would start one at bytes \
                 that are no read of the file. Give a --bam-partition-size above the file's size. \
                 This message is the port's own and not GATK's.",
            )
        })
    }

    fn partition(&mut self, read: &BamRecord) -> usize {
        let name = read.read_name.as_str();
        let here = (self.firsts.get(self.next))
            .filter(|(_, place)| place.0 == name && *place == read_place(read));
        if let Some((partition, _)) = here {
            self.current = *partition;
            self.next += 1;
            self.moving = self.together && self.current > 0;
            if self.moving && self.moved.as_ref().is_none_or(|(moved, _)| moved != name) {
                self.moved = Some((name.to_string(), self.current - 1));
            }
        }
        match &self.moved {
            Some((moved, to)) if self.moving && moved == name => *to,
            _ => {
                self.moving = false;
                self.current
            }
        }
    }
}

/// The partition a read of an input comes in.
type PartitionOf<'a> = &'a mut dyn FnMut(usize, &BamRecord) -> usize;

/// `MarkDuplicatesSpark.mark` as far as its verdicts, over the reads of each input, which it asks
/// for again rather than hold them; with what the coordinate sort of those reads takes.
fn mark_verdicts<'a>(
    parser: &Parser,
    header: &SamHeader,
    grouped: bool,
    (inputs, partition): (usize, PartitionOf<'_>),
    (glance, traversal): (Glance<'_, 'a>, Traverse<'_, 'a>),
    settings: Result<gatk_tools::mark_duplicates_spark::MarkArguments, Thrown>,
    failure: impl Fn(gatk_tools::mark_duplicates_spark::TaskFailure) -> Thrown,
) -> Result<(gatk_tools::mark_duplicates_spark::Answers, MarkedOrder), Thrown> {
    use gatk_tools::mark_duplicates_spark as md;
    let libraries = md::library_index(header);
    // `getHeaderReadGroupIndexMap` and `constructLibraryIndex`, on the driver.
    let on_the_driver = || {
        if header.read_groups.is_empty() {
            return Err(Thrown::user(
                "Bad input: Sam file header missing Read Group fields. MarkDuplicatesSpark \
                 currently requires reads to be labeled with read group tags, please add read \
                 groups tags to your reads",
            ));
        }
        library_index_refusal(libraries.len())
    };
    if grouped {
        on_the_driver()?;
    }
    // The first pass: what the grouping reads off each mapped read.
    let mut summaries = md::Summaries::new(grouped, tmp_dir(parser));
    let mut hit_indices = false;
    let (mut place, mut in_place, mut count) = (0, true, 0);
    let fields = Fields {
        bases: settings.as_ref().is_ok_and(md::MarkArguments::reads_bases),
        tags: match &settings {
            Ok(settings) if settings.reads_flow_tags() => MARKED_BY_FLOW,
            _ => MARKED_BY.tags,
        },
    };
    // `querynameSortReadsIfNecessary` samples the reads it sorts in a job of its own, before the
    // driver's checks; reads grouped already are met by the job that writes.
    let ended = |refusal| match grouped {
        true => write_job(refusal),
        false => refusal,
    };
    for at in 0..inputs {
        for record in glance(at, fields).map_err(ended)? {
            let record = record.map_err(ended)?;
            if let Some(message) = (!grouped).then(|| not_shuffled(&record)).flatten() {
                let late = false;
                return Err(failure(md::TaskFailure { message, late }));
            }
            let partition = if grouped { partition(at, &record) } else { 0 };
            hit_indices |= md::hit_index(&record).is_some();
            let before = std::mem::replace(
                &mut place,
                file_order(record.reference_index, record.alignment_start),
            );
            in_place &= before <= place;
            count += 1;
            if let Ok(settings) = &settings {
                summaries
                    .push(partition, &record, header, settings, &libraries)
                    .map_err(unsorted_reads)?;
            }
        }
    }
    on_the_driver()?;
    let settings = settings.map_err(write_job)?;
    // A refusal that prints the reads of a name finds them by a third traversal.
    let mut render = |_: usize, ordinals: &[u64]| -> Vec<String> {
        let mut found: Vec<Option<String>> = vec![None; ordinals.len()];
        let mut ordinal = 0u64;
        for at in 0..inputs {
            for record in traversal(at).into_iter().flatten().flatten() {
                for (slot, wanted) in found.iter_mut().zip(ordinals) {
                    if *wanted == ordinal {
                        *slot = Some(gatk_engine::assembly_region::render_read(&record, header));
                    }
                }
                ordinal += 1;
            }
        }
        found.into_iter().map(Option::unwrap_or_default).collect()
    };
    let answers = md::answers(summaries, &settings, &mut render)
        .map_err(unsorted_reads)?
        .map_err(failure)?;
    let order = match (!grouped && hit_indices, in_place) {
        (true, _) => MarkedOrder::ByNameFirst,
        (false, true) => MarkedOrder::InPlace(count),
        (false, false) => MarkedOrder::Any,
    };
    Ok((answers, order))
}

/// What the coordinate sort of the marked reads takes.
///
/// They come in the input's order, where the reference's come in the name order. The coordinate
/// sort is stable, so the two only differ between reads it ties; those share a name and every
/// flag, which the name order ties as well, except through the `HI` tag. Where a read carries one,
/// the name order is restored first.
#[derive(Clone, Copy, PartialEq)]
enum MarkedOrder {
    Any,
    ByNameFirst,
    /// These many reads come with their places in order: only the reads of one place are to sort.
    InPlace(u64),
}

/// The marked reads into the coordinate sort, or on their way through it: [`MarkedOrder::InPlace`]
/// takes them as they are asked for.
fn sort_marked<'a>(
    parser: &Parser,
    marked: impl Iterator<Item = Result<impl Into<Written>, Thrown>> + 'a,
    order: MarkedOrder,
    output: &str,
) -> Result<Taken<'a>, Thrown> {
    match order {
        MarkedOrder::Any => return take_reads(parser, Some("coordinate"), marked, output),
        MarkedOrder::InPlace(count) => {
            let output = output.to_string();
            let sorted = gatk_tools::external_sort::sort_in_place(
                marked.map(|read| {
                    let read: Written = read?.into();
                    match (read.not_shuffled(), read) {
                        (Some(refusal), _) => Err(evidence_task_failure(&refusal)),
                        (None, Written::Given(read)) => Ok(SortedRead::Whole(read)),
                        (None, Written::Sorted(read)) => Ok(read),
                    }
                }),
                SORT_BUDGET,
                tmp_dir(parser),
                move |error| sort_failure(&output)(error),
            );
            return Ok(Taken::InPlace(Box::new(sorted), count));
        }
        MarkedOrder::ByNameFirst => {}
    }
    let by_name = take_reads(parser, Some("queryname"), marked, output)?;
    let by_name = taken_records(by_name, output)?;
    take_reads(parser, Some("coordinate"), by_name, output)
}

/// `MarkDuplicatesSparkArgumentCollection`, with the optical finder's two settings as the caller's
/// tool has them.
fn mark_arguments(
    parser: &Parser,
    mode: &Parser,
    remove_sequencing: bool,
    read_name_regex: Option<&str>,
    pixel_distance: i32,
) -> Result<gatk_tools::mark_duplicates_spark::MarkArguments, Thrown> {
    use gatk_tools::mark_duplicates_spark as md;
    let mut tagging = match scalar(parser, "duplicate-tagging-policy").as_deref() {
        Some("All") => md::Tagging::All,
        Some("OpticalOnly") => md::Tagging::OpticalOnly,
        _ => md::Tagging::DontTag,
    };
    if remove_sequencing && tagging == md::Tagging::DontTag {
        tagging = md::Tagging::OpticalOnly;
    }
    let regex = md::ReadNameRegex::from_arg(read_name_regex).map_err(|error| {
        // `ReadNameParser` compiles it at the first name, in the job that writes.
        let given = read_name_regex.unwrap_or_default();
        match gatk_engine::java_regex::Pattern::compile(given) {
            Err(refused) => task_failed(Thrown::non_user(refused.java_class(), refused.message())),
            Ok(_) => Thrown::non_user(
                PORT_LIMITATION,
                format!(
                    "--read-name-regex {given} is one this port does not read: {error}. This \
                         message is the port's own and not GATK's."
                ),
            ),
        }
    })?;
    Ok(md::MarkArguments {
        scoring: match scalar(parser, "duplicate-scoring-strategy").as_deref() {
            Some("TOTAL_MAPPED_REFERENCE_LENGTH") => md::Scoring::TotalMappedReferenceLength,
            Some("FLOW_SUM_OF_BASE_QUALITIES") => md::Scoring::FlowSumOfBaseQualities,
            _ => md::Scoring::SumOfBaseQualities,
        },
        dont_mark_unmapped_mates: flag(parser, "do-not-mark-unmapped-mates"),
        tagging,
        read_name_regex: regex,
        pixel_distance,
        flow: md::FlowArguments {
            quality_sum_strategy: flag(mode, "flow-quality-sum-strategy"),
            end_location_significant: flag(mode, "single-end-reads-end-position-significant"),
            end_uncertainty: number_or(mode, "flow-end-pos-uncertainty", 0),
            use_clipped_locations: flag(mode, "single-end-reads-clipping-is-end"),
            skip_start_homopolymers: number_or(mode, "flow-skip-start-homopolymers", 0),
            q_is_known_end: flag(mode, "flow-q-is-known-end"),
        },
    })
}

/// `ReadsPipelineSpark.runTool` up to the caller: the reads marked, sorted, recalibrated from a
/// table of their own, written if asked, and put through the caller's filters at their defaults.
/// The duplicates stay: only `MarkDuplicatesSpark.runTool` removes any, and `new
/// OpticalDuplicateFinder()` is the default regex and distance whatever the tool was given.
///
/// The caller is handed a file of `--tmp-dir` that holds every read: the caller's filters are for it
/// to put them through.
pub(super) fn reads_pipeline_reads(
    parser: &Parser,
    source: &ReadsDataSource,
    header: &SamHeader,
    intervals: &[gatk_engine::interval::SimpleInterval],
    filters: &[gatk_tools::filter_resolution::ResolvedFilter],
) -> Result<(ReadsDataSource, SamHeader), Thrown> {
    spark_known_sites(parser)?;
    // `BwaSparkEngine`'s header is what follows the alignment.
    let engine = if flag(parser, "align") {
        Some(bwa_engine(parser, header)?)
    } else {
        None
    };
    let header = engine.as_ref().map_or(header, |(aligned, _)| aligned);
    let filter = read_filter(parser, filters, header)?;
    let aligned = match &engine {
        Some((aligned, image)) => {
            let paired = !flag(parser, "single-end-alignment");
            let aligner = bwa_aligner(paired, image, aligned)?;
            let reads = bwa_align((source, intervals, &filter), paired, aligner, aligned)?;
            Some(scratch_reads(parser, aligned, false, reads)?)
        }
        None => None,
    };
    // What the alignment filtered is not filtered again.
    let (traversal, filters): (Traversal, _) = match &aligned {
        Some(aligned) => ((aligned, &[], &|_| true), &[][..]),
        None => ((source, intervals, &filter), filters),
    };
    let malformed = reads_traversal_error;
    let glance = |_, fields| -> Result<Glances<'_, Thrown>, Thrown> {
        let reads = glanced(filters, traversal, fields).map_err(malformed)?;
        Ok(Box::new(reads.map(move |read| read.map_err(malformed))))
    };
    let reads = |_| -> Result<Reads<'_>, Thrown> {
        let (source, intervals, filter) = traversal;
        let reads =
            gatk_tools::read_walker::traverse_with_ordered_tags(source, intervals, true, filter);
        let reads = reads.map_err(malformed)?;
        Ok(Box::new(reads.map(move |read| read.map_err(malformed))))
    };
    let settings = mark_arguments(
        parser,
        parser,
        false,
        Some("<optimized capture of last three ':' separated fields as numeric values>"),
        100,
    );
    let grouped = header.attributes.get("SO") == Some("queryname")
        || header.attributes.get("GO") == Some("query");
    let failure = |failure: gatk_tools::mark_duplicates_spark::TaskFailure| {
        eprintln!("ERROR Executor - Exception in task 0.0 in stage 1.0 (TID 1)");
        Thrown::non_user("org.apache.spark.SparkException", failure.message)
    };
    let (answers, order) = mark_verdicts(
        parser,
        header,
        grouped,
        (1, &mut |at, _| at),
        (&glance, &reads),
        settings,
        failure,
    )?;
    let answers = RefCell::new(answers);
    let mut reads_header = header.clone();
    reads_header.set_sort_order("coordinate");
    let scratch = tmp_dir(parser).display().to_string();
    let sorted = || -> Result<Reads<'_>, Thrown> {
        let marked = (0..).zip(reads(0)?).map(|(ordinal, record)| {
            let mut record = record?;
            answers.borrow_mut().mark(ordinal, &mut record);
            Ok(record)
        });
        let sorted = sort_marked(parser, marked, order, &scratch)?;
        Ok(Box::new(taken_records(sorted, &scratch)?))
    };
    // The table and the recalibration both ask for the marked reads. Reads that come in place are
    // marked again, which is cheaper than writing them down; the others are sorted only once.
    let sorted_once = match order {
        MarkedOrder::InPlace(_) => None,
        _ => Some(scratch_reads(parser, &reads_header, true, sorted()?)?),
    };
    let marked = || -> Result<Reads<'_>, Thrown> {
        match &sorted_once {
            Some(file) => Ok(Box::new(traversed((file, &[], &|_| true))?)),
            None => sorted(),
        }
    };

    let mut for_table = Vec::new();
    for name in [
        "MappingQualityNotZeroReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
    ] {
        for_table.push(gatk_tools::filter_resolution::ResolvedFilter {
            name: name.to_string(),
            negated: false,
        });
    }
    let refused = std::cell::Cell::new(None);
    let refuse = |thrown: Thrown| refused.set(Some(thrown));
    let counted = || {
        let reads = marked().map_err(refuse).into_iter().flatten();
        Ok(reads.map_while(|read| read.map_err(refuse).ok()).map(Ok))
    };
    let counted = (&reads_header, counted);
    let table = super::recalibration_table_of(parser, counted, header, &for_table, false);
    if let Some(thrown) = refused.take() {
        return Err(thrown);
    }
    let table = table?.map_err(table_task_failure)?;
    tables_combine(header)?;
    let finished = gatk_tools::apply_bqsr::with_transformer(
        header,
        &table,
        &super::apply_bqsr_arguments(parser),
        |apply| {
            let recalibrated = marked()?.map(|record| apply(&record?).map_err(apply_bqsr_thrown));
            scratch_reads(parser, &reads_header, true, recalibrated)
        },
    )
    .map_err(apply_bqsr_thrown)??;
    drop(sorted_once);
    if let Some(output_bam) = argument(parser, "output-bam") {
        let every = traversed((&finished, &[], &|_| true))?;
        write_spark_sorted(parser, header, every, &output_bam, None)?;
    }
    Ok((finished, reads_header))
}

/// Reads as a source of their own, over a file of `--tmp-dir` that is gone once the source is, with
/// its index if they come in coordinate order. It is deflated, at the level that costs least:
/// inflated, the reads of a genome are eight times its BAM.
fn scratch_reads(
    parser: &Parser,
    header: &SamHeader,
    in_order: bool,
    reads: impl Iterator<Item = Result<BamRecord, Thrown>>,
) -> Result<ReadsDataSource, Thrown> {
    let lost = |error: std::io::Error| Thrown::non_user(PORT_FAILURE, error.to_string());
    let unread = |error: ReadsError| Thrown::non_user(PORT_FAILURE, format!("{error}"));
    let directory = tempfile::tempdir_in(tmp_dir(parser)).map_err(lost)?;
    let [path, index] = ["reads.bam", "reads.bam.bai"].map(|name| directory.path().join(name));
    let file = std::fs::File::create(&path).map_err(lost)?;
    let mut refused = None;
    let reads = reads.map_while(|read| read.map_err(|error| refused = Some(error)).ok());
    let written = gatk_tools::sam_output::write_stream(
        std::io::BufWriter::with_capacity(1 << 20, file),
        header,
        reads.map(Ok),
        in_order,
        1,
        htsjdk_bgzf::Deflater::Gkl,
    );
    if let Some(thrown) = refused {
        return Err(thrown);
    }
    let (_, bai) = written.map_err(unread)?;
    // Unlinked with its directory on the way out, and open until then.
    match bai {
        Some(bai) => {
            std::fs::write(&index, bai).map_err(lost)?;
            ReadsDataSource::open(&path, &index)
        }
        None => ReadsDataSource::open_unindexed(&path),
    }
    .map_err(unread)
}

/// Whether an unsorted write to `output` can take its reads as they come. A sharded output writes
/// its parts as it goes, so a refusal partway would leave a part behind: its reads are all taken
/// first.
fn streams_spark_output(parser: &Parser) -> bool {
    !flag(parser, "sharded-output")
}

/// `GATKSparkTool.writeReads` through `ReadsSparkSink` and Disq, as described above, unsorted: the
/// partitions the reads come in, which `cuts` tells, the reads taken as they come where
/// [`streams_spark_output`] lets them.
///
/// A refusal leaves no output: the writer renames its scratch file only at the end.
fn write_spark_streamed(
    parser: &Parser,
    header: &SamHeader,
    records: impl Iterator<Item = Result<impl ToWrite, Thrown>>,
    output: &str,
    cuts: Cuts,
) -> Result<(), Thrown> {
    refuse_spark_cram_3_0(parser, output)?;
    let (header, sort_order) = disq_header(header);
    let last = cuts.partitions.max(1) - 1;
    let cuts = RefCell::new(cuts);
    // The first read of each partition that has one, by its place in the output.
    let starts = RefCell::new(std::collections::VecDeque::new());
    let records = (0u64..).zip(records).map(|(ordinal, record)| {
        let record = record?;
        let mut cuts = cuts.borrow_mut();
        let before = cuts.current;
        let partition = record.placed().map_or(before, |read| cuts.partition(read));
        if partition != before {
            starts.borrow_mut().push_back((ordinal, partition));
        }
        Ok(record)
    });
    let parts: Reads<_> = if streams_spark_output(parser) {
        Box::new(records.map(|record| Ok((0, Some(record?.into())))))
    } else {
        let taken = take_reads(parser, None, records, output).map_err(write_job)?;
        partition_reads(taken, 1, None, output)?
    };
    let (mut ordinal, mut partition) = (0, 0);
    let parts = parts.filter_map(|part| match part {
        Ok((_, record)) => {
            let record = record?;
            if let Some((_, next)) = starts.borrow_mut().pop_front_if(|(at, _)| *at == ordinal) {
                partition = next;
            }
            ordinal += 1;
            Some(Ok((partition, Some(record))))
        }
        Err(refusal) => Some(Err(refusal)),
    });
    let missed = std::iter::once_with(|| cuts.borrow().missed().map(Err)).flatten();
    let parts = std::iter::once(Ok((0, None)))
        .chain(parts)
        .chain(missed)
        .chain((last > 0).then_some(Ok((last, None))));
    write_spark_partitions(parser, &header, sort_order.as_deref(), parts, output)
}

/// [`write_spark_streamed`] of reads no one changes, whose filter looks at [`NO_BASES`].
fn write_spark_untouched(
    parser: &Parser,
    header: &SamHeader,
    (source, intervals, filter): Traversal,
    output: &str,
) -> Result<(), Thrown> {
    let refused = reads_traversal_error;
    let as_read = lean_record::unchanged;
    let records =
        gatk_tools::read_walker::traverse_as_read(source, intervals, NO_BASES, as_read, filter)
            .map_err(|error| write_job(refused(error)))?
            .map(|record| record.map_err(refused));
    let cuts = written_cuts(parser, (source, intervals, filter), output)?;
    write_spark_streamed(parser, header, records, output, cuts)
}

/// The partitions of an output that is not sorted, where they show: in the files of
/// `--sharded-output`, and in the splitting index of a BAM.
fn written_cuts(
    parser: &Parser,
    (source, intervals, filter): Traversal,
    output: &str,
) -> Result<Cuts, Thrown> {
    let text = output.ends_with(".sam") || output.ends_with(".cram");
    let input = arguments(parser, "input").into_iter().next();
    match input {
        Some(input) if flag(parser, "sharded-output") || !text => {
            Cuts::new(parser, (&input, source), intervals, filter, false).map_err(write_job)
        }
        _ => Ok(Cuts::default()),
    }
}

/// `write` over reads it takes as they come, for a tool whose reference has them all before it
/// writes: a refusal of the writer's own first reads the rest, where a later traversal refusal wins.
fn written_as_read<T>(
    mut records: impl Iterator<Item = Result<T, Thrown>>,
    write: impl FnOnce(&mut dyn Iterator<Item = Result<T, Thrown>>) -> Result<(), Thrown>,
) -> Result<(), Thrown> {
    let mut read_failed = false;
    let mut taken = records
        .by_ref()
        .inspect(|record| read_failed |= record.is_err());
    match write(&mut taken) {
        Err(thrown) if !read_failed => Err(records.find_map(Result::err).unwrap_or(thrown)),
        result => result,
    }
}

/// [`write_spark_streamed`] sorting to the header first (`sortSamRecordsToMatchHeader`), over
/// `getRecommendedNumReducers()` partitions, of which Disq writes ONE STREAM EACH: a part file for
/// `--sharded-output`, and for a single file each partition's records compressed on their own
/// between the header and the terminator, the `.sbi` merged part by part. The reads are all taken,
/// their refusals with them, before anything is written.
fn write_spark_sorted(
    parser: &Parser,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<impl ToWrite, Thrown>>,
    output: &str,
    sketch: Option<Sketch>,
) -> Result<(), Thrown> {
    refuse_spark_cram_3_0(parser, output)?;
    refuse_duplicate_order(header)?;
    let compare = sort_comparator(header.attributes.get("SO"));
    if compare.is_none() {
        let cuts = match sketch {
            Some(sketch) => written_cuts(parser, sketch.traversal, output)?,
            None => Cuts::default(),
        };
        return write_spark_streamed(parser, header, records.into_iter(), output, cuts);
    }
    let (header, sort_order) = disq_header(header);
    let reducers = recommended_reducers(parser);
    // The sketch's reservoirs are fed in input order, as the reads are taken.
    let mut sketching = match (&sketch, compare) {
        (Some(sketch), Some(compare)) if reducers > 1 => {
            Some(Sketching::new(reducers, compare, sketch)?)
        }
        _ => None,
    };
    let records = records.into_iter().map(|record| record.map(Into::into));
    let records = records.inspect(|record| {
        if let (Some(sketching), Ok(record)) = (sketching.as_mut(), record) {
            sketching.push(record);
        }
    });
    let taken = take_reads(parser, sort_order.as_deref(), records, output).map_err(write_job)?;
    if let Some(sketch) = &sketch {
        // A partition Disq guessed wrong is read for the refusal it may hold.
        if sketch
            .followed
            .as_ref()
            .is_some_and(|followed| followed.strayed.get())
        {
            (sketch.sizes)()?;
        }
    }
    let sketched = sketching.and_then(Sketching::finish);
    let parts = partition_reads(taken, reducers, sketched, output)?;
    write_spark_partitions(parser, &header, sort_order.as_deref(), parts, output)
}

/// [`write_spark_sorted`] for the aligners, which call `ReadsSparkSink.writeReads` themselves, by the
/// overload that writes the `.bai` and the `.sbi` whatever the command line asked for.
fn write_aligned_reads(
    parser: &Parser,
    header: &SamHeader,
    records: impl Iterator<Item = Result<BamRecord, Thrown>>,
    output: &str,
    sort_to_header: bool,
) -> Result<(), Thrown> {
    let (header, sort_order) = disq_header(header);
    let sort_order = sort_order.as_deref();
    let both = (true, true);
    if sort_to_header {
        refuse_duplicate_order(&header)?;
        let parts = sorted_partitions(parser, sort_order, records, output)?;
        write_spark_indexed(parser, &header, sort_order, parts, output, both)
    } else {
        let records = records.map(|record| Ok((0, Some(Written::from(record?)))));
        let parts = std::iter::once(Ok((0, None))).chain(records);
        write_spark_indexed(parser, &header, sort_order, parts, output, both)
    }
}

/// The header `GATKSparkTool`'s merger makes of the input's, and its order: of `@HD` the current
/// version, `GO` and then `SO`, and nothing else the input's line held (`SS`, say).
fn disq_header(header: &SamHeader) -> (SamHeader, Option<String>) {
    let mut written = header.clone();
    written.attributes = SamHeader::default().attributes;
    written.set_group_order(header.attributes.get("GO").unwrap_or("none"));
    let sort_order = header.attributes.get("SO").map(str::to_string);
    written.set_sort_order(sort_order.as_deref().unwrap_or("unsorted"));
    (written, sort_order)
}

/// A read of the output and the partition it is written in, partitions in order; `None` opens a
/// partition that may hold nothing, which `--sharded-output` still writes a part for.
type Part = Result<(usize, Option<Written>), Thrown>;

/// A read to write: as the tool holds it, or encoded already, by a sort or in the input.
#[derive(Clone)]
enum Written {
    Given(Box<BamRecord>),
    Sorted(SortedRead),
}

impl Written {
    /// `f` of the read group it names, its qualities, and how many bases it has.
    fn look<T>(&self, f: impl FnOnce(Option<&str>, &[u8], usize) -> T) -> T {
        let decoded;
        let record = match self {
            Written::Given(record) => record,
            Written::Sorted(read) => {
                if let Some(look) = read.encoded().and_then(lean_record::group_and_qualities) {
                    let (group, qualities, bases) = look;
                    return f(group, qualities, bases);
                }
                decoded = read.clone().into_record();
                &decoded
            }
        };
        read_group_of(record, |group| {
            f(group, &record.base_qualities, record.read_bases.len())
        })
    }

    /// [`not_shuffled`], of a read that is not encoded already.
    fn not_shuffled(&self) -> Option<String> {
        match self {
            Written::Given(read) | Written::Sorted(SortedRead::Whole(read)) => not_shuffled(read),
            Written::Sorted(SortedRead::Encoded { .. }) => None,
        }
    }

    fn contigs(&self) -> [i32; 2] {
        match self {
            Written::Given(record) => [record.reference_index, record.mate_reference_index],
            Written::Sorted(read) => read.contigs(),
        }
    }

    fn into_record(self) -> BamRecord {
        match self {
            Written::Given(record) => *record,
            Written::Sorted(read) => read.into_record(),
        }
    }
}

/// A read on its way to be written.
trait ToWrite: Into<Written> {
    /// The read as it came in, unless it is one the tool has put in an order of its own.
    fn placed(&self) -> Option<&BamRecord> {
        None
    }
}

impl ToWrite for BamRecord {
    fn placed(&self) -> Option<&BamRecord> {
        Some(self)
    }
}

impl ToWrite for AsRead {
    fn placed(&self) -> Option<&BamRecord> {
        Some(self.borrow())
    }
}

impl ToWrite for SortedRead {}

impl From<BamRecord> for Written {
    fn from(record: BamRecord) -> Self {
        Written::Given(Box::new(record))
    }
}

impl From<SortedRead> for Written {
    fn from(read: SortedRead) -> Self {
        Written::Sorted(read)
    }
}

impl From<AsRead> for Written {
    fn from(read: AsRead) -> Self {
        Written::Sorted(read.into())
    }
}

impl From<Written> for SortedRead {
    fn from(read: Written) -> Self {
        match read {
            Written::Given(record) => SortedRead::new(*record),
            Written::Sorted(read) => read,
        }
    }
}

/// [`write_spark_sorted`] past the sort: the header as Disq writes it, and one stream per partition.
fn write_spark_partitions(
    parser: &Parser,
    header: &SamHeader,
    sort_order: Option<&str>,
    parts: impl IntoIterator<Item = Part>,
    output: &str,
) -> Result<(), Thrown> {
    let indices = (
        flag(parser, "create-output-bam-index"),
        flag(parser, "create-output-bam-splitting-index"),
    );
    write_spark_indexed(parser, header, sort_order, parts, output, indices)
}

fn write_failure(what: &str, error: String) -> Thrown {
    Thrown::non_user(PORT_FAILURE, format!("could not write {what}: {error}"))
}

/// `output` as Disq joins it from its parts: a file of its own, which takes the name from a link or
/// a file that has it. The directory it goes in is made with that of the parts, here gone again when
/// the write fails.
fn write_joined<T>(
    output: &str,
    write: impl FnOnce(&mut (dyn std::io::Write + Send)) -> Result<T, Thrown>,
) -> Result<T, Thrown> {
    let path = std::path::Path::new(output);
    let place = gatk_tools::output_file::Scratch::take_name;
    if path.is_dir() {
        return Err(Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "The output {output} is an existing folder. GATK deletes it with everything in it \
                 and puts the file there; this port leaves it alone. This message is the port's \
                 own and not GATK's."
            ),
        ));
    }
    let failed = |error: std::io::Error| write_failure(output, error.to_string());
    let missing = |dir: &&std::path::Path| !dir.as_os_str().is_empty() && !dir.exists();
    let mut above: Vec<_> = path.ancestors().skip(1).take_while(missing).collect();
    above.reverse();
    let mut made = Vec::new();
    let folders = above.into_iter().try_for_each(|dir| {
        // Through a `..`, one made just before can have brought this one into being.
        if !dir.is_dir() {
            std::fs::create_dir(dir)?;
            made.push(dir);
        }
        Ok(())
    });
    let written = folders.map_err(failed).and_then(|()| {
        gatk_tools::sam_output::write_file(path, place, write)
            .and_then(|written| written.map_err(failed))
    });
    if written.is_err() {
        // Never what another put there since: only a folder that is empty goes.
        for dir in made.iter().rev() {
            let _ = std::fs::remove_dir(dir);
        }
    }
    written
}

/// [`write_spark_partitions`], told which of the `.bai` and the `.sbi` to write.
///
/// The reads are written as they come, to a scratch file put in `output`'s place once they all are,
/// and both indices are built beside them.
fn write_spark_indexed(
    parser: &Parser,
    header: &SamHeader,
    sort_order: Option<&str>,
    parts: impl IntoIterator<Item = Part>,
    output: &str,
    (write_bai, write_sbi): (bool, bool),
) -> Result<(), Thrown> {
    use std::io::Write;
    let (level, deflater) = output_compression(parser);
    let failed = write_failure;
    let parts = parts.into_iter().map(|part| {
        let (index, record) = part.map_err(write_job)?;
        if let Some(record) = &record {
            ask_for_contigs(record.contigs())
                .map_err(|error| write_job(reads_traversal_error(error)))?;
        }
        Ok((index, record))
    });
    if flag(parser, "sharded-output") {
        let directory = std::path::Path::new(output);
        std::fs::create_dir_all(directory).map_err(|error| failed(output, error.to_string()))?;
        // Hadoop's committer names the parts once the job is done.
        let mut written = Vec::new();
        let mut open = |index: usize| {
            let part = directory.join(format!("part-r-{index:05}.bam"));
            gatk_tools::output_file::Scratch::create(&part)
                .and_then(|(scratch, file)| {
                    written.push((scratch, part));
                    htsjdk_bam::writer::BamWriter::with_compression(
                        std::io::BufWriter::new(file),
                        header,
                        level,
                        deflater,
                    )
                })
                .map_err(|error| failed(output, error.to_string()))
        };
        let close = |writer: htsjdk_bam::writer::BamWriter<std::io::BufWriter<std::fs::File>>| {
            writer
                .finish()
                .and_then(|mut file| file.flush())
                .map_err(|error| failed(output, error.to_string()))
        };
        let mut current: Option<(usize, _, _)> = None;
        for part in parts {
            let (index, record) = part?;
            while current.as_ref().is_none_or(|(open, ..)| *open < index) {
                let next = current.as_ref().map_or(0, |(open, ..)| open + 1);
                if let Some((_, writer, _)) = current.take() {
                    close(writer)?;
                }
                // Each part's writer checks its own reads, and has no name, as that of SAM text.
                let unnamed = std::path::Path::new(".sam");
                let order = gatk_tools::sam_output::SortCheck::new(header, unnamed);
                current = Some((next, open(next)?, order));
            }
            if let (Some(record), Some((_, writer, order))) = (record, current.as_mut()) {
                let record = record.into_record();
                order
                    .check(&record)
                    .map_err(|error| write_job(reads_traversal_error(error)))?;
                writer
                    .write(&record)
                    .map_err(|error| not_written(header, &record, false, error))
                    .map_err(|error| write_job(reads_traversal_error(error)))?;
            }
        }
        if let Some((_, writer, _)) = current {
            close(writer)?;
        }
        return (written.into_iter())
            .try_for_each(|(scratch, part)| scratch.put_in_place(&part))
            .and_then(|()| std::fs::write(directory.join("_SUCCESS"), b""))
            .map_err(|error| failed(output, error.to_string()));
    }

    if output.ends_with(".cram") {
        return write_disq_cram(parser, header, parts, output);
    }

    if output.ends_with(".sam") {
        // Disq's SAM writer: the text, whatever the partitions, and no index of any kind.
        let name_of = |index: i32| -> &str {
            usize::try_from(index)
                .ok()
                .and_then(|index| header.sequences.get(index))
                .map_or("*", |sequence| sequence.name.as_str())
        };
        // `SAMTextHeaderCodec.encode(.., false)`: the writer prints the current version.
        let mut text_header = header.clone();
        text_header.attributes.set(
            htsjdk_bam::header::VERSION_TAG,
            htsjdk_bam::header::CURRENT_VERSION,
        );
        return write_joined(output, |out| {
            let io = |error: std::io::Error| failed(output, error.to_string());
            let text = text_header.encode();
            out.write_all(&gatk_tools::sam_output::ascii(&text))
                .map_err(io)?;
            for part in parts {
                let Some(record) = part?.1 else { continue };
                let record = record.into_record();
                gatk_engine::read::ask_for_quality_string(&record);
                let line = htsjdk_bam::text::write_alignment(
                    &record,
                    name_of(record.reference_index),
                    name_of(record.mate_reference_index),
                )
                .ok_or_else(|| failed(output, "the SAM text could not be built".to_string()))?;
                gatk_tools::sam_output::ask_for_tag_names(&record, &line)
                    .map_err(reads_traversal_error)?;
                // Disq trims each line: a read without a name loses its first tab.
                let line = line.trim_matches(|each| each <= ' ');
                out.write_all(line.as_bytes()).map_err(io)?;
                out.write_all(b"\n").map_err(io)?;
            }
            Ok::<(), Thrown>(())
        });
    }

    let granularity = number_or(parser, "splitting-index-granularity", 4096).max(1) as u64;
    write_bam_parts(
        header,
        sort_order,
        parts,
        output,
        (write_bai, write_sbi.then_some(granularity)),
        (level, deflater),
    )
}

/// The BAM of [`write_spark_indexed`]: the `.bai` beside a coordinate-sorted one, if asked, and the
/// `.sbi` of a granularity.
fn write_bam_parts(
    header: &SamHeader,
    sort_order: Option<&str>,
    parts: impl IntoIterator<Item = Part>,
    output: &str,
    (write_bai, splitting): (bool, Option<u64>),
    (level, deflater): (u32, htsjdk_bgzf::Deflater),
) -> Result<(), Thrown> {
    use std::io::Write;
    let failed = write_failure;
    let mut parts = parts.into_iter().peekable();
    // Each partition's records, whose offsets the splitting index records relative to the whole
    // file. `SBIIndexMerger` keeps every part's own offsets, counted from that part's first
    // record, shifted to where the part starts.
    let granularity = splitting.unwrap_or(u64::MAX);
    // shortcut: the index is the one `BuildBamIndex` reads off the whole file; Disq merges one per
    // part with `BAMIndexMerger`, which is the same index on every array row measured so far.
    // Port the merger if a multi-partition row ever disagrees.
    let mut indexer = (write_bai && sort_order == Some("coordinate")).then(|| {
        let lengths = header.sequences.iter().map(|s| s.length).collect();
        gatk_tools::build_bam_index::Indexer::new(lengths)
    });
    let mut sbi = htsjdk_bam::sbi::SbiIndexWriter::new(1);
    let mut records = 0u64;
    let length = write_joined(output, |out| {
        let io = |error: std::io::Error| failed(output, error.to_string());
        // The header part, by the writer that keeps the header's own version: the input's in the
        // PathSeq tools, which read it past the merger.
        let header_part =
            htsjdk_bam::writer::write_bam_header_block_with(header, level, deflater).map_err(io)?;
        out.write_all(&header_part).map_err(io)?;
        let mut length = header_part.len() as u64;
        let mut encoded = Vec::new();
        while let Some(Ok((partition, _))) = parts.peek() {
            let partition = *partition;
            let shift = length << 16;
            let mut stream = gatk_engine::bgzf::writer(&mut *out, level);
            // What `BuildBamIndex` records of a read: its chunk ends where the next read starts,
            // and the last one of a part where the part ends, as a reader at the end of a block
            // points at the next.
            let mut last: Option<(Written, htsjdk_bam::index::Chunk)> = None;
            let mut index = 0u64;
            while let Some(Ok((next, _))) = parts.peek() {
                if *next != partition {
                    break;
                }
                let Some(Ok((_, Some(record)))) = parts.next() else {
                    continue;
                };
                let encoding = match &record {
                    Written::Given(record) => Some(&**record),
                    Written::Sorted(read) => match read {
                        SortedRead::Encoded { .. } => None,
                        SortedRead::Whole(record) => Some(&**record),
                    },
                };
                if let Some(record) = encoding {
                    encoded.clear();
                    record
                        .encode_into(&mut encoded)
                        .map_err(|error| {
                            not_written(header, record, false, WriteError::Encode(error))
                        })
                        .map_err(|error| write_job(reads_traversal_error(error)))?;
                }
                let encoded = match &record {
                    Written::Sorted(SortedRead::Encoded { bytes, .. }) => bytes,
                    _ => encoded.as_slice(),
                };
                let indexing = indexer.is_some();
                if indexing || index.is_multiple_of(granularity) {
                    let start = shift + stream.file_pointer().map_err(io)?;
                    if index.is_multiple_of(granularity) {
                        sbi.process_record(start)
                            .map_err(|error| failed(&format!("{output}.sbi"), error))?;
                    }
                    if let (Some(indexer), Some((read, chunk))) = (&mut indexer, last.take()) {
                        index_read(indexer, header, read, chunk)?;
                    }
                    stream.write_all(encoded).map_err(io)?;
                    if indexing {
                        let end = shift + stream.file_pointer().map_err(io)?;
                        let chunk = htsjdk_bam::index::Chunk { start, end };
                        last = Some((record, chunk));
                    }
                } else {
                    stream.write_all(encoded).map_err(io)?;
                }
                index += 1;
                records += 1;
            }
            stream.flush().map_err(io)?;
            length += stream.file_pointer().map_err(io)? >> 16;
            stream.into_inner_without_terminator().map_err(io)?;
            if let (Some(indexer), Some((read, chunk))) = (&mut indexer, last) {
                let chunk = htsjdk_bam::index::Chunk {
                    end: length << 16,
                    ..chunk
                };
                index_read(indexer, header, read, chunk)?;
            }
        }
        if let Some(Err(_)) = parts.peek() {
            return Err(parts.next().and_then(Result::err).expect("the refusal"));
        }
        out.write_all(&gatk_engine::bgzf::EOF_BLOCK).map_err(io)?;
        Ok(length)
    })?;

    if let Some(indexer) = indexer {
        std::fs::write(format!("{output}.bai"), indexer.finish())
            .map_err(|error| failed(&format!("{output}.bai"), error.to_string()))?;
    }
    if splitting.is_some() {
        let terminator_offset = length << 16;
        let file_length = length + gatk_engine::bgzf::EOF_BLOCK.len() as u64;
        let mut index = sbi
            .finish(terminator_offset, file_length, None, None)
            .map_err(|error| failed(&format!("{output}.sbi"), error))?;
        // The merged header carries every record and the parts' granularity, where a writer fed
        // only the kept offsets counted those at a granularity of one.
        index[44..52].copy_from_slice(&records.to_le_bytes());
        index[52..60].copy_from_slice(&granularity.to_le_bytes());
        std::fs::write(format!("{output}.sbi"), index)
            .map_err(|error| failed(&format!("{output}.sbi"), error.to_string()))?;
    }
    Ok(())
}

/// Disq's `CramSink`: a header part, one part per partition, and the terminator, merged.
///
/// * The header part is `CRAMContainerStreamWriter.writeHeader` on a stream named
///   `<parts directory>/header`, and that NAME is the file definition's id, where a
///   non-Spark CRAM carries its own URI. The parts directory is `--output-shard-tmp-dir`, or
///   `<output>.parts/` as `ReadsSparkSink.getDefaultPartsDirectory` builds it.
/// * Each partition is a fresh `CRAMContainerStreamWriter` closed by `finish(false)`: containers
///   only, its record counter and tag blocks starting over, and nothing for an empty partition.
/// * The terminator is `CramIO.writeCramEOF` of CRAM 3.1.
///
/// No index is written: `CramSink` makes only a `.crai`, which GATK never asks for, and ignores
/// the `.bai` and `.sbi` options.
fn write_disq_cram(
    parser: &Parser,
    header: &SamHeader,
    parts: impl Iterator<Item = Part>,
    output: &str,
) -> Result<(), Thrown> {
    use htsjdk_cram::writer::CramWriter;
    // `ReadsSparkSource.checkCramReference`, which `ReadsSparkSink.writeReads` opens with.
    let reference = argument(parser, "reference")
        .ok_or_else(|| Thrown::user("A reference is required for CRAM input".to_string()))?;
    if !std::path::Path::new(&reference).exists() {
        return Err(Thrown::user(format!(
            "The specified fasta file ({reference}) does not exist."
        )));
    }
    let directory =
        argument(parser, "output-shard-tmp-dir").unwrap_or_else(|| format!("{output}.parts/"));
    let header_id = format!("{directory}/header");
    let mut source = cram_reference(&reference);
    let refused = |error: htsjdk_cram::reader::CramError| {
        Thrown::non_user(error.java_exception(), error.message())
    };
    // Disq writes CRAM 3.1 only, which `refuse_spark_cram_3_0` has made sure of.
    let options = super::reads_output::cram_options(1);
    // A writer given no records writes its header and the terminator; a partition's containers
    // are what a writer of the same header writes between the two.
    let empty = CramWriter::with_options(header, &header_id, source.as_mut(), options);
    let empty = empty.finish().map_err(refused)?.0;
    // `CramIO.ZERO_F_EOF_MARKER`, the version 3 terminator every writer ends with.
    let eof = 38;
    let (start, terminator) = empty.split_at(empty.len() - eof);
    let io = |error: std::io::Error| write_failure(output, error.to_string());
    let mut parts = parts.peekable();
    write_joined(output, |out| {
        out.write_all(start).map_err(io)?;
        while let Some(Ok((partition, _))) = parts.peek() {
            let partition = *partition;
            let mut writer = CramWriter::with_options(header, &header_id, source.as_mut(), options);
            // The header, which is written.
            writer.take_output();
            let own = |part: &Part| part.as_ref().is_ok_and(|(next, _)| *next == partition);
            while let Some(part) = parts.next_if(own) {
                let Some(record) = part?.1 else { continue };
                writer.write(record.into_record()).map_err(refused)?;
                out.write_all(&writer.take_output()).map_err(io)?;
            }
            let rest = writer.finish().map_err(refused)?.0;
            out.write_all(&rest[..rest.len() - eof]).map_err(io)?;
        }
        if let Some(Err(thrown)) = parts.next() {
            return Err(thrown);
        }
        out.write_all(terminator).map_err(io)
    })
}

/// `BAMIndexer.processAlignment` for a read as it is written, whose refusal fails the job.
fn index_read(
    indexer: &mut gatk_tools::build_bam_index::Indexer,
    header: &SamHeader,
    read: Written,
    chunk: htsjdk_bam::index::Chunk,
) -> Result<(), Thrown> {
    let (reference_index, start, end, unmapped) = match &read {
        Written::Given(read) => (
            read.reference_index,
            read.alignment_start,
            read.alignment_end(),
            read.read_unmapped(),
        ),
        Written::Sorted(read) => read.span(),
    };
    indexer
        .process(reference_index, (start, end), unmapped, chunk)
        .ok_or_else(|| {
            let names: Vec<String> = header.sequences.iter().map(|s| s.name.clone()).collect();
            let refusal = indexer.refusal(&read.into_record(), &names);
            write_job(evidence_task_failure(&format!(
                "htsjdk.samtools.SAMException: {refusal}"
            )))
        })
}

type Compare = fn(&SortedRead, &SortedRead) -> std::cmp::Ordering;

/// `ReadsSparkSink.getSAMRecordComparator`: `HeaderlessSAMRecordCoordinateComparator` for a
/// coordinate-sorted header and htsjdk's `SAMRecordQueryNameComparator` for a queryname-sorted one.
fn sort_comparator(sort_order: Option<&str>) -> Option<Compare> {
    match sort_order {
        Some("coordinate") => Some(SortedRead::by_coordinate),
        Some("queryname") => Some(SortedRead::by_query_name),
        _ => None,
    }
}

/// What `getSAMRecordComparator` says, on the driver, of a write that sorts to a header in the one
/// order it has no comparator for.
fn refuse_duplicate_order(header: &SamHeader) -> Result<(), Thrown> {
    match header.attributes.get("SO") {
        Some("duplicate") => Err(Thrown {
            failure: Failure::User,
            exception:
                "org.broadinstitute.hellbender.exceptions.UserException$UnimplementedFeature",
            message: Some("The sort order \"duplicate\" is not supported in Spark.".to_string()),
        }),
        _ => Ok(()),
    }
}

/// What a sorted write holds in memory, at most, before its sorted runs spill to `--tmp-dir`.
const SORT_BUDGET: usize = 128 << 20;

/// The reads `sortSamRecordsToMatchHeader` takes: in the sort the header's order names, or as
/// they came for any other order.
enum Taken<'a> {
    /// In the order it compares by, or as they came.
    Sorting(
        gatk_tools::external_sort::ExternalSorter<SortedRead, Compare>,
        Option<Compare>,
    ),
    /// Coordinate-sorted as they are taken, and how many there are.
    InPlace(Reads<'a, SortedRead>, u64),
}

/// Every read, into a stable sort with [`sort_comparator`]. Any other order is written as it was
/// read.
///
/// The sort is stable, as Spark's `TimSort` is, so equal keys keep the traversal's order.
fn take_reads(
    parser: &Parser,
    sort_order: Option<&str>,
    records: impl IntoIterator<Item = Result<impl Into<Written>, Thrown>>,
    output: &str,
) -> Result<Taken<'static>, Thrown> {
    let compare = sort_comparator(sort_order);
    let mut sorter = gatk_tools::external_sort::ExternalSorter::new(
        compare.unwrap_or(|_, _| std::cmp::Ordering::Equal),
        SORT_BUDGET,
        tmp_dir(parser),
    );
    if sort_order == Some("queryname") {
        sorter = sorter.with_keys(SortedRead::name_keys);
    }
    for record in records {
        // What does not encode is left whole, and a sort has it shuffled.
        let record: Written = record?.into();
        let record = Written::Sorted(record.into());
        let refusal = compare.and_then(|_| record.not_shuffled());
        if let Some(refusal) = refusal {
            return Err(evidence_task_failure(&refusal));
        }
        sorter.push(record.into()).map_err(sort_failure(output))?;
    }
    Ok(Taken::Sorting(sorter, compare))
}

/// The reads [`take_reads`] took, in their order.
fn taken_records<'a>(
    taken: Taken<'a>,
    output: &str,
) -> Result<impl Iterator<Item = Result<BamRecord, Thrown>> + 'a, Thrown> {
    let parts = partition_reads(taken, 1, None, output)?;
    Ok(parts.filter_map(|part| match part {
        Ok((_, record)) => record.map(|record| Ok(record.into_record())),
        Err(error) => Some(Err(error)),
    }))
}

/// A run that could not be written or read back, or a read its run refused, as the writer would.
fn sort_failure(output: &str) -> impl Fn(std::io::Error) -> Thrown + '_ {
    move |error| Thrown::non_user(PORT_FAILURE, format!("could not write {output}: {error}"))
}

/// `getRecommendedNumReducers`: the argument, else one per ten megabytes of input.
pub(super) fn recommended_reducers(parser: &Parser) -> usize {
    let reducers = number_or(parser, "num-reducers", 0).max(0) as usize;
    if reducers != 0 {
        return reducers;
    }
    let mut inputs = arguments(parser, "input");
    inputs.sort();
    inputs.dedup();
    let size: u64 = inputs
        .iter()
        .filter_map(|input| std::fs::metadata(input).ok())
        .map(|data| data.len())
        .sum();
    1 + (size / (10 * 1024 * 1024)) as usize
}

/// `SparkUtils.sortUsingElementsAsKeys`: `sortByKey` over a `RangePartitioner` of
/// `getRecommendedNumReducers()` partitions, as [`take_reads`] and [`partition_reads`] do it.
fn sorted_partitions(
    parser: &Parser,
    sort_order: Option<&str>,
    records: impl IntoIterator<Item = Result<BamRecord, Thrown>>,
    output: &str,
) -> Result<Box<dyn Iterator<Item = Part>>, Thrown> {
    let taken = take_reads(parser, sort_order, records, output)?;
    partition_reads(taken, recommended_reducers(parser), None, output)
}

/// What `RangePartitioner.sketch` needs that the reads alone do not say: `shift`, the id of the
/// RDD it builds, which counts the RDDs the tool made before (the reference logs it plus one, as
/// the `MapPartitionsRDD` of the `sortByKey` stage); and the input partitions, either followed as
/// the reads pass or, by their sizes, counted beforehand.
struct Sketch<'a> {
    shift: i32,
    traversal: Traversal<'a>,
    followed: Option<std::rc::Rc<Followed>>,
    sizes: Box<dyn Fn() -> Result<Vec<usize>, Thrown> + 'a>,
}

/// Where a traversal of the whole file stands among the partitions Disq cuts it into.
struct Followed {
    partitions: usize,
    /// The partition of the last read taken.
    current: std::cell::Cell<usize>,
    /// A partition does not start at the read that follows the one before it: Disq's guess has
    /// lost reads, or found some that are none.
    strayed: std::cell::Cell<bool>,
}

/// The tool's reads and their [`Sketch`] for a write sorted to `header`. Over a whole file the
/// reads are read by the cursor that reads Disq's chunks, so one traversal does for both; `next`
/// is what takes them from it.
fn sketched_reads<'a, T: Borrow<BamRecord> + From<BamRecord> + 'a>(
    parser: &'a Parser,
    header: &SamHeader,
    traversal: Traversal<'a>,
    shift: i32,
    mut next: impl FnMut(&mut Records<'a>) -> Option<Result<T, ReadsError>> + 'a,
) -> Result<(Reads<'a, T>, Sketch<'a>), Thrown> {
    let (source, intervals, filter) = traversal;
    let mut sketch = Sketch {
        shift,
        traversal,
        followed: None,
        sizes: Box::new(move || disq_partition_sizes(parser, source, intervals, filter)),
    };
    let refused = reads_traversal_error;
    if recommended_reducers(parser) > 1
        && sort_comparator(header.attributes.get("SO")).is_some()
        && intervals.is_empty()
        && !source.traverses_unmapped()
    {
        let chunks = disq_reads(parser, source, intervals)?.chunks;
        let mut records = source.records_all().map_err(refused)?;
        if chunks.len() > 1 && records.position().is_some() {
            let followed = std::rc::Rc::new(Followed {
                partitions: chunks.len(),
                current: Default::default(),
                strayed: Default::default(),
            });
            sketch.followed = Some(followed.clone());
            let mut chunks = chunks
                .into_iter()
                .enumerate()
                .filter_map(|(index, chunk)| Some((index, chunk?)))
                .peekable();
            let mut end = 0;
            let records = std::iter::from_fn(move || loop {
                let at = records.position().unwrap_or(0);
                let Some(record) = next(&mut records) else {
                    if chunks.peek().is_some() {
                        followed.strayed.set(true);
                    }
                    return None;
                };
                let record = match record {
                    Ok(record) => record,
                    Err(error) => return Some(Err(refused(error))),
                };
                if at >= end {
                    match chunks.next() {
                        Some((index, chunk)) if chunk.start == at => {
                            followed.current.set(index);
                            end = chunk.end;
                        }
                        _ => {
                            followed.strayed.set(true);
                            end = u64::MAX;
                        }
                    }
                }
                if filter(record.borrow()) {
                    return Some(Ok(record));
                }
            });
            return Ok((Box::new(records), sketch));
        }
    }
    let next = Rc::new(RefCell::new(next));
    let read = move |mut records: Records<'a>| {
        let next = next.clone();
        std::iter::from_fn(move || (next.borrow_mut())(&mut records))
    };
    let records = gatk_tools::read_walker::traverse_as(source, intervals, false, read, filter)
        .map_err(refused)?
        .map(move |record| record.map_err(refused));
    Ok((Box::new(records), sketch))
}

/// The reads of each partition Disq cuts the input into, as the tool's traversal keeps them; empty
/// when Disq makes one partition, which then holds every read.
fn disq_partition_sizes(
    parser: &Parser,
    source: &ReadsDataSource,
    intervals: &[gatk_engine::interval::SimpleInterval],
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<Vec<usize>, Thrown> {
    let reads = disq_reads(parser, source, intervals)?;
    if reads.chunks.len() == 1 {
        return Ok(Vec::new());
    }
    let refused = reads_traversal_error;
    (0..reads.chunks.len())
        .map(|partition| {
            let mut count = 0;
            for record in reads.iter(partition, |records| records).map_err(refused)? {
                count += usize::from(filter(&record.map_err(refused)?));
            }
            Ok(count)
        })
        .collect()
}

/// `RangePartitioner.sketch` fed as the reads are taken, in their input order: one reservoir per
/// input partition of [`Sketch`], cut where each partition's reads end.
struct Sketching {
    partitions: usize,
    compare: Compare,
    inputs: Inputs,
    per_partition: usize,
    reservoirs: Vec<gatk_tools::spark_range_partitioner::Reservoir<SortedRead>>,
    seen: usize,
}

/// Which input partition a read taken belongs to.
enum Inputs {
    /// The sizes, the partition being fed, and the count of reads at which it ends.
    Counted {
        sizes: Vec<usize>,
        current: usize,
        end: usize,
    },
    Followed(std::rc::Rc<Followed>),
}

impl Sketching {
    fn new(partitions: usize, compare: Compare, sketch: &Sketch) -> Result<Sketching, Thrown> {
        use gatk_tools::spark_range_partitioner as range;
        let (inputs, count) = match &sketch.followed {
            Some(followed) => (Inputs::Followed(followed.clone()), followed.partitions),
            None => {
                let sizes = (sketch.sizes)()?;
                let count = sizes.len().max(1);
                let end = sizes.first().copied().unwrap_or(usize::MAX);
                let counted = Inputs::Counted {
                    sizes,
                    current: 0,
                    end,
                };
                (counted, count)
            }
        };
        let (per_partition, _) = range::sample_sizes(partitions, count);
        let reservoirs = (0..count)
            .map(|index| range::Reservoir::new(per_partition, index as i32, sketch.shift))
            .collect();
        Ok(Sketching {
            partitions,
            compare,
            inputs,
            per_partition,
            reservoirs,
            seen: 0,
        })
    }

    /// The next read in input order; past the sizes counted, the last partition takes it and
    /// [`Sketching::finish`] finds the count does not add up.
    fn push(&mut self, record: &Written) {
        let at = match &mut self.inputs {
            Inputs::Counted {
                sizes,
                current,
                end,
            } => {
                while *current + 1 < self.reservoirs.len() && self.seen >= *end {
                    *current += 1;
                    *end += sizes[*current];
                }
                *current
            }
            Inputs::Followed(followed) => followed.current.get(),
        };
        self.reservoirs[at].push_with(|| record.clone().into());
        self.seen += 1;
    }

    /// The bounds, or `None` where Spark draws a sample this port cannot reproduce: input
    /// partitions that do not count the reads taken, or an imbalanced partition Spark samples
    /// again. [`partition_reads`] then splits by count.
    fn finish(self) -> Option<Vec<SortedRead>> {
        use gatk_tools::spark_range_partitioner as range;
        if self.partitions <= 1 || self.seen == 0 {
            return Some(Vec::new());
        }
        let adds_up = match &self.inputs {
            Inputs::Counted { sizes, .. } => {
                sizes.len() <= 1 || sizes.iter().sum::<usize>() == self.seen
            }
            Inputs::Followed(followed) => !followed.strayed.get(),
        };
        let sketches = if self.seen <= self.per_partition {
            // No partition holds more than all of them: every key is its sketch, however they
            // are cut, so the reservoirs hold every read in input order.
            let all: Vec<SortedRead> = self
                .reservoirs
                .into_iter()
                .flat_map(|reservoir| reservoir.finish().0)
                .collect();
            vec![(all, self.seen as u64)]
        } else if !adds_up {
            return None;
        } else {
            self.reservoirs
                .into_iter()
                .map(range::Reservoir::finish)
                .collect()
        };
        let compare = self.compare;
        range::bounds(sketches, self.partitions, compare).ok()
    }
}

/// The sort itself, into `reducers` partitions.
///
/// `RangePartitioner`'s bounds: the `sketched` ones where [`Sketching`] reproduced Spark's sample,
/// else the bounds as the sketch takes every key: weight one each, then
/// `determineBounds(candidates, min(partitions, candidates))`. A read goes to the first bound it is
/// not greater than (`getPartition`); the reads come in order, so that is decided as they pass.
///
/// Past `sampleSizePerPartition` keys an input partition, Spark draws a reservoir sample instead,
/// and without a sketch its bounds differ. They are not reproduced there, by decision: the bounds
/// only decide where one part's BGZF stream ends and the next begins, so they change the compressed
/// bytes and the `.bai` and `.sbi` offsets into them, never the decompressed reads. Splitting by
/// count keeps the output a function of the reads alone, whatever the threads or the hardware.
fn partition_reads<'a>(
    taken: Taken<'a>,
    partitions: usize,
    sketched: Option<Vec<SortedRead>>,
    output: &str,
) -> Result<Box<dyn Iterator<Item = Part> + 'a>, Thrown> {
    let (mut sorted, count, compare): (Reads<SortedRead>, _, Option<Compare>) = match taken {
        Taken::InPlace(reads, count) => (reads, count, Some(SortedRead::by_coordinate)),
        Taken::Sorting(sorter, compare) => {
            let count = sorter.len();
            let sorted = sorter.finish().map_err(sort_failure(output))?;
            let output = output.to_string();
            let sorted = sorted.map(move |read| read.map_err(sort_failure(&output)));
            (Box::new(sorted), count, compare)
        }
    };
    let count = count as usize;
    // Unsorted reads stay in the one partition they came in.
    let (compare, bounds): (Compare, _) = match compare {
        Some(compare) if partitions > 1 && count > 0 => (compare, partitions.min(count) - 1),
        _ => (|_, _| std::cmp::Ordering::Equal, 0),
    };
    let step = count as f64 / (bounds + 1) as f64;
    let mut cumulative = 0.0f64;
    let mut target = step;
    let mut found = 0usize;
    let mut last_bound: Option<SortedRead> = None;
    let mut done = false;
    Ok(Box::new(std::iter::from_fn(move || {
        if done {
            return None;
        }
        let Some(record) = sorted.next() else {
            // The last partition, which no bound closes, may hold nothing.
            done = true;
            return Some(Ok((sketched.as_ref().map_or(found, Vec::len), None)));
        };
        let record = match record {
            Ok(record) => record,
            Err(thrown) => {
                done = true;
                return Some(Err(thrown));
            }
        };
        if let Some(sketched) = &sketched {
            while found < sketched.len() && compare(&record, &sketched[found]).is_gt() {
                found += 1;
            }
            return Some(Ok((found, Some(Written::Sorted(record)))));
        }
        let partition = match &last_bound {
            Some(bound) if compare(&record, bound).is_le() => found - 1,
            _ => found,
        };
        if found < bounds {
            cumulative += 1.0;
            if cumulative >= target
                && last_bound
                    .as_ref()
                    .is_none_or(|previous| compare(&record, previous).is_gt())
            {
                last_bound = Some(record.clone());
                found += 1;
                target += step;
            }
        }
        Some(Ok((partition, Some(Written::Sorted(record)))))
    })))
}

/// `-O`, written with `print`: the text and no newline after it.
fn spark_output(parser: &Parser, text: &str) -> Result<(), Thrown> {
    if let Some(output) = argument(parser, "output") {
        create_file(&output, text.as_bytes())?;
    }
    Ok(())
}

/// `CountReadsSpark.runTool`: `reads.count()`, PRINTED with `println` rather than returned.
///
/// `runTool` returns nothing and `doWork` returns null, so `handleResult` prints nothing: the
/// number on standard output is the tool's own line, with no `Tool returned:` above it.
pub fn count_reads_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "CountReadsSpark")?;
    let filter = read_filter(parser, &filters, &header)?;
    let count = glanced(&filters, (&source, &intervals, &filter), NO_BASES)
        .and_then(|mut reads| reads.try_fold(0, |count, read| read.map(|_| count + 1)))
        .map_err(reads_traversal_error)?;
    gatk_tools::tool_stdout::println(&count.to_string());
    spark_output(parser, &gatk_tools::count_reads::output(count))?;
    Ok(None)
}

/// `CountBasesSpark.runTool`: the read lengths folded into a sum, printed the same way.
pub fn count_bases_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "CountBasesSpark")?;
    let filter = read_filter(parser, &filters, &header)?;
    let count = glanced(&filters, (&source, &intervals, &filter), NO_BASES)
        .and_then(|mut reads| {
            reads.try_fold(0, |count, read| Ok(count + read?.read_bases.len() as i64))
        })
        .map_err(reads_traversal_error)?;
    gatk_tools::tool_stdout::println(&count.to_string());
    spark_output(parser, &gatk_tools::count_reads::output(count))?;
    Ok(None)
}

/// `FlagStatSpark.runTool`: `FlagStatus` aggregated over the reads, and its `toString` printed.
///
/// One partition merges nothing, so the aggregate is the walker's sum record by record.
pub fn flag_stat_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "FlagStatSpark")?;
    let filter = read_filter(parser, &filters, &header)?;
    // A read at a time, as `FlagStat` reads them: a refusal partway is the same refusal.
    let records = glanced(&filters, (&source, &intervals, &filter), NO_BASES)
        .map_err(reads_traversal_error)?;
    let mut status = gatk_tools::counting_walkers::FlagStatus::default();
    for record in records {
        let record = record.map_err(reads_traversal_error)?;
        status.add(
            &record,
            contig_name(&header, record.reference_index),
            contig_name(&header, record.mate_reference_index),
        );
    }
    let text = status.to_text();
    gatk_tools::tool_stdout::println(&text);
    spark_output(parser, &text)?;
    Ok(None)
}

/// `BaseRecalibratorSpark.runTool`: `BaseRecalibratorSparkFn` over the reads joined with the
/// known sites overlapping each one, written with `RecalUtils.outputRecalibrationReport`.
///
/// One partition is the walker's engine over the walker's reads, so the table is
/// `BaseRecalibrator`'s; what differs is the startup and the return. `runTool` returns nothing,
/// so there is no `Tool returned:` line where the walker prints `SUCCESS`.
pub fn base_recalibrator_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "BaseRecalibratorSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    spark_known_sites(parser)?;
    let table = super::recalibration_table(parser, &source, &header, &intervals, &filters, false)?
        .map_err(table_task_failure)?;
    tables_combine(&header)?;
    create_file(&output, table.as_bytes())?;
    Ok(None)
}

/// `ApplyBQSRSpark.runTool`: the filtered reads through one `BQSRReadTransformer`, then
/// `writeReads`, which is PrintReadsSpark's writer.
pub fn apply_bqsr_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "ApplyBQSRSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let filter = read_filter(parser, &filters, &header)?;
    let filter: &dyn Fn(&BamRecord) -> bool = &filter;
    // The report is opened in `runTool`, after the reads are defined and before any is read.
    let recal = argument(parser, "bqsr-recal-file").unwrap_or_default();
    // `BucketUtils.openFile` wraps the `FileNotFoundException`'s own message, not htsjdk's.
    let recal_text = std::fs::File::open(&recal)
        .map_err(|error| Thrown::user(format!("{recal} ({})", java_io_reason(&error))))
        .and_then(|_| read_recalibration_table(&recal));
    let recal_text = after_traversal(&source, &intervals, filter, recal_text)?;
    write_recalibrated(
        parser,
        &header,
        (&source, &intervals, filter),
        &recal_text,
        &output,
        16,
    )?;
    Ok(None)
}

/// `BQSRPipelineSpark.runTool`: both passes in one job, the table never written.
///
/// The table is built from the initial reads filtered AGAIN by the six BQSR-specific filters,
/// which do not honour the command line; the table is applied to the initial reads, which carry
/// only the wellformed filter and whatever the command line added.
pub fn bqsr_pipeline_spark(parser: &Parser) -> Outcome {
    let SparkStart {
        source,
        header,
        intervals,
        filters,
    } = spark_startup(parser, "BQSRPipelineSpark")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let mut for_table = filters.clone();
    for name in [
        "MappingQualityNotZeroReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
    ] {
        for_table.push(gatk_tools::filter_resolution::ResolvedFilter {
            name: name.to_string(),
            negated: false,
        });
    }
    spark_known_sites(parser)?;
    let table =
        super::recalibration_table(parser, &source, &header, &intervals, &for_table, false)?
            .map_err(table_task_failure)?;
    tables_combine(&header)?;
    let filter = read_filter(parser, &filters, &header)?;
    let filter: &dyn Fn(&BamRecord) -> bool = &filter;
    // `ApplyBQSRUniqueArgumentCollection.toApplyBQSRArgumentCollection(bqsrArgs)`: the
    // preserve threshold and the original-qualities switch are the table's own arguments.
    write_recalibrated(
        parser,
        &header,
        (&source, &intervals, filter),
        &table,
        &output,
        20,
    )?;
    Ok(None)
}

/// `addVCFsForSpark`: a known-sites file is shipped to the executors by its extension, so a BED,
/// which the walker reads, is refused before a read is, and so is a file that is not there.
fn spark_known_sites(parser: &Parser) -> Result<(), Thrown> {
    for path in arguments(parser, "known-sites") {
        if !(path.ends_with(".vcf") || path.ends_with(".vcf.gz")) {
            return Err(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                "Unrecognized known sites file extension. Must be .vcf or .vcf.gz",
            ));
        }
        if !std::path::Path::new(&path).exists() {
            return Err(Thrown::non_user(
                "java.io.FileNotFoundException",
                format!("File file:{} does not exist", absolute_path(&path)),
            ));
        }
    }
    Ok(())
}

/// The engine counts inside the executor, so what it throws reaches the driver as the job's failure,
/// a `UserException` as well.
fn table_task_failure(error: gatk_engine::base_recalibration_engine::EngineError) -> Thrown {
    evidence_task_failure(&format!("{}: {}", error.java_class(), error.message()))
}

/// `treeAggregate`'s first combine: the empty table is sized by the read groups' DISTINCT
/// identifiers (the PU, else the ID), while `BaseRecalibrationEngine` sizes the partition's by
/// `getReadGroups().size()`. Two read groups sharing a PU make the two disagree, and
/// `RecalUtils.combineTables` refuses inside the executor whatever the reads were.
fn tables_combine(header: &SamHeader) -> Result<(), Thrown> {
    let mut identifiers: Vec<&str> = Vec::new();
    for group in &header.read_groups {
        let identifier = group.attributes.get("PU").unwrap_or(&group.id);
        if !identifiers.contains(&identifier) {
            identifiers.push(identifier);
        }
    }
    if identifiers.len() == header.read_groups.len() {
        return Ok(());
    }
    eprintln!("ERROR Executor - Exception in task 0.0 in stage 0.0 (TID 0)");
    Err(Thrown::non_user(
        "java.lang.IllegalArgumentException",
        format!(
            "Table1 {},3 not equal to {},3",
            identifiers.len(),
            header.read_groups.len()
        ),
    ))
}

/// The traversal and its filter, which the reads are drawn from again where a refusal needs it.
type Traversal<'a> = (
    &'a ReadsDataSource,
    &'a [gatk_engine::interval::SimpleInterval],
    &'a dyn Fn(&BamRecord) -> bool,
);

/// The tool's reads, a read at a time.
fn traversed<'a>(
    (source, intervals, filter): Traversal<'a>,
) -> Result<impl Iterator<Item = Result<BamRecord, Thrown>> + 'a, Thrown> {
    Ok(
        gatk_tools::read_walker::traverse_iter(source, intervals, false, filter)
            .map_err(reads_traversal_error)?
            .map(|record| record.map_err(reads_traversal_error)),
    )
}

/// Reads each held no longer than it is looked at.
type Glances<'a, E> = Box<dyn Iterator<Item = Result<Rc<BamRecord>, E>> + 'a>;

/// What a caller asks for that looks at a read's flags, places, cigar, qualities, length and group.
const NO_BASES: Fields = Fields {
    bases: false,
    tags: &[*b"RG"],
};

/// [`NO_BASES`] and the tags `MarkDuplicatesSpark` groups reads by.
const MARKED_BY: Fields = Fields {
    bases: false,
    tags: &[*b"RG", *b"HI", *b"tm"],
};

/// The tags of [`MARKED_BY`] and those `FlowBasedRead.hasFlowTags` looks for.
const MARKED_BY_FLOW: &[[u8; 2]] = &[*b"RG", *b"HI", *b"tm", *b"tp", *b"kr", *b"ti"];

/// [`NO_BASES`] and the original qualities.
const QUALITIES: Fields = Fields {
    bases: false,
    tags: &[*b"RG", *b"OQ"],
};

/// [`NO_BASES`] and where a forward read's mate ends.
const INSERT_SIZES: Fields = Fields {
    bases: false,
    tags: &[*b"RG", *b"MC"],
};

/// [`QUALITIES`] and [`INSERT_SIZES`].
const METRICS: Fields = Fields {
    bases: false,
    tags: &[*b"RG", *b"OQ", *b"MC"],
};

/// The tool's reads for a caller that looks at `fields` of each and lets it go. The `filters`
/// behind `filter` may look at more where the command line names them: the reads are whole then.
fn glanced<'a>(
    filters: &[ResolvedFilter],
    (source, intervals, filter): Traversal<'a>,
    fields: Fields,
) -> Result<Glances<'a, ReadsError>, ReadsError> {
    use gatk_tools::read_walker::{traverse_iter, traverse_lean};
    Ok(match looks_at_no_more(filters) {
        true => Box::new(traverse_lean(source, intervals, fields, filter)?),
        false => {
            let reads = traverse_iter(source, intervals, false, filter)?;
            Box::new(reads.map(|read| read.map(Rc::new)))
        }
    })
}

/// Whether `filters` look at no more of a read than [`NO_BASES`] holds, as the tools' own do.
fn looks_at_no_more(filters: &[ResolvedFilter]) -> bool {
    const LEAN: [&str; 11] = [
        "AllowAllReadsReadFilter",
        "FirstOfPairReadFilter",
        "MappedReadFilter",
        "MappingQualityReadFilter",
        "NonZeroFragmentLengthReadFilter",
        "NotDuplicateReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotSupplementaryAlignmentReadFilter",
        "PairedReadFilter",
        "ProperlyPairedReadFilter",
        "WellformedReadFilter",
    ];
    filters
        .iter()
        .all(|filter| LEAN.contains(&filter.name.as_str()))
}

/// `result`, unless the traversal refuses a read: the port read every read before it looked at
/// anything else, so that refusal comes first.
fn after_traversal<T>(
    source: &ReadsDataSource,
    intervals: &[gatk_engine::interval::SimpleInterval],
    filter: &dyn Fn(&BamRecord) -> bool,
    result: Result<T, Thrown>,
) -> Result<T, Thrown> {
    if result.is_err() {
        for record in traversed((source, intervals, filter))? {
            record?;
        }
    }
    result
}

/// The reads through one `BQSRReadTransformer` as they are read, sorted to the header by
/// `writeReads`.
///
/// The refusals keep the order of the run that read every read first: a traversal refusal
/// anywhere, then the report's or the transformer's, then the first read the transformer refuses.
fn write_recalibrated(
    parser: &Parser,
    header: &SamHeader,
    traversal: Traversal,
    recal_text: &str,
    output: &str,
    shift: i32,
) -> Result<(), Thrown> {
    let (source, intervals, filter) = traversal;
    let written = gatk_tools::apply_bqsr::with_transformer(
        header,
        recal_text,
        &super::apply_bqsr_arguments(parser),
        |apply| {
            let (mut records, sketch) =
                sketched_reads(parser, header, traversal, shift, Records::next_alone)
                    .map_err(write_job)?;
            let recalibrated = std::iter::from_fn(|| {
                let record = match records.next()? {
                    Ok(record) => record,
                    Err(error) => return Some(Err(error)),
                };
                Some(apply(&record).map_err(|error| {
                    // A later traversal refusal is the one the whole run met first.
                    records
                        .by_ref()
                        .find_map(Result::err)
                        .unwrap_or_else(|| apply_bqsr_thrown(error))
                }))
            });
            write_spark_sorted(parser, header, recalibrated, output, Some(sketch))
        },
    );
    match written {
        Ok(written) => written,
        Err(error) => {
            let refused = write_job(apply_bqsr_thrown(error));
            after_traversal(source, intervals, filter, Err(refused))
        }
    }
}

/// The report is read on the driver. The transformer is a task's, and so is what it refuses.
fn apply_bqsr_thrown(error: gatk_tools::apply_bqsr::ApplyBqsrError) -> Thrown {
    use gatk_tools::apply_bqsr::ApplyBqsrError;
    match &error {
        ApplyBqsrError::Transform(_) => {
            task_failed(Thrown::non_user(error.java_class(), error.message()))
        }
        _ if error.is_user() => Thrown {
            failure: Failure::User,
            exception: error.java_class(),
            message: Some(error.message()),
        },
        _ => Thrown::non_user(error.java_class(), error.message()),
    }
}

#[cfg(test)]
mod cuts_tests {
    use super::{read_place, BamRecord, Cuts};

    /// A partition opens at its own first read, not at another of that name or place, and one that
    /// never comes is refused.
    #[test]
    fn a_partition_opens_at_its_first_read_alone() {
        let read = |name: &str, start| BamRecord {
            read_name: name.into(),
            alignment_start: start,
            ..BamRecord::default()
        };
        let mut cuts = Cuts {
            partitions: 2,
            firsts: vec![(1, read_place(&read("b", 20)))],
            ..Cuts::default()
        };
        assert_eq!(cuts.partition(&read("b", 10)), 0);
        assert_eq!(cuts.partition(&read("a", 20)), 0);
        assert!(cuts.missed().is_some());
        assert_eq!(cuts.partition(&read("b", 20)), 1);
        assert!(cuts.missed().is_none());
    }

    /// Reads of one name over three partitions all go to the first of them.
    #[test]
    fn a_name_over_three_partitions_stays_in_its_first() {
        let read = |name: &str, start| BamRecord {
            read_name: name.into(),
            alignment_start: start,
            ..BamRecord::default()
        };
        let mut cuts = Cuts {
            partitions: 3,
            firsts: vec![
                (1, read_place(&read("b", 20))),
                (2, read_place(&read("b", 30))),
            ],
            together: true,
            ..Cuts::default()
        };
        let reads = [("b", 10), ("b", 20), ("b", 30), ("a", 40)];
        assert_eq!(
            reads.map(|(name, start)| cuts.partition(&read(name, start))),
            [0, 0, 0, 2]
        );
    }
}
