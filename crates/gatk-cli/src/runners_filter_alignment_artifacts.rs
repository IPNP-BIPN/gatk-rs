//! `FilterAlignmentArtifacts`: each call's supporting reads piled up into unitigs, the unitigs
//! realigned with BWA-MEM, and the call filtered when they map elsewhere as well. What is done with
//! a call is [`gatk_tools::filter_alignment_artifacts`]'s; the walker around it is here.
//!
//! The order is the reference's:
//!
//! * **startup**: the reads and their dictionaries validated as a variant walker validates them,
//!   the reference required, and the BWA image required to be readable before the traversal;
//! * **the traversal**: the calls in input order, a filtered one skipped unless
//!   `--dont-skip-filtered-variants` is given, grouped by their starts, and each taken with the
//!   reads over every call of its group;
//! * **the output**: the merged header of the inputs with the tool's FILTER and three INFO lines,
//!   every call with its attributes, and the writer's standard arguments. What stops the traversal
//!   leaves the calls before it in the file, which `closeTool` closes.
use super::*;
use gatk_tools::filter_alignment_artifacts as artifacts;
use gatk_tools::multi_variant::GroupedOnStart;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::variant::VariantContext;

/// A call and the reads over it.
struct Call<'a> {
    record: &'a VariantContext,
    reads: Vec<BamRecord>,
}

impl gatk_tools::multi_variant::Located for Call<'_> {
    fn contig(&self) -> &str {
        &self.record.contig
    }
    fn start(&self) -> i64 {
        self.record.start
    }
    fn end(&self) -> i64 {
        self.record.stop
    }
}

pub fn filter_alignment_artifacts(parser: &Parser) -> Outcome {
    let resolved = resolve_read_filters(parser, "FilterAlignmentArtifacts")?;
    let inputs = multi_variant::feature_inputs(parser);
    if inputs.is_empty() {
        return Err(Thrown::command_line(
            "Argument variant was missing: Argument 'variant' is required",
        ));
    }
    if arguments(parser, "input").is_empty() {
        return Err(Thrown::command_line(
            "Argument input was missing: Argument 'input' is required",
        ));
    }
    let driving = multi_variant::open(
        inputs,
        !flag(parser, "disable-sequence-dictionary-validation"),
        intervals_specified(parser),
    )?;
    let VariantWalkerStart { intervals, .. } = driving.startup(parser)?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    if argument(parser, "reference").is_none() {
        return Err(Thrown::non_user(
            "java.lang.NullPointerException",
            "Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.toPath()\" because \
             \"referencePathSpecifier\" is null",
        ));
    }
    // `new BwaMemIndex(image)` opens the image at startup.
    let image = argument(parser, "bwa-mem-index-image").ok_or_else(|| {
        Thrown::command_line(
            "Argument bwa-mem-index-image was missing: Argument 'bwa-mem-index-image' is required",
        )
    })?;
    if std::fs::metadata(&image)
        .map(|meta| !meta.is_file())
        .unwrap_or(true)
    {
        return Err(Thrown::non_user(
            PORT_LIMITATION,
            format!(
                "--bwa-mem-index-image {image} cannot be opened, and the message GATK's native \
                 loader prints for that is not one this port reproduces. This message is the \
                 port's own and not GATK's."
            ),
        ));
    }
    // `onTraversalStart` opens a `HaplotypeBAMWriter` that nothing ever closes: its records are
    // still in the sorter, and its header in a BGZF block that is never flushed, so the BAM and the
    // `.bai` beside it are left empty.
    // shortcut: a header past 64 KiB of text would leave its full blocks in the BAM; write those if
    // a file that no reader opens is ever compared on such a header.
    if let Some(path) = argument(parser, "bam-output") {
        let index = match path.strip_suffix(".bam") {
            Some(stem) => format!("{stem}.bai"),
            None => format!("{path}.bai"),
        };
        write_file(&path, b"")?;
        write_file(&index, b"")?;
    }

    // The reads over a call, from the files' indexes; a CRAM's are held.
    let sources = indexed_reads(parser).unwrap_or_default();
    let mut windows = read_windows(parser, &resolved, &sources)?;
    // `ReadsPathDataSource.query` refuses unless every input is indexed, which SAM text never is.
    let unindexed = !reads_input::unindexed_inputs(parser).is_empty();
    let mut headers: Vec<SamHeader> = sources.iter().map(|one| one.header().clone()).collect();
    let mut held: Vec<BamRecord> = Vec::new();
    if sources.is_empty() {
        for path in arguments(parser, "input") {
            let source = open_reads(parser, std::path::Path::new(&path), None)?;
            if !unindexed {
                let filter = read_filter(parser, &resolved, source.header())?;
                held.extend(
                    gatk_tools::read_walker::traverse(&source, &[], &filter)
                        .map_err(reads_traversal_error)?,
                );
            }
            headers.push(source.header().clone());
        }
    }
    // `getHeaderForReads()`.
    let reads_header = if headers.len() == 1 {
        headers.remove(0)
    } else {
        let merged = gatk_tools::sam_file_header_merger::merge_for_walker(&headers)
            .map_err(|message| Thrown::non_user("htsjdk.samtools.SAMException", message))?;
        merged.merged.header
    };
    let contigs: Vec<String> = (reads_header.sequences.iter())
        .map(|sequence| sequence.name.clone())
        .collect();

    let mut header = driving.header();
    let (traversed, failure) = driving.merged(intervals.as_deref())?;
    let reference = reference_dictionary(parser)?.unwrap_or_default();
    let skip_filtered = !flag(parser, "dont-skip-filtered-variants");
    let ignore_outside = flag(parser, "ignore-variants-starting-outside-interval");
    let mut realigner = artifacts::Realigner::new(
        artifacts::Arguments {
            indel_start_tolerance: number_or(parser, "indel-start-tolerance", 5),
            image,
            max_reasonable_fragment_length: number_or(
                parser,
                "max-reasonable-fragment-length",
                100_000,
            ),
            min_aligner_score_difference_per_base: double_or(
                parser,
                "min-aligner-score-difference-per-base",
                0.2,
            ),
            min_mismatch_difference_per_base: double_or(
                parser,
                "min-mismatch-difference-per-base",
                0.02,
            ),
            num_regular_contigs: number_or(parser, "num-regular-contigs", 250_000),
            min_seed_length: number_or(parser, "minimum-seed-length", 14),
            drop_ratio: double_or(parser, "drop-ratio", 0.2),
            split_factor: double_or(parser, "seed-split-factor", 0.5),
        },
        reads_header,
    );
    let mut written: Vec<VariantContext> = Vec::new();
    let mut apply = |group: Vec<Call<'_>>| -> Result<(), Thrown> {
        if unindexed {
            let reason = "Cannot query reads data source by interval unless all files are indexed";
            return Err(reads_input::missing_index(parser, reason));
        }
        let (records, reads): (Vec<_>, Vec<_>) =
            (group.into_iter().map(|call| (call.record, call.reads))).unzip();
        let reads = reads.concat();
        for record in records {
            let contig = (reference.sequences.iter())
                .position(|sequence| sequence.name == record.contig)
                .map_or(-1, |index| index as i32);
            written.push(realigner.apply(record, &reads, contig)?);
        }
        Ok(())
    };
    let mut grouping = GroupedOnStart::new(
        i64::from(number_or(parser, "combine-variants-distance", 1000)),
        i64::from(number_or(parser, "max-distance", 10_000)),
    );
    let traverse = || -> Result<(), Thrown> {
        for (source, record) in traversed {
            if skip_filtered && record.filters.as_ref().is_some_and(|f| !f.is_empty()) {
                continue;
            }
            let start = record.start as i32;
            let within = |one: &gatk_engine::interval::SimpleInterval| {
                one.contig == record.contig && one.start <= start && start <= one.end
            };
            if ignore_outside && !(intervals.as_ref()).is_none_or(|list| list.iter().any(within)) {
                continue;
            }
            let locus = gatk_engine::interval::SimpleInterval {
                contig: record.contig.clone(),
                start,
                end: record.stop as i32,
            };
            let mut reads = Vec::new();
            for window in &mut windows {
                reads.extend_from_slice(window.query(&locus).map_err(reads_traversal_error)?);
            }
            reads.extend(
                (held.iter())
                    .filter(|read| {
                        (contigs.get(read.reference_index as usize)) == Some(&locus.contig)
                            && gatk_engine::read_utils::start(read) <= locus.end
                            && gatk_engine::read_utils::end(read) >= locus.start
                    })
                    .cloned(),
            );
            // The group is applied on the call that opens the next one, which is the one
            // `MultiVariantWalker.traverse` names when it wraps what stops it.
            if let Some(group) = grouping.accept(Call { record, reads }) {
                apply(group).map_err(|error| match error.exception {
                    PORT_LIMITATION => error,
                    _ => driving.apply_failure(source, record),
                })?;
            }
        }
        if let Some(failure) = failure {
            return Err(failure);
        }
        grouping.finish().map_or(Ok(()), &mut apply)
    };
    let traversal = traverse();

    // The header: the input's lines, the tool's own, and the defaults.
    use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType};
    let compound = |id: &str, number: Cardinality, description: &str| HeaderLine::Compound {
        key: "INFO".to_string(),
        id: id.to_string(),
        number,
        line_type: LineType::Integer,
        description: description.to_string(),
        extra: Vec::new(),
    };
    let added = [
        HeaderLine::Filter {
            id: artifacts::ALIGNMENT_ARTIFACT_FILTER_NAME.to_string(),
            description: "Alignment artifact".to_string(),
        },
        compound(
            "UNITIGS",
            Cardinality::Unbounded,
            "Sizes of reassembled unitigs",
        ),
        compound(
            "ALIGN_DIFF",
            Cardinality::Fixed(1),
            "Difference in alignment score between best and next-best alignment",
        ),
        compound(
            "NALIGNS",
            Cardinality::Fixed(1),
            "Number of joint alignments",
        ),
    ];
    let same = |a: &HeaderLine, b: &HeaderLine| a.render() == b.render();
    for line in added {
        if !header.lines.iter().any(|existing| same(existing, &line)) {
            header.lines.push(line);
        }
    }
    header.lines.extend(default_tool_vcf_header_lines(
        parser,
        "FilterAlignmentArtifacts",
    ));

    let keep = variant_output_filter(parser, intervals.as_deref())?;
    written.retain(|record| keep(record));
    apply_sites_only(parser, &mut header, &mut written);
    let rendered = htsjdk_vcf::vcf_file::write_vcf(&header, &written).map_err(|error| Thrown {
        failure: Failure::User,
        exception: "org.broadinstitute.hellbender.exceptions.UserException",
        message: Some(format!("{error:?}")),
    })?;
    write_variant_output_indexed_by(parser, &output, &rendered, driving.index_contigs())?;
    traversal?;
    // `onTraversalSuccess` returns "SUCCESS", which `Main` prints.
    Ok(Some("SUCCESS".to_string()))
}
