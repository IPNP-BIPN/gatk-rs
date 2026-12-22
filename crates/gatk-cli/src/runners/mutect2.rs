//! `Mutect2`: the `AssemblyRegionWalker` startup around [`gatk_tools::mutect2::call_variants`],
//! the VCF it writes and the `.stats` file beside it.
//!
//! The reads are the input's through `makeStandardMutect2ReadFilters` and then the palindrome
//! artifact clipper; the samples named by `--normal-sample` are the normals and every other one a
//! tumor. Every argument the port does not honour is refused when it is set.

use super::*;
use gatk_annotation::catalogue;
use gatk_engine::assembly_region_iterator::AssemblyRegionArgs;
use gatk_engine::assembly_region_trimmer::TrimmerArguments;
use gatk_engine::pair_hmm_likelihood_engine::{LikelihoodEngineArguments, PcrErrorModel};
use gatk_tools::hc_region::RegionAssemblyArguments;
use gatk_tools::mutect2::{self as m2, Mutect2Arguments};
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};

/// `M2ArgumentCollection.DEFAULT_AF_FOR_TUMOR_ONLY_CALLING` and the tumor-normal one.
const DEFAULT_AF_FOR_TUMOR_ONLY_CALLING: f64 = 5e-8;
const DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING: f64 = 1e-6;

/// The tool's arguments this port reads, beside the engine's and the read filters'.
const HONOURED: &[&str] = &[
    // Allele filtering's interaction graphs, written to the working directory.
    "flow-filter-alleles-debug-graphs",
    // Read by nothing that changes the output: --native-pair-hmm-threads sizes the native
    // PairHMM's thread pool, and the somatic reference-confidence model overrides the only method
    // that reads --reference-model-deletion-quality.
    "native-pair-hmm-threads",
    "reference-model-deletion-quality",
    // The native PDHMM's own settings (4.7.0.0), read by no Java kernel.
    "native-dragen-pd-pair-hmm-threads",
    "native-dragen-pd-pair-avx-level",
    "native-dragen-pd-pair-memory-limit",
    "native-dragen-pd-pair-open-mp-settings",
    // DRAGstr's PairHMM gap penalties; the het-hom ratio is read by HaplotypeCaller's genotyping
    // priors alone.
    "dragstr-params-path",
    "dragstr-het-hom-ratio",
    // The annotation plugin's own arguments, handed to the annotations' instances;
    // --allow-old-rms-mapping-quality-annotation-data only reaches raw MQ read from a VCF, which
    // a caller never reads.
    "dirichlet-prior-pseudo-count",
    "dirichlet-keep-prior-in-count",
    "pseudo-count-weight-decay-rate",
    "assembly-complexity-reference-mode",
    "allow-old-rms-mapping-quality-annotation-data",
    // The flow annotations' flow order.
    "flow-order-for-annotations",
    // The flow-based presets.
    "flow-mode",
    // Long hmer collapsing and allele filtering before genotyping.
    "flow-assembly-collapse-hmer-size",
    "flow-assembly-collapse-partial-mode",
    "flow-filter-alleles",
    "flow-filter-alleles-qual-threshold",
    "flow-filter-alleles-sor-threshold",
    "flow-filter-lone-alleles",
    // The linked de Bruijn graph and its artificial haplotype recovery.
    "linked-de-bruijn-graph",
    "disable-artificial-haplotype-recovery",
    // The annotation plugin's pedigree arguments.
    "pedigree",
    "founder-id",
    "denovo-parent-gq-threshold",
    "denovo-depth-threshold",
    "input",
    "output",
    "reference",
    "intervals",
    "exclude-intervals",
    "interval-set-rule",
    "interval-padding",
    "interval-exclusion-padding",
    "interval-merging-rule",
    "read-validation-stringency",
    "read-index",
    "sequence-dictionary",
    "seconds-between-progress-updates",
    "disable-sequence-dictionary-validation",
    "create-output-bam-index",
    "create-output-bam-md5",
    "create-output-variant-index",
    "create-output-variant-md5",
    "max-variants-per-shard",
    "lenient",
    "add-output-sam-program-record",
    "add-output-vcf-command-line",
    "cloud-prefetch-buffer",
    "cloud-index-prefetch-buffer",
    "disable-bam-index-caching",
    "sites-only-vcf-output",
    "tmp-dir",
    "help",
    "version",
    "arguments_file",
    "showHidden",
    "verbosity",
    "QUIET",
    "use-jdk-deflater",
    "use-jdk-inflater",
    "gcs-max-retries",
    "gcs-project-for-requester-pays",
    "gatk-config-file",
    "read-filter",
    "inverted-read-filter",
    "disable-read-filter",
    "disable-tool-default-read-filters",
    "annotation",
    "annotations-to-exclude",
    "annotation-group",
    "disable-tool-default-annotations",
    "enable-all-annotations",
    "min-assembly-region-size",
    "max-assembly-region-size",
    "active-probability-threshold",
    "max-prob-propagation-distance",
    "force-active",
    "assembly-region-padding",
    "padding-around-indels",
    "padding-around-snps",
    "padding-around-strs",
    "max-extension-into-assembly-region-padding-legacy",
    "max-reads-per-alignment-start",
    "enable-legacy-assembly-region-trimming",
    "min-base-quality-score",
    "dont-use-soft-clipped-bases",
    "override-fragment-softclip-check",
    "soft-clip-low-quality-ends",
    "pcr-indel-model",
    "phred-scaled-global-read-mismapping-rate",
    "base-quality-score-threshold",
    "pair-hmm-gap-continuation-penalty",
    "expected-mismatch-rate-for-read-disqualification",
    "enable-dynamic-read-disqualification-for-genotyping",
    "dynamic-read-disqualification-threshold",
    "disable-symmetric-hmm-normalizing",
    "disable-cap-base-qualities-to-map-quality",
    "allele-informative-reads-overlap-margin",
    "max-mnp-distance",
    "recover-all-dangling-branches",
    "min-dangling-branch-length",
    "smith-waterman-dangling-end-match-value",
    "smith-waterman-dangling-end-mismatch-penalty",
    "smith-waterman-dangling-end-gap-open-penalty",
    "smith-waterman-dangling-end-gap-extend-penalty",
    "smith-waterman-haplotype-to-reference-match-value",
    "smith-waterman-haplotype-to-reference-mismatch-penalty",
    "smith-waterman-haplotype-to-reference-gap-open-penalty",
    "smith-waterman-haplotype-to-reference-gap-extend-penalty",
    "smith-waterman-read-to-haplotype-match-value",
    "smith-waterman-read-to-haplotype-mismatch-penalty",
    "smith-waterman-read-to-haplotype-gap-open-penalty",
    "smith-waterman-read-to-haplotype-gap-extend-penalty",
    // Mutect2's own.
    "normal-sample",
    "tumor-sample",
    "genotype-germline-sites",
    "genotype-germline-sites-fraction",
    "af-of-alleles-not-in-resource",
    "tumor-lod-to-emit",
    "initial-tumor-lod",
    "pcr-snv-qual",
    "pcr-indel-qual",
    "base-qual-correction-factor",
    "max-population-af",
    "downsampling-stride",
    "callable-depth",
    "max-suspicious-reads-per-alignment-start",
    "normal-lod",
    "ignore-itr-artifacts",
    "minimum-allele-fraction",
    "mitochondria-mode",
    // Somatic reference-confidence mode.
    "emit-ref-confidence",
    "gvcf-lod-band",
    // The read-threading assembler, shared with HaplotypeCaller.
    "allow-non-unique-kmers-in-ref",
    "dont-increase-kmer-sizes-for-cycles",
    "disable-adaptive-pruning",
    "kmer-size",
    "num-pruning-samples",
    "min-pruning",
    "adaptive-pruning-initial-error-rate",
    "pruning-lod-threshold",
    "pruning-seeding-lod-threshold",
    "max-unpruned-variants",
    "enable-legacy-graph-cycle-detection",
    "num-matching-bases-in-dangling-end-to-recover",
    "max-num-haplotypes-in-population",
    "disable-artificial-haplotype-recovery",
    "independent-mates",
    // The F1R2 counts, archived beside the stats.
    "f1r2-tar-gz",
    "f1r2-median-mq",
    "f1r2-min-bq",
    "f1r2-max-depth",
    // The germline resource and the panel of normals, read whole.
    "germline-resource",
    "panel-of-normals",
    // The panel's loci genotyped.
    "genotype-pon-sites",
    // The Permutect datasets, their mode, their truths and their downsampling.
    "permutect-dataset-mode",
    "permutect-training-dataset",
    "permutect-test-dataset",
    "permutect-training-truth",
    "permutect-test-truth",
    "permutect-ref-downsample",
    "permutect-alt-downsample",
    "permutect-non-artifact-ratio",
    // The bamout is written; --debug-assembly is logged only.
    "bam-output",
    "bam-writer-type",
    "assembly-region-out",
    "capture-assembly-failure-bam",
    // Kept by the assembler and never printed: only HaplotypeCaller's engine prints it.
    "haplotype-debug-histogram-output",
    "debug-assembly-variants-out",
    // Declared for Mutect2 and read only by HaplotypeCaller's engine.
    "alm-path",
    "alm-interval",
    "pair-hmm-results-file",
    "debug-assembly",
    "graph-output",
    "debug-graph-transformations",
    "error-correct-reads",
    "kmer-length-for-read-error-correction",
    // Read only by the k-mer corrector, which is never given any k-mers.
    "min-observations-for-kmer-to-be-solid",
    "error-correction-log-odds",
    // Force-calling.
    "alleles",
    "force-call-filtered-alleles",
    // Read by the native PairHMM; without a DRAGstr model the other changes nothing.
    "native-pair-hmm-use-double-precision",
    "dont-use-dragstr-pair-hmm-scores",
    // The implementations, refused below when they name a kernel this port does not carry.
    "pair-hmm-implementation",
    "dragen-pd-pair-hmm-implementation",
    "smith-waterman",
    "likelihood-calculation-engine",
];

fn limitation(what: &str) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!("{what} This message is the port's own and not GATK's."),
    )
}

fn refuse_unported(parser: &Parser) -> Result<(), Thrown> {
    let declarations = gatk_tools::tool_declarations::declarations("Mutect2").unwrap_or(&[]);
    for definition in parser.definitions() {
        let name = definition.long_name();
        if !definition.has_been_set()
            || HONOURED.contains(&name)
            || super::FLOW_MATRIX_ARGUMENTS.contains(&name)
            || super::PILEUP_DETECTION_ARGUMENTS.contains(&name)
        {
            continue;
        }
        let read_filter_argument = declarations.iter().any(|declaration| {
            declaration.long_name == name
                && declaration.controlled_by == Some("GATKReadFilterPluginDescriptor")
        });
        if !read_filter_argument {
            return Err(limitation(&format!(
                "--{name} is a Mutect2 argument this port does not carry yet."
            )));
        }
    }
    let fraction = double_or(parser, "genotype-germline-sites-fraction", 1.0);
    if flag(parser, "genotype-germline-sites") && fraction > 0.0 && fraction < 1.0 {
        return Err(limitation(
            "--genotype-germline-sites-fraction below one draws from an unseeded generator.",
        ));
    }
    Ok(())
}

fn pcr_model(parser: &Parser) -> PcrErrorModel {
    match scalar(parser, "pcr-indel-model").as_deref() {
        Some("NONE") => PcrErrorModel::None,
        Some("HOSTILE") => PcrErrorModel::Hostile,
        Some("AGGRESSIVE") => PcrErrorModel::Aggressive,
        _ => PcrErrorModel::Conservative,
    }
}

/// `Mutect2.doWork`.
/// `M2ArgumentCollection.getMitochondriaModeNameValuePairs`, each value as `String.valueOf` writes
/// it: the default allele frequency 4e-3, the emission and initial LODs 0, all dangling branches
/// recovered, a pruning threshold of `log10ToLog(-4)`, and `OriginalAlignment`.
fn mitochondria_mode() -> Vec<(&'static str, String)> {
    vec![
        ("af-of-alleles-not-in-resource", "0.004".to_string()),
        ("tumor-lod-to-emit", "0.0".to_string()),
        ("initial-tumor-lod", "0.0".to_string()),
        ("recover-all-dangling-branches", "true".to_string()),
        // `MathUtils.log10ToLog(-4)`, minus four times the natural logarithm of ten, as
        // `Double.toString` writes it.
        ("pruning-lod-threshold", "-9.210340371976184".to_string()),
        ("annotation", "OriginalAlignment".to_string()),
    ]
}

/// `Mutect2.customCommandLineValidation`: `--mitochondria-mode` sets its arguments where the
/// command line did not.
pub fn mutect2_modes(parser: &mut Parser) -> Result<(), Thrown> {
    if flag(parser, "mitochondria-mode") {
        let pairs = mitochondria_mode();
        let borrowed: Vec<(&str, &str)> = pairs.iter().map(|(k, v)| (*k, v.as_str())).collect();
        parser
            .set_mode_values(&borrowed)
            .map_err(|error| Thrown::non_user(error.class, error.message))?;
    }
    // `FlowMode`: STANDARD, or ADVANCED's pairs before STANDARD's.
    if let Some(mode) = scalar(parser, "flow-mode").filter(|mode| mode != "NONE") {
        let pairs = flow_mode_pairs(
            &mode,
            &[
                ("pruning-lod-threshold", "3.0"),
                (
                    "enable-dynamic-read-disqualification-for-genotyping",
                    "true",
                ),
                ("dynamic-read-disqualification-threshold", "10"),
                ("minimum-mapping-quality", "1"),
            ],
        );
        parser
            .set_mode_values(&pairs)
            .map_err(|error| Thrown::non_user(error.class, error.message))?;
    }
    Ok(())
}

pub fn mutect2(parser: &Parser) -> Outcome {
    // The run that starts again draws the numbers the first drew.
    let random = gatk_random().clone();
    match mutect2_run(parser, true) {
        Err(thrown) if thrown.exception == STREAMED_RUN_RESTART => {
            *gatk_random() = random;
            mutect2_run(parser, false)
        }
        outcome => outcome,
    }
}

/// The tool. When `stream` says so its calls are written as they are made and its resources, where
/// an index allows it, read near the loci asked about; else both are held.
fn mutect2_run(parser: &Parser, stream: bool) -> Outcome {
    refuse_unported(parser)?;
    match scalar(parser, "likelihood-calculation-engine").as_deref() {
        None | Some("PairHMM") | Some("FlowBased") | Some("FlowBasedHMM") => {}
        Some(other) => {
            return Err(limitation(&format!(
                "the {other} likelihood engine is not ported for Mutect2."
            )))
        }
    }
    // AVX_LOGLESS_CACHING(_OMP) is GKL's native kernel, which `native_pair_hmm` hands the engine;
    // LOGLESS_CACHING is the Java-order kernel; FASTEST_AVAILABLE (the default) puts fgkl's ahead of
    // it, for the same calls (`pairhmm_fgkl`).
    match scalar(parser, "pair-hmm-implementation").as_deref() {
        None
        | Some("LOGLESS_CACHING")
        | Some("FASTEST_AVAILABLE")
        | Some("AVX_LOGLESS_CACHING")
        | Some("AVX_LOGLESS_CACHING_OMP") => {}
        Some(other) => {
            return Err(limitation(&format!(
                "the {other} PairHMM is not ported; only LOGLESS_CACHING and AVX_LOGLESS_CACHING(_OMP) are."
            )))
        }
    }
    // FASTEST_AVAILABLE falls back to the Java kernel where GKL's native PDHMM does not load.
    match scalar(parser, "dragen-pd-pair-hmm-implementation").as_deref() {
        None | Some("LOGLESS_CACHING") | Some("FASTEST_AVAILABLE") => {}
        Some(other) => {
            return Err(limitation(&format!(
                "the {other} PDPairHMM is not ported; only LOGLESS_CACHING is."
            )))
        }
    }
    let resolved = catalogue::resolve(
        &catalogue::AnnotationArguments {
            annotations: arguments(parser, "annotation"),
            groups: arguments(parser, "annotation-group"),
            excluded: arguments(parser, "annotations-to-exclude"),
            disable_tool_defaults: flag(parser, "disable-tool-default-annotations"),
            enable_all: flag(parser, "enable-all-annotations"),
        },
        &["StandardMutectAnnotation"],
        &[],
    )
    .map_err(|error| Thrown::command_line(error.message()))?;
    pedigree_refusal(parser, &resolved)?;
    let annotation_flow_order = flow_order_for_annotations(parser, &resolved)?;
    let ReadWalkerStart {
        source,
        header,
        intervals,
        filters,
    } = read_walker_startup(parser, "Mutect2")?;
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let reference =
        gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(&reference_path))
            .map_err(|error| Thrown::user(format!("{error:?}")))?;
    let samples = gatk_tools::haplotype_caller::samples_from_header(&header);
    let normal_samples = arguments(parser, "normal-sample");
    for normal in &normal_samples {
        if !samples.contains(normal) {
            return Err(Thrown::user(format!(
                "Bad input: Sample {normal} is not in BAM header: [{}]",
                samples.join(", ")
            )));
        }
    }

    // `-L unmapped` alone leaves an EMPTY list of user intervals, not none.
    let traversal: Vec<gatk_engine::interval::SimpleInterval> =
        if intervals.is_empty() && !source.traverses_unmapped() {
            header
                .sequences
                .iter()
                .filter_map(|sequence| {
                    gatk_engine::interval::SimpleInterval::new(&sequence.name, 1, sequence.length)
                })
                .collect()
        } else {
            intervals
        };

    // A contig read once and shared: the clipper asks for one per read. Only the two contigs
    // used last are kept, most recent first. A map of every contig visited grew to the whole
    // reference over a genome (3 GB), and two, not one, because the clipper runs on the reads a
    // window ahead of the regions, so at a contig boundary the two ask for adjacent contigs.
    // A contig asked for again after eviction is read again: the same bases, so the same bytes.
    let kept_bases: Vec<(String, std::sync::Arc<Vec<u8>>)> = Vec::new();
    let reference = std::sync::Mutex::new((reference, kept_bases));
    let shared_bases = |contig: &str| -> Result<std::sync::Arc<Vec<u8>>, String> {
        let (reference, kept) = &mut *reference.lock().expect("no reader panics");
        if let Some(at) = kept.iter().position(|(name, _)| name == contig) {
            kept[..=at].rotate_right(1);
            return Ok(kept[0].1.clone());
        }
        let length = reference
            .sequences()
            .iter()
            .find(|(name, _)| name == contig)
            .map(|(_, length)| *length as i32)
            .ok_or_else(|| format!("contig {contig} is not in the reference"))?;
        let bases = std::sync::Arc::new(
            reference
                .query(contig, 1, length)
                .map_err(|error| format!("{error:?}"))?,
        );
        kept.insert(0, (contig.to_string(), bases.clone()));
        kept.truncate(2);
        Ok(bases)
    };
    let mut contig_bases = |contig: &str| shared_bases(contig);

    // The filters, then `makePostReadFilterTransformer`'s palindrome clipper.
    let filter = read_filter(parser, &filters, &header)?;
    let clip_itr = !flag(parser, "ignore-itr-artifacts");
    let in_a_shard = shard_reach(
        &traversal,
        number_or(parser, "assembly-region-padding", 100),
        &header,
    );
    let prepare = |read: BamRecord| -> Result<Option<BamRecord>, Thrown> {
        // A read no shard reaches is never filtered or clipped, nor held without an index.
        if !in_a_shard(&read) || !filter(&read) {
            return Ok(None);
        }
        if !clip_itr {
            return Ok(Some(read));
        }
        let bases = usize::try_from(read.reference_index)
            .ok()
            .and_then(|i| header.sequences.get(i))
            .and_then(|sequence| shared_bases(&sequence.name).ok());
        m2::palindrome_artifact_clip(read, &header, bases.as_ref().map(|bases| bases.as_slice()))
            .map(Some)
            .map_err(|e| Thrown::non_user(PORT_FAILURE, e))
    };
    // Each shard is queried, and a read the filters or the clipper refuse refuses when the
    // traversal reaches it. The clipper can move a read's start past the next one's, and
    // a window needs the reads in order: with it the order is checked, and a shard it breaks is
    // walked again whole (`mutect2::call_variants`).
    let refused = std::cell::RefCell::new(None);

    let region = AssemblyRegionArgs {
        min_assembly_region_size: number_or(parser, "min-assembly-region-size", 50),
        max_assembly_region_size: number_or(parser, "max-assembly-region-size", 300),
        active_prob_threshold: double_or(parser, "active-probability-threshold", 0.002),
        max_prob_propagation_distance: number_or(parser, "max-prob-propagation-distance", 50),
        force_active: flag(parser, "force-active"),
        assembly_region_padding: number_or(parser, "assembly-region-padding", 100),
        max_reads_per_alignment_start: number_or(parser, "max-reads-per-alignment-start", 50),
        indel_padding_for_genotyping: number_or(parser, "padding-around-indels", 75),
        snp_padding_for_genotyping: number_or(parser, "padding-around-snps", 20),
        str_padding_for_genotyping: number_or(parser, "padding-around-strs", 75),
        max_extension_into_region_padding: number_or(
            parser,
            "max-extension-into-assembly-region-padding-legacy",
            25,
        ),
    };
    region
        .validate()
        .map_err(|error| Thrown::command_line(error.message()))?;
    let mismapping = double_or(parser, "phred-scaled-global-read-mismapping-rate", 45.0);
    let sw = super::haplotype_caller::smith_waterman_arguments(parser);
    let log10_to_log = gatk_engine::allele_likelihoods::log10_to_log;
    let default_af = {
        let given = double_or(parser, "af-of-alleles-not-in-resource", -1.0);
        if given >= 0.0 {
            given
        } else if normal_samples.is_empty() {
            DEFAULT_AF_FOR_TUMOR_ONLY_CALLING
        } else {
            DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING
        }
    };
    let genotype_germline_sites = flag(parser, "genotype-germline-sites");
    // `getInitialLogOdds()` and `getEmissionLogOdds()`: minus infinity in reference-confidence mode.
    let emit_mode = scalar(parser, "emit-ref-confidence").unwrap_or_else(|| "NONE".to_string());
    let emit_reference_confidence = emit_mode != "NONE";
    let min_af = double_or(parser, "minimum-allele-fraction", 0.0);
    super::haplotype_caller::artificial_haplotype_recovery_refusal(parser)?;
    // `createLikelihoodCalculationEngine`: DRAGstr's gap penalties in the PairHMM and the flow
    // HMM unless `--dont-use-dragstr-pair-hmm-scores`; Mutect2 reads DRAGstr nowhere else, so
    // `--dragstr-het-hom-ratio` changes nothing.
    let pair_hmm_dragstr = if flag(parser, "dont-use-dragstr-pair-hmm-scores") {
        None
    } else {
        super::haplotype_caller::dragstr_params(parser)?
    };
    let arguments = Mutect2Arguments {
        given_alleles: super::given_alleles(parser)?,
        assembly_region_out: argument(parser, "assembly-region-out").map(std::path::PathBuf::from),
        bamout: argument(parser, "bam-output").map(|path| {
            let (level, deflater) = super::output_compression(parser);
            gatk_tools::haplotype_caller::BamoutArguments {
                kind: scalar(parser, "bam-writer-type")
                    .and_then(|name| gatk_tools::haplotype_bam_writer::WriterType::parse(&name))
                    .unwrap_or(gatk_tools::haplotype_bam_writer::WriterType::CalledHaplotypes),
                path: std::path::PathBuf::from(path),
                create_index: flag(parser, "create-output-bam-index"),
                create_md5: flag(parser, "create-output-bam-md5"),
                level,
                deflater,
                tmp_dir: super::tmp_dir(parser),
            }
        }),
        pileup_detection: super::pileup_detection_arguments(parser),
        trimmer: TrimmerArguments {
            assembly_region_padding: region.assembly_region_padding,
            indel_padding_for_genotyping: region.indel_padding_for_genotyping,
            snp_padding_for_genotyping: region.snp_padding_for_genotyping,
            str_padding_for_genotyping: region.str_padding_for_genotyping,
            max_extension_into_region_padding: region.max_extension_into_region_padding,
            enable_legacy_assembly_region_trimming: flag(
                parser,
                "enable-legacy-assembly-region-trimming",
            ),
        },
        region,
        // `assembleReads(..., correctOverlappingBaseQualities = false)`.
        assembly: RegionAssemblyArguments {
            min_base_quality_score: number_or(parser, "min-base-quality-score", 10) as u8,
            dont_use_soft_clipped_bases: flag(parser, "dont-use-soft-clipped-bases"),
            soft_clip_low_quality_ends: flag(parser, "soft-clip-low-quality-ends"),
            override_softclip_fragment_check: flag(parser, "override-fragment-softclip-check"),
            do_not_correct_overlapping_base_qualities: true,
            dangling_end_sw: sw.0,
            haplotype_to_reference_sw: sw.1,
            read_to_haplotype_sw: sw.2,
            capture_assembly_failure_bam: flag(parser, "capture-assembly-failure-bam")
                .then(|| super::output_compression(parser)),
            error_correct_reads: flag(parser, "error-correct-reads"),
            kmer_length_for_read_error_correction: number_or(
                parser,
                "kmer-length-for-read-error-correction",
                25,
            ),
            headerless_reads: false,
        },
        flow_engine: flow_engine_arguments(parser),
        flow_hmm: flow_hmm_arguments(parser, pcr_model(parser), pair_hmm_dragstr.clone()),
        likelihoods: LikelihoodEngineArguments {
            gap_continuation_penalty: number_or(parser, "pair-hmm-gap-continuation-penalty", 10)
                as i8,
            log10_global_read_mismapping_rate: if mismapping < 0.0 {
                f64::NEG_INFINITY
            } else {
                mismapping / -10.0
            },
            pcr_error_model: pcr_model(parser),
            base_quality_score_threshold: number_or(parser, "base-quality-score-threshold", 18)
                as i8,
            dynamic_disqualification: flag(
                parser,
                "enable-dynamic-read-disqualification-for-genotyping",
            ),
            read_disqualification_scale: double_or(
                parser,
                "dynamic-read-disqualification-threshold",
                1.0,
            ),
            expected_error_rate_per_base: double_or(
                parser,
                "expected-mismatch-rate-for-read-disqualification",
                0.02,
            ),
            symmetrically_normalize_alleles_to_reference: !flag(
                parser,
                "disable-symmetric-hmm-normalizing",
            ),
            disable_cap_read_qualities_to_map_q: flag(
                parser,
                "disable-cap-base-qualities-to-map-quality",
            ),
            modify_soft_clipped_bases: true,
            dragstr_params: pair_hmm_dragstr.clone(),
            results_file: argument(parser, "pair-hmm-results-file").map(std::path::PathBuf::from),
            native_pair_hmm: native_pair_hmm(parser),
            fgkl_pair_hmm: fgkl_pair_hmm(parser),
        },
        normal_samples: normal_samples.clone(),
        initial_log_odds: if emit_reference_confidence {
            f64::NEG_INFINITY
        } else {
            log10_to_log(double_or(parser, "initial-tumor-lod", 2.0))
        },
        emission_log_odds: if emit_reference_confidence {
            f64::NEG_INFINITY
        } else {
            log10_to_log(double_or(parser, "tumor-lod-to-emit", 3.0))
        },
        normal_log_odds: log10_to_log(double_or(parser, "normal-lod", 2.2)),
        pcr_snv_qual: number_or(parser, "pcr-snv-qual", 40),
        pcr_indel_qual: number_or(parser, "pcr-indel-qual", 40),
        multiple_substitution_base_qual_correction: double_or(
            parser,
            "base-qual-correction-factor",
            5.0,
        ),
        callable_depth: number_or(parser, "callable-depth", 10).max(0) as usize,
        genotype_germline_sites,
        consider_germline_active: genotype_germline_sites
            && double_or(parser, "genotype-germline-sites-fraction", 1.0) >= 1.0,
        min_af,
        flow_collapse_hmer_size: match number_or(parser, "flow-assembly-collapse-hmer-size", 0) {
            -1 => gatk_tools::haplotype_collapsing::determine_collapse_threshold(&header)
                .map_err(|(class, message)| Thrown::non_user(class, message))?,
            size => size,
        },
        flow_collapse_partial_mode: flag(parser, "flow-assembly-collapse-partial-mode"),
        filter_alleles: super::haplotype_caller::allele_filter_arguments(parser),
        default_af,
        max_population_af: double_or(parser, "max-population-af", 0.01),
        genotype_pon_sites: flag(parser, "genotype-pon-sites"),
        permutect: permutect_datasets(parser, &header, &normal_samples)?.map(std::sync::Mutex::new),
        f1r2: argument(parser, "f1r2-tar-gz").map(|_| gatk_tools::collect_f1r2_counts::Args {
            min_median_map_qual: number_or(parser, "f1r2-median-mq", 50),
            min_base_quality: number_or(parser, "f1r2-min-bq", 20),
            max_depth: number_or(
                parser,
                "f1r2-max-depth",
                gatk_tools::collect_f1r2_counts::DEFAULT_MAX_DEPTH,
            ),
        }),
        informative_read_overlap_margin: number_or(
            parser,
            "allele-informative-reads-overlap-margin",
            2,
        ),
        max_mnp_distance: number_or(parser, "max-mnp-distance", 1),
        phred_scaled_global_read_mismapping_rate: mismapping,
        max_suspicious_reads_per_alignment_start: number_or(
            parser,
            "max-suspicious-reads-per-alignment-start",
            0,
        ),
        downsampling_stride: number_or(parser, "downsampling-stride", 1),
        assembler: {
            let mut assembler = super::haplotype_caller::assembler_arguments(
                parser,
                !flag(parser, "disable-adaptive-pruning"),
            );
            assembler.recover_dangling_branches = true;
            assembler
        },
        independent_mates: flag(parser, "independent-mates"),
        emit_reference_confidence,
        somatic_ref_confidence:
            gatk_tools::reference_confidence_model::SomaticRefConfidence::from_min_af(min_af),
    };
    let feature_input = |name: &str| match argument(parser, name) {
        Some(path) => resource(&path, &traversal, stream),
        None => Ok(Default::default()),
    };
    let resources = m2::Resources {
        germline: feature_input("germline-resource")?,
        panel_of_normals: feature_input("panel-of-normals")?,
    };
    let annotator = gatk_tools::variant_annotator_engine::Engine {
        resolved: resolved.clone(),
        overlap_names: Vec::new(),
        expressions: Vec::new(),
        allele_concordance: false,
        // The annotations' own arguments, which the plugin descriptor hands to their instances.
        pseudo_depth: std::sync::Mutex::new(
            gatk_annotation::allele_pseudo_depth::AllelePseudoDepth::new(
                double_or(parser, "dirichlet-prior-pseudo-count", 1.0),
                flag(parser, "dirichlet-keep-prior-in-count"),
                double_or(parser, "pseudo-count-weight-decay-rate", 1.0),
            ),
        ),
        assembly_complexity_reference_mode: flag(parser, "assembly-complexity-reference-mode"),
        pedigree: pedigree_arguments(parser)?,
        flow_order_for_annotations: annotation_flow_order.clone(),
    };
    // `onTraversalStart`, once the VCF writer exists.
    let f1r2_tar_gz = argument(parser, "f1r2-tar-gz");
    if let Some(path) = &f1r2_tar_gz {
        let absolute = java_absolute_path(path);
        if !absolute.ends_with(".tar.gz") {
            return Err(Thrown::user(format!(
                "Couldn't write file {absolute} because f1r2-tar-gz file must end in .tar.gz"
            )));
        }
    }
    let mut random = gatk_random();
    let assembly_variants = argument(parser, "debug-assembly-variants-out").map(|path| {
        (
            path,
            std::sync::Mutex::new(gatk_tools::assembly_variants_out::AssemblyVariantsOut::new(
                header.sequences.iter().map(|s| s.name.clone()).collect(),
            )),
        )
    });
    // `Mutect2Engine.writeHeader`.
    let compound = |key: &str, id: &str, number: Cardinality, line_type: LineType, text: &str| {
        HeaderLine::Compound {
            key: key.to_string(),
            id: id.to_string(),
            number,
            line_type,
            description: text.to_string(),
            extra: Vec::new(),
        }
    };
    let mut lines: Vec<HeaderLine> = vec![
        HeaderLine::Unstructured {
            key: "MutectVersion".to_string(),
            value: "2.2".to_string(),
        },
        HeaderLine::Unstructured {
            key: "filtering_status".to_string(),
            value: "Warning: unfiltered Mutect 2 calls.  Please run FilterMutectCalls to remove \
                    false positives."
                .to_string(),
        },
    ];
    lines.extend(catalogue::descriptions(&resolved, false, false));
    lines.extend(default_tool_vcf_header_lines(parser, "Mutect2"));
    use Cardinality::{Fixed, A};
    use LineType::{Flag, Float, Integer, String as Text};
    for (id, number, line_type, text) in [
        ("NLOD", A, Float, "Normal log 10 likelihood ratio of diploid het or hom alt genotypes"),
        ("TLOD", A, Float, "Log 10 likelihood ratio score of variant existing versus not existing"),
        ("NALOD", A, Float, "Log 10 odds of artifact in normal with same allele fraction as tumor"),
        ("ECNT", Fixed(1), Integer, "Number of potential somatic events in the assembly region"),
        ("ECNTH", A, Integer, "Number of somatic events in best supporting haplotype for each alt allele"),
        ("PON", Fixed(0), Flag, "site found in panel of normals"),
        ("POPAF", A, Float, "negative log 10 population allele frequencies of alt alleles"),
        ("GERMQ", Fixed(1), Integer, "Phred-scaled quality that alt alleles are not germline variants"),
        ("CONTQ", Fixed(1), Float, "Phred-scaled qualities that alt allele are not due to contamination"),
        ("SEQQ", Fixed(1), Integer, "Phred-scaled quality that alt alleles are not sequencing errors"),
        ("STRQ", Fixed(1), Integer, "Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors"),
        ("ROQ", Fixed(1), Float, "Phred-scaled qualities that alt allele are not due to read orientation artifact"),
        ("STRANDQ", Fixed(1), Integer, "Phred-scaled quality of strand bias artifact"),
        ("OCM", Fixed(1), Integer, "Number of alt reads whose original alignment doesn't match the current contig."),
        ("NCount", Fixed(1), Integer, "Count of N bases in the pileup"),
        ("AS_UNIQ_ALT_READ_COUNT", A, Integer, "Number of reads with unique start and mate end positions for each alt at a variant site"),
    ] {
        lines.push(compound("INFO", id, number, line_type, text));
    }
    for id in ["GT", "AD", "GQ", "DP", "PL", "PS"] {
        lines.extend(htsjdk_vcf::standard_header_lines::standard_format_line(id));
    }
    lines.push(compound(
        "FORMAT",
        "AF",
        A,
        Float,
        "Allele fractions of alternate alleles in the tumor",
    ));
    lines.push(compound("FORMAT", "PID", Fixed(1), Text, "Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group"));
    lines.push(compound("FORMAT", "PGT", Fixed(1), Text, "Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles"));
    for sample in samples.iter().filter(|s| !normal_samples.contains(s)) {
        lines.push(HeaderLine::Unstructured {
            key: "tumor_sample".to_string(),
            value: sample.clone(),
        });
    }
    for sample in &normal_samples {
        lines.push(HeaderLine::Unstructured {
            key: "normal_sample".to_string(),
            value: sample.clone(),
        });
    }
    // `referenceConfidenceModel.getVCFHeaderLines()` and the genotypes' `TLOD`.
    if emit_reference_confidence {
        lines.push(HeaderLine::Structured {
            key: "ALT".to_string(),
            fields: vec![
                ("ID".to_string(), "NON_REF".to_string()),
                (
                    "Description".to_string(),
                    "Represents any possible alternative allele not already represented at this \
                     location by REF and ALT"
                        .to_string(),
                ),
            ],
        });
        lines.push(compound(
            "FORMAT",
            "TLOD",
            A,
            Float,
            "Log 10 likelihood ratio score of variant existing versus not existing",
        ));
    }
    lines.extend(contig_lines(&header.sequences));
    let mut vcf_header = VcfHeader { lines, samples };
    // `SomaticGVCFWriter`: the reference records combined into blocks by TLOD band.
    let combiner = if emit_mode == "GVCF" {
        let bands: Vec<f64> = {
            let given: Vec<f64> = super::arguments(parser, "gvcf-lod-band")
                .iter()
                .filter_map(|band| band.trim().parse().ok())
                .collect();
            if given.is_empty() {
                // `for (double i = -2.5; i <= 1; i = i + 0.5)`.
                let mut defaults = Vec::new();
                let mut i = -2.5f64;
                while i <= 1.0 {
                    defaults.push(i);
                    i += 0.5;
                }
                defaults
            } else {
                given
            }
        };
        let (partitions, precision) = gatk_tools::gvcf_blocks::parse_lod_partitions(&bands)
            .map_err(|message| Thrown::non_user("java.lang.IllegalArgumentException", message))?;
        gatk_tools::gvcf_blocks::add_ranges_to_header(&mut vcf_header, &partitions);
        Some(gatk_tools::gvcf_blocks::SomaticBlockCombiner::new(
            partitions, precision,
        ))
    } else {
        None
    };
    apply_sites_only(parser, &mut vcf_header, &mut []);
    // `createVCFWriter` indexes with `getBestAvailableSequenceDictionary()`: the master, then the
    // reference, then the reads, not the output header's contig lines. Measured on the replay of
    // Mutect2IntegrationTest, whose `.idx` lists every contig of the b37 reference.
    let dictionary: Vec<(String, i32)> = master_dictionary(parser)?
        .or(reference_dictionary(parser)?)
        .unwrap_or_else(|| header.clone())
        .sequences
        .iter()
        .map(|s| (s.name.clone(), s.length))
        .collect();
    let mut calls = CallWriter {
        combiner,
        // `--max-variants-per-shard` splits the whole text.
        sink: (stream && number_or(parser, "max-variants-per-shard", 0) <= 0).then(|| {
            let mut sink = RecordSink::open(parser, &output, &vcf_header);
            if let Some(out) = &mut sink.out {
                out.index_by(dictionary.clone());
            }
            sink
        }),
        dictionary,
        held: Vec::new(),
        stopped: None,
    };
    let call = |reads: &gatk_engine::assembly_region_walker::WalkerReads<'_>| {
        gatk_tools::in_order::write_behind(
            |region| calls.take(region),
            |emit| {
                m2::call_variants(
                    reads,
                    &header,
                    &traversal,
                    &arguments,
                    &resources,
                    &annotator,
                    &mut contig_bases,
                    &mut random,
                    assembly_variants.as_ref().map(|(_, queue)| queue),
                    emit,
                )
            },
        )
    };
    let called = super::walk_queried(&source, &header, &prepare, &refused, clip_itr, call);
    // `--debug-assembly-variants-out`: an empty header, the queue, indexed on the fly.
    if let Some((path, queue)) = &assembly_variants {
        let empty = htsjdk_vcf::header::VcfHeader {
            lines: Vec::new(),
            samples: Vec::new(),
        };
        let text = super::write_vcf_strict_or_lenient(
            false,
            &empty,
            &queue.lock().expect("a sink").records(),
        )?;
        super::write_variant_file(
            parser,
            path,
            &text,
            true,
            false,
            Some(
                header
                    .sequences
                    .iter()
                    .map(|s| (s.name.clone(), s.length))
                    .collect(),
            ),
        )?;
    }
    drop(random);
    // A failure mid-traversal still writes the calls before it, as the writer closes.
    let mut f1r2_files = None;
    let (callable_sites, failure) = match called {
        Ok(output) => {
            f1r2_files = output.f1r2_files;
            (output.callable_sites, None)
        }
        Err(error) if error.class == "PortLimitation" => return Err(limitation(&error.message)),
        Err(error) if error.class == m2::RESOURCE_UNREAD => return Err(streamed_run_restart()),
        Err(error) => (
            0,
            // A `UserException` is reported as a user error, by its message alone.
            Some(if let Some(thrown) = refused.take() {
                thrown
            } else if error.class.contains("UserException") {
                Thrown::user(error.message)
            } else {
                Thrown::non_user(java_class_name(&error.class), error.message)
            }),
        ),
    };

    calls.finish(parser, &output, &vcf_header)?;
    // `SomaticGenotypingEngine.close`, a failed run's too: each dataset as far as it got, and the
    // contig and read group tables beside it.
    if let Some(permutect) = &arguments.permutect {
        let permutect = permutect.lock().expect("a sink");
        let paths = [
            argument(parser, "permutect-training-dataset"),
            argument(parser, "permutect-test-dataset"),
        ];
        for (engine, path) in permutect.engines.iter().zip(paths.iter().flatten()) {
            write_file(path, engine.text.as_bytes())?;
            let sibling = |name: &str| {
                std::path::Path::new(path)
                    .with_file_name(name)
                    .to_string_lossy()
                    .to_string()
            };
            write_file(
                &sibling("contigs.table"),
                permutect.contigs_table().as_bytes(),
            )?;
            write_file(
                &sibling("read-groups.table"),
                permutect.read_groups_table().as_bytes(),
            )?;
        }
    }
    if let Some(failure) = failure {
        return Err(failure);
    }
    // `MutectStats.writeToFile`, beside the output.
    let stats = format!(
        "statistic\tvalue\ncallable\t{}\n",
        gatk_engine::tsv_table::java_double_to_string(callable_sites as f64)
    );
    std::fs::write(format!("{output}.stats"), stats)
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{output}.stats: {error}")))?;
    // `writeHistograms` and `closeAndArchiveFiles`: the members `./<sample><extension>`, which the
    // reference lists in the file system's order and the port sorts.
    if let (Some(path), Some(mut files)) = (&f1r2_tar_gz, f1r2_files) {
        files.sort_by(|left, right| left.0.cmp(&right.0));
        let entries: Vec<(String, Vec<u8>)> = files
            .into_iter()
            .map(|(name, text)| (format!("./{name}"), text.into_bytes()))
            .collect();
        write_file(path, &tar_gz(&entries))?;
    }
    // `onTraversalSuccess` returns "SUCCESS", which `handleResult` prints.
    Ok(Some("SUCCESS".to_string()))
}

/// The calls on their way to the output, in GVCF mode through `SomaticGVCFWriter`'s blocks.
struct CallWriter<'h> {
    combiner: Option<gatk_tools::gvcf_blocks::SomaticBlockCombiner>,
    /// `None` when the output needs the calls whole: they go to `held`.
    sink: Option<RecordSink<'h>>,
    /// What the output's `.idx` lists.
    dictionary: Vec<(String, i32)>,
    held: Vec<htsjdk_vcf::variant::VariantContext>,
    /// Why nothing more is taken, reported once the traversal is over.
    stopped: Option<Thrown>,
}

impl CallWriter<'_> {
    fn take(&mut self, calls: Vec<htsjdk_vcf::variant::VariantContext>) {
        let Some(combiner) = &mut self.combiner else {
            return self.write(calls);
        };
        for call in calls {
            if self.stopped.is_none() {
                self.stopped = (combiner.submit(call).err())
                    .map(|error| Thrown::non_user(PORT_FAILURE, format!("{error:?}")));
            }
        }
        let ready = combiner.drain();
        self.write(ready);
    }

    fn write(&mut self, mut records: Vec<htsjdk_vcf::variant::VariantContext>) {
        match &mut self.sink {
            _ if self.stopped.is_some() => {}
            None => self.held.append(&mut records),
            // The encoder's refusal is worded by the run that holds the calls.
            Some(sink) => {
                if !sink.write(&mut records, &|_| true) {
                    self.stopped = Some(streamed_run_restart());
                }
            }
        }
    }

    /// The output, after a failed traversal too: the reference's writer closes with the calls made
    /// before it.
    fn finish(mut self, parser: &Parser, output: &str, header: &VcfHeader) -> Result<(), Thrown> {
        if let Some(combiner) = &mut self.combiner {
            combiner.end_of_input();
            let last = combiner.drain();
            self.write(last);
        }
        if let Some(stopped) = self.stopped {
            return Err(stopped);
        }
        if let Some(sink) = self.sink {
            return sink.finish().map(drop);
        }
        apply_sites_only(parser, &mut header.clone(), &mut self.held);
        let text = write_vcf_honouring_lenient(parser, header, &self.held)?;
        super::write_variant_output_indexed_by(parser, output, &text, Some(self.dictionary))
    }
}

/// Whether a read overlaps a shard's padded intervals, which is all `ReadShard`'s query hands the
/// walker. A read none of them reaches is never seen, filtered or clipped by the reference, and
/// holding it held the whole BAM, which the traversal then scanned once per shard. A
/// padding `validate()` will refuse keeps every read, as before.
fn shard_reach(
    traversal: &[gatk_engine::interval::SimpleInterval],
    padding: i32,
    header: &htsjdk_bam::header::SamHeader,
) -> impl Fn(&htsjdk_bam::record::BamRecord) -> bool {
    let shards = gatk_engine::assembly_region_walker::make_read_shards(traversal, padding, header);
    // Each contig's padded spans, sorted and merged, so a read is one binary search.
    let mut spans: std::collections::HashMap<String, Vec<(i32, i32)>> = Default::default();
    for interval in shards
        .iter()
        .flatten()
        .flat_map(|shard| &shard.padded_intervals)
    {
        spans
            .entry(interval.contig.clone())
            .or_default()
            .push((interval.start, interval.end));
    }
    let by_index: Vec<Vec<(i32, i32)>> = header
        .sequences
        .iter()
        .map(|sequence| merged_spans(spans.remove(&sequence.name).unwrap_or_default()))
        .collect();
    let every_read = shards.is_none();
    move |read: &htsjdk_bam::record::BamRecord| {
        if every_read {
            return true;
        }
        let Some(contig) = usize::try_from(read.reference_index)
            .ok()
            .and_then(|index| by_index.get(index))
        else {
            return false;
        };
        reaches(
            contig,
            gatk_engine::read_utils::start(read),
            gatk_engine::read_utils::end(read),
        )
    }
}

/// Closed spans sorted and merged where they overlap.
fn merged_spans(mut spans: Vec<(i32, i32)>) -> Vec<(i32, i32)> {
    spans.sort_unstable();
    let mut merged: Vec<(i32, i32)> = Vec::with_capacity(spans.len());
    for (start, end) in spans {
        match merged.last_mut() {
            Some(last) if start <= last.1 => last.1 = last.1.max(end),
            _ => merged.push((start, end)),
        }
    }
    merged
}

/// Whether `start..=end` overlaps one of `merged_spans`' spans, as `SimpleInterval.overlaps`.
fn reaches(spans: &[(i32, i32)], start: i32, end: i32) -> bool {
    let at = spans.partition_point(|&(_, span_end)| span_end < start);
    spans
        .get(at)
        .is_some_and(|&(span_start, _)| span_start <= end)
}

/// `--germline-resource` or `--panel-of-normals`, each record kept only for what Mutect2 asks of it
/// ([`m2::slim`]). A chromosome of gnomAD is five million records, and `FeatureDataSource` decodes
/// only the ones its index finds near a query: with `near` and a tabix index, so does this. Else the
/// records that can overlap the traversal are held.
fn resource(
    path: &str,
    traversal: &[gatk_engine::interval::SimpleInterval],
    near: bool,
) -> Result<m2::Resource, Thrown> {
    // Opened twice: once for the loci's activity, once for the regions called behind them.
    let indexed = || near.then(|| IndexedResource::open(path)).flatten();
    if let (Some(first), Some(second)) = (indexed(), indexed()) {
        return Ok(m2::Resource::near([Box::new(first), Box::new(second)]));
    }
    Ok(m2::Resource::held(match resource_near(path, traversal) {
        Some(records) => records,
        None => resource_records(path)?,
    }))
}

/// A tabix-indexed VCF read from wherever Mutect2's loci are.
struct IndexedResource {
    path: String,
    /// Each contig's linear index.
    index: std::collections::HashMap<String, Vec<u64>>,
    /// The header, which the records being read borrow: one per run.
    file: &'static htsjdk_vcf::reader::VcfFile,
    header_lines: usize,
    contig: String,
    records: Option<crate::vcf_stream::Records<'static>>,
}

impl IndexedResource {
    /// `None` for a file that is not read this way.
    fn open(path: &str) -> Option<Self> {
        let index = super::genomicsdb_import_runner::linear_index(&format!("{path}.tbi"))?;
        let (codec, mut reader) = super::open_feature_stream(path).ok()?;
        if codec != gatk_tools::feature_codec::Codec::Vcf {
            return None;
        }
        let (header, header_lines) = reader.read_header().ok()?;
        Some(IndexedResource {
            path: path.to_string(),
            index: index.into_iter().collect(),
            file: Box::leak(Box::new(htsjdk_vcf::reader::read_vcf(&header).ok()?)),
            header_lines,
            contig: String::new(),
            records: None,
        })
    }
}

impl m2::IndexedRecords for IndexedResource {
    fn seek(&mut self, contig: &str, start: i32) -> Result<(), String> {
        use crate::vcf_stream::{Body, Records};
        self.contig = contig.to_string();
        // A contig the index does not name has no record.
        self.records = match self.index.get(contig) {
            None => None,
            Some(offsets) if offsets.is_empty() => None,
            Some(offsets) => {
                let reader = super::genomicsdb_import_runner::open_at(&self.path, offsets, start)
                    .ok_or_else(|| {
                    format!("{} cannot be read at {contig}:{start}", self.path)
                })?;
                Some(Records::new(
                    Body::Stream(reader),
                    self.file,
                    self.header_lines,
                ))
            }
        };
        Ok(())
    }

    fn next(&mut self, floor: i64) -> Result<Option<htsjdk_vcf::variant::VariantContext>, String> {
        use crate::vcf_stream::Taken;
        let Some(records) = &mut self.records else {
            return Ok(None);
        };
        let contig = self.contig.as_bytes();
        // A line of another contig ends this one's; one that ends before `floor` is passed over.
        let mut take = |line: &str| match line_span(line.as_bytes()) {
            Some((name, ..)) if name != contig => Some(true),
            Some((_, _, end)) if i64::from(end) < floor => Some(false),
            _ => None,
        };
        loop {
            match records.next_with(&mut take) {
                None | Some(Ok(Taken::Line(true))) => return Ok(None),
                Some(Ok(Taken::Line(false))) => {}
                Some(Ok(Taken::Record(record))) => return Ok(Some(record)),
                Some(Err(failure)) => return Err(format!("{failure:?}")),
            }
        }
    }
}

/// How far from an interval a resource record is still decoded. The queries are all inside the
/// traversal (`isActive` at each locus, genotyping at each call), so this is slack, not a window.
const RESOURCE_MARGIN: i32 = 1000;

/// The resource's records that can overlap the traversal, streamed and slimmed one at a time.
/// `None` for a file this does not read this way, or one with a line that would refuse:
/// [`resource_records`] then reads it whole and refuses in its words.
fn resource_near(
    path: &str,
    traversal: &[gatk_engine::interval::SimpleInterval],
) -> Option<Vec<htsjdk_vcf::variant::VariantContext>> {
    use crate::vcf_stream::{Body, Records};
    let (codec, mut reader) = super::open_feature_stream(path).ok()?;
    if codec != gatk_tools::feature_codec::Codec::Vcf {
        return None;
    }
    let (header, header_lines) = reader.read_header().ok()?;
    let file = htsjdk_vcf::reader::read_vcf(&header).ok()?;
    let spans = traversal_spans(traversal);
    Records::new(Body::Stream(reader), &file, header_lines)
        .skipping(|line| !near_traversal(line.as_bytes(), &spans))
        .map(|record| record.map(m2::slim).ok())
        .collect()
}

/// Each contig's traversal, widened by [`RESOURCE_MARGIN`], as [`merged_spans`]: a line is then
/// one binary search however many intervals `-L` gives.
type Spans = std::collections::HashMap<Vec<u8>, Vec<(i32, i32)>>;

fn traversal_spans(traversal: &[gatk_engine::interval::SimpleInterval]) -> Spans {
    let mut spans = Spans::new();
    for interval in traversal {
        spans
            .entry(interval.contig.as_bytes().to_vec())
            .or_default()
            .push((
                interval.start.saturating_sub(RESOURCE_MARGIN),
                interval.end.saturating_add(RESOURCE_MARGIN),
            ));
    }
    for contig in spans.values_mut() {
        *contig = merged_spans(std::mem::take(contig));
    }
    spans
}

/// Whether a VCF data line can overlap the traversal, from its text.
fn near_traversal(line: &[u8], spans: &Spans) -> bool {
    line_span(line).is_none_or(|(contig, start, end)| {
        spans
            .get(contig)
            .is_some_and(|contig| reaches(contig, start, end))
    })
}

/// A VCF data line's contig, start and end, from its text: the end is the start plus the reference
/// length, unless an `END` or a symbolic allele says otherwise, which leaves it open.
fn line_span(line: &[u8]) -> Option<(&[u8], i32, i32)> {
    let mut fields = line.split(|byte| *byte == b'\t');
    let contig = fields.next()?;
    let start: i32 = std::str::from_utf8(fields.next()?).ok()?.parse().ok()?;
    let (reference, alternate) = (fields.nth(1)?, fields.next()?);
    let info = fields.nth(2).unwrap_or_default();
    let end = if alternate.contains(&b'<') || info.windows(4).any(|window| window == b"END=") {
        i32::MAX
    } else {
        start.saturating_add(reference.len() as i32 - 1)
    };
    Some((contig, start, end))
}

/// A feature input the engine queries, read whole: a path that is not there is refused as
/// `GATKTool` refuses it, by its URI.
fn resource_records(path: &str) -> Result<Vec<htsjdk_vcf::variant::VariantContext>, Thrown> {
    if std::fs::metadata(path).is_err() {
        return Err(Thrown {
            failure: Failure::User,
            exception:
                "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
            message: Some(format!(
                "Couldn't read file file://{}. Error was: It doesn't exist.",
                java_absolute_path(path)
            )),
        });
    }
    Ok(feature_variants(path)?.0)
}

/// `--permutect-training-dataset` and `--permutect-test-dataset`, each with its truth, as
/// `SomaticGenotypingEngine` builds their engines.
fn permutect_datasets(
    parser: &Parser,
    header: &htsjdk_bam::header::SamHeader,
    normal_samples: &[String],
) -> Result<Option<gatk_tools::permutect_dataset::Datasets>, Thrown> {
    use gatk_tools::permutect_dataset as permutect;
    let mut engines = Vec::new();
    for (dataset, truth, training) in [
        (
            "permutect-training-dataset",
            "permutect-training-truth",
            true,
        ),
        ("permutect-test-dataset", "permutect-test-truth", false),
    ] {
        if argument(parser, dataset).is_none() {
            continue;
        }
        let truth = match argument(parser, truth) {
            Some(path) => Some(resource_records(&path)?),
            None => None,
        };
        engines.push(permutect::DatasetEngine::new(training, truth));
    }
    if engines.is_empty() {
        return Ok(None);
    }
    Ok(Some(permutect::Datasets {
        arguments: permutect::DatasetArguments {
            max_ref_count: number_or(parser, "permutect-ref-downsample", 10).max(0) as usize,
            max_alt_count: number_or(parser, "permutect-alt-downsample", 20).max(0) as usize,
            non_artifact_ratio: number_or(parser, "permutect-non-artifact-ratio", 1),
            mode: scalar(parser, "permutect-dataset-mode")
                .and_then(|name| permutect::DatasetMode::from_name(&name))
                .unwrap_or(permutect::DatasetMode::Illumina),
        },
        engines,
        normal_samples: normal_samples.to_vec(),
        read_groups: header.read_groups.iter().map(|g| g.id.clone()).collect(),
        // `getBestAvailableSequenceDictionary()`: the master, then the reference, then the reads.
        contigs: master_dictionary(parser)?
            .or(reference_dictionary(parser)?)
            .unwrap_or_else(|| header.clone())
            .sequences
            .into_iter()
            .map(|s| s.name)
            .collect(),
    }))
}

/// fgkl's kernel: `FASTEST_AVAILABLE`, the default.
fn fgkl_pair_hmm(parser: &Parser) -> bool {
    matches!(
        scalar(parser, "pair-hmm-implementation").as_deref(),
        None | Some("FASTEST_AVAILABLE")
    )
}

/// `VectorLoglessPairHMM`, which `--pair-hmm-implementation AVX_LOGLESS_CACHING(_OMP)` names.
fn native_pair_hmm(parser: &Parser) -> Option<gatk_engine::pairhmm_gkl::Native> {
    matches!(
        scalar(parser, "pair-hmm-implementation").as_deref(),
        Some("AVX_LOGLESS_CACHING") | Some("AVX_LOGLESS_CACHING_OMP")
    )
    .then(|| gatk_engine::pairhmm_gkl::Native {
        variant: gatk_engine::pairhmm_gkl::variant(),
        use_double: flag(parser, "native-pair-hmm-use-double-precision"),
    })
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_read_reaches_a_shard_when_it_overlaps_a_merged_span() {
        let spans = super::merged_spans(vec![(500, 600), (1, 100), (90, 200)]);
        assert_eq!(spans, [(1, 200), (500, 600)]);
        assert!(super::reaches(&spans, 150, 160));
        assert!(super::reaches(&spans, 200, 300));
        assert!(super::reaches(&spans, 300, 500));
        assert!(!super::reaches(&spans, 201, 499));
        assert!(!super::reaches(&spans, 601, 700));
        // An unmapped read's start and end are 0, before every span.
        assert!(!super::reaches(&spans, 0, 0));
        assert!(!super::reaches(&[], 1, 10));
    }

    #[test]
    fn a_resource_line_is_kept_when_it_can_reach_the_traversal() {
        // Two intervals 1500 apart merge, with the margin, into 9000..=26500.
        let spans = super::traversal_spans(&[
            gatk_engine::interval::SimpleInterval::new("chr20", 21_500, 25_500).unwrap(),
            gatk_engine::interval::SimpleInterval::new("chr20", 10_000, 20_000).unwrap(),
        ]);
        assert_eq!(spans[b"chr20".as_slice()], [(9_000, 26_500)]);
        let near = |line: &str| super::near_traversal(line.as_bytes(), &spans);
        assert!(near("chr20\t21001\t.\tA\tC\t.\t.\tAF=0.1"));
        assert!(!near("chr20\t26501\t.\tA\tC\t.\t.\tAF=0.1"));
        assert!(near("chr20\t15000\t.\tA\tC\t.\t.\tAF=0.1"));
        assert!(near("chr20\t9000\t.\tA\tC\t.\t.\tAF=0.1"));
        assert!(near("chr20\t8990\t.\tACGTACGTACGT\tA\t.\t.\tAF=0.1"));
        assert!(!near("chr20\t8990\t.\tA\tC\t.\t.\tAF=0.1"));
        assert!(!near("chr21\t15000\t.\tA\tC\t.\t.\tAF=0.1"));
        // Its end is not its reference's: kept wherever it starts before the traversal.
        assert!(near("chr20\t100\t.\tA\t<DEL>\t.\t.\t."));
        assert!(near("chr20\t100\t.\tA\tC\t.\t.\tEND=50000"));
        // A line this cannot read is left to the decoder, which refuses it.
        assert!(near("chr20\tnot-a-position\t.\tA\tC\t.\t.\t."));
    }
}
