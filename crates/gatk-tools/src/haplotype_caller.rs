//! Ported from `org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller`
//! (`isActive`, `apply`) over `org.broadinstitute.hellbender.engine.AssemblyRegionWalker`'s
//! traversal (GATK 4.6.2.0): HaplotypeCaller in VCF mode, from filtered reads to calls.
//!
//! One contig at a time, as the walker's shards are: the reads overlapping the contig's padded
//! intervals go through the positional downsampler, the pileup at every locus through
//! [`ActiveRegionEvaluator`], the profile cuts the regions, and each region is called by
//! [`call_region`] as soon as its contig's regions are known. The calls come out in region order,
//! which is coordinate order since the regions do not overlap.
//!
//! What a reader would not guess: the samples are the read groups' `SM` values **sorted**,
//! because `ReadUtils.getSamplesFromHeader` collects them in a `TreeSet`.
//!
//! In reference-confidence mode each region's output is a record per base, which the command line
//! combines into blocks when it writes a GVCF.
//!
//! With `--sample-name` naming one of several samples, only that sample is genotyped and each
//! region keeps only its reads, but the activity profile reads every sample's reads as that one's.
//!
//! Not ported here: `--alleles`, pileup detection and the flow-based paths, all refused by the
//! command line.

use gatk_engine::allele_frequency_calculator::{AlleleFrequencyCalculator, Priors};
use gatk_engine::assembly_region_iterator::{
    group_intervals_by_contig, ActivityAnswer, AssemblyRegionArgs, TraversedRegion,
};
use gatk_engine::assembly_region_trimmer::{AssemblyRegionTrimmer, TrimmerArguments};
use gatk_engine::assembly_region_walker::{
    make_read_shards, needs_downsampler, Downsampler, RegionWalk, WalkerError, WalkerReads, Window,
    WINDOW,
};
use gatk_engine::downsampling::positional_downsample_with;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::java_random::JavaRandom;
use gatk_engine::locus_iterator::AlignmentContext;
use gatk_engine::pair_hmm_likelihood_engine::LikelihoodEngineArguments;
use gatk_engine::reference::SharedReference;
use gatk_engine::smith_waterman::SmithWatermanJavaAligner;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use crate::genotyping_engine::{Configuration, GenotypePriors, GenotypingEngine};
use crate::haplotype_caller_engine::{
    ActiveRegionEvaluator, ActivityState, ActivityType, IsActiveArguments,
};
use crate::hc_genotyping::{
    CallAnnotator, Features, HcGenotypingArguments, RegionResources, VariantResources,
};
use crate::hc_region::{
    assembler_from, genotype_ahead, genotype_region, prepare_region, Ahead, AssemblerArguments,
    CallRegionContext, Prepared, RegionAssemblyArguments, RegionAssemblyError,
};
use crate::in_order::{call_regions, threads, Stages};
use crate::reference_confidence_model::RefRecord;
use crate::variant_annotator_engine::Engine as AnnotatorEngine;

/// Everything the command line decides for one run.
#[derive(Debug, Clone)]
pub struct HaplotypeCallerArguments {
    pub region: AssemblyRegionArgs,
    /// Each traversal interval is a shard of its own, called as if the others were not there, as
    /// HaplotypeCallerSpark cuts them; else a contig's intervals are one shard.
    pub intervals_apart: bool,
    pub is_active: IsActiveArguments,
    /// `--ploidy-regions`: each interval with the ploidy its name gives.
    pub ploidy_regions: Vec<PloidyRegion>,
    /// `PileupDetectionArgumentCollection`.
    pub pileup_detection: crate::pileup_based_alleles::PileupDetectionArguments,
    /// `trackPileups`: whether a region keeps the pileups the detection reads, which
    /// HaplotypeCallerSpark's never do.
    pub track_pileups: bool,
    /// `--use-pdhmm` and its switches.
    pub pdhmm: Option<PdhmmArguments>,
    /// `--alleles`' records, and `--force-call-filtered-alleles`.
    pub given_alleles: Option<crate::given_alleles::GivenAlleles>,
    /// `--bam-output` and how it is written.
    pub bamout: Option<BamoutArguments>,
    /// `--assembly-region-out`.
    pub assembly_region_out: Option<std::path::PathBuf>,
    /// `--keep-rg`.
    pub keep_rg: Option<String>,
    /// `--just-determine-active-regions`.
    pub just_determine_active_regions: bool,
    /// `--dont-genotype`.
    pub dont_genotype: bool,
    /// `--haplotype-debug-histogram-output`.
    pub haplotype_histogram_output: Option<std::path::PathBuf>,
    /// `--alm-path` and `--alm-interval`.
    pub alm: Option<(std::path::PathBuf, Option<String>)>,
    /// `--debug-assembly-region-state`.
    pub assembly_state_output: Option<std::path::PathBuf>,
    /// `--debug-genotyper-output`.
    pub genotyper_debug_output: Option<std::path::PathBuf>,
    /// The padding the trimmer reads, which is `--assembly-region-padding` and the
    /// genotyping paddings.
    pub trimmer: TrimmerArguments,
    pub assembly: RegionAssemblyArguments,
    /// The read-threading assembler's own arguments.
    pub assembler: AssemblerArguments,
    pub likelihoods: LikelihoodEngineArguments,
    /// `--likelihood-calculation-engine FlowBased`: the flow engine's own arguments.
    pub flow_engine: Option<crate::flow_likelihood_engine::FlowEngineArguments>,
    /// `--likelihood-calculation-engine FlowBasedHMM`: its arguments.
    pub flow_hmm: Option<crate::flow_likelihood_engine::FlowHmmArguments>,
    /// `--use-flow-aligner-for-stepwise-hc-filtering`: the FlowBased engine that scores the reads
    /// for allele filtering, before the main engine scores them again over what is left.
    pub stepwise_flow: Option<crate::flow_likelihood_engine::FlowEngineArguments>,
    pub genotyping: HcGenotypingArguments,
    pub calling: Configuration,
    pub priors: Priors,
    /// `--sample-name`, already cleared by the caller when it names the only sample: the samples
    /// genotyped, and the reads each region keeps.
    pub sample_name: Option<String>,
    /// `--disable-optimizations`.
    pub disable_optimizations: bool,
    /// What HaplotypeCallerSpark `--strict` cut its activity from and found no read for: their loci
    /// are inactive whatever the regions find there.
    pub shards_without_reads: Vec<SimpleInterval>,
    /// `--flow-assembly-collapse-hmer-size` (-1 asks the read groups) and
    /// `--flow-assembly-collapse-partial-mode`.
    pub flow_collapse_hmer_size: i32,
    pub flow_collapse_partial_mode: bool,
    /// `--ramps-debug-post-assembler-on`.
    pub ramps_debug_post_assembler_on: bool,
    /// `--mapping-quality-threshold-for-genotyping`.
    pub mapping_quality_threshold: u8,
    /// `--use-posteriors-to-calculate-qual`.
    pub use_posteriors_to_calculate_qual: bool,
    /// `nonRandomDownsamplingMode()`, which `RampedHaplotypeCaller` turns on.
    pub non_random_downsampling: bool,
    /// RampedHaplotypeCaller's `--off-ramp-type` and `--off-ramp-file`.
    pub off_ramp: Option<(crate::ramp_files::OffRampType, std::path::PathBuf)>,
    /// RampedHaplotypeCaller's `--on-ramp-type` and `--on-ramp-file`.
    pub on_ramp: Option<(crate::ramp_files::OnRampType, std::path::PathBuf)>,
    /// The BGZF level and deflater the run writes block-compressed files with.
    pub compression: (u32, htsjdk_bgzf::Deflater),
}

impl HaplotypeCallerArguments {
    /// Whether a run leaves more than its calls: every [`call_variants_to`] writes these files
    /// anew.
    pub fn leaves_files(&self) -> bool {
        self.bamout.is_some()
            || self.assembly_region_out.is_some()
            || self.haplotype_histogram_output.is_some()
            || self.alm.is_some()
            || self.assembly_state_output.is_some()
            || self.genotyper_debug_output.is_some()
            || self.off_ramp.is_some()
            || self.likelihoods.results_file.is_some()
            || (self.pdhmm.as_ref()).is_some_and(|pdhmm| pdhmm.results_file.is_some())
            || self.assembler.graph_output.is_some()
            || self.assembly.capture_assembly_failure_bam.is_some()
    }
}

/// What a run refuses, with the Java class it would be thrown as.
#[derive(Debug, Clone, PartialEq)]
pub struct HaplotypeCallerError {
    pub class: String,
    pub message: String,
    /// Raised as the engine is built, before the VCF writer exists: nothing is written.
    pub at_startup: bool,
    /// Raised as the side outputs close, after the traversal: the run writes its header alone.
    pub closing: bool,
}

impl HaplotypeCallerError {
    fn new(class: &str, message: impl Into<String>) -> Self {
        HaplotypeCallerError {
            class: class.to_string(),
            message: message.into(),
            at_startup: false,
            closing: false,
        }
    }

    fn closing(message: impl Into<String>) -> Self {
        HaplotypeCallerError {
            closing: true,
            ..HaplotypeCallerError::new("UserException.CouldNotCreateOutputFile", message)
        }
    }
}

impl From<WalkerError> for HaplotypeCallerError {
    fn from(error: WalkerError) -> Self {
        HaplotypeCallerError::new(error.class(), error.message())
    }
}

/// What the engine leaves when it fails as it is built, after the outputs it opens before the
/// allele-likelihood writer: `--assembly-region-out`'s header (the walker opens it first), an empty
/// `--debug-assembly-region-state`, and the bamout and its index, created and never flushed.
fn leave_startup_files(arguments: &HaplotypeCallerArguments) {
    if let Some(path) = &arguments.assembly_region_out {
        let _ = std::fs::write(path, crate::hc_region::ASSEMBLY_REGION_OUT_HEADER);
    }
    if let Some(path) = &arguments.assembly_state_output {
        let _ = std::fs::write(path, "");
    }
    if let Some(bamout) = &arguments.bamout {
        let _ = std::fs::write(&bamout.path, "");
        if bamout.create_index {
            let _ = std::fs::write(bamout.path.with_extension("bai"), "");
        }
    }
}

/// `ReadUtils.getSamplesFromHeader`: the read groups' samples, unique and sorted.
pub fn samples_from_header(header: &SamHeader) -> Vec<String> {
    let mut samples: Vec<String> = header
        .read_groups
        .iter()
        .filter_map(|group| group.attributes.get("SM").map(str::to_string))
        .collect();
    samples.sort();
    samples.dedup();
    samples
}

/// `--bam-output`, `--bam-writer-type`, `--create-output-bam-index`, `--create-output-bam-md5` and
/// the BGZF settings the writer inherits.
#[derive(Debug, Clone, PartialEq)]
pub struct BamoutArguments {
    pub kind: crate::haplotype_bam_writer::WriterType,
    pub path: std::path::PathBuf,
    pub create_index: bool,
    pub create_md5: bool,
    pub level: u32,
    pub deflater: htsjdk_bgzf::Deflater,
    /// `--tmp-dir`.
    pub tmp_dir: std::path::PathBuf,
}

/// `--use-pdhmm`'s arguments.
#[derive(Debug, Clone, PartialEq)]
pub struct PdhmmArguments {
    /// `--make-determined-haps-from-pd-code`.
    pub use_determined_haplotypes: bool,
    /// `--fallback-gga-if-pdhmm-fails`.
    pub gga_fallback: bool,
    /// `--use-pdhmm-overlap-optimization`.
    pub overlap_optimization: bool,
    /// `--pdhmm-results-file`.
    pub results_file: Option<std::path::PathBuf>,
}

/// The fully qualified class a `class: message` names, `java.lang.`, GATK's or htsjdk's.
fn thrown_class(message: &str) -> Option<&str> {
    let (class, _) = message.split_once(": ")?;
    let packages = ["java.lang.", "org.broadinstitute.", "htsjdk."];
    let qualified = packages.iter().any(|package| class.starts_with(package));
    (qualified && !class.contains(' ')).then_some(class)
}

/// The run: `reads` already filtered and in coordinate order, `intervals` the traversal
/// intervals, and `reference` has their contigs. What `digest` makes of each
/// region's calls, on any thread, goes to `sink` in the regions' order as they are made, so that a
/// writer can take them without the run's calls ever being held together (#1452). Hom-ref sites
/// come as [`RefRecord::Sites`], for the GVCF block combiner to fold without building their
/// records.
#[allow(clippy::too_many_arguments)]
pub fn call_variants_to<T: Send>(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &HaplotypeCallerArguments,
    annotator: &AnnotatorEngine,
    resources: &VariantResources,
    reference: &SharedReference,
    random: &mut JavaRandom,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
    digest: &(dyn Fn(Vec<RefRecord>) -> T + Sync),
    sink: &mut dyn FnMut(T),
) -> Result<(), HaplotypeCallerError> {
    // `HaplotypeCallerGenotypingDebugger.initialize`, as the engine starts: its stream is never
    // closed, but writes through, so the file holds what was printed before any failure.
    let _genotyper_debug = arguments
        .genotyper_debug_output
        .clone()
        .map(GenotyperDebugFile::open);
    // `PDPairHMMLikelihoodCalculationEngine`, built with the engine, and its results file, opened
    // then with its header line and closed as the engine shuts down, after a failure too.
    let pd_engine = arguments
        .pdhmm
        .as_ref()
        .map(|_| {
            // Its own results file is `--pdhmm-results-file`, not the PairHMM's.
            gatk_engine::pair_hmm_likelihood_engine::PairHmmLikelihoodEngine::new(
                gatk_engine::pair_hmm_likelihood_engine::LikelihoodEngineArguments {
                    results_file: None,
                    ..arguments.likelihoods.clone()
                },
            )
        })
        .transpose()
        .map_err(|e| HaplotypeCallerError::new("IllegalArgumentException", format!("{e:?}")))?;
    let results_file = arguments
        .pdhmm
        .as_ref()
        .and_then(|pdhmm| pdhmm.results_file.clone());
    let results = results_file.as_ref().map(|_| {
        std::sync::Mutex::new(
            "# hap-bases\thap-pd-bases\tread-bases\tread-qual\tread-ins-qual\tread-del-qual\tgcp\texpected-result"
                .to_string(),
        )
    });
    let bamout = arguments.bamout.as_ref().map(|b| {
        std::sync::Mutex::new(crate::haplotype_bam_writer::HaplotypeBamWriter::new(
            b.kind, header, &b.tmp_dir,
        ))
    });
    // `createAlleleLikelihoodWriter`: the interval is parsed as the engine starts, and the file
    // created then, written as regions go.
    let alm = match &arguments.alm {
        Some((_, interval)) => Some(std::sync::Mutex::new(
            crate::allele_likelihood_writer::AlleleLikelihoodWriter::new(
                crate::allele_likelihood_writer::parse_simple_interval(interval.as_deref())
                    .map_err(|message| {
                        let (class, rest) = message.split_once(": ").expect("class: message");
                        leave_startup_files(arguments);
                        HaplotypeCallerError {
                            at_startup: true,
                            ..HaplotypeCallerError::new(class, rest.to_string())
                        }
                    })?,
            ),
        )),
        None => None,
    };
    let assembly_state = arguments
        .assembly_state_output
        .as_ref()
        .map(|_| std::sync::Mutex::new(String::new()));
    let region_out = arguments
        .assembly_region_out
        .as_ref()
        .map(|_| std::sync::Mutex::new(crate::hc_region::ASSEMBLY_REGION_OUT_HEADER.to_string()));
    let outcome = call_variants_into(
        reads,
        header,
        intervals,
        arguments,
        annotator,
        resources,
        reference,
        random,
        pd_engine.as_ref(),
        results.as_ref(),
        bamout.as_ref(),
        region_out.as_ref(),
        assembly_variants,
        alm.as_ref(),
        assembly_state.as_ref(),
        digest,
        sink,
    );
    if let (Some(path), Some(state)) = (&arguments.assembly_state_output, assembly_state) {
        std::fs::write(path, state.into_inner().expect("a sink"))
            .map_err(|e| HaplotypeCallerError::closing(e.to_string()))?;
    }
    if let (Some((path, _)), Some(alm)) = (&arguments.alm, alm) {
        std::fs::write(path, alm.into_inner().expect("a sink").text)
            .map_err(|e| HaplotypeCallerError::closing(e.to_string()))?;
    }
    if let (Some(path), Some(text)) = (&arguments.assembly_region_out, region_out) {
        std::fs::write(path, text.into_inner().expect("a sink"))
            .map_err(|e| HaplotypeCallerError::closing(e.to_string()))?;
    }
    // The writer closes with the engine, after a failure too.
    if let (Some(writer), Some(settings)) = (bamout, &arguments.bamout) {
        writer
            .into_inner()
            .expect("a sink")
            .close(settings)
            .map_err(HaplotypeCallerError::closing)?;
    }
    if let (Some(path), Some(text)) = (&results_file, &results) {
        std::fs::write(path, text.lock().expect("a sink").as_bytes())
            .map_err(|e| HaplotypeCallerError::closing(e.to_string()))?;
    }
    outcome
}

/// [`call_variants_to`]'s traversal, handing what is made of each region's calls to `sink` as it
/// goes.
#[allow(clippy::too_many_arguments)]
fn call_variants_into<T: Send>(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &HaplotypeCallerArguments,
    annotator: &AnnotatorEngine,
    resources: &VariantResources,
    reference: &SharedReference,
    random: &mut JavaRandom,
    pd_engine: Option<&gatk_engine::pair_hmm_likelihood_engine::PairHmmLikelihoodEngine>,
    pd_results: Option<&std::sync::Mutex<String>>,
    bamout: Option<&std::sync::Mutex<crate::haplotype_bam_writer::HaplotypeBamWriter>>,
    region_out: Option<&std::sync::Mutex<String>>,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
    alm: Option<&std::sync::Mutex<crate::allele_likelihood_writer::AlleleLikelihoodWriter>>,
    assembly_state: Option<&std::sync::Mutex<String>>,
    digest: &(dyn Fn(Vec<RefRecord>) -> T + Sync),
    sink: &mut dyn FnMut(T),
) -> Result<(), HaplotypeCallerError> {
    let header_samples = samples_from_header(header);
    let partition: Vec<Option<String>> = header_samples.iter().cloned().map(Some).collect();
    // `initializeSamples`: one sample named, and the activity profile then reads every sample's
    // reads as that one's (`splitContextBySampleName(assumedSingleSample, header)`).
    let samples = match &arguments.sample_name {
        Some(name) => vec![name.clone()],
        None => header_samples,
    };
    let mut evaluator = ActiveRegionEvaluator::new(arguments.is_active.clone(), samples.clone());
    evaluator.configure_from_caller(
        arguments.calling.assignment_method,
        arguments.use_posteriors_to_calculate_qual,
        arguments.calling.annotate_all_sites_with_pls,
    );
    let mut engine = genotyping_engine_for(arguments, arguments.calling.sample_ploidy);
    // `--ploidy-regions`: for each custom ploidy, an activity engine, a genotyping engine and the
    // genotyping arguments `copyWithNewPloidy` gives. That copy is a serialization round trip,
    // and `AssemblyBasedCallerArgumentCollection` is not `Serializable`: its fields come back at
    // their defaults. The genotyping engine then sees no reference-confidence mode (it keeps only
    // `<NON_REF>` of the alternates it cannot call), no DRAGstr parameters and an informative
    // read overlap margin of 2.
    let mut custom_evaluators = std::collections::BTreeMap::new();
    let mut custom_engines = std::collections::BTreeMap::new();
    let mut custom_genotyping = std::collections::BTreeMap::new();
    for region in &arguments.ploidy_regions {
        let ploidy = region.ploidy;
        if custom_engines.contains_key(&ploidy) {
            continue;
        }
        let mut custom = genotyping_engine_for(arguments, ploidy);
        custom.configuration.force_keep_all_alleles = false;
        custom_engines.insert(ploidy, custom);
        custom_genotyping.insert(
            ploidy,
            HcGenotypingArguments {
                sample_ploidy: ploidy,
                informative_read_overlap_margin: HcGenotypingArguments::default()
                    .informative_read_overlap_margin,
                dragstr: None,
                ..arguments.genotyping.clone()
            },
        );
        let mut local = ActiveRegionEvaluator::new(
            IsActiveArguments {
                sample_ploidy: ploidy,
                ..arguments.is_active.clone()
            },
            samples.clone(),
        );
        local.configure_from_caller(
            arguments.calling.assignment_method,
            arguments.use_posteriors_to_calculate_qual,
            arguments.calling.annotate_all_sites_with_pls,
        );
        custom_evaluators.insert(ploidy, local);
    }
    let mut assembler = assembler_from(
        &arguments.assembler,
        arguments.assembly.min_base_quality_score,
    )
    .map_err(|e| HaplotypeCallerError::new("IllegalArgumentException", format!("{e:?}")))?;
    // `--haplotype-debug-histogram-output`: kept as the assembler runs, printed as the engine shuts
    // down, after a failure too.
    if arguments.haplotype_histogram_output.is_some() {
        assembler.keep_debug_histograms();
    }
    let assembler = assembler;
    struct HistogramsOnShutdown<'a> {
        assembler: &'a gatk_engine::read_threading_assembler::ReadThreadingAssembler,
        path: Option<&'a std::path::Path>,
    }
    impl Drop for HistogramsOnShutdown<'_> {
        fn drop(&mut self) {
            if let (Some(path), Some(histograms)) = (self.path, self.assembler.debug_histograms()) {
                let _ = std::fs::write(path, histograms.report());
            }
        }
    }
    let _histograms = HistogramsOnShutdown {
        assembler: &assembler,
        path: arguments.haplotype_histogram_output.as_deref(),
    };
    // `filterStepLikelihoodCalculationEngine`.
    let stepwise_engine = arguments.stepwise_flow.as_ref().map(|flow| {
        crate::flow_likelihood_engine::ReadLikelihoodEngine::FlowBased(
            crate::flow_likelihood_engine::FlowLikelihoodEngine {
                arguments: flow.clone(),
                log10_global_read_mismapping_rate: arguments
                    .likelihoods
                    .log10_global_read_mismapping_rate,
                expected_error_rate_per_base: arguments.likelihoods.expected_error_rate_per_base,
                dynamic_disqualification: arguments.likelihoods.dynamic_disqualification,
                read_disqualification_scale: arguments.likelihoods.read_disqualification_scale,
                filter_poorly_modeled: true,
            },
        )
    });
    // `createLikelihoodCalculationEngine`.
    let likelihood_engine = crate::flow_likelihood_engine::ReadLikelihoodEngine::create(
        &arguments.likelihoods,
        &arguments.flow_engine,
        &arguments.flow_hmm,
    )
    .map_err(|(class, message)| HaplotypeCallerError::new(&class, message))?;
    let genotyping = arguments.genotyping.clone();

    // `buildRamps`: the off ramp is opened before the traversal and written when it ends.
    let off_ramp = arguments.off_ramp.as_ref().map(|(kind, _)| {
        std::sync::Mutex::new(crate::ramp_files::OffRamp::new(
            *kind,
            arguments.compression,
        ))
    });
    // The on ramp is read whole when the engine is built.
    let on_ramp = arguments
        .on_ramp
        .as_ref()
        .map(|(kind, path)| crate::ramp_files::OnRamp::open(*kind, path))
        .transpose()
        .map_err(|message| HaplotypeCallerError::new("RuntimeException", message))?;
    // `PositionalDownsampler` starts over at each new alignment start.
    let new_batch = |_: &BamRecord, previous: &BamRecord, next: &BamRecord| {
        (previous.reference_index, previous.alignment_start)
            != (next.reference_index, next.alignment_start)
    };
    // `createDownsampler()`: a `PositionalDownsampler` only above zero.
    let run = |reads: &[BamRecord], random: &mut JavaRandom| {
        if needs_downsampler(&arguments.region) {
            positional_downsample_with(
                reads,
                arguments.region.max_reads_per_alignment_start as usize,
                random,
                arguments.non_random_downsampling,
            )
        } else {
            (0..reads.len()).collect()
        }
    };
    let downsampler = Downsampler {
        new_batch: &new_batch,
        run: &run,
    };
    // What finalization makes for each read and nothing of this run reads is left out.
    let assembly = RegionAssemblyArguments {
        track_hardclipped_reads: arguments.pileup_detection.use_pileup_detection,
        record_softclip_span: !arguments.genotyping.ref_confidence.use_soft_clipped_bases
            || bamout.is_some()
            || off_ramp.is_some()
            || arguments.assembly.capture_assembly_failure_bam.is_some(),
        ..arguments.assembly.clone()
    };
    for group in group_intervals_by_contig(intervals) {
        let contig = group[0].contig.clone();
        let bases = (reference.contig(&contig)).ok_or_else(|| {
            HaplotypeCallerError::new(
                "UserException",
                format!("contig {contig} is not in the reference"),
            )
        })?;
        // One that cannot be read to its end is refused before anything is called.
        (bases.bases(bases.length(), bases.length()))
            .map_err(|message| HaplotypeCallerError::new("UserException", message))?;
        let detection = &arguments.pileup_detection;
        // `region.getAlignmentData()`: every locus walked and not behind the regions, and the
        // reads `isActive` gives `MZ`: every read of a non-empty pileup it examines. Both are kept
        // only with pileup detection.
        let track_pileups = detection.use_pileup_detection && arguments.track_pileups;
        let loci: std::cell::RefCell<Vec<crate::pileup_based_alleles::LocusSummary>> =
            Default::default();
        let without_reads: Vec<&SimpleInterval> = (arguments.shards_without_reads.iter())
            .filter(|shard| shard.contig == contig)
            .collect();
        let seen: std::cell::RefCell<crate::pileup_based_alleles::SeenReads> = Default::default();
        /// What a window's loci leave behind beside their activity.
        struct Looked {
            loci: Vec<crate::pileup_based_alleles::LocusSummary>,
            seen: crate::pileup_based_alleles::SeenReads,
            failure: Option<HaplotypeCallerError>,
        }
        // A locus a usable given record overlaps is active, before anything else.
        let forced = |contig: &str, position: i32| {
            (arguments.given_alleles.as_ref())
                .is_some_and(|alleles| alleles.forced_at(contig, position))
        };
        let activity = |state: &ActivityState| -> ActivityAnswer {
            let soft_clips = state.kind == ActivityType::HighQualitySoftClips;
            (state.prob, state.result_value.filter(|_| soft_clips))
        };
        // Only the activity looks at the pileups, and by one evaluator: no pileup is made.
        let by_read = arguments.ploidy_regions.is_empty()
            && without_reads.is_empty()
            && !detection.use_pileup_detection;
        let look = |window: Window| {
            let (mut evaluator, mut custom_evaluators) =
                (evaluator.clone(), custom_evaluators.clone());
            let mut looked = Looked {
                loci: Vec::new(),
                seen: Default::default(),
                failure: None,
            };
            let summary = |context: &AlignmentContext<'_>, score: f64, ref_base: u8| {
                crate::pileup_based_alleles::LocusSummary::new(
                    context,
                    score,
                    ref_base,
                    bases,
                    i32::from(arguments.assembly.min_base_quality_score),
                    detection,
                )
            };
            let reads = by_read.then(|| window.reads_as_piled_up(&partition, header));
            let answers = reads.flatten().and_then(|reads| {
                let mut answers = Vec::new();
                for interval in window.loci() {
                    // The walk below stops where a read is malformed, or tells what else fails.
                    let near = bases.bases(interval.start, interval.end).ok()?;
                    let states = evaluator.are_active(&reads, interval, &near).ok()?;
                    answers.extend((interval.start..).zip(states).map(|(position, state)| {
                        let answer = if forced(&interval.contig, position) {
                            (1.0, None)
                        } else {
                            state.as_ref().map_or((0.0, None), activity)
                        };
                        (state.is_some(), answer)
                    }));
                }
                Some(answers)
            });
            if let Some(answers) = answers {
                return (window.answered(answers), looked);
            }
            let mut base_at = bases.one_by_one();
            let walked = window.walk(&partition, header, &mut |locus, context| {
                let ref_base = base_at(locus.start);
                if forced(&locus.contig, locus.start) {
                    if track_pileups {
                        (looked.loci)
                            .extend(context.and_then(|context| summary(context, 0.0, ref_base)));
                    }
                    return (1.0, None);
                }
                let Some(context) = context.filter(|_| {
                    let after = without_reads.partition_point(|shard| shard.end < locus.start);
                    without_reads
                        .get(after)
                        .is_none_or(|shard| locus.start < shard.start)
                }) else {
                    return (0.0, None);
                };
                // `getLocalActiveGenotyper(ref)`: the activity engine of the locus's ploidy.
                let local = match ploidy_at(
                    &arguments.ploidy_regions,
                    &locus.contig,
                    locus.start,
                    locus.start,
                ) {
                    Some(ploidy) => custom_evaluators
                        .get_mut(&ploidy)
                        .expect("an evaluator per custom ploidy"),
                    None => &mut evaluator,
                };
                let state = local.is_active(context, ref_base, header);
                if detection.use_pileup_detection {
                    looked.seen.see(context);
                }
                if track_pileups {
                    let score = state.as_ref().map_or(0.0, |s| s.original_active_prob);
                    looked.loci.extend(summary(context, score, ref_base));
                }
                match state {
                    Ok(state) => activity(&state),
                    Err(error) => {
                        looked.failure.get_or_insert_with(|| {
                            HaplotypeCallerError::new("IllegalStateException", format!("{error:?}"))
                        });
                        (0.0, None)
                    }
                }
            });
            (walked, looked)
        };
        // An inactive region is read only for its reference model, its rows or its pileups.
        let needs_reads = |active: bool| {
            active
                || arguments.genotyping.emit_reference_confidence
                || region_out.is_some()
                || detection.use_pileup_detection
        };

        // `assembleReads`: a threshold of -1 is the largest maximal class of the read groups.
        let collapse_threshold = if arguments.flow_collapse_hmer_size
            == crate::haplotype_collapsing::DETERMINE_COLLAPSE_THRESHOLD
        {
            crate::haplotype_collapsing::determine_collapse_threshold(header)
                .map_err(|(class, message)| HaplotypeCallerError::new(class, message))?
        } else {
            arguments.flow_collapse_hmer_size
        };
        let trimmer = AssemblyRegionTrimmer::new(arguments.trimmer.clone(), bases.length())
            .map_err(|e| HaplotypeCallerError::new("IllegalArgumentException", format!("{e:?}")))?;
        let context = CallRegionContext {
            header,
            samples: &samples,
            contig_bases: bases,
            assembly: &assembly,
            assembler: &assembler,
            aligner: &SmithWatermanJavaAligner,
            trimmer: &trimmer,
            likelihood_engine: &likelihood_engine,
            stepwise_engine: stepwise_engine.as_ref(),
            genotyping: &genotyping,
            mapping_quality_threshold: arguments.mapping_quality_threshold,
            off_ramp: off_ramp.as_ref(),
            on_ramp: on_ramp.as_ref(),
            disable_optimizations: arguments.disable_optimizations,
            collapse: crate::hc_region::CollapseSettings {
                raw: arguments.flow_collapse_hmer_size,
                determined: collapse_threshold,
                partial: arguments.flow_collapse_partial_mode,
            },
            ramps_debug_post_assembler_on: arguments.ramps_debug_post_assembler_on,
            // Given with each region, but for RampedHaplotypeCallerEngine, which reads none.
            pileup: None,
            // RampedHaplotypeCallerEngine makes no PD haplotypes.
            bamout,
            keep_rg: arguments.keep_rg.as_deref(),
            just_determine_active_regions: arguments.just_determine_active_regions,
            dont_genotype: arguments.dont_genotype,
            assembly_variants,
            alm,
            assembly_state,
            given_alleles: arguments.given_alleles.as_ref(),
            pd: match (&arguments.pdhmm, pd_engine) {
                (Some(pdhmm), Some(engine)) if !genotyping.ramped_engine => {
                    Some(crate::hc_region::PdContext {
                        arguments: crate::pd_haplotypes::PdArguments {
                            use_determined_haplotypes: pdhmm.use_determined_haplotypes,
                            snp_adjacent_to_assembly_indel: detection
                                .snp_adjacent_to_assembly_indel,
                            debug: detection.debug_stdout,
                        },
                        gga_fallback: pdhmm.gga_fallback,
                        overlap_range: if pdhmm.overlap_optimization {
                            genotyping.informative_read_overlap_margin
                        } else {
                            -1
                        },
                        engine,
                        results: pd_results,
                    })
                }
                _ => None,
            },
        };
        // A region's preparation (trimming, assembly, likelihoods) runs on every core unless it
        // writes to a sink or a debug stream, which then keeps the regions' order on this thread.
        // Its genotyping, which draws from `random` and moves the engines' state, always does.
        let sequential = gatk_engine::genotyper_debug::is_enabled()
            || pd_results.is_some()
            || assembly_variants.is_some()
            || alm.is_some()
            || assembly_state.is_some()
            || off_ramp.is_some()
            || detection.debug_stdout
            || arguments.assembler.graph_output.is_some()
            || arguments.haplotype_histogram_output.is_some()
            || arguments.assembler.debug_graph_transformations
            || arguments.likelihoods.results_file.is_some()
            || arguments.assembly.capture_assembly_failure_bam.is_some()
            || arguments
                .genotyping
                .filter_alleles
                .as_ref()
                .is_some_and(|filter| filter.write_filtering_graphs);
        let threads = if sequential { 1 } else { threads() };
        // A region is genotyped on the thread that prepared it, unless its calls hang on those
        // before it; a bamout, the contamination's generator and an annotation's memory make them
        // all hang so.
        let ahead = threads > 1
            && bamout.is_none()
            && arguments.genotyping.contamination.is_none()
            && !annotator.remembers();
        let apart = engine.apart();
        let custom_apart: std::collections::BTreeMap<_, _> = (custom_engines.iter())
            .map(|(ploidy, engine)| (*ploidy, engine.apart()))
            .collect();
        let for_ploidy = |local: Option<usize>| CallRegionContext {
            genotyping: match local {
                Some(ploidy) => &custom_genotyping[&ploidy],
                None => &genotyping,
            },
            ..context.clone()
        };
        let padding = arguments.region.assembly_region_padding;
        let shards_of = |intervals: &[SimpleInterval]| {
            make_read_shards(intervals, padding, header)
                .expect("a padding validate() has already accepted")
        };
        let shards = if arguments.intervals_apart {
            group.chunks(1).flat_map(shards_of).collect()
        } else {
            shards_of(&group)
        };
        // With the intervals apart, the one the last region is in.
        let mut interval = 0;
        // How far the loci and the reads seen were last dropped.
        let mut forgotten = 0;
        // The walk stops before each draw the downsampler makes, until the regions the reference
        // calls before it are called: their `QD` draws come from the same generator.
        let mut walk = RegionWalk::new(reads, shards, &arguments.region, header, downsampler, true);
        call_regions(
            &mut walk,
            threads,
            random,
            Stages {
                look,
                take_back: |walk: &mut RegionWalk<'_, '_>, walked, looked: Looked| {
                    if let Some(failure) = looked.failure {
                        return Err(failure);
                    }
                    loci.borrow_mut().extend(looked.loci);
                    seen.borrow_mut().append(looked.seen);
                    Ok(walk.take_back(walked, &mut |_, answer| answer)?)
                },
                next: |walk: &mut RegionWalk<'_, '_>| {
                    let mut traversed = match walk.next_region(&needs_reads)? {
                        Ok(traversed) => traversed,
                        Err(error) => return Some(Err(HaplotypeCallerError::from(error))),
                    };
                    // A thread fills it, unless its reads are looked at here.
                    if detection.use_pileup_detection
                        || region_out.is_some()
                        || arguments.sample_name.is_some()
                    {
                        if let Err(error) = traversed.fill(header) {
                            return Some(Err(WalkerError::from(error).into()));
                        }
                    }
                    let region = &mut traversed.region;
                    let span = region.span().clone();
                    let mut region_loci = None;
                    if detection.use_pileup_detection {
                        let (mut loci, mut seen) = (loci.borrow_mut(), seen.borrow_mut());
                        crate::pileup_based_alleles::tag_mismatch_percentage(region, &seen, bases);
                        region_loci = (!genotyping.ramped_engine).then(|| {
                            crate::pileup_based_alleles::region_loci(&loci, region).to_vec()
                        });
                        // The next region starts after this one, its reads up to a padding before.
                        if span.end - forgotten >= WINDOW {
                            let done = loci.partition_point(|locus| locus.position <= span.end);
                            loci.drain(..done);
                            seen.forget_before(span.end - padding);
                            forgotten = span.end;
                        }
                    }
                    // Written when the region's turn comes.
                    let rows = region_out.map(|_| crate::hc_region::assembly_region_rows(region));
                    // `removeReadsFromAllSamplesExcept`.
                    if let Some(name) = &arguments.sample_name {
                        region.retain_reads(|read| {
                            gatk_engine::read_pileup::sample_name(read, header).as_deref()
                                == Some(name)
                        });
                    }
                    // `getLocalGenotypingEngine(region)`: the engine, and the arguments, of the span's
                    // ploidy.
                    let local = ploidy_at(
                        &arguments.ploidy_regions,
                        &span.contig,
                        span.start,
                        span.end,
                    );
                    let mut first = false;
                    while arguments.intervals_apart && group[interval].end < span.start {
                        (interval, first) = (interval + 1, true);
                    }
                    // Only an active region's calls ask for features.
                    let records = (region.is_active())
                        .then(|| resources.of(region.padded_span()))
                        .flatten();
                    Some(Ok((traversed, region_loci, local, records, (rows, first))))
                },
                prepare: |(mut traversed, region_loci, local, records, rows): (
                    TraversedRegion,
                    Option<Vec<_>>,
                    _,
                    Option<RegionResources>,
                    _,
                )| {
                    let context = CallRegionContext {
                        pileup: region_loci.as_deref().map(|loci| (detection, loci)),
                        ..for_ploidy(local)
                    };
                    let filled = traversed.fill(header).map_err(WalkerError::from);
                    let prepared = filled.map_err(HaplotypeCallerError::from).and_then(|()| {
                        let prepared =
                            prepare_region(traversed.region, &context).map_err(region_failure)?;
                        let prepared = if ahead {
                            let engine = match local {
                                Some(ploidy) => &custom_apart[&ploidy],
                                None => &apart,
                            };
                            genotype_ahead(prepared, &context, engine, annotator, records.as_ref())
                                .map_err(region_failure)?
                        } else {
                            Ahead::InTurn(prepared)
                        };
                        Ok(match prepared {
                            Ahead::Called(calls, next) => {
                                Called::Digested(digest(calls), Some(next))
                            }
                            Ahead::InTurn(Prepared::Done(calls)) => {
                                Called::Digested(digest(calls), None)
                            }
                            Ahead::InTurn(prepared) => Called::InTurn(prepared),
                        })
                    });
                    (prepared, local, records, rows)
                },
                finish: |(prepared, local, records, (rows, first)): (
                    Result<_, HaplotypeCallerError>,
                    _,
                    _,
                    (Option<String>, bool),
                ),
                         random: &mut JavaRandom| {
                    if let (Some(out), Some(rows)) = (region_out, rows) {
                        out.lock().expect("a sink").push_str(&rows);
                    }
                    if first {
                        // Another shard's engine: it has emitted no deletion.
                        engine = engine.apart();
                        custom_engines.values_mut().for_each(|e| *e = e.apart());
                    }
                    let local_engine = match local {
                        Some(ploidy) => custom_engines
                            .get_mut(&ploidy)
                            .expect("an engine per custom ploidy"),
                        None => &mut engine,
                    };
                    sink(match prepared? {
                        Called::Digested(made, next) => {
                            if let Some(next) = next {
                                local_engine.follow(*next);
                            }
                            made
                        }
                        Called::InTurn(prepared) => digest(
                            genotype_region(
                                prepared,
                                &for_ploidy(local),
                                local_engine,
                                Some(CallAnnotator {
                                    engine: annotator,
                                    resources: match &records {
                                        Some(records) => Features::Read(records),
                                        None => Features::InTurn(resources),
                                    },
                                    random,
                                }),
                            )
                            .map_err(region_failure)?,
                        ),
                    });
                    if let Some(records) = &records {
                        resources.follow(records);
                    }
                    Ok(())
                },
            },
        )?;
    }
    // `tearRamps`: the zip is written as the engine shuts down.
    if let (Some(ramp), Some((_, path))) = (&off_ramp, &arguments.off_ramp) {
        ramp.lock()
            .expect("a sink")
            .write(path)
            .map_err(|message| HaplotypeCallerError::new("GATKException", message))?;
    }
    Ok(())
}

/// A region as a thread leaves it.
enum Called<T> {
    /// What was made of its calls, and the engine they left if they were genotyped there.
    Digested(T, Option<Box<GenotypingEngine>>),
    InTurn(Prepared),
}

/// A region's failure as the reference reports it.
fn region_failure(error: RegionAssemblyError) -> HaplotypeCallerError {
    match error {
        RegionAssemblyError::NoVariationPresent => HaplotypeCallerError::new(
            "java.lang.IllegalStateException",
            "There is no variation present.".to_string(),
        ),
        // A message the reference's own exception names, as `class: message`.
        RegionAssemblyError::Calling(message) if thrown_class(&message).is_some() => {
            let class = thrown_class(&message).expect("just matched");
            HaplotypeCallerError::new(class, message[class.len() + 2..].to_string())
        }
        other => HaplotypeCallerError::new("GATKException", format!("{other:?}")),
    }
}

/// `IUPACReadTransformer(true)`, HaplotypeCaller's pre-filter transformer: every IUPAC ambiguity
/// code (and a lower-case `n`) becomes `N`, the four bases in either case are kept, and anything
/// else is `BaseUtils.convertIUPACtoN`'s strict refusal, which prints the base as the signed byte
/// Java concatenates.
pub fn iupac_to_n(read: &mut BamRecord) -> Result<(), String> {
    // Nearly every read holds these five alone; without a way out of it, the loop is a vector one.
    let plain = (read.read_bases.iter()).fold(true, |plain, &base| {
        plain & ((base == b'A') | (base == b'C') | (base == b'G') | (base == b'T') | (base == b'N'))
    });
    if plain {
        return Ok(());
    }
    for base in read.read_bases.iter_mut() {
        match IUPAC_CLASS[usize::from(*base)] {
            IUPAC_KEPT => {}
            IUPAC_TO_N => *base = b'N',
            _ => {
                return Err(format!(
                    "Bad input: We encountered a non-standard non-IUPAC base in the provided \
                     input sequence: '{}'",
                    *base as i8
                ))
            }
        }
    }
    Ok(())
}

const IUPAC_KEPT: u8 = 0;
const IUPAC_TO_N: u8 = 1;

/// [`iupac_to_n`]'s verdict on each byte: kept, made `N`, or refused.
const IUPAC_CLASS: [u8; 256] = {
    let mut table = [2u8; 256];
    let kept = b"ACGTacgt";
    let mut i = 0;
    while i < kept.len() {
        table[kept[i] as usize] = IUPAC_KEPT;
        i += 1;
    }
    let to_n = b"NnRrYyMmKkWwSsBbDdHhVv";
    let mut i = 0;
    while i < to_n.len() {
        table[to_n[i] as usize] = IUPAC_TO_N;
        i += 1;
    }
    table
};

/// The `--debug-genotyper-output` file, written with what was printed when the run ends.
struct GenotyperDebugFile(std::path::PathBuf);

impl GenotyperDebugFile {
    fn open(path: std::path::PathBuf) -> GenotyperDebugFile {
        gatk_engine::genotyper_debug::initialize();
        GenotyperDebugFile(path)
    }
}

impl Drop for GenotyperDebugFile {
    fn drop(&mut self) {
        let text = gatk_engine::genotyper_debug::take().unwrap_or_default();
        // The reference opens the file as the engine starts and reports nothing after.
        let _ = std::fs::write(&self.0, text);
    }
}

/// One `--ploidy-regions` interval (`SimpleCount`): 1-based, inclusive.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PloidyRegion {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub ploidy: usize,
}

/// `getPloidyToUseAtThisSite`: the largest ploidy of the intervals overlapping the span, `None`
/// for the default.
pub fn ploidy_at(regions: &[PloidyRegion], contig: &str, start: i32, end: i32) -> Option<usize> {
    regions
        .iter()
        .filter(|r| r.contig == contig && r.start <= end && start <= r.end)
        .map(|r| r.ploidy)
        .max()
}

/// The genotyping engine `HaplotypeCallerGenotypingEngine` builds over the caller's arguments at
/// a ploidy: its calculator and Hardy-Weinberg priors (without DRAGstr, read only by
/// `USE_POSTERIOR_PROBABILITIES`).
fn genotyping_engine_for(arguments: &HaplotypeCallerArguments, ploidy: usize) -> GenotypingEngine {
    let priors = Priors {
        sample_ploidy: ploidy,
        ..arguments.priors
    };
    let mut engine = GenotypingEngine::new(
        crate::genotyping_engine::Configuration {
            sample_ploidy: ploidy,
            ..arguments.calling
        },
        AlleleFrequencyCalculator::make_calculator(&priors),
    );
    engine.set_genotype_priors(GenotypePriors::assuming_hw(
        jmath::math::log10(arguments.priors.snp_heterozygosity),
        jmath::math::log10(arguments.priors.indel_heterozygosity),
    ));
    engine.set_use_posteriors_to_calculate_qual(arguments.use_posteriors_to_calculate_qual);
    engine
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_byte_is_kept_made_n_or_refused_as_the_reference_does() {
        for byte in 0..=255u8 {
            let expected = match byte {
                b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' => Ok(byte),
                b'N' | b'n' | b'R' | b'r' | b'Y' | b'y' | b'M' | b'm' | b'K' | b'k' | b'W'
                | b'w' | b'S' | b's' | b'B' | b'b' | b'D' | b'd' | b'H' | b'h' | b'V' | b'v' => {
                    Ok(b'N')
                }
                _ => Err(byte as i8),
            };
            let mut read = BamRecord {
                read_bases: vec![b'A', byte],
                ..BamRecord::default()
            };
            let got = iupac_to_n(&mut read).map(|()| read.read_bases[1]);
            match expected {
                Ok(base) => assert_eq!(got, Ok(base), "byte {byte}"),
                Err(signed) => assert!(got.unwrap_err().ends_with(&format!("'{signed}'"))),
            }
        }
    }
}
