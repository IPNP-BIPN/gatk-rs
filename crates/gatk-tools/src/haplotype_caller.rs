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
use gatk_engine::assembly_region_iterator::{group_intervals_by_contig, AssemblyRegionArgs};
use gatk_engine::assembly_region_trimmer::{AssemblyRegionTrimmer, TrimmerArguments};
use gatk_engine::assembly_region_walker::{
    needs_downsampler, traverse_with_pileups, Downsampler, WalkerReads,
};
use gatk_engine::downsampling::{indices_in, positional_downsample_refs};
use gatk_engine::interval::SimpleInterval;
use gatk_engine::java_random::JavaRandom;
use gatk_engine::pair_hmm_likelihood_engine::LikelihoodEngineArguments;
use gatk_engine::smith_waterman::SmithWatermanJavaAligner;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::variant::VariantContext;

use crate::genotyping_engine::{Configuration, GenotypePriors, GenotypingEngine};
use crate::haplotype_caller_engine::{ActiveRegionEvaluator, ActivityType, IsActiveArguments};
use crate::hc_genotyping::{CallAnnotator, HcGenotypingArguments};
use crate::hc_region::{
    assembler_from, genotype_region, prepare_region, AssemblerArguments, CallRegionContext,
    RegionAssemblyArguments, RegionAssemblyError,
};
use crate::variant_annotator_engine::Engine as AnnotatorEngine;

/// Everything the command line decides for one run.
#[derive(Debug, Clone)]
pub struct HaplotypeCallerArguments {
    pub region: AssemblyRegionArgs,
    pub is_active: IsActiveArguments,
    /// `--ploidy-regions`: each interval with the ploidy its name gives.
    pub ploidy_regions: Vec<PloidyRegion>,
    /// `PileupDetectionArgumentCollection`.
    pub pileup_detection: crate::pileup_based_alleles::PileupDetectionArguments,
    /// `--use-pdhmm` and its switches.
    pub pdhmm: Option<PdhmmArguments>,
    /// `--alleles`' records, and `--force-call-filtered-alleles`.
    pub given_alleles: Option<(Vec<htsjdk_vcf::variant::VariantContext>, bool)>,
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

/// What a run refuses, with the Java class it would be thrown as.
#[derive(Debug, Clone, PartialEq)]
pub struct HaplotypeCallerError {
    pub class: String,
    pub message: String,
    /// The calls of the regions before the failing one. The reference has already handed them to
    /// its writer, and closes it in a `finally`, so an error the writer raises over them is the
    /// one the run reports.
    pub calls_before: Vec<VariantContext>,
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
            calls_before: Vec::new(),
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
}

/// `HaplotypeBAMWriter.close()`: the BAM, its index (the output's extension replaced by `.bai`)
/// and its MD5.
pub fn close_bamout(
    writer: crate::haplotype_bam_writer::HaplotypeBamWriter,
    arguments: &BamoutArguments,
) -> Result<(), String> {
    let (bam, bai) = writer.finish(arguments.create_index, arguments.level, arguments.deflater)?;
    std::fs::write(&arguments.path, &bam).map_err(|e| e.to_string())?;
    if let Some(bai) = bai {
        std::fs::write(arguments.path.with_extension("bai"), bai).map_err(|e| e.to_string())?;
    }
    if arguments.create_md5 {
        let mut digest = arguments.path.clone().into_os_string();
        digest.push(".md5");
        std::fs::write(digest, crate::gather_bam_files::md5_file(&bam))
            .map_err(|e| e.to_string())?;
    }
    Ok(())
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

/// The fully qualified class a `class: message` names, `java.lang.` or GATK's own.
fn thrown_class(message: &str) -> Option<&str> {
    let (class, _) = message.split_once(": ")?;
    let qualified = class.starts_with("java.lang.") || class.starts_with("org.broadinstitute.");
    (qualified && !class.contains(' ')).then_some(class)
}

/// The run: `reads` already filtered and in coordinate order, `intervals` the traversal
/// intervals, and `contig_bases` a contig's whole sequence by name.
#[allow(clippy::too_many_arguments)]
pub fn call_variants(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &HaplotypeCallerArguments,
    annotator: &AnnotatorEngine,
    contig_bases: &mut dyn FnMut(&str) -> Result<Vec<u8>, String>,
    random: &mut JavaRandom,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
) -> Result<Vec<VariantContext>, HaplotypeCallerError> {
    let mut calls = Vec::new();
    let outcome = call_variants_to(
        reads,
        header,
        intervals,
        arguments,
        annotator,
        contig_bases,
        random,
        assembly_variants,
        &mut |region_calls| {
            calls.extend(
                region_calls
                    .into_iter()
                    .map(crate::reference_confidence_model::RefRecord::into_variant_context),
            )
        },
    );
    match outcome {
        Ok(()) => Ok(calls),
        Err(mut error) => {
            if !error.closing {
                error.calls_before = calls;
            }
            Err(error)
        }
    }
}

/// [`call_variants`], handing each region's calls to `sink` as they are made, so that a writer
/// can take them without the run's calls ever being held together (#1452). The error's
/// `calls_before` is empty: the sink has had them.
#[allow(clippy::too_many_arguments)]
pub fn call_variants_to(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &HaplotypeCallerArguments,
    annotator: &AnnotatorEngine,
    contig_bases: &mut dyn FnMut(&str) -> Result<Vec<u8>, String>,
    random: &mut JavaRandom,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
    sink: &mut dyn FnMut(Vec<crate::reference_confidence_model::RefRecord>),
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
            b.kind, header,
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
        contig_bases,
        random,
        pd_engine.as_ref(),
        results.as_ref(),
        bamout.as_ref(),
        region_out.as_ref(),
        assembly_variants,
        alm.as_ref(),
        assembly_state.as_ref(),
        sink,
    );
    // Failing as the engine is built: `leave_startup_files` has left what the reference leaves.
    if matches!(&outcome, Err(error) if error.at_startup) {
        return outcome;
    }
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
        close_bamout(writer.into_inner().expect("a sink"), settings)
            .map_err(HaplotypeCallerError::closing)?;
    }
    if let (Some(path), Some(text)) = (&results_file, &results) {
        std::fs::write(path, text.lock().expect("a sink").as_bytes())
            .map_err(|e| HaplotypeCallerError::closing(e.to_string()))?;
    }
    outcome
}

/// [`call_variants_to`]'s traversal, handing each region's calls to `calls` as it goes.
#[allow(clippy::too_many_arguments)]
fn call_variants_into(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &HaplotypeCallerArguments,
    annotator: &AnnotatorEngine,
    contig_bases: &mut dyn FnMut(&str) -> Result<Vec<u8>, String>,
    random: &mut JavaRandom,
    pd_engine: Option<&gatk_engine::pair_hmm_likelihood_engine::PairHmmLikelihoodEngine>,
    pd_results: Option<&std::sync::Mutex<String>>,
    bamout: Option<&std::sync::Mutex<crate::haplotype_bam_writer::HaplotypeBamWriter>>,
    region_out: Option<&std::sync::Mutex<String>>,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
    alm: Option<&std::sync::Mutex<crate::allele_likelihood_writer::AlleleLikelihoodWriter>>,
    assembly_state: Option<&std::sync::Mutex<String>>,
    calls: &mut dyn FnMut(Vec<crate::reference_confidence_model::RefRecord>),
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
    .map_err(|e| match e {
        // The constructor's exception, as the engine starts: after the allele-likelihood writer
        // has created its file, before the VCF writer exists.
        gatk_engine::read_threading_assembler::AssemblerError::Thrown(message) => {
            let (class, rest) = message.split_once(": ").expect("class: message");
            leave_startup_files(arguments);
            if let Some((path, _)) = &arguments.alm {
                let _ = std::fs::write(path, "");
            }
            HaplotypeCallerError {
                at_startup: true,
                ..HaplotypeCallerError::new(class, rest.to_string())
            }
        }
        e => HaplotypeCallerError::new("IllegalArgumentException", format!("{e:?}")),
    })?;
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
            let kept = positional_downsample_refs(
                reads,
                arguments.region.max_reads_per_alignment_start as usize,
                random,
                arguments.non_random_downsampling,
            );
            indices_in(reads, &kept)
        } else {
            (0..reads.len()).collect()
        }
    };
    let downsampler = Downsampler {
        new_batch: &new_batch,
        run: &run,
    };
    // `tearRamps` runs from `closeTool` after a failure too, so the zip then holds what was added
    // before it.
    struct RampOnShutdown<'a>(
        Option<(
            &'a std::sync::Mutex<crate::ramp_files::OffRamp>,
            &'a std::path::Path,
        )>,
    );
    impl Drop for RampOnShutdown<'_> {
        fn drop(&mut self) {
            // A sink poisoned by a panic is skipped: the panic is the failure reported.
            if let Some((Ok(ramp), path)) = self.0.map(|(ramp, path)| (ramp.lock(), path)) {
                let _ = ramp.write(path);
            }
        }
    }
    let mut ramp_on_shutdown = RampOnShutdown(
        off_ramp
            .as_ref()
            .zip(arguments.off_ramp.as_ref().map(|(_, path)| path.as_path())),
    );
    for group in group_intervals_by_contig(intervals) {
        let contig = group[0].contig.clone();
        let bases = contig_bases(&contig)
            .map_err(|message| HaplotypeCallerError::new("UserException", message))?;
        let mut failure: Option<HaplotypeCallerError> = None;
        // `region.getAlignmentData()`: every locus walked, kept only with pileup detection.
        let detection = &arguments.pileup_detection;
        let mut loci: Vec<crate::pileup_based_alleles::LocusSummary> = Vec::new();
        // The reads `isActive` gives `MZ`: every read of a non-empty pileup it examines.
        let mut seen: std::collections::HashSet<crate::pileup_based_alleles::ReadKey> =
            std::collections::HashSet::new();
        let regions = traverse_with_pileups(
            reads,
            &group,
            &partition,
            &arguments.region,
            header,
            downsampler,
            random,
            &mut |locus, context| {
                let ref_base = bases[locus.start as usize - 1];
                // A locus a usable given record overlaps is active, before anything else.
                if let Some((records, force_call_filtered)) = &arguments.given_alleles {
                    if crate::given_alleles::forced_at(
                        records,
                        &locus.contig,
                        locus.start,
                        *force_call_filtered,
                    ) {
                        if detection.use_pileup_detection {
                            let summary = match context {
                                Some(context) => crate::pileup_based_alleles::LocusSummary::new(
                                    context,
                                    0.0,
                                    ref_base,
                                    &bases,
                                    i32::from(arguments.assembly.min_base_quality_score),
                                    detection,
                                ),
                                None => crate::pileup_based_alleles::LocusSummary::empty(
                                    &locus.contig,
                                    locus.start,
                                    0.0,
                                    ref_base,
                                ),
                            };
                            loci.push(summary);
                        }
                        return (1.0, None);
                    }
                }
                let Some(context) = context else {
                    if detection.use_pileup_detection {
                        loci.push(crate::pileup_based_alleles::LocusSummary::empty(
                            &locus.contig,
                            locus.start,
                            0.0,
                            ref_base,
                        ));
                    }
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
                    for element in &context.pileup.elements {
                        seen.insert(crate::pileup_based_alleles::read_key(element.read));
                    }
                    let score = state.as_ref().map_or(0.0, |s| s.original_active_prob);
                    loci.push(crate::pileup_based_alleles::LocusSummary::new(
                        context,
                        score,
                        ref_base,
                        &bases,
                        i32::from(arguments.assembly.min_base_quality_score),
                        detection,
                    ));
                }
                match state {
                    Ok(state) => (
                        state.prob,
                        (state.kind == ActivityType::HighQualitySoftClips)
                            .then_some(state.result_value)
                            .flatten(),
                    ),
                    Err(error) => {
                        failure.get_or_insert(match error {
                            // `isActive`'s genotyper (two samples or more) throws as it is:
                            // `assumingHW`'s snp-het, the `Dirichlet`'s negative pseudocount.
                            crate::genotyping_engine::EngineError::Runtime { class, message } => {
                                HaplotypeCallerError::new(
                                    &crate::hc_region::qualified_class(&class),
                                    message,
                                )
                            }
                            other => HaplotypeCallerError::new(
                                "IllegalStateException",
                                format!("{other:?}"),
                            ),
                        });
                        (0.0, None)
                    }
                }
            },
            // An inactive region is read only for its reference model, its rows or its pileups.
            &|active| {
                active
                    || arguments.genotyping.emit_reference_confidence
                    || region_out.is_some()
                    || detection.use_pileup_detection
            },
        )
        .map_err(|error| HaplotypeCallerError::new(error.class(), error.message()))?;
        if let Some(failure) = failure {
            return Err(failure);
        }

        // `assembleReads`: a threshold of -1 is the largest maximal class of the read groups.
        let collapse_threshold = if arguments.flow_collapse_hmer_size
            == crate::haplotype_collapsing::DETERMINE_COLLAPSE_THRESHOLD
        {
            crate::haplotype_collapsing::determine_collapse_threshold(header)
                .map_err(|(class, message)| HaplotypeCallerError::new(class, message))?
        } else {
            arguments.flow_collapse_hmer_size
        };
        let trimmer = AssemblyRegionTrimmer::new(arguments.trimmer.clone(), bases.len() as i32)
            .map_err(|e| HaplotypeCallerError::new("IllegalArgumentException", format!("{e:?}")))?;
        let context = CallRegionContext {
            header,
            samples: &samples,
            contig_bases: &bases,
            assembly: &arguments.assembly,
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
            // RampedHaplotypeCallerEngine reads no pileup events.
            pileup: (detection.use_pileup_detection && !genotyping.ramped_engine)
                .then_some((detection, loci.as_slice())),
            // RampedHaplotypeCallerEngine makes no PD haplotypes.
            bamout,
            keep_rg: arguments.keep_rg.as_deref(),
            just_determine_active_regions: arguments.just_determine_active_regions,
            dont_genotype: arguments.dont_genotype,
            assembly_variants,
            alm,
            assembly_state,
            given_alleles: arguments
                .given_alleles
                .as_ref()
                .map(|(records, force)| (records.as_slice(), *force)),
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
            || arguments.assembler.debug_graph_transformations;
        let threads = if sequential {
            1
        } else {
            crate::in_order::threads()
        };
        let items = regions.into_iter().flatten().map(|traversed| {
            let mut traversed = traversed
                .map_err(|error| HaplotypeCallerError::new(error.class(), error.message()))?;
            if detection.use_pileup_detection {
                crate::pileup_based_alleles::tag_mismatch_percentage(
                    &mut traversed.region,
                    &seen,
                    &bases,
                );
            }
            // Written when the region's turn comes.
            let rows =
                region_out.map(|_| crate::hc_region::assembly_region_rows(&traversed.region));
            // `removeReadsFromAllSamplesExcept`.
            if let Some(name) = &arguments.sample_name {
                traversed.region.retain_reads(|read| {
                    gatk_engine::read_pileup::sample_name(read, header).as_deref() == Some(name)
                });
            }
            // `getLocalGenotypingEngine(region)`: the engine, and the arguments, of the span's
            // ploidy.
            let span = traversed.region.span().clone();
            let local = ploidy_at(
                &arguments.ploidy_regions,
                &span.contig,
                span.start,
                span.end,
            );
            Ok((traversed.region, local, rows))
        });
        let for_ploidy = |local: Option<usize>| CallRegionContext {
            genotyping: match local {
                Some(ploidy) => &custom_genotyping[&ploidy],
                None => &genotyping,
            },
            ..context.clone()
        };
        crate::in_order::map_in_order(
            items,
            threads,
            |(region, local, rows)| (prepare_region(region, &for_ploidy(local)), local, rows),
            |(prepared, local, rows)| {
                if let (Some(out), Some(rows)) = (region_out, rows) {
                    out.lock().expect("a sink").push_str(&rows);
                }
                let local_engine = match local {
                    Some(ploidy) => custom_engines
                        .get_mut(&ploidy)
                        .expect("an engine per custom ploidy"),
                    None => &mut engine,
                };
                let region_calls = prepared
                    .and_then(|prepared| {
                        genotype_region(
                            prepared,
                            &for_ploidy(local),
                            local_engine,
                            Some(CallAnnotator {
                                engine: annotator,
                                random: &mut *random,
                            }),
                        )
                    })
                    .map_err(region_failure)?;
                calls(region_calls);
                Ok(())
            },
        )?;
    }
    // `tearRamps`: the zip is written as the engine shuts down.
    if let Some((ramp, path)) = ramp_on_shutdown.0.take() {
        ramp.lock()
            .expect("a sink")
            .write(path)
            .map_err(|message| HaplotypeCallerError::new("GATKException", message))?;
    }
    Ok(())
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
        gatk_engine::natural_log_utils::java_math_log10(arguments.priors.snp_heterozygosity),
        gatk_engine::natural_log_utils::java_math_log10(arguments.priors.indel_heterozygosity),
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
