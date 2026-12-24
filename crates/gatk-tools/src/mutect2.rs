//! Ported from `org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2Engine` (`isActive`,
//! `callRegion`) and `SomaticGenotypingEngine.callMutations` (GATK 4.6.2.0): Mutect2 from filtered
//! reads to somatic calls.
//!
//! The traversal is HaplotypeCaller's with `MutectDownsampler` in place of the positional one. A
//! locus is active when the tumor's likeliest alternate (a base, another substitution, or any
//! indel, the indels' qualities set by their length) has log odds of a somatic allele fraction
//! against error at least `--initial-tumor-lod`, unless a normal carries the same alternate in
//! more than three tenths of its reads with a quality sum above 100.
//!
//! A region is assembled (overlapping mates' base and indel qualities capped at half the PCR
//! qualities, unmarked duplicates of distant pairs dropped, adaptive pruning), trimmed, and its
//! reads' likelihoods taken in natural log and grouped into fragments. At each event start the
//! fragments are marginalized onto the merged alleles; an alternate is emitted when the tumor's
//! log odds (the Dirichlet evidence with and without it) clear `--tumor-lod-to-emit`, and
//! genotyped when a normal's diploid log odds clear `--normal-lod` as well. Each tumor genotype
//! carries every emitted allele and the posterior-mean allele fractions; a normal's is hom-ref.
//! The calls are trimmed, annotated with Mutect2's annotations over the read and fragment
//! matrices, phased, and given `ECNT` (the somatic events in the region) and `ECNTH` (those on the
//! best-supported haplotype carrying each alternate).
//!
//! In reference-confidence mode the activity and emission thresholds are minus infinity, every call
//! carries `<NON_REF>`, and each region is reported base by base by the somatic reference model
//! ([`crate::reference_confidence_model`]): its flanks and any region without a call entirely so.
//!
//! Not ported here: `--alleles`, `--germline-resource`,
//! `--panel-of-normals`, `--f1r2-tar-gz`, the bamout, a germline-sites fraction above zero (whose
//! generator is unseeded) and the Permutect datasets, all refused by the
//! command line.

use std::collections::HashMap;

use gatk_engine::alignment_state::MalformedRead;
use gatk_engine::alignment_utils::{normalize_alleles, IndexRange};
use gatk_engine::allele_likelihoods::AlleleLikelihoods;
use gatk_engine::allele_mapping::{
    create_allele_mapper, make_merged_variant_context, variants_from_active_haplotypes,
};
use gatk_engine::assembly_based_caller_utils::{
    clean_overlapping_read_pairs_with_indels, finalize_region, FinalizeArguments,
};
use gatk_engine::assembly_region::AssemblyRegion;
use gatk_engine::assembly_region_iterator::{
    group_intervals_by_contig, AssemblyRegionArgs, TraversedRegion,
};
use gatk_engine::assembly_region_trimmer::{AssemblyRegionTrimmer, TrimmerArguments};
use gatk_engine::assembly_region_walker::{
    make_read_shards, Downsampler, RegionWalk, WalkerError, WalkerReads, Window, WINDOW,
};
use gatk_engine::downsampling::mutect_downsample;
use gatk_engine::event_map::{build_event_maps_for_haplotypes, event_start_positions, Event};
use gatk_engine::fragment::Fragment;
use gatk_engine::haplotype::Haplotype;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::java_random::JavaRandom;
use gatk_engine::locus_iterator::{pieces_of, AlignmentContext, Piece};
use gatk_engine::mutect_engine::log_likelihood_ratio;
use gatk_engine::natural_log_utils::{log_sum_exp, normalize_from_log_to_linear_space, posteriors};
use gatk_engine::pair_hmm_likelihood_engine::LikelihoodEngineArguments;
use gatk_engine::pileup::PileupElement;
use gatk_engine::read_pileup::sample_name;
use gatk_engine::read_realignment::realign_reads_to_their_best_haplotype;
use gatk_engine::read_threading_assembler::ReadThreadingAssembler;
use gatk_engine::reference::{ContigBases, SharedReference};
use gatk_engine::smith_waterman::SmithWatermanJavaAligner;
use gatk_engine::somatic_likelihoods::{
    allele_fractions_posterior, effective_log_multinomial_weights, log_dirichlet_normalization,
};
use gatk_engine::{read, read_utils};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::variant::{Genotype, Value, VariantContext};

use crate::genotyping_engine::EngineError;
use crate::hc_genotyping::phase_calls;
use crate::hc_region::{
    assemble_reads, assembler_from, AssemblerArguments, RegionAssemblyArguments,
};
use crate::in_order::{call_regions, threads, Stages};
use crate::reference_confidence_model::calculate_somatic_ref_confidence;
use crate::variant_annotator_engine::{Engine as AnnotatorEngine, Site};

/// `Mutect2Engine.MAX_ALT_FRACTION_IN_NORMAL`.
const MAX_ALT_FRACTION_IN_NORMAL: f64 = 0.3;
/// `MAX_NORMAL_QUAL_SUM`.
const MAX_NORMAL_QUAL_SUM: i64 = 100;
/// `MINIMUM_BASE_QUALITY`, for active region determination.
const MINIMUM_BASE_QUALITY: u8 = 6;
/// `INDEL_START_QUAL` and `INDEL_CONTINUATION_QUAL`.
const INDEL_START_QUAL: i32 = 30;
const INDEL_CONTINUATION_QUAL: i32 = 10;
/// `HUGE_FRAGMENT_LENGTH`.
const HUGE_FRAGMENT_LENGTH: i32 = 1_000_000;
/// `AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING`.
const MINIMUM_READ_LENGTH_AFTER_TRIMMING: usize = 10;
/// `QualityUtils.MAX_QUAL`.
const MAX_QUAL: f64 = 93.0;

/// Everything the command line decides for one run.
#[derive(Debug)]
pub struct Mutect2Arguments {
    pub region: AssemblyRegionArgs,
    /// `PileupDetectionArgumentCollection`.
    pub pileup_detection: crate::pileup_based_alleles::PileupDetectionArguments,
    /// `--alleles`' records, and `--force-call-filtered-alleles`.
    pub given_alleles: Option<crate::given_alleles::GivenAlleles>,
    /// `--bam-output` and how it is written.
    pub bamout: Option<crate::haplotype_caller::BamoutArguments>,
    /// `--assembly-region-out`.
    pub assembly_region_out: Option<std::path::PathBuf>,
    pub trimmer: TrimmerArguments,
    pub assembly: RegionAssemblyArguments,
    pub likelihoods: LikelihoodEngineArguments,
    /// `--likelihood-calculation-engine FlowBased`: the flow engine's own arguments.
    pub flow_engine: Option<crate::flow_likelihood_engine::FlowEngineArguments>,
    /// `--likelihood-calculation-engine FlowBasedHMM`: its arguments.
    pub flow_hmm: Option<crate::flow_likelihood_engine::FlowHmmArguments>,
    pub normal_samples: Vec<String>,
    /// `getInitialLogOdds()`, `getEmissionLogOdds()` and `--normal-lod`, natural log.
    pub initial_log_odds: f64,
    pub emission_log_odds: f64,
    pub normal_log_odds: f64,
    pub pcr_snv_qual: i32,
    pub pcr_indel_qual: i32,
    pub multiple_substitution_base_qual_correction: f64,
    pub callable_depth: usize,
    pub genotype_germline_sites: bool,
    /// `genotypeGermlineSites && rng.nextDouble() < genotypeGermlineSitesFraction`, which only a
    /// fraction of one or more makes deterministic: the generator is unseeded.
    pub consider_germline_active: bool,
    pub min_af: f64,
    /// `--flow-assembly-collapse-hmer-size`, -1 resolved from the read groups, and
    /// `--flow-assembly-collapse-partial-mode`.
    pub flow_collapse_hmer_size: i32,
    pub flow_collapse_partial_mode: bool,
    /// `--flow-filter-alleles`, with its thresholds.
    pub filter_alleles: Option<crate::allele_filtering::AlleleFilterArguments>,
    /// `getDefaultAlleleFrequency()`.
    pub default_af: f64,
    /// `--max-population-af`: the `AF` from which a germline allele makes its locus inactive.
    pub max_population_af: f64,
    /// `--genotype-pon-sites`: the panel's loci are not left inactive.
    pub genotype_pon_sites: bool,
    /// `--f1r2-tar-gz`'s collector arguments: the tumour pileup of every locus `isActive` examines
    /// is counted.
    pub f1r2: Option<crate::collect_f1r2_counts::Args>,
    /// `--permutect-training-dataset` and `--permutect-test-dataset`: the engines each annotated
    /// call feeds, whose text the caller writes once the run ends, a failed one too.
    pub permutect: Option<std::sync::Mutex<crate::permutect_dataset::Datasets>>,
    pub informative_read_overlap_margin: i32,
    pub max_mnp_distance: i32,
    pub phred_scaled_global_read_mismapping_rate: f64,
    pub max_suspicious_reads_per_alignment_start: i32,
    pub downsampling_stride: i32,
    /// The read-threading assembler's arguments.
    pub assembler: AssemblerArguments,
    /// `--independent-mates`: each read its own fragment.
    pub independent_mates: bool,
    /// `--emit-ref-confidence` other than `NONE`: every region is reported base by base, with
    /// `<NON_REF>` added to every call. The thresholds above are then minus infinity.
    pub emit_reference_confidence: bool,
    /// `SomaticReferenceConfidenceModel`'s prior, from `--minimum-allele-fraction`.
    pub somatic_ref_confidence: crate::reference_confidence_model::SomaticRefConfidence,
}

/// The feature inputs, asked about by the thread that owns them: `isActive`'s and genotyping's.
#[derive(Default)]
pub struct Resources {
    /// `--germline-resource`: `POPAF` from its `AF`, and in tumour-only calling the loci of its
    /// common alleles left inactive.
    pub germline: Resource,
    /// `--panel-of-normals`: its loci left inactive, a call starting on one flagged `PON`.
    pub panel_of_normals: Resource,
}

/// The [`Resources`]' records overlapping a region, for its calls. They are looked up in the order
/// of the regions, before it is known whether the region has a call: GATK asks at a call only, so a
/// refusal is one where the records are used and nowhere else.
struct RegionRecords {
    germline: Result<Vec<VariantContext>, Mutect2Error>,
    panel_of_normals: Result<Vec<VariantContext>, Mutect2Error>,
}

impl Resources {
    fn of(&self, span: &SimpleInterval) -> RegionRecords {
        let records = |resource: &Resource| {
            resource.overlapping(Asker::Genotyping, &span.contig, span.start, span.end)
        };
        RegionRecords {
            germline: records(&self.germline),
            panel_of_normals: records(&self.panel_of_normals),
        }
    }
}

/// The class of the failure that says a resource could not be read near the loci asked about: the
/// run is to start again with the resource held.
pub const RESOURCE_UNREAD: &str = "gatk_rs::ResourceUnread";

/// What a run produces beside its calls.
#[derive(Debug, Clone)]
pub struct Mutect2Output {
    /// The count the stats file carries.
    pub callable_sites: u64,
    /// `--f1r2-tar-gz`'s members, with their histograms, by name.
    pub f1r2_files: Option<Vec<(String, String)>>,
}

/// What a run refuses, with the Java class it would be thrown as.
#[derive(Debug, Clone, PartialEq)]
pub struct Mutect2Error {
    pub class: String,
    pub message: String,
}

fn failure(class: &str, message: impl Into<String>) -> Mutect2Error {
    Mutect2Error {
        class: class.to_string(),
        message: message.into(),
    }
}

/// The samples of the header, in `getSamplesFromHeader`'s sorted order.
fn samples_of(header: &SamHeader) -> Vec<String> {
    crate::haplotype_caller::samples_from_header(header)
}

/// The run: `reads` already filtered and in coordinate order.
#[allow(clippy::too_many_arguments)]
pub fn call_variants(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &Mutect2Arguments,
    resources: &Resources,
    annotator: &AnnotatorEngine,
    reference: &SharedReference,
    random: &mut JavaRandom,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
    emit: &mut dyn FnMut(Vec<VariantContext>),
) -> Result<Mutect2Output, Mutect2Error> {
    // `createBamWriter`, closed with the engine, after a failure too.
    let bamout = arguments.bamout.as_ref().map(|b| {
        std::sync::Mutex::new(crate::haplotype_bam_writer::HaplotypeBamWriter::new(
            b.kind, header, &b.tmp_dir,
        ))
    });
    let region_out = arguments
        .assembly_region_out
        .as_ref()
        .map(|_| std::sync::Mutex::new(crate::hc_region::ASSEMBLY_REGION_OUT_HEADER.to_string()));
    let outcome = call_variants_with(
        reads,
        header,
        intervals,
        arguments,
        resources,
        annotator,
        reference,
        random,
        bamout.as_ref(),
        region_out.as_ref(),
        assembly_variants,
        emit,
    );
    if let (Some(path), Some(text)) = (&arguments.assembly_region_out, region_out) {
        std::fs::write(path, text.into_inner().expect("a sink"))
            .map_err(|e| failure("UserException.CouldNotCreateOutputFile", e.to_string()))?;
    }
    if let (Some(writer), Some(settings)) = (bamout, &arguments.bamout) {
        writer
            .into_inner()
            .expect("a sink")
            .close(settings)
            .map_err(|e| failure("UserException.CouldNotCreateOutputFile", e))?;
    }
    outcome
}

/// [`call_variants`], with the bamout writer.
#[allow(clippy::too_many_arguments)]
fn call_variants_with(
    reads: &WalkerReads<'_>,
    header: &SamHeader,
    intervals: &[SimpleInterval],
    arguments: &Mutect2Arguments,
    resources: &Resources,
    annotator: &AnnotatorEngine,
    reference: &SharedReference,
    random: &mut JavaRandom,
    bamout: Option<&std::sync::Mutex<crate::haplotype_bam_writer::HaplotypeBamWriter>>,
    region_out: Option<&std::sync::Mutex<String>>,
    assembly_variants: Option<&std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
    emit: &mut dyn FnMut(Vec<VariantContext>),
) -> Result<Mutect2Output, Mutect2Error> {
    let samples = samples_of(header);
    let partition: Vec<Option<String>> = samples.iter().cloned().map(Some).collect();
    // `MutectReadThreadingAssemblerArgumentCollection.makeReadThreadingAssembler`: adaptive
    // pruning unless disabled, and dangling branches always recovered.
    let assembler = assembler_from(
        &arguments.assembler,
        arguments.assembly.min_base_quality_score,
    )
    .map_err(|e| failure("IllegalArgumentException", format!("{e:?}")))?;
    // `createLikelihoodCalculationEngine`.
    let likelihood_engine = crate::flow_likelihood_engine::ReadLikelihoodEngine::create(
        &arguments.likelihoods,
        &arguments.flow_engine,
        &arguments.flow_hmm,
    )
    .map_err(|(class, message)| failure(&class, message))?;
    let mut callable_sites = 0u64;
    // `new F1R2CountsCollector(f1r2Args, header, f1r2TarGz, tumorSamples)`.
    let collector = || {
        let tumor: Vec<String> = samples
            .iter()
            .filter(|s| !arguments.normal_samples.contains(s))
            .cloned()
            .collect();
        (arguments.f1r2).map(|args| crate::collect_f1r2_counts::Collector::new(args, &tumor))
    };
    let mut f1r2 = collector();
    // `MutectDownsampler` starts over at a new contig or a stride past the first read.
    let new_batch = |first: &BamRecord, _: &BamRecord, next: &BamRecord| {
        next.reference_index != first.reference_index
            || next.alignment_start >= first.alignment_start + arguments.downsampling_stride.max(1)
    };
    let run = |reads: &[BamRecord], random: &mut JavaRandom| {
        mutect_downsample(
            reads,
            arguments.region.max_reads_per_alignment_start,
            arguments.max_suspicious_reads_per_alignment_start,
            arguments.downsampling_stride,
            random,
        )
    };
    let downsampler = Downsampler {
        new_batch: &new_batch,
        run: &run,
    };
    // What finalization makes for each read and nothing of this run reads is left out. The somatic
    // reference model always uses the soft-clipped bases.
    let assembly = RegionAssemblyArguments {
        track_hardclipped_reads: arguments.pileup_detection.use_pileup_detection,
        record_softclip_span: bamout.is_some()
            || arguments.assembly.capture_assembly_failure_bam.is_some(),
        ..arguments.assembly.clone()
    };
    for group in group_intervals_by_contig(intervals) {
        let contig = group[0].contig.clone();
        let bases = (reference.contig(&contig)).ok_or_else(|| {
            failure(
                "UserException",
                format!("contig {contig} is not in the reference"),
            )
        })?;
        // One that cannot be read to its end is refused before anything is called.
        (bases.bases(bases.length(), bases.length()))
            .map_err(|message| failure("UserException", message))?;
        // `region.getAlignmentData()`, kept only with pileup detection. Mutect2's `isActive` never
        // sets an original active probability, so every locus scores zero.
        let detection = &arguments.pileup_detection;
        let loci: std::cell::RefCell<Vec<crate::pileup_based_alleles::LocusSummary>> =
            Default::default();
        // The reads `isActive` gives `MZ`: every read of a non-empty pileup it examines.
        let seen: std::cell::RefCell<crate::pileup_based_alleles::SeenReads> = Default::default();
        /// What a window's loci leave behind beside their activity.
        struct Looked {
            loci: Vec<crate::pileup_based_alleles::LocusSummary>,
            seen: crate::pileup_based_alleles::SeenReads,
            callable_sites: u64,
            f1r2: Option<crate::collect_f1r2_counts::Collector>,
        }
        // A locus a usable given record overlaps is active, and nothing else is counted.
        let forced = |contig: &str, position: i32| {
            (arguments.given_alleles.as_ref())
                .is_some_and(|alleles| alleles.forced_at(contig, position))
        };
        // Only the activity and the F1R2 counts look at the pileups: none is made.
        let by_read = !detection.use_pileup_detection;
        let look = |window: Window| {
            let (mut tumor, mut normal) =
                (PileupQualBuffer::default(), PileupQualBuffer::default());
            let mut looked = Looked {
                loci: Vec::new(),
                seen: Default::default(),
                callable_sites: 0,
                f1r2: collector(),
            };
            let reads = by_read.then(|| window.reads_as_piled_up(&partition, header));
            let answers = reads.flatten().and_then(|reads| {
                let reads = reads.concat();
                let (mut answers, mut callable_sites, mut f1r2) = (Vec::new(), 0, collector());
                for interval in window.loci() {
                    let loci = activities(
                        &reads,
                        interval,
                        bases,
                        header,
                        arguments,
                        forced,
                        (&mut tumor, &mut normal),
                        &mut callable_sites,
                        f1r2.as_mut(),
                    );
                    // The walk below stops where a read is malformed.
                    answers.extend(loci.ok()?);
                }
                (looked.callable_sites, looked.f1r2) = (callable_sites, f1r2);
                Some(answers)
            });
            if let Some(answers) = answers {
                return (window.answered(answers), looked);
            }
            let mut base_at = bases.one_by_one();
            let walked = window.walk(&partition, header, &mut |locus, context| {
                let ref_base = base_at(locus.start);
                if let Some(context) = context.filter(|_| detection.use_pileup_detection) {
                    (looked.loci).extend(crate::pileup_based_alleles::LocusSummary::new(
                        context,
                        0.0,
                        ref_base,
                        bases,
                        i32::from(arguments.assembly.min_base_quality_score),
                        detection,
                    ));
                }
                if forced(&locus.contig, locus.start) {
                    return Activity::Known(1.0);
                }
                if let Some(context) = context.filter(|_| detection.use_pileup_detection) {
                    looked.seen.see(context);
                }
                activity(
                    context,
                    ref_base,
                    header,
                    arguments,
                    &mut tumor,
                    &mut normal,
                    &mut looked.callable_sites,
                    looked.f1r2.as_mut().map(|collector| (collector, bases)),
                )
            });
            (walked, looked)
        };
        // A windowed walk the clipper's order breaks is undone, `isActive`'s counts with it, and
        // the shard walked whole, as the reference's lazy iterator takes the reads.
        let windowed = WalkerReads {
            query: Box::new(|shard| (reads.query)(shard)),
            window: reads.window,
            strict_order: reads.strict_order,
        };
        let whole = WalkerReads {
            query: Box::new(|shard| (reads.query)(shard)),
            window: None,
            strict_order: false,
        };
        let before = (
            random.clone(),
            f1r2.as_ref().map(|f1r2| f1r2.mark()),
            callable_sites,
        );
        let trimmer = AssemblyRegionTrimmer::new(arguments.trimmer.clone(), bases.length())
            .map_err(|e| failure("IllegalArgumentException", format!("{e:?}")))?;
        // A region's preparation runs on every core unless it writes to the assembly variants'
        // queue or a debug stream, and its genotyping with it unless a call hangs on those before
        // it: by a draw, an annotation's memory, the bamout or the datasets.
        let sequential = assembly_variants.is_some()
            || detection.debug_stdout
            || arguments.assembler.graph_output.is_some()
            || arguments.assembler.debug_graph_transformations
            || arguments.likelihoods.results_file.is_some()
            || arguments.assembly.capture_assembly_failure_bam.is_some()
            || arguments
                .filter_alleles
                .as_ref()
                .is_some_and(|filter| filter.write_filtering_graphs);
        let threads = if sequential { 1 } else { threads() };
        let ahead = threads > 1
            && bamout.is_none()
            && arguments.permutect.is_none()
            && !annotator.remembers()
            && !annotator.draws();
        let context = RegionContext {
            header,
            samples: &samples,
            contig_bases: bases,
            arguments,
            assembly: &assembly,
            assembler: &assembler,
            trimmer: &trimmer,
            likelihood_engine: &likelihood_engine,
            annotator,
            pileup_loci: &[],
            bamout,
            assembly_variants,
        };
        // A region called before the walk was undone writes nothing the second time.
        let again = RegionContext {
            bamout: None,
            assembly_variants: None,
            ..context
        };
        // An inactive region is read only for its reference model, its rows or its pileups.
        let needs_reads = |active: bool| {
            active
                || arguments.emit_reference_confidence
                || region_out.is_some()
                || detection.use_pileup_detection
        };
        let padding = arguments.region.assembly_region_padding;
        let shards = make_read_shards(&group, padding, header)
            .expect("a padding validate() has already accepted");
        // The regions called before a walk was undone are the first of the one that replaces it.
        let mut called = 0;
        // The whole shard is one window, which a draw must not cut: they all come first.
        for (attempt, stop_at_draws) in [(&windowed, true), (&whole, false)] {
            let done = called;
            loci.borrow_mut().clear();
            seen.borrow_mut().clear();
            let (mut handed_out, mut place) = (0, 0);
            let mut walk = RegionWalk::new(
                attempt,
                shards.clone(),
                &arguments.region,
                header,
                downsampler,
                stop_at_draws,
            );
            let outcome = call_regions(
                &mut walk,
                threads,
                random,
                Stages {
                    look: &look,
                    take_back: |walk: &mut RegionWalk<'_, '_>, walked, looked: Looked| {
                        callable_sites += looked.callable_sites;
                        if let (Some(f1r2), Some(looked)) = (&mut f1r2, looked.f1r2) {
                            f1r2.append(looked);
                        }
                        loci.borrow_mut().extend(looked.loci);
                        seen.borrow_mut().append(looked.seen);
                        let mut error = None;
                        walk.take_back(walked, &mut |position, activity| {
                            let prob = match activity {
                                Activity::Known(prob) => prob,
                                // `isActive`'s throw ends the traversal there.
                                Activity::Unless(_) if error.is_some() => 0.0,
                                Activity::Unless(found) => found
                                    .prob(&contig, position, arguments, resources)
                                    .inspect(|prob| {
                                        callable_sites += u64::from(*prob > 0.0 && found.shallow);
                                    })
                                    .unwrap_or_else(|refusal| {
                                        error = Some(refusal);
                                        0.0
                                    }),
                            };
                            (prob, None)
                        })?;
                        error.map_or(Ok(()), |error| Err(Stopped::Failed(error)))
                    },
                    next: |walk: &mut RegionWalk<'_, '_>| {
                        let mut traversed = match walk.next_region(&needs_reads)? {
                            Ok(traversed) => traversed,
                            Err(error) => return Some(Err(Stopped::from(error))),
                        };
                        // A thread fills it, unless its reads are looked at here.
                        if detection.use_pileup_detection || region_out.is_some() {
                            if let Err(error) = traversed.fill(header) {
                                return Some(Err(WalkerError::from(error).into()));
                            }
                        }
                        let region = &mut traversed.region;
                        let mut region_loci = Vec::new();
                        if detection.use_pileup_detection {
                            let (mut loci, mut seen) = (loci.borrow_mut(), seen.borrow_mut());
                            crate::pileup_based_alleles::tag_mismatch_percentage(
                                region, &seen, bases,
                            );
                            region_loci =
                                crate::pileup_based_alleles::region_loci(&loci, region).to_vec();
                            // The next region starts after this one, its reads up to a padding
                            // before.
                            let end = region.span().end;
                            let done = loci.partition_point(|locus| locus.position <= end);
                            if done >= WINDOW as usize {
                                loci.drain(..done);
                                seen.forget_before(end - padding);
                            }
                        }
                        // Written when the region's turn comes.
                        let rows =
                            region_out.map(|_| crate::hc_region::assembly_region_rows(region));
                        handed_out += 1;
                        let records = resources.of(region.span());
                        Some(Ok((
                            traversed,
                            region_loci,
                            handed_out <= done,
                            records,
                            rows,
                        )))
                    },
                    prepare: |(mut traversed, region_loci, replayed, records, rows): (
                        TraversedRegion,
                        Vec<_>,
                        bool,
                        _,
                        _,
                    )| {
                        let context = RegionContext {
                            pileup_loci: &region_loci,
                            ..if replayed { again } else { context }
                        };
                        let filled = traversed.fill(header).map_err(WalkerError::from);
                        let mut prepared = filled
                            .map_err(|error| failure(error.class(), error.message()))
                            .and_then(|()| prepare_region(traversed.region, &context));
                        if ahead {
                            let mut none = JavaRandom::new(0);
                            prepared = prepared
                                .and_then(|g| genotype_region(g, &context, &records, &mut none))
                                .map(Prepared::Done);
                            assert_eq!(none, JavaRandom::new(0), "a draw out of its turn");
                        }
                        (prepared, records, rows)
                    },
                    finish: |(prepared, records, rows): (Result<_, _>, _, Option<String>),
                             random: &mut JavaRandom| {
                        place += 1;
                        let replayed = place <= done;
                        let context = if replayed { again } else { context };
                        let calls =
                            prepared.and_then(|g| genotype_region(g, &context, &records, random));
                        if replayed {
                            return calls.map(drop).map_err(Stopped::Failed);
                        }
                        called = place;
                        if let (Some(out), Some(rows)) = (region_out, rows) {
                            out.lock().expect("a sink").push_str(&rows);
                        }
                        emit(calls.map_err(Stopped::Failed)?);
                        Ok(())
                    },
                },
            );
            match outcome {
                Ok(()) => break,
                Err(Stopped::Failed(error)) => return Err(error),
                Err(Stopped::Unsorted) => {
                    (*random, callable_sites) = (before.0.clone(), before.2);
                    if let (Some(f1r2), Some(mark)) = (&mut f1r2, &before.1) {
                        f1r2.undo_to(mark);
                    }
                }
            }
        }
    }
    Ok(Mutect2Output {
        callable_sites,
        f1r2_files: f1r2.map(|collector| collector.files(true)),
    })
}

/// `PileupQualBuffer`: the qualities behind each kind of alternate at a locus, the four bases,
/// any other substitution, and indels.
#[derive(Default)]
struct PileupQualBuffer {
    buffers: [Vec<i8>; 6],
}

const OTHER_SUBSTITUTION: usize = 4;
const INDEL: usize = 5;

impl PileupQualBuffer {
    /// `accumulateQuals(pileup, refBase, pcrErrorQual)`, and the size of that pileup.
    fn accumulate<'e, 'r: 'e>(
        &mut self,
        elements: impl Iterator<Item = &'e PileupElement<'r>>,
        position: i32,
        ref_base: u8,
        arguments: &Mutect2Arguments,
    ) -> usize {
        self.clear();
        let mut size = 0;
        for pe in elements {
            size += 1;
            if let Some((kind, qual)) = alternate(pe, position, ref_base, arguments) {
                self.buffers[kind].push(qual);
            }
        }
        size
    }

    fn clear(&mut self) {
        for buffer in &mut self.buffers {
            buffer.clear();
        }
    }

    /// `likeliestIndexAndQuals`: the first kind with the largest positive quality sum, or the
    /// first kind when none has any.
    fn likeliest(&self) -> usize {
        let mut best = 0;
        let mut best_sum = 0i64;
        for n in 0..self.buffers.len() {
            let sum = self.qual_sum(n);
            if sum > best_sum {
                best_sum = sum;
                best = n;
            }
        }
        best
    }

    fn qual_sum(&self, index: usize) -> i64 {
        self.buffers[index].iter().map(|&q| i64::from(q)).sum()
    }
}

/// What `accumulateQuals` makes of one element: the buffer it goes to, if any, and its quality there.
#[inline]
fn alternate(
    pe: &PileupElement<'_>,
    position: i32,
    ref_base: u8,
    arguments: &Mutect2Arguments,
) -> Option<(usize, i8)> {
    let inside = pe.is_inside_current_cigar();
    let indel_length = if pe.is_deletion() {
        pe.current_cigar_element.length as i32
    } else if inside {
        0
    } else {
        pe.length_of_immediately_following_indel() as i32
    };
    if indel_length > 0 {
        return Some((INDEL, indel_qual(indel_length)));
    }
    if !inside && is_next_to_useful_soft_clip(pe) {
        return Some((INDEL, indel_qual(1)));
    }
    if pe.base() == ref_base || pe.qual() <= MINIMUM_BASE_QUALITY {
        return None;
    }
    let read = pe.read;
    let mate_start = if !read::is_proper_pair(read) || read::mate_is_unmapped(read) {
        i32::MAX
    } else {
        read_utils::mate_start(read)
    };
    let overlaps_mate = mate_start <= position
        && i64::from(position) < i64::from(mate_start) + read.read_bases.len() as i64;
    let qual = if overlaps_mate {
        (pe.qual() as i32).min(arguments.pcr_snv_qual / 2) as i8
    } else {
        pe.qual() as i8
    };
    let correction = arguments.multiple_substitution_base_qual_correction;
    Some(match simple_base_index(pe.base()) {
        Some(index) => (index, (f64::from(qual) + correction).min(MAX_QUAL) as i8),
        None => (OTHER_SUBSTITUTION, qual),
    })
}

/// `BaseUtils.simpleBaseToBaseIndex`.
fn simple_base_index(base: u8) -> Option<usize> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// `indelQual(indelLength)`.
fn indel_qual(length: i32) -> i8 {
    (INDEL_START_QUAL + (length - 1) * INDEL_CONTINUATION_QUAL).min(127) as i8
}

/// `isNextToUsefulSoftClip`: a soft clip beside the base whose own neighbour is of some quality.
fn is_next_to_useful_soft_clip(pe: &PileupElement<'_>) -> bool {
    let offset = pe.offset;
    let quality_at = |i: i32| {
        usize::try_from(i)
            .ok()
            .and_then(|i| pe.read.base_qualities.get(i))
            .copied()
            .unwrap_or(0)
    };
    pe.qual() > MINIMUM_BASE_QUALITY
        && ((pe.is_before_soft_clip() && quality_at(offset + 1) > MINIMUM_BASE_QUALITY)
            || (pe.is_after_soft_clip() && quality_at(offset - 1) > MINIMUM_BASE_QUALITY))
}

/// What ends a walk: a failure, or reads a window cannot walk as the whole shard does.
enum Stopped {
    Unsorted,
    Failed(Mutect2Error),
}

impl From<WalkerError> for Stopped {
    fn from(error: WalkerError) -> Stopped {
        match error {
            WalkerError::Unsorted => Stopped::Unsorted,
            error => Stopped::Failed(failure(error.class(), error.message())),
        }
    }
}

/// What a locus's pileup says of its activity.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Activity {
    Known(f64),
    /// Active unless a resource knows the locus.
    Unless(Found),
}

/// A tumour allele found at a locus, for the resources to be asked about.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Found {
    /// The likeliest allele, in [`PileupQualBuffer`]'s order.
    allele: usize,
    /// Whether the germline resource is asked: in tumour-only calling.
    germline: bool,
    /// The pileup is under the callable depth: the locus is callable if it is active.
    shallow: bool,
}

/// `Mutect2Engine.isActive` for a locus, up to the resources, counting the callable sites as it
/// goes.
#[allow(clippy::too_many_arguments)]
fn activity(
    context: Option<&AlignmentContext<'_>>,
    ref_base: u8,
    header: &SamHeader,
    arguments: &Mutect2Arguments,
    tumor: &mut PileupQualBuffer,
    normal: &mut PileupQualBuffer,
    callable_sites: &mut u64,
    f1r2: Option<(&mut crate::collect_f1r2_counts::Collector, ContigBases<'_>)>,
) -> Activity {
    let Some(context) = context.filter(|c| !c.pileup.elements.is_empty()) else {
        return Activity::Known(0.0);
    };
    let pileup = &context.pileup.elements;
    if pileup.len() >= arguments.callable_depth {
        *callable_sites += 1;
    }
    let is_normal = |pe: &&PileupElement<'_>| is_normal(pe.read, header, arguments);
    // `f1R2CountsCollector.process(tumorPileup, ref)`.
    if let Some((collector, bases)) = f1r2 {
        let position = context.position;
        let around = bases.bases(position - 1, position + 1);
        let kmer = around.ok().and_then(|around| kmer_around(&around, 1));
        let elements: Vec<crate::collect_f1r2_counts::Element> = pileup
            .iter()
            .filter(|pe| !is_normal(pe))
            .map(|pe| {
                crate::collect_f1r2_counts::Element::from_pileup(
                    pe,
                    gatk_engine::read_group::attribute(pe.read, header, "SM"),
                )
            })
            .collect();
        let kmer = kmer
            .as_ref()
            .and_then(|kmer| std::str::from_utf8(kmer).ok());
        collector.process(&elements, kmer);
    }
    let tumor_depth = tumor.accumulate(
        pileup.iter().filter(|pe| !is_normal(pe)),
        context.position,
        ref_base,
        arguments,
    );
    activity_of(
        pileup.len(),
        (tumor, tumor_depth),
        || {
            let elements = pileup.iter().filter(|pe| is_normal(pe));
            let depth = normal.accumulate(elements, context.position, ref_base, arguments);
            (&*normal, depth)
        },
        arguments,
    )
}

/// `getKmerAround(position, 1)` of the base `at` in `bases`: none where the contig's end cuts it
/// short.
fn kmer_around(bases: &[u8], at: usize) -> Option<crate::collect_f1r2_counts::Context> {
    let first = at.checked_sub(1)?;
    let kmer = bases.get(first..first + 3)?;
    Some(std::array::from_fn(|i| kmer[i].to_ascii_uppercase()))
}

/// Whether a read is the normal's. Without a normal sample no read's sample is looked up: all of
/// them are the tumour's.
fn is_normal(read: &BamRecord, header: &SamHeader, arguments: &Mutect2Arguments) -> bool {
    !arguments.normal_samples.is_empty()
        && gatk_engine::read_group::attribute(read, header, "SM")
            .is_some_and(|sample| arguments.normal_samples.iter().any(|s| s == sample))
}

/// [`activity`] of each locus of `interval`, and whether a read covers it: what its pileups add up
/// to, added up one read after the other ([`pieces_of`]).
///
/// `reads`, in the order of the pileups, hold all those over the interval, `contig_bases` are
/// the contig's, `forced` says where a usable given record is, and `f1r2` counts for the tumour
/// samples.
#[allow(clippy::too_many_arguments)]
fn activities(
    reads: &[&BamRecord],
    interval: &SimpleInterval,
    contig_bases: ContigBases<'_>,
    header: &SamHeader,
    arguments: &Mutect2Arguments,
    forced: impl Fn(&str, i32) -> bool,
    (tumor, normal): (&mut PileupQualBuffer, &mut PileupQualBuffer),
    callable_sites: &mut u64,
    mut f1r2: Option<&mut crate::collect_f1r2_counts::Collector>,
) -> Result<Vec<(bool, Activity)>, MalformedRead> {
    use crate::collect_f1r2_counts::{Collector, Element, Site};
    let loci = (interval.start..=interval.end).count();
    // The reference there and one base around, `first_base` of them before the interval.
    let before = (interval.start - 1).max(1);
    let after = (interval.end + 1).min(contig_bases.length());
    let bases = (contig_bases.bases(before, after)).expect("the reference is readable");
    let first_base = (interval.start - before) as usize;
    // The tumour's reads over each locus, and the normal's.
    let mut depths = vec![[0usize; 2]; loci];
    // For the F1R2 counts, one tumour sample after the other: whether it has a read over each
    // locus, and what its elements add up to there.
    let tumors = f1r2.as_ref().map_or(0, |f1r2| f1r2.samples().len());
    let mut sites = vec![(false, Site::EMPTY); tumors * loci];
    // How far into the interval each alternate is, whether it is the normal's, and what it is.
    let mut alternates: Vec<(usize, bool, usize, i8)> = Vec::new();
    for read in reads {
        let of_normal = is_normal(read, header, arguments);
        let mut look = |at: usize, element: &PileupElement<'_>, ref_base: u8| {
            let position = interval.start + at as i32;
            if let Some((kind, qual)) = alternate(element, position, ref_base, arguments) {
                alternates.push((at, of_normal, kind, qual));
            }
        };
        // Where the sites of the read's sample begin. The one tumour takes all that is not normal.
        let sites_of = |f1r2: &Collector| match f1r2.samples() {
            [_] => 0,
            _ => {
                let sample = gatk_engine::read_group::attribute(read, header, "SM");
                let sample = sample.and_then(|sample| f1r2.index_of(sample));
                loci * sample.expect("a tumour sample")
            }
        };
        let counted =
            (arguments.f1r2.as_ref()).zip(f1r2.as_deref().filter(|_| !of_normal).map(sites_of));
        pieces_of(read, (interval.start, interval.end), |piece| match piece {
            Piece::Run(run) => {
                let at = (run.locus - interval.start) as usize;
                for depths in &mut depths[at..at + run.bases.len()] {
                    depths[usize::from(of_normal)] += 1;
                }
                // Here only a base that is not the reference's can be an alternate.
                let ref_bases = &bases[first_base + at..][..run.bases.len()];
                for (i, (base, ref_base)) in run.bases.iter().zip(ref_bases).enumerate() {
                    if base != ref_base {
                        look(at + i, &run.element(i).1, *ref_base);
                    }
                }
                if let Some((args, first)) = counted {
                    let mut element = Element::from_pileup(&run.first, None);
                    for (there, site) in &mut sites[first + at..][..run.bases.len()] {
                        *there = true;
                        site.add(&element, args);
                        element.offset += 1;
                    }
                }
            }
            Piece::One(position, element) => {
                let at = (position - interval.start) as usize;
                depths[at][usize::from(of_normal)] += 1;
                look(at, &element, bases[first_base + at]);
                if let Some((args, first)) = counted {
                    let (there, site) = &mut sites[first + at];
                    *there = true;
                    site.add(&Element::from_pileup(&element, None), args);
                }
            }
        })?;
    }
    // Stable: at each locus they stay in the pileup's order.
    alternates.sort_by_key(|&(at, ..)| at);
    let mut alternates = alternates.into_iter().peekable();
    // The tumour samples at a locus, and the order each such set of them is counted in.
    let mut present: Vec<usize> = Vec::new();
    let mut orders: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    let answers = depths.into_iter().enumerate().map(|(at, depths)| {
        tumor.clear();
        normal.clear();
        while let Some((_, of_normal, kind, qual)) = alternates.next_if(|next| next.0 == at) {
            let buffer = if of_normal { &mut *normal } else { &mut *tumor };
            buffer.buffers[kind].push(qual);
        }
        let [tumor_depth, normal_depth] = depths;
        let depth = tumor_depth + normal_depth;
        let position = interval.start + at as i32;
        if forced(&interval.contig, position) {
            return (depth > 0, Activity::Known(1.0));
        }
        if depth == 0 {
            return (false, Activity::Known(0.0));
        }
        if depth >= arguments.callable_depth {
            *callable_sites += 1;
        }
        if let Some(f1r2) = &mut f1r2 {
            let kmer = kmer_around(&bases, first_base + at);
            present.clear();
            present.extend((0..tumors).filter(|sample| sites[sample * loci + at].0));
            let known = orders.iter().position(|(of, _)| *of == present);
            let known = known.unwrap_or_else(|| {
                orders.push((present.clone(), f1r2.order_of(&present)));
                orders.len() - 1
            });
            for &sample in &orders[known].1 {
                if !f1r2.process_site(sample, &sites[sample * loci + at].1, kmer) {
                    break;
                }
            }
        }
        let answer = activity_of(
            depth,
            (tumor, tumor_depth),
            || (&*normal, normal_depth),
            arguments,
        );
        (true, answer)
    });
    Ok(answers.collect())
}

/// The rest of [`activity`]: `depth` reads cover the locus, and the tumour's and the normal's are
/// each told by their alternates and how many they are; the normal's only if it comes to that.
fn activity_of<'n>(
    depth: usize,
    (tumor, tumor_depth): (&PileupQualBuffer, usize),
    normal: impl FnOnce() -> (&'n PileupQualBuffer, usize),
    arguments: &Mutect2Arguments,
) -> Activity {
    // With no alternate the log odds are minus the logarithm of one more than the depth.
    if arguments.initial_log_odds > 0.0 && tumor.buffers.iter().all(Vec::is_empty) {
        return Activity::Known(0.0);
    }
    let best_tumor = tumor.likeliest();
    let alt_quals: Vec<u8> = tumor.buffers[best_tumor].iter().map(|&q| q as u8).collect();
    let tumor_log_odds =
        log_likelihood_ratio((tumor_depth - alt_quals.len()) as i32, &alt_quals, 1);
    if tumor_log_odds < arguments.initial_log_odds {
        return Activity::Known(0.0);
    }
    // A training dataset wants every candidate, germline and panel sites included.
    if arguments
        .permutect
        .as_ref()
        .is_some_and(|p| p.lock().expect("a sink").engines.iter().any(|e| e.training))
    {
        return Activity::Known(1.0);
    }
    if !arguments.normal_samples.is_empty() && !arguments.genotype_germline_sites {
        let (normal, normal_depth) = normal();
        let best_normal = normal.likeliest();
        if best_normal == best_tumor {
            let normal_alt_count = normal.buffers[best_normal].len();
            let normal_qual_sum = normal.qual_sum(best_normal);
            if normal_alt_count as f64 > normal_depth as f64 * MAX_ALT_FRACTION_IN_NORMAL
                && normal_qual_sum > MAX_NORMAL_QUAL_SUM
            {
                return Activity::Known(0.0);
            }
        }
    }
    Activity::Unless(Found {
        allele: best_tumor,
        germline: arguments.normal_samples.is_empty() && !arguments.genotype_germline_sites,
        shallow: depth < arguments.callable_depth,
    })
}

impl Found {
    /// The rest of `Mutect2Engine.isActive`: 0 where a resource knows the locus. The resources are
    /// read as the loci advance, so they are asked in their order.
    fn prob(
        self,
        contig: &str,
        position: i32,
        arguments: &Mutect2Arguments,
        resources: &Resources,
    ) -> Result<f64, Mutect2Error> {
        // Tumour-only: a germline allele at least `--max-population-af` common leaves the locus
        // inactive if it is an indel and the likeliest tumour allele is one, or if it is a
        // substitution and the likeliest tumour base is the germline REFERENCE's first base, which
        // is what the reference compares.
        let found = if self.germline {
            (resources.germline).overlapping(Asker::Activity, contig, position, position)?
        } else {
            Vec::new()
        };
        for germline in found {
            let frequencies = attribute_as_double_list(&germline, "AF", 0.0)
                .map_err(|error| failure(error.class(), error.message()))?;
            let germline_ref = &germline.alleles[0];
            for (index, frequency) in frequencies.iter().enumerate() {
                if *frequency < arguments.max_population_af {
                    continue;
                }
                // `getAlternateAllele(index)`, past the alternates when the AF has more values.
                let Some(germline_alt) = germline.alleles.get(index + 1) else {
                    return Err(failure(
                        "java.lang.IndexOutOfBoundsException",
                        format!(
                            "Index {} out of bounds for length {}",
                            index + 1,
                            germline.alleles.len()
                        ),
                    ));
                };
                let indel = self.allele == INDEL && germline_alt.len() != germline_ref.len();
                let substitution = self.allele < OTHER_SUBSTITUTION
                    && germline_alt.len() == germline_ref.len()
                    && Some(&b"ACGT"[self.allele])
                        == germline_ref.display_string().as_bytes().first();
                if indel || substitution {
                    return Ok(0.0);
                }
            }
        }
        let on_panel = !arguments.genotype_pon_sites
            && !resources
                .panel_of_normals
                .overlapping(Asker::Activity, contig, position, position)?
                .is_empty();
        Ok(if on_panel { 0.0 } else { 1.0 })
    }
}

/// A feature input, asked about by locus.
pub enum Resource {
    /// Every record, by locus.
    Held(Held),
    /// The records near the last locus each asker asked about, from a file each reads as its loci
    /// advance.
    Near(Box<[std::cell::RefCell<Near>; 2]>),
    /// The records of another file, each asker's own queries of it.
    Queried([std::cell::RefCell<Box<Query>>; 2]),
}

/// `FeatureContext.getValues`: the records over a locus or a span, or the class and the message of
/// what the query throws.
pub type Query = dyn FnMut(&str, i32, i32) -> Result<Vec<VariantContext>, (&'static str, String)>;

/// Who asks a [`Resource`]: `isActive` runs ahead of genotyping.
#[derive(Clone, Copy)]
enum Asker {
    Activity,
    Genotyping,
}

impl Default for Resource {
    fn default() -> Self {
        Resource::Held(Held::default())
    }
}

#[derive(Debug, Default)]
pub struct Held {
    records: Vec<VariantContext>,
    /// Each contig's records as (start, place in the file), sorted by start, and its longest span.
    by_contig: std::collections::HashMap<String, (Vec<(i64, usize)>, i64)>,
}

/// A sorted, indexed file's records, read from anywhere.
pub trait IndexedRecords {
    /// The next record is the first of `contig` that can overlap `start`, or one before it.
    fn seek(&mut self, contig: &str, start: i32) -> Result<(), String>;
    /// The contig's next record that ends at `floor` or later, `None` past its last. One that ends
    /// before may be handed back too.
    fn next(&mut self, floor: i64) -> Result<Option<VariantContext>, String>;
}

/// How far a locus may go back from the last without the file being read again from there.
const NEAR_BEHIND: i64 = 1000;
/// How far ahead of what was read a locus is before the file is read from there instead of up to
/// there: two of the index's windows.
const NEAR_AHEAD: i64 = 1 << 15;

/// The records of `source` read since it last sought `contig`, less those that end before `floor`.
pub struct Near {
    source: Box<dyn IndexedRecords>,
    contig: Option<String>,
    floor: i64,
    records: std::collections::VecDeque<VariantContext>,
    /// The start of the last record read, and of the last locus asked about.
    read: i64,
    asked: i64,
    /// No record of the contig is left to read.
    over: bool,
}

impl Near {
    fn overlapping(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<VariantContext>, String> {
        let (start_at, end) = (i64::from(start), i64::from(end));
        if self.contig.as_deref() != Some(contig)
            || start_at < self.floor
            || start_at > self.read.max(self.asked) + NEAR_AHEAD
        {
            self.source.seek(contig, start)?;
            self.contig = Some(contig.to_string());
            self.records.clear();
            (self.floor, self.read, self.over) = (start_at, 0, false);
        }
        self.asked = start_at;
        self.floor = self.floor.max(start_at - NEAR_BEHIND);
        self.records.retain(|record| record.stop >= self.floor);
        // Up to the first record past the locus.
        while !self.over && self.read <= end {
            let Some(record) = self.source.next(self.floor)? else {
                self.over = true;
                break;
            };
            if record.start < self.read {
                return Err(format!("{contig}:{} is out of order", record.start));
            }
            self.read = record.start;
            if record.stop >= self.floor {
                self.records.push_back(slim(record));
            }
        }
        Ok(self
            .records
            .iter()
            .filter(|record| record.start <= end && record.stop >= start_at)
            .cloned()
            .collect())
    }
}

/// A resource record as Mutect2 reads it: its locus, its alleles and its `AF`, and nothing else
/// (no ID, filters, other INFO or genotypes), which holds a chromosome of gnomAD in a fraction of
/// the memory.
pub fn slim(mut vc: VariantContext) -> VariantContext {
    vc.id = String::new();
    vc.filters = None;
    vc.attributes.retain(|(key, _)| key == "AF");
    vc.attributes.shrink_to_fit();
    vc.genotypes = Default::default();
    vc
}

impl Resource {
    /// The records of a sorted, indexed file opened twice, few of them held at a time.
    pub fn near(sources: [Box<dyn IndexedRecords>; 2]) -> Self {
        Resource::Near(Box::new(sources.map(|source| {
            std::cell::RefCell::new(Near {
                source,
                contig: None,
                floor: 0,
                records: Default::default(),
                read: 0,
                asked: 0,
                over: false,
            })
        })))
    }

    pub fn held(records: Vec<VariantContext>) -> Self {
        let records: Vec<VariantContext> = records.into_iter().map(slim).collect();
        let mut by_contig: std::collections::HashMap<String, (Vec<(i64, usize)>, i64)> =
            std::collections::HashMap::new();
        for (at, vc) in records.iter().enumerate() {
            let (starts, longest) = by_contig.entry(vc.contig.clone()).or_default();
            starts.push((vc.start, at));
            *longest = (*longest).max(vc.stop - vc.start);
        }
        for (starts, _) in by_contig.values_mut() {
            starts.sort_unstable();
        }
        Resource::Held(Held { records, by_contig })
    }

    /// `FeatureContext.getValues(input, interval)`: the records overlapping `start..=end`, in the
    /// file's order.
    fn overlapping(
        &self,
        asker: Asker,
        contig: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<VariantContext>, Mutect2Error> {
        match self {
            Resource::Held(held) => Ok(held.overlapping(contig, start, end)),
            Resource::Queried(queries) => {
                (queries[asker as usize].borrow_mut())(contig, start, end)
                    .map_err(|(class, message)| failure(class, message))
            }
            Resource::Near(near) => near[asker as usize]
                .borrow_mut()
                .overlapping(contig, start, end)
                .map_err(|message| failure(RESOURCE_UNREAD, message)),
        }
    }
}

impl Held {
    fn overlapping(&self, contig: &str, start: i32, end: i32) -> Vec<VariantContext> {
        let Some((starts, longest)) = self.by_contig.get(contig) else {
            return Vec::new();
        };
        let (start, end) = (i64::from(start), i64::from(end));
        // A record ending at `start` or later begins no earlier than `start - longest`.
        let first = starts.partition_point(|&(s, _)| s < start - longest);
        let mut found: Vec<usize> = starts[first..]
            .iter()
            .take_while(|&&(s, _)| s <= end)
            .map(|&(_, at)| at)
            .filter(|&at| self.records[at].stop >= start)
            .collect();
        found.sort_unstable();
        found
            .into_iter()
            .map(|at| self.records[at].clone())
            .collect()
    }
}

/// `Mutect2Engine.getAttributeAsDoubleList(vc, key, default)`: each value of the attribute, `.`
/// as the default; nothing when the attribute is absent.
pub fn attribute_as_double_list(
    vc: &VariantContext,
    key: &str,
    default: f64,
) -> Result<Vec<f64>, htsjdk_vcf::attributes::AttributeError> {
    let Some(text) = vc
        .attributes
        .iter()
        .find(|(name, _)| name == key)
        .and_then(|(_, value)| value.format())
    else {
        return Ok(Vec::new());
    };
    text.split(',')
        .map(|value| {
            if value == "." {
                Ok(default)
            } else {
                gatk_engine::variant_getters::java_double(value)
            }
        })
        .collect()
}

/// `Allele.toString()`: the display string, starred for the reference.
fn allele_to_string(allele: &Allele) -> String {
    format!(
        "{}{}",
        allele.display_string(),
        if allele.is_reference() { "*" } else { "" }
    )
}

/// `GATKVariantContextUtils.alleleIndices(alleles1, alleles2)`: for each of `alleles1`, the index
/// in `alleles2` of the allele it is once both are against the longer reference. The reference
/// maps through the `null` both mappings give it, which is index 0 (and so does an allele the
/// mapping drops, such as a symbolic one against a longer reference); two of `alleles2` that land
/// on one key are `Collectors.toMap`'s duplicate key.
fn allele_indices(
    alleles1: &[Allele],
    alleles2: &[Allele],
) -> Result<Vec<Option<usize>>, Mutect2Error> {
    let (ref1, ref2) = (&alleles1[0], &alleles2[0]);
    let common = if ref1.len() < ref2.len() {
        ref2
    } else if ref2.len() < ref1.len() {
        ref1
    } else if ref1 != ref2 {
        return Err(failure(
            "java.lang.IllegalStateException",
            format!(
                "The provided reference alleles do not appear to represent the same position, {} vs. {}",
                allele_to_string(ref1),
                allele_to_string(ref2)
            ),
        ));
    } else {
        ref1
    };
    let mapping = |reference: &Allele, alts: &[Allele]| {
        gatk_engine::allele_mapping::create_allele_mapping(common, reference, alts)
            .map_err(|e| failure("java.lang.IllegalStateException", format!("{e:?}")))
    };
    let to_common1 = mapping(ref1, &alleles1[1..])?;
    let to_common2 = mapping(ref2, &alleles2[1..])?;
    let key = |map: &[(Allele, Allele)], allele: &Allele| {
        map.iter()
            .find(|(from, _)| from == allele)
            .map(|(_, to)| to.clone())
    };
    let mut common_to_index2: Vec<(Option<Allele>, usize)> = Vec::new();
    for (n, allele) in alleles2.iter().enumerate() {
        let k = key(&to_common2, allele);
        if let Some((_, first)) = common_to_index2.iter().find(|(existing, _)| *existing == k) {
            return Err(failure(
                "java.lang.IllegalStateException",
                format!(
                    "Duplicate key {} (attempted merging values {first} and {n})",
                    k.as_ref().map_or("null".to_string(), allele_to_string)
                ),
            ));
        }
        common_to_index2.push((k, n));
    }
    Ok(alleles1
        .iter()
        .map(|allele| {
            let k = key(&to_common1, allele);
            common_to_index2
                .iter()
                .find(|(existing, _)| *existing == k)
                .map(|(_, n)| *n)
        })
        .collect())
}

/// `SomaticGenotypingEngine.getGermlineAltAlleleFrequencies(allAlleles, germlineVCs, default)`:
/// each alternate's frequency, the last germline record matching it winning; a record whose `AF`
/// is not one value per alternate is skipped.
fn germline_alt_allele_frequencies(
    all_alleles: &[Allele],
    germline: &[&VariantContext],
    default: f64,
) -> Result<Vec<f64>, Mutect2Error> {
    let mut frequencies = vec![default; all_alleles.len()];
    for vc in germline {
        let indices = allele_indices(all_alleles, &vc.alleles)?;
        let alt_frequencies = attribute_as_double_list(vc, "AF", default)
            .map_err(|error| failure(error.class(), error.message()))?;
        if alt_frequencies.len() != vc.alleles.len() - 1 {
            continue;
        }
        for allele_index in 1..all_alleles.len() {
            if let Some(germline_index) = indices[allele_index] {
                frequencies[allele_index] = match germline_index.checked_sub(1) {
                    Some(i) => alt_frequencies[i],
                    None => {
                        return Err(failure(
                            "java.lang.IndexOutOfBoundsException",
                            format!(
                                "Index -1 out of bounds for length {}",
                                alt_frequencies.len()
                            ),
                        ))
                    }
                };
            }
        }
    }
    Ok(frequencies.split_off(1))
}

/// What every region of a contig is called with.
#[derive(Clone, Copy)]
struct RegionContext<'a> {
    header: &'a SamHeader,
    samples: &'a [String],
    contig_bases: ContigBases<'a>,
    arguments: &'a Mutect2Arguments,
    assembly: &'a RegionAssemblyArguments,
    assembler: &'a ReadThreadingAssembler,
    trimmer: &'a AssemblyRegionTrimmer,
    likelihood_engine: &'a crate::flow_likelihood_engine::ReadLikelihoodEngine,
    annotator: &'a AnnotatorEngine,
    /// The region's own loci, with pileup detection.
    pileup_loci: &'a [crate::pileup_based_alleles::LocusSummary],
    /// `--bam-output`.
    bamout: Option<&'a std::sync::Mutex<crate::haplotype_bam_writer::HaplotypeBamWriter>>,
    /// `--debug-assembly-variants-out`'s queue.
    assembly_variants:
        Option<&'a std::sync::Mutex<crate::assembly_variants_out::AssemblyVariantsOut>>,
}

/// A failure while calling: a message naming its own class as `class: message` keeps it.
fn calling(message: impl Into<String>) -> Mutect2Error {
    let message = message.into();
    if let Some((class, rest)) = message.split_once(": ") {
        let qualified = class.starts_with("java.lang.") || class.starts_with("org.broadinstitute.");
        if qualified && !class.contains(' ') {
            return failure(class, rest);
        }
    }
    failure("GATKException", message)
}

/// `Mutect2Engine.MIN_TAIL_QUALITY`.
const MIN_TAIL_QUALITY: u8 = 9;

/// `Mutect2Engine.referenceModelForNoVariation(region)`: nothing outside reference-confidence
/// mode; otherwise the region finalized as Mutect2 finalizes it for this (soft clips dropped, no
/// overlap correction) and a somatic reference-confidence record for each base of its span.
fn reference_model_for_no_variation(
    mut region: AssemblyRegion,
    context: &RegionContext<'_>,
) -> Result<Vec<VariantContext>, Mutect2Error> {
    if !context.arguments.emit_reference_confidence {
        return Ok(Vec::new());
    }
    finalize_region(
        &mut region,
        &FinalizeArguments {
            error_correct_reads: false,
            dont_use_soft_clipped_bases: true,
            min_tail_quality: MIN_TAIL_QUALITY,
            correct_overlapping_base_qualities: false,
            soft_clip_low_quality_ends: false,
            override_softclip_fragment_check: false,
            track_hardclipped_reads: false,
            headerless_reads: false,
            record_softclip_span: true,
        },
        context.header,
        context.samples,
    )
    .map_err(|e| calling(format!("{e:?}")))?;
    let padded = region.padded_span().clone();
    let ref_bases = &context
        .contig_bases
        .bases(padded.start, padded.end)
        .map_err(calling)?;
    somatic_ref_confidence(
        ref_bases,
        region.span(),
        padded.start,
        region.reads(),
        &[],
        context,
    )
}

/// `calculateRefConfidence` under the somatic model, which takes exactly one sample.
fn somatic_ref_confidence(
    ref_bases: &[u8],
    span: &SimpleInterval,
    padded_start: i32,
    evidence: &[BamRecord],
    calls: &[VariantContext],
    context: &RegionContext<'_>,
) -> Result<Vec<VariantContext>, Mutect2Error> {
    if context.samples.len() != 1 {
        return Err(failure(
            "java.lang.IllegalArgumentException",
            format!(
                "readLikelihoods must contain exactly one sample but it contained {}",
                context.samples.len()
            ),
        ));
    }
    calculate_somatic_ref_confidence(
        ref_bases,
        span,
        padded_start,
        evidence.iter().collect(),
        &context.samples[0],
        calls,
        &context.arguments.somatic_ref_confidence,
    )
    .map_err(|e| match e {
        EngineError::Limitation(what) => failure("PortLimitation", what),
        EngineError::Runtime { class, message } => failure(&class, message),
    })
}

/// What `callRegion` has once the likelihoods are in hand: the calls already, when it stopped
/// before genotyping, or what genotyping reads.
enum Prepared {
    Done(Vec<VariantContext>),
    Genotype(Box<ToGenotype>),
}

/// [`genotype_region`]'s inputs.
struct ToGenotype {
    region: AssemblyRegion,
    likelihoods: AlleleLikelihoods<BamRecord, Haplotype>,
    haplotypes: Vec<Haplotype>,
    initial_haplotypes: Vec<Haplotype>,
    assembly: gatk_engine::assembly_result_set::AssemblyResultSet,
    ref_loc: SimpleInterval,
    reference_haplotype: Haplotype,
    genotyping_region: AssemblyRegion,
    trimmed: gatk_engine::assembly_region_trimmer::TrimResult,
    given: Vec<Event>,
}

/// The part of `Mutect2Engine.callRegion` before genotyping, which draws from no generator and
/// writes nowhere but `--debug-assembly-variants-out`'s queue: what may run off the calling thread.
fn prepare_region(
    mut region: AssemblyRegion,
    context: &RegionContext<'_>,
) -> Result<Prepared, Mutect2Error> {
    let arguments = context.arguments;
    // `cleanOverlappingReadPairs(..., false, pcrSnvQual / 2, pcrIndelQual / 2)`.
    let mut reads = region.take_reads();
    clean_overlapping_read_pairs_with_indels(
        &mut reads,
        context.samples,
        context.header,
        false,
        Some((arguments.pcr_snv_qual / 2) as u8),
        Some((arguments.pcr_indel_qual / 2) as u8),
    )
    .map_err(|e| calling(format!("{e:?}")))?;
    region
        .add_all(reads, context.header)
        .map_err(|e| calling(format!("{e:?}")))?;
    if !region.is_active() || region.reads().is_empty() {
        return reference_model_for_no_variation(region, context).map(Prepared::Done);
    }
    remove_unmarked_duplicates(&mut region, context.header);
    // The given events: the usable records over the padded span, split, wherever they start.
    let given = match &arguments.given_alleles {
        Some(alleles) => crate::given_alleles::given_events(
            alleles,
            &region.span().contig,
            region.padded_span(),
            i32::MIN,
        )
        .map_err(calling)?,
        None => Vec::new(),
    };

    let mut untrimmed = assemble_reads(
        &mut region,
        context.assembly,
        context.header,
        context.samples,
        context.contig_bases,
        context.assembler,
        &SmithWatermanJavaAligner,
    )
    .map_err(|e| match e {
        // An exception the reference throws as it is, `class: message`.
        crate::hc_region::RegionAssemblyError::Calling(message)
            if message.split_once(": ").is_some_and(|(class, _)| {
                (class.starts_with("org.broadinstitute.") || class.starts_with("java.lang."))
                    && !class.contains(' ')
            }) =>
        {
            let (class, rest) = message.split_once(": ").expect("just checked");
            failure(class, rest)
        }
        e => calling(format!("{e:?}")),
    })?;
    // `addAssembledVariantsToEventMapOutput`.
    if let Some(queue) = context.assembly_variants {
        for event in untrimmed
            .variation_events(arguments.max_mnp_distance)
            .map_err(|e| calling(format!("{e:?}")))?
        {
            queue.lock().expect("a sink").add_event(&event);
        }
    }
    let mut events = untrimmed
        .variation_events(arguments.max_mnp_distance)
        .map_err(|e| calling(format!("{e:?}")))?;
    // `goodAndBadPileupEvents`: the good events join the trimmer's, the bad ones are not taken
    // out of them.
    let (good_pileup_events, _) = crate::pileup_based_alleles::good_and_bad_pileup_events(
        &region.span().contig,
        crate::pileup_based_alleles::region_loci(context.pileup_loci, &region),
        &arguments.pileup_detection,
        context.contig_bases,
    )
    .map_err(calling)?;
    if !good_pileup_events.is_empty() {
        events =
            crate::pileup_based_alleles::events_for_trimming(&events, &good_pileup_events, &[]);
    }
    if !given.is_empty() {
        events = crate::pileup_based_alleles::events_for_trimming(&events, &given, &[]);
    }
    let padded = region.padded_span().clone();
    let padded_bases = &context
        .contig_bases
        .bases(padded.start, padded.end)
        .map_err(calling)?;
    let trimmed = context
        .trimmer
        .trim(&region, &events, padded_bases, padded.start)
        .map_err(|e| calling(format!("{e:?}")))?;
    if trimmed.variant_span.is_none() {
        return reference_model_for_no_variation(region, context).map(Prepared::Done);
    }
    // Past here only the reference model reads the region's reads.
    let variant_region = if arguments.emit_reference_confidence {
        context
            .trimmer
            .variant_region(&trimmed, &region, context.header)
    } else {
        context
            .trimmer
            .variant_region_moving_reads(&trimmed, &mut region, context.header)
    }
    .map_err(|e| calling(format!("{e:?}")))?;
    let mut assembly = untrimmed
        .trim_to(variant_region)
        .map_err(|e| calling(format!("{e:?}")))?;
    // `addGivenAlleles`, then `injectPileupEvents`, after a `removeHaplotypesWithBadAlleles`
    // that the trimmed set's missing event maps leave without effect.
    crate::given_alleles::add_given_alleles(
        &mut assembly,
        &given,
        arguments.max_mnp_distance,
        &SmithWatermanJavaAligner,
        &arguments.assembly.haplotype_to_reference_sw,
    )
    .map_err(calling)?;
    crate::pileup_based_alleles::inject_pileup_events(
        &mut assembly,
        &region,
        &arguments.pileup_detection,
        &SmithWatermanJavaAligner,
        &arguments.assembly.haplotype_to_reference_sw,
        &good_pileup_events,
        arguments.max_mnp_distance,
    )
    .map_err(calling)?;
    if !assembly.is_variation_present() {
        return reference_model_for_no_variation(region, context).map(Prepared::Done);
    }
    // `removeReadStubs`: reads under ten bases long, soft clips included.
    let genotyping_region = assembly
        .region_for_genotyping_mut()
        .expect("a trimmed set has its region");
    // The reads go to the likelihoods; past them only the region's spans are read.
    let reads = genotyping_region.take_reads();
    let genotyping_region = genotyping_region.without_reads();

    let mut by_sample: Vec<Vec<BamRecord>> = vec![Vec::new(); context.samples.len()];
    for read in reads {
        if read.read_bases.len() < MINIMUM_READ_LENGTH_AFTER_TRIMMING {
            continue;
        }
        let sample = sample_name(&read, context.header);
        let index = context
            .samples
            .iter()
            .position(|s| Some(s) == sample.as_ref())
            .ok_or_else(|| calling("a read of no known sample"))?;
        by_sample[index].push(read);
    }
    let mut haplotypes: Vec<Haplotype> = assembly.haplotype_list().to_vec();
    let mut likelihoods = context
        .likelihood_engine
        .compute_read_likelihoods_owned(&haplotypes, context.header, context.samples, by_sample)
        .map_err(calling)?;
    likelihoods
        .switch_to_natural_log()
        .map_err(|e| calling(format!("{e:?}")))?;
    let ref_loc = assembly
        .padded_reference_loc()
        .expect("a trimmed set has its padded reference")
        .clone();
    let reference_haplotype = assembly
        .reference_haplotype()
        .expect("a trimmed set has its reference")
        .clone();
    realign_reads_to_their_best_haplotype(
        &mut likelihoods,
        &reference_haplotype,
        ref_loc.start,
        &SmithWatermanJavaAligner,
        &arguments.assembly.read_to_haplotype_sw,
    )
    .map_err(|e| calling(format!("{e:?}")))?;
    // The collapsing engine `assembleReads` built: a threshold above zero and a run longer than it
    // under the padded span.
    let threshold = arguments.flow_collapse_hmer_size;
    if threshold > 0
        && crate::haplotype_collapsing::needs_collapsing(
            &context
                .contig_bases
                .bases(padded.start, padded.end)
                .map_err(calling)?,
            threshold,
        )
    {
        let engine = crate::haplotype_collapsing::HaplotypeCollapsing {
            hmer_size_threshold: threshold,
            partial_mode: arguments.flow_collapse_partial_mode,
            full_ref: assembly.full_reference_with_padding().to_vec(),
            ref_loc: ref_loc.clone(),
            parameters: arguments.assembly.haplotype_to_reference_sw,
        };
        crate::hc_region::uncollapse(
            &engine,
            &mut likelihoods,
            &mut haplotypes,
            &SmithWatermanJavaAligner,
        )
        .map_err(calling)?;
    }
    // `uncollapsedReadLikelihoods.alleles()`, which the bamout writes.
    let initial_haplotypes = match context.bamout {
        Some(_) => haplotypes.clone(),
        None => Vec::new(),
    };
    // `AlleleFilteringMutect`, on the natural-log matrix.
    if let Some(filter) = &arguments.filter_alleles {
        let alt_pseudocount = if arguments.min_af == 0.0 {
            1.0
        } else {
            1.0 - std::f64::consts::LN_2 / jmath::math::log(arguments.min_af)
        };
        let filtered = crate::allele_filtering::filter_alleles(
            &likelihoods,
            assembly.full_reference_with_padding(),
            &ref_loc,
            arguments.max_mnp_distance,
            filter,
            crate::allele_filtering::FilterModel::Somatic {
                ref_pseudocount: 1.0,
                alt_pseudocount,
            },
        )
        .map_err(calling)?;
        likelihoods = filtered.likelihoods;
        likelihoods.set_filtered_haplotype_count(filtered.filtered_haplotype_count);
        haplotypes = (0..likelihoods.number_of_alleles())
            .filter_map(|index| likelihoods.get_allele(index).cloned())
            .collect();
    }
    Ok(Prepared::Genotype(Box::new(ToGenotype {
        region,
        likelihoods,
        haplotypes,
        initial_haplotypes,
        assembly,
        ref_loc,
        reference_haplotype,
        genotyping_region,
        trimmed,
        given,
    })))
}

/// The rest of `Mutect2Engine.callRegion`, in region order: genotyping, which draws from
/// `random`, the bamout and the reference confidence.
fn genotype_region(
    prepared: Prepared,
    context: &RegionContext<'_>,
    records: &RegionRecords,
    random: &mut JavaRandom,
) -> Result<Vec<VariantContext>, Mutect2Error> {
    let ToGenotype {
        region,
        likelihoods,
        mut haplotypes,
        initial_haplotypes,
        assembly,
        ref_loc,
        reference_haplotype,
        genotyping_region,
        trimmed,
        given,
    } = match prepared {
        Prepared::Done(calls) => return Ok(calls),
        Prepared::Genotype(g) => *g,
    };
    let arguments = context.arguments;
    let padded = region.padded_span().clone();
    let bases = context
        .contig_bases
        .bases(padded.start, padded.end)
        .map_err(calling)?;
    let window = (i64::from(padded.start), &bases[..]);
    // Kept for the reference model, the only one to read them once genotyping has the matrix.
    let realigned: Vec<BamRecord> = if arguments.emit_reference_confidence {
        likelihoods.sample_evidence(0).unwrap_or(&[]).to_vec()
    } else {
        Vec::new()
    };
    // The bamout reads the matrix as genotyping receives it, before any normalization.
    let mut bamout_tags = context.bamout.map(|_| {
        (
            crate::hc_genotyping::BamoutTags::default(),
            likelihoods.clone(),
        )
    });
    let calls = call_mutations(
        likelihoods,
        &mut haplotypes,
        assembly.full_reference_with_padding(),
        &ref_loc,
        genotyping_region.span(),
        window,
        context,
        records,
        random,
        &given,
        bamout_tags.as_mut().map(|(tags, _)| tags),
    )?;
    // `writeBamOutput(uncollapsedReadLikelihoods.alleles(), paddedReferenceLoc,
    // subsettedReadLikelihoodsFinal, calledHaplotypes, regionForGenotyping.getSpan())`.
    if let (Some(writer), Some((tags, scored))) = (context.bamout, &bamout_tags) {
        let called: Vec<Haplotype> = tags.called.iter().map(|&h| haplotypes[h].clone()).collect();
        writer
            .lock()
            .expect("a sink")
            .write_region(
                &initial_haplotypes,
                &ref_loc,
                &called,
                None,
                scored,
                genotyping_region.span(),
                &|sample, index| tags.supported_for(sample, index).map(str::to_string),
            )
            .map_err(calling)?;
    }
    if !arguments.emit_reference_confidence {
        return Ok(calls);
    }
    // `containsCalls`: a genotype with any allele called.
    let contains_calls = calls.iter().any(|call| {
        call.genotypes
            .iter()
            .any(|g| g.alleles.iter().any(|a| !a.is_no_call()))
    });
    if !contains_calls {
        return reference_model_for_no_variation(region, context);
    }
    // The left flank, the genotyping region base by base with its calls, then the right flank.
    let left = context
        .trimmer
        .non_variant_left_flank_region(&trimmed, &region, context.header)
        .map_err(|e| calling(format!("{e:?}")))?;
    let right = context
        .trimmer
        .non_variant_right_flank_region(&trimmed, &region, context.header)
        .map_err(|e| calling(format!("{e:?}")))?;
    let mut result = Vec::new();
    if let Some(flank) = left {
        result.extend(reference_model_for_no_variation(flank, context)?);
    }
    result.extend(somatic_ref_confidence(
        &reference_haplotype.bases(),
        genotyping_region.span(),
        // The trimmed reference haplotype spans the genotyping region's padded span.
        genotyping_region.padded_span().start,
        &realigned,
        &calls,
        context,
    )?);
    if let Some(flank) = right {
        result.extend(reference_model_for_no_variation(flank, context)?);
    }
    Ok(result)
}

/// `removeUnmarkedDuplicates`: among paired reads whose mate maps far away or to another contig,
/// grouped by sample and signed unclipped start, every read of a minority mate contig and all but
/// the first of a majority one.
fn remove_unmarked_duplicates(region: &mut AssemblyRegion, header: &SamHeader) {
    let mut groups: Vec<(DuplicateKey, Vec<usize>)> = Vec::new();
    for (i, r) in region.reads().iter().enumerate() {
        let candidate = read::is_paired(r)
            && !read::mate_is_unmapped(r)
            && (r.mate_reference_index != r.reference_index
                || read::fragment_length(r).abs() > HUGE_FRAGMENT_LENGTH);
        if !candidate {
            continue;
        }
        let sign = if read::is_first_of_pair(r) { 1 } else { -1 };
        let key = (
            sample_name(r, header),
            sign * read_utils::unclipped_start(r),
        );
        match groups.iter_mut().find(|(k, _)| *k == key) {
            Some((_, list)) => list.push(i),
            None => groups.push((key, vec![i])),
        }
    }
    let mut duplicates: Vec<BamRecord> = Vec::new();
    for (_, list) in &groups {
        let mut by_contig: Vec<(i32, Vec<usize>)> = Vec::new();
        for &i in list {
            let contig = region.reads()[i].mate_reference_index;
            match by_contig.iter_mut().find(|(c, _)| *c == contig) {
                Some((_, members)) => members.push(i),
                None => by_contig.push((contig, vec![i])),
            }
        }
        for (_, members) in by_contig {
            let skip = usize::from(members.len() > list.len() / 2);
            duplicates.extend(
                members
                    .into_iter()
                    .skip(skip)
                    .map(|i| region.reads()[i].clone()),
            );
        }
    }
    // `reads.removeAll` compares contents, so a record the file holds twice loses the copy that was
    // to be kept as well.
    region.retain_reads(|read| !duplicates.contains(read));
}

/// A duplicate group's key: the sample and the signed unclipped start.
type DuplicateKey = (Option<String>, i32);

/// A likelihood matrix as `[allele][evidence]`.
pub(crate) type Matrix = Vec<Vec<f64>>;

/// `SomaticGenotypingEngine.callMutations`, with no given
/// alleles, germline resource or panel of normals.
#[allow(clippy::too_many_arguments)]
fn call_mutations(
    mut log_read_likelihoods: AlleleLikelihoods<BamRecord, Haplotype>,
    haplotypes: &mut [Haplotype],
    reference: &[u8],
    ref_loc: &SimpleInterval,
    window: &SimpleInterval,
    reference_window: (i64, &[u8]),
    context: &RegionContext<'_>,
    records: &RegionRecords,
    random: &mut JavaRandom,
    given: &[Event],
    mut bamout: Option<&mut crate::hc_genotyping::BamoutTags>,
) -> Result<Vec<VariantContext>, Mutect2Error> {
    let arguments = context.arguments;
    let illegal = |e: String| failure("IllegalArgumentException", e);
    build_event_maps_for_haplotypes(haplotypes, reference, ref_loc, arguments.max_mnp_distance)
        .map_err(|e| illegal(e.message()))?;
    let starts: Vec<i32> = event_start_positions(haplotypes)
        .map_err(|e| illegal(e.message()))?
        .into_iter()
        .filter(|&loc| window.start <= loc && loc <= window.end)
        .collect();
    if arguments.phred_scaled_global_read_mismapping_rate > 0.0 {
        let cap =
            -arguments.phred_scaled_global_read_mismapping_rate * std::f64::consts::LN_10 / 10.0;
        log_read_likelihoods
            .normalize_likelihoods(cap, true)
            .map_err(|e| illegal(format!("{e:?}")))?;
    }
    let fragments = log_read_likelihoods
        .group_by_fragment_with(arguments.independent_mates)
        .map_err(|e| illegal(format!("{e:?}")))?;
    let has_normal = !arguments.normal_samples.is_empty();
    let contig_length = context.contig_bases.length();
    let alt_pseudocount = if arguments.min_af == 0.0 {
        1.0
    } else {
        1.0 - std::f64::consts::LN_2 / jmath::math::log(arguments.min_af)
    };

    let mut potential: Vec<Event> = Vec::new();
    let mut called: Vec<usize> = Vec::new();
    let mut calls: Vec<VariantContext> = Vec::new();
    for loc in starts {
        let events = variants_from_active_haplotypes(loc, haplotypes, false)
            .map_err(|e| illegal(format!("{e:?}")))?;
        let Some(merged) =
            make_merged_variant_context(&events).map_err(|e| illegal(format!("{e:?}")))?
        else {
            continue;
        };
        // `ReferenceConfidenceUtils.addNonRefSymbolicAllele`: `<NON_REF>` joins the merged context.
        // The mapper skips symbolic alleles, so the marginalized matrices lack it until
        // `addNonReferenceAllele` adds its row, each read's median of the non-best alleles.
        let mut merged = merged;
        if arguments.emit_reference_confidence {
            merged
                .alleles
                .push(Allele::from_str("<NON_REF>", false).expect("a symbolic allele"));
        }
        let mapper = create_allele_mapper(&merged, loc, haplotypes, true)
            .map_err(|e| illegal(format!("{e:?}")))?;
        let new_to_old: Vec<(Allele, Vec<Haplotype>)> = mapper
            .iter()
            .map(|(allele, indices)| {
                (
                    allele.clone(),
                    indices.iter().map(|&h| haplotypes[h].clone()).collect(),
                )
            })
            .collect();
        let overlap = SimpleInterval::new(&merged.contig, merged.start, merged.end)
            .and_then(|span| {
                span.expand_within_contig(arguments.informative_read_overlap_margin, contig_length)
            })
            .ok_or_else(|| illegal("no overlap interval".to_string()))?;
        let contig_index = context
            .header
            .sequences
            .iter()
            .position(|s| s.name == overlap.contig)
            .map(|i| i as i32);
        let mut log_likelihoods = fragments
            .marginalize_retaining(&new_to_old, |f: &Fragment| {
                Some(f.contig_index) == contig_index
                    && f.start <= overlap.end
                    && overlap.start <= f.end
            })
            .map_err(|e| illegal(format!("{e:?}")))?;
        if arguments.emit_reference_confidence {
            log_likelihoods.add_non_reference_allele();
        }

        let alleles: Vec<Allele> = (0..log_likelihoods.number_of_alleles())
            .map(|a| log_likelihoods.get_allele(a).expect("an allele").clone())
            .collect();
        let ref_index = alleles
            .iter()
            .position(Allele::is_reference)
            .ok_or_else(|| illegal("No ref allele found in likelihoods".to_string()))?;
        let is_normal = |s: usize| {
            let name = log_likelihoods.get_sample(s).expect("a sample");
            arguments.normal_samples.contains(name)
        };
        let samples = log_likelihoods.number_of_samples();
        let tumor_matrix =
            combined_matrix(&log_likelihoods, (0..samples).filter(|&s| !is_normal(s)));
        let normal_matrix =
            combined_matrix(&log_likelihoods, (0..samples).filter(|&s| is_normal(s)));
        let tumor_log_odds = somatic_log_odds(&tumor_matrix, ref_index, alt_pseudocount)?;
        let normal_log_odds = diploid_alt_log_odds(&normal_matrix, ref_index)?;
        let normal_artifact_log_odds =
            somatic_log_odds(&normal_matrix, ref_index, alt_pseudocount)?;

        let normal_threshold = arguments.normal_log_odds;
        // `allelesConsistentWithGivenAlleles(givenAlleles, mergedVC)`: kept whatever their odds.
        let forced = crate::given_alleles::alleles_consistent_with_given_alleles(
            given,
            &merged.alleles[0],
            &merged.alleles[1..],
        );
        let is_forced = |a: usize| forced.contains(&alleles[a]);
        let tumor_alts: Vec<usize> = merged_alternates(&merged.alleles, &alleles)
            .into_iter()
            .filter(|&a| is_forced(a) || tumor_log_odds[&a] > arguments.emission_log_odds)
            .collect();
        let to_genotype: Vec<usize> = tumor_alts
            .iter()
            .copied()
            .filter(|&a| {
                is_forced(a)
                    || !has_normal
                    || arguments.consider_germline_active
                    || normal_log_odds[&a] > normal_threshold
            })
            .collect();
        for &a in &merged_alternates(&merged.alleles, &alleles) {
            if tumor_log_odds[&a] > arguments.emission_log_odds
                && (!has_normal || normal_log_odds[&a] > normal_threshold)
            {
                let event = Event::new(
                    &merged.contig,
                    merged.start,
                    alleles[ref_index].clone(),
                    alleles[a].clone(),
                )
                .map_err(|e| illegal(e.message()))?;
                if !potential.contains(&event) {
                    potential.push(event);
                }
            }
        }
        if to_genotype.is_empty() {
            continue;
        }

        let emitted: Vec<usize> = std::iter::once(ref_index)
            .chain(tumor_alts.iter().copied())
            .collect();
        let emitted_alleles: Vec<Allele> = emitted.iter().map(|&a| alleles[a].clone()).collect();
        let mut vc = VariantContext::new(
            &merged.contig,
            i64::from(merged.start),
            emitted_alleles.clone(),
        );
        vc.stop = i64::from(merged.end);
        // `MathUtils.logToLog10`: `ln * LOG10_E`, which is not always `ln / ln(10)` in the last bit.
        let log10 = |x: f64| x * jmath::math::log10(std::f64::consts::E);
        let doubles =
            |values: Vec<f64>| Value::List(values.into_iter().map(Value::Double).collect());
        // `getNegativeLogPopulationAFAnnotation`, from `featureContext.getValues(germline, loc)`:
        // the region's records that START at the call, not every one overlapping it.
        let found = records.germline.as_ref().map_err(Clone::clone)?;
        let germline: Vec<&VariantContext> = (found.iter())
            .filter(|vc| vc.start == i64::from(merged.start))
            .collect();
        let frequencies =
            germline_alt_allele_frequencies(&emitted_alleles, &germline, arguments.default_af)?;
        vc.attributes.push((
            "POPAF".to_string(),
            doubles(
                frequencies
                    .into_iter()
                    .map(|f| -jmath::math::log10(f))
                    .collect(),
            ),
        ));
        vc.attributes.push((
            "TLOD".to_string(),
            doubles(
                tumor_alts
                    .iter()
                    .map(|a| log10(tumor_log_odds[a]))
                    .collect(),
            ),
        ));
        if has_normal {
            vc.attributes.push((
                "NALOD".to_string(),
                doubles(
                    tumor_alts
                        .iter()
                        .map(|a| log10(normal_artifact_log_odds[a]))
                        .collect(),
                ),
            ));
            vc.attributes.push((
                "NLOD".to_string(),
                doubles(
                    tumor_alts
                        .iter()
                        .map(|a| log10(normal_log_odds[a]))
                        .collect(),
                ),
            ));
        }
        // `featureContext.getValues(pon, mergedVC.getStart())`: a panel record STARTING there.
        let panel = records.panel_of_normals.as_ref().map_err(Clone::clone)?;
        if panel.iter().any(|vc| vc.start == i64::from(merged.start)) {
            vc.attributes.push(("PON".to_string(), Value::Bool(true)));
        }
        vc.genotypes = GenotypesContext::new(genotypes(
            &log_likelihoods,
            &emitted,
            &alleles,
            ref_index,
            &arguments.normal_samples,
        )?);

        let (trimmed_call, trim_map) = trim_alleles(&vc).map_err(illegal)?;
        // `Collectors.toMap`, a `HashMap`: the marginalised matrices list their alleles in
        // `Allele.hashCode` order, not the call's, and an annotation that reads the matrix by row
        // (`AllelePseudoDepth`, `BaseQualityHistogram`) writes them in that order.
        let order = gatk_annotation::depth_per_allele::marginalisation_order(
            &trim_map.iter().map(|(a, _)| a.clone()).collect::<Vec<_>>(),
        );
        let trim_map: Vec<(Allele, Vec<Allele>)> = order
            .iter()
            .filter_map(|allele| trim_map.iter().find(|(a, _)| a == allele).cloned())
            .collect();
        let trimmed_fragments = log_likelihoods
            .marginalize(&trim_map)
            .map_err(|e| illegal(format!("{e:?}")))?;
        let mut read_alleles = log_read_likelihoods
            .marginalize_retaining(&new_to_old, |r: &BamRecord| {
                overlap.overlaps(&overlap.contig, read_utils::start(r), read_utils::end(r))
            })
            .map_err(|e| illegal(format!("{e:?}")))?;
        if arguments.emit_reference_confidence {
            read_alleles.add_non_reference_allele();
        }
        let trimmed_reads = read_alleles
            .marginalize(&trim_map)
            .map_err(|e| illegal(format!("{e:?}")))?;
        let site = Site {
            likelihoods: &trimmed_reads,
            window: reference_window,
            overlaps: Vec::new(),
            dbsnp: None,
            resources: Vec::new(),
            // `Optional.of(logFragmentLikelihoods)`, the region's fragment-by-haplotype matrix.
            haplotypes: Some(crate::variant_annotator_engine::HaplotypeMatrix::Fragments(
                &fragments,
                &*haplotypes,
            )),
        };
        let annotated = context
            .annotator
            .annotate_context_somatic(&trimmed_call, &site, &trimmed_fragments, random)
            .map_err(|e| match e {
                EngineError::Limitation(what) => failure("PortLimitation", what),
                EngineError::Runtime { class, message } => failure(&class, message),
            })?;
        // `permutectTrainingDatasetEngines` then `permutectTestDatasetEngines`, `addData`.
        if let Some(permutect) = &arguments.permutect {
            let haplotype_refs: Vec<&Haplotype> = haplotypes.iter().collect();
            permutect
                .lock()
                .expect("a sink")
                .add_data(
                    reference_window,
                    &annotated,
                    &trimmed_call,
                    &trimmed_reads,
                    &fragments,
                    &haplotype_refs,
                )
                .map_err(|e| failure(&e.class, e.message))?;
        }
        // `annotateReadLikelihoodsWithSupportedAlleles(trimmedCall, trimmedLikelihoods,
        // Fragment::getReads)`, for the bamout.
        if let Some(tags) = bamout.as_deref_mut() {
            tags.add_supported_alleles(
                &trimmed_call,
                &trimmed_fragments,
                |fragment| &fragment.reads,
                &log_read_likelihoods,
            )
            .map_err(|e| illegal(format!("{e:?}")))?;
        }
        for allele in &vc.alleles {
            if let Some((_, indices)) = mapper.iter().find(|(a, _)| a == allele) {
                for &h in indices {
                    if !called.iter().any(|&c| haplotypes[c] == haplotypes[h]) {
                        called.push(h);
                    }
                }
            }
        }
        calls.push(annotated);
    }

    if let Some(tags) = bamout {
        tags.called = called.clone();
    }
    let called_haplotypes: Vec<&Haplotype> = called.iter().map(|&h| &haplotypes[h]).collect();
    let output = phase_calls(calls, &called_haplotypes).map_err(|e| match e {
        EngineError::Limitation(what) => failure("PortLimitation", what),
        EngineError::Runtime { class, message } => failure(&class, message),
    })?;

    // The haplotype each read supports best, counted.
    let mut support = vec![0usize; log_read_likelihoods.number_of_alleles()];
    for best in log_read_likelihoods.best_alleles_breaking_ties(None) {
        if let Some(allele) = &best.allele {
            if let Some(index) = log_read_likelihoods.index_of_allele(allele) {
                support[index] += 1;
            }
        }
    }
    let likelihood_haplotypes: Vec<&Haplotype> = (0..log_read_likelihoods.number_of_alleles())
        .map(|a| {
            let allele = log_read_likelihoods.get_allele(a).expect("a haplotype");
            haplotypes
                .iter()
                .find(|h| *h == allele)
                .expect("the likelihoods' haplotypes are the assembly's")
        })
        .collect();
    let mut annotated = Vec::with_capacity(output.len());
    for mut call in output {
        let mut counts: Vec<i64> = Vec::new();
        for alt in call.alternate_alleles() {
            let event = Event::new(
                &call.contig,
                call.start as i32,
                call.alleles[0].clone(),
                alt.clone(),
            )
            .map_err(|e| illegal(e.message()))?;
            let mut carrying: Vec<usize> = (0..likelihood_haplotypes.len())
                .filter(|&h| {
                    likelihood_haplotypes[h]
                        .event_map()
                        .is_some_and(|map| map.events().any(|e| *e == event))
                })
                .collect();
            if carrying.is_empty() {
                continue;
            }
            carrying.sort_by(|a, b| support[*b].cmp(&support[*a]));
            let best = likelihood_haplotypes[carrying[0]];
            let count = best
                .event_map()
                .map(|map| map.events().filter(|e| potential.contains(e)).count())
                .unwrap_or(0);
            counts.push(count as i64);
        }
        call.attributes.push((
            "ECNTH".to_string(),
            Value::List(counts.into_iter().map(Value::Int).collect()),
        ));
        call.attributes
            .push(("ECNT".to_string(), Value::Int(potential.len() as i64)));
        annotated.push(call);
    }
    Ok(annotated)
}

/// The alternates of the merged context, as indices into the matrix's alleles.
fn merged_alternates(merged: &[Allele], alleles: &[Allele]) -> Vec<usize> {
    merged
        .iter()
        .filter(|a| !a.is_reference())
        .filter_map(|a| alleles.iter().position(|b| b == a))
        .collect()
}

/// `combinedLikelihoodMatrix`: the samples' evidence side by side.
fn combined_matrix(
    likelihoods: &AlleleLikelihoods<Fragment>,
    samples: impl Iterator<Item = usize>,
) -> Matrix {
    let alleles = likelihoods.number_of_alleles();
    let mut matrix: Matrix = vec![Vec::new(); alleles];
    for s in samples {
        for r in 0..likelihoods.sample_evidence_count(s) {
            for (a, row) in matrix.iter_mut().enumerate() {
                row.push(likelihoods.value(s, a, r));
            }
        }
    }
    matrix
}

fn column(matrix: &Matrix, r: usize) -> Vec<f64> {
    matrix.iter().map(|row| row[r]).collect()
}

fn evidence_count(matrix: &Matrix) -> usize {
    matrix.first().map_or(0, Vec::len)
}

fn numerical(e: impl std::fmt::Debug) -> Mutect2Error {
    failure("IllegalArgumentException", format!("{e:?}"))
}

/// `SomaticLikelihoodsEngine.logEvidence`.
pub(crate) fn log_evidence(matrix: &Matrix, prior: &[f64]) -> Result<f64, Mutect2Error> {
    let posterior = allele_fractions_posterior(matrix, prior, None)
        .map_err(numerical)?
        .values;
    let prior_contribution = log_dirichlet_normalization(prior);
    let posterior_contribution = -log_dirichlet_normalization(&posterior);
    let log_fractions =
        effective_log_multinomial_weights(&posterior).ok_or_else(|| numerical("digamma"))?;
    let mut rest = 0.0;
    for r in 0..evidence_count(matrix) {
        let read = column(matrix, r);
        let responsibilities =
            posteriors(&log_fractions, &read).ok_or_else(|| numerical("posteriors"))?;
        let entropy: f64 = responsibilities
            .iter()
            .map(|&x| {
                if x < 1e-8 {
                    0.0
                } else {
                    x * jmath::math::log(x)
                }
            })
            .fold(0.0, |acc, v| acc + v);
        let mut likelihood = 0.0;
        for (l, p) in read.iter().zip(&responsibilities) {
            likelihood += if *p < 1.0e-10 { 0.0 } else { l * p };
        }
        rest += likelihood - entropy;
    }
    Ok(prior_contribution + posterior_contribution + rest)
}

/// `somaticLogOdds`: per alternate, the log evidence with every allele less the log evidence
/// without that one, an empty matrix counting zero.
fn somatic_log_odds(
    matrix: &Matrix,
    ref_index: usize,
    alt_pseudocount: f64,
) -> Result<HashMap<usize, f64>, Mutect2Error> {
    let pseudocounts = |n: usize| -> Vec<f64> {
        (0..n)
            .map(|i| if i == 0 { 1.0 } else { alt_pseudocount })
            .collect()
    };
    let empty = evidence_count(matrix) == 0;
    let with_all = if empty {
        0.0
    } else {
        log_evidence(matrix, &pseudocounts(matrix.len()))?
    };
    let mut lods = HashMap::new();
    for a in (0..matrix.len()).filter(|&a| a != ref_index) {
        let without: Matrix = matrix
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != a)
            .map(|(_, row)| row.clone())
            .collect();
        let with_out = if empty {
            0.0
        } else {
            log_evidence(&without, &pseudocounts(without.len()))?
        };
        lods.insert(a, with_all - with_out);
    }
    Ok(lods)
}

/// `diploidAltLogOdds`: per alternate, the hom-ref log likelihood less the het one.
fn diploid_alt_log_odds(
    matrix: &Matrix,
    ref_index: usize,
) -> Result<HashMap<usize, f64>, Mutect2Error> {
    let reads = evidence_count(matrix);
    let mut hom_ref = 0.0;
    for value in &matrix[ref_index][..reads] {
        hom_ref += value;
    }
    let log_one_half = -std::f64::consts::LN_2;
    let mut result = HashMap::new();
    for a in (0..matrix.len()).filter(|&a| a != ref_index) {
        let mut het = 0.0;
        for (reference, alternate) in matrix[ref_index][..reads].iter().zip(&matrix[a][..reads]) {
            het += log_sum_exp(&[*reference, *alternate]).map_err(numerical)? + log_one_half;
        }
        result.insert(a, hom_ref - het);
    }
    Ok(result)
}

/// `addGenotypes`: per sample, the emitted alleles' effective counts as `AD` and the posterior
/// mean allele fractions as `AF`; a normal is hom-ref, a tumor carries every emitted allele.
fn genotypes(
    likelihoods: &AlleleLikelihoods<Fragment>,
    emitted: &[usize],
    alleles: &[Allele],
    ref_index: usize,
    normal_samples: &[String],
) -> Result<Vec<Genotype>, Mutect2Error> {
    let mut out = Vec::new();
    for s in 0..likelihoods.number_of_samples() {
        let sample = likelihoods.get_sample(s).expect("a sample").clone();
        let evidence = likelihoods.sample_evidence_count(s);
        let matrix: Matrix = emitted
            .iter()
            .map(|&a| (0..evidence).map(|r| likelihoods.value(s, a, r)).collect())
            .collect();
        let mut counts = vec![0.0; emitted.len()];
        for r in 0..evidence {
            let normalized =
                normalize_from_log_to_linear_space(&column(&matrix, r)).map_err(numerical)?;
            for (slot, value) in counts.iter_mut().zip(normalized) {
                *slot += value;
            }
        }
        let flat = vec![1.0; emitted.len()];
        let posterior = if evidence == 0 {
            flat.clone()
        } else {
            allele_fractions_posterior(&matrix, &flat, None)
                .map_err(numerical)?
                .values
        };
        let total: f64 = posterior.iter().sum();
        let means: Vec<f64> = posterior.iter().map(|p| p / total).collect();
        let reference = alleles[ref_index].clone();
        let genotype_alleles = if normal_samples.contains(&sample) {
            vec![reference.clone(), reference]
        } else {
            emitted.iter().map(|&a| alleles[a].clone()).collect()
        };
        let mut genotype = Genotype::new(&sample, genotype_alleles);
        genotype.ad = Some(
            counts
                .iter()
                .map(|&x| jmath::fast_math::round(x) as i32)
                .collect(),
        );
        genotype.extended.push((
            "AF".to_string(),
            Value::List(means[1..].iter().map(|&m| Value::Double(m)).collect()),
        ));
        out.push(genotype);
    }
    Ok(out)
}

/// `GATKVariantContextUtils.trimAlleles(vc, true, true)`, with the trimmed-to-untrimmed allele
/// map the likelihoods are marginalized through.
#[allow(clippy::type_complexity)]
pub(crate) fn trim_alleles(
    vc: &VariantContext,
) -> Result<(VariantContext, Vec<(Allele, Vec<Allele>)>), String> {
    let identity: Vec<(Allele, Vec<Allele>)> = vc
        .alleles
        .iter()
        .map(|a| (a.clone(), vec![a.clone()]))
        .collect();
    let span_del = |a: &Allele| a.display_string() == "*";
    if vc.alleles.len() <= 1 || vc.alleles.iter().any(|a| a.len() == 1 && !span_del(a)) {
        return Ok((vc.clone(), identity));
    }
    let comparable: Vec<&Allele> = vc
        .alleles
        .iter()
        .filter(|a| !a.is_symbolic() && !span_del(a))
        .collect();
    let owned: Vec<Vec<u8>> = comparable
        .iter()
        .map(|a| a.base_string().into_bytes())
        .collect();
    let sequences: Vec<&[u8]> = owned.iter().map(Vec::as_slice).collect();
    let mut ranges: Vec<IndexRange> = comparable
        .iter()
        .map(|a| IndexRange::new(0, a.len() as i32))
        .collect();
    let (left, right) =
        normalize_alleles(&sequences, &mut ranges, 0, true).map_err(|e| format!("{e:?}"))?;
    let end_trim = right;
    let start_trim = -left;
    let empty = ranges.iter().any(|r| r.size() == 0);
    let end_clip = if empty && start_trim == 0 {
        end_trim - 1
    } else {
        end_trim
    };
    let start_clip = if empty && start_trim > 0 {
        start_trim - 1
    } else {
        start_trim
    };
    let forward_end = start_clip - 1;
    if forward_end == -1 && end_clip == 0 {
        return Ok((vc.clone(), identity));
    }
    let mut map = Vec::new();
    let mut trimmed = Vec::new();
    for a in &vc.alleles {
        let new = if a.is_symbolic() || span_del(a) {
            a.clone()
        } else {
            let bases = a.base_string().into_bytes();
            Allele::create(
                &bases[(forward_end + 1) as usize..bases.len() - end_clip as usize],
                a.is_reference(),
            )
            .map_err(|e| e.to_string())?
        };
        map.push((new.clone(), vec![a.clone()]));
        trimmed.push((a.clone(), new));
    }
    let mut out = vc.clone();
    out.start = vc.start + i64::from(forward_end + 1);
    out.alleles = trimmed.iter().map(|(_, n)| n.clone()).collect();
    out.stop = out.start + out.alleles[0].len() as i64 - 1;
    let genotypes: Vec<Genotype> = vc
        .genotypes
        .iter()
        .map(|g| {
            let mut g = g.clone();
            g.alleles = g
                .alleles
                .iter()
                .map(|a| {
                    trimmed
                        .iter()
                        .find(|(old, _)| old == a)
                        .map(|(_, new)| new.clone())
                        .unwrap_or_else(|| a.clone())
                })
                .collect();
            g
        })
        .collect();
    out.genotypes = GenotypesContext::new(genotypes);
    Ok((out, map))
}

/// `Mutect2Engine.MIN_PALINDROME_SIZE`.
const MIN_PALINDROME_SIZE: i32 = 5;
/// `PalindromeArtifactClipReadTransformer.MIN_FRACTION_OF_MATCHING_BASES`.
const MIN_FRACTION_OF_MATCHING_BASES: f64 = 0.9;

/// `PalindromeArtifactClipReadTransformer.apply`, Mutect2's post-filter transformer unless
/// `--ignore-itr-artifacts`: a properly paired read whose clip or insertion on the side facing its
/// mate is, with five more bases, the reverse complement of the reference just inside the adaptor
/// boundary (nine tenths of the bases matching) has that clip hard-clipped away. `contig` finds
/// the read's contig, `None` when the dictionary does not hold it.
pub fn palindrome_artifact_clip<'a>(
    read: BamRecord,
    header: &SamHeader,
    contig: impl FnOnce() -> Option<ContigBases<'a>>,
) -> Result<BamRecord, String> {
    let Some(boundary) = read_utils::adaptor_boundary(&read) else {
        return Ok(read);
    };
    if !read::is_proper_pair(&read) {
        return Ok(read);
    }
    let elements = &read.cigar.elements;
    let (Some(first), Some(last)) = (elements.first(), elements.last()) else {
        return Ok(read);
    };
    let upstream = read.inferred_insert_size > 0;
    let clip_like = |op: htsjdk_bam::cigar::Op| {
        matches!(op, htsjdk_bam::cigar::Op::S | htsjdk_bam::cigar::Op::I)
    };
    if (upstream && !clip_like(first.op)) || (!upstream && !clip_like(last.op)) {
        return Ok(read);
    }
    let artifact = if upstream { first.length } else { last.length } as i32;
    let length = read.read_bases.len() as i32;
    let compared = (artifact + MIN_PALINDROME_SIZE).min(length);
    let ref_start = if upstream {
        boundary - compared
    } else {
        boundary + 1
    };
    let ref_end = if upstream {
        boundary - 1
    } else {
        boundary + compared
    };
    let Some(bases) = contig() else {
        return Ok(read);
    };
    if ref_start < 1 || ref_end > bases.length() {
        return Ok(read);
    }
    if (upstream && ref_start < read_utils::start(&read))
        || (!upstream && read_utils::end(&read) < ref_end)
    {
        return Ok(read);
    }
    let mut matches = 0i32;
    let mut index = if upstream { compared - 1 } else { length - 1 };
    for base in bases.bases(ref_start, ref_end)? {
        let complement = match base {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            other => other,
        };
        if usize::try_from(index)
            .ok()
            .and_then(|i| read.read_bases.get(i))
            == Some(&complement)
        {
            matches += 1;
        }
        index -= 1;
    }
    if f64::from(matches) / f64::from(compared) >= MIN_FRACTION_OF_MATCHING_BASES {
        let mut clipper = gatk_engine::clipping::ReadClipper::new(&read, Some(header));
        clipper.add_op(if upstream {
            gatk_engine::clipping::ClippingOp {
                start: 0,
                stop: artifact - 1,
            }
        } else {
            gatk_engine::clipping::ClippingOp {
                start: length - artifact,
                stop: length,
            }
        });
        clipper
            .clip_read(gatk_engine::clipping::ClippingRepresentation::HardclipBases)
            .map_err(|e| format!("{e:?}"))
    } else {
        Ok(read)
    }
}

#[cfg(test)]
mod resource_tests {
    use super::*;

    /// A file's records on two contigs, read back from up to 16,384 bases before the place sought,
    /// as an index does.
    struct Listed {
        records: Vec<VariantContext>,
        contig: String,
        at: usize,
    }

    impl IndexedRecords for Listed {
        fn seek(&mut self, contig: &str, start: i32) -> Result<(), String> {
            let window = i64::from((start - 1) >> 14 << 14) + 1;
            self.contig = contig.to_string();
            self.at = (self.records.iter())
                .position(|record| record.contig == contig && record.stop >= window)
                .unwrap_or(self.records.len());
            Ok(())
        }

        fn next(&mut self, _: i64) -> Result<Option<VariantContext>, String> {
            let record = self.records.get(self.at);
            self.at += 1;
            Ok(record
                .filter(|record| record.contig == self.contig)
                .cloned())
        }
    }

    #[test]
    fn the_records_near_a_locus_are_the_held_ones() {
        let mut random = JavaRandom::new(7);
        let mut records = Vec::new();
        for contig in ["1", "2"] {
            let mut start = 1;
            for _ in 0..3000 {
                start += i64::from(random.next_int_bound(40)) * i64::from(random.next_int_bound(9));
                // Mostly single bases, a few deletions, some of them thousands of bases long.
                let length = match random.next_int_bound(20) {
                    0 => 1 + random.next_int_bound(30),
                    1 => 1 + random.next_int_bound(5000),
                    _ => 1,
                };
                let alleles = vec![
                    Allele::create(&vec![b'A'; length as usize], true).unwrap(),
                    Allele::create(b"C", false).unwrap(),
                ];
                let mut record = VariantContext::new(contig, start, alleles);
                record.stop = start + i64::from(length) - 1;
                records.push(record);
            }
        }
        let held = Resource::held(records.clone());
        let listed = || -> Box<dyn IndexedRecords> {
            Box::new(Listed {
                records: records.clone(),
                contig: String::new(),
                at: 0,
            })
        };
        let near = Resource::near([listed(), listed()]);
        let mut found = 0;
        // Two passes over the first contig, as `isActive` and genotyping make, a contig without
        // records, then the second contig.
        for contig in ["1", "1", "3", "2"] {
            let mut start = 1;
            for _ in 0..4000 {
                start += match random.next_int_bound(200) {
                    0 => 100_000,
                    1 => -20_000,
                    2..=20 => -random.next_int_bound(1500),
                    _ => random.next_int_bound(200),
                };
                start = start.max(1);
                let end = start + random.next_int_bound(3);
                let expected = held
                    .overlapping(Asker::Activity, contig, start, end)
                    .unwrap();
                assert_eq!(
                    near.overlapping(Asker::Activity, contig, start, end)
                        .unwrap(),
                    expected,
                    "{contig}:{start}-{end}"
                );
                found += expected.len();
            }
        }
        assert!(found > 5000, "{found}");
    }
}

#[cfg(test)]
mod remove_unmarked_duplicates_tests {
    use super::*;

    #[test]
    fn a_record_the_file_holds_twice_is_not_kept() {
        let header =
            htsjdk_bam::reader::parse_header_text("@SQ\tSN:20\tLN:900\n@SQ\tSN:1\tLN:900\n");
        let left = |names: &[&str]| -> Vec<String> {
            let span = SimpleInterval::new("20", 1, 100).unwrap();
            let mut region = AssemblyRegion::new(span.clone(), span, true).unwrap();
            for name in names {
                let read = BamRecord {
                    read_name: name.to_string(),
                    // Paired, first of its pair, its mate on the other contig.
                    flags: 65,
                    reference_index: 0,
                    alignment_start: 10,
                    mate_reference_index: 1,
                    mate_alignment_start: 10,
                    cigar: htsjdk_bam::text_parse::parse_cigar("4M").unwrap(),
                    read_bases: b"ACGT".to_vec(),
                    base_qualities: vec![30; 4],
                    ..Default::default()
                };
                region.add(read, &header).unwrap();
            }
            remove_unmarked_duplicates(&mut region, &header);
            let kept = region.reads().iter();
            kept.map(|read| read.read_name.clone()).collect()
        };
        assert_eq!(left(&["a", "b"]), ["a"]);
        assert_eq!(left(&["a", "b", "b"]), ["a"]);
        assert!(left(&["a", "a"]).is_empty());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::collect_f1r2_counts::{Args, Collector};
    use crate::reference_confidence_model::tests::{header, pileups, random_bases, random_reads};
    use crate::reference_confidence_model::SomaticRefConfidence;

    /// The tool's defaults, but for what `isActive` reads.
    fn arguments(
        normal_samples: &[&str],
        initial_log_odds: f64,
        genotype_germline_sites: bool,
    ) -> Mutect2Arguments {
        Mutect2Arguments {
            region: Default::default(),
            pileup_detection: Default::default(),
            given_alleles: None,
            bamout: None,
            assembly_region_out: None,
            trimmer: Default::default(),
            assembly: Default::default(),
            likelihoods: Default::default(),
            flow_engine: None,
            flow_hmm: None,
            normal_samples: normal_samples.iter().map(|s| s.to_string()).collect(),
            initial_log_odds,
            emission_log_odds: 3.0,
            normal_log_odds: 2.2,
            pcr_snv_qual: 40,
            pcr_indel_qual: 40,
            multiple_substitution_base_qual_correction: 5.0,
            callable_depth: 10,
            genotype_germline_sites,
            consider_germline_active: genotype_germline_sites,
            min_af: 0.0,
            flow_collapse_hmer_size: 0,
            flow_collapse_partial_mode: false,
            filter_alleles: None,
            default_af: 5e-8,
            max_population_af: 0.01,
            genotype_pon_sites: false,
            f1r2: None,
            permutect: None,
            informative_read_overlap_margin: 2,
            max_mnp_distance: 1,
            phred_scaled_global_read_mismapping_rate: 45.0,
            max_suspicious_reads_per_alignment_start: 0,
            downsampling_stride: 1,
            assembler: Default::default(),
            independent_mates: false,
            emit_reference_confidence: false,
            somatic_ref_confidence: SomaticRefConfidence::from_min_af(0.0),
        }
    }

    /// Asked of the reads one after the other, every locus has the activity its pileup gives it,
    /// and the F1R2 counts are those of the pileups.
    #[test]
    fn the_reads_tell_the_activity_their_pileups_do() {
        let mut random = JavaRandom::new(5);
        let samples = ["n", "t1", "t2"];
        let header = header(&samples);
        let (mut active, mut inactive, mut alt_sites) = (0, 0, [0; 3]);
        for round in 0..36 {
            let reference = random_bases(&mut random, 400);
            let reads = random_reads(&mut random, &reference, &samples, 20 + 6 * round);
            let normal: &[&str] = match round % 3 {
                0 => &[],
                1 => &["n"],
                _ => &["n", "t2"],
            };
            let log_odds = [4.6, 0.5, -1.0, f64::NEG_INFINITY][round % 4];
            let mut arguments = arguments(normal, log_odds, round % 5 == 4);
            arguments.f1r2 = (round % 4 != 0).then(|| Args {
                min_base_quality: 10,
                ..Args::default()
            });
            let tumors = samples.iter().filter(|sample| !normal.contains(sample));
            let tumors: Vec<String> = tumors.map(|sample| sample.to_string()).collect();
            let collector = || (arguments.f1r2).map(|args| Collector::new(args, &tumors));
            let (mut f1r2, mut expected_f1r2) = (collector(), collector());
            // As the pileups have them, one sample's after the other's.
            let of = |sample: &'static str| {
                let header = &header;
                (reads.iter()).filter(move |r| sample_name(r, header).as_deref() == Some(sample))
            };
            let in_order: Vec<&BamRecord> = samples.into_iter().flat_map(of).collect();
            let interval = SimpleInterval::new("chr1", 11, 390).unwrap();
            let forced = |_: &str, position: i32| position % 97 == 0;
            let (mut tumor, mut normal) =
                (PileupQualBuffer::default(), PileupQualBuffer::default());
            let (mut callable, mut expected_callable) = (0, 0);
            let answers = activities(
                &in_order,
                &interval,
                ContigBases::Whole(&reference),
                &header,
                &arguments,
                forced,
                (&mut tumor, &mut normal),
                &mut callable,
                f1r2.as_mut(),
            )
            .unwrap();
            assert_eq!(answers.len(), 380);

            let pileups = pileups(&reads, &samples, &header);
            for (position, answer) in (interval.start..).zip(answers) {
                let context = pileups.get(&position);
                let expected = if forced("chr1", position) {
                    Activity::Known(1.0)
                } else {
                    activity(
                        context,
                        reference[position as usize - 1],
                        &header,
                        &arguments,
                        &mut tumor,
                        &mut normal,
                        &mut expected_callable,
                        expected_f1r2
                            .as_mut()
                            .map(|f1r2| (f1r2, ContigBases::Whole(&reference))),
                    )
                };
                assert_eq!(
                    answer,
                    (context.is_some(), expected),
                    "round {round}, position {position}"
                );
                match expected {
                    Activity::Known(_) => inactive += 1,
                    Activity::Unless(_) => active += 1,
                }
            }
            assert_eq!(callable, expected_callable, "round {round}");
            let files = |f1r2: &Option<Collector>| f1r2.as_ref().map(|f1r2| f1r2.files(true));
            assert_eq!(files(&f1r2), files(&expected_f1r2), "round {round}");
            for (alt_sites, sample) in alt_sites.iter_mut().zip(samples) {
                *alt_sites += (f1r2.as_ref()).map_or(0, |f1r2| f1r2.alt_table(sample).len());
            }
        }
        assert!(active > 1000 && inactive > 1000, "{active} {inactive}");
        assert!(alt_sites.iter().all(|&n| n > 20), "{alt_sites:?}");
    }
}
