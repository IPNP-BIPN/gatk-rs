//! `HaplotypeCaller` in VCF mode: the `AssemblyRegionWalker` startup around
//! [`gatk_tools::haplotype_caller::call_variants_to`], and the header `makeVCFHeader` writes.
//!
//! The reads are the input's, through `IUPACReadTransformer(true)` and then the resolved read
//! filters (`makeStandardHCReadFilters` by default); the traversal intervals are `-L`'s, or every
//! contig of the reads' dictionary. Every argument the port does not honour is refused when it is
//! set, rather than silently left at its default: GVCF output, `--alleles`, the assembler's own
//! knobs, pileup detection and the flow-based paths among them. DRAGEN mode is applied as the
//! reference applies it, while parsing ([`haplotype_caller_modes`]).

use super::*;
use gatk_annotation::catalogue;
use gatk_engine::allele_frequency_calculator::Priors;
use gatk_engine::assembly_region_iterator::AssemblyRegionArgs;
use gatk_engine::assembly_region_trimmer::TrimmerArguments;
use gatk_engine::assembly_region_walker::{WalkerError, WalkerReads, MALFORMED_READ};
use gatk_engine::pair_hmm_likelihood_engine::{
    LikelihoodEngineArguments, PairHmmImplementation, PcrErrorModel,
};
use gatk_engine::read_threading_assembler::AssemblerSettings;
use gatk_tools::genotyping_engine::{Configuration, SubsetMethod};
use gatk_tools::gvcf_blocks::{BlockCombiner, Folded, RecordLines};
use gatk_tools::haplotype_caller::{self as hc, HaplotypeCallerArguments};
use gatk_tools::haplotype_caller_engine::IsActiveArguments;
use gatk_tools::hc_genotyping::HcGenotypingArguments;
use gatk_tools::hc_region::{AssemblerArguments, RegionAssemblyArguments};
use gatk_tools::reference_confidence_model::RefRecord;
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};

/// The tool's arguments this port reads. Any other argument the tool declares, apart from the
/// read-filter plugin's, is refused when the command line sets it.
const HONOURED: &[&str] = &[
    // Allele filtering's interaction graphs, written to the working directory.
    "flow-filter-alleles-debug-graphs",
    // Read by nothing in GATK 4.6.2: --recover-dangling-heads and --use-new-qual-calculator are
    // deprecated and never consulted, and --native-pair-hmm-threads only sizes the native
    // PairHMM's thread pool.
    "recover-dangling-heads",
    "use-new-qual-calculator",
    "native-pair-hmm-threads",
    // The native PDHMM's own settings (4.7.0.0), of which its threads and its OpenMP change no
    // answer; and the ALT weighting of the active-region likelihoods.
    "native-dragen-pd-pair-hmm-threads",
    "native-dragen-pd-pair-avx-level",
    "native-dragen-pd-pair-memory-limit",
    "native-dragen-pd-pair-open-mp-settings",
    "activeregion-alt-multiplier",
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
    // Stepwise filtering with the flow aligner.
    "use-flow-aligner-for-stepwise-hc-filtering",
    // Long hmer collapsing.
    "flow-assembly-collapse-hmer-size",
    "flow-assembly-collapse-partial-mode",
    // Allele filtering before genotyping.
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
    // The engine and the walker.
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
    // The assembly region walker.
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
    // Genotyping.
    "standard-min-confidence-threshold-for-calling",
    "max-alternate-alleles",
    "max-genotype-count",
    "sample-ploidy",
    "heterozygosity",
    "indel-heterozygosity",
    "heterozygosity-stdev",
    "annotate-with-num-discovered-alleles",
    "do-not-run-physical-phasing",
    "allele-informative-reads-overlap-margin",
    "disable-spanning-event-genotyping",
    "max-mnp-distance",
    "mapping-quality-threshold-for-genotyping",
    "reference-model-deletion-quality",
    // Assembly and likelihoods.
    "min-base-quality-score",
    "dont-use-soft-clipped-bases",
    "override-fragment-softclip-check",
    "soft-clip-low-quality-ends",
    "do-not-correct-overlapping-quality",
    "pcr-indel-model",
    "phred-scaled-global-read-mismapping-rate",
    "base-quality-score-threshold",
    "pair-hmm-gap-continuation-penalty",
    "expected-mismatch-rate-for-read-disqualification",
    "enable-dynamic-read-disqualification-for-genotyping",
    "dynamic-read-disqualification-threshold",
    "disable-symmetric-hmm-normalizing",
    "disable-cap-base-qualities-to-map-quality",
    // Reference confidence.
    "emit-ref-confidence",
    "gvcf-gq-bands",
    "floor-blocks",
    "indel-size-to-eliminate-in-ref-model",
    // The read-threading assembler.
    "kmer-size",
    "dont-increase-kmer-sizes-for-cycles",
    "allow-non-unique-kmers-in-ref",
    "num-pruning-samples",
    "min-pruning",
    "adaptive-pruning",
    "adaptive-pruning-initial-error-rate",
    "pruning-lod-threshold",
    "pruning-seeding-lod-threshold",
    "max-unpruned-variants",
    "enable-legacy-graph-cycle-detection",
    "num-matching-bases-in-dangling-end-to-recover",
    "do-not-recover-dangling-branches",
    "recover-all-dangling-branches",
    "min-dangling-branch-length",
    "max-num-haplotypes-in-population",
    // Read by the linked de Bruijn graph's haplotype search alone.
    "disable-artificial-haplotype-recovery",
    // The variant resources: the overlap annotator's inputs and the reference-confidence priors.
    "dbsnp",
    "comparison",
    "population-callset",
    "ploidy-regions",
    "num-reference-samples-if-no-call",
    // Genotyping options.
    "all-site-pls",
    "output-mode",
    "genotype-assignment-method",
    "use-posteriors-to-calculate-qual",
    // Without contamination the filtered read map is the genotyping one either way.
    "use-filtered-reads-for-annotations",
    "contamination-fraction-to-filter",
    "contamination-fraction-per-sample-file",
    // Force-calling.
    "alleles",
    "force-call-filtered-alleles",
    // The bamout.
    "bam-output",
    "bam-writer-type",
    "assembly-region-out",
    "capture-assembly-failure-bam",
    "keep-rg",
    "just-determine-active-regions",
    "dont-genotype",
    "haplotype-debug-histogram-output",
    "debug-assembly-variants-out",
    "alm-path",
    "alm-interval",
    "pair-hmm-results-file",
    "debug-assembly-region-state",
    "debug-genotyper-output",
    "graph-output",
    "debug-graph-transformations",
    "error-correct-reads",
    "kmer-length-for-read-error-correction",
    // Read only by the k-mer corrector, which is never given any k-mers.
    "min-observations-for-kmer-to-be-solid",
    "error-correction-log-odds",
    // Read by the native PairHMM; without a DRAGstr model the other changes nothing.
    "native-pair-hmm-use-double-precision",
    "dont-use-dragstr-priors",
    "dont-use-dragstr-pair-hmm-scores",
    "sample-name",
    "disable-optimizations",
    // DRAGEN mode and DRAGstr.
    "dragen-mode",
    "dragen-378-concordance-mode",
    "apply-bqd",
    "apply-frd",
    "transform-dragen-mapping-quality",
    "max-effective-depth-adjustment-for-frd",
    "dragstr-params-path",
    "dragstr-het-hom-ratio",
    // Refused below beside --dragen-mode, and otherwise NONE.
    "flow-mode",
    // Logged only.
    "debug-assembly",
    // The implementations, refused below when they name a kernel this port does not carry.
    "pair-hmm-implementation",
    "dragen-pd-pair-hmm-implementation",
    "smith-waterman",
    "likelihood-calculation-engine",
    // RampedHaplotypeCaller's own: the off ramp is written, the on ramp read, and the two debug
    // switches only log.
    "off-ramp-type",
    "off-ramp-file",
    "on-ramp-type",
    "on-ramp-file",
    "ramps-debug-reads",
    "ramps-debug-post-assembler-on",
    // The three Smith-Waterman weightings.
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
];

/// `getDragenVersion3412NameValuePairs`: what `--dragen-mode` sets, unless the command line set it.
const DRAGEN_3412_MODE: &[(&str, &str)] = &[
    ("apply-bqd", "true"),
    ("apply-frd", "true"),
    ("transform-dragen-mapping-quality", "true"),
    ("soft-clip-low-quality-ends", "true"),
    ("mapping-quality-threshold-for-genotyping", "1"),
    ("minimum-mapping-quality", "1"),
    ("allele-informative-reads-overlap-margin", "1"),
    ("disable-cap-base-qualities-to-map-quality", "true"),
    (
        "enable-dynamic-read-disqualification-for-genotyping",
        "true",
    ),
    ("expected-mismatch-rate-for-read-disqualification", "0.03"),
    ("genotype-assignment-method", "USE_POSTERIOR_PROBABILITIES"),
    ("padding-around-indels", "150"),
    ("standard-min-confidence-threshold-for-calling", "3.0"),
    ("use-posteriors-to-calculate-qual", "true"),
];

/// `getDragenVersion378NameValuePairs`: what `--dragen-378-concordance-mode` sets, 3.4.12's
/// arguments with a calling threshold of 1.0, and pileup detection with its heuristics and the
/// PDHMM.
const DRAGEN_378_MODE: &[(&str, &str)] = &[
    ("apply-bqd", "true"),
    ("apply-frd", "true"),
    ("transform-dragen-mapping-quality", "true"),
    ("soft-clip-low-quality-ends", "true"),
    ("mapping-quality-threshold-for-genotyping", "1"),
    ("minimum-mapping-quality", "1"),
    ("allele-informative-reads-overlap-margin", "1"),
    ("disable-cap-base-qualities-to-map-quality", "true"),
    (
        "enable-dynamic-read-disqualification-for-genotyping",
        "true",
    ),
    ("expected-mismatch-rate-for-read-disqualification", "0.03"),
    ("genotype-assignment-method", "USE_POSTERIOR_PROBABILITIES"),
    ("padding-around-indels", "150"),
    ("standard-min-confidence-threshold-for-calling", "1.0"),
    ("use-posteriors-to-calculate-qual", "true"),
    ("pileup-detection", "true"),
    ("pileup-detection-absolute-alt-depth", "0"),
    ("pileup-detection-bad-read-tolerance", "0.40"),
    ("pileup-detection-enable-indel-pileup-calling", "true"),
    ("pileup-detection-active-region-phred-threshold", "3.0"),
    ("use-pdhmm", "true"),
    (
        "pileup-detection-filter-assembly-alt-bad-read-tolerance",
        "0.4",
    ),
];

/// `HaplotypeCaller.customCommandLineValidation`, which runs as the last step of parsing: DRAGEN
/// mode beside flow mode is refused; otherwise DRAGEN mode lowers the resolved mapping-quality
/// filter to 1 **whatever the command line said**, and then sets its arguments where the command
/// line did not, 3.7.8's pairs for `--dragen-378-concordance-mode`.
pub fn haplotype_caller_modes(parser: &mut Parser, tool: &str) -> Result<(), Thrown> {
    // `isDragenGATKMode()`: either DRAGEN version.
    let dragen_378 = flag(parser, "dragen-378-concordance-mode");
    let dragen = flag(parser, "dragen-mode") || dragen_378;
    let flow = scalar(parser, "flow-mode").is_some_and(|mode| mode != "NONE");
    if dragen && flow {
        return Err(Thrown::user(
            "dragen mode and flow mode can't be both specified",
        ));
    }
    if dragen {
        let filter_resolved = resolve_read_filters(parser, tool)?
            .iter()
            .any(|filter| filter.name == "MappingQualityReadFilter");
        if filter_resolved {
            parser
                .override_value("minimum-mapping-quality", "1")
                .map_err(|error| Thrown::command_line(error.message))?;
        }
        parser
            .set_mode_values(if dragen_378 {
                DRAGEN_378_MODE
            } else {
                DRAGEN_3412_MODE
            })
            .map_err(|error| Thrown::non_user(error.class, error.message))?;
    }
    // `FlowMode`: STANDARD, or ADVANCED's pairs before STANDARD's.
    if flow {
        let mode = scalar(parser, "flow-mode").unwrap_or_default();
        let pairs = flow_mode_pairs(
            &mode,
            &[
                ("adaptive-pruning", "true"),
                ("pruning-lod-threshold", "3.0"),
                (
                    "enable-dynamic-read-disqualification-for-genotyping",
                    "true",
                ),
                ("dynamic-read-disqualification-threshold", "10"),
                ("apply-frd", "true"),
                ("minimum-mapping-quality", "1"),
                ("mapping-quality-threshold-for-genotyping", "1"),
            ],
        );
        parser
            .set_mode_values(&pairs)
            .map_err(|error| Thrown::non_user(error.class, error.message))?;
    }
    Ok(())
}

/// `--contamination-fraction-to-filter` and `--contamination-fraction-per-sample-file`, as
/// `StandardCallerArgumentCollection` holds them: `None` unless `isSampleContaminationPresent()`.
/// The file is read by `AlleleBiasedDownsamplingUtils.loadContaminationFile`: lines trimmed, blank
/// ones skipped, two tab-separated fields of which the second is a fraction in [0, 1]; a sample
/// the reads do not hold is ignored, so only a duplicate among the reads' samples is refused.
fn contamination_downsampling(
    parser: &Parser,
    samples: &[String],
) -> Result<Option<gatk_tools::hc_genotyping::ContaminationDownsampling>, Thrown> {
    let default_fraction = scalar(parser, "contamination-fraction-to-filter")
        .and_then(|text| gatk_tools::variant_recalibrator_model::java_parse_double(&text))
        .unwrap_or(0.0);
    let is_set = |f: f64| !f.is_nan() && f > 0.0;
    let mut per_sample: Vec<(String, f64)> = Vec::new();
    if let Some(path) = argument(parser, "contamination-fraction-per-sample-file") {
        let malformed =
            |message: String| Thrown::user(format!("Unknown file is malformed: {message}"));
        // `XReadLines` fails with a `NoSuchFileException`, whose message is the path as given.
        let bytes = std::fs::read(&path).map_err(|_| {
            let absolute = std::path::absolute(&path).unwrap_or_else(|_| path.clone().into());
            Thrown::user(format!(
                "I/O Error while reading sample-contamination file {}: {path}",
                absolute.display()
            ))
        })?;
        let text = if path.ends_with(".gz") {
            let mut out = String::new();
            std::io::Read::read_to_string(
                &mut flate2::read::MultiGzDecoder::new(bytes.as_slice()),
                &mut out,
            )
            .map_err(|e| Thrown::user(format!("Couldn't read file. Error was: {e}")))?;
            out
        } else {
            String::from_utf8_lossy(&bytes).into_owned()
        };
        for raw in text.lines() {
            let line = raw.trim_matches(|c: char| c <= ' ');
            if line.is_empty() {
                continue;
            }
            // `String.split`, which drops trailing empty fields.
            let mut fields: Vec<&str> = line.split('\t').collect();
            while fields.last() == Some(&"") {
                fields.pop();
            }
            if fields.len() != 2 {
                return Err(malformed(format!(
                    "Contamination file must have exactly two, tab-delimited columns. Offending line:\n{line}"
                )));
            }
            if fields[0].is_empty() || fields[1].is_empty() {
                return Err(malformed(format!(
                    "Contamination file can not have empty strings in either column. Offending line:\n{line}"
                )));
            }
            let Some(fraction) =
                gatk_tools::variant_recalibrator_model::java_parse_double(fields[1])
            else {
                return Err(malformed(format!(
                    "Contamination file contains unparsable double in the second field. Offending line: {line}"
                )));
            };
            let sample = fields[0];
            if per_sample.iter().any(|(name, _)| name == sample) {
                return Err(malformed(format!(
                    "Contamination file contains duplicate entries for input name {sample}"
                )));
            }
            // Two comparisons, as the reference writes them: a NaN passes both.
            #[allow(clippy::manual_range_contains)]
            if fraction < 0.0 || fraction > 1.0 {
                return Err(malformed(format!(
                    "Contamination file contains unacceptable contamination value (must be 0<=x<=1): {line}"
                )));
            }
            if samples.iter().any(|name| name == sample) {
                per_sample.push((sample.to_string(), fraction));
            }
        }
    }
    if !is_set(default_fraction) && !per_sample.iter().any(|(_, f)| is_set(*f)) {
        return Ok(None);
    }
    Ok(Some(gatk_tools::hc_genotyping::ContaminationDownsampling {
        per_sample,
        default_fraction,
        use_filtered_reads_for_annotations: flag(parser, "use-filtered-reads-for-annotations"),
        random: std::sync::Arc::new(std::sync::Mutex::new(
            gatk_engine::well19937c::Well19937c::gatk(),
        )),
    }))
}

/// A read that a task cannot pile up. HaplotypeCallerSpark throws the task's own `UserException`
/// again where the job that failed is not the one that writes the calls.
fn malformed_in_a_task(rethrown: bool, message: &str) -> Thrown {
    if rethrown {
        return Thrown::user(message);
    }
    super::spark_runners::evidence_task_failure(&format!("{MALFORMED_READ}: {message}"))
}

/// What `SparkSharder` says of a read longer than a shard.
const TOO_LONG: &str = "Max size of locatable exceeded.";

/// `--ploidy-regions`, read as `HaplotypeCallerEngine` reads it: each BED feature a `SimpleCount`
/// whose name is the ploidy, then every interval checked against the reads' dictionary. Each
/// refusal comes once the engine has opened `--debug-assembly-region-state` and
/// `--debug-genotyper-output` (empty) and the walker `--assembly-region-out` (its header).
///
/// The numbers the engine asks for right after are refused here too, in its order.
fn ploidy_regions(
    parser: &Parser,
    header: &htsjdk_bam::header::SamHeader,
) -> Result<Vec<gatk_tools::haplotype_caller::PloidyRegion>, Thrown> {
    let refuse = |thrown: Thrown| {
        if let Some(out) = argument(parser, "assembly-region-out") {
            let _ = std::fs::write(out, gatk_tools::hc_region::ASSEMBLY_REGION_OUT_HEADER);
        }
        for name in ["debug-assembly-region-state", "debug-genotyper-output"] {
            if let Some(out) = argument(parser, name) {
                let _ = std::fs::write(out, "");
            }
        }
        thrown
    };
    let text = match argument(parser, "ploidy-regions") {
        Some(path) => open_feature_input(&path)?.1,
        None => String::new(),
    };
    let mut regions = Vec::new();
    for line in text.lines() {
        let feature = match htsjdk_tribble::bed::decode(line, htsjdk_tribble::bed::StartOffset::One)
        {
            Ok(Some(feature)) => feature,
            Ok(None) => continue,
            Err(error) => return Err(refuse(Thrown::non_user(error.class(), error.message()))),
        };
        let (contig, start, end) = (feature.contig, feature.start, feature.end);
        let place = format!("{contig}:{start}-{end}");
        let count = match feature.name.parse::<i64>().ok() {
            Some(count) if count <= i64::from(i32::MAX) && count >= i64::from(i32::MIN) => count,
            _ => {
                return Err(refuse(Thrown::non_user(
                    "java.lang.IllegalArgumentException",
                    format!("Error parsing name into integer for feature at {place}."),
                )))
            }
        };
        if count < 0 {
            return Err(refuse(Thrown::non_user(
                "java.lang.IllegalArgumentException",
                format!("Can't construct SimpleCount with negative count at {place}."),
            )));
        }
        regions.push(gatk_tools::haplotype_caller::PloidyRegion {
            contig,
            start,
            end,
            ploidy: count as usize,
        });
    }
    for region in &regions {
        let on_dictionary = header.sequences.iter().any(|s| {
            s.name == region.contig
                && region.start >= 1
                && i64::from(region.end) <= i64::from(s.length)
        });
        if !on_dictionary {
            return Err(refuse(Thrown::user(format!(
                "Invalid region provided for --ploidy-regions at {}:{}-{}. Contig name or endpoint \
                 doesn't match read sequence dictionary.",
                region.contig, region.start, region.end
            ))));
        }
    }
    let illegal = |message: &str| {
        let class = "java.lang.IllegalArgumentException";
        Err(refuse(Thrown::non_user(class, message)))
    };
    if number_or(parser, "base-quality-score-threshold", 18) < 6 {
        return illegal(
            "BASE_QUALITY_SCORE_THRESHOLD must be greater than or equal to 6 \
             (QualityUtils.MIN_USABLE_Q_SCORE)",
        );
    }
    // `SimpleCount` takes a zero, and the engine then builds a genotyper for it, whose
    // `HomogeneousPloidyModel` refuses any ploidy that is not positive.
    if number_or(parser, "sample-ploidy", 2) <= 0 || regions.iter().any(|r| r.ploidy == 0) {
        return illegal("does not support negative ploidy");
    }
    let indel_size = number_or(parser, "indel-size-to-eliminate-in-ref-model", 10);
    if indel_size < 0 {
        return illegal(&format!(
            "indelInformativeDepthIndelSize must be >= 1 but got {indel_size}"
        ));
    }
    Ok(regions)
}

/// What `buildRamps` leaves when it refuses: it runs once `HaplotypeCallerEngine` is built, so
/// every output the engine opened is there, empty (the walker's `--assembly-region-out` with its
/// header): the region state, the genotyper's output, the bamout and its index, the allele
/// likelihoods, the assembled variants and the PairHMM results.
fn leave_engine_files(parser: &Parser) {
    if let Some(path) = argument(parser, "assembly-region-out") {
        let _ = std::fs::write(path, gatk_tools::hc_region::ASSEMBLY_REGION_OUT_HEADER);
    }
    for name in [
        "debug-assembly-region-state",
        "debug-genotyper-output",
        "alm-path",
        "debug-assembly-variants-out",
        "pair-hmm-results-file",
    ] {
        if let Some(path) = argument(parser, name) {
            let _ = std::fs::write(path, "");
        }
    }
    if let Some(path) = argument(parser, "bam-output") {
        let path = std::path::PathBuf::from(path);
        let _ = std::fs::write(&path, "");
        if scalar(parser, "create-output-bam-index").is_none_or(|v| v == "true") {
            let _ = std::fs::write(path.with_extension("bai"), "");
        }
    }
}

/// `buildRamps`' off ramp: its type, and the file it is written to, which a type other than `NONE`
/// requires.
fn off_ramp(
    parser: &Parser,
) -> Result<Option<(gatk_tools::ramp_files::OffRampType, std::path::PathBuf)>, Thrown> {
    let Some(name) = scalar(parser, "off-ramp-type") else {
        return Ok(None);
    };
    let kind = gatk_tools::ramp_files::OffRampType::parse(&name)
        .ok_or_else(|| Thrown::command_line(format!("unknown off ramp type {name}")))?;
    let Some(kind) = kind else {
        return Ok(None);
    };
    let file = scalar(parser, "off-ramp-file").ok_or_else(|| {
        Thrown::non_user(
            "java.lang.RuntimeException",
            "rampFile must be specified".to_string(),
        )
    })?;
    Ok(Some((kind, std::path::PathBuf::from(file))))
}

/// `buildRamps`' on ramp, after the off ramp: its type, the file it is read from, and the rule
/// that an on ramp comes before any off ramp.
fn on_ramp(
    parser: &Parser,
    off: Option<gatk_tools::ramp_files::OffRampType>,
) -> Result<Option<(gatk_tools::ramp_files::OnRampType, std::path::PathBuf)>, Thrown> {
    use gatk_tools::ramp_files::{OffRampType, OnRampType};
    let Some(name) = scalar(parser, "on-ramp-type") else {
        return Ok(None);
    };
    let kind = OnRampType::parse(&name)
        .ok_or_else(|| Thrown::command_line(format!("unknown on ramp type {name}")))?;
    let Some(kind) = kind else {
        return Ok(None);
    };
    let file = scalar(parser, "on-ramp-file").ok_or_else(|| {
        Thrown::non_user(
            "java.lang.RuntimeException",
            "rampFile must be specified".to_string(),
        )
    })?;
    let out_of_order = match kind {
        OnRampType::PostFilter => off == Some(OffRampType::PreFilter),
        OnRampType::PostAssembler => off.is_some(),
    };
    if out_of_order {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "an on ramp, if present, must be before the off ramp".to_string(),
        ));
    }
    Ok(Some((kind, std::path::PathBuf::from(file))))
}

fn limitation(what: &str) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!("{what} This message is the port's own and not GATK's."),
    )
}

/// The caller's debug files on Spark, where nothing calls `HaplotypeCallerEngine.shutdown`: a
/// writer that never flushed keeps the end of its text, and `--haplotype-debug-histogram-output`,
/// printed as the engine shuts down, is never written.
struct SparkDebugFiles {
    /// Each file, whether its writer holds text back, and what the regions so far gave it.
    files: Vec<(std::path::PathBuf, bool, String)>,
}

/// `StreamEncoder`'s buffer, which `--debug-assembly-region-state` and the two results files are
/// written through.
const ENCODER_BUFFER: usize = 8192;

/// The header line a results file opens with, which each shard's own calls write again.
const RESULTS_HEADER: &str = "# hap-bases";

impl SparkDebugFiles {
    fn new(arguments: &gatk_tools::haplotype_caller::HaplotypeCallerArguments) -> Self {
        let results = arguments.pdhmm.as_ref();
        let files = [
            (arguments.assembly_state_output.as_ref(), true),
            (arguments.likelihoods.results_file.as_ref(), true),
            (results.and_then(|pdhmm| pdhmm.results_file.as_ref()), true),
            (arguments.genotyper_debug_output.as_ref(), false),
            (arguments.alm.as_ref().map(|(path, _)| path), false),
        ];
        let kept = |(path, held): (Option<&std::path::PathBuf>, bool)| {
            path.map(|path| (path.clone(), held, String::new()))
        };
        SparkDebugFiles {
            files: files.into_iter().filter_map(kept).collect(),
        }
    }

    /// Adds what one more run of the engine wrote.
    fn take(&mut self) {
        for (path, _, whole) in &mut self.files {
            let text = std::fs::read_to_string(path).unwrap_or_default();
            let lines = match !whole.is_empty() && text.starts_with(RESULTS_HEADER) {
                true => text.find('\n').map_or("", |end| &text[end..]),
                false => &text,
            };
            whole.push_str(lines);
        }
    }
}

impl Drop for SparkDebugFiles {
    /// Leaves each file as the JVM's end does, after a failure too. `StreamEncoder` empties a full
    /// buffer when one more character comes, so a text that ends with its buffer full keeps it.
    fn drop(&mut self) {
        // A run refused as its engine starts has opened only some of them.
        for (path, held, text) in self.files.iter().filter(|(path, ..)| path.exists()) {
            let end = match held {
                true => text.len().saturating_sub(1) / ENCODER_BUFFER * ENCODER_BUFFER,
                false => text.len(),
            };
            let _ = std::fs::write(path, &text.as_bytes()[..end]);
        }
    }
}

/// htsjdk's `Defaults.BUFFER_SIZE`, which a VCF is written through.
const VCF_BUFFER: usize = 128 * 1024;

/// How much of a VCF a `BufferedOutputStream` nothing closes has let through: the header is one
/// write and each record another.
fn let_through(text: &str) -> usize {
    let header = text
        .match_indices('\n')
        .map(|(at, _)| at + 1)
        .find(|at| !text[*at..].starts_with('#'))
        .unwrap_or(text.len());
    let records = text[header..].split_inclusive('\n').map(str::len);
    let (mut out, mut held) = (0, 0);
    for length in std::iter::once(header).chain(records) {
        if length > VCF_BUFFER - held {
            out += std::mem::take(&mut held);
        }
        match length >= VCF_BUFFER {
            true => out += length,
            false => held += length,
        }
    }
    out
}

/// The debug files several tasks open at once, each from its start.
const SHARED_DEBUG_FILES: &[&str] = &[
    "graph-output",
    "debug-assembly-variants-out",
    "pair-hmm-results-file",
    "pdhmm-results-file",
    "alm-path",
    "debug-assembly-region-state",
    "debug-genotyper-output",
];

/// Whether the run writes one of [`SHARED_DEBUG_FILES`], by its name.
fn shared_debug_file(parser: &Parser) -> Option<&'static str> {
    let given = |name: &&&str| argument(parser, name).is_some();
    SHARED_DEBUG_FILES.iter().find(given).copied()
}

fn shared_debug_refusal(name: &str) -> Thrown {
    limitation(&format!(
        "--{name} on a Spark tool whose reads come in several partitions: each task opens the same \
         file from its start and what is left depends on which one was last. Give a \
         --bam-partition-size larger than the input, or run HaplotypeCaller."
    ))
}

/// Kryo reaches the annotation engine this builds when the evaluator is broadcast. The reference
/// reports a lambda or a thread, as the traversal happens to meet one first.
fn annotation_broadcast_refusal(parser: &Parser) -> Result<(), Thrown> {
    if flag(parser, "enable-all-annotations") {
        return Err(Thrown::non_user(
            "com.esotericsoftware.kryo.KryoException",
            "java.lang.RuntimeException: Could not serialize lambda".to_string(),
        ));
    }
    Ok(())
}

fn spark_refusals(parser: &Parser, header: &SamHeader) -> Result<(), Thrown> {
    let output = argument(parser, "output").unwrap_or_default();
    super::spark_runners::refuse_spark_bcf(&output)?;
    let illegal =
        |message: &str| Thrown::non_user("java.lang.IllegalArgumentException", message.to_string());
    if argument(parser, "dbsnp").is_some() {
        return Err(illegal(
            "HaplotypeCallerSpark does not yet support -D or --dbsnp arguments",
        ));
    }
    if !arguments(parser, "comparison").is_empty() {
        return Err(illegal(
            "HaplotypeCallerSpark does not yet support -comp or --comp arguments",
        ));
    }
    if argument(parser, "bam-output").is_some() {
        return Err(illegal(
            "HaplotypeCallerSpark does not yet support -bamout or --bamOutput",
        ));
    }
    annotation_broadcast_refusal(parser)?;
    if header.attributes.get("SO") != Some("coordinate") {
        return Err(Thrown::non_user(
            "java.lang.IllegalStateException",
            "The reads must be coordinate sorted.",
        ));
    }
    Ok(())
}

/// The engine arguments `AssemblyRegionWalkerSpark` and `SparkCommandLineProgram` add, read by the
/// Spark startup and not by the walker's.
const SPARK_HONOURED: &[&str] = &[
    "spark-master",
    "conf",
    "spark-verbosity",
    "program-name",
    "num-reducers",
    "bam-partition-size",
    "shuffle",
    "strict",
    "read-shard-size",
    "read-shard-padding",
    "output-shard-tmp-dir",
    "sharded-output",
    // The splitting index is a BAM's: ReadsPipelineSpark's `--output-bam` goes through
    // `write_spark_reads`, which writes the `.sbi` as PrintReadsSpark does, and
    // HaplotypeCallerSpark writes no BAM. `--use-nio` moves only the input's split points, and the
    // reads are collected and sorted whole before anything is called or written.
    "create-output-bam-splitting-index",
    "splitting-index-granularity",
    "use-nio",
];

/// What `ReadsPipelineSpark` reads before the caller: the duplicate marking and BQSR arguments.
const PIPELINE_HONOURED: &[&str] = &[
    "align",
    "bwa-mem-index-image",
    "single-end-alignment",
    "known-sites",
    "output-bam",
    "allow-missing-read-group",
    "binary-tag-name",
    "bqsr-baq-gap-open-penalty",
    "default-base-qualities",
    "deletions-default-quality",
    "do-not-mark-unmapped-mates",
    "duplicate-scoring-strategy",
    "duplicate-tagging-policy",
    "emit-original-quals",
    "flow-end-pos-uncertainty",
    "flow-q-is-known-end",
    "flow-quality-sum-strategy",
    "flow-skip-start-homopolymers",
    "flowbased",
    "global-qscore-prior",
    "indels-context-size",
    "insertions-default-quality",
    "low-quality-tail",
    "maximum-cycle-value",
    "mismatches-context-size",
    "mismatches-default-quality",
    "preserve-qscores-less-than",
    "quantize-quals",
    "quantizing-levels",
    "remove-all-duplicates",
    "remove-sequencing-duplicates",
    "round-down-quantized",
    "single-end-reads-clipping-is-end",
    "single-end-reads-end-position-significant",
    "static-quantized-quals",
    "use-original-qualities",
];

fn refuse_unported(parser: &Parser, tool: &str) -> Result<(), Thrown> {
    let declarations = gatk_tools::tool_declarations::declarations(tool).unwrap_or(&[]);
    for definition in parser.definitions() {
        let name = definition.long_name();
        if !definition.has_been_set()
            || HONOURED.contains(&name)
            || (matches!(tool, "HaplotypeCallerSpark" | "ReadsPipelineSpark")
                && SPARK_HONOURED.contains(&name))
            || (tool == "ReadsPipelineSpark" && PIPELINE_HONOURED.contains(&name))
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
                "--{name} is a {tool} argument this port does not carry yet."
            )));
        }
    }
    Ok(())
}

pub(crate) fn pcr_model(parser: &Parser) -> PcrErrorModel {
    match scalar(parser, "pcr-indel-model").as_deref() {
        Some("NONE") => PcrErrorModel::None,
        Some("HOSTILE") => PcrErrorModel::Hostile,
        Some("AGGRESSIVE") => PcrErrorModel::Aggressive,
        _ => PcrErrorModel::Conservative,
    }
}

/// `HaplotypeCaller.doWork`.
pub fn haplotype_caller(parser: &Parser) -> Outcome {
    run(parser, "HaplotypeCaller")
}

/// `HaplotypeCallerSpark.runTool`: the engine run shard by shard, each shard starting its activity
/// profile afresh and seeing only the reads that overlap its padded interval, so a region cannot
/// cross a shard boundary. `--strict` runs the band pass over the contig, which is the walker's
/// traversal, and fills each region from the same reads.
pub fn haplotype_caller_spark(parser: &Parser) -> Outcome {
    run(parser, "HaplotypeCallerSpark")
}

/// `ReadsPipelineSpark.runTool`: the same caller over the reads the pipeline has finished with.
/// `--dbsnp` and the rest of what `HaplotypeCallerSpark` refuses is not refused here.
pub fn reads_pipeline_spark(parser: &Parser) -> Outcome {
    run(parser, "ReadsPipelineSpark")
}

/// `RampedHaplotypeCaller.doWork`: HaplotypeCaller with `RampedHaplotypeCallerEngine` and
/// non-random downsampling. With no ramp the engine still differs from HaplotypeCaller's where
/// `callRegion` measures read stubs, filters reads and realigns them.
pub fn ramped_haplotype_caller(parser: &Parser) -> Outcome {
    run(parser, "RampedHaplotypeCaller")
}

fn run(parser: &Parser, tool: &str) -> Outcome {
    let ramped = tool == "RampedHaplotypeCaller";
    let pipeline = tool == "ReadsPipelineSpark";
    let spark = pipeline || tool == "HaplotypeCallerSpark";
    refuse_unported(parser, tool)?;
    match scalar(parser, "likelihood-calculation-engine").as_deref() {
        None | Some("PairHMM") | Some("FlowBased") | Some("FlowBasedHMM") => {}
        Some(other) => {
            return Err(limitation(&format!(
                "the {other} likelihood engine is not ported for HaplotypeCaller."
            )))
        }
    }
    let output_mode =
        scalar(parser, "output-mode").unwrap_or_else(|| "EMIT_VARIANTS_ONLY".to_string());
    let assignment_method = SubsetMethod::from_name(
        &scalar(parser, "genotype-assignment-method")
            .unwrap_or_else(|| "USE_PLS_TO_ASSIGN".to_string()),
    )
    .unwrap_or(SubsetMethod::UsePlsToAssign);
    let mut resolved = catalogue::resolve(
        &catalogue::AnnotationArguments {
            annotations: arguments(parser, "annotation"),
            groups: arguments(parser, "annotation-group"),
            excluded: arguments(parser, "annotations-to-exclude"),
            disable_tool_defaults: flag(parser, "disable-tool-default-annotations"),
            enable_all: flag(parser, "enable-all-annotations"),
        },
        &["StandardAnnotation", "StandardHCAnnotation"],
        &[],
    )
    .map_err(|error| Thrown::command_line(error.message()))?;
    pedigree_refusal(parser, &resolved)?;
    let annotation_flow_order = flow_order_for_annotations(parser, &resolved)?;
    // `makeVariantAnnotations`: allele filtering brings its own annotation, and only the walker
    // overrides that method, so the Spark tools' header goes without it.
    if !spark && flag(parser, "flow-filter-alleles") {
        resolved
            .push(catalogue::entry("HaplotypeFilteringAnnotation").expect("a known annotation"));
    }
    let emit_mode = scalar(parser, "emit-ref-confidence").unwrap_or_else(|| "NONE".to_string());
    let emit_reference_confidence = emit_mode != "NONE";
    let genotype_refusal = || {
        if flag(parser, "dont-genotype") && emit_reference_confidence {
            return Err(Thrown::user(
                "You cannot request gVCF output and 'do not genotype' at the same time",
            ));
        }
        Ok(())
    };
    // On Spark the engine is only built inside `runTool`, behind its own refusals.
    if !spark {
        genotype_refusal()?;
    }
    // `filterReferenceConfidenceAnnotations`: StrandBiasBySample added, the four site
    // annotations a GVCF cannot carry removed.
    if emit_reference_confidence {
        if !resolved
            .iter()
            .any(|entry| entry.name == "StrandBiasBySample")
        {
            resolved.push(catalogue::entry("StrandBiasBySample").expect("a known annotation"));
            resolved.sort_by(|a, b| a.name.cmp(b.name));
        }
        resolved.retain(|entry| {
            !matches!(
                entry.name,
                "ChromosomeCounts" | "FisherStrand" | "StrandOddsRatio" | "QualByDepth"
            )
        });
    }
    let ReadWalkerStart {
        source,
        header,
        intervals,
        filters,
    } = if spark {
        let start = super::spark_runners::spark_startup(parser, tool)?;
        ReadWalkerStart {
            source: start.source,
            header: start.header,
            intervals: start.intervals,
            filters: start.filters,
        }
    } else {
        read_walker_startup(parser, tool)?
    };
    let traverses_unmapped = source.traverses_unmapped();
    let mut source = source;
    let by_name = header.attributes.get("SO") == Some("queryname")
        || header.attributes.get("GO") == Some("query");
    let header = if pipeline {
        let (reads, reads_header) = super::spark_runners::reads_pipeline_reads(
            parser, &source, &header, &intervals, &filters,
        )?;
        annotation_broadcast_refusal(parser)?;
        source = reads;
        reads_header
    } else {
        if spark {
            spark_refusals(parser, &header)?;
            genotype_refusal()?;
        }
        header
    };
    // `initializeSamples`.
    let header_samples = hc::samples_from_header(&header);
    let sample_name = match scalar(parser, "sample-name") {
        Some(name) if !header_samples.contains(&name) => {
            return Err(Thrown::command_line(
                "Argument --sample_name has a bad value: Specified name does not exist in input bam files",
            ))
        }
        // The only sample named: nothing to filter.
        Some(_) if header_samples.len() == 1 => None,
        other => other,
    };
    let sample_count = if sample_name.is_some() {
        1
    } else {
        header_samples.len()
    };
    // `validateAndInitializeArgs`: the contamination file, read for `initializeSamples`' set.
    let sample_set: Vec<String> = match &sample_name {
        Some(name) => vec![name.clone()],
        None => header_samples.clone(),
    };
    let contamination = contamination_downsampling(parser, &sample_set)?;
    if emit_reference_confidence && sample_count != 1 {
        return Err(Thrown::command_line(
            "Argument emit-ref-confidence has a bad value: Can only be used in single sample \
             mode currently. Use the --sample-name argument to run on a single sample out of a \
             multi-sample BAM file.",
        ));
    }
    if flag(parser, "floor-blocks") && !emit_reference_confidence {
        return Err(Thrown::user(
            "floor-blocks refers to GVCF blocks, so reference confidence mode \
             (emit-ref-confidence) must be specified.",
        ));
    }
    // `isAlleleSpecificExceptHmerLengthOrStrandBiasMode`, checked by the engine's constructor once
    // the arguments are validated: an `AS_` INFO or genotype annotation other than
    // `AS_StrandBiasMutectAnnotation`, in VCF mode.
    let allele_specific = resolved.iter().any(|entry| {
        matches!(
            entry.kind,
            gatk_annotation::catalogue::Kind::Info | gatk_annotation::catalogue::Kind::Genotype
        ) && entry.name.starts_with("AS_")
            && entry.name != "AS_StrandBiasMutectAnnotation"
    });
    if allele_specific && !emit_reference_confidence {
        return Err(Thrown::user(
            "Allele-specific annotations are not yet supported in the VCF mode",
        ));
    }
    // `validateAndInitializeArgs`: GVCF mode calls at a threshold of -0.0, which the
    // active-region engine then takes as its own minimum too.
    let calling_threshold = if emit_reference_confidence {
        -0.0
    } else {
        double_or(
            parser,
            "standard-min-confidence-threshold-for-calling",
            30.0,
        )
    };
    let output = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let reference_path = argument(parser, "reference").ok_or_else(|| {
        Thrown::command_line("Argument reference was missing: Argument 'reference' is required")
    })?;
    let reference = open_reference(&reference_path)?;

    // `getAllIntervalsForReference` when no `-L` was given: over the reads' dictionary for a walker,
    // over the best available one, which is the reference's, on Spark.
    let contigs = super::spark_runners::all_contigs(spark.then_some(&reference), &header);
    let contig_length = |name: &str| {
        let contig = contigs.iter().find(|contig| contig.contig == name);
        contig.map_or(i32::MAX, |contig| contig.end)
    };
    // `-L unmapped` alone leaves an EMPTY list of user intervals, not none.
    let traversal = if intervals.is_empty() && !traverses_unmapped {
        contigs.clone()
    } else {
        intervals
    };
    let shard_size = super::spark_runners::shard_size(parser, "read-shard-size", 5000)?;
    let shard_padding = number_or(parser, "read-shard-padding", 100);
    if shard_padding < 0 {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "shardPadding must be >= 0",
        ));
    }
    // `AssemblyRegionWalkerSpark.editIntervals`: the reads are loaded over the intervals, given or
    // not, with a shard's padding.
    let loaded: Vec<gatk_engine::interval::SimpleInterval> = traversal
        .iter()
        .filter_map(|interval| {
            interval.expand_within_contig(shard_padding, contig_length(&interval.contig))
        })
        .collect();

    // `makePreReadFilterTransformer`, then the filters.
    let filter: super::Filter<'_> = if pipeline {
        // The tool's own came before the duplicates were marked.
        Box::new(super::standard_hc_read_filter(&header)?)
    } else {
        read_filter(parser, &filters, &header)?
    };
    let transform_mapping_quality = flag(parser, "transform-dragen-mapping-quality");
    let strict = spark && flag(parser, "strict");
    let shuffle = spark && flag(parser, "shuffle");
    // What `load` below gives, for the strict traversal, which asks the index region by region.
    let is_loaded = |read: &htsjdk_bam::record::BamRecord| {
        pipeline
            || loaded.iter().any(|interval| {
                header
                    .sequences
                    .get(read.reference_index.max(0) as usize)
                    .is_some_and(|sequence| sequence.name == interval.contig)
                    && read.alignment_start <= interval.end
                    && read.alignment_end() >= interval.start
            })
    };
    let prepare = |mut read: htsjdk_bam::record::BamRecord| -> Result<_, Thrown> {
        // `AssemblyRegionWalkerSpark` takes `getReads` as they are: neither transformer is the
        // Spark tool's.
        if !spark {
            hc::iupac_to_n(&mut read).map_err(Thrown::user)?;
        }
        if !filter(&read) || (spark && !is_loaded(&read)) {
            return Ok(None);
        }
        Ok(Some(read))
    };
    // DRAGEN's mapping quality swap.
    let transform = |read: &mut htsjdk_bam::record::BamRecord| -> Result<(), Thrown> {
        if transform_mapping_quality && !spark {
            gatk_engine::dragen_genotypes::transform_mapping_quality(read).map_err(|message| {
                Thrown::non_user("java.lang.IllegalArgumentException", message)
            })?;
        }
        Ok(())
    };
    // Each shard is queried, and a read the transformers refuse refuses when the traversal reaches
    // it, as does a line of a side file: its class is kept here.
    let refused = super::Refused::default();
    // Disq needs an index for anything but SAM text: with no `-L` the intervals are the contigs.
    if spark && !pipeline && !source.has_index() && !source.scans() {
        return Err(super::spark_runners::no_spark_index(
            &arguments(parser, "input")[0],
        ));
    }
    // `getReads`; the pipeline has done its own.
    let load = || {
        let intervals = if pipeline { &[][..] } else { &loaded };
        let kept = |read: &htsjdk_bam::record::BamRecord| filter(read);
        let refused = super::spark_runners::reads_traversal_error;
        gatk_tools::read_walker::traverse_iter(&source, intervals, false, kept)
            .map(|reads| reads.map(move |read| read.map_err(refused)))
            .map_err(refused)
    };

    // `DragstrParamUtils.parse(hcArgs.likelihoodArgs.dragstrParams)`.
    let dragstr_params = dragstr_params(parser)?;
    let ploidy = number_or(parser, "sample-ploidy", 2).max(0) as usize;
    let calling_confidence = calling_threshold;
    let max_alternate_alleles = number_or(parser, "max-alternate-alleles", 6);
    let priors = Priors {
        snp_heterozygosity: double_or(parser, "heterozygosity", 1e-3),
        indel_heterozygosity: double_or(parser, "indel-heterozygosity", 1.0 / 8000.0),
        heterozygosity_standard_deviation: double_or(parser, "heterozygosity-stdev", 0.01),
        sample_ploidy: ploidy,
    };
    let min_base_quality = number_or(parser, "min-base-quality-score", 10) as u8;
    let region = AssemblyRegionArgs {
        min_assembly_region_size: number_or(parser, "min-assembly-region-size", 50),
        max_assembly_region_size: number_or(parser, "max-assembly-region-size", 300),
        active_prob_threshold: double_or(parser, "active-probability-threshold", 0.002),
        max_prob_propagation_distance: number_or(parser, "max-prob-propagation-distance", 50),
        // Only `AssemblyRegionWalker` reads it, and the Spark traversal is not that walker.
        force_active: !spark && flag(parser, "force-active"),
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
    let sw = smith_waterman_arguments(parser);
    // `buildRamps`: the off ramp first, then the on ramp.
    let off = if ramped {
        off_ramp(parser).inspect_err(|e| {
            if !matches!(e.failure, Failure::CommandLine) {
                leave_engine_files(parser);
            }
        })?
    } else {
        None
    };
    artificial_haplotype_recovery_refusal(parser)?;
    // The engine's checks of stepwise filtering.
    if flag(parser, "use-flow-aligner-for-stepwise-hc-filtering") {
        if scalar(parser, "likelihood-calculation-engine").as_deref() == Some("FlowBased") {
            return Err(Thrown::user(
                "'--use-flow-aligner-for-stepwise-hc-filtering' is specified but the selected \
                 likelihoods engine is FlowBased. This is invalid.",
            ));
        }
        if !flag(parser, "flow-filter-alleles") {
            return Err(Thrown::user(
                "'--use-flow-aligner-for-stepwise-hc-filtering' is specified, but allele filtering \
                 is disabled. Please enable allele filtering with '--flow-filter-alleles'",
            ));
        }
    }
    // The Spark caller passes a `FeatureContext` over no features: the inputs are opened, their
    // lines are in the header, and nothing is asked of them.
    let asked = if pipeline { &[][..] } else { &traversal };
    let (overlap_names, resources, population) =
        super::variant_resources(parser, tool, asked, &refused)?;
    let resources = if pipeline {
        gatk_tools::hc_genotyping::VariantResources::default()
    } else {
        resources
    };
    let mut arguments = HaplotypeCallerArguments {
        intervals_apart: spark && (!strict || shuffle),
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
        assembler: assembler_arguments(parser, flag(parser, "adaptive-pruning")),
        pileup_detection: super::pileup_detection_arguments(parser),
        track_pileups: !spark || (pipeline && !flag(parser, "strict")),
        given_alleles: match argument(parser, "alleles") {
            // The pipeline hands its regions no features: the file is opened and then asked nothing.
            Some(path) if pipeline => {
                super::SideVariants::open(parser, tool, &path)?;
                None
            }
            asks => super::given_alleles(parser, tool, asked).map_err(|thrown| {
                // A Spark tool's first query is a task's.
                match asks.filter(|path| spark && !super::has_feature_index(path)) {
                    Some(_) => super::spark_runners::evidence_task_failure(&format!(
                        "{}: {}",
                        thrown.exception,
                        thrown.message.unwrap_or_default()
                    )),
                    None => thrown,
                }
            })?,
        },
        assembly_region_out: argument(parser, "assembly-region-out").map(std::path::PathBuf::from),
        keep_rg: scalar(parser, "keep-rg"),
        just_determine_active_regions: flag(parser, "just-determine-active-regions"),
        dont_genotype: flag(parser, "dont-genotype"),
        haplotype_histogram_output: argument(parser, "haplotype-debug-histogram-output")
            .filter(|_| !spark)
            .map(std::path::PathBuf::from),
        assembly_state_output: argument(parser, "debug-assembly-region-state")
            .map(std::path::PathBuf::from),
        genotyper_debug_output: argument(parser, "debug-genotyper-output")
            .map(std::path::PathBuf::from),
        alm: argument(parser, "alm-path").map(|path| {
            (
                std::path::PathBuf::from(path),
                scalar(parser, "alm-interval"),
            )
        }),
        // On Spark the engine is built without an index or an MD5 for it.
        bamout: argument(parser, "bam-output").map(|path| {
            let (level, deflater) = super::output_compression(parser);
            gatk_tools::haplotype_caller::BamoutArguments {
                kind: scalar(parser, "bam-writer-type")
                    .and_then(|name| gatk_tools::haplotype_bam_writer::WriterType::parse(&name))
                    .unwrap_or(gatk_tools::haplotype_bam_writer::WriterType::CalledHaplotypes),
                path: std::path::PathBuf::from(path),
                closes: !spark,
                create_index: !spark && flag(parser, "create-output-bam-index"),
                create_md5: !spark && flag(parser, "create-output-bam-md5"),
                level,
                deflater,
                tmp_dir: super::tmp_dir(parser),
            }
        }),
        pdhmm: pdhmm_arguments(parser)?,
        ploidy_regions: ploidy_regions(parser, &header)?,
        is_active: IsActiveArguments {
            sample_ploidy: ploidy,
            snp_heterozygosity: priors.snp_heterozygosity,
            indel_heterozygosity: priors.indel_heterozygosity,
            heterozygosity_standard_deviation: priors.heterozygosity_standard_deviation,
            standard_confidence_for_calling: calling_confidence,
            max_alternate_alleles,
            min_base_quality_score: min_base_quality,
            ref_model_deletion_quality: number_or(parser, "reference-model-deletion-quality", 30)
                as u8,
            flow_based_model: flow_based_model(parser),
            active_region_alt_multiplier: double_or(parser, "activeregion-alt-multiplier", 1.0),
        },
        assembly: RegionAssemblyArguments {
            min_base_quality_score: min_base_quality,
            dont_use_soft_clipped_bases: flag(parser, "dont-use-soft-clipped-bases"),
            soft_clip_low_quality_ends: flag(parser, "soft-clip-low-quality-ends"),
            override_softclip_fragment_check: flag(parser, "override-fragment-softclip-check"),
            do_not_correct_overlapping_base_qualities: flag(
                parser,
                "do-not-correct-overlapping-quality",
            ),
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
            headerless_reads: spark,
            ..Default::default()
        },
        flow_engine: flow_engine_arguments(parser),
        stepwise_flow: flag(parser, "use-flow-aligner-for-stepwise-hc-filtering").then(|| {
            gatk_tools::flow_likelihood_engine::FlowEngineArguments {
                flow: flow_arguments(parser),
                flow_order_cycle_length: number_or(parser, "flow-order-cycle-length", 4),
                optimized: flag(parser, "flow-likelihood-optimized-comp"),
                trim_to_haplotype: scalar(parser, "trim-to-haplotype").is_none_or(|v| v == "true"),
                exact_matching: flag(parser, "exact-matching"),
            }
        }),
        flow_hmm: flow_hmm_arguments(
            parser,
            pcr_model(parser),
            if flag(parser, "dont-use-dragstr-pair-hmm-scores") {
                None
            } else {
                dragstr_params.clone()
            },
        ),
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
            modify_soft_clipped_bases: !flag(parser, "soft-clip-low-quality-ends"),
            dragstr_params: if flag(parser, "dont-use-dragstr-pair-hmm-scores") {
                None
            } else {
                dragstr_params.clone()
            },
            results_file: argument(parser, "pair-hmm-results-file").map(std::path::PathBuf::from),
            pair_hmm: pair_hmm_implementation(parser),
        },
        genotyping: HcGenotypingArguments {
            contamination: contamination.clone(),
            population: population.clone(),
            sample_ploidy: ploidy,
            informative_read_overlap_margin: number_or(
                parser,
                "allele-informative-reads-overlap-margin",
                2,
            ),
            disable_spanning_event_genotyping: flag(parser, "disable-spanning-event-genotyping"),
            max_genotype_count: number_or(parser, "max-genotype-count", 1024),
            max_mnp_distance: number_or(parser, "max-mnp-distance", 0),
            // Phasing is only for diploid samples, and only with reference confidence.
            do_physical_phasing: emit_reference_confidence
                && ploidy == 2
                && !flag(parser, "do-not-run-physical-phasing"),
            emit_reference_confidence,
            ref_confidence: gatk_tools::reference_confidence_model::RefConfidenceArguments {
                indel_informative_depth_indel_size: number_or(
                    parser,
                    "indel-size-to-eliminate-in-ref-model",
                    10,
                )
                .max(0) as usize,
                ref_model_deletion_quality: number_or(
                    parser,
                    "reference-model-deletion-quality",
                    30,
                ) as u8,
                use_soft_clipped_bases: !flag(parser, "override-fragment-softclip-check"),
                flow_based_model: flow_based_model(parser),
            },
            ramped_engine: ramped,
            dragen_models: (flag(parser, "apply-bqd") || flag(parser, "apply-frd")).then(|| {
                gatk_tools::hc_genotyping::DragenModelArguments {
                    bqd: flag(parser, "apply-bqd"),
                    frd: flag(parser, "apply-frd"),
                    max_effective_depth_adjustment: number_or(
                        parser,
                        "max-effective-depth-adjustment-for-frd",
                        0,
                    ),
                }
            }),
            dragstr: dragstr_params.clone().map(|params| {
                gatk_tools::hc_genotyping::DragstrGenotyping {
                    params,
                    use_priors: !flag(parser, "dont-use-dragstr-priors"),
                    het_hom_ratio: number_or(parser, "dragstr-het-hom-ratio", 2),
                    snp_heterozygosity: priors.snp_heterozygosity,
                    indel_heterozygosity: priors.indel_heterozygosity,
                }
            }),
            filter_alleles: allele_filter_arguments(parser),
        },
        calling: Configuration {
            standard_confidence_for_calling: calling_confidence,
            max_alternate_alleles,
            sample_ploidy: ploidy as i32,
            annotate_number_of_alleles_discovered: flag(
                parser,
                "annotate-with-num-discovered-alleles",
            ),
            emit_all_active_sites: output_mode == "EMIT_ALL_ACTIVE_SITES",
            allele_specific: false,
            emit_all_confident_sites: output_mode == "EMIT_ALL_CONFIDENT_SITES",
            annotate_all_sites_with_pls: emit_reference_confidence || flag(parser, "all-site-pls"),
            // `forceKeepAllele` is true for every allele with reference confidence.
            force_keep_all_alleles: emit_reference_confidence,
            force_keep_non_ref: true,
            assignment_method,
        },
        priors,
        sample_name: sample_name.clone(),
        disable_optimizations: flag(parser, "disable-optimizations"),
        strict,
        shards_without_reads: Vec::new(),
        flow_collapse_hmer_size: number_or(parser, "flow-assembly-collapse-hmer-size", 0),
        flow_collapse_partial_mode: flag(parser, "flow-assembly-collapse-partial-mode"),
        ramps_debug_post_assembler_on: flag(parser, "ramps-debug-post-assembler-on"),
        mapping_quality_threshold: number_or(
            parser,
            "mapping-quality-threshold-for-genotyping",
            20,
        ),
        use_posteriors_to_calculate_qual: flag(parser, "use-posteriors-to-calculate-qual"),
        non_random_downsampling: ramped,
        off_ramp: off.clone(),
        on_ramp: if ramped {
            on_ramp(parser, off.as_ref().map(|(kind, _)| *kind)).inspect_err(|e| {
                if !matches!(e.failure, Failure::CommandLine) {
                    leave_engine_files(parser);
                }
            })?
        } else {
            None
        },
        compression: crate::runners::output_compression(parser),
    };
    let annotator = gatk_tools::variant_annotator_engine::Engine {
        resolved: resolved.clone(),
        overlap_names: overlap_names.clone(),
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

    let reference = gatk_engine::reference::SharedReference::new(reference);
    let mut random = gatk_random();
    // `--debug-assembly-variants-out`'s queue, ordered by the reads' dictionary.
    let assembly_variants = argument(parser, "debug-assembly-variants-out").map(|path| {
        (
            path,
            std::sync::Mutex::new(gatk_tools::assembly_variants_out::AssemblyVariantsOut::new(
                header.sequences.iter().map(|s| s.name.clone()).collect(),
            )),
        )
    });
    // The iterator over a shard's loci, in a task, which `--shuffle` runs for no shard without reads.
    let refuse_unknown_contigs = || match super::spark_runners::header_knows(&header, &traversal) {
        true => Ok(()),
        false => Err(super::spark_runners::evidence_task_failure(
            super::spark_runners::NO_COMPARISON,
        )),
    };
    let sizes = (shard_size, shard_padding);
    let parts = match spark {
        true => call_parts(
            parser,
            &source,
            (&header, by_name),
            &contigs,
            &loaded,
            shard_size,
            &filter,
            pipeline,
        )?,
        false => None,
    };
    let partitions = parts.as_ref().map_or(1, |parts| parts.partitions);
    // What the strict mode's first job, the activity's, ends with where a read of a shard before
    // the refusal it met cannot be piled up.
    let shuffled = |shuffle: bool| shuffle.then_some(partitions);
    let misread = |shuffle: bool| -> Option<Thrown> {
        use super::spark_runners::reads_per_shard;
        use gatk_engine::locus_iterator::{Contexts, LocusIteratorOptions};
        use gatk_engine::read_states::{DownsamplingInfo, ReadStateError, ReadStateManager};
        let samples: Vec<_> = (hc::samples_from_header(&header).into_iter().map(Some)).collect();
        for shard in reads_per_shard(
            &contigs,
            &traversal,
            sizes,
            shuffled(shuffle),
            &header,
            load().ok()?,
        ) {
            let (shard, reads) = shard.ok()?;
            let states = ReadStateManager::new(samples.clone(), DownsamplingInfo::NONE).ok()?;
            let options = LocusIteratorOptions::default();
            // The activity takes loci in up to the shard's last one, or the first after it.
            let error = Contexts::new(&reads, samples.clone(), &header, options, states, &|_| true)
                .find(|locus| !matches!(locus, Ok(locus) if locus.position < shard.end))
                .and_then(Result::err);
            if let Some(error) = error {
                let malformed = matches!(error, ReadStateError::Malformed(_));
                let message = WalkerError::from(error).message();
                return malformed.then(|| malformed_in_a_task(!pipeline, &message));
            }
        }
        None
    };
    let mut unindexed = Vec::new();
    if spark {
        use super::spark_runners as spark;
        let places = spark::contig_places(&contigs, &header);
        let mut reads = load()?;
        let first = reads.next().transpose()?;
        let found = (first.as_ref()).map(|read| spark::place_of(read, &places, &header));
        // The pipeline's sort leaves one partition of no read, after the duplicates' and the
        // recalibration's jobs and, where it is asked for, the one that writes the reads.
        let (splits, before) = match pipeline {
            true if argument(parser, "output-bam").is_some() => (1, (18, 9)),
            true => (1, (12, 7)),
            false => (spark::input_splits(parser), (1, 1)),
        };
        let any = found.is_some();
        spark::first_refusal(parser, found, &traversal, shard_size, splits, before)?;
        if strict {
            if !shuffle {
                refuse_unknown_contigs()?;
                let reads = first.into_iter().map(Ok).chain(reads);
                let sharded = spark::reads_per_shard(
                    &contigs,
                    &traversal,
                    sizes,
                    shuffled(shuffle),
                    &header,
                    reads,
                );
                for shard in sharded {
                    let (shard, reads) = shard.map_err(|refusal| {
                        misread(false).unwrap_or_else(|| match refusal.message {
                            // A `UserException` too, which this tool throws again.
                            Some(message) if !pipeline && message.starts_with(TOO_LONG) => {
                                Thrown::user(message)
                            }
                            _ => refusal,
                        })
                    })?;
                    if reads.is_empty() && !spark::in_order(&places) {
                        arguments.shards_without_reads.push(shard);
                    }
                }
            }
            // `AssemblyRegionFromActivityProfileStateIterator`'s own checks, over the activity of each
            // contig that a shard is in: a shuffle leaves out the shards of no read.
            let probability = double_or(parser, "active-probability-threshold", 0.002);
            let refusal = if probability.is_nan() || probability < 0.0 {
                Some("activeProbThreshold must be >= 0.0")
            } else if number_or(parser, "max-prob-propagation-distance", 50) < 0 {
                Some("maxProbPropagationDistance must be >= 0")
            } else {
                None
            };
            if let Some(message) = refusal.filter(|_| any || !shuffle) {
                let refused = Thrown::non_user("java.lang.IllegalArgumentException", message);
                return Err(misread(shuffle).unwrap_or_else(|| spark::task_failed(refused)));
            }
            if !source.has_index() {
                unindexed = load()?.collect::<Result<_, _>>()?;
            }
        }
    }
    // `makeVCFHeader`.
    let compound =
        |key: &str, id: &str, number: Cardinality, line_type: LineType, description: &str| {
            HeaderLine::Compound {
                key: key.to_string(),
                id: id.to_string(),
                number,
                line_type,
                description: description.to_string(),
                extra: Vec::new(),
            }
        };
    // The Spark tool hands `makeVCFHeader` an empty set of default lines.
    let mut lines: Vec<HeaderLine> = if spark {
        Vec::new()
    } else {
        default_tool_vcf_header_lines(parser, tool)
    };
    if arguments.calling.annotate_number_of_alleles_discovered {
        lines.push(compound(
            "INFO",
            "NDA",
            Cardinality::Fixed(1),
            LineType::Integer,
            "Number of alternate alleles discovered (but not necessarily genotyped) at this site",
        ));
    }
    lines.extend(catalogue::descriptions(
        &resolved,
        emit_reference_confidence,
        false,
    ));
    // The overlap annotator's flags: a standard line where there is one (`DB`), a membership flag
    // otherwise.
    for name in &overlap_names {
        lines.push(
            htsjdk_vcf::standard_header_lines::standard_info_line(name).unwrap_or_else(|| {
                compound(
                    "INFO",
                    name,
                    Cardinality::Fixed(0),
                    LineType::Flag,
                    &format!("{name} Membership"),
                )
            }),
        );
    }
    lines.push(compound("INFO", "MLEAC", Cardinality::A, LineType::Integer, "Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed"));
    lines.push(compound("INFO", "MLEAF", Cardinality::A, LineType::Float, "Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed"));
    for id in ["GT", "GQ", "DP", "PL"] {
        lines.extend(htsjdk_vcf::standard_header_lines::standard_format_line(id));
    }
    // `supportVariants != null`: the counts and the priors the posteriors write.
    if population.is_some() {
        for id in ["AC", "AF", "AN"] {
            lines.extend(htsjdk_vcf::standard_header_lines::standard_info_line(id));
        }
        lines.push(compound(
            "FORMAT",
            "PP",
            Cardinality::G,
            LineType::Integer,
            "Phred-scaled Posterior Genotype Probabilities",
        ));
        lines.push(compound(
            "INFO",
            "PG",
            Cardinality::G,
            LineType::Integer,
            "Genotype Likelihood Prior",
        ));
    }
    if arguments.genotyping.do_physical_phasing {
        lines.push(compound("FORMAT", "PID", Cardinality::Fixed(1), LineType::String, "Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group"));
        lines.push(compound("FORMAT", "PGT", Cardinality::Fixed(1), LineType::String, "Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles"));
        lines.extend(htsjdk_vcf::standard_header_lines::standard_format_line(
            "PS",
        ));
    }
    lines.push(HeaderLine::Filter {
        id: "LowQual".to_string(),
        description: "Low quality".to_string(),
    });
    if arguments.flow_collapse_hmer_size > 0 || arguments.flow_collapse_hmer_size == -1 {
        lines.push(compound(
            "INFO",
            "XC",
            Cardinality::Fixed(1),
            LineType::Integer,
            "Indicates longer hmer collapsing took place (this is a flow-based specific tag)",
        ));
    }
    if arguments.genotyping.filter_alleles.is_some() {
        lines.push(compound(
            "INFO",
            "SUSP_NOISY_ADJACENT_TP_VARIANT",
            Cardinality::Fixed(0),
            LineType::Flag,
            "Indicates a locus where false positive allele might be affecting a true positive allele",
        ));
    }
    if assignment_method == SubsetMethod::UsePosteriorProbabilities {
        lines.push(compound(
            "FORMAT",
            "GP",
            Cardinality::G,
            LineType::Float,
            "genotype posterior in Phred Scale",
        ));
        lines.push(compound(
            "FORMAT",
            "PG",
            Cardinality::G,
            LineType::Float,
            "genotype priors in Phred Scale",
        ));
    }
    if argument(parser, "dragstr-params-path").is_some() {
        lines.push(compound(
            "INFO",
            "DRAGstrInfo",
            Cardinality::Fixed(2),
            LineType::Integer,
            "Indicates the period and repeat count",
        ));
        lines.push(compound(
            "INFO",
            "DRAGstrParams",
            Cardinality::Fixed(3),
            LineType::Float,
            "Parameters used (GOP, GCP, API)",
        ));
    }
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
    }
    lines.extend(contig_lines(&header.sequences));
    let mut unique: Vec<HeaderLine> = Vec::with_capacity(lines.len());
    for line in lines {
        if !unique.contains(&line) {
            unique.push(line);
        }
    }
    let vcf_header = VcfHeader {
        lines: unique,
        samples: match &sample_name {
            Some(name) => vec![name.clone()],
            None => hc::samples_from_header(&header),
        },
    };
    // The calls go to the VCF as the regions make them.
    let mut final_header = vcf_header.clone();
    let mut combiner = gvcf_combiner(parser, &emit_mode, spark, &mut final_header);
    if spark {
        // `VariantsSparkSink`, before any task but the strict mode's.
        combiner = Ok(combiner?);
        super::spark_runners::refuse_vcf_name(&output)?;
        if !strict && !shuffle {
            refuse_unknown_contigs()?;
        }
        if strict && shuffle {
            // The regions are given their reads as shards are without `--shuffle`, which stops at
            // what a shuffle passes over: a read with no contig, and one longer than a shard.
            // shortcut: the shards stand for the regions, whose number only counts for a read past
            // the last of them.
            let sizes = (shard_size, arguments.region.assembly_region_padding);
            let regions = super::spark_runners::reads_per_shard(
                &contigs,
                &traversal,
                sizes,
                None,
                &header,
                load()?,
            );
            for region in regions {
                region.map_err(|refusal| misread(true).unwrap_or(refusal))?;
            }
        }
    }
    if flag(parser, "sites-only-vcf-output") {
        final_header.samples.clear();
    }
    let encoder = htsjdk_vcf::encoder::VcfEncoder::new(&final_header)
        .with_missing_fields(htsjdk_vcf::encoder::MissingFields::Refuse);
    let sites_only = flag(parser, "sites-only-vcf-output");
    let add_line = |mut record: htsjdk_vcf::variant::VariantContext, lines: &mut String| {
        if sites_only {
            record.genotypes = Vec::new().into();
        }
        (encoder.encode_into(&record, lines)).map_err(super::encode_refusal)?;
        lines.push('\n');
        Ok(())
    };
    let lines = RecordLines::new(&final_header, &add_line);
    let apart = combiner.as_ref().ok().cloned().flatten();
    // On any thread; what it leaves to the output's hangs on the regions before.
    let fold = |calls: Vec<RefRecord>| match &apart {
        Some(combiner) => (combiner.fold(calls, &lines))
            .map_or_else(Made::InTurn, |folded| Made::Folded(Box::new(folded))),
        None => {
            let mut text = String::new();
            let mut records = RefRecord::build(calls).into_iter();
            let added = records.try_for_each(|record| add_line(record, &mut text));
            Made::Lines(added.map(|()| text))
        }
    };
    let cut = parts.map(|parts| super::spark_runners::CallCut {
        parts,
        padding: match strict {
            true => arguments.region.assembly_region_padding,
            false => shard_padding,
        },
        shards: match strict {
            true => Vec::new(),
            false => super::spark_runners::shards_of(&traversal, shard_size).collect(),
        },
    });
    let digest = |region: &gatk_engine::interval::SimpleInterval, calls| {
        (
            cut.as_ref().map_or(0, |cut| cut.partition(region)),
            fold(calls),
        )
    };
    let mut debug_files = spark.then(|| SparkDebugFiles::new(&arguments));
    let mut streamed = StreamedVcf::new(parser, &output, &final_header, combiner, &lines, spark);
    let called = if spark && !strict {
        use super::spark_runners as spark;
        let read = |_: &()| -> gatk_tools::in_order::Stream<'_, htsjdk_bam::record::BamRecord> {
            match load() {
                Ok(reads) => Box::new(reads),
                Err(refusal) => Box::new(std::iter::once(Err(refusal))),
            }
        };
        gatk_tools::in_order::read_ahead(read, |stream| {
            let reads = stream(&());
            let sharded = spark::reads_per_shard(
                &contigs,
                &traversal,
                sizes,
                shuffled(shuffle),
                &header,
                reads,
            );
            // `--shuffle` gives the shards that have a read, in an order of its own.
            let (shards, sharded): (Vec<_>, spark::Shards<'_, _>) = if shuffle {
                let sharded = sharded.collect::<Result<Vec<_>, _>>()?;
                let shards = sharded.iter().map(|(shard, _)| shard.clone()).collect();
                (shards, Box::new(sharded.into_iter().map(Ok)))
            } else {
                (spark::shards_of(&traversal, shard_size).collect(), sharded)
            };
            let sharded = std::cell::RefCell::new(sharded);
            let stopped = std::cell::RefCell::new(None);
            let shard_reads = WalkerReads {
                // The shards are asked for in their order, each once.
                query: Box::new(|shard| {
                    let own = sharded.borrow_mut().next().expect("each shard is given");
                    match own {
                        Ok((_, reads)) => {
                            let (shard, header) = (shard.clone(), &header);
                            let overlaps = gatk_engine::assembly_region_walker::overlaps_shard;
                            Box::new(
                                (reads.into_iter())
                                    .filter(move |read| overlaps(read, &shard, header))
                                    .map(Ok),
                            )
                        }
                        Err(refusal) => {
                            stopped.borrow_mut().get_or_insert(refusal);
                            Box::new(std::iter::once(Err(String::new())))
                        }
                    }
                }),
                window: None,
                strict_order: false,
            };
            // A file beside the calls is each shard's own, as are the loci and the reads pileup
            // detection gathers, and the shards of a shuffle are in no order. One engine calls them
            // all, as `assemblyFunction` makes one for a partition.
            let apart = shuffle
                || arguments.leaves_files()
                || arguments.pileup_detection.use_pileup_detection;
            let at_once = if apart { 1 } else { shards.len().max(1) };
            let mut engines = None;
            let outcome = gatk_tools::in_order::write_behind(
                |(partition, made)| {
                    streamed.enter(partition);
                    streamed.take(made);
                },
                |emit| {
                    shards.chunks(at_once).try_for_each(|shards| {
                        let called = hc::call_variants_to(
                            &shard_reads,
                            &header,
                            shards,
                            &arguments,
                            &annotator,
                            &resources,
                            &reference,
                            &mut random,
                            &mut engines,
                            assembly_variants.as_ref().map(|(_, queue)| queue),
                            &digest,
                            emit,
                        );
                        debug_files.iter_mut().for_each(SparkDebugFiles::take);
                        called
                    })
                },
            );
            drop(shard_reads);
            match (stopped.into_inner(), outcome) {
                (Some(refusal), Err(error)) if error.message.is_empty() => Err(refusal),
                // A region before the refusal failed, and the run ended there.
                (_, outcome) => Ok(outcome),
            }
        })?
    } else {
        let mut traversal = traversal.clone();
        if strict && shuffle {
            // The activity of the shards that have a read comes in the shuffle's order, and a region
            // ends where a contig's next shard does not follow the one before it.
            use super::spark_runners::reads_per_shard;
            let mut runs: Vec<gatk_engine::interval::SimpleInterval> = Vec::new();
            for shard in reads_per_shard(
                &contigs,
                &traversal,
                sizes,
                shuffled(shuffle),
                &header,
                load()?,
            ) {
                let (shard, _) = shard?;
                match (runs.iter_mut()).rfind(|run| run.contig == shard.contig) {
                    Some(run) if run.end + 1 == shard.start => run.end = shard.end,
                    _ => runs.push(shard),
                }
            }
            runs.sort_by_key(|run| run.start);
            traversal = runs;
        }
        if strict {
            // The regions take their reads in the order of the reads' own dictionary.
            traversal.sort_by_cached_key(|interval| {
                (header.sequences.iter()).position(|known| known.name == interval.contig)
            });
        }
        let mut call = |reads: &WalkerReads<'_>| {
            gatk_tools::in_order::write_behind(
                |(partition, made)| {
                    streamed.enter(partition);
                    streamed.take(made);
                },
                |emit| {
                    hc::call_variants_to(
                        reads,
                        &header,
                        &traversal,
                        &arguments,
                        &annotator,
                        &resources,
                        &reference,
                        &mut random,
                        &mut None,
                        assembly_variants.as_ref().map(|(_, queue)| queue),
                        &digest,
                        emit,
                    )
                },
            )
        };
        if !spark || source.has_index() {
            super::walk_queried(
                parser, &source, &header, &prepare, &transform, &refused, false, call,
            )
        } else {
            call(&WalkerReads::held(&unindexed, &header))
        }
    };
    if strict {
        debug_files.iter_mut().for_each(SparkDebugFiles::take);
    }
    drop((random, debug_files));
    // A failure mid-traversal still writes what came before it, and the writer's own refusal of
    // those records, raised as it closes, is what the run reports.
    let mut in_the_job = false;
    let failure = match called {
        Ok(()) => None,
        // Before the VCF writer exists: the run ends with nothing more written.
        Err(error) if error.at_startup => {
            return Err(super::walk_failure(None, &error.class, error.message));
        }
        // On Spark a GVCF goes through `GVCFBlockCombiningIterator`, whose constructor pulls calls
        // until a first record is finished, inside `mapPartitions` and outside the Hadoop writer's
        // abort handler: a failure there fails the executor task first. Elsewhere the writer logs
        // the exception itself.
        Err(error)
            if spark
                && emit_mode == "GVCF"
                && error.class != MALFORMED_READ
                && streamed.stream.is_none() =>
        {
            eprintln!("ERROR Executor - Exception in task 0.0 in stage 0.0 (TID 0)");
            return Err(Thrown::non_user(
                "org.apache.spark.SparkException",
                error.message,
            ));
        }
        Err(error) => {
            // The side outputs failed to close: the reference's VCF is its header alone.
            if error.closing && !spark {
                streamed.discard();
            }
            let read = refused.take();
            // What the reading refused is a task's failure already.
            let malformed = spark && error.class == MALFORMED_READ;
            in_the_job = spark && read.is_none() && !malformed;
            Some(if malformed {
                malformed_in_a_task(strict && !pipeline, &error.message)
            } else {
                super::walk_failure(read, &error.class, error.message)
            })
        }
    };

    // `--debug-assembly-variants-out`: `makeVCFHeader` without the tool's default lines and without
    // genotypes, then the queue, indexed on the fly, written as the engine shuts down.
    if let Some((path, queue)) = &assembly_variants {
        let debug_header = VcfHeader {
            lines: vcf_header
                .lines
                .iter()
                .filter(|line| !matches!(line.key(), "GATKCommandLine" | "source"))
                .cloned()
                .collect(),
            samples: Vec::new(),
        };
        let queue = queue.lock().expect("a sink");
        if spark {
            let text = write_vcf_strict_or_lenient(false, &debug_header, queue.written())?;
            leave_unclosed(parser, path, &text)?;
            return finish_on_spark(parser, streamed, failure, in_the_job);
        }
        let text = write_vcf_strict_or_lenient(false, &debug_header, &queue.records())?;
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
    if spark {
        return finish_on_spark(parser, streamed, failure, in_the_job);
    }
    // The writer is closed whether or not the traversal failed, so what came before is written.
    streamed.finish()?;
    failure.map_or(Ok(None), Err)
}

/// The end of a Spark run: the calls committed unless a task failed, `in_the_job` that writes them
/// or before it. The log has only the failure that ends the run.
fn finish_on_spark(
    parser: &Parser,
    mut streamed: StreamedVcf<'_>,
    failure: Option<Thrown>,
    in_the_job: bool,
) -> Result<Option<String>, Thrown> {
    let ended = |thrown: Thrown, in_the_job: bool| match in_the_job {
        true if thrown.exception != PORT_LIMITATION => {
            super::spark_runners::failed_as_written(thrown)
        }
        _ => thrown,
    };
    // Of what closing meets, the encoder's refusal of a call is the writer's.
    let encoded = streamed.combiner.is_ok() && streamed.combining.is_none();
    (streamed.close()).map_err(|refusal| ended(refusal, encoded))?;
    // The engine opens it first, and nothing closes it.
    if let Some(path) = argument(parser, "bam-output") {
        std::fs::write(&path, b"").map_err(|error| {
            Thrown::non_user(PORT_FAILURE, format!("could not write {path}: {error}"))
        })?;
    }
    // A task that fails writes nothing the job commits.
    if let Some(failure) = failure {
        return Err(ended(failure, in_the_job));
    }
    streamed.finish().map(|()| None)
}

/// `--debug-assembly-variants-out` on Spark: its writer is never closed, so it holds what its
/// buffer let through and has no index.
fn leave_unclosed(parser: &Parser, path: &str, text: &str) -> Result<(), Thrown> {
    let plain = !path.ends_with(".gz") && !path.ends_with(".bcf");
    let mut end = 0;
    if plain {
        end = let_through(text);
    } else {
        super::write_variant_file(parser, path, text, false, false, None)?;
        // A deflater of another version moves the length a little, so the bound is not the buffer.
        let length = std::fs::metadata(path).map_or(0, |file| file.len());
        if length > VCF_BUFFER as u64 / 2 {
            let _ = std::fs::remove_file(path);
            return Err(limitation(&format!(
                "--debug-assembly-variants-out {path} on a Spark tool: GATK never closes it, and \
                 where that cuts a compressed file is not reproduced. Name a .vcf."
            )));
        }
    }
    std::fs::write(path, &text.as_bytes()[..end])
        .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("could not write {path}: {error}")))
}

/// `GVCFWriter`'s GQ bands, added to the header, and the combiner that folds the reference
/// records into their blocks: `None` unless `-ERC GVCF`.
pub(crate) fn gvcf_combiner(
    parser: &Parser,
    emit_mode: &str,
    spark: bool,
    vcf_header: &mut VcfHeader,
) -> Result<Option<BlockCombiner>, Thrown> {
    if emit_mode != "GVCF" {
        return Ok(None);
    }
    let bands: Vec<i32> = arguments_or_default_bands(parser);
    let partitions = gatk_tools::gvcf_blocks::parse_partitions(&bands).map_err(|message| {
        if spark {
            return Thrown::non_user("java.lang.IllegalArgumentException", message);
        }
        Thrown::command_line(format!(
            "Argument GQBands has a bad value: are malformed: {message}"
        ))
    })?;
    gatk_tools::gvcf_blocks::add_ranges_to_header(vcf_header, &partitions);
    Ok(Some(BlockCombiner::new(
        partitions,
        // `VariantsSparkSink` builds its `GVCFWriter` without the argument.
        !spark && flag(parser, "floor-blocks"),
        None,
    )))
}

/// HaplotypeCaller's VCF written as the regions' calls arrive (#1452): the bytes, md5 and index
/// the held path writes, and its refusals in its order. The GQ bands' refusal comes first, then
/// the combiner's, then the encoder's, and a refusal leaves the output untouched, as when the
/// held text was refused before it was written.
struct StreamedVcf<'a> {
    opening: super::vcf_stream::Opening,
    output: &'a str,
    header: &'a VcfHeader,
    lines: &'a RecordLines<'a, Thrown>,
    /// `Err` is the GQ bands' refusal.
    combiner: Result<Option<BlockCombiner>, Thrown>,
    combining: Option<Thrown>,
    /// The partition of the last calls.
    partition: usize,
    /// The encoder's refusal; the combiner still sees every record, as it saw them all first.
    encoding: Option<Thrown>,
    /// Opened at the first record, so a run that fails before any writes nothing.
    stream: Option<super::vcf_stream::VcfStream>,
}

/// What a region's calls are made into on the thread that called it.
enum Made {
    /// Their lines, or the encoder's refusal.
    Lines(Result<String, Thrown>),
    /// With `-ERC GVCF`, their blocks.
    Folded(Box<Folded>),
    /// With `-ERC GVCF`, calls whose blocks hang on more than the block before them.
    InTurn(Vec<RefRecord>),
}

/// The partitions Spark makes the calls in, where they show: `None` for one, or for a VCF whose
/// shards come in order.
#[allow(clippy::too_many_arguments)]
fn call_parts<'a>(
    parser: &Parser,
    source: &gatk_engine::reads::ReadsDataSource,
    (header, by_name): (&SamHeader, bool),
    contigs: &'a [gatk_engine::interval::SimpleInterval],
    loaded: &[gatk_engine::interval::SimpleInterval],
    shard_size: i32,
    filter: &dyn Fn(&htsjdk_bam::record::BamRecord) -> bool,
    pipeline: bool,
) -> Result<Option<super::spark_runners::Parts<'a>>, Thrown> {
    use super::spark_runners as spark;
    let blocks = scalar(parser, "emit-ref-confidence").as_deref() == Some("GVCF");
    let shuffled = flag(parser, "shuffle") && !flag(parser, "strict");
    let shared = shared_debug_file(parser);
    if !blocks && !shuffled && shared.is_none() {
        return Ok(None);
    }
    if pipeline {
        // Reads grouped by name are marked in the partitions they come in, which the sort keeps the
        // count of.
        let grouped = by_name || flag(parser, "align");
        let kept = scalar(parser, "num-reducers").is_none_or(|count| count == "0") && grouped;
        if spark::recommended_reducers(parser) > 1 || (kept && spark::input_splits(parser) > 1) {
            if let Some(name) = shared {
                return Err(shared_debug_refusal(name));
            }
            return Err(limitation(
                "ReadsPipelineSpark -ERC GVCF or --shuffle over reads that Spark sorts into several \
                 partitions: GATK ends a reference block wherever a partition of its calls ends, \
                 and this port does not reproduce those of the pipeline. Give --num-reducers 1, or \
                 run HaplotypeCallerSpark on the pipeline's --output-bam",
            ));
        }
        return Ok(None);
    }
    let parts = spark::Parts::new(
        parser,
        source,
        header,
        contigs,
        loaded,
        (shard_size, shuffled),
        filter,
    )?;
    if let Some(name) = shared.filter(|_| parts.partitions > 1) {
        return Err(shared_debug_refusal(name));
    }
    Ok(Some(parts).filter(|parts| parts.partitions > 1))
}

impl<'a> StreamedVcf<'a> {
    fn new(
        parser: &'a Parser,
        output: &'a str,
        header: &'a VcfHeader,
        combiner: Result<Option<BlockCombiner>, Thrown>,
        lines: &'a RecordLines<'a, Thrown>,
        spark: bool,
    ) -> Self {
        StreamedVcf {
            opening: super::vcf_stream::Opening::of(parser, &header.write(), spark),
            output,
            header,
            lines,
            combiner,
            combining: None,
            partition: 0,
            encoding: None,
            stream: None,
        }
    }

    /// The partition the next calls are made in, which has a block combiner of its own.
    fn enter(&mut self, partition: usize) {
        if std::mem::replace(&mut self.partition, partition) != partition {
            if let Ok(Some(combiner)) = &mut self.combiner {
                combiner.next_partition();
            }
            self.write_blocks();
        }
    }

    /// A region's calls.
    fn take(&mut self, made: Made) {
        if self.combining.is_some() {
            return;
        }
        let combined = match (&mut self.combiner, made) {
            (Err(_), _) => return,
            (_, Made::Lines(lines)) => return self.write(lines),
            (Ok(None), _) => unreachable!("blocks are a combiner's"),
            (Ok(Some(combiner)), Made::Folded(folded)) => combiner.append(*folded),
            (Ok(Some(combiner)), Made::InTurn(calls)) => (calls.iter())
                .try_for_each(|call| combiner.submit_from_model(call))
                .map(|()| String::new()),
        };
        match combined {
            Ok(after) => {
                self.write_blocks();
                self.write(Ok(after));
            }
            Err(error) => {
                self.combining = Some(engine_refused(&error));
            }
        }
    }

    /// What the combiner is done with.
    fn write_blocks(&mut self) {
        if let Ok(Some(combiner)) = &mut self.combiner {
            let mut lines = String::new();
            let drained = combiner.drain_lines(self.lines, &mut lines);
            self.write(drained.map(|()| lines));
        }
    }

    fn write(&mut self, lines: Result<String, Thrown>) {
        if self.encoding.is_some() {
            return;
        }
        match lines {
            Ok(lines) => {
                for line in lines.split_inclusive('\n') {
                    self.open().write_line(line);
                }
            }
            Err(refusal) => self.encoding = Some(refusal),
        }
    }

    /// The file, opened with its header at the first use.
    fn open(&mut self) -> &mut super::vcf_stream::VcfStream {
        let (opening, output, header) = (&self.opening, self.output, self.header);
        self.stream.get_or_insert_with(|| {
            super::vcf_stream::VcfStream::open_as(opening, output, &header.write())
        })
    }

    /// What was written goes, as if no call had been made.
    fn discard(&mut self) {
        self.stream = None;
        if let Ok(combiner) = &mut self.combiner {
            *combiner = None;
        }
        (self.combining, self.encoding) = (None, None);
    }

    /// The last block written, and the refusal the records met.
    fn close(&mut self) -> Result<(), Thrown> {
        if let (Ok(Some(combiner)), None) = (&mut self.combiner, &self.combining) {
            combiner.end_of_input();
            self.write_blocks();
        }
        let bands = std::mem::replace(&mut self.combiner, Ok(None)).err();
        match bands.or(self.combining.take()).or(self.encoding.take()) {
            Some(refusal) => Err(refusal),
            None => Ok(()),
        }
    }

    fn finish(mut self) -> Result<(), Thrown> {
        self.close()?;
        self.open();
        self.stream.take().expect("just opened").finish()
    }
}

/// `--gvcf-gq-bands`, which defaults to every GQ from 1 to 60 and then 70, 80, 90 and 99.
fn arguments_or_default_bands(parser: &Parser) -> Vec<i32> {
    let given: Vec<i32> = arguments(parser, "gvcf-gq-bands")
        .iter()
        .filter_map(|band| band.trim().parse().ok())
        .collect();
    if !given.is_empty() {
        return given;
    }
    (1..=60).chain([70, 80, 90, 99]).collect()
}

/// The three `--smith-waterman-*` groups, each defaulting to the constant the reference uses:
/// `(dangling end, haplotype to reference, read to haplotype)`.
pub(super) fn smith_waterman_arguments(
    parser: &Parser,
) -> (
    gatk_engine::smith_waterman::SwParameters,
    gatk_engine::smith_waterman::SwParameters,
    gatk_engine::smith_waterman::SwParameters,
) {
    use gatk_engine::smith_waterman::{
        SwParameters, ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS, NEW_SW_PARAMETERS, STANDARD_NGS,
    };
    let group = |prefix: &str, default: SwParameters| SwParameters {
        match_value: number_or(
            parser,
            &format!("smith-waterman-{prefix}-match-value"),
            default.match_value,
        ),
        mismatch_penalty: number_or(
            parser,
            &format!("smith-waterman-{prefix}-mismatch-penalty"),
            default.mismatch_penalty,
        ),
        gap_open_penalty: number_or(
            parser,
            &format!("smith-waterman-{prefix}-gap-open-penalty"),
            default.gap_open_penalty,
        ),
        gap_extend_penalty: number_or(
            parser,
            &format!("smith-waterman-{prefix}-gap-extend-penalty"),
            default.gap_extend_penalty,
        ),
    };
    (
        group("dangling-end", STANDARD_NGS),
        group("haplotype-to-reference", NEW_SW_PARAMETERS),
        group(
            "read-to-haplotype",
            ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS,
        ),
    )
}

/// The read-threading assembler's arguments, which both callers declare; `adaptive` is
/// HaplotypeCaller's `--adaptive-pruning` or Mutect2's `!--disable-adaptive-pruning`.
pub(super) fn assembler_arguments(parser: &Parser, adaptive: bool) -> AssemblerArguments {
    AssemblerArguments {
        settings: AssemblerSettings {
            max_allowed_paths: number_or(parser, "max-num-haplotypes-in-population", 128),
            kmer_sizes: {
                let sizes: Vec<i32> = arguments(parser, "kmer-size")
                    .iter()
                    .filter_map(|k| k.trim().parse().ok())
                    .collect();
                if sizes.is_empty() {
                    vec![10, 25]
                } else {
                    sizes
                }
            },
            dont_increase_kmer_sizes_for_cycles: flag(
                parser,
                "dont-increase-kmer-sizes-for-cycles",
            ),
            allow_non_unique_kmers_in_ref: flag(parser, "allow-non-unique-kmers-in-ref"),
            num_pruning_samples: number_or(parser, "num-pruning-samples", 1),
            prune_factor: number_or(parser, "min-pruning", 2),
            use_adaptive_pruning: adaptive,
            initial_error_rate_for_pruning: double_or(
                parser,
                "adaptive-pruning-initial-error-rate",
                0.001,
            ),
            pruning_log_odds_threshold: double_or(
                parser,
                "pruning-lod-threshold",
                std::f64::consts::LN_10,
            ),
            pruning_seeding_log_odds_threshold: double_or(
                parser,
                "pruning-seeding-lod-threshold",
                4.0 * std::f64::consts::LN_10,
            ),
            max_unpruned_variants: number_or(parser, "max-unpruned-variants", 100),
            enable_legacy_graph_cycle_detection: flag(
                parser,
                "enable-legacy-graph-cycle-detection",
            ),
            min_matching_bases_to_dangling_end_recovery: number_or(
                parser,
                "num-matching-bases-in-dangling-end-to-recover",
                -1,
            ),
            use_linked_debruijn_graphs: flag(parser, "linked-de-bruijn-graph"),
        },
        recover_dangling_branches: !flag(parser, "do-not-recover-dangling-branches"),
        recover_all_dangling_branches: flag(parser, "recover-all-dangling-branches"),
        min_dangling_branch_length: number_or(parser, "min-dangling-branch-length", 4),
        disable_artificial_haplotype_recovery: flag(
            parser,
            "disable-artificial-haplotype-recovery",
        ),
        pileup_error_correction_log_odds: double_or(
            parser,
            "error-correction-log-odds",
            f64::NEG_INFINITY,
        ),
        graph_output: argument(parser, "graph-output").map(std::path::PathBuf::from),
        debug_graph_transformations: flag(parser, "debug-graph-transformations"),
    }
}

/// `--flow-filter-alleles` and its thresholds.
pub(super) fn allele_filter_arguments(
    parser: &Parser,
) -> Option<gatk_tools::allele_filtering::AlleleFilterArguments> {
    flag(parser, "flow-filter-alleles").then(|| {
        gatk_tools::allele_filtering::AlleleFilterArguments {
            qual_threshold: double_or(parser, "flow-filter-alleles-qual-threshold", 30.0) as f32,
            sor_threshold: double_or(parser, "flow-filter-alleles-sor-threshold", 3.0) as f32,
            filter_lone_alleles: flag(parser, "flow-filter-lone-alleles"),
            write_filtering_graphs: flag(parser, "flow-filter-alleles-debug-graphs"),
        }
    })
}

/// `isFlowBased`: a likelihood engine of the flow-based kind, which the reference confidence model
/// is built with.
pub(super) fn flow_based_model(parser: &Parser) -> bool {
    matches!(
        scalar(parser, "likelihood-calculation-engine").as_deref(),
        Some("FlowBased") | Some("FlowBasedHMM")
    )
}

/// `ReadThreadingAssembler.setArtificialHaplotypeRecoveryMode`, which the engine's constructor
/// reaches: its test is the wrong way round, so disabling the recovery is refused WITH the linked
/// graph, and the refusal names an argument that does not exist.
pub(super) fn artificial_haplotype_recovery_refusal(parser: &Parser) -> Result<(), Thrown> {
    if flag(parser, "disable-artificial-haplotype-recovery")
        && flag(parser, "linked-de-bruijn-graph")
    {
        return Err(Thrown::user(
            "Argument '--experimental-dangling-branch-recover' requires '--linked-de-bruijn-graph' \
             to be set",
        ));
    }
    Ok(())
}

/// `--dragstr-params-path`, parsed as `DragstrParamUtils.parse` reads it.
pub(crate) fn dragstr_params(
    parser: &Parser,
) -> Result<Option<gatk_engine::dragstr::DragstrParams>, Thrown> {
    let Some(path) = argument(parser, "dragstr-params-path") else {
        return Ok(None);
    };
    // `Files.newBufferedReader`: strict UTF-8, inflated under no name. `CouldNotReadInputFile`
    // carries the exception's message: the path of a `NoSuchFileException`, the length of a
    // `MalformedInputException`.
    let text = std::fs::read_to_string(&path).map_err(|error| {
        let reason = match error.kind() {
            std::io::ErrorKind::InvalidData => "Input length = 1",
            _ => path.as_str(),
        };
        Thrown::of_class(
            "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile",
            format!("Couldn't read file. Error was: {path} with exception: {reason}"),
        )
    })?;
    Ok(Some(
        gatk_engine::dragstr::parse(&text, &path).map_err(|error| engine_refused(&error))?,
    ))
}

/// `--use-pdhmm`'s arguments. The engine that reads the native kernel's is built for nothing else.
fn pdhmm_arguments(
    parser: &Parser,
) -> Result<Option<gatk_tools::haplotype_caller::PdhmmArguments>, Thrown> {
    if !flag(parser, "use-pdhmm") {
        return Ok(None);
    }
    // `PDHMMNativeArguments.setMaxMemoryInMB`, whatever the implementation.
    let memory_limit_mb = number_or(parser, "native-dragen-pd-pair-memory-limit", 1024);
    if memory_limit_mb <= 0 {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "maxMemoryInMB must be a positive integer.",
        ));
    }
    // FASTEST_AVAILABLE gives the calls of the Java kernel, as in the reference container, where
    // GKL's does not load.
    let native = scalar(parser, "dragen-pd-pair-hmm-implementation")
        .is_some_and(|name| name == "AVX_LOGLESS_CACHING")
        .then(|| gatk_engine::pd_pair_hmm::GklPdPairHmm {
            vector: match scalar(parser, "native-dragen-pd-pair-avx-level").as_deref() {
                Some("SCALAR") => None,
                Some("AVX2") => Some(gatk_engine::pairhmm_gkl::Variant::Avx2),
                Some("AVX512") => Some(gatk_engine::pairhmm_gkl::Variant::Avx512),
                _ => Some(gatk_engine::pairhmm_gkl::variant()),
            },
            memory_limit_mb: memory_limit_mb as usize,
        });
    Ok(Some(gatk_tools::haplotype_caller::PdhmmArguments {
        use_determined_haplotypes: flag(parser, "make-determined-haps-from-pd-code"),
        gga_fallback: scalar(parser, "fallback-gga-if-pdhmm-fails")
            .is_none_or(|text| text.eq_ignore_ascii_case("true")),
        overlap_optimization: flag(parser, "use-pdhmm-overlap-optimization"),
        results_file: argument(parser, "pdhmm-results-file").map(std::path::PathBuf::from),
        native,
    }))
}

/// `--pair-hmm-implementation`'s kernel. `FASTEST_AVAILABLE` gives the calls of the Java one, as in
/// the reference container, where GKL does not load.
pub(crate) fn pair_hmm_implementation(parser: &Parser) -> PairHmmImplementation {
    match scalar(parser, "pair-hmm-implementation").as_deref() {
        Some("AVX_LOGLESS_CACHING" | "AVX_LOGLESS_CACHING_OMP") => {
            PairHmmImplementation::Native(gatk_engine::pairhmm_gkl::Native {
                variant: gatk_engine::pairhmm_gkl::variant(),
                use_double: flag(parser, "native-pair-hmm-use-double-precision"),
            })
        }
        Some(slow @ ("ORIGINAL" | "EXACT")) => PairHmmImplementation::Log10 {
            exact: slow == "EXACT",
        },
        Some("LOGLESS_CACHING") => PairHmmImplementation::Logless,
        _ => PairHmmImplementation::Fastest,
    }
}

#[cfg(test)]
mod dragstr_params_tests {
    /// The class GATK 4.7.0.0 throws, in a run of its own; `replay_refusals` holds the exit code
    /// and the message.
    #[test]
    fn a_gzipped_file_is_a_file_that_could_not_be_read() {
        let name = format!("dragstr-class-{}.txt.gz", std::process::id());
        let path = std::env::temp_dir().join(name).display().to_string();
        std::fs::write(&path, b"\x1f\x8b\x08\0\0\0\0\0").unwrap();
        let command = [
            "-I",
            "i",
            "-O",
            "o",
            "-R",
            "r",
            "--dragstr-params-path",
            &path,
        ];
        let parser = crate::parse_for("HaplotypeCaller", &command.map(String::from)).unwrap();
        let thrown = super::dragstr_params(&parser).unwrap_err();
        assert_eq!(
            thrown.exception,
            "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile"
        );
        std::fs::remove_file(&path).unwrap();
    }

    /// The level asked for is the kernel's, whatever this processor has.
    #[test]
    fn the_level_asked_for_is_the_kernels() {
        use gatk_engine::pairhmm_gkl::Variant;
        for (level, expected) in [
            ("SCALAR", None),
            ("AVX2", Some(Variant::Avx2)),
            ("AVX512", Some(Variant::Avx512)),
        ] {
            let command = [
                "-I",
                "i",
                "-O",
                "o",
                "-R",
                "r",
                "--use-pdhmm",
                "--dragen-pd-pair-hmm-implementation",
                "AVX_LOGLESS_CACHING",
                "--native-dragen-pd-pair-avx-level",
                level,
            ];
            let parser = crate::parse_for("HaplotypeCaller", &command.map(String::from)).unwrap();
            let native = super::pdhmm_arguments(&parser).unwrap().unwrap().native;
            assert_eq!(native.unwrap().vector, expected);
        }
    }
}
