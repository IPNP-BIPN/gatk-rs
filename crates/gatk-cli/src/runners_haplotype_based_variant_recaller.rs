//! `HaplotypeBasedVariantRecaller`, in a file of its own.
//!
//! The groups, the events, the merged alleles and the matrix lines are
//! [`gatk_tools::haplotype_based_variant_recaller`]; what is here is the walk over the alleles
//! file and the reads and haplotypes each record reaches.
use super::*;
use gatk_engine::haplotype::Haplotype;
use gatk_engine::pair_hmm_likelihood_engine::PairHmmImplementation;
use gatk_tools::haplotype_collapsing::{needs_collapsing, HaplotypeCollapsing};

/// A read's unclipped start and end, soft and hard clips both counted.
fn unclipped_span(read: &BamRecord) -> (i32, i32) {
    use htsjdk_bam::cigar::Op;
    let trailing: i32 = read
        .cigar
        .elements
        .iter()
        .rev()
        .take_while(|e| matches!(e.op, Op::S | Op::H))
        .map(|e| e.length as i32)
        .sum();
    (
        gatk_engine::read_utils::unclipped_start(read),
        gatk_engine::read_utils::end(read) + trailing,
    )
}

/// `TrimmedReadsReader`'s flow read: the length of its key once trimmed to the span, zero for a read
/// of another platform, `None` for one the trimming makes invalid, which the tool drops.
fn flow_key_length(
    read: &BamRecord,
    header: &SamHeader,
    span: &gatk_tools::haplotype_based_variant_recaller::Span,
) -> Result<Option<i32>, Thrown> {
    use gatk_tools::flow_based_read::{is_flow_platform, read_group_info, FlowArguments, FlowRead};
    if !is_flow_platform(read, header) {
        return Ok(Some(0));
    }
    let group = read_group_info(read, header).map_err(flow_refusal)?;
    let arguments = FlowArguments::default();
    let mut flow = FlowRead::new(read, &group.flow_order, group.max_class, &arguments)
        .map_err(flow_refusal)?;
    flow.apply_alignment().map_err(flow_refusal)?;
    // `FlowBasedRead.MINIMAL_READ_LENGTH`, which nothing on this command line sets.
    flow.apply_base_clipping(
        (span.start - gatk_engine::read_utils::start(read)).max(0),
        (gatk_engine::read_utils::end(read) - span.end).max(0),
        true,
        read.read_bases.len() as i32,
        10,
    )
    .map_err(flow_refusal)?;
    Ok(flow.valid.then_some(flow.key.len() as i32))
}

/// A likelihood engine's refusal, `class: message`.
fn engine_refusal(text: &str) -> Thrown {
    match text.split_once(": ") {
        Some((class, message)) if class.starts_with("java.") || class.starts_with("org.") => {
            Thrown::non_user(Box::leak(class.to_string().into_boxed_str()), message)
        }
        _ => Thrown::non_user(PORT_FAILURE, text),
    }
}

/// `HaplotypeBasedVariantRecaller`: every allele of a VCF, as the haplotypes around it carry it,
/// scored against every read that spans it.
///
/// Per VCF record in each interval: the haplotype group that centres it best, the reads that
/// contain it hard clipped to the group's span, the likelihood of each read against each
/// haplotype, the reads the engine disqualifies taken away, the haplotypes' events merged at each
/// start the span holds, the likelihoods marginalized onto the merged alleles, and one block per
/// input for the start that is the record's own.
pub fn haplotype_based_variant_recaller(parser: &Parser) -> Outcome {
    use gatk_engine::interval::SimpleInterval;
    use gatk_tools::haplotype_based_variant_recaller as hbvr;
    // The parser lets `--input` out, and only `TrimmedReadsReader` misses it, after the other files.
    let inputs = arguments(parser, "input");
    let started = if inputs.is_empty() {
        resolve_read_filters(parser, "HaplotypeBasedVariantRecaller")?;
        feature_tool_startup(parser, &[], None)?;
        None
    } else {
        let started = read_walker_startup(parser, "HaplotypeBasedVariantRecaller")?;
        Some(started)
    };

    // traverse(): the engine first.
    let threshold = number_or(parser, "base-quality-score-threshold", 18);
    if scalar(parser, "likelihood-calculation-engine").is_none_or(|name| name == "PairHMM")
        && threshold < 6
    {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "baseQualityScoreThreshold must be greater than or equal to 6 (QualityUtils.MIN_USABLE_Q_SCORE)"
                .to_string(),
        ));
    }
    let dragstr_params = if flag(parser, "dont-use-dragstr-pair-hmm-scores") {
        None
    } else {
        haplotype_caller::dragstr_params(parser)?
    };
    let pcr_error_model = haplotype_caller::pcr_model(parser);
    let mismapping = double_or(parser, "phred-scaled-global-read-mismapping-rate", -1.0);
    let engine = gatk_tools::flow_likelihood_engine::ReadLikelihoodEngine::create(
        &gatk_engine::pair_hmm_likelihood_engine::LikelihoodEngineArguments {
            gap_continuation_penalty: number_or(parser, "pair-hmm-gap-continuation-penalty", 10)
                as i8,
            log10_global_read_mismapping_rate: if mismapping < 0.0 {
                f64::NEG_INFINITY
            } else {
                mismapping / -10.0
            },
            pcr_error_model,
            base_quality_score_threshold: threshold as i8,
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
            modify_soft_clipped_bases: false,
            dragstr_params: dragstr_params.clone(),
            results_file: argument(parser, "pair-hmm-results-file").map(std::path::PathBuf::from),
            // fgkl leaves the reads no haplotype explains without their likelihoods: here they are kept.
            pair_hmm: match haplotype_caller::pair_hmm_implementation(parser) {
                PairHmmImplementation::Fastest => PairHmmImplementation::Logless,
                named => named,
            },
        },
        &flow_engine_arguments(parser),
        &flow_hmm_arguments(parser, pcr_error_model, dragstr_params),
    )
    .map_err(|(class, message)| engine_refusal(&format!("{class}: {message}")))?
    .keeping_poorly_modeled_reads();
    let collapse_hmer_size = number_or(parser, "flow-assembly-collapse-hmer-size", 0);
    let Some(reference_path) = argument(parser, "reference") else {
        return Err(Thrown::non_user(
            "java.lang.IllegalArgumentException",
            "Null object is not allowed here.".to_string(),
        ));
    };
    let mut reference = open_reference(&reference_path)?;
    let output = scalar(parser, "matrix-file-csv").unwrap_or_default();
    write_file(&output, b"")?;
    let alleles_path = scalar(parser, "alleles-file-vcf").unwrap_or_default();
    let mut variants = SideVariants::open(parser, "HaplotypeBasedVariantRecaller", &alleles_path)?;
    let mut variants = variants.lookup(Calls::Skipped);
    variants.look_ahead(0);
    let haplotypes_path = scalar(parser, "haplotypes-file-bam").unwrap_or_default();
    let haplotypes_are_text = reads_input::is_sam_text(std::path::Path::new(&haplotypes_path));
    let haplotype_source = {
        let path = std::path::Path::new(&haplotypes_path);
        // `SamReaderFactory.makeDefault()`, whatever `--read-validation-stringency` says.
        reads_input::open_reads_at(
            parser,
            path,
            gatk_engine::reads::find_index(path).as_deref(),
            htsjdk_bam::text_parse::ValidationStringency::Strict,
        )?
    };
    let Some(ReadWalkerStart {
        source,
        header,
        intervals,
        filters,
    }) = started
    else {
        // `samReaders.get(0)`.
        return Err(Thrown::non_user(
            "java.lang.IndexOutOfBoundsException",
            "Index: 0, Size: 0".to_string(),
        ));
    };
    // `-L unmapped` alone leaves an EMPTY list of user intervals, not none.
    let intervals: Vec<SimpleInterval> = if intervals.is_empty() && !source.traverses_unmapped() {
        header
            .sequences
            .iter()
            .map(|sequence| SimpleInterval {
                contig: sequence.name.clone(),
                start: 1,
                end: sequence.length,
            })
            .collect()
    } else {
        intervals
    };
    // `TrimmedReadsReader` opens each input on its own, and its first header is the filters'.
    let mut readers = Vec::with_capacity(inputs.len());
    if inputs.len() == 1 {
        readers.push(source);
    } else {
        for (at, input) in inputs.iter().enumerate() {
            readers.extend(open_walker_reads(parser, input, at, inputs.len(), false, false)?.0);
        }
    }
    let filter = read_filter(
        parser,
        &filters,
        readers.first().map_or(&header, |reader| reader.header()),
    )?;
    let max_mnp_distance = number_or(parser, "max-mnp-distance", 0);
    let emit_spanning_dels = !flag(parser, "disable-spanning-event-genotyping");
    let sample_of = |read: &BamRecord, header: &SamHeader| -> String {
        gatk_engine::read_group::resolve(read, header)
            .and_then(|group| group.attributes.get("SM").map(str::to_string))
            .unwrap_or_else(|| "null".to_string())
    };
    let elements_of = |cigar: &htsjdk_bam::cigar::Cigar| -> Vec<hbvr::CigarElement> {
        cigar
            .elements
            .iter()
            .map(|element| hbvr::CigarElement {
                operator: element.op.to_char() as char,
                length: element.length as i32,
            })
            .collect()
    };
    let cigar_of = |read: &BamRecord| elements_of(&read.cigar);
    let read_end =
        |read: &BamRecord| read.alignment_start + read.cigar.reference_length() as i32 - 1;

    let mut text = String::new();
    for region in &intervals {
        variants.query(&region.contig, region.start, region.end)?;
        for vc in variants.over(&region.contig, region.start.into(), region.end.into()) {
            let vc_loc = hbvr::Span::new(&vc.contig, vc.start as i32, vc.stop as i32);
            // forBest: the haplotype records over the variant, grouped by span. The walker's own
            // `SamReader.query` is what refuses SAM text, at the first variant.
            if haplotypes_are_text {
                return Err(Thrown::non_user(
                    "java.lang.UnsupportedOperationException",
                    "Cannot query SAM text files",
                ));
            }
            let records = haplotype_source
                .query(&[SimpleInterval {
                    contig: vc_loc.contig.clone(),
                    start: vc_loc.start,
                    end: vc_loc.end,
                }])
                .map_err(reads_traversal_error)?;
            let haplotype_records: Vec<&BamRecord> = records
                .iter()
                .filter(|record| hbvr::is_haplotype_record(&record.read_name))
                .collect();
            let listed: Vec<hbvr::HaplotypeRecord> = haplotype_records
                .iter()
                .map(|record| hbvr::HaplotypeRecord {
                    name: record.read_name.clone(),
                    span: hbvr::Span::new(&vc_loc.contig, record.alignment_start, read_end(record)),
                })
                .collect();
            let groups = hbvr::groups(&listed);
            let Some(best) = hbvr::best_group(&vc_loc, &groups) else {
                continue;
            };
            // The group's records, in the order the query returned them.
            let first_index = {
                let mut at = 0usize;
                for group in &groups {
                    if std::ptr::eq(group, best) {
                        break;
                    }
                    at += group.len();
                }
                at
            };
            let members: Vec<&BamRecord> =
                haplotype_records[first_index..first_index + best.len()].to_vec();
            let span = best[0].span.clone();
            let span_interval = SimpleInterval {
                contig: span.contig.clone(),
                start: span.start,
                end: span.end,
            };
            let ref_bases = reference.query(&span.contig, span.start, span.end);

            // The records as haplotypes, put back to the reference's hmer lengths where it has a
            // homopolymer that long.
            let mut processed = Vec::with_capacity(members.len());
            for member in &members {
                let mut haplotype = Haplotype::new(&member.read_bases, false)
                    .map_err(|error| Thrown::non_user(PORT_FAILURE, format!("{error}")))?;
                haplotype.set_genome_location(span_interval.clone());
                haplotype.set_cigar(&member.cigar).map_err(|_| {
                    Thrown::non_user(PORT_FAILURE, "a haplotype and its CIGAR disagree")
                })?;
                processed.push(haplotype);
            }
            if collapse_hmer_size > 0 && needs_collapsing(&ref_bases, collapse_hmer_size) {
                let collapsing = HaplotypeCollapsing {
                    hmer_size_threshold: collapse_hmer_size,
                    partial_mode: flag(parser, "flow-assembly-collapse-partial-mode"),
                    full_ref: ref_bases.clone(),
                    ref_loc: span_interval.clone(),
                    parameters: haplotype_caller::smith_waterman_arguments(parser).1,
                };
                processed = collapsing
                    .uncollapse_hmers_in_haplotypes(
                        &processed,
                        true,
                        Some(&ref_bases),
                        &gatk_engine::smith_waterman::SmithWatermanJavaAligner,
                    )
                    .map_err(|error| engine_refusal(&error))?;
            }

            // The haplotypes, deduplicated by bases as the allele list keeps them.
            let mut distinct: Vec<Haplotype> = Vec::new();
            let mut index_of_member: Vec<usize> = Vec::new();
            for haplotype in &processed {
                let known = distinct.iter().position(|known| known == haplotype);
                index_of_member.push(known.unwrap_or_else(|| {
                    distinct.push(haplotype.clone());
                    distinct.len() - 1
                }));
            }

            // simplifiedAssignGenotypeLikelihood.
            if max_mnp_distance < 0 {
                return Err(Thrown::non_user(
                    "java.lang.IllegalArgumentException",
                    "maxMnpDistance may not be negative.",
                ));
            }
            let mut maps = Vec::with_capacity(processed.len());
            for haplotype in &processed {
                maps.push(
                    hbvr::event_map(
                        &haplotype.bases(),
                        &elements_of(haplotype.cigar().expect("a haplotype's CIGAR is set")),
                        &ref_bases,
                        span.start,
                        max_mnp_distance,
                    )
                    .map_err(|(class, message)| {
                        Thrown::non_user(Box::leak(class.into_boxed_str()), message)
                    })?,
                );
            }
            let starts: std::collections::BTreeSet<i32> =
                maps.iter().flat_map(|map| map.keys().copied()).collect();
            let kind = {
                let reference_length = vc.reference().len();
                let types: std::collections::BTreeSet<u8> = vc
                    .alternate_alleles()
                    .iter()
                    .map(|alt| {
                        if alt.is_symbolic() || vc.reference().is_symbolic() {
                            0
                        } else if alt.len() == reference_length {
                            if reference_length == 1 {
                                1
                            } else {
                                2
                            }
                        } else {
                            3
                        }
                    })
                    .collect();
                if types.len() > 1 {
                    hbvr::VariantKind::Mixed
                } else {
                    hbvr::VariantKind::Other
                }
            };
            // One set of likelihoods for each input.
            let mut scored = Vec::with_capacity(readers.len());
            for reader in &readers {
                let header = reader.header();
                // The reads that contain the variant, filtered, then clipped to the span.
                let candidates = reader
                    .query(std::slice::from_ref(&span_interval))
                    .map_err(reads_traversal_error)?;
                let mut reads: Vec<BamRecord> = Vec::new();
                for record in &candidates {
                    if record.flags & 0x4 != 0
                        || !(record.alignment_start <= vc_loc.start
                            && read_end(record) >= vc_loc.end)
                        || !filter(record)
                    {
                        continue;
                    }
                    let clipped = gatk_engine::clipping::hard_clip_soft_clipped_bases(
                        record,
                        Some(header),
                        0,
                    )
                    .map_err(|error| Thrown::non_user(error.java_class(), error.message()))?;
                    let clipped = gatk_engine::clipping::hard_clip_to_region(
                        &clipped,
                        Some(header),
                        span.start,
                        span.end,
                    )
                    .map_err(|error| Thrown::non_user(error.java_class(), error.message()))?;
                    if clipped.flags & 0x4 != 0 || clipped.cigar.elements.is_empty() {
                        continue;
                    }
                    if flow_key_length(&clipped, header, &span)?.is_some() {
                        reads.push(clipped);
                    }
                }
                scored.push(
                    engine
                        .compute_read_likelihoods(
                            &distinct,
                            header,
                            &["sample1".to_string()],
                            &[reads],
                        )
                        .map_err(|error| engine_refusal(&error))?,
                );
            }
            for loc in starts {
                if !(span.start <= loc && loc <= span.end) {
                    continue;
                }
                let reference_base = ref_bases[(loc - span.start) as usize];
                let Some(merged) = hbvr::merged_alleles(&maps, loc, reference_base).map_err(
                    |(class, message)| Thrown::non_user(Box::leak(class.into_boxed_str()), message),
                )?
                else {
                    continue;
                };
                if loc != vc.start as i32 {
                    continue;
                }
                let mapper = hbvr::allele_mapper(&merged, &maps, loc, emit_spanning_dels);
                let header_line = hbvr::header_line(
                    &vc.contig,
                    vc.start as i32,
                    vc.stop as i32,
                    kind,
                    &span,
                    &mapper
                        .iter()
                        .map(|(allele, _)| allele.text())
                        .collect::<Vec<_>>(),
                );
                for (reader, likelihoods) in readers.iter().zip(&scored) {
                    let header = reader.header();
                    let mut lines = Vec::new();
                    let evidence = likelihoods.sample_evidence(0).unwrap_or_default();
                    for (column, read) in evidence.iter().enumerate() {
                        let values: Vec<f64> = mapper
                            .iter()
                            .map(|(_, members_of)| {
                                members_of
                                    .iter()
                                    .map(|m| likelihoods.value(0, index_of_member[*m], column))
                                    .fold(f64::NEG_INFINITY, f64::max)
                            })
                            .collect();
                        let (unclipped_start, unclipped_end) = unclipped_span(read);
                        let line_read = hbvr::Read {
                            name: read.read_name.clone(),
                            span: hbvr::Span::new(&vc.contig, read.alignment_start, read_end(read)),
                            cigar: cigar_of(read),
                            bases: read.read_bases.clone(),
                            is_duplicate: read.flags & 0x400 != 0,
                            is_reverse: read.flags & 0x10 != 0,
                            mapping_quality: i32::from(read.mapping_quality),
                            key_length: flow_key_length(read, header, &span)?.unwrap_or(0),
                            sample: sample_of(read, header),
                            unclipped_start,
                            unclipped_end,
                        };
                        lines.extend(hbvr::matrix_line(&line_read, &vc_loc, &values));
                    }
                    text.push_str(&hbvr::variant_block(&header_line, &lines));
                }
            }
        }
    }
    write_file(&output, text.as_bytes())?;
    Ok(None)
}
