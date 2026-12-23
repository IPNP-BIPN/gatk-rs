//! `PostprocessGermlineCNVCalls` past its import check: `onTraversalStart` and the three outputs
//! of `onTraversalSuccess`, in the reference's order.
//!
//! * **the intervals VCF** (`GermlineCNVIntervalVariantComposer`) and **the denoised table**
//!   (`concatenateDenoisedCopyRatioFiles`) are Java over the call shards;
//! * **the segments VCF** is GATK's `segment_gcnv_calls.py`, run into a temporary directory as the
//!   reference runs it, then its segments table read back and composed
//!   (`GermlineCNVSegmentVariantComposer`).
//!

use super::*;
use gatk_tools::model_segments_models::Span;
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};
use htsjdk_vcf::variant::{Genotype, Value, VariantContext};

const TOOL: &str = "PostprocessGermlineCNVCalls";

fn illegal_state(message: impl Into<String>) -> Thrown {
    Thrown::non_user("java.lang.IllegalStateException", message.into())
}

/// `CopyNumberArgumentValidationUtils.validateInputs(File...)`: a file must be readable, a
/// directory is taken as it is.
fn validate_input(path: &str) -> Result<(), Thrown> {
    if std::path::Path::new(path).is_file() {
        tables::can_read_file(path)?;
    }
    Ok(())
}

/// `FastMath.round(double)`: half up, exactly.
fn fast_math_round(value: f64) -> i64 {
    let floor = value.floor();
    (if value - floor >= 0.5 {
        floor + 1.0
    } else {
        floor
    }) as i64
}

fn compound(
    key: &str,
    id: &str,
    number: Cardinality,
    line_type: LineType,
    text: &str,
) -> HeaderLine {
    HeaderLine::Compound {
        key: key.to_string(),
        id: id.to_string(),
        number,
        line_type,
        description: text.to_string(),
        extra: Vec::new(),
    }
}

fn ref_allele() -> Allele {
    Allele::from_str("N", true).expect("a base")
}

/// What `onTraversalStart` settles.
struct Start {
    dictionary: Vec<SequenceRecord>,
    calls: Vec<String>,
    models: Vec<String>,
    intervals: Vec<Vec<Span>>,
    sample_index: usize,
    sample: String,
    allosomal: Vec<String>,
    autosomal_ref: i64,
}

/// `IntervalUtils.compareLocatables` on each shard's first interval: the shard order.
fn shard_order(spans: &[Vec<Span>], dictionary: &[SequenceRecord]) -> Vec<usize> {
    let index_of = |contig: &str| dictionary.iter().position(|s| s.name == contig);
    let mut order: Vec<usize> = (0..spans.len()).collect();
    order.sort_by_key(|&i| {
        let first = &spans[i][0];
        (index_of(&first.contig), first.start, first.end)
    });
    order
}

fn on_traversal_start(parser: &Parser, dictionary: &[SequenceRecord]) -> Result<Start, Thrown> {
    let calls = arguments(parser, "calls-shard-path");
    let models = arguments(parser, "model-shard-path");
    if calls.len() != models.len() {
        return Err(illegal(
            "The number of input call shards must match the number of input model shards.",
        ));
    }
    for path in calls.iter().chain(&models) {
        validate_input(path)?;
    }
    validate_input(&require(parser, "contig-ploidy-calls"))?;

    let read = |shards: &[String]| -> Result<Vec<Vec<Span>>, Thrown> {
        shards
            .iter()
            .map(|shard| Ok(tables::read_interval_spans(&format!("{shard}/interval_list.tsv"))?.1))
            .collect()
    };
    let call_spans = read(&calls)?;
    let model_spans = read(&models)?;
    // `getShardedCollectionSortOrder` validates the shards put together in that order, calls then
    // models, so a shard given twice is refused as unsorted before the two lists are compared.
    let assembled = |spans: &[Vec<Span>], order: &[usize]| -> Result<(), Thrown> {
        let all: Vec<&Span> = order.iter().flat_map(|&i| &spans[i]).collect();
        gatk_tools::model_segments_tool::validate_intervals(dictionary, &all, |at| {
            format!("{}:{}-{}", all[at].contig, all[at].start, all[at].end)
        })
    };
    let call_order = shard_order(&call_spans, dictionary);
    assembled(&call_spans, &call_order)?;
    let model_order = shard_order(&model_spans, dictionary);
    assembled(&model_spans, &model_order)?;
    let sorted_calls: Vec<Vec<Span>> = call_order.iter().map(|&i| call_spans[i].clone()).collect();
    let sorted_models: Vec<Vec<Span>> = model_order
        .iter()
        .map(|&i| model_spans[i].clone())
        .collect();
    if sorted_calls != sorted_models {
        return Err(illegal(
            "The interval lists found in model and call shards do not match. Make sure that the \
             calls and model paths are provided in matching order.",
        ));
    }
    // `checkForSingletonInterval`. shortcut: with several singleton contigs the reference names
    // the first of a `HashMap`, here the first in genomic order; upgrade if a test meets two.
    let all: Vec<&Span> = sorted_calls.iter().flatten().collect();
    for span in &all {
        if all
            .iter()
            .filter(|other| other.contig == span.contig)
            .count()
            == 1
        {
            return Err(illegal(format!(
                "Records contain a singleton interval on contig ({}). Please run FilterIntervals \
                 tool first.",
                span.contig
            )));
        }
    }

    let allosomal = arguments(parser, "allosomal-contig");
    let names: Vec<String> = dictionary.iter().map(|s| s.name.clone()).collect();
    if !allosomal.iter().all(|contig| names.contains(contig)) {
        let order = |list: &[String]| {
            gatk_engine::java_hash::hash_set_order(list)
                .unwrap_or_else(|_| list.to_vec())
                .join(", ")
        };
        return Err(illegal(format!(
            "The specified allosomal contigs must be contained in the SAM sequence dictionary of \
             the call-set (specified allosomal contigs: [{}], all contigs: [{}])",
            order(&allosomal),
            order(&names)
        )));
    }

    let sample_index: usize = scalar(parser, "sample-index")
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    let sorted_call_paths: Vec<String> = call_order.iter().map(|&i| calls[i].clone()).collect();
    let sample_name = |shard: &str| -> Result<String, Thrown> {
        let path = format!("{shard}/SAMPLE_{sample_index}/sample_name.txt");
        let text = std::fs::read_to_string(&path).map_err(|_| {
            bad_input(format!(
                "Could not read the sample name text file at {}.",
                java_absolute_path(&path)
            ))
        })?;
        Ok(text
            .split('\n')
            .next()
            .unwrap_or("")
            .trim_end_matches('\r')
            .to_string())
    };
    let sample = sample_name(&sorted_call_paths[0])?;
    for shard in &sorted_call_paths[1..] {
        if sample_name(shard)? != sample {
            return Err(illegal_state(
                "The sample name is not the same for all of the shards.",
            ));
        }
    }
    Ok(Start {
        dictionary: dictionary.to_vec(),
        calls: sorted_call_paths,
        models: model_order.iter().map(|&i| models[i].clone()).collect(),
        intervals: sorted_calls,
        sample_index,
        sample,
        allosomal,
        autosomal_ref: i64::from(number_or(parser, "autosomal-ref-copy-number", 2)),
    })
}

/// A sample table of one call shard, its sample name checked against the run's.
fn shard_rows(
    start: &Start,
    shard: usize,
    file: &str,
    what: &str,
) -> Result<(Vec<String>, Vec<Vec<String>>), Thrown> {
    let path = format!(
        "{}/SAMPLE_{}/{file}",
        start.calls[shard], start.sample_index
    );
    let (sample, columns, rows) = tables::read_sample_rows(&path)?;
    if sample != start.sample {
        return Err(illegal_state(format!(
            "Sample name found in the header of {what} for shard {shard} {}different from the \
             expected sample name (found: {sample}, expected: {}).",
            if what.starts_with("denoised") {
                "is "
            } else {
                ""
            },
            start.sample
        )));
    }
    Ok((columns, rows))
}

fn java_double(text: &str) -> Result<f64, Thrown> {
    gatk_tools::variant_recalibrator_model::java_parse_double(text)
        .ok_or_else(|| bad_input(format!("Expected a double value but found {text}")))
}

/// `generateIntervalsVCFFileFromAllShards`.
fn intervals_vcf(parser: &Parser, start: &Start) -> Result<String, Thrown> {
    let mut header = VcfHeader::new();
    header.samples = vec![start.sample.clone()];
    header.lines.extend(contig_lines(&start.dictionary));
    header
        .lines
        .extend(default_tool_vcf_header_lines(parser, TOOL));
    header.lines.extend([
        compound("FORMAT", "GT", Cardinality::Fixed(1), LineType::String, "Genotype"),
        compound("FORMAT", "CN", Cardinality::Fixed(1), LineType::Integer, "Copy number maximum a posteriori value"),
        compound("FORMAT", "CNLP", Cardinality::Unbounded, LineType::Integer, "Copy number log posterior (in Phred-scale) rounded down"),
        compound("FORMAT", "CNQ", Cardinality::Fixed(1), LineType::Integer, "Genotype call quality as the difference between the best and second best phred-scaled log posterior scores"),
        compound("INFO", "END", Cardinality::Fixed(1), LineType::Integer, "End coordinate of the variant"),
    ]);
    let all_alleles = vec![
        ref_allele(),
        super::joint_germline_cnv::del_allele(),
        super::joint_germline_cnv::dup_allele(),
    ];
    let mut records = Vec::new();
    for (shard, spans) in start.intervals.iter().enumerate() {
        let (columns, posteriors) =
            shard_rows(start, shard, "log_q_c_tc.tsv", "copy-number posterior file")?;
        let (_, baselines) = shard_rows(
            start,
            shard,
            "baseline_copy_number_t.tsv",
            "baseline copy-number file",
        )?;
        if spans.len() != posteriors.len() {
            return Err(illegal_state(format!(
                "The number of entries in the copy-number posterior file for shard {shard} does not \
                 match the number of entries in the shard interval list (posterior list size: {}, \
                 interval list size: {})",
                posteriors.len(),
                spans.len()
            )));
        }
        if spans.len() != baselines.len() {
            return Err(illegal_state(format!(
                "The number of entries in the baseline copy-number file for shard {shard} does not \
                 match the number of entries in the shard interval list (baseline copy-number list \
                 size: {}, interval list size: {})",
                baselines.len(),
                spans.len()
            )));
        }
        let state = |column: &String| {
            let Some(number) = column.strip_prefix("COPY_NUMBER_") else {
                return Err(bad_input(
                    "The column names of the copy number posterior file must start with \
                     COPY_NUMBER_."
                        .to_string(),
                ));
            };
            number.parse::<i32>().map(i64::from).map_err(|_| {
                bad_input(format!(
                    "Could not parse copy-number column string ({column}) to an integer \
                     copy-number."
                ))
            })
        };
        let states: Vec<i64> = columns.iter().map(state).collect::<Result<_, _>>()?;
        for ((span, row), baseline) in spans.iter().zip(&posteriors).zip(&baselines) {
            let values: Vec<f64> = row
                .iter()
                .map(|v| java_double(v))
                .collect::<Result<_, _>>()?;
            // `calculateCopyNumberPLVector`: `DoubleStream.max`, NaN if any is NaN.
            let largest = values.iter().copied().fold(f64::NEG_INFINITY, |a, b| {
                if a.is_nan() || b.is_nan() {
                    f64::NAN
                } else {
                    a.max(b)
                }
            });
            let pl: Vec<i64> = values
                .iter()
                .map(|v| (-10.0 * (v - largest) * std::f64::consts::LOG10_E).floor() as i32 as i64)
                .collect();
            // `Stream.max(comparingDouble)`: the first of equal maxima.
            let mut best = 0;
            for (i, v) in values.iter().enumerate() {
                if v.total_cmp(&values[best]) == std::cmp::Ordering::Greater {
                    best = i;
                }
            }
            let map = states[best];
            let mut sorted = pl.clone();
            sorted.sort_unstable();
            if sorted[0] != 0 {
                return Err(illegal_state(
                    "Something went wrong. Smallest copy number posterior score must be 0",
                ));
            }
            let reference = if start.allosomal.contains(&span.contig) {
                baseline[0].parse::<i64>().map_err(|_| {
                    bad_input(format!("Expected an int value but found {}", baseline[0]))
                })?
            } else {
                start.autosomal_ref
            };
            let allele = if map > reference {
                super::joint_germline_cnv::dup_allele()
            } else if map < reference {
                super::joint_germline_cnv::del_allele()
            } else {
                ref_allele()
            };
            let mut genotype = Genotype::new(&start.sample, vec![allele]);
            genotype.extended = vec![
                ("CN".to_string(), Value::Int(map)),
                (
                    "CNLP".to_string(),
                    Value::List(pl.iter().map(|&p| Value::Int(p)).collect()),
                ),
                ("CNQ".to_string(), Value::Int(sorted[1])),
            ];
            let mut record =
                VariantContext::new(&span.contig, i64::from(span.start), all_alleles.clone());
            record.stop = i64::from(span.end);
            record.id = format!("CNV_{}_{}_{}", span.contig, span.start, span.end);
            record.attributes = vec![("END".to_string(), Value::Int(i64::from(span.end)))];
            record.genotypes = vec![genotype].into();
            records.push(record);
        }
    }
    // `--sites-only-vcf-output` is the writer's: `createVCFWriter` drops the genotypes.
    apply_sites_only(parser, &mut header, &mut records);
    write_vcf_honouring_lenient(parser, &header, &records)
}

const SEGMENT_CALLS: PythonResource = PythonResource {
    name: "segment_gcnv_calls.py",
    text: include_str!("python/segment_gcnv_calls.py"),
};

/// One row of an `IntegerCopyNumberSegmentCollection`.
struct Segment {
    contig: String,
    start: i64,
    end: i64,
    num_points: i64,
    call: i64,
    baseline: i64,
    qualities: [f64; 4],
}

/// `executeSegmentGermlineCNVCallsPythonScript` into a temporary directory, then the segments
/// table it leaves for the sample, read as `IntegerCopyNumberSegmentCollection` reads it.
fn segment(parser: &Parser, start: &Start) -> Result<Vec<Segment>, Thrown> {
    let tmp_dir = java_tmp_dir(parser);
    let output = ScriptDirectory::under(&tmp_dir, "gcnv-segmented-calls")?;
    let mut args = vec![
        "--ploidy_calls_path".to_string(),
        canonical_path(&require(parser, "contig-ploidy-calls")),
        "--model_shards".to_string(),
    ];
    args.extend(start.models.iter().map(|p| canonical_path(p)));
    args.push("--calls_shards".to_string());
    args.extend(start.calls.iter().map(|p| canonical_path(p)));
    args.extend([
        "--output_path".to_string(),
        canonical_path(&output.0.display().to_string()),
        "--sample_index".to_string(),
        start.sample_index.to_string(),
    ]);
    for (name, python) in [
        ("input-intervals-vcf", "--intervals_vcf"),
        ("clustered-breakpoints", "--clustered_vcf"),
    ] {
        if let Some(path) = argument(parser, name) {
            args.extend([python.to_string(), path]);
        }
    }
    let script = python_resource(&tmp_dir, &SEGMENT_CALLS)?;
    run_python_script(&script.0, &args)?;

    let path = output
        .0
        .join(format!("SAMPLE_{}", start.sample_index))
        .join("copy_number_segments.tsv")
        .display()
        .to_string();
    let (sample, columns, rows) = tables::read_sample_rows(&path)?;
    let at = |name: &str| columns.iter().position(|c| c == name);
    let names = [
        "CONTIG",
        "START",
        "END",
        "NUM_POINTS",
        "CALL_COPY_NUMBER",
        "BASELINE_COPY_NUMBER",
        "QUALITY_SOME_CALLED",
        "QUALITY_ALL_CALLED",
        "QUALITY_START",
        "QUALITY_END",
    ];
    let Some(index) = names.iter().map(|n| at(n)).collect::<Option<Vec<usize>>>() else {
        return Err(bad_input(format!(
            "Bad header in file.  Not all mandatory columns are present.  Missing: {}",
            names
                .iter()
                .filter(|n| at(n).is_none())
                .copied()
                .collect::<Vec<_>>()
                .join(", ")
        )));
    };
    let int = |text: &str| {
        text.parse::<i64>()
            .map_err(|_| bad_input(format!("Expected an int value but found {text}")))
    };
    let segments = rows
        .iter()
        .map(|row| {
            Ok(Segment {
                contig: row[index[0]].clone(),
                start: int(&row[index[1]])?,
                end: int(&row[index[2]])?,
                num_points: int(&row[index[3]])?,
                call: int(&row[index[4]])?,
                baseline: int(&row[index[5]])?,
                qualities: [
                    java_double(&row[index[6]])?,
                    java_double(&row[index[7]])?,
                    java_double(&row[index[8]])?,
                    java_double(&row[index[9]])?,
                ],
            })
        })
        .collect::<Result<Vec<_>, Thrown>>()?;
    if sample != start.sample {
        return Err(illegal_state(format!(
            "Sample name found in the header of copy-number segments file is different from the \
             expected sample name (found: {sample}, expected: {}).",
            start.sample
        )));
    }
    Ok(segments)
}

/// `generateSegmentsVCFFileFromAllShards`.
fn segments_vcf(parser: &Parser, start: &Start) -> Result<String, Thrown> {
    let segments = segment(parser, start)?;
    let cohort = match argument(parser, "clustered-breakpoints") {
        Some(path) => Some(clustered_cohort(&path)?),
        None => None,
    };
    let thresholds = Thresholds {
        duplication: number_or(parser, "duplication-qs-threshold", 50),
        het_deletion: number_or(parser, "het-deletion-qs-threshold", 100),
        hom_deletion: number_or(parser, "hom-deletion-qs-threshold", 400),
        site_frequency: scalar(parser, "site-frequency-threshold")
            .and_then(|text| text.parse().ok())
            .unwrap_or(0.01),
    };
    // `ReferenceUtils.createReferenceReader`: with a reference each segment's REF is its first base.
    let mut fasta = match argument(parser, "reference") {
        Some(path) => Some(
            gatk_engine::reference::ReferenceFileSource::open(std::path::Path::new(&path))
                .map_err(|error| Thrown::user(format!("{error:?}")))?,
        ),
        None => None,
    };

    let mut header = VcfHeader::new();
    header.samples = vec![start.sample.clone()];
    header
        .lines
        .extend(default_tool_vcf_header_lines(parser, TOOL));
    header.lines.push(HeaderLine::Unstructured {
        key: "gcnvVcfSchemaVersion".to_string(),
        value: "2.0".to_string(),
    });
    header.lines.extend(contig_lines(&start.dictionary));
    header.lines.extend([
        compound("INFO", "SVTYPE", Cardinality::Fixed(1), LineType::String, "Type of structural variant"),
        compound("INFO", "SVLEN", Cardinality::Unbounded, LineType::Integer, "Difference in length between REF and ALT alleles"),
        compound("INFO", "AC_Orig", Cardinality::A, LineType::Integer, "Original AC"),
        compound("INFO", "AF_Orig", Cardinality::A, LineType::Float, "Original AF"),
        compound("INFO", "AN_Orig", Cardinality::Fixed(1), LineType::Integer, "Original AN"),
        compound("FORMAT", "GT", Cardinality::Fixed(1), LineType::String, "Segment genotype"),
        compound("FORMAT", "CN", Cardinality::Fixed(1), LineType::Integer, "Segment most-likely copy-number call"),
        compound("FORMAT", "NP", Cardinality::Fixed(1), LineType::Integer, "Number of points (i.e. targets or bins) in the segment"),
        compound("FORMAT", "QS", Cardinality::Fixed(1), LineType::Integer, "Complementary Phred-scaled probability that at least one point (i.e. target or bin) in the segment agrees with the segment copy-number call"),
        compound("FORMAT", "QA", Cardinality::Fixed(1), LineType::Integer, "Complementary Phred-scaled probability that all points (i.e. targets or bins) in the segment agree with the segment copy-number call"),
        compound("FORMAT", "QSS", Cardinality::Fixed(1), LineType::Integer, "Complementary Phred-scaled probability that the segment start position is a genuine copy-number changepoint"),
        compound("FORMAT", "QSE", Cardinality::Fixed(1), LineType::Integer, "Complementary Phred-scaled probability that the segment end position is a genuine copy-number changepoint"),
        compound("INFO", "END", Cardinality::Fixed(1), LineType::Integer, "End coordinate of the variant"),
        HeaderLine::Filter {
            id: "LOW_QS".to_string(),
            description: "Depth-only copy number record whose QS value is lower than user specified threshold".to_string(),
        },
        HeaderLine::Filter {
            id: "FREQ".to_string(),
            description: "Depth-only copy number record whose AF value is higher than user specified threshold".to_string(),
        },
    ]);

    let mut records = Vec::new();
    for segment in segments {
        let [qs, qa, qss, qse] = segment.qualities;
        let call = segment.call;
        let reference = if start.allosomal.contains(&segment.contig) {
            segment.baseline
        } else {
            start.autosomal_ref
        };
        let refa = match fasta.as_mut() {
            // `getRefBaseAtPosition`: `getSubsequenceAt(contig, start, start)`.
            Some(fasta) => {
                let start_base = segment.start as i32;
                let base = match fasta.query(&segment.contig, start_base, start_base) {
                    Ok(base) => base,
                    // `MissingContigInSequenceDictionary` (row 18 of this tool's t=2 array).
                    Err(error) => {
                        let sequences = reference_dictionary(parser)?
                            .map(|dictionary| dictionary.sequences)
                            .unwrap_or_default();
                        let message = if sequences.iter().any(|q| q.name == segment.contig) {
                            format!("{error:?}")
                        } else {
                            format!(
                                "Contig {} not present in the sequence dictionary {}\n",
                                segment.contig,
                                gatk_tools::sequence_dictionary::pretty_print(&sequences)
                            )
                        };
                        return Err(Thrown::user(message));
                    }
                };
                Allele::from_str(&String::from_utf8_lossy(&base), true).map_err(|error| {
                    Thrown::non_user(PORT_FAILURE, format!("REF base: {error:?}"))
                })?
            }
            None => ref_allele(),
        };
        let mut alleles = vec![refa.clone()];
        if call > reference {
            alleles.push(super::joint_germline_cnv::dup_allele());
        } else if call < reference {
            alleles.push(super::joint_germline_cnv::del_allele());
        }
        let genotype_alleles = super::joint_germline_cnv::alleles_from_copy_number(
            call as i32,
            reference as i32,
            &refa,
        );
        let mut genotype = Genotype::new(&start.sample, genotype_alleles);
        genotype.extended = vec![
            ("CN".to_string(), Value::Int(call)),
            ("NP".to_string(), Value::Int(segment.num_points)),
            ("QS".to_string(), Value::Int(fast_math_round(qs))),
            ("QA".to_string(), Value::Int(fast_math_round(qa))),
            ("QSS".to_string(), Value::Int(fast_math_round(qss))),
            ("QSE".to_string(), Value::Int(fast_math_round(qse))),
        ];
        let mut record = VariantContext::new(&segment.contig, segment.start, alleles);
        record.stop = segment.end;
        record.id = format!("CNV_{}_{}_{}", segment.contig, segment.start, segment.end);
        record.attributes = vec![("END".to_string(), Value::Int(segment.end))];
        record.genotypes = vec![genotype].into();
        record.log10_p_error = qs / -10.0;
        if let Some(cohort) = &cohort {
            let frequencies = match_cohort(cohort, &segment, &start.sample, &mut record);
            record.filters = Some(info_filters(&segment, &frequencies, &thresholds));
        }
        records.push(record);
    }
    // `--sites-only-vcf-output` is the writer's: `createVCFWriter` drops the genotypes.
    apply_sites_only(parser, &mut header, &mut records);
    write_vcf_honouring_lenient(parser, &header, &records)
}

/// The QS thresholds and the site frequency `getInfoFilters` applies against a cohort VCF.
struct Thresholds {
    duplication: i32,
    het_deletion: i32,
    hom_deletion: i32,
    site_frequency: f64,
}

/// The `--clustered-breakpoints` VCF's records, in file order.
///
/// shortcut: read whole rather than queried through its index, so a cohort VCF without one is
/// accepted where GATK's `query` would refuse it; upgrade when a row gives one.
fn clustered_cohort(path: &str) -> Result<Vec<VariantContext>, Thrown> {
    let bytes = std::fs::read(path).map_err(|error| {
        Thrown::non_user(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!("Error - IO problem with file {path}: {error}"),
        )
    })?;
    let text = if path.ends_with(".gz") {
        gatk_engine::bgzf::decompress_all(&bytes).map_err(|error| {
            Thrown::non_user(
                PORT_FAILURE,
                format!("could not decompress {path}: {error}"),
            )
        })?
    } else {
        bytes
    };
    gatk_engine::feature_reader::read_vcf(&String::from_utf8_lossy(&text))
        .map(|file| file.records)
        .map_err(|error| {
            Thrown::non_user(PORT_FAILURE, format!("could not read {path}: {error:?}"))
        })
}

/// The cohort part of `composeVariantContext`: the first cohort record with the segment's exact
/// span gives its annotations, renamed, and the sample's genotype. Returns its `AF` as doubles,
/// empty when nothing matched.
fn match_cohort(
    cohort: &[VariantContext],
    segment: &Segment,
    sample: &str,
    record: &mut VariantContext,
) -> Vec<f64> {
    let Some(cohort_vc) = cohort.iter().find(|vc| {
        vc.contig == segment.contig && vc.start == segment.start && vc.stop == segment.end
    }) else {
        // `logger.warn("No matching cohort VC at ...")`, which `--verbosity ERROR` hides.
        return Vec::new();
    };
    let attribute = |key: &str| {
        cohort_vc
            .attributes
            .iter()
            .find(|(name, _)| name == key)
            .map(|(_, value)| value.clone())
    };
    let mut frequencies = Vec::new();
    for (from, to) in [
        ("AC", "AC_Orig"),
        ("AF", "AF_Orig"),
        ("AN", "AN_Orig"),
        ("SVTYPE", "SVTYPE"),
        ("SVLEN", "SVLEN"),
    ] {
        if let Some(value) = attribute(from) {
            if from == "AF" {
                frequencies = af_as_doubles(&value);
            }
            record.attributes.push((to.to_string(), value));
        }
    }
    let Some(genotype) = cohort_vc.genotype(sample) else {
        return frequencies;
    };
    // `uniquifiedAlleles` is a HashSet: the ref is swapped for the cohort's if it is not there
    // already, and a called genotype's alleles are added.
    let mut alleles = record.alleles.clone();
    if let Some(cohort_ref) = cohort_vc.alleles.first() {
        if !alleles.contains(cohort_ref) {
            alleles.retain(|allele| *allele != ref_allele());
            alleles.push(cohort_ref.clone());
        }
    }
    if !genotype.alleles.iter().all(Allele::is_no_call) {
        for allele in &genotype.alleles {
            if !alleles.contains(allele) {
                alleles.push(allele.clone());
            }
        }
    }
    record.alleles = java_hash_set_order(alleles);
    if let Some(ours) = record.genotypes.iter_mut().next() {
        ours.alleles = genotype.alleles.clone();
    }
    frequencies
}

/// `getAttributeAsDoubleList(AF, 0.0)`: each value as a double, an unparseable one as zero.
fn af_as_doubles(value: &Value) -> Vec<f64> {
    let one = |value: &Value| match value {
        Value::Double(number) => *number,
        Value::Int(number) => *number as f64,
        Value::Str(text) => text.parse().unwrap_or(0.0),
        _ => 0.0,
    };
    match value {
        Value::List(values) => values.iter().map(one).collect(),
        Value::Str(text) => text
            .split(',')
            .map(|part| part.parse().unwrap_or(0.0))
            .collect(),
        other => vec![one(other)],
    }
}

/// A `HashSet<Allele>` of a few alleles as `VariantContext.makeAlleles` lists it: the reference
/// first, the rest in the set's iteration order, which is the bucket of
/// `Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)` in a 16-bucket table.
fn java_hash_set_order(alleles: Vec<Allele>) -> Vec<Allele> {
    let bucket = |allele: &Allele| {
        let bases = allele.display_string();
        let mut hash: i32 = 1;
        for byte in bases.bytes() {
            hash = hash.wrapping_mul(31).wrapping_add(i32::from(byte as i8));
        }
        let hash = hash
            .wrapping_mul(31)
            .wrapping_add(if allele.is_reference() { 1231 } else { 1237 });
        ((hash ^ ((hash as u32) >> 16) as i32) & 15) as usize
    };
    let (mut reference, mut others): (Vec<Allele>, Vec<Allele>) =
        alleles.into_iter().partition(Allele::is_reference);
    // A stable sort keeps insertion order within a bucket, as the bucket's list does.
    others.sort_by_key(|allele| bucket(allele));
    reference.extend(others);
    reference
}

/// `getInfoFilters`: `LOW_QS` under the event type's threshold, and `FREQ` when every cohort
/// frequency reaches the site threshold, which an empty list (no matching record) also does.
fn info_filters(segment: &Segment, frequencies: &[f64], thresholds: &Thresholds) -> Vec<String> {
    let threshold = if segment.call == 0 {
        thresholds.hom_deletion
    } else if segment.call > segment.baseline {
        thresholds.duplication
    } else if segment.call < segment.baseline {
        thresholds.het_deletion
    } else {
        0
    };
    let mut filters = Vec::new();
    if segment.qualities[0] < f64::from(threshold) {
        filters.push("LOW_QS".to_string());
    }
    if frequencies
        .iter()
        .all(|af| *af >= thresholds.site_frequency)
    {
        filters.push("FREQ".to_string());
    }
    filters
}

/// `concatenateDenoisedCopyRatioFiles`.
fn denoised_table(start: &Start) -> Result<String, Thrown> {
    let mut text = tables::header(&start.sample, Some(&start.dictionary));
    text.push_str("CONTIG\tSTART\tEND\tLINEAR_COPY_RATIO\n");
    for (shard, spans) in start.intervals.iter().enumerate() {
        let (_, rows) = shard_rows(
            start,
            shard,
            "mu_denoised_copy_ratio_t.tsv",
            "denoised copy ratio file",
        )?;
        if spans.len() != rows.len() {
            return Err(illegal_state(format!(
                "The number of entries in denoised copy ratio file for shard {shard} does not match \
                 the number of entries in the shard interval list (copy ratio list size: {}, \
                 interval list size: {})",
                rows.len(),
                spans.len()
            )));
        }
        for (span, row) in spans.iter().zip(&rows) {
            let value = java_double(&row[0])?;
            // `DataLine.append(double)`: a whole value as a long.
            let rounded = fast_math_round(value);
            let printed = if rounded as f64 == value {
                rounded.to_string()
            } else {
                jmath::to_string::double_to_string(value)
            };
            text.push_str(&format!(
                "{}\t{}\t{}\t{printed}\n",
                span.contig, span.start, span.end
            ));
        }
    }
    Ok(text)
}

pub(super) fn run(parser: &Parser, dictionary: &[SequenceRecord]) -> Outcome {
    let start = on_traversal_start(parser, dictionary)?;
    let intervals = intervals_vcf(parser, &start)?;
    write_variant_output(
        parser,
        &require(parser, "output-genotyped-intervals"),
        &intervals,
    )?;
    let segments = segments_vcf(parser, &start)?;
    write_variant_output(
        parser,
        &require(parser, "output-genotyped-segments"),
        &segments,
    )?;
    let denoised = denoised_table(&start)?;
    write_file(
        &require(parser, "output-denoised-copy-ratios"),
        denoised.as_bytes(),
    )?;
    Ok(None)
}

#[cfg(test)]
mod clustered_tests {
    use super::*;

    fn allele(text: &str) -> Allele {
        let reference = text.ends_with('*');
        Allele::from_str(text.trim_end_matches('*'), reference).expect("an allele")
    }

    /// The orders htsjdk 5.0.0 gave these `HashSet`s, through `VariantContextBuilder.make()`.
    #[test]
    fn alleles_come_in_the_hash_sets_order() {
        for (given, expected) in [
            ("N* <DEL> <DUP>", "N* <DEL> <DUP>"),
            ("N* <DUP> <DEL>", "N* <DEL> <DUP>"),
            ("N* <DUP>", "N* <DUP>"),
            ("A* <DEL> <DUP> N", "A* <DEL> <DUP> N"),
            ("C* <DUP> <DEL>", "C* <DEL> <DUP>"),
        ] {
            let ordered = java_hash_set_order(given.split(' ').map(allele).collect());
            assert_eq!(
                ordered,
                expected.split(' ').map(allele).collect::<Vec<_>>(),
                "{given}"
            );
        }
    }

    #[test]
    fn filters_follow_the_event_type_and_the_cohort_frequency() {
        let thresholds = Thresholds {
            duplication: 50,
            het_deletion: 100,
            hom_deletion: 400,
            site_frequency: 0.01,
        };
        let segment = |call, qs| Segment {
            contig: "1".to_string(),
            start: 1,
            end: 2,
            num_points: 1,
            call,
            baseline: 2,
            qualities: [qs, 0.0, 0.0, 0.0],
        };
        let filters = |call, qs, af: &[f64]| info_filters(&segment(call, qs), af, &thresholds);
        assert_eq!(filters(0, 399.0, &[0.001]), vec!["LOW_QS"]);
        assert_eq!(filters(1, 399.0, &[0.001]), Vec::<String>::new());
        assert_eq!(filters(3, 49.0, &[0.5]), vec!["LOW_QS", "FREQ"]);
        // No matching cohort record: `allMatch` over nothing is true.
        assert_eq!(filters(2, 0.0, &[]), vec!["FREQ"]);
    }
}
