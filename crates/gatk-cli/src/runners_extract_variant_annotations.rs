//! `ExtractVariantAnnotations`: the annotations of the variants a set of resources labels, written
//! as an HDF5 matrix, a reservoir of unlabelled ones beside it, and a sites-only VCF of the
//! labelled sites.
//!
//! The decisions are [`gatk_tools::extract_variant_annotations`]'s and the HDF5 file is
//! [`gatk_tools::hdf5_writer`]'s. What is here is the walker, in the reference's order:
//!
//! * **`onTraversalStart`**: the output names checked, the resources' labels gathered (the
//!   reserved `snp` refused), allele-specific mode switched on when any requested annotation is
//!   declared `Number=A` (a requested annotation the header does not declare is the reference's
//!   `NullPointerException`), the matching strategy forced to the minimal representation in that
//!   mode, and the VCF's header written;
//! * **the traversal**: each record's alternates checked for filters and type, labelled by the
//!   resource records that START where it starts, and either added to the labelled data and the
//!   VCF or offered to the reservoir by Algorithm R, whose draws come from
//!   `new Random(--reservoir-sampling-random-seed)`;
//! * **`afterNthPass`**: the labelled matrix (skipped with a warning when nothing was labelled),
//!   then the reservoir's, which refuses an empty reservoir AFTER the first file is written.
use super::*;
use gatk_tools::extract_variant_annotations as extract;
use gatk_tools::hdf5_writer::{Data, Hdf5File};
use std::collections::{BTreeSet, HashMap};

/// One extracted record: its alternates, type and labels, as `Triple`s per datum.
pub(super) type Metadata = Vec<extract::Extracted>;

/// A resource: its labels and its records, each with the genotype facts the polymorphism check
/// reads.
pub(super) struct Resource {
    /// The path as given, where no index stands beside it to answer a query.
    unindexed: Option<String>,
    labels: BTreeSet<String>,
    records: ResourceRecords,
}

enum ResourceRecords {
    /// By where they start, which is all a match compares first; in file order within a start.
    Whole(HashMap<(String, i32), Vec<ResourceRecord>>),
    /// Read along a callset that is read along with them.
    Walked(Box<std::cell::RefCell<crate::vcf_stream::FeatureWindow<'static>>>),
}

/// A resource record, with `hasGenotypes` and `isPolymorphicInSamples`.
type ResourceRecord = (extract::Record, bool, bool);

/// The port's reduced record, from a decoded one.
pub(super) fn reduced(record: &htsjdk_vcf::variant::VariantContext) -> extract::Record {
    use htsjdk_vcf::variant::Value;
    let attributes = record
        .attributes
        .iter()
        .filter_map(|(key, value)| {
            let text = match value {
                Value::Str(text) => text.clone(),
                Value::List(values) => values
                    .iter()
                    .map(|value| match value {
                        Value::Str(text) => text.clone(),
                        other => other.format().unwrap_or_default(),
                    })
                    .collect::<Vec<_>>()
                    .join(","),
                Value::Bool(false) => return None,
                other => other.format().unwrap_or_default(),
            };
            Some((key.clone(), text))
        })
        .collect();
    extract::Record {
        attributes,
        ..site(record)
    }
}

/// [`reduced`] without its INFO, which is never read of a resource.
fn site(record: &htsjdk_vcf::variant::VariantContext) -> extract::Record {
    extract::Record {
        contig: record.contig.clone(),
        start: record.start as i32,
        reference: record.reference().base_string(),
        alternates: record
            .alternate_alleles()
            .iter()
            .map(|allele| allele.display_string())
            .collect(),
        filters: record.filters.clone().unwrap_or_default(),
        attributes: Vec::new(),
    }
}

/// `hasGenotypes` and `isPolymorphicInSamples` of a resource record.
fn genotype_facts(record: &htsjdk_vcf::variant::VariantContext) -> (bool, bool) {
    let has = record.genotypes.iter().next().is_some();
    let (mut called, mut reference) = (0, 0);
    for genotype in record.genotypes.iter() {
        for allele in &genotype.alleles {
            if allele.is_no_call() {
                continue;
            }
            called += 1;
            if allele.is_reference() {
                reference += 1;
            }
        }
    }
    (has, record.alleles.len() > 1 && called != reference)
}

fn resource_record(record: &htsjdk_vcf::variant::VariantContext) -> ResourceRecord {
    let (has, polymorphic) = genotype_facts(record);
    (site(record), has, polymorphic)
}

/// A resource that cannot be read along the callset. Never seen: the tool then reads it whole.
fn unwalkable() -> Thrown {
    Thrown::non_user(PORT_FAILURE, "a resource that is not sorted".to_string())
}

/// The labels the resources give one record, or one of its alternates.
fn matching_labels(
    record: &extract::Record,
    alternate: Option<&str>,
    resources: &[Resource],
    arguments: &extract::Arguments,
) -> Result<BTreeSet<String>, Thrown> {
    let mut labels = BTreeSet::new();
    for resource in resources {
        // `FeatureContext.getValues`, which is the first this run asks of the resource.
        if let Some(path) = &resource.unindexed {
            return Err(Thrown::user(format!(
                "Input {path} must support random access to enable queries by interval. If it's a \
                 file, please index it using the bundled tool IndexFeatureFile"
            )));
        }
        let matches = |(candidate, has_genotypes, polymorphic): &ResourceRecord| {
            extract::is_matching_variant(
                record,
                candidate,
                alternate,
                arguments.trust_all_polymorphic,
                *polymorphic,
                *has_genotypes,
                arguments.strategy,
            )
        };
        let matched = match &resource.records {
            ResourceRecords::Whole(records) => records
                .get(&(record.contig.clone(), record.start))
                .is_some_and(|at| at.iter().any(matches)),
            ResourceRecords::Walked(window) => {
                let start = i64::from(record.start);
                (window.borrow_mut())
                    .overlapping(&record.contig, start, start)
                    .ok_or_else(unwalkable)?
                    .any(|candidate| {
                        candidate.start == start && matches(&resource_record(candidate))
                    })
            }
        };
        if matched {
            labels.extend(resource.labels.iter().cloned());
        }
    }
    Ok(labels)
}

/// `extractVariantMetadata`.
pub(super) fn metadata(
    record: &extract::Record,
    resources: &[Resource],
    arguments: &extract::Arguments,
    extract_unlabeled: bool,
) -> Result<Metadata, Thrown> {
    if !extract::passes_filters(record, arguments) {
        return Ok(Vec::new());
    }
    if !arguments.allele_specific {
        let Some(kind) = extract::variant_type(record) else {
            return Err(Thrown::non_user(
                "java.lang.IllegalStateException",
                "Encountered unknown variant type: NO_VARIATION",
            ));
        };
        if arguments.modes.contains(&kind) {
            let labels = matching_labels(record, None, resources, arguments)?;
            if extract_unlabeled || !labels.is_empty() {
                return Ok(vec![extract::Extracted {
                    alternates: record.alternates.clone(),
                    variant_type: kind,
                    labels,
                }]);
            }
        }
        return Ok(Vec::new());
    }
    let extracted: Result<Metadata, Thrown> = record
        .alternates
        .iter()
        .filter(|alternate| *alternate != "*")
        .filter(|alternate| {
            arguments
                .modes
                .contains(&extract::allele_specific_variant_type(
                    &record.reference,
                    alternate,
                ))
        })
        .map(|alternate| {
            Ok(extract::Extracted {
                alternates: vec![alternate.clone()],
                variant_type: extract::allele_specific_variant_type(&record.reference, alternate),
                labels: matching_labels(record, Some(alternate), resources, arguments)?,
            })
        })
        .collect();
    Ok(extracted?
        .into_iter()
        .filter(|extracted| extract_unlabeled || !extracted.labels.is_empty())
        .collect())
}

/// `LabeledVariantAnnotationsData`: the rows of the records, a column at a time.
pub(super) struct Columns {
    allele_specific: bool,
    omit_alleles: bool,
    /// Indexed in the order they first appear.
    contigs: Vec<String>,
    contig: Vec<f64>,
    start: Vec<f64>,
    end: Vec<f64>,
    reference: Vec<String>,
    alternate: Vec<String>,
    annotations: Vec<f64>,
    snp: Vec<f64>,
    /// Each label, and whether each row has it.
    pub(super) labels: Vec<(String, Vec<bool>)>,
}

impl Columns {
    pub(super) fn new(labels: &[String], allele_specific: bool, omit_alleles: bool) -> Columns {
        Columns {
            allele_specific,
            omit_alleles,
            contigs: Vec::new(),
            contig: Vec::new(),
            start: Vec::new(),
            end: Vec::new(),
            reference: Vec::new(),
            alternate: Vec::new(),
            annotations: Vec::new(),
            snp: Vec::new(),
            labels: (labels.iter().map(|label| (label.clone(), Vec::new()))).collect(),
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.contig.is_empty()
    }

    pub(super) fn push(&mut self, row: extract::Row) {
        let at = (self.contigs.iter().position(|contig| *contig == row.contig))
            .unwrap_or(self.contigs.len());
        if at == self.contigs.len() {
            self.contigs.push(row.contig);
        }
        self.contig.push(at as f64);
        self.start.push(f64::from(row.start));
        self.end.push(f64::from(row.end));
        if !self.omit_alleles {
            self.reference.push(row.reference);
            self.alternate.push(if self.allele_specific {
                row.alternates[0].clone()
            } else {
                row.alternates.join(",")
            });
        }
        self.annotations.extend(row.annotations);
        let is_snp = row.variant_type == extract::VariantType::Snp;
        self.snp.push(f64::from(is_snp));
        for (label, rows) in &mut self.labels {
            rows.push(row.labels.contains(label));
        }
    }

    /// `writeHDF5`.
    pub(super) fn into_hdf5(self, names: &[String]) -> Vec<u8> {
        let rows = self.contig.len();
        let mut file = Hdf5File::new();
        // `writeIntervals`.
        file.double_matrix(
            "/intervals/transposed_index_start_end",
            &[self.contig, self.start, self.end],
        );
        file.string_array("/intervals/indexed_contig_names", &self.contigs);
        if !self.omit_alleles {
            file.dataset("/alleles/ref", Data::Strings(self.reference));
            file.dataset("/alleles/alt", Data::Strings(self.alternate));
        }
        file.string_array("/annotations/names", names);
        // `writeChunkedDoubleMatrix`, which needs one chunk for any matrix this corpus makes.
        file.double_array("/annotations/num_rows", &[rows as f64]);
        file.double_array("/annotations/num_columns", &[names.len() as f64]);
        file.double_array("/annotations/num_chunks", &[1.0]);
        file.dataset(
            "/annotations/chunk_0",
            Data::Doubles {
                shape: vec![rows as u64, if rows == 0 { 0 } else { names.len() as u64 }],
                values: self.annotations,
            },
        );
        file.double_array("/labels/snp", &self.snp);
        for (label, rows) in &self.labels {
            let rows: Vec<f64> = rows.iter().map(|has| f64::from(*has)).collect();
            file.double_array(&format!("/labels/{label}"), &rows);
        }
        file.to_bytes()
    }
}

/// `CopyNumberArgumentValidationUtils.validateOutputFiles`: a file that does not exist needs a
/// parent that can be written.
pub(super) fn validate_output_files(paths: &[&str]) -> Result<(), Thrown> {
    for path in paths {
        let parent = std::path::Path::new(path)
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty())
            .unwrap_or(std::path::Path::new("."));
        if !std::path::Path::new(path).exists() && !parent.is_dir() {
            return Err(Thrown::user(format!(
                "Couldn't write file {} because : The output file is not writeable.",
                java_absolute_path(path)
            )));
        }
    }
    Ok(())
}

/// What `LabeledVariantAnnotationsWalker.onTraversalStart` settles before the VCF's header.
pub(super) struct LabelledStart {
    pub(super) annotations_path: String,
    pub(super) vcf_path: String,
    pub(super) resources: Vec<Resource>,
    pub(super) arguments: extract::Arguments,
    pub(super) allele_specific: bool,
    pub(super) names: Vec<String>,
    pub(super) sorted_labels: Vec<String>,
}

/// `LabeledVariantAnnotationsWalker.onTraversalStart`, up to the VCF's header.
///
/// `walked` is for a callset read a record at a time, whose resources are then read along with it.
/// One that cannot be is a refusal, on which the tool reads everything whole.
pub(super) fn labelled_walker_start(
    parser: &Parser,
    prefix: &str,
    header_lines: &[htsjdk_vcf::header::HeaderLine],
    walked: bool,
) -> Result<LabelledStart, Thrown> {
    // The resources are feature inputs, opened at startup.
    let resource_values: Vec<(String, Vec<(String, String)>)> = parser
        .definitions()
        .iter()
        .find(|definition| definition.long_name() == "resource")
        .map(|definition| {
            let one = |value: &gatk_barclay::Value| match value {
                gatk_barclay::Value::Tagged {
                    value, attributes, ..
                } => Some((value.clone(), attributes.clone())),
                gatk_barclay::Value::Str(text) => Some((text.clone(), Vec::new())),
                _ => None,
            };
            match &definition.value {
                gatk_barclay::Value::List(values) => values.iter().filter_map(one).collect(),
                other => one(other).into_iter().collect(),
            }
        })
        .unwrap_or_default();
    let mut resources = Vec::new();
    for (path, attributes) in &resource_values {
        if walked {
            let (file, lines, header_lines) = open_vcf_stream(path).ok_or_else(unwalkable)?;
            // The window lives as long as the tool, and so does the header it reads with.
            let file: &'static htsjdk_vcf::reader::VcfFile = Box::leak(Box::new(file));
            let body = crate::vcf_stream::Body::Stream(lines);
            let window = crate::vcf_stream::FeatureWindow::new(
                crate::vcf_stream::Records::new(body, file, header_lines),
                header_contigs(&file.header),
                {
                    let path = path.clone();
                    move || open_vcf_stream(&path).map(|(_, lines, _)| lines)
                },
            );
            let records = ResourceRecords::Walked(Box::new(window.into()));
            resources.push((path.clone(), attributes.clone(), records));
            continue;
        }
        let (_, resource_text) = open_feature_input(path)?;
        let resource_file =
            htsjdk_vcf::reader::read_vcf(&resource_text).map_err(|failure| Thrown {
                failure: Failure::User,
                exception: "htsjdk.tribble.TribbleException",
                message: Some(failure.error.message()),
            })?;
        let mut records: HashMap<_, Vec<ResourceRecord>> = HashMap::new();
        for record in &resource_file.records {
            (records.entry((record.contig.clone(), record.start as i32)))
                .or_default()
                .push(resource_record(record));
        }
        let records = ResourceRecords::Whole(records);
        resources.push((path.clone(), attributes.clone(), records));
    }

    // `onTraversalStart`.
    let mut ignored: BTreeSet<String> = arguments(parser, "ignore-filter").into_iter().collect();
    ignored.remove("null");
    let modes: BTreeSet<extract::VariantType> = {
        let listed = arguments(parser, "mode");
        let listed = if listed.is_empty() {
            match scalar(parser, "mode") {
                Some(value) => value
                    .trim_matches(|c| c == '[' || c == ']')
                    .split(", ")
                    .map(str::to_string)
                    .collect(),
                None => vec!["SNP".to_string(), "INDEL".to_string()],
            }
        } else {
            listed
        };
        listed
            .iter()
            .filter_map(|mode| match mode.as_str() {
                "SNP" => Some(extract::VariantType::Snp),
                "INDEL" => Some(extract::VariantType::Indel),
                _ => None,
            })
            .collect()
    };
    let gzip = !flag(parser, "do-not-gzip-vcf-output");
    let annotations_path = format!("{prefix}{}", extract::ANNOTATIONS_HDF5_SUFFIX);
    let vcf_path = format!("{prefix}{}", if gzip { ".vcf.gz" } else { ".vcf" });
    validate_output_files(&[&annotations_path, &vcf_path])?;
    let mut labels: BTreeSet<String> = BTreeSet::new();
    let mut loaded = Vec::new();
    for (path, attributes, records) in resources {
        let own: BTreeSet<String> = attributes
            .iter()
            .filter(|(_, value)| value == "true")
            .map(|(key, _)| key.clone())
            .collect();
        labels.extend(own.iter().cloned());
        let indexed = std::path::Path::new(&index_feature_file::default_output(&path)).is_file();
        loaded.push(Resource {
            unindexed: (!indexed).then_some(path),
            labels: own,
            records,
        });
    }
    extract::check_resource_labels(&labels).map_err(|message| Thrown {
        failure: Failure::User,
        exception: "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        message: Some(message),
    })?;

    // `isAlleleSpecificAnnotationRequested`: the first requested name the header does not declare
    // is a `NullPointerException`, unless a `Number=A` one came first.
    let requested: Vec<String> = arguments(parser, "annotation");
    let mut distinct: Vec<String> = Vec::new();
    for name in &requested {
        if !distinct.contains(name) {
            distinct.push(name.clone());
        }
    }
    let mut allele_specific = false;
    for name in &distinct {
        let line = header_lines.iter().find_map(|line| match line {
            htsjdk_vcf::header::HeaderLine::Compound {
                key, id, number, ..
            } if key == "INFO" && id == name => Some(*number),
            _ => None,
        });
        match line {
            None => {
                return Err(Thrown::non_user(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"htsjdk.variant.vcf.VCFInfoHeaderLine.getCountType()\" because \
                     the return value of \"htsjdk.variant.vcf.VCFHeader.getInfoHeaderLine(String)\" \
                     is null",
                ))
            }
            Some(htsjdk_vcf::header::Cardinality::A) => {
                allele_specific = true;
                break;
            }
            Some(_) => {}
        }
    }
    let strategy = match scalar(parser, "resource-matching-strategy").as_deref() {
        Some("START_POSITION_AND_GIVEN_REPRESENTATION") => {
            extract::MatchingStrategy::StartPositionAndGivenRepresentation
        }
        Some("START_POSITION_AND_MINIMAL_REPRESENTATION") => {
            extract::MatchingStrategy::StartPositionAndMinimalRepresentation
        }
        _ => extract::MatchingStrategy::StartPosition,
    };
    let arguments = extract::Arguments {
        modes,
        ignored_filters: ignored,
        ignore_all_filters: flag(parser, "ignore-all-filters"),
        trust_all_polymorphic: !flag(parser, "do-not-trust-all-polymorphic"),
        strategy: if allele_specific {
            extract::MatchingStrategy::StartPositionAndMinimalRepresentation
        } else {
            strategy
        },
        allele_specific,
    };
    let names = extract::sorted_annotation_names(&requested);
    let sorted_labels: Vec<String> = labels.iter().cloned().collect();
    Ok(LabelledStart {
        annotations_path,
        vcf_path,
        resources: loaded,
        arguments,
        allele_specific,
        names,
        sorted_labels,
    })
}

pub fn extract_variant_annotations(parser: &Parser) -> Outcome {
    if let Some(outcome) = extract_streamed(parser) {
        return outcome;
    }
    let VariantWalkerStart {
        input,
        text,
        intervals,
        ..
    } = variant_walker_startup(parser, "ExtractVariantAnnotations")?;
    let prefix = argument(parser, "output").ok_or_else(|| {
        Thrown::command_line("Argument output was missing: Argument 'output' is required")
    })?;
    let file = htsjdk_vcf::reader::read_vcf(&text).map_err(|failure| Thrown {
        failure: Failure::User,
        exception: "htsjdk.tribble.TribbleException",
        message: Some(failure.error.message()),
    })?;
    let start = labelled_walker_start(parser, &prefix, &file.header.lines, false)?;
    let header = labels_header(parser, &start, vcf_dictionary(&text))?;
    let vcf_path = start.vcf_path.clone();
    let mut extraction = Extraction::new(parser, start);
    let mut written = Vec::new();
    for record in variants_in_traversal(&file.records, intervals.as_deref(), &input)? {
        written.extend(extraction.of(record)?);
    }
    let text = htsjdk_vcf::vcf_file::write_vcf(&header, &written)
        .map_err(|error| Thrown::user(format!("{error:?}")))?;
    extraction.finish(&prefix, || write_variant_output(parser, &vcf_path, &text))
}

/// The tool with its callset read and its sites written one at a time; `None` where that cannot be
/// done, and on any refusal.
fn extract_streamed(parser: &Parser) -> Option<Outcome> {
    let prefix = argument(parser, "output")?;
    let input = StreamedVariants::open(parser, "ExtractVariantAnnotations")?;
    let start = labelled_walker_start(parser, &prefix, &input.file.header.lines, true).ok()?;
    let dictionary = vcf_dictionary(&input.walker.text);
    let header = labels_header(parser, &start, dictionary).ok()?;
    let vcf_path = start.vcf_path.clone();
    let mut extraction = Extraction::new(parser, start);
    write_streamed(parser, &input, &vcf_path, false, header, |record| {
        extraction.of(&record).ok()
    })?;
    Some(extraction.finish(&prefix, || Ok(())))
}

/// The header of the sites labelled, written before the first record.
fn labels_header(
    parser: &Parser,
    start: &LabelledStart,
    dictionary: htsjdk_bam::header::SamHeader,
) -> Result<htsjdk_vcf::VcfHeader, Thrown> {
    use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};
    let mut lines: Vec<HeaderLine> = (start.sorted_labels.iter())
        .map(|label| HeaderLine::Compound {
            key: "INFO".to_string(),
            id: label.clone(),
            number: Cardinality::Fixed(0),
            line_type: LineType::Flag,
            description: format!("This site was labeled as {label} according to resources"),
            extra: Vec::new(),
        })
        .collect();
    lines.push(HeaderLine::Filter {
        id: "PASS".to_string(),
        description: "Site contains at least one allele that passes filters".to_string(),
    });
    for (index, sequence) in dictionary.sequences.iter().enumerate() {
        lines.push(HeaderLine::Contig {
            index: index as i32,
            fields: vec![
                ("ID".to_string(), sequence.name.clone()),
                ("length".to_string(), sequence.length.to_string()),
            ],
        });
    }
    let mut header = update_header_contig_lines_best_available(
        parser,
        VcfHeader {
            lines,
            samples: Vec::new(),
        },
    )?;
    header.lines.extend(default_tool_vcf_header_lines(
        parser,
        "ExtractVariantAnnotations",
    ));
    Ok(header)
}

/// The traversal: the rows of the labelled sites, and those of a reservoir of the unlabelled ones.
struct Extraction {
    start: LabelledStart,
    /// `--maximum-number-of-unlabeled-variants`.
    maximum: usize,
    random: gatk_engine::java_random::JavaRandom,
    labeled: Columns,
    unlabeled: Columns,
    reservoir: Vec<Vec<extract::Row>>,
    unlabeled_index: usize,
}

impl Extraction {
    fn new(parser: &Parser, start: LabelledStart) -> Extraction {
        let seed = number_or(parser, "reservoir-sampling-random-seed", 0) as i64;
        let omit = flag(parser, "omit-alleles-in-hdf5");
        let columns = || Columns::new(&start.sorted_labels, start.allele_specific, omit);
        Extraction {
            labeled: columns(),
            unlabeled: columns(),
            start,
            maximum: number_or(parser, "maximum-number-of-unlabeled-variants", 0).max(0) as usize,
            random: gatk_engine::java_random::JavaRandom::new(seed),
            reservoir: Vec::new(),
            unlabeled_index: 0,
        }
    }

    /// `extractVariantMetadata` of one record, and the record `writeExtractedVariantToVCF` makes of
    /// a labelled one: the reference and the labelled alternates, flagged with the union of their
    /// labels.
    fn of(
        &mut self,
        record: &htsjdk_vcf::variant::VariantContext,
    ) -> Result<Option<htsjdk_vcf::variant::VariantContext>, Thrown> {
        let LabelledStart {
            resources,
            arguments,
            allele_specific,
            names,
            ..
        } = &self.start;
        let reduced_record = reduced(record);
        let found = metadata(&reduced_record, resources, arguments, self.maximum > 0)?;
        let rows = |labeled: bool| -> Vec<extract::Row> {
            (found.iter())
                .filter(|e| e.labels.is_empty() != labeled)
                .map(|e| extract::row(&reduced_record, e, names, *allele_specific))
                .collect()
        };
        let labeled = rows(true);
        let mut written = None;
        if !labeled.is_empty() {
            labeled.into_iter().for_each(|row| self.labeled.push(row));
            let labeled_found = || found.iter().filter(|e| !e.labels.is_empty());
            let mut alleles = vec![record.reference().clone()];
            for alternate in labeled_found().flat_map(|e| &e.alternates) {
                if let Some(allele) = record
                    .alternate_alleles()
                    .iter()
                    .find(|allele| allele.display_string() == *alternate)
                {
                    alleles.push(allele.clone());
                }
            }
            let mut out =
                htsjdk_vcf::variant::VariantContext::new(&record.contig, record.start, alleles);
            out.stop = record.stop;
            let union: BTreeSet<&String> = labeled_found().flat_map(|e| &e.labels).collect();
            for label in union {
                out.attributes
                    .push((label.clone(), htsjdk_vcf::variant::Value::Bool(true)));
            }
            written = Some(out);
        }
        if self.maximum > 0 {
            let unlabeled = rows(false);
            if !unlabeled.is_empty() {
                if self.unlabeled_index < self.maximum {
                    self.reservoir.push(unlabeled);
                } else {
                    let j = self.random.next_int_bound(self.unlabeled_index as i32) as usize;
                    if j < self.maximum {
                        self.reservoir[j] = unlabeled;
                    }
                }
                self.unlabeled_index += 1;
            }
        }
        Ok(written)
    }

    /// `afterNthPass`: the labelled matrix, the VCF that `write_sites` writes or has written, and the
    /// reservoir's matrix, where one was asked for.
    fn finish(mut self, prefix: &str, write_sites: impl FnOnce() -> Result<(), Thrown>) -> Outcome {
        let names = &self.start.names;
        if !self.labeled.is_empty() {
            write_file(&self.start.annotations_path, &self.labeled.into_hdf5(names))?;
        }
        write_sites()?;
        if self.maximum == 0 {
            return Ok(None);
        }
        if self.reservoir.is_empty() {
            return Err(Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "No unlabeled variants were present in the input VCF. Consider setting the \
                 maximum-number-of-unlabeled-variants argument to 0.",
            ));
        }
        for row in self.reservoir.into_iter().flatten() {
            self.unlabeled.push(row);
        }
        let path = format!(
            "{prefix}{}{}",
            extract::UNLABELED_TAG,
            extract::ANNOTATIONS_HDF5_SUFFIX
        );
        write_file(&path, &self.unlabeled.into_hdf5(names))?;
        Ok(None)
    }
}
