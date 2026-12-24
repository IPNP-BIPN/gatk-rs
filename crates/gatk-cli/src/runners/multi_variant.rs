//! The driving variants of a `MultiVariantWalker`: every `--variant` opened, cross-checked and
//! merged into one header and one stream, by [`gatk_tools::multi_variant`].
//!
//! What is here is the half that touches files: reading the inputs, their Tribble indexes for a
//! header with no `##contig` line, and turning the engine's refusals into what the dispatcher
//! reports. Every multi-input tool opens its inputs through [`open`] and walks them through
//! [`DrivingVariants::merged`].

use crate::vcf_stream::{Body, LineReader, Records, Traversal};
use gatk_barclay::{Parser, Value};
use gatk_tools::main_entry::{Failure, Thrown};
use gatk_tools::multi_variant::{self as engine, FeatureInput, Located, Merged, Refusal};
use htsjdk_bam::header::SamHeader;
use htsjdk_vcf::variant::VariantContext;

/// One opened `--variant`.
pub struct Driving {
    pub input: FeatureInput,
    /// The path as given on the command line.
    pub path: String,
    /// The file's text, decompressed if it was block compressed.
    pub text: String,
    /// The file, without its records when `queried` is to have them.
    pub file: htsjdk_vcf::reader::VcfFile,
    /// The records [`DrivingVariants::reached`] asks for of a file that holds one the codec refuses.
    queried: Option<std::sync::OnceLock<Vec<VariantContext>>>,
}

/// `MultiVariantDataSource` once constructed.
pub struct DrivingVariants {
    pub inputs: Vec<Driving>,
    pub merged: Merged,
}

/// An engine refusal as the dispatcher reports it.
pub fn thrown(refusal: Refusal) -> Thrown {
    let exception: &'static str = match &refusal {
        Refusal::BadInput(_) => "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
        Refusal::Incompatible(_) => {
            "org.broadinstitute.hellbender.exceptions.UserException$IncompatibleSequenceDictionaries"
        }
        Refusal::NoDictionary => "org.broadinstitute.hellbender.exceptions.UserException",
        Refusal::DuplicateName { .. } => "java.lang.IllegalStateException",
        Refusal::Other { class, .. } => super::java_class_name(class),
    };
    Thrown {
        failure: if refusal.is_user() {
            Failure::User
        } else {
            Failure::Other
        },
        exception,
        message: Some(refusal.message()),
    }
}

/// `--variant`'s values as `FeatureInput`s, tags included.
pub fn feature_inputs(parser: &Parser) -> Vec<FeatureInput> {
    let one = |definition: &gatk_barclay::Definition, value: &Value| -> Option<FeatureInput> {
        let (raw, tag) = match value {
            Value::Tagged { value, tag, .. } => (super::on_disk(definition, value), tag.clone()),
            Value::Str(text) => (super::on_disk(definition, text), None),
            _ => return None,
        };
        Some(FeatureInput {
            absolute: super::absolute_path(&raw),
            tag,
            raw,
        })
    };
    parser
        .definitions()
        .iter()
        .find(|definition| definition.long_name() == "variant")
        .map(|definition| match &definition.value {
            Value::List(values) => (values.iter())
                .filter_map(|value| one(definition, value))
                .collect(),
            other => one(definition, other).into_iter().collect(),
        })
        .unwrap_or_default()
}

/// `initializeDrivingVariants` and the data source's constructor: the inputs checked for
/// repeats, opened, their dictionaries cross-checked unless `cross_validate` is off, and merged.
/// `queried`: the traversal will query them by interval.
pub fn open(
    inputs: Vec<FeatureInput>,
    cross_validate: bool,
    queried: bool,
) -> Result<DrivingVariants, Thrown> {
    engine::require_unique(&inputs).map_err(thrown)?;
    open_unchecked(inputs, cross_validate, queried)
}

/// [`open`] without the repeat check, which a tool that fills the driving inputs itself instead of
/// through `--variant` (VariantEval) never reaches.
pub fn open_unchecked(
    inputs: Vec<FeatureInput>,
    cross_validate: bool,
    queried: bool,
) -> Result<DrivingVariants, Thrown> {
    let mut opened = Vec::with_capacity(inputs.len());
    for input in inputs {
        let path = input.raw.clone();
        super::variant_type_refusal(&path)?;
        super::feature_index_refusal(&input.display(), &path)?;
        let (_, text) = super::open_feature_input(&path)?;
        let (file, queried) = match super::read_driving_vcf(&path, &text, None) {
            Ok(file) => (file, None),
            // The queries tell whether they meet the record.
            Err(_) if queried => {
                let end = crate::vcf_stream::header_end(&text).unwrap_or(text.len());
                (
                    super::parsed_vcf(&path, &text[..end])?,
                    Some(<_>::default()),
                )
            }
            Err(bad) => return Err(bad_record(&input, bad)),
        };
        opened.push(Driving {
            input,
            path,
            text,
            file,
            queried,
        });
    }
    assemble(opened, cross_validate)
}

/// [`open`] with each input's header read and its records left in the file, for a traversal that
/// reads them as it goes ([`DrivingVariants::stream`]): each `Driving` holds its header's text
/// and no records. `None` on any refusal, so the caller opens them with [`open`], which refuses in
/// its own words and order.
pub fn open_streamed(
    inputs: Vec<FeatureInput>,
    cross_validate: bool,
) -> Option<(DrivingVariants, Vec<(crate::vcf_stream::LineReader, usize)>)> {
    engine::require_unique(&inputs).ok()?;
    let (mut opened, mut readers) = (Vec::new(), Vec::new());
    for input in inputs {
        let path = input.raw.clone();
        super::feature_index_refusal(&input.display(), &path).ok()?;
        let (codec, mut reader) = super::open_feature_stream(&path).ok()?;
        if codec != gatk_tools::feature_codec::Codec::Vcf {
            return None;
        }
        let (text, lines) = reader.read_header().ok()?;
        let file = gatk_engine::feature_reader::read_vcf(&text).ok()?;
        opened.push(Driving {
            input,
            path,
            text,
            file,
            queried: None,
        });
        readers.push((reader, lines));
    }
    Some((assemble(opened, cross_validate).ok()?, readers))
}

/// The lines of the VCF at `path` that a traversal of `intervals` reaches, some before the first
/// interval's among them, `lines` being its reader past the header, and the traversal their records
/// go through: read from where the index puts the first interval. `None` when there is no index to
/// query or the file has the contigs in another order, which the whole read answers.
pub(super) fn reached_lines(
    path: &str,
    mut lines: LineReader,
    intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
) -> Option<(LineReader, Option<Traversal>)> {
    let mut traversal = Traversal::of(intervals)?;
    if let Some(spans) = gatk_engine::variant_source::intervals_for_traversal(intervals) {
        if !super::follows(path, spans.iter().map(|span| span.contig.as_str())) {
            return None;
        }
        let (first, index) = (&spans[0], format!("{path}.tbi"));
        if let Some(seeked) =
            super::genomicsdb_import_runner::seek_to(path, &index, &first.contig, first.start)
        {
            lines = seeked;
        }
        let (asked, blocks) = (path.to_string(), queried_blocks(path, spans));
        let spans = spans.to_vec();
        let unplaced = move |from: usize, contig: &str, start| {
            super::feature_queries::read_unplaced(&asked, &spans[from..], (contig, start))
        };
        traversal = traversal.map(|traversal| traversal.queried(blocks, unplaced));
    }
    Some((lines, traversal))
}

/// The records of [`reached_lines`], `file` being the header: to the last interval.
pub(super) fn reached_records<'a>(
    path: &str,
    (lines, header_lines): (LineReader, usize),
    file: &'a htsjdk_vcf::reader::VcfFile,
    intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
) -> Option<Records<'a>> {
    let (lines, traversal) = reached_lines(path, lines, intervals)?;
    Some(Records::new(Body::Stream(lines), file, header_lines).through(traversal))
}

/// The bytes of the plain VCF at `path` that htsjdk reads for a query of each of `spans`, by its
/// Tribble index; none for a block compressed one, whose reader decodes no line outside a query.
fn queried_blocks(path: &str, spans: &[gatk_engine::interval::SimpleInterval]) -> Vec<(u64, u64)> {
    let index = super::index_feature_file::default_output(path);
    let bytes = std::fs::read(&index).unwrap_or_default();
    let Ok(index) = htsjdk_tribble::index::TribbleIndex::read(&bytes) else {
        return Vec::new();
    };
    let of = |span: &gatk_engine::interval::SimpleInterval| {
        let blocks = (index.blocks(&span.contig, span.start - 1, span.end)).unwrap_or_default();
        let from = blocks.first().map_or(0, |first| first.start);
        let to = blocks.last().map_or(0, |last| last.start + last.size);
        (from as u64, to as u64)
    };
    spans.iter().map(of).collect()
}

/// The opened inputs' dictionaries cross-checked unless `cross_validate` is off, and merged.
fn assemble(opened: Vec<Driving>, cross_validate: bool) -> Result<DrivingVariants, Thrown> {
    let versions: Vec<Option<String>> = opened
        .iter()
        .map(|driving| {
            driving
                .file
                .header_version
                .map(|version| version.version_string().to_string())
        })
        .collect();
    let sources: Vec<engine::Source> = opened
        .iter()
        .zip(&versions)
        .map(|(driving, version)| engine::Source {
            name: driving.input.name(),
            header: &driving.file.header,
            version: version.as_deref(),
            index_contigs: super::index_dictionary(&driving.path).map(|dictionary| {
                dictionary
                    .sequences
                    .into_iter()
                    .map(|sequence| sequence.name)
                    .collect()
            }),
        })
        .collect();
    if cross_validate {
        let dictionaries: Vec<(String, Option<Vec<engine::Contig>>)> = opened
            .iter()
            .zip(&sources)
            .map(|(driving, source)| (driving.input.name().to_string(), source.dictionary()))
            .collect();
        engine::cross_validate(&dictionaries).map_err(thrown)?;
    }
    let merged = engine::merge(&sources).map_err(|refusal| match refusal {
        Refusal::DuplicateName {
            name,
            first,
            second,
        } => Thrown::non_user(
            "java.lang.IllegalStateException",
            format!(
                "Duplicate key {name} (attempted merging values {} and {})",
                super::java_vcf_header_string(&opened[first].text),
                super::java_vcf_header_string(&opened[second].text)
            ),
        ),
        other => thrown(other),
    })?;
    Ok(DrivingVariants {
        inputs: opened,
        merged,
    })
}

/// [`open`] over the command line's `--variant`, with the cross-check the tool's
/// `doDictionaryCrossValidation` and `--disable-sequence-dictionary-validation` leave on.
pub fn open_from(parser: &Parser, tool_cross_validates: bool) -> Result<DrivingVariants, Thrown> {
    let inputs = feature_inputs(parser);
    if inputs.is_empty() {
        return Err(Thrown::command_line(
            "Argument variant was missing: Argument 'variant' is required",
        ));
    }
    let cross_validate =
        tool_cross_validates && !super::flag(parser, "disable-sequence-dictionary-validation");
    open(inputs, cross_validate, super::intervals_specified(parser))
}

fn sam_header(contigs: &[engine::Contig]) -> SamHeader {
    SamHeader {
        sequences: engine::as_records(contigs),
        ..SamHeader::default()
    }
}

impl DrivingVariants {
    /// `getSequenceDictionaryForDrivingVariants`: the merged header's, which holds the contigs of
    /// an input's index where its own header has none.
    pub(super) fn merged_dictionary(&self) -> Option<SamHeader> {
        self.merged.dictionary.as_deref().map(sam_header)
    }

    /// The dictionary an output's `.idx` lists, unless it was made from an index and has no length:
    /// the merged one whole, where the written header lacks a contig at the index of an earlier one.
    pub(super) fn index_contigs(&self) -> Option<Vec<(String, i32)>> {
        let contigs = self.merged.dictionary.iter().flatten();
        let contigs: Vec<(String, i32)> = contigs
            .map(|contig| (contig.name.clone(), contig.length as i32))
            .collect();
        contigs
            .iter()
            .any(|(_, length)| *length != 0)
            .then_some(contigs)
    }

    /// A variant walker's startup validation, over the dictionary of each input and the merged one.
    pub(super) fn startup(&self, parser: &Parser) -> Result<super::VariantWalkerStart, Thrown> {
        let each = |driving: &Driving| match &engine::dictionary_of(&driving.file.header.lines)[..]
        {
            [] => super::index_dictionary(&driving.path),
            contigs => Some(sam_header(contigs)),
        };
        let features: Vec<SamHeader> = self.inputs.iter().filter_map(each).collect();
        let intervals =
            super::variant_walker_intervals(parser, &features, self.merged_dictionary())?;
        let first = &self.inputs[0];
        Ok(super::VariantWalkerStart {
            input: first.path.clone(),
            text: first.text.clone(),
            intervals,
        })
    }

    /// The merged header, samples included, as a writer starts from it.
    pub fn header(&self) -> htsjdk_vcf::header::VcfHeader {
        htsjdk_vcf::header::VcfHeader {
            lines: self.header_lines(),
            samples: self.merged.samples.clone(),
        }
    }

    /// The merged header's lines as a writer emits them.
    pub fn header_lines(&self) -> Vec<htsjdk_vcf::header::HeaderLine> {
        engine::written_lines(&self.merged.lines)
    }

    /// Each input's records the traversal reaches, input by input: each restricted to `-L`, as
    /// each data source is. `-L` queries every input by interval, so each needs an index before a
    /// record is read.
    pub fn reached(
        &self,
        intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
    ) -> Result<Vec<Vec<&VariantContext>>, Thrown> {
        let spans = gatk_engine::variant_source::intervals_for_traversal(intervals);
        if spans.is_some() {
            if let Some(driving) = self
                .inputs
                .iter()
                .find(|driving| !super::has_feature_index(&driving.path))
            {
                return Err(Thrown::user(
                    gatk_tools::count_variants::CountVariantsError::IntervalsWithoutRandomAccess {
                        path: driving.path.clone(),
                    }
                    .message(),
                ));
            }
        }
        (self.inputs.iter())
            .map(|driving| {
                let records = match &driving.queried {
                    None => &driving.file.records,
                    Some(queried) => match queried.get() {
                        Some(records) => records,
                        None => {
                            let read = super::read_driving_vcf(&driving.path, &driving.text, spans)
                                .map_err(|bad| bad_record(&driving.input, bad))?;
                            queried.get_or_init(|| read.records)
                        }
                    },
                };
                let loci: Vec<Spanned> = (records.iter())
                    .filter(|record| super::iterated(&driving.path, record.stop))
                    .map(Spanned)
                    .collect();
                Ok(gatk_engine::variant_source::traverse(&loci, spans)
                    .into_iter()
                    .map(|spanned| spanned.0)
                    .collect())
            })
            .collect()
    }

    /// Every record the traversal reaches, as `(input, record)`, in the merge's order: the
    /// [`reached`](Self::reached) records of every input, merged. A refusal from the merge
    /// arrives after the records handed out before it.
    #[allow(clippy::type_complexity)]
    pub fn merged(
        &self,
        intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
    ) -> Result<(Vec<(usize, &VariantContext)>, Option<Thrown>), Thrown> {
        let reached = self.reached(intervals)?;
        let contigs = self.merged.contigs();
        let keys: Vec<Vec<engine::Key>> = reached
            .iter()
            .map(|records| {
                records
                    .iter()
                    .map(|record| engine::key_of(&contigs, &record.contig, record.start))
                    .collect()
            })
            .collect();
        let merge = engine::merging_order(&keys);
        let mut order: Vec<(usize, &VariantContext)> = merge
            .order
            .into_iter()
            .map(|(input, index)| (input, reached[input][index]))
            .collect();
        // `traverse` makes each record's interval before it applies it.
        let refused = (order.iter().enumerate())
            .find_map(|(at, (_, record))| Some((at, super::check_variant_interval(record).err()?)));
        if let Some((at, refused)) = refused {
            order.truncate(at);
            return Ok((order, Some(refused)));
        }
        Ok((order, merge.failure.map(thrown)))
    }

    /// [`merged`](Self::merged) over inputs opened by [`open_streamed`]: each record read when the
    /// merge needs it. A reader's refusal is `MergeStop::Input`, which the whole open would have
    /// made before the traversal: the caller starts again from [`open`], as it does on `None`,
    /// where [`reached_lines`] leaves `-L` to the whole read.
    pub fn stream<'a>(
        &'a self,
        readers: Vec<(crate::vcf_stream::LineReader, usize)>,
        intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
    ) -> Option<
        impl Iterator<
                Item = Result<
                    (usize, VariantContext),
                    engine::MergeStop<crate::vcf_stream::Failure>,
                >,
            > + 'a,
    > {
        self.merging(readers, intervals, false)
    }

    /// [`stream`](Self::stream) for a tool that writes the genotypes as the files have them, which
    /// the reference then never parses.
    pub fn stream_copied<'a>(
        &'a self,
        readers: Vec<(crate::vcf_stream::LineReader, usize)>,
        intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
    ) -> Option<
        impl Iterator<
                Item = Result<
                    (usize, VariantContext),
                    engine::MergeStop<crate::vcf_stream::Failure>,
                >,
            > + 'a,
    > {
        self.merging(readers, intervals, true)
    }

    fn merging<'a>(
        &'a self,
        readers: Vec<(crate::vcf_stream::LineReader, usize)>,
        intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
        copied: bool,
    ) -> Option<
        impl Iterator<
                Item = Result<
                    (usize, VariantContext),
                    engine::MergeStop<crate::vcf_stream::Failure>,
                >,
            > + 'a,
    > {
        let inputs = readers.into_iter().zip(&self.inputs);
        let inputs: Vec<_> = inputs
            .map(|(lines, driving)| {
                let records = reached_records(&driving.path, lines, &driving.file, intervals)?;
                Some(if copied {
                    records.deferring(&driving.file)
                } else {
                    records
                })
            })
            .collect::<Option<_>>()?;
        Some(self.merge(inputs.into_iter()))
    }

    /// [`reached_lines`] of each input.
    pub fn reached_readers(
        &self,
        readers: Vec<(LineReader, usize)>,
        intervals: Option<&[gatk_engine::interval::SimpleInterval]>,
    ) -> Option<Vec<(LineReader, Option<Traversal>)>> {
        let inputs = readers.into_iter().zip(&self.inputs);
        inputs
            .map(|((lines, _), input)| reached_lines(&input.path, lines, intervals))
            .collect()
    }

    /// The inputs' records in the merged order, each with the number of its input.
    pub fn merge<'a, R, I>(
        &self,
        inputs: impl Iterator<Item = I>,
    ) -> impl Iterator<Item = Result<(usize, R), engine::MergeStop<crate::vcf_stream::Failure>>> + 'a
    where
        R: Located + 'a,
        I: Iterator<Item = Result<R, crate::vcf_stream::Failure>> + 'a,
    {
        let contigs: std::sync::Arc<[String]> = self.merged.contigs().into();
        let keyed = inputs.map(|records| {
            let contigs = contigs.clone();
            // The last record's contig, and its place in the dictionary.
            let (mut contig, mut place) = (String::new(), None);
            records.map(move |record| {
                let record = record?;
                if record.contig() != contig {
                    contig = record.contig().to_string();
                    place = engine::key_of(&contigs, &contig, 0).0;
                }
                super::check_interval(&contig, record.start(), record.end()).map_err(|_| {
                    crate::vcf_stream::Failure::Read(std::io::Error::other("no interval"))
                })?;
                Ok(((place, record.start()), record))
            })
        });
        engine::Merging::new(keyed.collect())
    }

    /// [`apply_failure`] for a record of the input at `input`.
    pub fn apply_failure(&self, input: usize, record: &VariantContext) -> Thrown {
        apply_failure(&self.inputs[input].input, record)
    }
}

/// What the walk over `input` throws at a record it does not get past.
fn bad_record(input: &FeatureInput, bad: super::BadRecord) -> Thrown {
    match bad {
        super::BadRecord::Line(thrown) => thrown,
        super::BadRecord::Genotypes(record, _) => apply_failure(input, &record),
    }
}

/// `MultiVariantWalker.traverse`'s wrapper around a failure inside `apply`.
fn apply_failure(input: &FeatureInput, record: &VariantContext) -> Thrown {
    Thrown::non_user(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        engine::apply_failure_message(
            &record.contig,
            record.start,
            &super::java_variant_context_string(record, input.name()),
        ),
    )
}

/// A record as the per-input traversal sees it: its span, `END` included.
struct Spanned<'a>(&'a VariantContext);

impl gatk_engine::variant_source::Located for Spanned<'_> {
    fn contig(&self) -> &str {
        &self.0.contig
    }
    fn start(&self) -> i32 {
        self.0.start as i32
    }
    fn stop(&self) -> i32 {
        self.0.stop as i32
    }
}

#[cfg(test)]
mod tests {
    use gatk_engine::interval::SimpleInterval;
    use std::io::Write;

    /// A hundred records, 1000 bases apart, on each of two contigs, which are not in the order of
    /// their names nor of the header.
    fn two_contigs() -> String {
        let mut text =
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".to_string();
        for contig in ["b", "a"] {
            for site in 1..=100 {
                text += &format!("{contig}\t{}\t.\tA\tC\t.\t.\t.\n", site * 1000);
            }
        }
        text
    }

    fn write(path: &str, text: &str) {
        if !path.ends_with(".gz") {
            return std::fs::write(path, text).unwrap();
        }
        let mut writer = htsjdk_bgzf::BgzfWriter::new(std::fs::File::create(path).unwrap());
        writer.write_all(text.as_bytes()).unwrap();
        writer.finish().unwrap();
    }

    fn index(path: &str) {
        let indexed = crate::run(&["IndexFeatureFile".into(), "-I".into(), path.into()]);
        assert_eq!(indexed.status, 0, "{}", indexed.stderr);
    }

    /// Where the records of the file at `path` are that `spans` reach, `None` for a file left to the
    /// whole read.
    fn reached(path: &str, spans: &[(&str, i32, i32)]) -> Option<Vec<(String, i64)>> {
        let intervals: Vec<SimpleInterval> = spans
            .iter()
            .map(|&(contig, start, end)| SimpleInterval {
                contig: contig.to_string(),
                start,
                end,
            })
            .collect();
        let (_, mut reader) = crate::runners::open_feature_stream(path).ok().unwrap();
        let (header, lines) = reader.read_header().ok().unwrap();
        let file = gatk_engine::feature_reader::read_vcf(&header).unwrap();
        let mut records = super::reached_records(path, (reader, lines), &file, Some(&intervals))?;
        records
            .by_ref()
            .map(|record| record.ok().map(|record| (record.contig, record.start)))
            .collect()
    }

    /// A line that does not say where it is ends a traversal whose queries read it, and is passed
    /// over by one whose queries do not.
    #[test]
    fn a_line_without_a_position_is_refused_where_a_query_reads_it() {
        let directory = std::env::temp_dir().join(format!("gatk-unplaced-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        for name in ["two.vcf", "two.vcf.gz"] {
            let path = directory.join(name).to_string_lossy().into_owned();
            write(&path, &two_contigs());
            index(&path);
            let spans = [("b", 50_000, 51_000), ("a", 50_000, 51_000)];
            let good = reached(&path, &spans).expect("a sorted file");
            assert_eq!(good.len(), 4);
            for site in [50, 51, 52, 53, 100] {
                // As long as it was, so that the index still holds.
                let spoilt =
                    two_contigs().replace(&format!("b\t{site}000\t"), &format!("b\t{site}00x\t"));
                write(&path, &spoilt);
                let expected = (site > 52).then_some(&good);
                assert_eq!(reached(&path, &spans).as_ref(), expected, "{name} {site}");
            }
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }

    /// A tabix-indexed file is streamed, and never short of an interval's records.
    #[test]
    fn an_indexed_file_is_streamed_over_intervals() {
        let directory = std::env::temp_dir().join(format!("gatk-reached-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let path = directory.join("two.vcf.gz").to_string_lossy().into_owned();
        write(&path, &two_contigs());
        index(&path);
        let reached = |spans: &[(&str, i32, i32)]| reached(&path, spans);
        let site = |contig: &str, start| (contig.to_string(), start);
        assert_eq!(
            reached(&[("a", 50_000, 51_000)]),
            Some(vec![site("a", 50_000), site("a", 51_000)])
        );
        assert_eq!(
            reached(&[("b", 500, 1000), ("a", 99_500, 100_000)]),
            Some(vec![site("b", 1000), site("a", 100_000)])
        );
        // The other order is refused, for the whole read to answer: a seek to the first interval
        // would pass over the second's records.
        assert_eq!(reached(&[("a", 99_500, 100_000), ("b", 500, 1000)]), None);
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
