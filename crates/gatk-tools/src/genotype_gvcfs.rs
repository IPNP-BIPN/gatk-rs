//! `GenotypeGVCFs`: how a GVCF becomes a genotyped VCF.
//!
//! Ported from
//! `org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs`,
//! `org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsEngine` and
//! `org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine`
//! (GATK 4.6.2.0, and 4.7.0.0's somatic path), for plain VCF or GVCF input. GenomicsDB is not
//! ported.
//!
//! With `--input-is-somatic` the merged record skips the genotyping engine and the annotations:
//! each sample calls the alternates whose SQ or TLOD passes (`callSomaticGenotypes`).
//!
//! Each locus is merged by [`crate::reference_confidence_merger`] with `<NON_REF>` removed, the
//! merged record is re-genotyped by [`crate::genotyping_engine`], and the annotations are
//! finalised and then computed again from the called genotypes.
//!
//! # A reference block is written only when output is forced
//!
//! By default the walker visits one record at a time and a record whose only alternate was
//! `<NON_REF>` merges to a record with no alternate at all: it is not a variant, is not
//! re-genotyped, and is dropped. `--include-non-variant-sites` walks locus by locus instead, over
//! every base a record covers, and writes each such base as `0/0` with the GQ moved to `RGQ`.
//!
//! # The annotations are computed twice
//!
//! `finalizeAnnotations` turns the raw data the GVCF carried into final values (`RAW_MQandDP` into
//! `MQ`) and removes the raw keys unless `--keep-combined-raw-annotations` asked to keep them.
//! Then `annotateContext` runs every resolved info annotation over the re-genotyped record, with no
//! reads: `AC`, `AF` and `AN` describe the output, `ExcessHet` and `InbreedingCoeff` the called
//! genotypes, `FS` and `SOR` the samples' `SB`, and `QD` the new QUAL over the variant samples'
//! depth. Annotations that need reads write nothing.
//!
//! # QD above 35 consumes the run's one generator
//!
//! `QD` past 35 is replaced by a Gaussian draw from `Utils.getRandomGenerator()`, one stream per
//! run. [`Engine::call_region`] therefore takes the generator from its caller, so that the value a
//! site gets depends on how many draws the sites before it took, as it does in the reference.

use crate::genotyping_engine::{
    EngineError, GenotypingEngine, AS_QUAL_KEY, MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY,
    NUMBER_OF_DISCOVERED_ALLELES_KEY,
};
use crate::reference_confidence_merger::{MergeNotes, Merger};
use gatk_annotation::catalogue::{Entry, Kind};
use gatk_annotation::info_annotation::{AnnotationValue, InfoFieldAnnotation};
use gatk_engine::java_random::JavaRandom;
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::header::{Cardinality, HeaderLine, VcfHeader};
use htsjdk_vcf::variant::{Genotype, Value, VariantContext};

/// `GATKVCFConstants.REFERENCE_GENOTYPE_QUALITY`.
pub const REFERENCE_GENOTYPE_QUALITY: &str = "RGQ";
/// `GATKVCFConstants.MIN_DP_FORMAT_KEY`.
const MIN_DP_FORMAT_KEY: &str = "MIN_DP";
/// `GATKVCFConstants.STRAND_BIAS_BY_SAMPLE_KEY`.
const STRAND_BIAS_BY_SAMPLE_KEY: &str = "SB";
/// `GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY`.
const HAPLOTYPE_CALLER_PHASING_GT_KEY: &str = "PGT";
/// `GenotypeGVCFs.PHASED_HOM_VAR_STRING`.
const PHASED_HOM_VAR_STRING: &str = "1|1";
/// The raw keys `finalizeAnnotations` removes by hand: `AS_QUAL`, `QUALapprox`, `VarDP` and
/// `RAW_GT_COUNT`.
const MANUAL_RAW_KEYS: [&str; 4] = [AS_QUAL_KEY, "QUALapprox", "VarDP", "RAW_GT_COUNT"];

/// `VariantAnnotatorEngine`, over the resolved annotations, with no reads.
pub struct AnnotationEngine {
    /// The resolved annotations, sorted by simple name as the plugin descriptor hands them out.
    pub resolved: Vec<&'static Entry>,
    /// `--keep-combined-raw-annotations`.
    pub keep_combined: bool,
    /// `rawAnnotationsToKeep`: the raw keys of the annotations `--keep-specific-combined-raw-
    /// annotation` named.
    pub raw_keys_to_keep: Vec<&'static str>,
    /// The `--dbsnp` records, when the argument was given.
    pub dbsnp: Option<Dbsnp>,
    /// The founders `ExcessHet` and `InbreedingCoeff` count: `--founder-id`'s, then the pedigree's.
    pub founder_ids: Vec<String>,
    /// `--allow-old-rms-mapping-quality-annotation-data`: finalize the deprecated `RAW_MQ`.
    pub allow_old_rms: bool,
}

/// The `--dbsnp` records by where they start, each site's in file order: every record indexed,
/// or a cursor over the file that the sites asked about move forward.
///
/// The overlap annotator reads a source's contig, start, ID and alleles, never its INFO, so the
/// records keep none: dbSNP's whole INFO is most of its size.
pub enum Dbsnp {
    Index {
        records: Vec<VariantContext>,
        by_start: std::collections::HashMap<String, std::collections::HashMap<i64, Vec<usize>>>,
    },
    Cursor(Box<std::cell::RefCell<DbsnpCursor>>),
}

/// A sorted VCF's records in file order, each asked for with a contig and a position on it: those
/// that start before it are not decoded. An `Err` is a record that could not be read.
pub type DbsnpRecords = Box<dyn FnMut(&str, i64) -> Option<Result<DbsnpLine, String>> + Send>;

/// What [`DbsnpRecords`] hands out next.
pub enum DbsnpLine {
    /// A record of the contig asked for, by its start, which is before the position.
    Before(i64),
    Record(Box<VariantContext>),
}

/// The same records from no later than the first one that starts at or after a position of a
/// contig, by the file's index: none for a contig without records; `None` when it does not say.
pub type DbsnpSeek = Box<dyn Fn(&str, i64) -> Option<DbsnpRecords> + Send>;

/// The records of a sorted `--dbsnp` read as the sites asked about advance, holding only the
/// first record past the last site. Sites must come contig by contig and, on a contig, in
/// increasing order; a site behind the cursor, or a file whose contigs or positions are out of
/// that order, is an `Err` (the caller's to answer from the index), never a wrong answer.
pub struct DbsnpCursor {
    records: DbsnpRecords,
    seek: DbsnpSeek,
    /// The record read past the last site, not yet asked for.
    ahead: Option<VariantContext>,
    /// The contig asked about, the last start asked for there, and whether a record of that
    /// contig has been read.
    contig: Option<String>,
    start: i64,
    reached: bool,
    /// The last record read: its contig and start, to check the file's order.
    last: Option<(String, i64)>,
    /// The answer for the last site, which may be asked about again.
    found: Vec<VariantContext>,
    /// The contigs the cursor has gone past, asked about or skipped.
    passed: std::collections::HashSet<String>,
    /// Whether the index has moved the cursor, past contigs that `passed` does not name.
    moved: bool,
    /// What reading ahead on `contig` met: every later site of it meets it too.
    failed: Option<String>,
}

/// The records that start in a stretch of a contig, read ahead of the sites in it.
#[derive(Debug, Clone, Default)]
pub struct StartingIn {
    records: Vec<VariantContext>,
    /// What reading them met, and the start of the last record before it: a site from there on
    /// meets it.
    failure: Option<(i64, String)>,
}

impl StartingIn {
    /// [`Dbsnp::starting_at`] for a site of the stretch.
    pub fn at(&self, start: i64) -> Result<Vec<&VariantContext>, String> {
        match &self.failure {
            Some((last, message)) if start >= *last => Err(message.clone()),
            _ => {
                let first = self.records.partition_point(|record| record.start < start);
                Ok((self.records[first..].iter())
                    .take_while(|record| record.start == start)
                    .collect())
            }
        }
    }
}

impl DbsnpCursor {
    fn starting_in(&mut self, contig: &str, from: i64, to: i64) -> StartingIn {
        if self.contig.as_deref() != Some(contig) {
            self.failed = None;
        }
        let mut stretch = StartingIn::default();
        let mut last = i64::MIN;
        let read = (|| -> Result<(), String> {
            if let Some(message) = self.failed.take() {
                return Err(message);
            }
            stretch.records = self.starting_at(contig, from)?;
            last = from;
            while let Some(record) = self.read(contig, from)? {
                if record.contig != contig || record.start > to {
                    self.ahead = Some(record);
                    break;
                }
                last = record.start;
                stretch.records.push(record);
            }
            Ok(())
        })();
        self.start = to;
        self.found = (stretch.records.iter())
            .filter(|record| record.start == to)
            .cloned()
            .collect();
        if let Err(message) = read {
            self.failed = Some(message.clone());
            stretch.failure = Some((last, message));
        }
        stretch
    }

    /// The next record, past those of `contig` that start before `from`.
    fn read(&mut self, contig: &str, from: i64) -> Result<Option<VariantContext>, String> {
        if let Some(record) = self.ahead.take() {
            return Ok(Some(record));
        }
        while let Some(line) = (self.records)(contig, from) {
            match line? {
                DbsnpLine::Before(start) => {
                    self.follow(contig, start)?;
                    self.reached = true;
                }
                DbsnpLine::Record(mut record) => {
                    record.attributes = Vec::new();
                    self.follow(&record.contig, record.start)?;
                    return Ok(Some(*record));
                }
            }
        }
        Ok(None)
    }

    /// Checks that a record at `start` of `contig` may follow the last one read.
    fn follow(&mut self, contig: &str, start: i64) -> Result<(), String> {
        match &mut self.last {
            Some((last, at)) if last == contig => {
                if start < *at {
                    return Err(format!("--dbsnp is not sorted at {contig}:{start}"));
                }
                *at = start;
            }
            last => {
                if self.passed.contains(contig) {
                    return Err(format!("--dbsnp's {contig} is not in one block"));
                }
                if let Some((left, _)) = last.replace((contig.to_string(), start)) {
                    self.passed.insert(left);
                }
            }
        }
        Ok(())
    }

    fn starting_at(&mut self, contig: &str, start: i64) -> Result<Vec<VariantContext>, String> {
        let here = self.contig.as_deref() == Some(contig);
        if here && start == self.start {
            return Ok(self.found.clone());
        }
        if here && start > self.start {
            // Read on.
        } else if let Some(records) = (self.seek)(contig, start) {
            self.records = records;
            (self.ahead, self.last) = (None, None);
            self.passed.clear();
            self.moved = true;
            self.contig = Some(contig.to_string());
            self.reached = false;
        } else if here {
            return Err(format!(
                "{contig}:{start} asked about behind the --dbsnp cursor"
            ));
        } else {
            // A contig already gone past may have had records the cursor skipped.
            if self.moved || self.passed.contains(contig) {
                return Err(format!(
                    "{contig} asked about after the --dbsnp cursor left it"
                ));
            }
            if let Some(previous) = self.contig.replace(contig.to_string()) {
                self.passed.insert(previous);
            }
            self.reached = false;
        }
        self.start = start;
        let mut found = Vec::new();
        while let Some(record) = self.read(contig, start)? {
            if record.contig != contig {
                if self.reached {
                    // The contig's records are over; this one is a later contig's.
                    self.ahead = Some(record);
                    break;
                }
                // A record skipped: its contig, asked about later, answers `Err`.
                // shortcut: without an index to seek by, a contig with sites but no records skips
                // the rest of the file, and a later contig then answers `Err`.
                self.passed.insert(record.contig);
                continue;
            }
            self.reached = true;
            if record.start > start {
                self.ahead = Some(record);
                break;
            }
            if record.start == start {
                found.push(record);
            }
        }
        self.found = found.clone();
        Ok(found)
    }
}

impl std::fmt::Debug for Dbsnp {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Dbsnp::Index { .. } => "Dbsnp::Index",
            Dbsnp::Cursor(_) => "Dbsnp::Cursor",
        })
    }
}

impl Dbsnp {
    pub fn new(records: impl IntoIterator<Item = VariantContext>) -> Dbsnp {
        let mut dbsnp = Dbsnp::Index {
            records: Vec::new(),
            by_start: std::collections::HashMap::new(),
        };
        for mut record in records {
            record.attributes = Vec::new();
            dbsnp.push(record);
        }
        dbsnp
    }

    /// A cursor over `records`, a sorted file's in its order, and over `seek`'s when a site is the
    /// first of its contig or behind the last one.
    pub fn cursor(records: DbsnpRecords, seek: DbsnpSeek) -> Dbsnp {
        Dbsnp::Cursor(Box::new(std::cell::RefCell::new(DbsnpCursor {
            records,
            seek,
            ahead: None,
            contig: None,
            start: i64::MIN,
            reached: false,
            last: None,
            found: Vec::new(),
            passed: std::collections::HashSet::new(),
            moved: false,
            failed: None,
        })))
    }

    /// One more indexed record, after the others in file order; its INFO is the caller's to
    /// have dropped.
    pub fn push(&mut self, record: VariantContext) {
        let Dbsnp::Index { records, by_start } = self else {
            panic!("a record pushed to a cursor");
        };
        let index = records.len();
        match by_start.get_mut(&record.contig) {
            Some(starts) => starts.entry(record.start).or_default().push(index),
            None => {
                by_start
                    .entry(record.contig.clone())
                    .or_default()
                    .insert(record.start, vec![index]);
            }
        }
        records.push(record);
    }

    /// `getValues(dbSNP, start)`: the records starting at `start` on `contig`, in file order.
    pub fn starting_at(&self, contig: &str, start: i64) -> Result<Vec<VariantContext>, String> {
        match self {
            Dbsnp::Index { records, by_start } => Ok(by_start
                .get(contig)
                .and_then(|starts| starts.get(&start))
                .into_iter()
                .flatten()
                .map(|index| records[*index].clone())
                .collect()),
            Dbsnp::Cursor(cursor) => cursor.borrow_mut().starting_at(contig, start),
        }
    }

    /// `variantOverlapAnnotator.annotateOverlaps(features, annotateRsID(features, annotated))`,
    /// over the records `getValues(dbSNP, start)` returns: those starting where `vc` does.
    pub fn annotate(&self, vc: VariantContext) -> Result<VariantContext, EngineError> {
        let sources =
            self.starting_at(&vc.contig, vc.start)
                .map_err(|message| EngineError::Runtime {
                    class: "java.lang.IllegalStateException".to_string(),
                    message,
                })?;
        let sources: Vec<&VariantContext> = sources.iter().collect();
        crate::variant_overlap::annotate(&sources, vc).map_err(|message| EngineError::Runtime {
            class: "java.lang.IllegalArgumentException".to_string(),
            message,
        })
    }

    /// The records starting from `from` to `to`, for the sites there. Stretches come as sites do:
    /// in increasing order on a contig.
    pub fn starting_in(&self, contig: &str, from: i64, to: i64) -> StartingIn {
        match self {
            Dbsnp::Index { .. } => StartingIn {
                records: (from..=to)
                    .flat_map(|start| self.starting_at(contig, start).expect("an index"))
                    .collect(),
                failure: None,
            },
            Dbsnp::Cursor(cursor) => cursor.borrow_mut().starting_in(contig, from, to),
        }
    }
}

pub(crate) fn value_of(annotation: AnnotationValue) -> Value {
    match annotation {
        AnnotationValue::Int(value) => Value::Int(value as i64),
        AnnotationValue::Long(value) => Value::Int(value),
        AnnotationValue::Double(value) => Value::Double(value),
        AnnotationValue::Str(value) => Value::Str(value),
        AnnotationValue::Flag(value) => Value::Bool(value),
        AnnotationValue::List(values) => Value::List(values.into_iter().map(value_of).collect()),
    }
}

/// `LinkedHashMap.put`: replace in place, or append.
pub(crate) fn put(attributes: &mut Vec<(String, Value)>, key: &str, value: Value) {
    match attributes.iter_mut().find(|(name, _)| name == key) {
        Some(slot) => slot.1 = value,
        None => attributes.push((key.to_string(), value)),
    }
}

pub(crate) fn attribute<'a>(vc: &'a VariantContext, key: &str) -> Option<&'a Value> {
    vc.attributes
        .iter()
        .find(|(name, _)| name == key)
        .map(|(_, value)| value)
}

/// `getAttributeAsString`: a list is the Java list's string, a scalar its own.
fn attribute_string(vc: &VariantContext, key: &str) -> Option<String> {
    attribute(vc, key).map(crate::reference_confidence_merger::value_to_string)
}

/// `getAttributeAsInt(key, default)`.
pub(crate) fn attribute_int(vc: &VariantContext, key: &str, default: i64) -> i64 {
    match attribute(vc, key) {
        Some(Value::Int(value)) => *value,
        Some(Value::Double(value)) => *value as i64,
        Some(Value::Str(text)) => text.trim().parse().unwrap_or(default),
        Some(Value::List(values)) if values.len() == 1 => match &values[0] {
            Value::Int(value) => *value,
            Value::Str(text) => text.trim().parse().unwrap_or(default),
            _ => default,
        },
        _ => default,
    }
}

impl AnnotationEngine {
    /// The resolved info annotations, in order.
    fn info_annotations(&self) -> impl Iterator<Item = &&'static Entry> {
        self.resolved
            .iter()
            .filter(|entry| entry.kind == Kind::Info)
    }

    /// Whether any resolved info annotation is allele-specific, which is what switches on
    /// `AS_QUAL` in the genotyping engine.
    pub fn any_allele_specific(&self) -> bool {
        self.info_annotations()
            .any(|entry| entry.name.starts_with("AS_"))
    }

    /// `finalizeAnnotations(vc, originalVC)`.
    pub fn finalize_annotations(
        &self,
        vc: VariantContext,
        original: &VariantContext,
        random: &mut JavaRandom,
    ) -> Result<VariantContext, EngineError> {
        let mut attributes = vc.attributes.clone();
        let saved: Vec<(String, Value)> = self
            .raw_keys_to_keep
            .iter()
            .filter_map(|key| attribute(&vc, key).map(|value| ((*key).to_string(), value.clone())))
            .collect();
        for entry in self.info_annotations().filter(|entry| entry.is_reducible()) {
            for (key, value) in finalize_raw_data(entry, &vc, original, random, self.allow_old_rms)?
            {
                put(&mut attributes, &key, value);
            }
            if !self.keep_combined {
                let raw_keys = entry.raw_keys.unwrap_or(&[]);
                attributes.retain(|(key, _)| !raw_keys.contains(&key.as_str()));
            }
        }
        if !self.keep_combined {
            attributes.retain(|(key, _)| !MANUAL_RAW_KEYS.contains(&key.as_str()));
        }
        for (key, value) in saved {
            put(&mut attributes, &key, value);
        }
        let mut out = vc;
        out.attributes = attributes;
        Ok(out)
    }

    /// `annotateContext(vc, features, ref, null, addAnnot)`, with the genotype annotations a
    /// no-op because every one the catalogue carries needs reads.
    ///
    /// `hom_ref_site` is the monomorphic branch, which passes
    /// `GenotypeGVCFsEngine::annotationShouldBeSkippedForHomRefSites` as the predicate. The
    /// predicate says which annotations to ADD, whatever its name says, so at a hom-ref site only
    /// the rank sums and the two MQs run, and with no reads they write nothing: that is why a
    /// forced reference site carries no `AN`.
    pub fn annotate_context(
        &self,
        vc: VariantContext,
        hom_ref_site: bool,
        random: &mut JavaRandom,
    ) -> Result<VariantContext, EngineError> {
        let mut attributes = vc.attributes.clone();
        for entry in self.info_annotations() {
            if hom_ref_site && !annotation_should_be_skipped_for_hom_ref_sites(entry) {
                continue;
            }
            for (key, value) in annotate(entry, &vc, random, &self.founder_ids)? {
                put(&mut attributes, &key, value);
            }
        }
        let mut out = vc;
        out.attributes = attributes;
        match &self.dbsnp {
            Some(dbsnp) => dbsnp.annotate(out),
            None => Ok(out),
        }
    }
}

/// `annotationShouldBeSkippedForHomRefSites`: the rank sums and the two MQs.
fn annotation_should_be_skipped_for_hom_ref_sites(entry: &Entry) -> bool {
    matches!(
        entry.name,
        "BaseQualityRankSumTest"
            | "MappingQualityRankSumTest"
            | "ReadPosRankSumTest"
            | "ClippingRankSumTest"
            | "LikelihoodRankSumTest"
            | "RMSMappingQuality"
            | "AS_RMSMappingQuality"
    )
}

fn limitation(what: String) -> EngineError {
    EngineError::Limitation(what)
}

/// A failure of an allele-specific annotation, as the reference class it stands for.
fn annotation_failure(class: &str, detail: impl std::fmt::Debug) -> EngineError {
    EngineError::Runtime {
        class: class.to_string(),
        message: format!("{detail:?}"),
    }
}

/// `AS_QualByDepth.finalizeRawData(vc, originalVC)`, which `annotate` also runs with the same
/// record twice: `AS_QD` from the genotyper's `AS_QUAL` (or the GVCF's `AS_QUALapprox`) over the
/// original record's `AS_VarDP`, or the called genotypes' depths when it has none.
pub(crate) fn finalize_as_qual_by_depth(
    vc: &VariantContext,
    original: &VariantContext,
    random: &mut JavaRandom,
) -> Result<Vec<(String, Value)>, EngineError> {
    use gatk_annotation::allele_specific_site_statistics as site;
    let as_qual: Option<Vec<String>> = attribute(vc, site::AS_QUAL_KEY).map(|value| match value {
        Value::List(values) => values
            .iter()
            .map(crate::reference_confidence_merger::value_to_string)
            .collect(),
        other => vec![crate::reference_confidence_merger::value_to_string(other)],
    });
    let approx = attribute_string(vc, site::AS_RAW_QUAL_APPROX_KEY);
    let depth = attribute_string(original, site::AS_VARIANT_DEPTH_KEY);
    let values = site::as_qual_by_depth(
        vc,
        as_qual.as_deref(),
        approx.as_deref(),
        depth.as_deref(),
        random,
    )
    .map_err(|error| annotation_failure("java.lang.IllegalStateException", error))?;
    let Some(values) = values else {
        return Ok(Vec::new());
    };
    let mut out = vec![(
        site::AS_QUAL_BY_DEPTH_KEY.to_string(),
        Value::Str(site::encode_value_list(&values, 2)),
    )];
    if let Some(approx) = &approx {
        let quals = site::parse_qual_list(vc.alleles.len(), as_qual.as_deref(), Some(approx))
            .map_err(|error| annotation_failure("java.lang.IllegalStateException", error))?;
        let joined: Vec<String> = quals.iter().map(|q| q.to_string()).collect();
        out.push((
            site::AS_RAW_QUAL_APPROX_KEY.to_string(),
            Value::Str(joined.join(",")),
        ));
    }
    Ok(out)
}

/// One reducible annotation's `finalizeRawData(vc, originalVC)`.
pub(crate) fn finalize_raw_data(
    entry: &Entry,
    vc: &VariantContext,
    original: &VariantContext,
    random: &mut JavaRandom,
    allow_old_rms: bool,
) -> Result<Vec<(String, Value)>, EngineError> {
    use gatk_annotation::allele_specific_rank_sum::{self as rank_sum, AsRankSum};
    use gatk_annotation::allele_specific_site_statistics as site;
    use gatk_annotation::allele_specific_strand_bias::{self as strand_bias, AsStrandBias};
    let pair = |found: Option<(String, String, String, String)>| -> Vec<(String, Value)> {
        found
            .map(|(key, value, raw_key, raw)| {
                vec![(key, Value::Str(value)), (raw_key, Value::Str(raw))]
            })
            .unwrap_or_default()
    };
    let rank_sum = |annotation: AsRankSum| -> Result<Vec<(String, Value)>, EngineError> {
        let raw = attribute_string(vc, annotation.raw_key());
        let alternates: Vec<Allele> = vc.alleles[1..].to_vec();
        rank_sum::finalize_raw_data(annotation, &alternates, &original.alleles, raw.as_deref())
            .map(pair)
            .map_err(|error| annotation_failure("java.lang.IllegalStateException", error))
    };
    let strand = |annotation: AsStrandBias| -> Result<Vec<(String, Value)>, EngineError> {
        let raw = attribute_string(vc, annotation.raw_key());
        strand_bias::finalize_raw_data(annotation, &vc.alleles, &original.alleles, raw.as_deref())
            .map(pair)
            .map_err(|error| annotation_failure("java.lang.IllegalStateException", error))
    };
    match entry.name {
        "AS_BaseQualityRankSumTest" => return rank_sum(AsRankSum::BaseQuality),
        "AS_MappingQualityRankSumTest" => return rank_sum(AsRankSum::MappingQuality),
        "AS_ReadPosRankSumTest" => return rank_sum(AsRankSum::ReadPosition),
        "AS_FisherStrand" => return strand(AsStrandBias::Fisher),
        "AS_StrandOddsRatio" => return strand(AsStrandBias::OddsRatio),
        "AS_QualByDepth" => return finalize_as_qual_by_depth(vc, original, random),
        "AS_RMSMappingQuality" => {
            let Some(raw) = attribute_string(vc, site::AS_RAW_RMS_MAPPING_QUALITY_KEY) else {
                return Ok(Vec::new());
            };
            let per_allele = site::as_rms_parse_raw(&original.alleles, &raw)
                .map_err(|error| annotation_failure("java.lang.NumberFormatException", error))?;
            let Some(finalized) = site::as_rms_finalized_string(vc, &per_allele) else {
                return Err(annotation_failure(
                    "java.lang.NullPointerException",
                    "AS_RMSMappingQuality over a record with no genotypes",
                ));
            };
            return Ok(vec![
                (
                    site::AS_RMS_MAPPING_QUALITY_KEY.to_string(),
                    Value::Str(finalized),
                ),
                (
                    site::AS_RAW_RMS_MAPPING_QUALITY_KEY.to_string(),
                    Value::Str(site::as_rms_raw_string(&vc.alleles, &per_allele)),
                ),
            ]);
        }
        _ => {}
    }
    match entry.name {
        "RMSMappingQuality" => {
            if let Some(raw) = attribute_string(vc, "RAW_MQandDP") {
                let finalized =
                    gatk_annotation::mapping_quality::RmsMappingQuality::finalize_raw_data(&raw)
                        .map_err(|error| EngineError::Runtime {
                            class:
                                "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
                                    .to_string(),
                            message: format!("{error:?}"),
                        })?;
                Ok(vec![("MQ".to_string(), Value::Str(finalized))])
            } else if let Some(deprecated) = attribute_string(vc, "RAW_MQ") {
                finalize_deprecated_raw_mq(vc, &deprecated, allow_old_rms)
            } else {
                Ok(Vec::new())
            }
        }
        // Null: the combined count is dropped with the other raw keys, unless it is to be kept.
        "RawGtCount" => Ok(Vec::new()),
        name => {
            // Every other reducible annotation writes nothing unless its raw key is there.
            let raw_keys = entry.raw_keys.unwrap_or(&[]);
            if raw_keys.iter().any(|key| attribute(vc, key).is_some()) {
                Err(limitation(format!(
                    "finalizing {name}'s raw data is not ported yet."
                )))
            } else {
                Ok(Vec::new())
            }
        }
    }
}

/// `RMSMappingQuality.finalizeRawData` on a record with only the deprecated `RAW_MQ`, a sum of
/// squares as a double. Refused unless `--allow-old-rms-mapping-quality-annotation-data`; allowed,
/// the sum is rounded by `Math.round` and paired with `MQ_DP` when the record has it (an older
/// ReblockGVCF's output) and otherwise with `getNumOfReads(vc, null)`, then finalized as the
/// modern tuple is.
fn finalize_deprecated_raw_mq(
    vc: &VariantContext,
    deprecated: &str,
    allow_old_rms: bool,
) -> Result<Vec<(String, Value)>, EngineError> {
    const BAD_INPUT: &str = "org.broadinstitute.hellbender.exceptions.UserException$BadInput";
    if !allow_old_rms {
        return Err(EngineError::Runtime {
            class: BAD_INPUT.to_string(),
            message: "Bad input: Presence of '-RAW_MQ' annotation is detected. This GATK version \
                expects key RAW_MQandDP with a tuple of sum of squared MQ values and total reads \
                over variant genotypes as the value. This could indicate that the provided input \
                was produced with an older version of GATK. Use the argument \
                '--allow-old-rms-mapping-quality-annotation-data' to override and attempt the \
                deprecated MQ calculation. There may be differences in how newer GATK versions \
                calculate DP and MQ that may result in worse MQ results. Use at your own risk."
                .to_string(),
        });
    }
    // `Double.parseDouble`, whose failure escapes as itself.
    let square_sum: f64 = deprecated
        .trim()
        .parse()
        .map_err(|_| EngineError::Runtime {
            class: "java.lang.NumberFormatException".to_string(),
            message: format!("For input string: \"{deprecated}\""),
        })?;
    let rounded = gatk_engine::dragstr::java_math_round(square_sum);
    let depth = match attribute_string(vc, "MQ_DP") {
        Some(depth) => depth,
        None => num_of_reads_without_likelihoods(vc).to_string(),
    };
    let finalized = gatk_annotation::mapping_quality::RmsMappingQuality::finalize_raw_data(
        &format!("{rounded},{depth}"),
    )
    .map_err(|error| EngineError::Runtime {
        class: BAD_INPUT.to_string(),
        message: format!("{error:?}"),
    })?;
    Ok(vec![("MQ".to_string(), Value::Str(finalized))])
}

/// `RMSMappingQuality.getNumOfReads(vc, null)` on a record without `RAW_MQandDP`: `DP` less each
/// hom-ref genotype's `MIN_DP`, or its `DP`; no `DP` is no reads, and no reads is -1, for a NaN.
fn num_of_reads_without_likelihoods(vc: &VariantContext) -> i64 {
    let mut reads = 0;
    if attribute(vc, "DP").is_some() {
        reads = attribute_int(vc, "DP", -1);
        for genotype in vc.genotypes.iter().filter(|g| g.is_hom_ref()) {
            match genotype
                .extended
                .iter()
                .find(|(key, _)| key == MIN_DP_FORMAT_KEY)
            {
                Some((_, value)) => {
                    reads -= crate::reference_confidence_merger::value_to_string(value)
                        .trim()
                        .parse::<i64>()
                        .unwrap_or(0)
                }
                None => reads -= genotype.dp.map(i64::from).unwrap_or(0),
            }
        }
    }
    if reads <= 0 {
        -1
    } else {
        reads
    }
}

/// One info annotation's `annotate(ref, vc, null)`.
fn annotate(
    entry: &Entry,
    vc: &VariantContext,
    random: &mut JavaRandom,
    founder_ids: &[String],
) -> Result<Vec<(String, Value)>, EngineError> {
    use gatk_annotation as a;
    // `PedigreeAnnotation.getFounderGenotypes`: every genotype, or only the founders' when any.
    let founders = || {
        if founder_ids.is_empty() {
            return std::borrow::Cow::Borrowed(vc);
        }
        let mut subset = vc.clone();
        subset.genotypes = htsjdk_vcf::genotypes_context::GenotypesContext::new(
            vc.genotypes
                .iter()
                .filter(|g| founder_ids.contains(&g.sample_name))
                .cloned()
                .collect(),
        );
        std::borrow::Cow::Owned(subset)
    };
    let from_trait = |annotation: &dyn InfoFieldAnnotation| -> Vec<(String, Value)> {
        annotation
            .annotate(None, vc, None)
            .into_iter()
            .map(|(key, value)| (key, value_of(value)))
            .collect()
    };
    Ok(match entry.name {
        "ChromosomeCounts" => from_trait(&a::chromosome_counts::ChromosomeCounts),
        "Coverage" => from_trait(&a::coverage::Coverage),
        "FisherStrand" => from_trait(&a::strand_bias::FisherStrand),
        "StrandOddsRatio" => from_trait(&a::strand_bias::StrandOddsRatio),
        "RMSMappingQuality" => from_trait(&a::mapping_quality::RmsMappingQuality),
        "BaseQualityRankSumTest" => from_trait(&a::rank_sum::BaseQualityRankSumTest),
        "MappingQualityRankSumTest" => from_trait(&a::rank_sum::MappingQualityRankSumTest),
        "ReadPosRankSumTest" => from_trait(&a::rank_sum::ReadPosRankSumTest),
        "ExcessHet" => a::heterozygosity::excess_het(&founders())
            .map(|value| vec![("ExcessHet".to_string(), Value::Str(value))])
            .unwrap_or_default(),
        "InbreedingCoeff" => a::heterozygosity::inbreeding_coeff(&founders())
            .map(|value| vec![("InbreedingCoeff".to_string(), Value::Str(value))])
            .unwrap_or_default(),
        "AS_QualByDepth" => finalize_as_qual_by_depth(vc, vc, random)?
            .into_iter()
            .filter(|(key, _)| key == "AS_QD")
            .collect(),
        "AS_InbreedingCoeff" => a::allele_specific_site_statistics::as_inbreeding_coefficient(vc)
            .map(|value| vec![("AS_InbreedingCoeff".to_string(), Value::Str(value))])
            .unwrap_or_default(),
        "AS_FisherStrand" => a::allele_specific_strand_bias::annotate_direct(
            a::allele_specific_strand_bias::AsStrandBias::Fisher,
            vc,
            None,
        )
        .into_iter()
        .map(|(key, value)| (key, value_of(value)))
        .collect(),
        "AS_StrandOddsRatio" => a::allele_specific_strand_bias::annotate_direct(
            a::allele_specific_strand_bias::AsStrandBias::OddsRatio,
            vc,
            None,
        )
        .into_iter()
        .map(|(key, value)| (key, value_of(value)))
        .collect(),
        // With no reads, these write nothing: `RankSumTest.annotate` has no element to rank, and
        // `RawGtCount.annotate` is null with or without them.
        "ClippingRankSumTest"
        | "LikelihoodRankSumTest"
        | "RawGtCount"
        | "AS_BaseQualityRankSumTest"
        | "AS_MappingQualityRankSumTest"
        | "AS_ReadPosRankSumTest"
        | "AS_RMSMappingQuality" => Vec::new(),
        "QualByDepth" => {
            let raw =
                attribute(vc, "QUALapprox").map(|_| attribute_int(vc, "QUALapprox", 0) as i32);
            a::site_statistics::qual_by_depth(vc, None, raw, random)
                .map(|value| vec![("QD".to_string(), Value::Str(value))])
                .unwrap_or_default()
        }
        name => {
            return Err(limitation(format!(
                "the {name} annotation is not ported for GenotypeGVCFs yet."
            )))
        }
    })
}

/// The walker's arguments that reach the engine.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Arguments {
    /// `--include-non-variant-sites`.
    pub include_non_variants: bool,
    /// Whether `StrandBiasBySample` was resolved, which keeps `SB` in the output.
    pub keep_sb: bool,
}

/// `GenotypeGVCFsEngine`.
pub struct Engine<'a> {
    pub merger: Merger<'a>,
    pub genotyping: GenotypingEngine,
    pub forced: GenotypingEngine,
    pub annotations: AnnotationEngine,
    pub arguments: Arguments,
    /// The output header's FORMAT lines, which type the allele-specific genotype fields.
    pub output_header: &'a VcfHeader,
    pub notes: MergeNotes,
    /// `--input-is-somatic`, with its thresholds.
    pub somatic: Option<Somatic>,
}

/// `--input-is-somatic`'s thresholds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Somatic {
    /// `--tumor-lod-to-emit`.
    pub tlod_threshold: f64,
    /// `--somatic-quality-threshold`.
    pub sq_threshold: f64,
    /// `--allele-fraction-error`.
    pub af_tolerance: f64,
}

/// A record genotyped before the ones ahead of it are.
pub enum Ahead {
    /// Its call.
    Called(Box<VariantContext>),
    /// The record, whose call hangs on those before it, and the engine they left.
    InTurn(Box<(VariantContext, GenotypingEngine)>),
}

impl Engine<'_> {
    /// `records`, a sorted file's in its order, each called alone at its own start by an engine that
    /// saw none of the records before the first. `each` is handed the answers in order, none for a
    /// record that makes no call. An engine handed out with one, and `genotyping` at the end, are
    /// for [`GenotypingEngine::follow`].
    ///
    /// Two things tie a call to the ones before it: the generator, drawn from for some annotations,
    /// and the deletions emitted upstream, which keep a `*`. A record is left for its turn when it
    /// draws or has a `*` no deletion met here covers. What such a `*` decides may change the
    /// deletions of that record, so the records these could reach are left for their turn as well.
    pub fn call_ahead<E: From<EngineError>>(
        &mut self,
        records: impl Iterator<Item = Result<VariantContext, E>>,
        mut each: impl FnMut(Ahead),
    ) -> Result<(), E> {
        let mut unknown = Unknown::default();
        for record in records {
            let record = record?;
            let (contig, start) = (&record.contig, record.start);
            // The base is the merger's for a site no record starts at.
            let over = std::slice::from_ref(&record);
            match self.site_ahead(contig, start, over, b'N', false, &mut unknown)? {
                None => {
                    let so_far = self.genotyping.clone();
                    each(Ahead::InTurn(Box::new((record, so_far))));
                }
                Some(call) => {
                    if let Some(call) = call.filter(|call| !is_spanning_deletion_only(call)) {
                        each(Ahead::Called(Box::new(call)));
                    }
                }
            }
        }
        Ok(())
    }

    /// [`Self::call_region`] before those of the sites ahead of it, as [`Self::call_ahead`] says;
    /// `None` when it hangs on them.
    fn site_ahead(
        &mut self,
        contig: &str,
        start: i64,
        over: &[VariantContext],
        base: u8,
        force: bool,
        unknown: &mut Unknown,
    ) -> Result<Option<Option<VariantContext>>, EngineError> {
        let untouched = JavaRandom::new(0);
        let mut random = untouched.clone();
        let called = self.call_region(contig, start, over, base, force, &mut random);
        let near = unknown.contig == contig && start <= unknown.to;
        let engine = if force {
            &mut self.forced
        } else {
            &mut self.genotyping
        };
        let unsure = near || engine.is_unsure();
        if unsure {
            engine.forget(contig, start);
            let longest = (over.iter().map(|record| record.reference().len()))
                .max()
                .unwrap_or(0);
            let reaches = start + longest as i64;
            unknown.to = if near {
                unknown.to.max(reaches)
            } else {
                reaches
            };
            unknown.contig.replace_range(.., contig);
        }
        if unsure || random != untouched {
            return Ok(None);
        }
        called.map(Some)
    }

    /// The loci from `from` to `to` of `contig` that `wanted` answers for, as [`Self::call_ahead`]
    /// does records: each with the records over it among `records`, the contig's in their order, and
    /// the reference's base there. `wanted` says whether a site is written whatever its call.
    ///
    /// From one locus to the next under the same reference blocks the answer has another position
    /// and another base and nothing else, so it is made once for each base. A block alone over its
    /// loci is answered from its line; `decode` makes the record of one that is not.
    #[allow(clippy::too_many_arguments)]
    pub fn loci_ahead<E: From<EngineError>>(
        &mut self,
        contig: &str,
        (from, to, last): (i64, i64, i64),
        records: impl Iterator<Item = Result<Over, E>>,
        mut decode: impl FnMut(&str) -> Result<VariantContext, E>,
        wanted: impl Fn(i64) -> Option<bool>,
        mut base: impl FnMut(i64) -> u8,
        mut each: impl FnMut(LocusAhead<'_>) -> Result<(), E>,
    ) -> Result<(), E> {
        let gone_back = || E::from(limitation("the records go back".to_string()));
        let mut unknown = Unknown::default();
        let mut window = LocusWindow::new(last.min(to));
        let mut answers = Answers::default();
        let mut records = records.fuse();
        let mut alone: Option<ReferenceBlock> = None;
        loop {
            let next = records.next().transpose()?;
            let until = match &next {
                Some(Over::Record(record)) => record.start,
                Some(Over::Block(block)) => block.start,
                None => i64::MAX,
            };
            if let Some(block) = alone.take() {
                if block.stop < until {
                    block.loci((from, to.min(last)), contig, &wanted, &mut base, &mut each)?;
                } else {
                    answers = Answers::default();
                    if !window.push(decode(&block.line)?) {
                        return Err(gone_back());
                    }
                }
            }
            window.walk_to(until, |locus, over| -> Result<(), E> {
                let Some(force) = wanted(locus).filter(|_| locus >= from) else {
                    return Ok(());
                };
                let base = base(locus);
                let under = answers.under(over, locus, base);
                let made = under.and_then(|base| {
                    (answers.made.iter()).position(|made| (made.force, made.base) == (force, base))
                });
                if let Some(at) = made {
                    let made = &mut answers.made[at];
                    let Some(call) = &mut made.call else {
                        return Ok(());
                    };
                    call.start = locus;
                    call.stop = locus;
                    return each(LocusAhead::Called {
                        call,
                        force,
                        after_position: &mut made.after_position,
                    });
                }
                let Some(call) = self.site_ahead(contig, locus, over, base, force, &mut unknown)?
                else {
                    return each(LocusAhead::InTurn(Box::new(InTurn {
                        locus,
                        over: over.to_vec(),
                        base,
                        force,
                        before: (self.genotyping.clone(), self.forced.clone()),
                    })));
                };
                let mut made = Made {
                    force,
                    base: under.unwrap_or(base),
                    call,
                    after_position: String::new(),
                };
                if let Some(call) = &mut made.call {
                    each(LocusAhead::Called {
                        call,
                        force,
                        after_position: &mut made.after_position,
                    })?;
                }
                if under.is_some() {
                    answers.made.push(made);
                }
                Ok(())
            })?;
            let record = match next {
                None => return Ok(()),
                Some(Over::Block(block)) if window.is_left_by(block.start) => {
                    alone = Some(*block);
                    continue;
                }
                Some(Over::Block(block)) => decode(&block.line)?,
                Some(Over::Record(record)) => record,
            };
            answers = Answers::default();
            if !window.push(record) {
                return Err(gone_back());
            }
        }
    }

    /// The call of a site [`Self::loci_ahead`] left for its turn, which is now.
    pub fn in_turn(
        &mut self,
        contig: &str,
        site: InTurn,
        random: &mut JavaRandom,
    ) -> Result<Option<VariantContext>, EngineError> {
        self.follow(site.before);
        self.call_region(
            contig, site.locus, &site.over, site.base, site.force, random,
        )
    }

    /// Takes in what the engines of the sites since left, as [`GenotypingEngine::follow`] does.
    pub fn follow(&mut self, (genotyping, forced): (GenotypingEngine, GenotypingEngine)) {
        self.genotyping.follow(genotyping);
        self.forced.follow(forced);
    }
}

/// The last base a deletion that hangs on the sites before may reach.
#[derive(Default)]
struct Unknown {
    contig: String,
    to: i64,
}

/// A record of [`Engine::loci_ahead`].
// Boxing the record would allocate once per record for a file without blocks.
#[allow(clippy::large_enum_variant)]
pub enum Over {
    Record(VariantContext),
    Block(Box<ReferenceBlock>),
}

/// A reference block's line that says what [`Engine::call_region`] answers at each of its loci and
/// how the encoder writes it, with no other record over them: a site no sample varies at has the
/// depth and the GQ of each block, and nothing an annotation adds.
pub struct ReferenceBlock {
    line: String,
    start: i64,
    stop: i64,
    base: u8,
    /// A locus' line after its position; its base is at [`Self::BASE`].
    after_position: String,
}

impl ReferenceBlock {
    const BASE: usize = "\t.\t".len();

    /// That of a line that is one of [`is_plain_reference_block`]'s, under a merger that says they
    /// are inert, over `samples` samples that come in the output's order.
    pub fn of(line: &str, samples: usize) -> Option<ReferenceBlock> {
        use std::fmt::Write as _;
        let mut fields = line.split('\t');
        let start = fields.nth(1)?;
        let [base] = fields.nth(1)?.as_bytes() else {
            return None;
        };
        if !crate::reference_confidence_merger::is_plain_reference_block(line, samples) {
            return None;
        }
        let start = start.parse().ok()?;
        let stop = match fields.nth(3)?.strip_prefix("END=") {
            Some(end) => end.parse().ok()?,
            None => start,
        };
        let by_query = fields.next()?.ends_with(":DP");
        let mut depth = 0;
        let mut columns = String::new();
        for column in fields {
            let mut values = column.split(':');
            let mut next = || values.next().unwrap_or("");
            let haploid = !next().contains('/');
            // The five values are GT:DP:GQ:MIN_DP:PL, or the query's GT:GQ:MIN_DP:PL:DP.
            let first = next();
            let (dp, gq, least) = match by_query {
                true => {
                    let least = next();
                    next();
                    (next(), first, least)
                }
                false => (first, next(), next()),
            };
            let number = |text: &str| text.parse::<i64>().ok();
            let (dp, gq, least) = (number(dp)?, number(gq)?, number(least)?);
            // The merge clears some genotypes of no depth, `MIN_DP` with it.
            if dp == 0 && least > 0 {
                return None;
            }
            depth += least;
            columns.push_str(match (haploid, least > 0 && gq > 0) {
                (true, true) => "\t0",
                (true, false) => "\t.",
                (false, true) => "\t0/0",
                (false, false) => "\t./.",
            });
            if least > 0 {
                let _ = write!(columns, ":{least}:{gq}");
            }
        }
        let mut after_position = format!("\t.\t{}\t.\t.\t.\t", char::from(*base));
        let _ = match depth {
            0 => write!(after_position, ".\tGT"),
            _ => write!(after_position, "DP={depth}\tGT:DP:RGQ"),
        };
        after_position.push_str(&columns);
        after_position.push('\n');
        Some(ReferenceBlock {
            line: line.to_string(),
            start,
            stop,
            base: *base,
            after_position,
        })
    }

    /// Its loci from `from` to `to`.
    fn loci<E>(
        self,
        (from, to): (i64, i64),
        contig: &str,
        wanted: &impl Fn(i64) -> Option<bool>,
        base: &mut impl FnMut(i64) -> u8,
        each: &mut impl FnMut(LocusAhead<'_>) -> Result<(), E>,
    ) -> Result<(), E> {
        let mut made: Vec<(u8, VariantContext, String)> = Vec::new();
        for locus in self.start.max(from)..=self.stop.min(to) {
            // A site no sample varies at is written only where every site is.
            if wanted(locus) != Some(true) {
                continue;
            }
            let base = match locus == self.start {
                true => self.base,
                false => base(locus),
            };
            let at = match made.iter().position(|(of, ..)| *of == base) {
                Some(at) => at,
                None => {
                    let reference = Allele::create(&[base], true);
                    let reference = reference.expect("a base of the reference");
                    let name = reference.base_string();
                    let mut after_position = self.after_position.clone();
                    after_position.replace_range(Self::BASE..=Self::BASE, &name);
                    let call = VariantContext::new(contig, locus, vec![reference]);
                    made.push((base, call, after_position));
                    made.len() - 1
                }
            };
            let (_, call, after_position) = &mut made[at];
            (call.start, call.stop) = (locus, locus);
            each(LocusAhead::Called {
                call,
                force: true,
                after_position,
            })?;
        }
        Ok(())
    }
}

/// A locus of [`Engine::loci_ahead`].
pub enum LocusAhead<'a> {
    Called {
        /// The call; when `after_position` came filled, its place and its alleles alone.
        call: &'a mut VariantContext,
        /// Whether it is written whatever its call.
        force: bool,
        /// The line of the call after its position, its newline too. Empty until the caller fills
        /// it: it comes back at the next locus whose call is this one but for the position.
        after_position: &'a mut String,
    },
    /// One whose call hangs on those before it.
    InTurn(Box<InTurn>),
}

/// A locus for [`Engine::in_turn`]: what is over it, and the engines the ones before it left.
pub struct InTurn {
    pub locus: i64,
    over: Vec<VariantContext>,
    base: u8,
    pub force: bool,
    before: (GenotypingEngine, GenotypingEngine),
}

/// The answers under the records over the last locus.
#[derive(Default)]
struct Answers {
    /// How many they are.
    over: usize,
    /// Whether they are all reference blocks.
    blocks: bool,
    made: Vec<Made>,
}

struct Made {
    force: bool,
    base: u8,
    call: Option<VariantContext>,
    after_position: String,
}

impl Answers {
    /// The one base of the reference `locus` has an answer by, when it is that of any other locus
    /// under the same records: they are reference blocks, whose merge has no alternate, and none of
    /// them starts there. One alone may, with nothing but its `END`, which the merge drops.
    fn under(&mut self, over: &[VariantContext], locus: i64, base: u8) -> Option<u8> {
        // The window only lets records go until the next one comes.
        if self.over != over.len() {
            *self = Answers {
                over: over.len(),
                blocks: over.iter().all(|record| {
                    record.alleles.len() == 2
                        && record.alleles[1] == crate::reference_confidence_merger::non_ref()
                }),
                made: Vec::new(),
            };
        }
        let newest = over.last()?;
        if !self.blocks {
            return None;
        }
        if newest.start < locus {
            return Some(base);
        }
        let bare = over.len() == 1 && newest.attributes.iter().all(|(key, _)| key == "END");
        match newest.reference().base_string().as_bytes() {
            [base] if bare => Some(*base),
            _ => None,
        }
    }
}

/// `getVariantSubsetToProcess`: with non-variants included, a record starting at the locus wins.
fn variant_subset_to_process<V: std::borrow::Borrow<VariantContext>>(
    start: i64,
    variants: &[V],
    include_non_variants: bool,
) -> Result<&[V], EngineError> {
    if !include_non_variants {
        return Ok(variants);
    }
    let mut matching = variants.iter().filter(|vc| (*vc).borrow().start == start);
    match (matching.next(), matching.next()) {
        (None, _) => Ok(variants),
        (Some(one), None) => Ok(std::slice::from_ref(one)),
        (Some(first), Some(_)) => {
            let first: &VariantContext = first.borrow();
            Err(EngineError::Runtime {
                class: "java.lang.IllegalStateException".to_string(),
                message: format!(
                    "Variant input contains more than one variant starting at location: {}:{}-{}",
                    first.contig, first.start, first.stop
                ),
            })
        }
    }
}

/// `VariantContext.isPolymorphicInSamples`.
fn is_polymorphic_in_samples(vc: &VariantContext) -> bool {
    htsjdk_vcf::genotype_type::is_polymorphic_in_samples(vc)
}

/// `GATKVariantContextUtils.isProperlyPolymorphic`.
pub fn is_properly_polymorphic(vc: &VariantContext) -> bool {
    let alternates = &vc.alleles[1..];
    if alternates.is_empty() {
        return false;
    }
    let span_del = |allele: &Allele| allele.display_string() == htsjdk_vcf::allele::SPAN_DEL_STRING;
    if alternates.len() == 1 {
        return !(span_del(&alternates[0]) || alternates[0].is_symbolic());
    }
    !(span_del(&alternates[0]) && alternates[1] == crate::reference_confidence_merger::non_ref())
}

/// `excludeFromAnnotations`: a hom-ref or no-call with no depth and a GQ of 0.
fn exclude_from_annotations(genotype: &Genotype) -> bool {
    (crate::reference_confidence_merger::is_hom_ref(genotype)
        || crate::reference_confidence_merger::is_no_call(genotype))
        && genotype.dp.is_none_or(|dp| dp == 0)
        && genotype.gq == Some(0)
}

/// `assignNoCallsAnnotationExcludedGenotypes`.
fn assign_no_calls_annotation_excluded(genotypes: &[Genotype]) -> Vec<Genotype> {
    genotypes
        .iter()
        .map(|genotype| {
            let mut out = genotype.clone();
            if exclude_from_annotations(genotype) {
                out.alleles = vec![Allele::no_call(); genotype.ploidy()];
            }
            out
        })
        .collect()
}

/// `getAnyAttribute(MIN_DP)` read as an int, which is what `parseInt` accepts.
fn int_of(value: &Value) -> Result<i32, EngineError> {
    match value {
        Value::Int(value) => Ok(*value as i32),
        Value::Str(text) => text.trim().parse().map_err(|_| EngineError::Runtime {
            class: "java.lang.NumberFormatException".to_string(),
            message: format!("For input string: \"{text}\""),
        }),
        _ => Err(EngineError::Runtime {
            class: "java.lang.IllegalArgumentException".to_string(),
            message: "Expected a Number or a String but found something else.".to_string(),
        }),
    }
}

/// `cleanupGenotypeAnnotations(vc, createRefGTs, keepSB)`.
pub fn cleanup_genotype_annotations(
    vc: &VariantContext,
    create_ref_gts: bool,
    keep_sb: bool,
) -> Result<Vec<Genotype>, EngineError> {
    let mut recovered = Vec::with_capacity(vc.genotypes.len());
    for old in vc.genotypes.iter() {
        let mut built = old.clone();
        let mut attrs = std::mem::take(&mut built.extended);
        let mut depth = old.dp.unwrap_or(0);
        if let Some(position) = attrs.iter().position(|(key, _)| key == MIN_DP_FORMAT_KEY) {
            depth = int_of(&attrs[position].1)?;
            built.dp = Some(depth);
            attrs.remove(position);
        }
        if !keep_sb {
            attrs.retain(|(key, _)| key != STRAND_BIAS_BY_SAMPLE_KEY);
        }
        if old.is_hom_var() {
            if let Some(slot) = attrs
                .iter_mut()
                .find(|(key, _)| key == HAPLOTYPE_CALLER_PHASING_GT_KEY)
            {
                slot.1 = Value::Str(PHASED_HOM_VAR_STRING.to_string());
            }
        }
        if old.ad.is_none() && vc.is_variant() && depth > 0 {
            let mut ad = vec![0; vc.alleles.len()];
            ad[0] = depth;
            built.ad = Some(ad);
        }
        if create_ref_gts {
            if depth > 0 && old.gq.is_some() {
                let gq = old.gq.unwrap_or(0);
                if gq > 0 {
                    built.alleles = vec![vc.reference().clone(); old.ploidy()];
                } else {
                    built.alleles = vec![Allele::no_call(); old.ploidy()];
                }
                built.gq = None;
                attrs.push((
                    REFERENCE_GENOTYPE_QUALITY.to_string(),
                    Value::Int(gq as i64),
                ));
            } else {
                built.alleles = vec![Allele::no_call(); old.ploidy()];
                built.gq = None;
                built.dp = None;
            }
            built.pl = None;
        }
        built.extended = attrs;
        recovered.push(built);
    }
    Ok(recovered)
}

/// `ReferenceConfidenceVariantContextMerger.generateAnnotationValueVector` over
/// `VariantContextGetters.attributeToList`, which splits a FORMAT field read as text on its commas.
/// An allele the field has no value for takes `remapList`'s null filler.
fn annotation_value_vector(number: &Cardinality, value: &Value, indices: &[usize]) -> Value {
    let values: Vec<Value> = match value {
        Value::List(values) => values.clone(),
        Value::Str(text) => text
            .split(',')
            .map(|piece| Value::Str(piece.to_string()))
            .collect(),
        other => vec![other.clone()],
    };
    let at = |index: usize| values.get(index).cloned().unwrap_or(Value::Missing);
    Value::List(match number {
        Cardinality::A => indices[1..].iter().map(|index| at(index - 1)).collect(),
        Cardinality::R => indices.iter().map(|index| at(*index)).collect(),
        _ => values,
    })
}

impl Engine<'_> {
    /// `callRegion(loc, variants, ref, ...)`: merge, then re-genotype.
    pub fn call_region<V: std::borrow::Borrow<VariantContext>>(
        &mut self,
        contig: &str,
        start: i64,
        variants: &[V],
        reference_base: u8,
        force_output: bool,
        random: &mut JavaRandom,
    ) -> Result<Option<VariantContext>, EngineError> {
        // A lone reference block merges to the reference alone, which re-genotypes to nothing.
        if !force_output
            && !self.arguments.include_non_variants
            && variants.len() == 1
            && self
                .merger
                .is_inert_reference_block(variants[0].borrow(), contig, start)
        {
            return Ok(None);
        }
        let to_process =
            variant_subset_to_process(start, variants, self.arguments.include_non_variants)?;
        let merged = self
            .merger
            .merge(
                to_process,
                contig,
                start,
                Some(reference_base),
                true,
                &mut self.notes,
            )
            .map_err(|error| EngineError::Runtime {
                class: error.java_class().to_string(),
                message: error.message(),
            })?
            .expect("a reference base was given");
        match self.somatic {
            Some(somatic) => self.regenotype_somatic(merged, force_output, somatic),
            None => self.regenotype(merged, force_output, random),
        }
    }

    /// `regenotypeSomaticVC`: no genotyping engine and no annotation, only the called alleles.
    fn regenotype_somatic(
        &self,
        original: VariantContext,
        include_non_variants: bool,
        somatic: Somatic,
    ) -> Result<Option<VariantContext>, EngineError> {
        if original.is_variant() && attribute_int(&original, "DP", 0) > 0 {
            self.call_somatic_genotypes(original, somatic)
        } else if include_non_variants {
            Ok(Some(original))
        } else {
            Ok(None)
        }
    }

    /// `callSomaticGenotypes`: each sample calls the alternates whose SQ (else TLOD) passes, and
    /// the reference too unless the alternates' AF is within the tolerance of one; the alternates
    /// no sample passes are dropped.
    fn call_somatic_genotypes(
        &self,
        vc: VariantContext,
        somatic: Somatic,
    ) -> Result<Option<VariantContext>, EngineError> {
        let runtime = |class: &str, message: String| EngineError::Runtime {
            class: class.to_string(),
            message,
        };
        let npe = || runtime("java.lang.NullPointerException", String::new());
        let doubles = |genotype: &Genotype, key: &str| {
            let value = genotype
                .extended
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, v)| v);
            gatk_engine::variant_getters::attribute_value_to_double_array(value, key, 0.0)
                .map_err(|error| runtime("java.lang.NumberFormatException", format!("{error:?}")))
        };
        let alternates = vc.alleles.len() - 1;
        let mut sums = vec![0.0f64; vc.alleles.len()];
        let mut genotypes = Vec::with_capacity(vc.genotypes.len());
        for genotype in vc.genotypes.iter() {
            let has_sq = genotype.extended.iter().any(|(k, _)| k == "SQ");
            let likelihoods = doubles(genotype, if has_sq { "SQ" } else { "TLOD" })?;
            let fractions = doubles(genotype, "AF")?;
            let threshold = if has_sq {
                somatic.sq_threshold
            } else {
                somatic.tlod_threshold
            };
            let mut called = Vec::new();
            let mut fraction_total = 0.0;
            for i in 0..alternates {
                let fraction = fractions.as_ref().ok_or_else(npe)?;
                let likelihood = likelihoods.as_ref().ok_or_else(npe)?;
                let index = |values: &[f64]| {
                    values.get(i).copied().ok_or_else(|| {
                        runtime(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            format!("Index {i} out of bounds for length {}", values.len()),
                        )
                    })
                };
                fraction_total += index(fraction)?;
                let likelihood = index(likelihood)?;
                if likelihood > threshold {
                    called.push(vc.alleles[i + 1].clone());
                    sums[i + 1] += likelihood;
                }
            }
            // Mutect2's ploidy: a non-homoplasmic variant calls the reference as well.
            if fraction_total < 1.0 - somatic.af_tolerance
                && genotype.ad.as_ref().is_none_or(|ad| ad[0] > 0)
            {
                called.insert(0, vc.alleles[0].clone());
            }
            let mut out = genotype.clone();
            out.alleles = called;
            genotypes.push(out);
        }
        let mut regenotyped = vc;
        regenotyped.genotypes = GenotypesContext::new(genotypes);

        let min_threshold = somatic.tlod_threshold.min(somatic.sq_threshold);
        let mut keep: Vec<usize> = std::iter::once(0)
            .chain((1..sums.len()).filter(|&i| sums[i] > min_threshold))
            .collect();
        let max_alternates = self.genotyping.configuration.max_alternate_alleles;
        if alternates > max_alternates {
            // `filterToMaxNumberOfAltAllelesBasedOnScores(max, allelesToKeep, sums)` indexes the
            // sums, which follow the record's alleles, by position in the kept list, as GATK 4.7.0.0
            // does; reported as broadinstitute/gatk#9645.
            let mut ranked: Vec<usize> = (1..keep.len()).collect();
            ranked.sort_by(|&a, &b| {
                let score = |n: usize| sums.get(n).copied().unwrap_or(0.0);
                score(b).total_cmp(&score(a))
            });
            ranked.truncate(max_alternates);
            keep = (0..keep.len())
                .filter(|position| *position == 0 || ranked.contains(position))
                .map(|position| keep[position])
                .collect();
        }
        if keep.len() == 1 {
            return Ok(None);
        }
        if keep.len() == regenotyped.alleles.len() {
            return Ok(Some(regenotyped));
        }

        let kept: Vec<Allele> = keep
            .iter()
            .map(|&i| regenotyped.alleles[i].clone())
            .collect();
        let genotypes = self.subset_somatic_alleles(&regenotyped.genotypes, &kept, &keep)?;
        let mut subset = regenotyped;
        subset.alleles = kept;
        subset.genotypes = GenotypesContext::new(genotypes);
        let (trimmed, _) = crate::mutect2::trim_alleles(&subset)
            .map_err(|message| runtime("java.lang.IllegalStateException", message))?;
        Ok(is_properly_polymorphic(&trimmed).then_some(trimmed))
    }

    /// `AlleleSubsettingUtils.subsetSomaticAlleles`: dropped alleles no-called in place, so the
    /// ploidy stays, and AD and every FORMAT field cut to the kept alleles.
    fn subset_somatic_alleles(
        &self,
        genotypes: &GenotypesContext,
        kept: &[Allele],
        relevant: &[usize],
    ) -> Result<Vec<Genotype>, EngineError> {
        let npe = || EngineError::Runtime {
            class: "java.lang.NullPointerException".to_string(),
            message: String::new(),
        };
        genotypes
            .iter()
            .map(|genotype| {
                let mut out = genotype.clone();
                out.alleles = genotype
                    .alleles
                    .iter()
                    .map(|allele| {
                        if kept.contains(allele) {
                            allele.clone()
                        } else {
                            Allele::no_call()
                        }
                    })
                    .collect();
                let ad = genotype.ad.as_ref().ok_or_else(npe)?;
                out.ad = Some(
                    relevant
                        .iter()
                        .map(|&i| ad.get(i).copied().unwrap_or(0))
                        .collect(),
                );
                for (key, value) in out.extended.iter_mut() {
                    let number = self
                        .output_header
                        .lines
                        .iter()
                        .find_map(|line| match line {
                            HeaderLine::Compound {
                                key: kind,
                                id,
                                number,
                                ..
                            } if kind == "FORMAT" && id == key => Some(*number),
                            _ => None,
                        })
                        .ok_or_else(npe)?;
                    *value = annotation_value_vector(&number, value, relevant);
                }
                Ok(out)
            })
            .collect()
    }

    /// `subsetAlleleSpecificFormatFields`.
    fn subset_allele_specific_format_fields(
        &self,
        genotypes: &[Genotype],
        relevant: &[usize],
    ) -> Vec<Genotype> {
        genotypes
            .iter()
            .map(|genotype| {
                let mut out = genotype.clone();
                for (key, value) in out.extended.iter_mut() {
                    let number = self.output_header.lines.iter().find_map(|line| match line {
                        HeaderLine::Compound {
                            key: kind,
                            id,
                            number,
                            ..
                        } if kind == "FORMAT" && id == key => Some(*number),
                        _ => None,
                    });
                    match number {
                        Some(Cardinality::Fixed(1)) | None => {}
                        Some(number) => *value = annotation_value_vector(&number, value, relevant),
                    }
                }
                out
            })
            .collect()
    }

    /// `regenotypeVC(originalVC, ref, features, includeNonVariants)`.
    fn regenotype(
        &mut self,
        original: VariantContext,
        include_non_variants: bool,
        random: &mut JavaRandom,
    ) -> Result<Option<VariantContext>, EngineError> {
        let result = if original.is_variant() && attribute_int(&original, "DP", 0) > 0 {
            let engine = if include_non_variants {
                &mut self.forced
            } else {
                &mut self.genotyping
            };
            let Some(regenotyped) = engine.calculate_genotypes(&original)? else {
                return Ok(None);
            };
            if is_properly_polymorphic(&regenotyped) || include_non_variants {
                let relevant: Vec<usize> = regenotyped
                    .alleles
                    .iter()
                    .map(|allele| {
                        original
                            .alleles
                            .iter()
                            .position(|a| a == allele)
                            .unwrap_or(usize::MAX)
                    })
                    .collect();
                let with_genotyping = add_genotyping_annotations(&original.attributes, regenotyped);
                let with_annotations =
                    self.annotations
                        .finalize_annotations(with_genotyping, &original, random)?;
                let trimmed = crate::variant_trim::reverse_trim_alleles(with_annotations).map_err(
                    |message| EngineError::Runtime {
                        class: "java.lang.IllegalStateException".to_string(),
                        message,
                    },
                )?;
                let genotypes =
                    self.subset_allele_specific_format_fields(&trimmed.genotypes, &relevant);
                let mut out = trimmed;
                out.genotypes = GenotypesContext::new(genotypes);
                out
            } else {
                return Ok(None);
            }
        } else {
            original
        };

        if is_polymorphic_in_samples(&result) && attribute_int(&result, "DP", 0) > 0 {
            let genotypes =
                GenotypesContext::new(assign_no_calls_annotation_excluded(&result.genotypes));
            let mut prepared = result;
            prepared.genotypes = genotypes;
            let annotated = self.annotations.annotate_context(prepared, false, random)?;
            let cleaned = cleanup_genotype_annotations(&annotated, false, self.arguments.keep_sb)?;
            let mut out = annotated;
            out.genotypes = GenotypesContext::new(cleaned);
            Ok(Some(out))
        } else if include_non_variants {
            let genotypes =
                GenotypesContext::new(cleanup_genotype_annotations(&result, true, false)?);
            let mut preannotated = result;
            preannotated.genotypes = genotypes;
            Ok(Some(self.annotations.annotate_context(
                preannotated,
                true,
                random,
            )?))
        } else {
            Ok(None)
        }
    }
}

/// `addGenotypingAnnotations`: the original record's attributes, and MLEAC, MLEAF, NDA and AS_QUAL
/// from the re-genotyped one. MLEAC and MLEAF are put even when the genotyper wrote none, which is
/// how a forced monomorphic site comes out with `MLEAC=.;MLEAF=.`.
fn add_genotyping_annotations(
    original: &[(String, Value)],
    regenotyped: VariantContext,
) -> VariantContext {
    let mut attributes = original.to_vec();
    for key in [MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY] {
        let value = attribute(&regenotyped, key)
            .cloned()
            .unwrap_or(Value::Missing);
        put(&mut attributes, key, value);
    }
    for key in [NUMBER_OF_DISCOVERED_ALLELES_KEY, AS_QUAL_KEY] {
        if let Some(value) = attribute(&regenotyped, key) {
            put(&mut attributes, key, value.clone());
        }
    }
    let mut out = regenotyped;
    out.attributes = attributes;
    out
}

/// `GATKVariantContextUtils.isSpanningDeletionOnly`: one alternate, and it is `*`.
pub fn is_spanning_deletion_only(vc: &VariantContext) -> bool {
    vc.alleles.len() == 2 && vc.alleles[1].display_string() == htsjdk_vcf::allele::SPAN_DEL_STRING
}

/// A failure inside the traversal, with the record `VariantLocusWalker` names when it wraps an
/// `IllegalStateException`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WalkFailure {
    pub error: EngineError,
    /// The record the wrapper names: the visited one by variant, the first overlapping one by
    /// locus. `None` when the error is not one the wrapper catches.
    pub record: Option<(String, i64, bool)>,
}

/// The records over each base, for the walk by locus: they come by start, and one is let go once
/// the walk is past its last base.
pub struct LocusWindow<V> {
    over: Vec<V>,
    locus: i64,
    last: i64,
}

impl<V: std::borrow::Borrow<VariantContext>> LocusWindow<V> {
    /// Over a contig the traversal leaves after `last`, wherever a record's `END` is.
    pub fn new(last: i64) -> Self {
        LocusWindow {
            over: Vec::new(),
            locus: 0,
            last,
        }
    }

    /// Visits every base before `until` that a record held covers, from the start of the last one
    /// pushed, with the records over it in the order they were pushed.
    pub fn walk_to<E>(
        &mut self,
        until: i64,
        mut visit: impl FnMut(i64, &[V]) -> Result<(), E>,
    ) -> Result<(), E> {
        while self.locus < until && self.locus <= self.last {
            let locus = self.locus;
            self.over.retain(|record| {
                let record: &VariantContext = record.borrow();
                locus <= record.stop.max(record.start)
            });
            if self.over.is_empty() {
                break;
            }
            visit(locus, &self.over)?;
            self.locus += 1;
        }
        Ok(())
    }

    /// Whether no record held reaches `start`, which the walk has not passed.
    fn is_left_by(&self, start: i64) -> bool {
        let stop = |record: &V| record.borrow().stop.max(record.borrow().start);
        self.locus <= start && self.over.iter().all(|record| stop(record) < start)
    }

    /// One more record of the contig, once the walk has reached its start. `false`: it starts
    /// before the last one pushed.
    pub fn push(&mut self, record: V) -> bool {
        let start = record.borrow().start;
        let in_order = self.locus <= start;
        self.locus = start;
        self.over.push(record);
        in_order
    }
}

/// Visits every base of `contig` up to `last` some of `records` covers, with those records in file
/// order, whatever the order of their starts.
fn each_locus<E>(
    records: &[VariantContext],
    contig: &str,
    last: i64,
    mut visit: impl FnMut(i64, &[&VariantContext]) -> Result<(), E>,
) -> Result<(), E> {
    let mut on_contig: Vec<&VariantContext> =
        records.iter().filter(|r| r.contig == contig).collect();
    on_contig.sort_by_key(|record| record.start);
    let mut window = LocusWindow::new(last);
    for record in on_contig {
        window.walk_to(record.start, &mut visit)?;
        window.push(record);
        // The slice's own order is the file's.
        window.over.sort_by_key(|record| *record as *const _);
    }
    window.walk_to(i64::MAX, visit)
}

/// `VariantLocusWalker.traverse` and `GenotypeGVCFs.apply` over records already restricted to the
/// traversal intervals, in file order.
///
/// `by_locus` is the traversal `--include-non-variant-sites` and `--force-output-intervals`
/// choose: every base some record covers and `traversed` accepts, none of them past the `last` of
/// its contig, with all the records covering it. `forced` answers whether a locus lies in
/// `--force-output-intervals`, and `reference_base` the base the merger needs.
#[allow(clippy::too_many_arguments)]
pub fn walk(
    engine: &mut Engine<'_>,
    records: &[VariantContext],
    by_locus: bool,
    traversed: &dyn Fn(&str, i64) -> bool,
    last: &dyn Fn(&str) -> i64,
    forced: &dyn Fn(&str, i64) -> bool,
    reference_base: &mut dyn FnMut(&str, i64) -> u8,
    random: &mut JavaRandom,
) -> Result<Vec<VariantContext>, WalkFailure> {
    let mut out = Vec::new();
    let mut emit = |engine: &mut Engine<'_>,
                    contig: &str,
                    start: i64,
                    overlapping: &[&VariantContext],
                    random: &mut JavaRandom,
                    out: &mut Vec<VariantContext>|
     -> Result<(), WalkFailure> {
        let force_output = engine.arguments.include_non_variants || forced(contig, start);
        let base = reference_base(contig, start);
        let called = engine
            .call_region(contig, start, overlapping, base, force_output, random)
            .map_err(|error| {
                let wrapped = matches!(
                    &error,
                    EngineError::Runtime { class, .. } if class == "java.lang.IllegalStateException"
                );
                WalkFailure {
                    record: wrapped.then(|| {
                        (
                            overlapping[0].contig.clone(),
                            overlapping[0].start,
                            by_locus,
                        )
                    }),
                    error,
                }
            })?;
        if let Some(vc) = called {
            if force_output || !is_spanning_deletion_only(&vc) {
                out.push(vc);
            }
        }
        Ok(())
    };
    if !by_locus {
        for record in records {
            emit(
                engine,
                &record.contig,
                record.start,
                &[record],
                random,
                &mut out,
            )?;
        }
        return Ok(out);
    }
    // Every base a record covers, contig by contig in the order the records come, with the
    // records covering it in file order.
    let mut contigs: Vec<&str> = Vec::new();
    for record in records {
        if !contigs.contains(&record.contig.as_str()) {
            contigs.push(&record.contig);
        }
    }
    for contig in contigs {
        each_locus(records, contig, last(contig), |locus, overlapping| {
            if !traversed(contig, locus) {
                return Ok(());
            }
            emit(engine, contig, locus, overlapping, random, &mut out)
        })?;
    }
    Ok(out)
}

#[cfg(test)]
mod locus_tests {
    use super::*;

    #[test]
    fn each_base_gets_the_records_a_scan_of_the_file_finds() {
        let mut random = JavaRandom::new(11);
        for sorted in [true, false] {
            let mut starts: Vec<i32> = (0..200).map(|_| 1 + random.next_int_bound(900)).collect();
            if sorted {
                starts.sort_unstable();
            }
            let mut text = String::from(
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
            );
            for (index, start) in starts.iter().enumerate() {
                let contig = if sorted { index / 100 } else { index % 2 };
                let end = start + random.next_int_bound(if index % 9 == 0 { 60 } else { 3 });
                text += &format!("chr{contig}\t{start}\t{index}\tA\t<NON_REF>\t.\t.\tEND={end}\n");
            }
            let records = htsjdk_vcf::reader::read_vcf(&text).unwrap().records;
            for contig in ["chr0", "chr1"] {
                let mut found = Vec::new();
                each_locus(&records, contig, 900, |locus, over| {
                    let ids: Vec<String> = over.iter().map(|r| r.id.clone()).collect();
                    found.push((locus, ids));
                    Ok::<(), ()>(())
                })
                .unwrap();
                let scanned: Vec<(i64, Vec<String>)> = (1..=900)
                    .map(|locus| {
                        let over = records
                            .iter()
                            .filter(|r| r.contig == contig && r.start <= locus && locus <= r.stop);
                        (locus, over.map(|r| r.id.clone()).collect::<Vec<_>>())
                    })
                    .filter(|(_, ids)| !ids.is_empty())
                    .collect();
                assert_eq!(found, scanned);
            }
        }
    }
}

#[cfg(test)]
mod annotation_value_vector_tests {
    use super::*;

    #[test]
    fn a_field_read_as_text_is_cut_to_the_alleles_kept() {
        let cut = |number, text: &str| {
            let vector = annotation_value_vector(&number, &Value::Str(text.to_string()), &[0, 2]);
            crate::reference_confidence_merger::value_to_string(&vector)
        };
        assert_eq!(cut(Cardinality::R, "16,10,3,0"), "[16, 3]");
        assert_eq!(cut(Cardinality::A, "0.1,0.2,0.3"), "[0.2]");
        assert_eq!(cut(Cardinality::R, "16,10"), "[16, .]");
        assert_eq!(cut(Cardinality::Unbounded, "1,2,3"), "[1, 2, 3]");
    }
}

#[cfg(test)]
mod dbsnp_tests {
    use super::*;

    const DBSNP: &str = "##fileformat=VCFv4.2\n\
        ##contig=<ID=chr1,length=1000>\n##contig=<ID=chr2,length=1000>\n\
        ##contig=<ID=chr3,length=1000>\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t10\trs1\tA\tG\t.\t.\tX=1\nchr1\t10\trs2\tAT\tA\t.\t.\t.\n\
        chr1\t12\trs3\tC\tT\t.\t.\t.\nchr1\t30\trs4\tG\tA\t.\t.\t.\n\
        chr2\t5\trs5\tT\tC\t.\t.\t.\nchr2\t40\trs6\tT\tC\t.\t.\t.\n\
        chr3\t7\trs7\tA\tC\t.\t.\t.\n";

    fn records() -> Vec<VariantContext> {
        htsjdk_vcf::reader::read_vcf(DBSNP)
            .expect("the VCF")
            .records
    }

    /// The records as a file's lines are read: decoded from the position asked for.
    fn lines<I: Iterator<Item = VariantContext> + Send + 'static>(
        records: impl IntoIterator<IntoIter = I>,
    ) -> DbsnpRecords {
        let mut records = records.into_iter();
        Box::new(move |contig, from| {
            records.next().map(|record| {
                Ok(if record.contig == contig && record.start < from {
                    DbsnpLine::Before(record.start)
                } else {
                    DbsnpLine::Record(Box::new(record))
                })
            })
        })
    }

    fn ids(found: Result<Vec<VariantContext>, String>) -> Vec<String> {
        found
            .expect("an answer")
            .into_iter()
            .map(|record| record.id.clone())
            .collect()
    }

    /// The cursor answers each site, asked in order, as the index does, INFO dropped.
    #[test]
    fn the_cursor_answers_as_the_index_does() {
        let index = Dbsnp::new(records());
        let cursor = Dbsnp::cursor(lines(records()), Box::new(|_, _| None));
        let sites = [
            ("chr1", 5),
            ("chr1", 10),
            ("chr1", 10),
            ("chr1", 11),
            ("chr1", 12),
            ("chr1", 31),
            ("chr2", 40),
            ("chr3", 7),
            ("chr3", 8),
        ];
        for (contig, start) in sites {
            let want = ids(index.starting_at(contig, start));
            assert_eq!(
                ids(cursor.starting_at(contig, start)),
                want,
                "{contig}:{start}"
            );
        }
        assert_eq!(ids(index.starting_at("chr1", 10)), ["rs1", "rs2"]);
        let Dbsnp::Cursor(cell) = &cursor else {
            unreachable!()
        };
        assert!(cell.borrow().ahead.is_none());
    }

    /// With an index to seek by, a contig's first site is found from there: contigs skipped, come
    /// back to or without a record do not stop it.
    #[test]
    fn the_cursor_seeks_a_contigs_first_site() {
        let index = Dbsnp::new(records());
        let cursor = Dbsnp::cursor(
            lines([]),
            Box::new(|contig, start| {
                let from = records().into_iter().skip_while({
                    let contig = contig.to_string();
                    move |record| record.contig != contig || record.start < start - 3
                });
                Some(lines(from))
            }),
        );
        for (contig, start) in [
            ("chr3", 7),
            ("chr1", 12),
            ("chr1", 30),
            ("chrX", 1),
            ("chr2", 41),
            ("chr1", 12),
            ("chr1", 10),
        ] {
            let want = ids(index.starting_at(contig, start));
            assert_eq!(
                ids(cursor.starting_at(contig, start)),
                want,
                "{contig}:{start}"
            );
        }
    }

    /// A site behind the cursor, or on a contig it has left or skipped, is refused, not answered.
    #[test]
    fn a_site_the_cursor_has_passed_is_refused() {
        let cursor = || Dbsnp::cursor(lines(records()), Box::new(|_, _| None));
        let behind = cursor();
        assert_eq!(ids(behind.starting_at("chr1", 12)), ["rs3"]);
        assert!(behind.starting_at("chr1", 10).is_err());
        let left = cursor();
        assert_eq!(ids(left.starting_at("chr2", 5)), ["rs5"]);
        assert!(left.starting_at("chr1", 10).is_err());
        // chr2 has no site; chr3's search skips its records.
        let skipped = cursor();
        assert_eq!(ids(skipped.starting_at("chr1", 30)), ["rs4"]);
        assert_eq!(ids(skipped.starting_at("chr3", 7)), ["rs7"]);
        assert!(skipped.starting_at("chr2", 40).is_err());
        // A contig with no records reads to the end; every contig skipped is then refused.
        let absent = cursor();
        assert!(ids(absent.starting_at("chrX", 1)).is_empty());
        assert!(absent.starting_at("chr3", 7).is_err());
        // A file out of order is refused once the cursor meets it.
        let mut unsorted = records();
        unsorted.swap(2, 3);
        let unsorted = Dbsnp::cursor(lines(unsorted), Box::new(|_, _| None));
        assert!(unsorted.starting_at("chr1", 31).is_err());
    }

    /// A stretch read ahead answers each of its sites as the cursor would asked there, a refusal
    /// included, and a refusal met ahead of the sites waits for the first one that meets it.
    #[test]
    fn a_stretch_answers_each_site_as_the_cursor_does() {
        let mut unsorted = records();
        unsorted.swap(2, 3);
        for file in [records(), unsorted] {
            let cursor = || {
                let file = file.clone();
                Dbsnp::cursor(lines(file), Box::new(|_, _| None))
            };
            let mut refused = 0;
            for length in [1, 2, 7, 25, 100] {
                let ahead = cursor();
                for contig in ["chr1", "chr2", "chr3"] {
                    for from in (1..=50).step_by(length) {
                        let to = from + length as i64 - 1;
                        let stretch = ahead.starting_in(contig, from, to);
                        for start in from..=to {
                            let want = cursor().starting_at(contig, start);
                            let found = stretch.at(start);
                            assert_eq!(found.is_err(), want.is_err(), "{contig}:{start} {length}");
                            if let Ok(want) = want {
                                let found = found.unwrap().into_iter().cloned().collect();
                                assert_eq!(ids(Ok(found)), ids(Ok(want)), "{contig}:{start}");
                            } else {
                                refused += 1;
                            }
                        }
                    }
                    if refused > 0 {
                        // The run ends at its first refusal.
                        break;
                    }
                }
            }
            assert_eq!(refused > 0, file != records());
        }
    }
}

#[cfg(test)]
mod deprecated_raw_mq_tests {
    use super::*;

    fn record(info: &str) -> VariantContext {
        let vcf = format!(
            "##fileformat=VCFv4.2\n##contig=<ID=20,length=1000>\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"\">\n\
             ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n\
             20\t10\t.\tA\tC\t.\t.\t{info}\tGT:MIN_DP\t0/0:5\t0/1:.\n"
        );
        htsjdk_vcf::reader::read_vcf(&vcf)
            .expect("the VCF")
            .records
            .remove(0)
    }

    fn mq(info: &str, allow: bool) -> Result<String, String> {
        let vc = record(info);
        let raw = attribute_string(&vc, "RAW_MQ").expect("RAW_MQ");
        match finalize_deprecated_raw_mq(&vc, &raw, allow) {
            Ok(found) => Ok(format!("{:?}", found[0].1)),
            Err(EngineError::Runtime { message, .. }) => Err(message),
            Err(other) => Err(format!("{other:?}")),
        }
    }

    #[test]
    fn refused_without_the_argument() {
        let refusal = mq("RAW_MQ=2400.00;DP=20", false).unwrap_err();
        assert!(refusal.starts_with("Bad input: Presence of '-RAW_MQ' annotation is detected."));
    }

    /// `Math.round(3600.5)` is 3601 over `MQ_DP`; without it, `DP` less the hom-ref's `MIN_DP`.
    #[test]
    fn paired_with_mq_dp_or_with_the_reads_dp_leaves() {
        assert_eq!(
            mq("RAW_MQ=3600.50;MQ_DP=10;DP=20", true).unwrap(),
            "Str(\"18.98\")"
        );
        assert_eq!(mq("RAW_MQ=2400.00;DP=20", true).unwrap(), "Str(\"12.65\")");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `-A ClippingRankSumTest` and `-A RawGtCount`, which GenotypeGVCFs' own integration tests
    /// give: neither writes a value, and the combined count stays only when asked for.
    #[test]
    fn an_annotation_that_needs_reads_writes_nothing() {
        let mut vc = VariantContext::new("20", 10, Vec::new());
        let count = ("RAW_GT_COUNT".to_string(), Value::Str(".,1,0".to_string()));
        vc.attributes = vec![count];
        for (keep, kept) in [(vec![], 0), (vec!["RAW_GT_COUNT"], 1)] {
            let engine = AnnotationEngine {
                resolved: ["ClippingRankSumTest", "LikelihoodRankSumTest", "RawGtCount"]
                    .map(|name| gatk_annotation::catalogue::entry(name).unwrap())
                    .to_vec(),
                keep_combined: false,
                raw_keys_to_keep: keep,
                dbsnp: None,
                founder_ids: Vec::new(),
                allow_old_rms: false,
            };
            let mut random = JavaRandom::new(1);
            let finalized = engine
                .finalize_annotations(vc.clone(), &vc, &mut random)
                .unwrap();
            assert_eq!(finalized.attributes, vc.attributes[..kept]);
            let annotated = engine.annotate_context(finalized, false, &mut random);
            assert_eq!(annotated.unwrap().attributes, vc.attributes[..kept]);
        }
    }

    /// A drawn GVCF of two samples: blocks and variants that overlap as they come, deletions with
    /// `*` under them, depths low enough for `QualByDepth` to draw.
    fn drawn_gvcf(draw: &mut JavaRandom) -> String {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n\
             ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
             ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
             ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
             ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
             ##FORMAT=<ID=RGQ,Number=1,Type=Integer,Description=\"RGQ\">\n\
             ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"END\">\n\
             ##INFO=<ID=MQ0,Number=1,Type=Integer,Description=\"MQ0\">\n\
             ##contig=<ID=chr1,length=400>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
        );
        let mut below = |bound: i32| draw.next_int_bound(bound);
        let mut start = 1;
        while start < 300 {
            let alternates = [
                "<NON_REF>",
                "<NON_REF>",
                "<NON_REF>",
                "T,<NON_REF>",
                "*,<NON_REF>",
                "T,*,<NON_REF>",
                "T",
            ][below(7) as usize];
            let count = alternates.split(',').count();
            let block = alternates == "<NON_REF>";
            let reference = match below(4) {
                0 => "A".repeat(1 + below(9) as usize),
                _ => "A".to_string(),
            };
            let info = match (block, below(5)) {
                (true, 0) => ".".to_string(),
                (true, 1) => format!("MQ0={};END={}", below(4), start + below(12)),
                (true, _) => format!("END={}", start + below(20)),
                (false, 0) => ".".to_string(),
                (false, _) => format!("DP={}", 1 + below(30)),
            };
            text += &format!("chr1\t{start}\t.\t{reference}\t{alternates}\t.\t.\t{info}\t");
            let by_query = block && below(3) == 0;
            text += match (block, by_query) {
                (true, true) => "GT:GQ:MIN_DP:PL:DP",
                (true, false) => "GT:DP:GQ:MIN_DP:PL",
                _ => "GT:DP:GQ:PL:AD",
            };
            for _ in 0..2 {
                let depth = below(30).max(below(3) * 5);
                let haploid = block && below(4) == 0;
                let genotypes = match haploid {
                    true => 2,
                    false => (count + 1) * (count + 2) / 2,
                };
                let least = below(genotypes as i32) as usize;
                let likelihoods: Vec<String> = (0..genotypes)
                    .map(|at| if at == least { 0 } else { below(1500) }.to_string())
                    .collect();
                let likelihoods = likelihoods.join(",");
                let quality = [0, below(99)][below(5).min(1) as usize];
                let genotype = [["0/0", "./."], ["0", "."]][usize::from(haploid)];
                let genotype = genotype[below(2) as usize];
                let least = depth.min(below(30));
                text += &match (block, by_query) {
                    (true, true) => {
                        format!("\t{genotype}:{quality}:{least}:{likelihoods}:{depth}")
                    }
                    (true, false) => {
                        format!("\t{genotype}:{depth}:{quality}:{least}:{likelihoods}")
                    }
                    _ => {
                        let depths = format!("{depth}{}", ",3".repeat(count));
                        format!("\t{genotype}:{depth}:{quality}:{likelihoods}:{depths}")
                    }
                };
            }
            text += "\n";
            // Now and then two at one start, or nothing for a while.
            start += [0, 1, 1, 1, 2, 3, 25][below(60).min(6) as usize].max(below(4).min(1));
        }
        text
    }

    /// The loci of stretches, each called before those ahead of it and taken in turn, are the
    /// walk's, whatever the cuts: every line, and the generator at the end.
    #[test]
    fn loci_called_ahead_are_the_walks() {
        let resolved = gatk_annotation::catalogue::resolve(
            &gatk_annotation::catalogue::AnnotationArguments {
                annotations: Vec::new(),
                groups: Vec::new(),
                excluded: Vec::new(),
                disable_tool_defaults: false,
                enable_all: false,
            },
            &["StandardAnnotation"],
            &[],
        )
        .unwrap();
        let configuration = |emit_all_active_sites| crate::genotyping_engine::Configuration {
            standard_confidence_for_calling: 30.0,
            max_alternate_alleles: 6,
            sample_ploidy: 2,
            annotate_number_of_alleles_discovered: false,
            emit_all_active_sites,
            allele_specific: false,
            emit_all_confident_sites: false,
            annotate_all_sites_with_pls: false,
            force_keep_all_alleles: false,
            force_keep_non_ref: false,
            assignment_method: crate::genotyping_engine::SubsetMethod::PreferPls,
        };
        let priors = gatk_engine::allele_frequency_calculator::Priors {
            snp_heterozygosity: 1e-3,
            indel_heterozygosity: 1.0 / 8000.0,
            heterozygosity_standard_deviation: 0.01,
            sample_ploidy: 2,
        };
        let calculator =
            gatk_engine::allele_frequency_calculator::AlleleFrequencyCalculator::make_calculator(
                &priors,
            );
        let mut draw = JavaRandom::new(11);
        let (mut waited, mut again, mut walked, mut drew, mut lone) = (0, 0, 0, 0, 0);
        for round in 0..200 {
            let text = drawn_gvcf(&mut draw);
            let file = htsjdk_vcf::reader::read_vcf(&text).unwrap();
            let gvcf_lines: Vec<&str> = (text.lines())
                .filter(|line| !line.starts_with('#'))
                .collect();
            // The keys a call's annotations put are not what is compared here.
            let encoder = htsjdk_vcf::encoder::VcfEncoder::new(&file.header)
                .with_missing_fields(htsjdk_vcf::encoder::MissingFields::Allow);
            let encode = |call: &VariantContext| {
                let mut line = String::new();
                encoder.encode_into(call, &mut line).unwrap();
                line + "\n"
            };
            let every_site = round % 2 == 0;
            let engine = || Engine {
                merger: Merger {
                    header: &file.header,
                    annotations: resolved.clone(),
                    somatic: false,
                    drop_somatic_filtering_annotations: false,
                    call_genotypes: true,
                },
                genotyping: GenotypingEngine::new(configuration(false), calculator),
                forced: GenotypingEngine::new(configuration(true), calculator),
                annotations: AnnotationEngine {
                    resolved: resolved.clone(),
                    keep_combined: false,
                    raw_keys_to_keep: Vec::new(),
                    dbsnp: None,
                    founder_ids: Vec::new(),
                    allow_old_rms: false,
                },
                arguments: Arguments {
                    include_non_variants: every_site,
                    keep_sb: false,
                },
                output_header: &file.header,
                notes: MergeNotes::default(),
                somatic: None,
            };
            let traversed = |locus: i64| locus % 50 != 7;
            let forced = |locus: i64| locus % 3 == 0;
            let base = |locus: i64| b"ACGTN"[(locus % 5) as usize];
            const LAST: i64 = 290;
            let mut random = JavaRandom::new(5);
            let expected = walk(
                &mut engine(),
                &file.records,
                true,
                &|_, locus| traversed(locus),
                &|_| LAST,
                &|_, locus| forced(locus),
                &mut |_, locus| base(locus),
                &mut random,
            );

            let mut main = engine();
            let mut in_order = JavaRandom::new(5);
            let mut run = || -> Result<Vec<String>, EngineError> {
                let mut calls: Vec<String> = Vec::new();
                let mut from = file.records[0].start;
                while from <= LAST {
                    // The records that reach into the stretch, and the ones that start in it.
                    let to = match draw.next_int_bound(4) {
                        0 => LAST + 100,
                        _ => from + i64::from(draw.next_int_bound(60)),
                    };
                    let records = (file.records.iter().zip(&gvcf_lines))
                        .filter(|(record, _)| record.stop >= from && record.start <= to)
                        .map(|(record, line)| {
                            let block = ReferenceBlock::of(line, 2);
                            lone += usize::from(block.is_some());
                            Ok::<_, EngineError>(match block {
                                Some(block) => Over::Block(Box::new(block)),
                                None => Over::Record(record.clone()),
                            })
                        });
                    let decode = |line: &str| {
                        let at = gvcf_lines.iter().position(|other| *other == line).unwrap();
                        Ok(file.records[at].clone())
                    };
                    let mut stretch = engine();
                    let mut sites = Vec::new();
                    stretch.loci_ahead(
                        "chr1",
                        (from, to, LAST),
                        records,
                        decode,
                        |locus| traversed(locus).then(|| every_site || forced(locus)),
                        base,
                        |site| {
                            match site {
                                LocusAhead::Called {
                                    call,
                                    force,
                                    after_position,
                                } if force || !is_spanning_deletion_only(call) => {
                                    let place = format!("chr1\t{}", call.start);
                                    if after_position.is_empty() {
                                        *after_position = encode(call).split_off(place.len());
                                    } else {
                                        again += 1;
                                    }
                                    sites.push(Ok(place + after_position));
                                }
                                LocusAhead::Called { .. } => {}
                                LocusAhead::InTurn(site) => sites.push(Err(site)),
                            }
                            Ok(())
                        },
                    )?;
                    for site in sites {
                        match site {
                            Ok(line) => calls.push(line),
                            Err(site) => {
                                waited += 1;
                                let force = site.force;
                                let call = main.in_turn("chr1", *site, &mut in_order)?;
                                let call =
                                    call.filter(|call| force || !is_spanning_deletion_only(call));
                                calls.extend(call.iter().map(&encode));
                            }
                        }
                    }
                    main.follow((stretch.genotyping, stretch.forced));
                    from = to + 1;
                }
                Ok(calls)
            };
            let ahead = run();
            match (expected, ahead) {
                (Ok(expected), Ok(ahead)) => {
                    let expected: Vec<String> = expected.iter().map(&encode).collect();
                    walked += expected.len();
                    drew += usize::from(random != JavaRandom::new(5));
                    assert_eq!(expected, ahead, "round {round}");
                    assert_eq!(random, in_order, "round {round}");
                }
                (Err(_), Err(_)) => {}
                (expected, ahead) => panic!("{round}: {:?} {:?}", expected.err(), ahead.err()),
            }
        }
        // The drawing meets each case.
        assert!(
            waited > 100 && again > 1000 && lone > 300,
            "{waited} {again} {lone}"
        );
        assert!(walked > 5000 && drew > 10, "{walked} {drew}");
    }
}
