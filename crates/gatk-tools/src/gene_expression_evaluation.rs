//! `GeneExpressionEvaluation`, ported from the tool (GATK 4.6.2.0).
//!
//! RNA-seq fragments counted against gff3 features. A read contributes a WEIGHT rather than a
//! count, and the two ways of computing that weight disagree about what a read half of which lands
//! outside any gene is worth.
//!
//! # A single-end BAM cannot be processed at all
//!
//! ```java
//! boolean ret = !read.mateIsUnmapped() && read.isProperlyPaired() && ...
//! ```
//!
//! `mateIsUnmapped()` is asked first, and it throws `IllegalStateException: Cannot get mate
//! information for an unpaired read`. So every read this tool can see has to be paired; a read
//! that should count alone is a paired read that is not PROPERLY paired, which fails the second
//! test instead. [`in_good_pair`] returns that refusal rather than an answer.
//!
//! # PROPORTIONAL counts the bases the read does not cover
//!
//! ```java
//! summedUnNormalizedWeights += 1.0 - (double)totalCoveredBases/basesOnReference;
//! ```
//!
//! The uncovered fraction of the read is added to the denominator as though it were another
//! feature's share, so a read half of which is intergenic gives its gene about half a count.
//! `EQUAL` divides by the number of features and never looks at a length at all, so the same read
//! gives a whole one.
//!
//! # A good pair is counted once, from read one
//!
//! `apply` returns unless the read is first of pair or not in a good pair, and the intervals it
//! counts are the union of BOTH mates' alignment blocks, taken from the mate's `MC` tag. A pair
//! whose `MQ` tag was never written is a `GATKException` rather than a skipped read.
//!
//! # EQUAL multi-mapping moves the mapping quality filter
//!
//! ```java
//! if(multiMapMethod == MultiMapMethod.EQUAL) { mappingQualityFilter.minMappingQualityScore = 0; }
//! ```
//!
//! Choosing how multi-mapped reads are weighted also changes which reads survive the filter, and
//! which pairs count as good, since `inGoodPair` compares the mate's quality against that same
//! field.
//!
//! # An unstranded feature emits one row, and everything over it is sense
//!
//! `isSense` rewrites `Strand.NONE` as positive before comparing, and `onTraversalSuccess` writes
//! the antisense row only when the strand is not `NONE`.
//!
//! # The integral branch of the writer is dead code
//!
//! ```java
//! final long rounded = Math.round(value);
//! if (rounded == value) { set(index, Long.toString(rounded)); }
//! else { set(index, Double.toString(value)); }
//! return set(index, Double.toString(value));
//! ```
//!
//! The `if` writes `1`, and the line after it overwrites that with `1.0` every time. So a count of
//! exactly one is written `1.0`, and the branch that would have written `1` can never be observed.

use gatk_engine::base_recalibration_engine::round_to_n_decimal_places;
use gatk_engine::tsv_table::{java_double_to_string, quote_if_needed};
use gatk_engine::variant_source::Located;
use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;

/// `htsjdk.tribble.annotation.Strand`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Strand {
    Positive,
    Negative,
    None,
}

impl Strand {
    /// `Strand.decode`, over the three spellings a gff3 column carries.
    pub fn decode(text: &str) -> Strand {
        match text {
            "+" => Strand::Positive,
            "-" => Strand::Negative,
            _ => Strand::None,
        }
    }

    /// `Strand.encode`, which is what the count table writes.
    pub fn encode(self) -> &'static str {
        match self {
            Strand::Positive => "+",
            Strand::Negative => "-",
            Strand::None => ".",
        }
    }
}

/// A closed interval on one contig, as `htsjdk.samtools.util.Interval` is used here.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Interval {
    pub contig: Rc<str>,
    pub start: i32,
    pub end: i32,
}

/// A run of the reference, its first base and its last, on a contig that goes without saying.
pub type Span = (i32, i32);

/// `getIntersectionLength`, which is zero for spans that do not meet.
fn shared(one: Span, other: Span) -> i32 {
    (one.1.min(other.1) - one.0.max(other.0) + 1).max(0)
}

/// `Gff3BaseData`, shrunk as `shrinkBaseData` shrinks it: every attribute but the label is dropped
/// before the feature becomes a map key, so two features that differ only elsewhere collapse.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct BaseData {
    pub contig: String,
    pub source: String,
    pub kind: String,
    pub start: i32,
    pub end: i32,
    pub strand: Strand,
    pub attributes: BTreeMap<String, Vec<String>>,
}

/// `FeatureLabelType`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureLabel {
    Name,
    Id,
}

impl FeatureLabel {
    pub fn key(self) -> &'static str {
        match self {
            FeatureLabel::Name => "Name",
            FeatureLabel::Id => "ID",
        }
    }

    pub fn value(self, base: &BaseData) -> Option<&str> {
        base.attributes
            .get(self.key())
            .and_then(|values| values.first())
            .map(String::as_str)
    }
}

/// One grouping feature and the intervals its chosen descendants cover.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupingFeature {
    pub base: BaseData,
    pub overlaps: Vec<Interval>,
}

impl Located for GroupingFeature {
    fn contig(&self) -> &str {
        &self.base.contig
    }
    fn start(&self) -> i32 {
        self.base.start
    }
    fn stop(&self) -> i32 {
        self.base.end
    }
}

/// One read, reduced to what the counting reads off it.
#[derive(Debug, Clone, PartialEq)]
pub struct Read<'a> {
    pub name: &'a str,
    pub contig: &'a str,
    pub start: i32,
    /// Alignment blocks, already decoded from the cigar: the runs of `contig` the read covers.
    pub blocks: Vec<Span>,
    pub end: i32,
    pub reverse: bool,
    pub paired: bool,
    pub proper_pair: bool,
    pub first_of_pair: bool,
    pub mate_unmapped: bool,
    pub mate_contig: Option<&'a str>,
    pub mate_start: Option<i32>,
    /// The mate's, on the mate's contig.
    pub mate_blocks: Option<Vec<Span>>,
    pub mate_reverse: bool,
    /// The `MQ` tag, absent when it was never written.
    pub mate_quality: Option<i32>,
    pub mapping_quality: i32,
    /// The `NH` tag, whose absence means one.
    pub hits: Option<i32>,
    pub fragment_length: i32,
}

/// What the tool refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CountError {
    /// `mateIsUnmapped()` on a read that is not paired.
    UnpairedRead,
    /// The `MQ` tag missing on a read that reached the good-pair test.
    MissingMateQuality,
    /// A good pair with no `MC` tag, when the read is spliced.
    MissingMateCigar,
    /// An `NH` tag below one.
    NoHits(i32),
    /// A grouping feature carrying no value under the label key.
    NoLabel {
        key: String,
        contig: String,
        start: i32,
        end: i32,
    },
}

impl CountError {
    pub fn java_class(&self) -> &'static str {
        match self {
            CountError::UnpairedRead => "java.lang.IllegalStateException",
            CountError::MissingMateQuality
            | CountError::MissingMateCigar
            | CountError::NoHits(_) => "org.broadinstitute.hellbender.exceptions.GATKException",
            CountError::NoLabel { .. } => "org.broadinstitute.hellbender.exceptions.UserException",
        }
    }

    pub fn message(&self) -> String {
        match self {
            CountError::UnpairedRead => {
                "Cannot get mate information for an unpaired read".to_string()
            }
            // Two spaces after the full stop, as the reference writes it.
            CountError::MissingMateQuality => {
                "Mate quality must be included.  Consider running FixMateInformation.".to_string()
            }
            CountError::MissingMateCigar => {
                "Mate cigar must be present if using spliced reads".to_string()
            }
            CountError::NoHits(hits) => format!("nHits = {hits}, cannot be less than 1"),
            CountError::NoLabel {
                key,
                contig,
                start,
                end,
            } => format!("no geneid field {key} found in feature at {contig}:{start}-{end}"),
        }
    }
}

/// `ReadStrands`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReadStrands {
    ForwardForward,
    ForwardReverse,
    ReverseForward,
    ReverseReverse,
}

impl ReadStrands {
    fn r1_transcription_strand(self) -> bool {
        matches!(
            self,
            ReadStrands::ForwardForward | ReadStrands::ForwardReverse
        )
    }

    fn r2_transcription_strand(self) -> bool {
        matches!(
            self,
            ReadStrands::ForwardForward | ReadStrands::ReverseForward
        )
    }

    fn expect_reads_on_same_strand(self) -> bool {
        self.r1_transcription_strand() == self.r2_transcription_strand()
    }

    /// `isSense`, which calls an unstranded feature positive rather than skipping it.
    pub fn is_sense(self, read: &Read, feature: &BaseData) -> bool {
        let sense_strand = if feature.strand == Strand::None {
            Strand::Positive
        } else {
            feature.strand
        };
        let is_transcription_strand = if read.first_of_pair {
            self.r1_transcription_strand()
        } else {
            self.r2_transcription_strand()
        };
        let transcription_is_reverse = is_transcription_strand == read.reverse;
        let transcription_strand = if transcription_is_reverse {
            Strand::Negative
        } else {
            Strand::Positive
        };
        transcription_strand == sense_strand
    }
}

/// `MultiOverlapMethod`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiOverlapMethod {
    Equal,
    Proportional,
}

/// `MultiMapMethod`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultiMapMethod {
    Ignore,
    Equal,
}

/// `getMergedIntervals`, in place: sorted, then merged, with ABUTTING spans merged too.
fn merge(spans: &mut Vec<Span>) {
    spans.sort_unstable();
    spans.dedup_by(|next, merged| {
        // Within a distance of one of each other, which overlapping spans are as well.
        let one = merged.0 <= next.1 + 1 && next.0 <= merged.1 + 1;
        if one {
            merged.1 = merged.1.max(next.1);
        }
        one
    });
}

/// `inGoodPair`, which asks about the mate before it asks whether there is one.
pub fn in_good_pair(
    read: &Read,
    minimum_mapping_quality: i32,
    read_strands: ReadStrands,
) -> Result<bool, CountError> {
    if !read.paired {
        return Err(CountError::UnpairedRead);
    }
    let mut answer =
        !read.mate_unmapped && read.proper_pair && read.mate_contig == Some(read.contig);
    if answer {
        let reads_on_same_strand = read.reverse == read.mate_reverse;
        answer = read_strands.expect_reads_on_same_strand() == reads_on_same_strand;
    }
    if answer {
        let Some(mate_quality) = read.mate_quality else {
            return Err(CountError::MissingMateQuality);
        };
        answer = mate_quality >= minimum_mapping_quality;
    }
    Ok(answer)
}

/// `getAlignmentIntervals`, all of them on the read's contig: a good pair's mate is there too.
fn alignment_spans(
    read: &Read,
    unspliced: bool,
    good_pair: bool,
    spans: &mut Vec<Span>,
) -> Result<(), CountError> {
    spans.clear();
    if !unspliced {
        spans.extend_from_slice(&read.blocks);
        if good_pair {
            let mate_blocks = read.mate_blocks.as_ref();
            spans.extend_from_slice(mate_blocks.ok_or(CountError::MissingMateCigar)?);
        }
        merge(spans);
        return Ok(());
    }
    // Unspliced replaces the blocks with one interval, so an intron counts as covered.
    spans.push(if good_pair {
        let mate_start = read.mate_start.expect("a good pair has a mate");
        let start = read.start.min(mate_start);
        (start, start + read.fragment_length.abs() - 1)
    } else {
        (read.start, read.end)
    });
    Ok(())
}

/// The two counts a feature accumulates.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Coverage {
    pub sense: f64,
    pub antisense: f64,
}

/// The settings one run counts under.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    pub multi_overlap_method: MultiOverlapMethod,
    pub multi_map_method: MultiMapMethod,
    pub read_strands: ReadStrands,
    pub unspliced: bool,
    pub feature_label: FeatureLabel,
    /// `MappingQualityReadFilter.minMappingQualityScore`, before onTraversalStart touches it.
    pub minimum_mapping_quality: i32,
    /// Whether `count` applies the mapping quality filter itself. A caller that already ran the
    /// read filters, the mapping quality one among them, passes false.
    pub filter_mapping_quality: bool,
}

impl Settings {
    /// What `onTraversalStart` does to the filter: EQUAL multi-mapping drops it to zero, which
    /// changes which reads are counted as well as how they are weighted.
    pub fn effective_minimum_mapping_quality(&self) -> i32 {
        if self.multi_map_method == MultiMapMethod::Equal {
            0
        } else {
            self.minimum_mapping_quality
        }
    }
}

/// The tool's traversal: `apply` a read at a time, then the counts in feature declaration order.
pub struct Counter<'a> {
    features: &'a [GroupingFeature],
    settings: &'a Settings,
    coverages: Vec<Coverage>,
    /// Every interval a feature counts, by contig and start: where it is, the furthest end up to
    /// here, and the feature.
    index: HashMap<&'a str, Vec<(Span, i32, usize)>>,
    lists: Lists,
}

/// What counting a read fills, kept from read to read: a read meets one interval or two, and
/// asking for the memory of such short lists was most of the tool's time.
#[derive(Default)]
struct Lists {
    /// `getAlignmentIntervals`.
    spans: Vec<Span>,
    /// The intervals one of them meets, by the feature they count for.
    hits: Vec<(usize, Span)>,
    merged: Vec<Span>,
    weights: Vec<(usize, f64)>,
}

impl<'a> Counter<'a> {
    /// The label is read once per feature when the feature is registered, and a missing one is a
    /// refusal before any read is seen.
    pub fn new(
        features: &'a [GroupingFeature],
        settings: &'a Settings,
    ) -> Result<Self, CountError> {
        let mut index: HashMap<&str, Vec<(Span, i32, usize)>> = HashMap::new();
        for (number, feature) in features.iter().enumerate() {
            if settings.feature_label.value(&feature.base).is_none() {
                return Err(CountError::NoLabel {
                    key: format!("{:?}", settings.feature_label).to_uppercase(),
                    contig: feature.base.contig.clone(),
                    start: feature.base.start,
                    end: feature.base.end,
                });
            }
            for interval in &feature.overlaps {
                index.entry(&interval.contig).or_default().push((
                    (interval.start, interval.end),
                    0,
                    number,
                ));
            }
        }
        for intervals in index.values_mut() {
            intervals.sort_unstable();
            let mut furthest = i32::MIN;
            for ((_, end), reach, _) in intervals {
                furthest = furthest.max(*end);
                *reach = furthest;
            }
        }
        Ok(Counter {
            features,
            settings,
            coverages: vec![Coverage::default(); features.len()],
            index,
            lists: Lists::default(),
        })
    }

    /// `MultiOverlapMethod.getWeights` of the feature intervals that the spans of `contig` meet.
    ///
    /// The weights come in feature order rather than in the order the reference's `HashSet`
    /// happens to give them, which is safe because every consumer of this map is keyed by feature.
    fn overlap_weights(&mut self, contig: &str) {
        let Lists {
            spans,
            hits,
            merged,
            weights,
        } = &mut self.lists;
        let held = self.index.get(contig).map_or(&[][..], Vec::as_slice);
        let meet = |span: Span, hits: &mut Vec<(usize, Span)>| {
            let first = held.partition_point(|(_, reach, _)| *reach < span.0);
            let near = (held[first..].iter()).take_while(|((start, _), ..)| *start <= span.1);
            let met = near.filter(|(interval, ..)| shared(*interval, span) > 0);
            hits.extend(met.map(|(interval, _, feature)| (*feature, *interval)));
            hits.sort_unstable();
        };
        // The bases of `span` that intervals cover, each base once.
        let mut covered = |span: Span, intervals: &[(usize, Span)]| -> i32 {
            merged.clear();
            merged.extend(intervals.iter().map(|(_, interval)| *interval));
            merge(merged);
            merged.iter().map(|interval| shared(span, *interval)).sum()
        };
        hits.clear();
        weights.clear();
        match self.settings.multi_overlap_method {
            MultiOverlapMethod::Equal => {
                spans.iter().for_each(|span| meet(*span, hits));
                hits.dedup_by_key(|(feature, _)| *feature);
                let weight = 1.0 / hits.len() as f64;
                weights.extend(hits.iter().map(|(feature, _)| (*feature, weight)));
            }
            MultiOverlapMethod::Proportional => {
                merge(spans);
                let bases_on_reference: i32 =
                    spans.iter().map(|(start, end)| end - start + 1).sum();
                let mut total_covered_bases = 0;
                let mut summed = 0.0;
                for span in spans.iter() {
                    hits.clear();
                    meet(*span, hits);
                    total_covered_bases += covered(*span, hits);
                    for own in hits.chunk_by(|one, next| one.0 == next.0) {
                        let feature = own[0].0;
                        let weight = f64::from(covered(*span, own)) / f64::from(bases_on_reference);
                        match weights.iter_mut().find(|(known, _)| *known == feature) {
                            Some((_, value)) => *value += weight,
                            None => weights.push((feature, weight)),
                        }
                        summed += weight;
                    }
                }

                // The share of the read that covered nothing is added as though it were a feature.
                summed += 1.0 - f64::from(total_covered_bases) / f64::from(bases_on_reference);
                let normalization = 1.0 / summed;
                for (_, weight) in weights.iter_mut() {
                    *weight *= normalization;
                }
            }
        }
    }

    /// Whether a read is counted together with its mate, as one of a good pair, or `None` where it
    /// is not counted: the second of a good pair, which the first stands for.
    pub fn counted_with_mate(&self, read: &Read) -> Result<Option<bool>, CountError> {
        let minimum = self.settings.effective_minimum_mapping_quality();
        if self.settings.filter_mapping_quality && read.mapping_quality < minimum {
            return Ok(None);
        }
        let good_pair = in_good_pair(read, minimum, self.settings.read_strands)?;
        Ok((read.first_of_pair || !good_pair).then_some(good_pair))
    }

    /// `apply`.
    pub fn add(&mut self, read: &Read) -> Result<(), CountError> {
        let Some(good_pair) = self.counted_with_mate(read)? else {
            return Ok(());
        };
        let settings = self.settings;
        alignment_spans(read, settings.unspliced, good_pair, &mut self.lists.spans)?;
        self.overlap_weights(read.contig);
        // `MultiMapMethod.getWeights`.
        let hits = read.hits.unwrap_or(1);
        if hits < 1 {
            return Err(CountError::NoHits(hits));
        }
        if hits != 1 && settings.multi_map_method == MultiMapMethod::Ignore {
            return Ok(());
        }
        for (index, weight) in &self.lists.weights {
            let weight = weight / f64::from(hits);
            let coverage = &mut self.coverages[*index];
            if (settings.read_strands).is_sense(read, &self.features[*index].base) {
                coverage.sense += weight;
            } else {
                coverage.antisense += weight;
            }
        }
        Ok(())
    }

    pub fn finish(self) -> Vec<Coverage> {
        self.coverages
    }
}

/// [`Counter`] over reads already held.
pub fn count(
    features: &[GroupingFeature],
    reads: &[Read],
    settings: &Settings,
) -> Result<Vec<Coverage>, CountError> {
    let mut counter = Counter::new(features, settings)?;
    for read in reads {
        counter.add(read)?;
    }
    Ok(counter.finish())
}

/// `FragmentCountWriter`, including the metadata comments `onTraversalSuccess` writes first.
pub fn write_counts(
    features: &[GroupingFeature],
    coverages: &[Coverage],
    sample: &str,
    label: FeatureLabel,
    input_bams: &[String],
    annotation_file: &str,
) -> String {
    let mut out = String::new();
    for (index, bam) in input_bams.iter().enumerate() {
        out.push_str(&format!("#<METADATA>input_bam_{index}={bam}\n"));
    }
    out.push_str(&format!("#<METADATA>annotation_file={annotation_file}\n"));
    out.push_str(&format!(
        "gene_label\tcontig\tstart\tstop\tstrand\tsense_antisense\t{sample}_counts\n"
    ));
    for (feature, coverage) in features.iter().zip(coverages) {
        out.push_str(&row(feature, label, coverage.sense, true));
        if feature.base.strand != Strand::None {
            out.push_str(&row(feature, label, coverage.antisense, false));
        }
    }
    out
}

fn row(feature: &GroupingFeature, label: FeatureLabel, count: f64, sense: bool) -> String {
    let values = [
        label.value(&feature.base).unwrap_or("").to_string(),
        feature.base.contig.clone(),
        feature.base.start.to_string(),
        feature.base.end.to_string(),
        feature.base.strand.encode().to_string(),
        if sense { "sense" } else { "antisense" }.to_string(),
        // Rounded to two places, then written by a `Double.toString` whose integral branch is
        // dead: a count of one is `1.0`, never `1`.
        java_double_to_string(round_to_n_decimal_places(count, 2).expect("two places")),
    ];
    let quoted: Vec<String> = values.iter().map(|value| quote_if_needed(value)).collect();
    format!("{}\n", quoted.join("\t"))
}

// ================================================================================================
// The gff3 the features come from.
// ================================================================================================

/// `URLDecoder.decode(text, "UTF-8")`: `+` is a space and `%XX` a byte.
fn url_decode(text: &str) -> Cow<'_, str> {
    if !text.contains(['+', '%']) {
        return Cow::Borrowed(text);
    }
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'+' => {
                out.push(b' ');
                i += 1;
            }
            b'%' if i + 2 < bytes.len() => {
                match u8::from_str_radix(&text[i + 1..i + 3], 16) {
                    Ok(byte) => out.push(byte),
                    Err(_) => out.extend_from_slice(&bytes[i..i + 3]),
                }
                i += 3;
            }
            other => {
                out.push(other);
                i += 1;
            }
        }
    }
    Cow::Owned(String::from_utf8_lossy(&out).into_owned())
}

/// What `Gff3Codec` makes of one line of a gff3.
pub enum Gff3Line<'a> {
    /// A comment, or a directive that says nothing about the features.
    Other,
    /// `###`: no line after it is linked to one before it.
    Flush,
    /// The sequences, which come after the last feature.
    Fasta,
    Feature(Gff3Feature<'a>),
}

/// A feature line, its attributes left as the file has them: most are never asked for.
pub struct Gff3Feature<'a> {
    pub contig: Cow<'a, str>,
    pub source: Cow<'a, str>,
    pub kind: Cow<'a, str>,
    pub start: i32,
    pub end: i32,
    pub strand: Strand,
    attributes: &'a str,
}

impl<'a> Gff3Line<'a> {
    /// The line that is the file's `number`th, counted from one.
    pub fn read(line: &'a str, number: usize) -> Result<Self, String> {
        if line.starts_with('>') || line.starts_with("##FASTA") {
            return Ok(Gff3Line::Fasta);
        }
        if line.starts_with("###") {
            return Ok(Gff3Line::Flush);
        }
        if line.starts_with('#') || line.is_empty() {
            return Ok(Gff3Line::Other);
        }
        let given = line.split('\t').count();
        if given != 9 {
            return Err(format!(
                "Found an invalid number of columns in the given Gff3 file at line + {number} - Given: {given} Expected: 9 : {line}"
            ));
        }
        let mut columns = line.split('\t');
        let fields: [&str; 9] = std::array::from_fn(|_| columns.next().expect("nine columns"));
        let (Ok(start), Ok(end)) = (fields[3].parse(), fields[4].parse()) else {
            return Err(format!(
                "Cannot read integer value for start/end position from line {number}.  Line is: {line}"
            ));
        };
        let attributes = if fields[8] == "." { "" } else { fields[8] };
        let mut written = attributes.split(';').filter(|one| !one.is_empty());
        if !written.all(|attribute| attribute.matches('=').count() == 1) {
            return Err(format!("Attribute string {attributes} is invalid"));
        }
        Ok(Gff3Line::Feature(Gff3Feature {
            contig: url_decode(fields[0]),
            source: url_decode(fields[1]),
            kind: url_decode(fields[2]),
            start,
            end,
            strand: Strand::decode(fields[6]),
            attributes,
        }))
    }
}

impl Gff3Feature<'_> {
    /// The values under `key`, of which the last one written counts.
    fn attribute(&self, key: &str) -> Option<Vec<String>> {
        let written = self.attributes.split(';').rev();
        let mut pairs = written.filter_map(|attribute| attribute.split_once('='));
        let (_, values) = pairs.find(|(name, _)| url_decode(name.trim()) == key)?;
        let values = values.trim().split(',');
        Some(
            values
                .map(|value| url_decode(value.trim()).into_owned())
                .collect(),
        )
    }
}

/// The grouping features of a gff3 and what their descendants cover, by `Gff3Codec`'s DEEP
/// reading: a feature is linked to its parents by `ID` among the lines since the last `###`.
///
/// Only those lines are held, and of each of them the links and the little that is counted: the
/// annotation of a whole genome is more than a gigabyte of text, nearly all of it attributes.
pub struct Annotation<'a> {
    grouping: &'a [String],
    overlap: &'a [String],
    label: FeatureLabel,
    lines: usize,
    held: Vec<Held>,
    /// The held features that name each `ID` as their parent.
    children: HashMap<String, Vec<usize>>,
    found: Vec<GroupingFeature>,
}

struct Held {
    id: Option<Box<str>>,
    /// The feature itself, shrunk, if it is of a grouping type.
    grouping: Option<Box<BaseData>>,
    /// Whether it is of an overlap type.
    overlap: bool,
    contig: Rc<str>,
    span: Span,
    /// The last grouping feature it was found to descend from.
    found_for: usize,
}

impl<'a> Annotation<'a> {
    pub fn new(grouping: &'a [String], overlap: &'a [String], label: FeatureLabel) -> Self {
        Annotation {
            grouping,
            overlap,
            label,
            lines: 0,
            held: Vec::new(),
            children: HashMap::new(),
            found: Vec::new(),
        }
    }

    /// Takes the file's next line, and answers whether there is anything to read after it.
    pub fn read(&mut self, line: &str) -> Result<bool, String> {
        self.lines += 1;
        let feature = match Gff3Line::read(line, self.lines)? {
            Gff3Line::Other => return Ok(true),
            Gff3Line::Fasta => return Ok(false),
            Gff3Line::Flush => {
                self.flush();
                return Ok(true);
            }
            Gff3Line::Feature(feature) => feature,
        };
        let number = self.held.len();
        for parent in feature.attribute("Parent").unwrap_or_default() {
            let children = self.children.entry(parent).or_default();
            // One that names a parent twice is its child once.
            if children.last() != Some(&number) {
                children.push(number);
            }
        }
        // `shrinkBaseData`: only the label attribute survives.
        let label = self.label.key();
        let shrunk = || BaseData {
            contig: feature.contig.to_string(),
            source: feature.source.to_string(),
            kind: feature.kind.to_string(),
            start: feature.start,
            end: feature.end,
            strand: feature.strand,
            attributes: (feature.attribute(label).into_iter())
                .map(|values| (label.to_string(), values))
                .collect(),
        };
        let is_of = |types: &[String]| types.iter().any(|kind| *kind == feature.kind);
        let before = self.held.last().map(|last| &last.contig);
        self.held.push(Held {
            id: (feature.attribute("ID").into_iter().flatten().next()).map(String::into_boxed_str),
            grouping: is_of(self.grouping).then(|| Box::new(shrunk())),
            overlap: is_of(self.overlap),
            contig: match before {
                Some(contig) if **contig == *feature.contig => Rc::clone(contig),
                _ => Rc::from(&*feature.contig),
            },
            span: (feature.start, feature.end),
            found_for: usize::MAX,
        });
        Ok(true)
    }

    fn flush(&mut self) {
        let mut held = std::mem::take(&mut self.held);
        for index in 0..held.len() {
            let Some(base) = held[index].grouping.take() else {
                continue;
            };
            // `getDescendents`: the children and theirs, once each, never the feature itself.
            let mut family = vec![index];
            held[index].found_for = index;
            let mut overlaps = Vec::new();
            let mut at = 0;
            while at < family.len() {
                let id = held[family[at]].id.as_deref();
                let children = id.and_then(|id| self.children.get(id));
                for child in children.into_iter().flatten() {
                    let feature = &mut held[*child];
                    if feature.found_for == index {
                        continue;
                    }
                    feature.found_for = index;
                    family.push(*child);
                    if feature.overlap {
                        overlaps.push(Interval {
                            contig: Rc::clone(&feature.contig),
                            start: feature.span.0,
                            end: feature.span.1,
                        });
                    }
                }
                at += 1;
            }
            self.found.push(GroupingFeature {
                base: *base,
                overlaps,
            });
        }
        self.children.clear();
    }

    /// The grouping features, in the file's order.
    pub fn finish(mut self) -> Vec<GroupingFeature> {
        self.flush();
        self.found
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A feature is linked to those that name its `ID`, before it or after it and through every
    /// generation, but not across a `###`, and nothing is read after the sequences.
    #[test]
    fn features_are_linked_within_their_block() {
        let text = "##gff-version 3\n\
            1\t.\texon\t5\t9\t.\t+\t.\tParent=t1\n\
            1\t.\tgene\t1\t50\t.\t+\t.\tID=g%31;Name=A+B;note=x\n\
            1\t.\tmRNA\t1\t50\t.\t+\t.\tID=t1;Parent=g1\n\
            1\t.\texon\t20\t30\t.\t+\t.\tID=e;Parent=t1,g1,t1\n\
            1\t.\tCDS\t21\t29\t.\t+\t0\tParent=t1\n\
            1\t.\tgene\t60\t70\t.\t-\t.\tID=g2;Parent=g2\n\
            ###\n\
            2\t.\texon\t7\t8\t.\t-\t.\tParent=g1,g3\n\
            2\t.\tgene\t2\t8\t.\t-\t.\tID=g3;Name=C\n\
            ##FASTA\n\
            1\t.\tgene\n";
        let types = |kind: &str| vec![kind.to_string()];
        let (genes, exons) = (types("gene"), types("exon"));
        let mut annotation = Annotation::new(&genes, &exons, FeatureLabel::Name);
        for (index, line) in text.lines().enumerate() {
            let more = annotation.read(line).expect("a line of a gff3");
            assert_eq!(more, line != "##FASTA", "line {}", index + 1);
            if !more {
                break;
            }
        }
        let found = annotation.finish();
        let found: Vec<_> = (found.iter())
            .map(|gene| {
                let mut spans: Vec<Span> = (gene.overlaps.iter())
                    .map(|exon| (exon.start, exon.end))
                    .collect();
                spans.sort_unstable();
                (FeatureLabel::Name.value(&gene.base), gene.base.start, spans)
            })
            .collect();
        let expected = [
            (Some("A B"), 1, vec![(5, 9), (20, 30)]),
            (None, 60, vec![]),
            (Some("C"), 2, vec![(7, 8)]),
        ];
        assert_eq!(found, expected);
    }
}
