//! The text codecs of the five SV evidence files, a record at a time: `DiscordantPairEvidenceCodec`
//! (`.pe.txt`), `SplitReadEvidenceCodec` (`.sr.txt`), `SiteDepthCodec` (`.sd.txt`),
//! `BafEvidenceCodec` (`.baf.txt`) and `DepthEvidenceCodec` (`.rd.txt`), with the sink each writes
//! through and the sort-merger `PrintSVEvidence` puts in front of it.
//!
//! The behaviour of a merger that refuses, and what the file then holds, were read off GATK 4.7.0.0
//! run on small files.

use std::collections::HashSet;
use std::fmt;
use std::io::Write;

use gatk_engine::multi_feature_walker::Placed;
use htsjdk_bam::header::SequenceRecord;
use htsjdk_tribble::tabix::{TabixFormat, ZERO_BASED};

use crate::collect_sv_evidence::SinkError;
use crate::condense_depth_evidence::DepthEvidence;
use crate::feature_output_stream::BlockCompressedFeatures;
use crate::print_sv_evidence::{self as print, PrintError};
use crate::site_depth_to_baf::format_baf;

/// Which of the five codecs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Pair,
    Split,
    Site,
    Baf,
    Depth,
}

impl Kind {
    /// The codec whose `getFeatureType()` has this simple name.
    pub fn of(feature_type: &str) -> Option<Kind> {
        Some(match feature_type {
            "DiscordantPairEvidence" => Kind::Pair,
            "SplitReadEvidence" => Kind::Split,
            "SiteDepth" => Kind::Site,
            "BafEvidence" => Kind::Baf,
            "DepthEvidence" => Kind::Depth,
            _ => return None,
        })
    }

    fn tabix(self) -> TabixFormat {
        match self {
            Kind::Depth => TabixFormat::new(ZERO_BASED, 1, 2, 3, b'#', 1),
            _ => TabixFormat::new(ZERO_BASED, 1, 2, 2, b'#', 0),
        }
    }
}

/// One record, at the one-based position its feature class holds.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    /// Empty for depth evidence, whose samples are its header's.
    pub sample: String,
    pub detail: Detail,
}

/// What each feature class holds beside its place and its sample.
#[derive(Debug, Clone, PartialEq)]
pub enum Detail {
    Pair {
        strand: bool,
        mate_contig: String,
        mate_start: i32,
        mate_strand: bool,
    },
    Split {
        right: bool,
        count: i32,
    },
    Site([i32; 4]),
    Baf(f64),
    Depth(Vec<i32>),
}

impl Placed for Record {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.start
    }
    fn end(&self) -> i32 {
        self.end
    }
}

impl From<DepthEvidence> for Record {
    fn from(depth: DepthEvidence) -> Self {
        Record {
            contig: depth.contig,
            start: depth.start,
            end: depth.end,
            sample: String::new(),
            detail: Detail::Depth(depth.counts),
        }
    }
}

/// `Integer.parseUnsignedInt`.
fn unsigned(field: &str) -> Result<i32, String> {
    field
        .parse::<u32>()
        .map(|value| value as i32)
        .map_err(|_| format!("For input string: \"{field}\""))
}

/// The codec's `decode`; `None` for a line it skips.
pub fn decode(kind: Kind, line: &str) -> Result<Option<Record>, String> {
    if kind == Kind::Depth && line.starts_with("#Chr") {
        return Ok(None);
    }
    let mut columns = line.split('\t');
    let miscounted = || format!("Invalid number of columns: {}", line.split('\t').count());
    let mut next = || columns.next().ok_or_else(miscounted);
    let contig = next()?.to_string();
    let start = unsigned(next()?)?.wrapping_add(1);
    let mut end = start;
    let (sample, detail) = match kind {
        Kind::Pair => {
            let strand = next()? == "+";
            let mate_contig = next()?.to_string();
            let mate_start = unsigned(next()?)?.wrapping_add(1);
            let mate_strand = next()? == "+";
            (
                next()?.to_string(),
                Detail::Pair {
                    strand,
                    mate_contig,
                    mate_start,
                    mate_strand,
                },
            )
        }
        Kind::Split => {
            let right = match next()? {
                "right" => true,
                "left" => false,
                other => return Err(format!("Invalid direction: {other}")),
            };
            let count = unsigned(next()?)?;
            (next()?.to_string(), Detail::Split { right, count })
        }
        Kind::Site => {
            let sample = next()?.to_string();
            let mut counts = [0; 4];
            for count in &mut counts {
                *count = unsigned(next()?)?;
            }
            (sample, Detail::Site(counts))
        }
        Kind::Baf => {
            let field = next()?;
            let value = crate::variant_recalibrator_model::java_parse_double(field)
                .ok_or_else(|| format!("{field:?} is not a double"))?;
            (next()?.to_string(), Detail::Baf(value))
        }
        Kind::Depth => {
            end = unsigned(next()?)?;
            let counts = columns.by_ref().map(unsigned).collect::<Result<_, _>>()?;
            (String::new(), Detail::Depth(counts))
        }
    };
    if columns.next().is_some() {
        return Err(miscounted());
    }
    Ok(Some(Record {
        contig,
        start,
        end,
        sample,
        detail,
    }))
}

impl Record {
    /// `None` for a record of another class.
    pub fn into_depth(self) -> Option<DepthEvidence> {
        let Detail::Depth(counts) = self.detail else {
            return None;
        };
        Some(DepthEvidence {
            contig: self.contig,
            start: self.start,
            end: self.end,
            counts,
        })
    }

    /// The codec's `encode`, onto the end of `out`.
    pub fn encode(&self, out: &mut String) {
        use fmt::Write as _;
        let strand = |plus: bool| if plus { '+' } else { '-' };
        let (contig, start, sample) = (&self.contig, self.start.wrapping_sub(1), &self.sample);
        // A `String` never refuses a write.
        let _ = match &self.detail {
            Detail::Pair {
                strand: own,
                mate_contig,
                mate_start,
                mate_strand,
            } => write!(
                out,
                "{contig}\t{start}\t{}\t{mate_contig}\t{}\t{}\t{sample}",
                strand(*own),
                mate_start.wrapping_sub(1),
                strand(*mate_strand)
            ),
            Detail::Split { right, count } => write!(
                out,
                "{contig}\t{start}\t{}\t{count}\t{sample}",
                if *right { "right" } else { "left" }
            ),
            Detail::Site([a, c, g, t]) => {
                write!(out, "{contig}\t{start}\t{sample}\t{a}\t{c}\t{g}\t{t}")
            }
            Detail::Baf(value) => {
                write!(out, "{contig}\t{start}\t{}\t{sample}", format_baf(*value))
            }
            Detail::Depth(counts) => write!(out, "{contig}\t{start}\t{}", self.end)
                .and_then(|()| counts.iter().try_for_each(|count| write!(out, "\t{count}"))),
        };
    }
}

/// The feature class's `toString()`.
impl fmt::Display for Record {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (contig, start, sample) = (&self.contig, self.start, &self.sample);
        match &self.detail {
            Detail::Pair {
                strand,
                mate_contig,
                mate_start,
                mate_strand,
            } => write!(
                f,
                "{contig}\t{start}\t{mate_start}\t{sample}\t{mate_contig}\t{strand}\t{mate_strand}"
            ),
            Detail::Split { right, count } => {
                write!(f, "{contig}\t{start}\t{sample}\t{count}\t{right}")
            }
            Detail::Site([a, c, g, t]) => write!(f, "{sample}@{contig}:{start}[{a},{c},{g},{t}]"),
            Detail::Baf(value) => write!(
                f,
                "{contig}\t{start}\t{sample}\t{}",
                gatk_engine::tsv_table::java_double_to_string(*value)
            ),
            Detail::Depth(counts) => {
                write!(f, "{contig}\t{start}\t{}", self.end)?;
                counts.iter().try_for_each(|count| write!(f, "\t{count}"))
            }
        }
    }
}

/// `FeatureOutputStream` over one codec: plain text, or block-compressed text and its tabix index.
pub enum Sink<W: Write> {
    Text(W),
    BlockCompressed(Box<BlockCompressedFeatures<W>>),
}

impl<W: Write> Sink<W> {
    /// The codec's `makeSink`, `samples` being the depth codec's column line.
    pub fn new(
        kind: Kind,
        mut out: W,
        block_compressed: bool,
        samples: &[String],
        dictionary: &[SequenceRecord],
        level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> std::io::Result<Self> {
        let header = (kind == Kind::Depth).then(|| {
            samples
                .iter()
                .fold("#Chr\tStart\tEnd".to_string(), |line, sample| {
                    line + "\t" + sample
                })
        });
        if block_compressed {
            let mut out =
                BlockCompressedFeatures::new(out, kind.tabix(), dictionary, level, deflater);
            if let Some(header) = header {
                out.write_header(&header)?;
            }
            return Ok(Sink::BlockCompressed(Box::new(out)));
        }
        if let Some(header) = header {
            writeln!(out, "{header}")?;
        }
        Ok(Sink::Text(out))
    }

    /// `line` is a buffer kept from one record to the next.
    pub fn write(&mut self, record: &Record, line: &mut String) -> Result<(), SinkError> {
        line.clear();
        record.encode(line);
        match self {
            Sink::Text(out) => {
                line.push('\n');
                Ok(out.write_all(line.as_bytes())?)
            }
            Sink::BlockCompressed(out) => out
                .write(&record.contig, record.start, record.end, line)
                .map_err(SinkError::Block),
        }
    }

    /// `close`: the `.tbi` bytes of a block-compressed file.
    pub fn finish(
        self,
        index_level: u32,
        deflater: htsjdk_bgzf::Deflater,
    ) -> Result<Option<Vec<u8>>, SinkError> {
        match self {
            Sink::Text(mut out) => {
                out.flush()?;
                Ok(None)
            }
            Sink::BlockCompressed(out) => {
                let (mut out, index) = out
                    .finish(index_level, deflater)
                    .map_err(SinkError::Block)?;
                out.flush()?;
                Ok(Some(index))
            }
        }
    }
}

/// What stops a [`SortMerger`].
#[derive(Debug)]
pub enum MergeError {
    /// Its `complain`, a `UserException`.
    User(String),
    /// `IntervalUtils.compareLocatables` over a contig the dictionary lacks.
    NotInDictionary,
    /// What it writes to refused, and holds why.
    Sink,
}

impl From<PrintError> for MergeError {
    fn from(error: PrintError) -> Self {
        MergeError::User(error.message())
    }
}

/// The codec's `makeSortMerger`: the records of one place held until the next, then written in
/// their class's order, or as one record for depth evidence. Pairs have none and go straight out.
/// `contigs` is the dictionary's; the records come in its order, as the walk hands them over.
pub struct SortMerger<'a> {
    kind: Kind,
    contigs: HashSet<&'a str>,
    held: Vec<Record>,
}

impl<'a> SortMerger<'a> {
    pub fn new(kind: Kind, contigs: impl IntoIterator<Item = &'a str>) -> Self {
        SortMerger {
            kind,
            contigs: contigs.into_iter().collect(),
            held: Vec::new(),
        }
    }

    pub fn write(
        &mut self,
        record: Record,
        out: &mut impl FnMut(Record) -> Result<(), MergeError>,
    ) -> Result<(), MergeError> {
        if self.kind == Kind::Pair {
            return out(record);
        }
        if let Some(held) = self.held.first_mut() {
            let known = |contig: &str| self.contigs.contains(contig);
            if !known(&held.contig) || !known(&record.contig) {
                return Err(MergeError::NotInDictionary);
            }
            if held.contig != record.contig || held.start != record.start || held.end != record.end
            {
                self.resolve(out)?;
            } else if let (Detail::Depth(held), Detail::Depth(counts)) =
                (&mut held.detail, &record.detail)
            {
                return Ok(print::merge_counts(held, counts, &record)?);
            }
        }
        self.held.push(record);
        Ok(())
    }

    /// `resolveSameLocusFeatures`, and `close`'s last call of it.
    pub fn resolve(
        &mut self,
        out: &mut impl FnMut(Record) -> Result<(), MergeError>,
    ) -> Result<(), MergeError> {
        let right = |record: &Record| matches!(record.detail, Detail::Split { right: true, .. });
        self.held
            .sort_by(|a, b| (&a.sample, right(a)).cmp(&(&b.sample, right(b))));
        let mut held = self.held.drain(..).peekable();
        while let Some(record) = held.next() {
            if let Some(next) = held.peek() {
                if (&record.sample, right(&record)) == (&next.sample, right(next)) {
                    let (class, side) = match next.detail {
                        Detail::Split { right: true, .. } => ("SplitReadEvidence", " right"),
                        Detail::Split { right: false, .. } => ("SplitReadEvidence", " left"),
                        Detail::Site(_) => ("SiteDepth", ""),
                        _ => ("BafEvidence", ""),
                    };
                    return Err(MergeError::User(format!(
                        "Two instances of {class} for sample {} at {}:{}{side}",
                        next.sample, next.contig, next.start
                    )));
                }
            }
            out(record)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn records(kind: Kind, text: &str) -> Vec<Record> {
        text.lines()
            .filter_map(|line| decode(kind, line).expect("a record"))
            .collect()
    }

    /// The records through the sort-merger: what it writes, and how it ends.
    fn merged(kind: Kind, contig: &str, records: Vec<Record>) -> (String, Result<(), MergeError>) {
        let mut merger = SortMerger::new(kind, [contig]);
        let mut out = String::new();
        let mut write = |record: Record| {
            record.encode(&mut out);
            out.push('\n');
            Ok(())
        };
        let mut outcome = Ok(());
        for record in records {
            outcome = outcome.and_then(|()| merger.write(record, &mut write));
        }
        let outcome = outcome.and_then(|()| merger.resolve(&mut write));
        (out, outcome)
    }

    #[test]
    fn each_codec_round_trips_its_line() {
        for (kind, line) in [
            (Kind::Pair, "chr22\t30500010\t+\tchr22\t30500400\t-\tNA1"),
            (Kind::Split, "chr22\t30500010\tright\t3\tNA1"),
            (Kind::Baf, "chr22\t30500010\t.50\tNA1"),
        ] {
            let mut out = String::new();
            records(kind, line)[0].encode(&mut out);
            assert_eq!(out, line);
        }
    }

    #[test]
    fn a_wrong_column_count_and_a_bad_direction_are_refused() {
        assert_eq!(
            decode(Kind::Split, "chr22\t1\tleft\t3"),
            Err("Invalid number of columns: 4".to_string())
        );
        assert_eq!(
            decode(Kind::Split, "chr22\t1\tup\t3\tNA1"),
            Err("Invalid direction: up".to_string())
        );
    }

    #[test]
    fn one_locus_is_ordered_by_sample_then_direction_and_ties_refused() {
        let split = |sample: &str, right: bool| Record {
            contig: "chr1".to_string(),
            start: 5,
            end: 5,
            sample: sample.to_string(),
            detail: Detail::Split { right, count: 1 },
        };
        let (out, outcome) = merged(
            Kind::Split,
            "chr1",
            vec![split("b", false), split("a", true), split("a", false)],
        );
        outcome.expect("no tie");
        assert_eq!(
            out,
            "chr1\t4\tleft\t1\ta\nchr1\t4\tright\t1\ta\nchr1\t4\tleft\t1\tb\n"
        );
        let (written, outcome) = merged(
            Kind::Split,
            "chr1",
            vec![split("a", true), split("a", true)],
        );
        assert!(written.is_empty());
        assert!(matches!(
            outcome,
            Err(MergeError::User(message))
                if message == "Two instances of SplitReadEvidence for sample a at chr1:5 right"
        ));
    }

    /// Every line is GATK 4.7.0.0's: the text PrintSVEvidence writes for it, and what
    /// ExampleMultiFeatureWalker prints.
    #[test]
    fn each_codec_writes_and_prints_what_gatk_does() {
        for (kind, line, written, printed) in [
            (
                Kind::Pair,
                "chr20\t10\t-\tchr20\t400\t+\tA",
                "chr20\t10\t-\tchr20\t400\t+\tA",
                "chr20\t11\t401\tA\tchr20\tfalse\ttrue",
            ),
            (
                Kind::Split,
                "chr20\t10\tright\t03\tA",
                "chr20\t10\tright\t3\tA",
                "chr20\t11\tA\t3\ttrue",
            ),
            (
                Kind::Site,
                "chr20\t10\tA\t1\t2\t3\t4",
                "chr20\t10\tA\t1\t2\t3\t4",
                "A@chr20:11[1,2,3,4]",
            ),
            (
                Kind::Baf,
                "chr20\t10\t0.5\tA",
                "chr20\t10\t.50\tA",
                "chr20\t11\tA\t0.5",
            ),
            (
                Kind::Depth,
                "chr20\t0\t100\t5",
                "chr20\t0\t100\t5",
                "chr20\t1\t100\t5",
            ),
        ] {
            let record = decode(kind, line).unwrap().unwrap();
            let mut out = String::new();
            record.encode(&mut out);
            assert_eq!(
                (out.as_str(), record.to_string().as_str()),
                (written, printed)
            );
        }
        assert_eq!(decode(Kind::Depth, "#Chr\tStart\tEnd\tS").unwrap(), None);
        assert!(decode(Kind::Split, "chr20\t10\tup\t3\tA").is_err());
        assert!(decode(Kind::Baf, "chr20\t10\t0.5\tA\tB").is_err());
    }

    /// PrintSVEvidence over `.sr.txt` files at the same places, the second of which it refuses
    /// having written the records before it.
    #[test]
    fn one_place_is_written_in_sample_order_and_a_repeat_is_refused() {
        let run = |text: &str| merged(Kind::Split, "chr20", records(Kind::Split, text));
        let (out, outcome) = run("chr20\t10\tleft\t4\tB\nchr20\t10\tright\t3\tA\n\
                                  chr20\t10\tleft\t3\tA\nchr20\t50\tleft\t1\tA\n");
        outcome.expect("no repeat");
        assert_eq!(
            out,
            "chr20\t10\tleft\t3\tA\nchr20\t10\tright\t3\tA\nchr20\t10\tleft\t4\tB\n\
             chr20\t50\tleft\t1\tA\n"
        );
        let (out, outcome) =
            run("chr20\t10\tright\t2\tB\nchr20\t60\tleft\t2\tB\nchr20\t60\tleft\t2\tB\n");
        assert_eq!(out, "chr20\t10\tright\t2\tB\n");
        assert!(matches!(
            outcome,
            Err(MergeError::User(message))
                if message == "Two instances of SplitReadEvidence for sample B at chr20:61 left"
        ));
    }
}
