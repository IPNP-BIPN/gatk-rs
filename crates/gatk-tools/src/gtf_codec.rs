//! `AbstractGtfCodec` and the two codecs under it, `GencodeGtfCodec` and `EnsemblGtfCodec` (GATK
//! 4.7.0.0): a feature is a gene, made of its own line and of those that follow it up to the next
//! gene's.
//!
//! Two things look like mistakes and are GATK's own: a comment among the records loses what was
//! read of the gene around it, and a file whose last gene has neither an exon nor a second
//! transcript is refused.

use std::borrow::Cow;

use crate::main_entry::{Failure, Thrown};

/// `GencodeGtfFeature.FeatureType`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureType {
    Gene,
    Transcript,
    Selenocysteine,
    Exon,
    Cds,
    StartCodon,
    StopCodon,
    Utr,
}

/// Each type by its name, which a file may write in any case.
const FEATURE_TYPES: [(FeatureType, &str); 8] = [
    (FeatureType::Gene, "gene"),
    (FeatureType::Transcript, "transcript"),
    (FeatureType::Selenocysteine, "Selenocysteine"),
    (FeatureType::Exon, "exon"),
    (FeatureType::Cds, "CDS"),
    (FeatureType::StartCodon, "start_codon"),
    (FeatureType::StopCodon, "stop_codon"),
    (FeatureType::Utr, "UTR"),
];

/// The fields of the ninth column that a feature has a place for, in the order it writes them.
const FIELDS: [&str; 11] = [
    "gene_id",
    "transcript_id",
    "gene_type",
    "gene_status",
    "gene_name",
    "transcript_type",
    "transcript_status",
    "transcript_name",
    "exon_number",
    "exon_id",
    "level",
];

/// `UserException.MalformedFile(String)`.
fn malformed(message: &str) -> Thrown {
    Thrown {
        failure: Failure::User,
        exception: "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
        message: Some(format!("Unknown file is malformed: {message}")),
    }
}

fn illegal(message: String) -> Thrown {
    Thrown::non_user("java.lang.IllegalArgumentException", message)
}

/// Java 17's words for `call` on the variable `name`, a `feature` that is `null`.
fn null(feature: &str, call: &str, name: &str) -> Thrown {
    const PACKAGE: &str = "org.broadinstitute.hellbender.utils.codecs.gtf.Gencode";
    let call = call.replace("Gencode", PACKAGE);
    Thrown::non_user(
        "java.lang.NullPointerException",
        format!("Cannot invoke \"{PACKAGE}{feature}.{call}\" because \"{name}\" is null"),
    )
}

/// `String.trim`.
fn trim(text: &str) -> &str {
    text.trim_matches(|character| character <= ' ')
}

/// `GencodeGtfFeatureBaseData`: a line of the file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GtfLine<'a> {
    /// `featureOrderNumber`.
    order: i32,
    pub contig: &'a str,
    source: &'a str,
    pub feature_type: FeatureType,
    pub start: i32,
    pub end: i32,
    pub negative_strand: bool,
    phase: &'a str,
    /// Those of [`FIELDS`] that the line has.
    fields: [Option<Cow<'a, str>>; FIELDS.len()],
    /// The other ones by name, in the line's order.
    optional: Vec<(&'a str, Cow<'a, str>)>,
}

impl<'a> GtfLine<'a> {
    /// `splitGtfLine`, then `GencodeGtfFeature.create`.
    fn parse(line: &'a str, number: i32) -> Result<Self, Thrown> {
        let columns: Vec<&str> = line.split('\t').collect();
        let [contig, source, name, start, end, _, strand, phase, extra] = columns[..] else {
            return Err(malformed(&format!(
                "Found an invalid number of columns in the given GTF file on line {number} - \
                 Given: {} Expected: 9 : {line}",
                columns.len()
            )));
        };
        let unexpected = |value: &str| illegal(format!("Unexpected value: {value}"));
        let (feature_type, _) = FEATURE_TYPES
            .into_iter()
            .find(|(_, known)| known.eq_ignore_ascii_case(name))
            .ok_or_else(|| unexpected(name))?;
        let (Ok(start), Ok(end)) = (start.parse::<i32>(), end.parse::<i32>()) else {
            return Err(malformed(
                "Cannot read integer value for start/end position!",
            ));
        };
        if start < 1 || end < start {
            return Err(illegal(format!(
                "Invalid interval. Contig:{contig} start:{start} end:{end}"
            )));
        }
        if !["+", "-"].contains(&strand) {
            return Err(unexpected(strand));
        }
        if !["0", "1", "2", "."].contains(&phase) {
            return Err(unexpected(phase));
        }
        let mut feature = GtfLine {
            order: number,
            contig,
            source,
            feature_type,
            start,
            end,
            negative_strand: strand == "-",
            phase,
            fields: Default::default(),
            optional: Vec::new(),
        };
        for field in extra.split(';') {
            if trim(field).is_empty() {
                continue;
            }
            let Some((name, value)) = trim(field).split_once(' ') else {
                return Err(malformed(&format!(
                    "Extraneous optional field data - not in a key/value pair: {field}"
                )));
            };
            feature.set(name, trim(value))?;
        }
        Ok(feature)
    }

    fn set(&mut self, name: &'a str, value: &'a str) -> Result<(), Thrown> {
        let quoted = value.strip_prefix('"').and_then(|v| v.strip_suffix('"'));
        let bare = quoted.unwrap_or(value);
        let value = match bare.contains('"') {
            true => Cow::Owned(value.replace('"', "")),
            false => Cow::Borrowed(bare),
        };
        if value.contains(' ') {
            return Err(Thrown::user(format!(
                "Expected a key/value pair but found several values {name}/{value}"
            )));
        }
        let known = match name {
            "gene_biotype" => "gene_type",
            "transcript_biotype" => "transcript_type",
            name => name,
        };
        if known == "exon_number" && value.parse::<i32>().is_err() {
            return Err(malformed(&format!(
                "Could not convert field value into integer: {value}"
            )));
        }
        match FIELDS.iter().position(|field| *field == known) {
            Some(place) => self.fields[place] = Some(value),
            None => self.optional.push((name, value)),
        }
        Ok(())
    }

    /// The value of one of [`FIELDS`].
    pub fn field(&self, name: &str) -> Option<&str> {
        let place = FIELDS.iter().position(|field| *field == name)?;
        self.fields[place].as_deref()
    }

    /// `getOptionalField`, whose name a line may repeat.
    pub fn optional<'s>(&'s self, name: &'s str) -> impl Iterator<Item = &'s str> {
        let named = self
            .optional
            .iter()
            .filter(move |(field, _)| *field == name);
        named.map(|(_, value)| &**value)
    }

    fn contains(&self, other: &GtfLine) -> bool {
        self.contig == other.contig && self.start <= other.start && other.end <= self.end
    }

    /// `serializeToStringHelper`.
    fn text(&self) -> String {
        let named = FIELDS.iter().zip(&self.fields).filter_map(|(name, value)| {
            let bare = ["exon_number", "level"].contains(name);
            Some((*name, value.as_deref()?, bare))
        });
        let optional = self.optional.iter().map(|(name, value)| {
            let number = !value.is_empty() && value.bytes().all(|byte| byte.is_ascii_digit());
            (*name, &**value, number)
        });
        let fields: Vec<String> = named
            .chain(optional)
            .map(|(name, value, bare)| match bare {
                true => format!("{name} {value};"),
                false => format!("{name} \"{value}\";"),
            })
            .collect();
        let name = FEATURE_TYPES
            .into_iter()
            .find_map(|(known, name)| (known == self.feature_type).then_some(name));
        let strand = if self.negative_strand { '-' } else { '+' };
        let text = format!(
            "{}\t{}\t{}\t{}\t{}\t.\t{strand}\t{}\t{}",
            self.contig,
            self.source,
            name.expect("a name for every type"),
            self.start,
            self.end,
            self.phase,
            fields.join(" ")
        );
        trim(&text).to_string()
    }
}

/// `GencodeGtfExonFeature`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Exon<'a> {
    pub line: GtfLine<'a>,
    pub cds: Option<GtfLine<'a>>,
    pub start_codon: Option<GtfLine<'a>>,
    pub stop_codon: Option<GtfLine<'a>>,
}

/// `GencodeGtfTranscriptFeature`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Transcript<'a> {
    pub line: GtfLine<'a>,
    pub exons: Vec<Exon<'a>>,
    pub selenocysteines: Vec<GtfLine<'a>>,
    pub utrs: Vec<GtfLine<'a>>,
}

impl<'a> Transcript<'a> {
    /// `getAllFeatures`.
    pub fn lines(&self) -> impl Iterator<Item = &GtfLine<'a>> {
        let exons = self.exons.iter().flat_map(|exon| {
            let inside = [&exon.cds, &exon.start_codon, &exon.stop_codon];
            std::iter::once(&exon.line).chain(inside.into_iter().flatten())
        });
        std::iter::once(&self.line)
            .chain(exons)
            .chain(&self.selenocysteines)
            .chain(&self.utrs)
    }
}

/// `GencodeGtfGeneFeature`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Gene<'a> {
    pub line: GtfLine<'a>,
    /// Empty where Java's list holds one `null`: see [`Gene::transcripts`].
    transcripts: Vec<Transcript<'a>>,
}

impl<'a> Gene<'a> {
    /// The transcripts, of which a gene without any has one `null`: `call` is what the caller asks
    /// of each, and is refused there.
    pub fn transcripts(&self, call: &str) -> Result<&[Transcript<'a>], Thrown> {
        if self.transcripts.is_empty() {
            return Err(null("GtfTranscriptFeature", call, "transcript"));
        }
        Ok(&self.transcripts)
    }

    /// `toString`.
    fn text(&self) -> Result<String, Thrown> {
        let transcripts = self.transcripts("getAllFeatures()")?;
        let mut lines: Vec<&GtfLine> = transcripts.iter().flat_map(Transcript::lines).collect();
        lines.push(&self.line);
        lines.sort_by_key(|line| line.order);
        let text: Vec<String> = lines.into_iter().map(GtfLine::text).collect();
        Ok(text.join("\n"))
    }
}

/// The codec of a file, whose header it has read.
#[derive(Debug, Clone)]
pub struct GtfCodec {
    /// The version in a GENCODE file's header; `None` with `EnsemblGtfCodec`, which takes any
    /// `.gtf` the other codec does not.
    gencode: Option<i32>,
    /// How many lines the header has.
    pub header: usize,
    /// `currentLineNum`.
    line: i32,
}

impl GtfCodec {
    /// `canDecode` and `readActualHeader`, on the file at `path` that begins with `text`.
    pub fn open(path: &str, text: &str) -> Result<GtfCodec, Thrown> {
        let name = std::path::Path::new(path).file_name().unwrap_or_default();
        let header: Vec<&str> = text.lines().take_while(|l| l.starts_with("##")).collect();
        let gencode = match name.to_string_lossy().to_lowercase().starts_with("gencode") {
            true => gencode_version(&header),
            false => None,
        };
        if let Some(version) = gencode.filter(|version| *version < 19) {
            return Err(malformed(&format!(
                "GENCODE GTF Header line 1 has an out-of-date (< v19 version number ({version}): {}",
                header[0]
            )));
        }
        let codec = GtfCodec {
            gencode,
            header: 0,
            line: 0,
        };
        let header = text.lines().take_while(|line| codec.comment(line)).count();
        Ok(GtfCodec {
            header,
            line: header as i32 + 1,
            ..codec
        })
    }

    fn comment(&self, line: &str) -> bool {
        line.starts_with("##") || self.gencode.is_none() && line.starts_with("#!")
    }

    /// The genes of `lines`, to their end or the first refusal.
    pub fn genes<'c, 'a, I: Iterator<Item = &'a str>>(&'c mut self, lines: I) -> Genes<'c, 'a, I> {
        Genes {
            codec: self,
            lines,
            open: Open::default(),
        }
    }

    /// `validateFeature`.
    fn checked<'a>(&self, gene: Gene<'a>) -> Result<Gene<'a>, Thrown> {
        let has = |names: [&str; 3]| names.iter().all(|name| gene.line.field(name).is_some());
        let valid = has(["gene_id", "gene_type", "gene_name"])
            && self.gencode.is_none_or(|version| {
                (version >= 26 || has(["gene_id", "gene_status", "transcript_status"]))
                    && (version >= 21
                        || has(["transcript_id", "transcript_type", "transcript_name"]))
                    && ["ENSEMBL", "HAVANA"].contains(&gene.line.source)
            });
        if !valid {
            let text = gene.text()?;
            return Err(malformed(&format!("Decoded feature is not valid: {text}")));
        }
        Ok(gene)
    }
}

/// The version in `header` where it is the five lines of a GENCODE file.
fn gencode_version(header: &[&str]) -> Option<i32> {
    let starts = [
        "##description:",
        "##provider: GENCODE",
        "##contact: gencode",
        "##format: gtf",
        "##date:",
    ];
    let same = header.len() == starts.len()
        && (header.iter().zip(starts)).all(|(line, start)| line.starts_with(start));
    let version = header.first()?.split("version ").skip(1).find_map(|rest| {
        let end = rest.find(|digit: char| !digit.is_ascii_digit());
        Some(&rest[..end.unwrap_or(rest.len())]).filter(|digits| !digits.is_empty())
    })?;
    version.parse().ok().filter(|_| same)
}

/// What `decode` has read of a gene.
#[derive(Default)]
struct Open<'a> {
    gene: Option<GtfLine<'a>>,
    transcripts: Vec<Transcript<'a>>,
    transcript: Option<GtfLine<'a>>,
    exons: Vec<GtfLine<'a>>,
    leaves: Vec<GtfLine<'a>>,
    /// `needToFlushRecords`.
    flush: bool,
}

/// What Java calls `call` on, which is `null` before the first transcript.
fn called<'t, 'a>(
    transcript: &'t mut Option<Transcript<'a>>,
    call: &str,
) -> Result<&'t mut Transcript<'a>, Thrown> {
    let missing = || null("GtfTranscriptFeature", call, "transcript");
    transcript.as_mut().ok_or_else(missing)
}

impl<'a> Open<'a> {
    /// `aggregateRecordsIntoGeneFeature`: the open transcript with what each of its exons contains.
    fn aggregate(&mut self) -> Result<(), Thrown> {
        let mut transcript = self.transcript.take().map(|line| Transcript {
            line,
            exons: Vec::new(),
            selenocysteines: Vec::new(),
            utrs: Vec::new(),
        });
        for line in std::mem::take(&mut self.exons) {
            let mut exon = Exon {
                line,
                cds: None,
                start_codon: None,
                stop_codon: None,
            };
            for leaf in std::mem::take(&mut self.leaves) {
                if !exon.line.contains(&leaf) {
                    self.leaves.push(leaf);
                    continue;
                }
                let place = match leaf.feature_type {
                    FeatureType::Cds => &mut exon.cds,
                    FeatureType::StartCodon => &mut exon.start_codon,
                    FeatureType::StopCodon => &mut exon.stop_codon,
                    FeatureType::Selenocysteine => {
                        let call = "addSelenocysteine(GencodeGtfSelenocysteineFeature)";
                        called(&mut transcript, call)?.selenocysteines.push(leaf);
                        continue;
                    }
                    FeatureType::Utr => {
                        let call = "addUtr(GencodeGtfUTRFeature)";
                        called(&mut transcript, call)?.utrs.push(leaf);
                        continue;
                    }
                    FeatureType::Gene | FeatureType::Transcript | FeatureType::Exon => {
                        unreachable!("{leaf:?} is kept elsewhere")
                    }
                };
                if place.replace(leaf).is_some() {
                    let message = "Attempting to set cds, but it already contains a value!";
                    return Err(illegal(message.to_string()));
                }
            }
            let call = "addExon(GencodeGtfExonFeature)";
            called(&mut transcript, call)?.exons.push(exon);
        }
        if self.gene.is_none() {
            let call = "addTranscript(GencodeGtfTranscriptFeature)";
            return Err(null("GtfGeneFeature", call, "gene"));
        }
        self.leaves.clear();
        self.transcripts.extend(transcript);
        Ok(())
    }
}

/// The genes a codec reads in lines of its file.
pub struct Genes<'c, 'a, I> {
    codec: &'c mut GtfCodec,
    lines: I,
    open: Open<'a>,
}

impl<'a, I> Genes<'_, 'a, I> {
    /// One turn of `decode`'s loop: the gene that `line` ends.
    fn read(&mut self, line: &'a str) -> Result<Option<Gene<'a>>, Thrown> {
        if self.codec.comment(line) {
            self.open = Open::default();
            return Ok(None);
        }
        let feature = GtfLine::parse(line, self.codec.line)?;
        let mut ended = None;
        if feature.feature_type == FeatureType::Gene && self.open.gene.is_some() {
            let open = std::mem::take(&mut self.open);
            ended = Some(self.close(open)?);
        }
        let open = &mut self.open;
        open.flush = feature.feature_type == FeatureType::Transcript && open.transcript.is_some();
        if open.flush {
            open.aggregate()?;
        }
        match feature.feature_type {
            FeatureType::Gene => open.gene = Some(feature),
            FeatureType::Transcript => open.transcript = Some(feature),
            FeatureType::Exon => open.exons.push(feature),
            _ => open.leaves.push(feature),
        }
        self.codec.line += 1;
        Ok(ended)
    }

    /// The gene of `open` with the last of its transcripts.
    fn close(&self, mut open: Open<'a>) -> Result<Gene<'a>, Thrown> {
        open.aggregate()?;
        let line = open.gene.expect("a gene to aggregate into");
        self.codec.checked(Gene {
            line,
            transcripts: open.transcripts,
        })
    }

    /// `decode` past its loop.
    fn end(&mut self) -> Result<Option<Gene<'a>>, Thrown> {
        let open = std::mem::take(&mut self.open);
        let (exons, leaves) = (open.exons.len(), open.leaves.len());
        if open.gene.is_some() && (open.flush || exons + leaves > 0) {
            return self.close(open).map(Some);
        }
        if exons + leaves > 0 {
            return Err(Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException",
                format!(
                    "Aggregated data left over after parsing complete: Exons: {exons} ; \
                     LeafFeatures: {leaves}"
                ),
            ));
        }
        if open.gene.is_some() || open.transcript.is_some() {
            return Err(malformed("Decoded feature is not valid: null"));
        }
        Ok(None)
    }
}

impl<'a, I: Iterator<Item = &'a str>> Iterator for Genes<'_, 'a, I> {
    type Item = Result<Gene<'a>, Thrown>;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(line) = self.lines.next() {
            let ended = self.read(line).transpose();
            if ended.is_some() {
                return ended;
            }
        }
        self.end().transpose()
    }
}
