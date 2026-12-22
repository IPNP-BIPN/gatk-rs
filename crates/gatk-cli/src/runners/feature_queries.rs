//! `FeatureDataSource` as a walker asks it where the features of a `FeatureInput<Feature>` are:
//! through the codec that claims the file and through its index, a stretch of the genome at a time.
//! What the codec refuses is refused when a query reads it, and not before.

use super::*;
use crate::vcf_stream::{Body, Failure, LineReader, Records, LOOKAHEAD};
use gatk_tools::base_recalibrator::KnownSites;
use gatk_tools::sv_feature_codecs::has_block_compressed_extension;
use gatk_tools::variant_filtration::Mask;
use htsjdk_tribble::index::{self, TribbleIndex};
use htsjdk_tribble::tabix_reader::{TabixReadError, TabixReader};
use htsjdk_tribble::{bed, interval_list};
use htsjdk_vcf::reader::VcfFile;
use htsjdk_vcf::variant::VariantContext;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};

const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";

/// A codec, with what the file's header gives it.
enum Codec {
    Vcf(Box<VcfFile>),
    Bed,
    IntervalList(SamHeader),
    Table,
    Gff3,
    /// Another of GATK's, of a file without an index, which the first query refuses unread.
    Unindexed,
}

/// Why a codec refuses a line: the class and the message of what it throws, and the line.
struct Unread(&'static str, String, String);

/// Where a feature is, with the record a VCF's is.
type Place = (String, i32, i32, Option<VariantContext>);
/// Where a feature is, or why its line does not say.
type Found = Result<Place, Unread>;

enum Index {
    Text(TribbleIndex, File),
    BlockCompressed(Box<TabixReader<BufReader<File>>>),
    /// A BCF's features are all in [`FeatureQueries::found`].
    // shortcut: a BCF is read whole; read it by its index's blocks when one is too large for that.
    Bcf,
    /// An empty `.tbi`, which htsjdk reads as an index of no contig.
    Unnamed,
}

pub(super) struct FeatureQueries {
    path: String,
    codec: Codec,
    /// The lines a VCF's codec has read, which its refusals count: the header's, and each line as
    /// often as a query decoded it.
    lines: usize,
    /// `None` for a file without one, which the first query refuses and nothing before it: with a
    /// `-L` that holds no record, GATK takes an unindexed BED (measured).
    index: Option<Index>,
    /// How far past its end a query reads, for the next ones.
    pub(super) lookahead: i32,
    /// The last query the file was read for, which answers those inside it.
    cached: Option<(String, i32, i32)>,
    /// The records of that query, or every one of a BCF that [`Self::records`] was asked for.
    records: VecDeque<VariantContext>,
    /// The features read since [`Self::mask`], and where the last query's begin.
    found: Vec<(String, i32, i32)>,
    last: usize,
}

impl FeatureQueries {
    /// The file opened, its header read, as `FeatureManager` opens each feature input of a variant
    /// walker at startup.
    pub(super) fn open(path: &str) -> Result<Self, Thrown> {
        let refused = || {
            Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("Error initializing feature reader for path {path}"),
            )
        };
        feature_file_refusal(path)?;
        let open = || File::open(path).map_err(|_| refused());
        let compressed = has_block_compressed_extension(path);
        let file = BufReader::new(open()?);
        let mut lines = if compressed {
            let text = htsjdk_bgzf::read::BgzfReader::new(file);
            LineReader::new(Box::new(BufReader::new(text)), true)
        } else {
            LineReader::new(Box::new(file), false)
        };
        let mut magic = [0; 4];
        if open()?.read_exact(&mut magic).is_ok() && &magic == b"BCF\x02" {
            return Self::bcf(path);
        }
        let claimed = gatk_tools::feature_codec::codec_for(path);
        let mut read = 0;
        let codec = if claimed == Some(gatk_tools::feature_codec::Codec::Vcf) {
            let header;
            (header, read) = lines.read_header().map_err(|_| refused())?;
            Codec::Vcf(Box::new(
                htsjdk_vcf::reader::read_vcf(&header).map_err(|_| refused())?,
            ))
        } else if claimed == Some(gatk_tools::feature_codec::Codec::Bed) {
            (lines.next_line(&mut String::new())).map_err(|_| refused())?;
            Codec::Bed
        } else if interval_list::can_decode(path) {
            let (mut header, mut line) = (String::new(), String::new());
            while lines.next_line(&mut line).map_err(|_| refused())? && line.starts_with('@') {
                header.push_str(&line);
                header.push('\n');
            }
            Codec::IntervalList(htsjdk_bam::reader::parse_header_text(&header))
        } else if path.to_lowercase().ends_with(".table") {
            if !has_table_header(&mut lines).map_err(|_| refused())? {
                return Err(refused());
            }
            Codec::Table
        } else if is_gff3(path, &mut lines) {
            // `AbstractFeatureReader` reads block compressed files for line codecs alone.
            if compressed {
                return Err(refused());
            }
            Codec::Gff3
        } else if has_unread_format(path) && !has_feature_index(path) {
            Codec::Unindexed
        } else if has_unread_format(path) {
            return Err(Thrown::non_user(
                PORT_LIMITATION,
                format!(
                    "{path} is in a format GATK reads and this port does not read here: only VCF, \
                     BCF, BED, interval_list, table and GFF3. This message is the port's own and \
                     not GATK's."
                ),
            ));
        } else {
            let path = java_absolute_path(path);
            return Err(Thrown::user(
                index_feature_file::Refusal::NoSuitableCodecs { path }.message(),
            ));
        };
        let index_path = index_feature_file::default_output(path);
        let index = match std::fs::read(&index_path) {
            Err(_) => None,
            Ok(bytes) if compressed && bytes.is_empty() => Some(Index::Unnamed),
            Ok(bytes) if compressed => {
                let text = htsjdk_bgzf::read::BgzfReader::new(BufReader::new(open()?));
                let reader = TabixReader::new(text, &bytes).map_err(|error| match error {
                    // The one refusal GATK does not wrap: no `TribbleException`.
                    TabixReadError::Io(error) if breaks_off(&error) => Thrown::non_user(
                        "htsjdk.samtools.FileTruncatedException",
                        format!("Premature end of file: {}", java_absolute_path(&index_path)),
                    ),
                    _ => refused(),
                })?;
                Some(Index::BlockCompressed(Box::new(reader)))
            }
            Ok(bytes) => {
                let index = TribbleIndex::read(&bytes).map_err(|_| unread_index(&bytes))?;
                Some(Index::Text(index, open()?))
            }
        };
        Ok(FeatureQueries {
            lines: read,
            ..Self::new(path, codec, index, Vec::new())
        })
    }

    fn new(path: &str, codec: Codec, index: Option<Index>, found: Vec<(String, i32, i32)>) -> Self {
        FeatureQueries {
            path: path.to_string(),
            codec,
            lines: 0,
            index,
            lookahead: LOOKAHEAD as i32,
            cached: None,
            records: VecDeque::new(),
            found,
            last: 0,
        }
    }

    /// The same file for a read or a locus walker, or a Spark tool: `ReadWalker
    /// .FEATURE_CACHE_LOOKAHEAD` and `FeatureDataSource.DEFAULT_QUERY_LOOKAHEAD_BASES`.
    pub(super) fn for_reads(mut self) -> Self {
        self.lookahead = 1000;
        self
    }

    fn bcf(path: &str) -> Result<Self, Thrown> {
        let (file, sites) = Self::bcf_sites(path)?;
        let locus = |site: VariantContext| (site.contig, site.start as i32, site.stop as i32);
        let index = has_feature_index(path).then_some(Index::Bcf);
        let found = sites.into_iter().map(locus).collect();
        Ok(Self::new(path, Codec::Vcf(Box::new(file)), index, found))
    }

    /// The header and the records of a BCF.
    fn bcf_sites(path: &str) -> Result<(VcfFile, VecDeque<VariantContext>), Thrown> {
        let text = crate::bcf::read_as_text(path)?;
        let end = crate::vcf_stream::header_end(&text).unwrap_or(text.len());
        let file = parsed_vcf(path, &text[..end])?;
        let mut sites = VecDeque::new();
        for record in Records::new(Body::Text(text[end..].lines()), &file, 0).sites() {
            match record {
                Ok(site) => sites.push_back(site),
                Err(Failure::Record(error)) => {
                    let place = place_after(None);
                    let (class, message) = (error.class(), error.message());
                    return Err(unread_line(Some(path), "", class, message, &place));
                }
                Err(Failure::Read(_)) => unreachable!("a text is read"),
            }
        }
        Ok((file, sites))
    }

    /// A VCF's header.
    pub(super) fn vcf(&self) -> Option<&VcfFile> {
        match &self.codec {
            Codec::Vcf(file) => Some(file),
            _ => None,
        }
    }

    /// `FeatureDataSource.getSequenceDictionary`, none or one: the contigs of a VCF's header, else
    /// those of the index.
    pub(super) fn dictionary(&self) -> Vec<Vec<htsjdk_bam::header::SequenceRecord>> {
        let lines = match &self.codec {
            Codec::Vcf(file) => &file.header.lines[..],
            _ => &[],
        };
        let mut dictionary = Vec::new();
        push_supporting_dictionary(&mut dictionary, lines, &self.path);
        dictionary
    }

    /// `queryAndPrefetch(contig:start-end)`: whatever overlaps it is in the next [`Self::mask`].
    pub(super) fn query(&mut self, contig: &str, start: i32, end: i32) -> Result<(), Thrown> {
        if let Some((cached, from, to)) = &mut self.cached {
            if cached == contig && *from <= start && end <= *to {
                *from = start;
                return Ok(());
            }
        }
        let path = &self.path;
        let end = end.saturating_add(self.lookahead);
        let unread = |error: String| {
            Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!(
                    "Error querying file {} over interval {contig}:{start}-{end}: {error}",
                    absolute_path(path)
                ),
            )
        };
        // Both readers take `start - 1`; the lines each decodes for the query, and what stopped it.
        let (mut texts, mut broken) = (Vec::new(), None);
        match &mut self.index {
            None => {
                return Err(Thrown::user(format!(
                    "Input {path} must support random access to enable queries by interval. If \
                     it's a file, please index it using the bundled tool IndexFeatureFile"
                )))
            }
            Some(Index::Bcf | Index::Unnamed) => return Ok(()),
            Some(Index::Text(index, file)) => {
                // A contig the index does not name has no feature.
                for block in index.blocks(contig, start - 1, end).unwrap_or_default() {
                    let mut bytes = Vec::new();
                    file.seek(SeekFrom::Start(block.start as u64))
                        .and_then(|_| file.take(block.size as u64).read_to_end(&mut bytes))
                        .map_err(|error| unread(error.to_string()))?;
                    texts.push(String::from_utf8_lossy(&bytes).into_owned());
                }
            }
            Some(Index::BlockCompressed(reader)) => {
                let mut text = String::new();
                for line in reader.query_name(contig, start - 1, end) {
                    match line {
                        Ok(line) => {
                            text.push_str(&String::from_utf8_lossy(&line));
                            text.push('\n');
                        }
                        Err(error) => broken = Some(unread(error.message())),
                    }
                }
                texts.push(text);
            }
        }
        self.last = self.found.len();
        self.records.clear();
        self.cached = Some((contig.to_string(), start, end));
        let mut place = format!("at the first queried after {contig}:{start}");
        // The first feature a query gives names the contig it is taken to be on, and one on another
        // ends the block.
        let mut named = None;
        for text in &texts {
            for found in self.codec.features(text, self.lines) {
                self.lines += 1;
                let (name, from, to, record) = found.map_err(|Unread(class, message, line)| {
                    unread_line(Some(path), &line, class, &message, &place)
                })?;
                if from > end || named.as_ref().is_some_and(|named| *named != name) {
                    break;
                }
                if start <= to {
                    named.get_or_insert(name);
                    self.found.push((contig.to_string(), from, to));
                    self.records.extend(record);
                    place = format!("just after record at: {contig}:{from}-{to}");
                }
            }
        }
        broken.map_or(Ok(()), Err)
    }

    /// Whether [`Self::sites`] can read the file: a VCF or a BED that has an index.
    pub(super) fn have_sites(&self) -> bool {
        matches!(self.codec, Codec::Vcf(_) | Codec::Bed)
            && !matches!(self.index, None | Some(Index::Bcf))
    }

    /// Adds the sites on the lines that queries for reads within `contig:start-end` can reach.
    /// `None` where one of the lines is refused or names another contig: what becomes of it is for
    /// those queries to say.
    pub(super) fn sites(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        sites: &mut KnownSites,
    ) -> Option<()> {
        let end = end.saturating_add(self.lookahead);
        let codec = &self.codec;
        let genotypes = matches!(codec, Codec::Vcf(file) if !file.header.samples.is_empty());
        // Whether the line after this one is read too.
        let mut take = |line: &[u8]| -> Option<bool> {
            let line = String::from_utf8_lossy(line);
            let plain = match codec {
                Codec::Vcf(_) => known_sites::plain_site_span(&line, genotypes),
                _ => None,
            };
            let (from, to) = match plain {
                Some((name, from, to)) if name == contig => (from as i32, to as i32),
                _ => match codec.features(&line, 0).next() {
                    None => return Some(true),
                    Some(Ok((name, from, to, _))) if name == contig => (from, to),
                    _ => return None,
                },
            };
            if from <= end && start <= to {
                sites.push(contig, from, to);
            }
            Some(from <= end)
        };
        match self.index.as_mut()? {
            Index::Bcf | Index::Unnamed => {}
            Index::BlockCompressed(reader) => {
                for line in reader.query_name(contig, start - 1, end) {
                    if !take(&line.ok()?)? {
                        break;
                    }
                }
            }
            Index::Text(index, file) => {
                for block in index.blocks(contig, start - 1, end).unwrap_or_default() {
                    file.seek(SeekFrom::Start(block.start as u64)).ok()?;
                    let mut input = BufReader::new(file.take(block.size as u64));
                    let mut line = Vec::new();
                    while input.read_until(b'\n', &mut line).ok()? > 0 {
                        let ending = line.iter().rev().take_while(|byte| b"\r\n".contains(byte));
                        line.truncate(line.len() - ending.count());
                        if !take(&line)? {
                            break;
                        }
                        line.clear();
                    }
                }
            }
        }
        Some(())
    }

    /// The spans of the features overlapping `contig:start-end`.
    pub(super) fn over(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<(i32, i32)>, Thrown> {
        self.query(contig, start, end)?;
        self.found.drain(..self.last);
        self.last = 0;
        Ok((self.found.iter())
            .filter(|(name, from, to)| name == contig && *from <= end && start <= *to)
            .map(|(_, from, to)| (*from, *to))
            .collect())
    }

    /// The features the queries since the last call read, for a caller that keeps them all.
    pub(super) fn taken(&mut self) -> Vec<(String, i32, i32)> {
        self.last = 0;
        std::mem::take(&mut self.found)
    }

    /// `getValues(contig:start-end)` of a VCF: the records that overlap it, genotypes aside.
    pub(super) fn records(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<&VariantContext>, Thrown> {
        self.query(contig, start, end)?;
        let bcf = matches!(self.index, Some(Index::Bcf));
        if bcf && self.records.is_empty() {
            self.records = Self::bcf_sites(&self.path)?.1;
        }
        // The masks' features, which nothing here asks for.
        (self.found, self.last) = (Vec::new(), 0);
        let before = |record: &VariantContext| record.stop < i64::from(start);
        while !bcf && self.records.front().is_some_and(before) {
            self.records.pop_front();
        }
        let near = (self.records.iter())
            .take_while(|record| bcf || record.start <= i64::from(end))
            .filter(|record| record.contig == contig && record.start <= i64::from(end));
        Ok(near.filter(|record| !before(record)).collect())
    }

    /// The features the queries since the last call found, with those a later query inside the last
    /// one may ask for again.
    pub(super) fn mask(&mut self) -> Mask {
        let mask = self.found.iter().cloned().collect();
        self.found.drain(..self.last);
        self.last = 0;
        mask
    }
}

impl Codec {
    /// The features of `text`, in the order the codec gives them, which has read `lines` before.
    fn features<'t>(&'t self, text: &'t str, lines: usize) -> Box<dyn Iterator<Item = Found> + 't> {
        match self {
            Codec::Vcf(file) => {
                let mut records = Records::new(Body::Text(text.lines()), file, lines).sites();
                Box::new(std::iter::from_fn(move || {
                    Some(match records.next()? {
                        Ok(site) => Ok((
                            site.contig.clone(),
                            site.start as i32,
                            site.stop as i32,
                            Some(site),
                        )),
                        Err(Failure::Record(error)) => Err(Unread(
                            error.class(),
                            error.message().to_string(),
                            records.line().to_string(),
                        )),
                        Err(Failure::Read(_)) => unreachable!("a text is read"),
                    })
                }))
            }
            Codec::Bed => Box::new(text.lines().filter_map(|line| {
                bed::decode(line, bed::StartOffset::One)
                    .map(|feature| feature.map(|one| (one.contig, one.start, one.end, None)))
                    .map_err(|error| Unread(error.class(), error.message(), line.to_string()))
                    .transpose()
            })),
            Codec::IntervalList(dictionary) => Box::new(text.lines().filter_map(|line| {
                interval_list::decode(line, Some(dictionary))
                    .map(|interval| interval.map(|one| (one.contig, one.start, one.end, None)))
                    .map_err(|error| Unread(error.class(), error.message(), line.to_string()))
                    .transpose()
            })),
            Codec::Table => Box::new(
                text.lines()
                    .filter_map(|line| table_locus(line).transpose()),
            ),
            // `Gff3Codec` holds its features until a `###` or the end, so it has read every line of
            // the block by then.
            // shortcut: a `###` before the malformed line would let the query end first; read up to
            // each when a mask needs it.
            Codec::Gff3 => match gatk_tools::gene_expression_evaluation::parse_gff3(text) {
                Ok(features) => Box::new(
                    (features.into_iter())
                        .map(|one| Ok((one.base.contig, one.base.start, one.base.end, None))),
                ),
                Err(message) => Box::new(std::iter::once(Err(Unread(
                    "htsjdk.tribble.TribbleException",
                    message,
                    String::new(),
                )))),
            },
            Codec::Unindexed => Box::new(std::iter::empty()),
        }
    }
}

/// Whether a block compressed file ends inside a block.
fn breaks_off(error: &std::io::Error) -> bool {
    let inner = error.get_ref().and_then(|inner| inner.downcast_ref());
    matches!(inner, Some(htsjdk_bgzf::read::BgzfError::PrematureEnd))
}

/// What `IndexFactory.loadIndex` throws at an index file of these `bytes`, which are none.
fn unread_index(bytes: &[u8]) -> Thrown {
    let word = |at: usize| Some(i32::from_le_bytes(bytes.get(at..at + 4)?.try_into().ok()?));
    let message = match (word(0), word(4)) {
        (Some(index::MAGIC_NUMBER), Some(index::LINEAR | index::INTERVAL_TREE)) => {
            "Failed to create index from stream."
        }
        (Some(magic), Some(kind)) => {
            return Thrown::non_user(
                "htsjdk.tribble.TribbleException$UnableToCreateCorrectIndexType",
                format!("Unknown index type.  magic number: 0x{magic:x}; type {kind}"),
            )
        }
        _ => "Problem detecting index type",
    };
    Thrown::non_user("htsjdk.tribble.TribbleException", message)
}

/// `TableCodec.readActualHeader`, `false` where it refuses: the first line that is no comment must
/// be the header.
fn has_table_header(lines: &mut LineReader) -> std::io::Result<bool> {
    let mut line = String::new();
    while lines.next_line(&mut line)? {
        if !line.starts_with('#') {
            return Ok(line.starts_with("HEADER"));
        }
    }
    Ok(true)
}

/// `TableCodec.decode`, whose first column is a `SimpleInterval`.
fn table_locus(line: &str) -> Result<Option<Place>, Unread> {
    if ["HEADER", "#", "track"]
        .iter()
        .any(|start| line.starts_with(start))
    {
        return Ok(None);
    }
    let blank = [' ', '\t', '\x0b', '\x0c', '\r'];
    if !line.is_empty() && line.trim_matches(blank).is_empty() {
        let message = format!("TableCodec line = {line} is not a valid table format");
        return Err(Unread(ILLEGAL_ARGUMENT, message, String::new()));
    }
    let text = line.split(blank).next();
    let (contig, start, end) = gatk_tools::allele_likelihood_writer::parse_simple_interval(text)
        .map_err(|error| {
            let value = error
                .strip_prefix("java.lang.NumberFormatException: For input string: \"")
                .and_then(|value| value.strip_suffix('"'));
            match value {
                Some(value) => Unread(
                    gatk_tools::main_entry::USER_EXCEPTION,
                    format!(
                        "Problem parsing start/end value in interval string. Value was: {value}"
                    ),
                    String::new(),
                ),
                None => Unread(
                    ILLEGAL_ARGUMENT,
                    "str should not be empty".to_string(),
                    String::new(),
                ),
            }
        })?;
    if start < 1 || end < start {
        let message = format!("Invalid interval. Contig:{contig} start:{start} end:{end}");
        return Err(Unread(ILLEGAL_ARGUMENT, message, String::new()));
    }
    Ok(Some((contig, start, end, None)))
}

/// `Gff3Codec.canDecode`: by the name, the version directive and the shape of the first feature.
fn is_gff3(path: &str, lines: &mut LineReader) -> bool {
    let mut line = String::new();
    let mut next = |line: &mut String| lines.next_line(line).unwrap_or(false);
    if ![".gff3", ".gff", ".gff3.gz", ".gff.gz"]
        .iter()
        .any(|extension| path.ends_with(extension))
        || !next(&mut line)
    {
        return false;
    }
    let version = (line.strip_prefix("##gff-version"))
        .filter(|version| version.starts_with([' ', '\t']))
        .and_then(|version| version.trim_start().strip_prefix('3'));
    if !version.is_some_and(|minor| {
        (minor.is_empty() || minor.starts_with('.'))
            && minor.chars().all(|c| c == '.' || c.is_ascii_digit())
    }) {
        return false;
    }
    while line.starts_with('#') {
        if !next(&mut line) {
            return false;
        }
    }
    let fields: Vec<&str> = line.split('\t').collect();
    fields.len() == 9
        && fields[3].parse::<i32>().is_ok()
        && fields[4].parse::<i32>().is_ok()
        && ["+", "-", ".", "?"].contains(&fields[6])
}

/// Whether the name is one another of GATK's codecs may claim.
fn has_unread_format(path: &str) -> bool {
    let lower = path.to_lowercase();
    let plain = match lower.rfind('.') {
        Some(dot) if has_block_compressed_extension(path) => &lower[..dot],
        _ => &lower,
    };
    gatk_tools::sv_feature_codecs::find(path).is_some()
        || [".pileup", ".mpileup", ".counts.tsv"]
            .iter()
            .any(|extension| plain.ends_with(extension))
        || [
            ".refseq",
            ".seg",
            ".maf",
            ".maf.annotated",
            ".gtf",
            ".config",
        ]
        .iter()
        .any(|extension| path.ends_with(extension))
}
