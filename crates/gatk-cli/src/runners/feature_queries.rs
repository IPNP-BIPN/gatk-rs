//! `FeatureDataSource` as a walker asks it where the features of a `FeatureInput<Feature>` are:
//! through the codec that claims the file and through its index, a stretch of the genome at a time.
//! What the codec refuses is refused when a query reads it, and not before.

use super::*;
use crate::vcf_stream::{Body, Failure, LineReader, Records, LOOKAHEAD};
use gatk_tools::sv_feature_codecs::has_block_compressed_extension;
use gatk_tools::variant_filtration::Mask;
use htsjdk_tribble::index::{self, TribbleIndex};
use htsjdk_tribble::tabix_reader::{TabixReadError, TabixReader};
use htsjdk_tribble::{bed, interval_list};
use htsjdk_vcf::reader::VcfFile;
use htsjdk_vcf::variant::VariantContext;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};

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
pub(super) type Place = (String, i32, i32, Option<VariantContext>);
/// Where a feature is, or why its line does not say.
type Found = Result<Place, Unread>;

fn place_of(site: VariantContext) -> Place {
    let (contig, start, stop) = (site.contig.clone(), site.start as i32, site.stop as i32);
    (contig, start, stop, Some(site))
}

/// A file one of GATK's other codecs claims.
fn unread_format(path: &str) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!(
            "{path} is in a format GATK reads and this port does not read here: only VCF, BCF, \
             BED, interval_list, table and GFF3. This message is the port's own and not GATK's."
        ),
    )
}

enum Index {
    Text(TribbleIndex, File),
    BlockCompressed(Box<TabixReader<BufReader<File>>>),
    /// A BCF's features are all in [`FeatureQueries::found`].
    // shortcut: a BCF is read whole; read it by its index's blocks when one is too large for that.
    Bcf,
}

impl Index {
    /// The index beside the feature file at `path`, as htsjdk's reader of the file opens it; `None`
    /// where there is none.
    fn of(path: &str) -> Result<Option<Self>, Thrown> {
        let refused = || uninitialized(path);
        let index_path = index_feature_file::default_output(path);
        let Ok(bytes) = std::fs::read(&index_path) else {
            return Ok(None);
        };
        let file = File::open(path).map_err(|_| refused())?;
        if !has_block_compressed_extension(path) {
            let index = TribbleIndex::read(&bytes).map_err(|_| unread_index(&bytes))?;
            return Ok(Some(Index::Text(index, file)));
        }
        let text = htsjdk_bgzf::read::BgzfReader::new(BufReader::new(file));
        let reader = TabixReader::new(text, &bytes).map_err(|error| match error {
            // The one refusal GATK does not wrap: no `TribbleException`.
            TabixReadError::Io(error) if breaks_off(&error) => Thrown::non_user(
                "htsjdk.samtools.FileTruncatedException",
                format!("Premature end of file: {}", java_absolute_path(&index_path)),
            ),
            _ => refused(),
        })?;
        Ok(Some(Index::BlockCompressed(Box::new(reader))))
    }
}

/// A feature file no reader is made of.
fn uninitialized(path: &str) -> Thrown {
    Thrown::non_user(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        format!("Error initializing feature reader for path {path}"),
    )
}

/// A codec whose features are a line each, over its file: the record of a line, `None` for a line
/// that holds none, or what the file's reader throws there. The place it says is asked for only then.
pub(super) type Decode =
    Box<dyn Fn(&str, &dyn Fn() -> String) -> Result<Option<evidence_text::Record>, Thrown> + Send>;

/// `FeatureIntervalIterator` over the indexed text file at `path`: the records that overlap each of
/// `intervals`, once, read and decoded on a thread of their own.
pub(super) fn within(
    path: &str,
    intervals: Vec<gatk_engine::interval::SimpleInterval>,
    decode: Decode,
) -> Result<EvidenceRecords, Thrown> {
    /// How many are handed over at once, and how many times before the reader waits.
    const TOGETHER: usize = 256;
    const AHEAD: usize = 8;
    let mut index = Index::of(path)?.ok_or_else(|| uninitialized(path))?;
    let path = path.to_string();
    let (sender, receiver) = std::sync::mpsc::sync_channel(AHEAD);
    let mut reader = Some(std::thread::spawn(move || {
        let mut some = Vec::new();
        // `false` once nobody reads the records any more.
        let mut hand = |record| {
            some.push(record);
            some.len() < TOGETHER || sender.send(std::mem::take(&mut some)).is_ok()
        };
        if let Err(refused) = walk(&path, &mut index, &intervals, &decode, &mut |one| {
            hand(Ok(one))
        }) {
            hand(Err(refused));
        }
        let _ = sender.send(some);
    }));
    let mut records = receiver.into_iter().flatten();
    Ok(Box::new(read_ahead(std::iter::from_fn(move || {
        let next = records.next();
        if next.is_none() {
            if let Some(Err(panic)) = reader.take().map(std::thread::JoinHandle::join) {
                std::panic::resume_unwind(panic);
            }
        }
        next
    }))))
}

/// The queries of [`within`], one after the other; `hand` says whether to go on.
fn walk(
    path: &str,
    index: &mut Index,
    intervals: &[gatk_engine::interval::SimpleInterval],
    decode: &Decode,
    hand: &mut dyn FnMut(evidence_text::Record) -> bool,
) -> Result<(), Thrown> {
    for (at, interval) in intervals.iter().enumerate() {
        let previous = at.checked_sub(1).map(|at| &intervals[at]);
        // One that overlaps the interval before was handed over there.
        let mut novel = |record: evidence_text::Record| {
            let Some(previous) = previous else {
                return Ok(hand(record));
            };
            let record = walked(record)?;
            let seen = previous.contig == record.contig
                && previous.start <= record.end
                && record.start <= previous.end;
            Ok(seen || hand(record))
        };
        let (contig, start, end) = (&interval.contig, interval.start, interval.end);
        // A query gives a record once it has read the next one.
        let mut held: Option<evidence_text::Record> = None;
        // Whether to go on with the block, and with the walk.
        let mut read = |line: &str| -> Result<(bool, bool), Thrown> {
            let place = || match &held {
                Some(last) => {
                    place_after(Some((&last.contig[..], last.start.into(), last.end.into())))
                }
                None => format!("at the first queried after {contig}:{start}"),
            };
            let Some(record) = decode(line, &place)? else {
                return Ok((true, true));
            };
            let other = |held: &evidence_text::Record| held.contig != record.contig;
            if record.start > end || held.as_ref().is_some_and(other) {
                return Ok((false, true));
            }
            if record.end < start {
                return Ok((true, true));
            }
            let on = held.replace(record).map_or(Ok(true), &mut novel)?;
            Ok((on, on))
        };
        match index {
            Index::Text(index, _) => {
                // A contig the index does not name has no feature.
                let blocks = index.blocks(contig, start - 1, end).unwrap_or_default();
                let mut line = String::new();
                for block in blocks {
                    let broken = |error| broken_input(path, error);
                    let mut file = File::open(path).map_err(broken)?;
                    file.seek(SeekFrom::Start(block.start as u64))
                        .map_err(broken)?;
                    let text = BufReader::new(file.take(block.size as u64));
                    let mut lines = LineReader::new(Box::new(text), false);
                    while lines.next_line(&mut line).map_err(broken)? {
                        match read(&line)? {
                            (_, false) => return Ok(()),
                            (false, _) => break,
                            _ => {}
                        }
                    }
                }
            }
            Index::BlockCompressed(reader) => {
                for line in reader.query_name(contig, start - 1, end) {
                    let line = line.map_err(|error| match error {
                        TabixReadError::Io(error) => broken_input(path, error),
                        TabixReadError::NumberFormat(_) => {
                            Thrown::non_user("java.lang.NumberFormatException", error.message())
                        }
                        _ => Thrown::non_user(PORT_FAILURE, error.message()),
                    })?;
                    match read(&String::from_utf8_lossy(&line))? {
                        (_, false) => return Ok(()),
                        (false, _) => break,
                        _ => {}
                    }
                }
            }
            Index::Bcf => unreachable!("no text"),
        }
        if !held.map_or(Ok(true), &mut novel)? {
            return Ok(());
        }
    }
    Ok(())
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
        let refused = || uninitialized(path);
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
            return Err(unread_format(path));
        } else {
            let path = java_absolute_path(path);
            return Err(Thrown::user(
                index_feature_file::Refusal::NoSuitableCodecs { path }.message(),
            ));
        };
        let index = Index::of(path)?;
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

    /// `FeatureDataSource.iterator()`: every feature of the file in its order, read as it is asked
    /// for. No genotype is parsed.
    pub(super) fn every(
        &self,
    ) -> Result<Box<dyn Iterator<Item = Result<Place, Thrown>> + '_>, Thrown> {
        let path = &self.path[..];
        let broken = move |error| broken_input(path, error);
        let mut lines =
            crate::picard::vcf_lines(path).ok_or_else(|| missing_feature_input(path))?;
        let mut features: Box<dyn Iterator<Item = Result<Found, std::io::Error>> + '_> =
            match &self.codec {
                Codec::Vcf(_) if crate::bcf::is_bcf(path) => {
                    let sites = Self::bcf_sites(path)?.1.into_iter();
                    Box::new(sites.map(|site| Ok(Ok(place_of(site)))))
                }
                Codec::Vcf(file) => {
                    let (_, read) = lines.read_header().map_err(broken)?;
                    let mut records = Records::new(Body::Stream(lines), file, read).sites();
                    Box::new(std::iter::from_fn(move || {
                        Some(match records.next()? {
                            Ok(site) => Ok(Ok(place_of(site))),
                            Err(Failure::Record(error)) => Ok(Err(Unread(
                                error.class(),
                                error.message().to_string(),
                                records.line().to_string(),
                            ))),
                            Err(Failure::Read(error)) => Err(error),
                        })
                    }))
                }
                Codec::Bed | Codec::IntervalList(_) | Codec::Table => {
                    let mut line = String::new();
                    Box::new(std::iter::from_fn(move || loop {
                        match lines.next_line(&mut line) {
                            Ok(true) => {}
                            Ok(false) => return None,
                            Err(error) => return Some(Err(error)),
                        }
                        if let Some(found) = self.codec.locus(&line).transpose() {
                            return Some(Ok(found));
                        }
                    }))
                }
                // shortcut: a GFF3 is read whole; read it block by block when one is too large.
                Codec::Gff3 => {
                    let text = crate::picard::vcf_text(path)?;
                    let found: Vec<Found> = self.codec.features(&text, 0).collect();
                    Box::new(found.into_iter().map(Ok))
                }
                Codec::Unindexed => return Err(unread_format(path)),
            };
        let mut last: Option<(String, i32, i32)> = None;
        let features = std::iter::from_fn(move || {
            Some(match features.next()? {
                Ok(Ok(place)) => {
                    let (contig, start, end) = last.get_or_insert_default();
                    contig.clone_from(&place.0);
                    (*start, *end) = (place.1, place.2);
                    Ok(place)
                }
                Ok(Err(Unread(class, message, line))) => {
                    let last = (last.as_ref())
                        .map(|(contig, start, end)| (&contig[..], (*start).into(), (*end).into()));
                    let place = place_after(last);
                    Err(unread_line(Some(path), &line, class, &message, &place))
                }
                Err(error) => Err(broken_input(path, error)),
            })
        });
        // The first feature is read as the iterator is made.
        let mut features = read_ahead(features).peekable();
        match features.next_if(Result::is_err) {
            Some(Err(refused)) => Err(refused),
            _ => Ok(Box::new(features)),
        }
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
            Some(Index::Bcf) => return Ok(()),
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
    /// The feature on `line`, for a codec whose features are a line each.
    fn locus(&self, line: &str) -> Result<Option<Place>, Unread> {
        match self {
            Codec::Bed => bed::decode(line, bed::StartOffset::One)
                .map(|feature| feature.map(|one| (one.contig, one.start, one.end, None)))
                .map_err(|error| Unread(error.class(), error.message(), line.to_string())),
            Codec::IntervalList(dictionary) => interval_list::decode(line, Some(dictionary))
                .map(|interval| interval.map(|one| (one.contig, one.start, one.end, None)))
                .map_err(|error| Unread(error.class(), error.message(), line.to_string())),
            Codec::Table => table_locus(line),
            Codec::Vcf(_) | Codec::Gff3 | Codec::Unindexed => unreachable!("no line codec"),
        }
    }

    /// The features of `text`, in the order the codec gives them, which has read `lines` before.
    fn features<'t>(&'t self, text: &'t str, lines: usize) -> Box<dyn Iterator<Item = Found> + 't> {
        match self {
            Codec::Vcf(file) => {
                let mut records = Records::new(Body::Text(text.lines()), file, lines).sites();
                Box::new(std::iter::from_fn(move || {
                    Some(match records.next()? {
                        Ok(site) => Ok(place_of(site)),
                        Err(Failure::Record(error)) => Err(Unread(
                            error.class(),
                            error.message().to_string(),
                            records.line().to_string(),
                        )),
                        Err(Failure::Read(_)) => unreachable!("a text is read"),
                    })
                }))
            }
            Codec::Bed | Codec::IntervalList(_) | Codec::Table => {
                Box::new(text.lines().filter_map(|line| self.locus(line).transpose()))
            }
            // `Gff3Codec` holds its features until a `###` or the end, so it has read every line of
            // the block by then.
            // shortcut: a `###` before the malformed line would let the query end first; read up to
            // each when a mask needs it.
            Codec::Gff3 => match gff3_loci(text) {
                Ok(loci) => Box::new(loci.into_iter().map(Ok)),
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

/// Where the features of a gff3 are, in the file's order.
fn gff3_loci(text: &str) -> Result<Vec<Place>, String> {
    use gatk_tools::gene_expression_evaluation::Gff3Line;
    let mut loci = Vec::new();
    for (index, line) in text.lines().enumerate() {
        match Gff3Line::read(line, index + 1)? {
            Gff3Line::Feature(one) => {
                loci.push((one.contig.into_owned(), one.start, one.end, None))
            }
            Gff3Line::Fasta => break,
            Gff3Line::Other | Gff3Line::Flush => {}
        }
    }
    Ok(loci)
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
    type_by_name(path).is_some() || path.ends_with(".config")
}

/// The feature class, by its simple name, of a codec that asks for no more than a name and is not
/// read here.
fn type_by_name(path: &str) -> Option<&'static str> {
    if let Some(codec) = gatk_tools::sv_feature_codecs::find(path) {
        return Some(codec.feature_type);
    }
    let ends = |extensions: &[&str]| extensions.iter().any(|end| path.ends_with(end));
    if gatk_engine::sam_pileup::can_decode(path) {
        Some("SAMPileupFeature")
    } else if gatk_tools::convert_counts_to_depth_file::can_decode(path) {
        Some("SimpleCount")
    } else if ends(&[".seg", ".maf", ".maf.annotated"]) {
        Some("AnnotatedInterval")
    } else if ends(&[".refseq"]) {
        Some("RefSeqFeature")
    } else if ends(&[".gtf"]) {
        Some("GencodeGtfFeature")
    } else {
        None
    }
}

/// The simple name of the feature class of the codec that claims the file, as `FeatureManager` finds
/// it.
// shortcut: a `.config` that describes a table is nobody's here, upgrade if a tool's refusal of one
// has to be GATK's.
pub(super) fn feature_type(path: &str) -> Option<&'static str> {
    use gatk_tools::feature_codec::{codec_for, Codec};
    match codec_for(path) {
        Some(Codec::Vcf) => Some("VariantContext"),
        Some(Codec::Bed) => Some("BEDFeature"),
        None if interval_list::can_decode(path) => Some("Interval"),
        None if path.to_lowercase().ends_with(".table") => Some("TableFeature"),
        None if crate::picard::vcf_lines(path)
            .is_some_and(|mut lines| is_gff3(path, &mut lines)) =>
        {
            Some("Gff3Feature")
        }
        None => type_by_name(path),
    }
}
