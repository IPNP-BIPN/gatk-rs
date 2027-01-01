//! `FeatureDataSource` as a walker asks it where the features of a `FeatureInput<Feature>` are:
//! through the codec that claims the file and through its index, a stretch of the genome at a time.
//! What the codec refuses is refused when a query reads it, and not before.

use super::*;
use crate::index_places::{span_of, Line, LongReader};
use crate::vcf_stream::{Body, Failure, LineReader, Met, Records};
use gatk_engine::damaged_input::Blocks;
use gatk_engine::feature_index;
use gatk_tools::base_recalibrator::KnownSites;
use gatk_tools::convert_counts_to_depth_file as counts;
use gatk_tools::sv_evidence_text::{self, Kind};
use gatk_tools::sv_feature_codecs::has_block_compressed_extension;
use htsjdk_tribble::index::{Block, TribbleIndex};
use htsjdk_tribble::tabix_reader::{TabixReadError, TabixReader};
use htsjdk_tribble::{bed, interval_list};
use htsjdk_vcf::reader::VcfFile;
use htsjdk_vcf::variant::VariantContext;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};

const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";

/// `VariantWalkerBase.DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES`: how far past its interval a query
/// that the feature cache does not answer reads.
const LOOKAHEAD: i32 = 100_000;

/// `ReadWalker.FEATURE_CACHE_LOOKAHEAD` and `FeatureDataSource.DEFAULT_QUERY_LOOKAHEAD_BASES`: the
/// same for a read or a locus walker, a caller or a Spark tool.
pub(super) const READS_LOOKAHEAD: i32 = gatk_tools::hc_genotyping::FEATURE_LOOKAHEAD;

/// The same for [`VariantQueries::read_ahead`], so that few regions make it read again.
const AHEAD_LOOKAHEAD: i32 = 1 << 16;

/// A codec, with what the file's header gives it.
enum Codec {
    Vcf(Box<VcfFile>),
    Bed,
    IntervalList(SamHeader),
    Table,
    Gff3,
    /// Structural variant evidence as text.
    Evidence(Kind),
    /// `.counts.tsv`.
    Counts,
    Pileup,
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
             BED, interval_list, table, GFF3, pileup, counts and SV evidence as text. This message is the port's own and not GATK's."
        ),
    )
}

pub(super) enum Index {
    Text(TribbleIndex, File),
    BlockCompressed(Box<TabixReader<Blocks<BufReader<File>>>>),
    /// A BCF's features are all in [`FeatureQueries::found`].
    // shortcut: a BCF is read whole; read it by its index's blocks when one is too large for that.
    Bcf,
}

impl Index {
    /// The index of the file at `path`, where there is one.
    pub(super) fn beside(path: &str) -> Result<Option<Index>, Thrown> {
        let refused = || unread_feature_header(path);
        let index_path = index_feature_file::default_output(path);
        let Ok(bytes) = std::fs::read(&index_path) else {
            return Ok(None);
        };
        let file = File::open(path).map_err(|_| refused())?;
        if !has_block_compressed_extension(path) {
            let index = feature_index::tribble(&bytes)?;
            return Ok(Some(Index::Text(index, file)));
        }
        if feature_index::tabix(&index_path)?.is_none() {
            return Err(feature_index::cut(&index_path).into());
        }
        let text = htsjdk_bgzf::read::BgzfReader::new(Blocks::new(BufReader::new(file)));
        let reader = TabixReader::new(text, &bytes).map_err(|error| {
            let refused = format!(
                "the port does not read the tabix index {index_path}: {}",
                error.message()
            );
            Thrown::non_user(PORT_LIMITATION, refused)
        })?;
        Ok(Some(Index::BlockCompressed(Box::new(reader))))
    }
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
    let mut index = Index::beside(path)?.ok_or_else(|| unread_feature_header(path))?;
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
        let mut novel = |record: evidence_text::Record| -> Result<bool, Thrown> {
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
                    let file = File::open(path).map_err(broken)?;
                    let mut lines = lines_of_block(file, block)
                        .map_err(|_| unqueried(path, (contig, start, end)))?;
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
                    let line = line.map_err(|error| {
                        unread_query(path, &error)
                            .unwrap_or_else(|| Thrown::non_user(PORT_FAILURE, error.message()))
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

/// What GATK throws where the index sends the reader of `source` out of its file: that of
/// `FeatureIntervalIterator` gives the path as the command line has it.
pub(super) fn unqueried(source: &str, (contig, start, end): (&str, i32, i32)) -> Thrown {
    Thrown::non_user(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        format!("Error querying {source} over interval {contig}:{start}-{end}"),
    )
}

/// [`unqueried`] of `FeatureDataSource`, for the interval it was asked for and not for what it reads.
fn unprefetched(path: &str, asked: (&str, i32, i32)) -> Thrown {
    unqueried(&format!("file {}", absolute_path(path)), asked)
}

/// What the reader of a tabix index throws by itself, before the codec has the line: nothing catches
/// it. `None` for what htsjdk has no exception of its own for.
fn unread_query(path: &str, error: &TabixReadError) -> Option<Thrown> {
    use htsjdk_bgzf::read::BgzfError;
    const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";
    let error = match error {
        TabixReadError::NumberFormat(_) => {
            let class = "java.lang.NumberFormatException";
            return Some(Thrown::non_user(class, error.message()));
        }
        TabixReadError::Io(error) => error.get_ref()?.downcast_ref::<BgzfError>()?,
        _ => return None,
    };
    let file = java_absolute_path(path);
    let what = match error {
        BgzfError::InvalidFilePointer(_) | BgzfError::UnexpectedBlockLength(_) => {
            format!("java.io.IOException: {error} for {file}")
        }
        BgzfError::IncorrectHeaderSize => format!("java.io.IOException: {error}: {file}"),
        // The words are the inflater's, or those of a block that leaves its data no byte.
        // shortcut: those of the file's first damaged block, whichever the query met; upgrade if a
        // file with two is ever measured.
        _ => {
            let bytes = std::fs::read(path).ok()?;
            let damage = gatk_tools::damaged_input::of_blocks(&bytes, &file).1?;
            // A seek passes over a block too short for its own header, and ends past it.
            if matches!(error, BgzfError::PrematureEnd) && damage.class == RUNTIME_IO {
                let class = "htsjdk.samtools.FileTruncatedException";
                return Some(Thrown::non_user(class, format!("{error}: {file}")));
            }
            return Some(Thrown::non_user(damage.class, damage.message));
        }
    };
    Some(Thrown::non_user(RUNTIME_IO, what))
}

/// The lines of `block`: none in one that ends before it starts.
fn lines_of_block(mut file: File, block: Block) -> std::io::Result<LineReader> {
    file.seek(SeekFrom::Start(block.start as u64))?;
    let text = BufReader::new(file.take(block.size.max(0) as u64));
    Ok(LineReader::new(Box::new(text), false))
}

impl Index {
    /// The lines a query of `contig:start-end` decodes, each with its block's number, until `take`
    /// answers `false`, which ends that block; `unread` is what GATK throws where it cannot.
    pub(super) fn read(
        &mut self,
        path: &str,
        (contig, start, end): (&str, i32, i32),
        unread: &dyn Fn() -> Thrown,
        take: &mut dyn FnMut(usize, &str) -> Result<bool, Thrown>,
    ) -> Result<(), Thrown> {
        // Both readers take `start - 1`.
        match self {
            Index::Bcf => {}
            Index::Text(index, file) => {
                let mut line = String::new();
                // A contig the index does not name has no feature.
                let blocks = index.blocks(contig, start - 1, end).unwrap_or_default();
                for (number, block) in blocks.iter().enumerate() {
                    let mut lines = (file.try_clone())
                        .and_then(|file| lines_of_block(file, *block))
                        .map_err(|_| unread())?;
                    while lines.next_line(&mut line).map_err(|_| unread())? && take(number, &line)?
                    {
                    }
                }
            }
            Index::BlockCompressed(reader) => {
                for line in reader.query_name(contig, start - 1, end) {
                    let line =
                        line.map_err(|error| unread_query(path, &error).unwrap_or_else(unread))?;
                    if !take(0, &gatk_engine::vcf_text::latin1(&line))? {
                        break;
                    }
                }
            }
        }
        Ok(())
    }
}

/// `FeatureDataSource.queryAndPrefetch` of a file that has no index.
pub(super) fn unindexed(path: &str) -> Thrown {
    Thrown::user(format!(
        "Input {path} must support random access to enable queries by interval. If it's a file, \
         please index it using the bundled tool IndexFeatureFile"
    ))
}

/// `Math.addExact`, by which `FeatureContext` widens a query and `FeatureDataSource` looks ahead.
pub(super) fn add_exact(end: i32, bases: i32) -> Result<i32, Thrown> {
    (end.checked_add(bases))
        .ok_or_else(|| Thrown::non_user("java.lang.ArithmeticException", "integer overflow"))
}

pub(super) struct FeatureQueries {
    path: String,
    codec: Codec,
    /// The lines a VCF's codec has read, which its refusals count: the header's, and each line as
    /// often as a query decoded it.
    lines: usize,
    /// The file is a VCF 3.3, whose lines are put in version 4's words.
    vcf3: bool,
    /// `None` for a file without one, which the first query refuses and nothing before it: with a
    /// `-L` that holds no record, GATK takes an unindexed BED (measured).
    index: Option<Index>,
    /// How far past its end a query reads, for the next ones.
    pub(super) lookahead: i32,
    /// The last query the file was read for, which answers those inside it.
    cached: Option<(String, i32, i32)>,
    /// The start, the end and, of a VCF, the record of each feature it found, but for those a later
    /// one has gone past, in the file's order.
    held: VecDeque<(i32, i32, Option<VariantContext>)>,
    /// Every feature of a BCF, and its records once [`Self::records`] was asked for them.
    bcf: Vec<(String, i32, i32)>,
    bcf_records: VecDeque<VariantContext>,
    /// What [`Self::sites`] reads the file with.
    long: Option<LongReader>,
}

impl FeatureQueries {
    /// The file opened, its header read, as `FeatureManager` opens each feature input of a variant
    /// walker at startup.
    pub(super) fn open(path: &str) -> Result<Self, Thrown> {
        let refused = || unread_feature_header(path);
        feature_file_refusal(path)?;
        let open = || File::open(path).map_err(|_| refused());
        let compressed = has_block_compressed_extension(path);
        let mut lines = lines_of(path).map_err(|_| refused())?.of(path);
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
                gatk_engine::feature_reader::read_vcf(&header).map_err(|_| refused())?,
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
        } else if let Some(kind) = evidence_kind(path) {
            let mut line = String::new();
            let read = lines.next_line(&mut line).map_err(|_| refused())?;
            if matches!(kind, Kind::Depth) && !(read && line.split('\t').count() >= 3) {
                return Err(refused());
            }
            Codec::Evidence(kind)
        } else if counts::can_decode(path) {
            counts::read_counts(|line| lines.next_line(line)).map_err(|_| refused())?;
            Codec::Counts
        } else if gatk_engine::sam_pileup::can_decode(path) {
            Codec::Pileup
        } else if unread_features(path).is_some() && !has_feature_index(path) {
            Codec::Unindexed
        } else if unread_features(path).is_some() {
            return Err(unread_format(path));
        } else {
            let path = java_absolute_path(path);
            return Err(Thrown::user(
                index_feature_file::Refusal::NoSuitableCodecs { path }.message(),
            ));
        };
        Ok(FeatureQueries {
            lines: read,
            vcf3: gatk_tools::feature_codec::is_vcf3(path),
            ..Self::new(path, codec, Index::beside(path)?, Vec::new())
        })
    }

    fn new(path: &str, codec: Codec, index: Option<Index>, bcf: Vec<(String, i32, i32)>) -> Self {
        FeatureQueries {
            path: path.to_string(),
            codec,
            lines: 0,
            vcf3: false,
            index,
            lookahead: LOOKAHEAD,
            cached: None,
            held: VecDeque::new(),
            bcf,
            bcf_records: VecDeque::new(),
            long: None,
        }
    }

    /// The same file with [`READS_LOOKAHEAD`].
    pub(super) fn for_reads(mut self) -> Self {
        self.lookahead = READS_LOOKAHEAD;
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
                Codec::Bed
                | Codec::IntervalList(_)
                | Codec::Table
                | Codec::Evidence(_)
                | Codec::Counts
                | Codec::Pileup => {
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

    /// `queryAndPrefetch(contig:start-end)`, for what the two below hand over.
    fn query(&mut self, contig: &str, start: i32, end: i32) -> Result<(), Thrown> {
        if let Some((cached, from, to)) = &mut self.cached {
            if cached == contig && *from <= start && end <= *to {
                *from = start;
                go_past(&mut self.held, |&(from, to, _)| {
                    (from < start).then_some(to >= start)
                });
                return Ok(());
            }
        }
        let path = &self.path;
        let index = self.index.as_mut().ok_or_else(|| unindexed(path))?;
        let unread = || unprefetched(path, (contig, start, end));
        let end = add_exact(end, self.lookahead)?;
        // The lines the codec decodes for the query, and what stopped it.
        let mut texts: Vec<String> = Vec::new();
        let read = index.read(path, (contig, start, end), &unread, &mut |block, line| {
            texts.resize(block + 1, String::new());
            texts[block].push_str(line);
            texts[block].push('\n');
            Ok(true)
        });
        self.cached = Some((contig.to_string(), start, end));
        if matches!(index, Index::Bcf) {
            return Ok(());
        }
        self.held.clear();
        let mut place = format!("at the first queried after {contig}:{start}");
        // The first feature a query gives names the contig it is taken to be on, and one on another
        // ends the block.
        let mut named = None;
        if self.vcf3 {
            for text in &mut texts {
                *text = gatk_engine::vcf3::lines(text);
            }
        }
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
                    self.held.push_back((from, to, record));
                    place = format!("just after record at: {contig}:{from}-{to}");
                }
            }
        }
        read
    }

    /// Whether [`Self::sites`] can read the file: a VCF or a BED that has an index.
    pub(super) fn have_sites(&self) -> bool {
        matches!(self.codec, Codec::Vcf(_) | Codec::Bed)
            && !matches!(self.index, None | Some(Index::Bcf))
    }

    /// Adds the sites on the lines that queries for reads within `contig:start-end` can reach.
    /// `None` where one of the lines is refused, names another contig or is not where the index has
    /// it: what becomes of it is for those queries to say.
    pub(super) fn sites(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        sites: &mut KnownSites,
    ) -> Option<()> {
        let end = add_exact(end, self.lookahead).ok()?;
        let codec = &self.codec;
        let genotypes = matches!(codec, Codec::Vcf(file) if !file.header.samples.is_empty());
        // The codec parses the genotypes of samples that are not sorted, whoever reads.
        let whole = match codec {
            Codec::Vcf(file) if !gatk_engine::feature_reader::samples_are_sorted(&file.header) => {
                Some(crate::vcf_stream::LineDecoder::new(file))
            }
            _ => None,
        };
        if self.long.is_none() {
            self.long = LongReader::beside(&self.path);
        }
        let query = (contig, start.into(), end.into());
        let read = self.long.as_mut()?.read(query, &mut |_, line| {
            let read = |decoder: &crate::vcf_stream::LineDecoder| {
                decoder.decode(line, &mut 0, true, None).is_ok()
            };
            if matches!(codec, Codec::Vcf(_)) && line.is_empty() || !whole.as_ref().is_none_or(read)
            {
                return None;
            }
            let plain = match codec {
                Codec::Vcf(_) => known_sites::plain_site_span(line, genotypes),
                _ => None,
            };
            let (from, to) = match plain {
                Some((name, from, to)) if name == contig => (from as i32, to as i32),
                _ => match codec.features(line, 0).next() {
                    None => return Some(Line::Skipped),
                    Some(Ok((name, from, to, _))) if name == contig => (from, to),
                    _ => return None,
                },
            };
            if from <= end && start <= to {
                sites.push(contig, from, to);
            }
            Some(Line::At(from.into(), to.into()))
        });
        read.map(|_| ())
    }

    /// `getValues(contig:start-end)` of a VCF: the records that overlap it, genotypes aside.
    pub(super) fn records(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<&VariantContext>, Thrown> {
        self.query(contig, start, end)?;
        if !matches!(self.index, Some(Index::Bcf)) {
            let near = self.held.iter().take_while(|(from, ..)| *from <= end);
            return Ok(near.filter_map(|(.., record)| record.as_ref()).collect());
        }
        if self.bcf_records.is_empty() {
            self.bcf_records = Self::bcf_sites(&self.path)?.1;
        }
        let (start, end) = (i64::from(start), i64::from(end));
        let over = |record: &&VariantContext| {
            record.contig == contig && record.start <= end && record.stop >= start
        };
        Ok(self.bcf_records.iter().filter(over).collect())
    }

    /// The spans of `getValues(contig:start-end)`, whatever the features are.
    pub(super) fn over(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
    ) -> Result<Vec<(i32, i32)>, Thrown> {
        self.query(contig, start, end)?;
        let near = self.held.iter().take_while(|(from, ..)| *from <= end);
        let near = near.map(|(from, to, _)| (*from, *to));
        let bcf = (self.bcf.iter())
            .filter(|(name, from, to)| name == contig && *from <= end && start <= *to)
            .map(|(_, from, to)| (*from, *to));
        Ok(near.chain(bcf).collect())
    }
}

/// `FeatureCache.trimToNewStartPosition`: `before` says of a feature that starts before the
/// position whether it reaches it.
fn go_past<T>(held: &mut VecDeque<T>, before: impl Fn(&T) -> Option<bool>) {
    let mut over = Vec::new();
    while let Some(reaches) = held.front().and_then(&before) {
        over.extend(held.pop_front().filter(|_| reaches));
    }
    while let Some(one) = over.pop() {
        held.push_front(one);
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
            Codec::Evidence(kind) => sv_evidence_text::decode(*kind, line)
                .map(|record| record.map(|one| (one.contig, one.start, one.end, None)))
                .map_err(|(class, message)| Unread(class, message, line.to_string())),
            Codec::Counts => counts::decode_line(line)
                .map(|count| count.map(|one| (one.contig, one.start, one.end, None)))
                .map_err(|error| Unread(error.java_class, error.message, line.to_string())),
            Codec::Pileup => gatk_engine::sam_pileup::decode(line)
                .map(|one| Some((one.contig, one.position, one.position, None)))
                .map_err(|error| Unread(error.java_class(), error.message(), line.to_string())),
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
            Codec::Bed
            | Codec::IntervalList(_)
            | Codec::Table
            | Codec::Evidence(_)
            | Codec::Counts
            | Codec::Pileup => {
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

/// A `FeatureInput<VariantContext>` that is a VCF: its header, and its records left in the file.
pub(super) struct VariantInput {
    pub(super) path: String,
    pub(super) file: Box<htsjdk_vcf::reader::VcfFile>,
    lines: usize,
    vcf3: bool,
    index: Option<Index>,
}

impl VariantInput {
    pub(super) fn open(path: &str) -> Result<Self, Thrown> {
        variant_type_refusal(path)?;
        let FeatureQueries {
            codec: Codec::Vcf(file),
            lines,
            vcf3,
            index,
            ..
        } = FeatureQueries::open(path)?
        else {
            unreachable!("a VCF's codec claims it");
        };
        Ok(VariantInput {
            path: path.to_string(),
            file,
            lines,
            vcf3,
            index,
        })
    }

    /// The input to be asked where the features about each driving record are, whose genotypes are
    /// what `calls` says.
    pub(super) fn queries(&mut self, calls: Calls) -> VariantQueries<'_> {
        let records = Records::new(Body::Text("".lines()), &self.file, self.lines);
        VariantQueries {
            path: &self.path,
            vcf3: self.vcf3,
            index: self.index.as_mut(),
            records: calls.of(records, &self.file),
            cached: None,
            cut: None,
            lookahead: LOOKAHEAD,
            iterates: false,
            stretch: None,
            ahead: None,
            vouched: None,
            most: HELD_TEXT,
            held: VecDeque::new(),
        }
    }
}

/// The driving VCF at `path` as the queries of a traversal of `intervals` read it: its records
/// there, once each, or the first that GATK's own readers refuse.
pub(super) fn queried_vcf(
    path: &str,
    intervals: &[gatk_engine::interval::SimpleInterval],
) -> Result<htsjdk_vcf::reader::VcfFile, BadRecord> {
    let mut input = VariantInput::open(path).map_err(BadRecord::Line)?;
    let mut queries = input.queries(Calls::Copied);
    (queries.lookahead, queries.most, queries.iterates) = (0, usize::MAX, true);
    let mut records: Vec<VariantContext> = Vec::new();
    let mut before: Option<&gatk_engine::interval::SimpleInterval> = None;
    for interval in intervals {
        let (contig, end) = (&interval.contig[..], interval.end);
        (queries.query(contig, interval.start, end)).map_err(BadRecord::Line)?;
        // The query before this one has handed over what overlaps both intervals.
        let seen = (before.replace(interval))
            .filter(|before| before.contig == interval.contig)
            .map_or(0, |before| i64::from(before.end));
        for record in (queries.found(end.into())).filter(|record| record.start > seen) {
            if let Err(error) = record.genotypes.try_get() {
                let thrown = unread_genotypes(record, error);
                return Err(BadRecord::Genotypes(Box::new(record.clone()), thrown));
            }
            records.push(record.clone());
        }
    }
    drop(queries);
    input.file.records = records;
    Ok(*input.file)
}

/// How much text of the records past a driving one is held, whatever the look-ahead covers.
const HELD_TEXT: usize = 32 << 20;

/// `FeatureDataSource.queryAndPrefetch` over a [`VariantInput`], for a variant walker. A query that
/// the last one does not answer reads the file as far as GATK's cache does, and refuses what the
/// codec refuses there; what it finds is held as text, and decoded once a driving record meets it.
pub(super) struct VariantQueries<'a> {
    path: &'a str,
    /// Its lines are put in version 4's words.
    vcf3: bool,
    index: Option<&'a mut Index>,
    records: Records<'a>,
    /// What the cache covers: from the last driving record to where the last read stopped.
    cached: Option<(String, i32, i32)>,
    /// The start of the first record of it that is not held, past `most` bytes of the others.
    cut: Option<i64>,
    lookahead: i32,
    /// Whether it stands for `FeatureIntervalIterator`.
    iterates: bool,
    stretch: Option<Stretch>,
    /// What reads ahead of the calls.
    ahead: Option<LongReader>,
    /// The one of [`Self::vouch`].
    vouched: Option<LongReader>,
    most: usize,
    /// Its records, but for those a driving record has gone past, in the file's order.
    held: VecDeque<Held>,
}

struct Held {
    start: i64,
    stop: i64,
    line: String,
    record: Option<VariantContext>,
}

/// The lines of a block compressed VCF where a caller's queries are: they come in order and read a
/// kilobase or two each, so the file is read once for the 64 kb of them, and not from the start of
/// the index's window for each.
#[derive(Default)]
struct Stretch {
    over: Option<(String, i32, i32)>,
    /// Each line's start and stop, and the furthest stop up to it, in the file's order.
    lines: Vec<(i64, i64, i64, String)>,
    long: Option<LongReader>,
    /// Whether it asks to start again where the index does not have a line where that is.
    vouched: bool,
}

impl Stretch {
    /// [`Index::read`] of `contig:start-end`, about `most` bytes of lines past it being held.
    fn read(
        &mut self,
        index: &mut Index,
        path: &str,
        (contig, start, end): (&str, i32, i32),
        unread: &dyn Fn() -> Thrown,
        most: usize,
        take: &mut dyn FnMut(usize, &str) -> Result<bool, Thrown>,
    ) -> Result<(), Thrown> {
        let within =
            |(name, from, to): &(String, i32, i32)| name == contig && *from <= start && end <= *to;
        if !self.over.as_ref().is_some_and(within) {
            let lines = &mut self.lines;
            lines.clear();
            if self.long.is_none() {
                self.long = LongReader::beside(path);
            }
            let query = (contig, start.into(), end.saturating_add(1 << 16).into());
            let (mut reach, mut text) = (0, 0);
            let read = self.long.as_mut().and_then(|long| {
                long.read(query, &mut |_, line| {
                    let (from, stop) = span_of(line)?;
                    if text > most && from > i64::from(end) {
                        return Some(Line::Last(from, stop));
                    }
                    // One before the query, or past it.
                    if from <= query.2 && query.1 <= stop {
                        text += line.len();
                        reach = stop.max(reach);
                        lines.push((from, stop, reach, line.to_string()));
                    }
                    Some(Line::At(from, stop))
                })
            });
            self.over = read.map(|to| (contig.to_string(), start, to as i32));
        }
        if self.over.is_none() {
            if self.vouched && self.long.as_ref().is_some_and(|long| long.misplaced) {
                return Err(streamed_run_restart());
            }
            // What cannot be read, or is out of place, may be past the query.
            return index.read(path, (contig, start, end), unread, take);
        }
        let (start, end) = (i64::from(start), i64::from(end));
        let first = (self.lines).partition_point(|&(_, _, reach, _)| reach < start);
        for (from, stop, _, line) in &self.lines[first..] {
            if *from > end || (*stop >= start && !take(0, line)?) {
                break;
            }
        }
        Ok(())
    }
}

impl VariantQueries<'_> {
    /// See [`FeatureQueries::for_reads`].
    pub(super) fn look_ahead_for_reads(&mut self) {
        self.lookahead = READS_LOOKAHEAD;
        self.stretch = matches!(self.index, Some(Index::BlockCompressed(_))).then(Default::default);
    }

    pub(super) fn look_ahead(&mut self, bases: i32) {
        self.lookahead = bases;
    }

    /// Has a query answer for all those within it: it asks to start again where the index does not
    /// have a line it reads where that is.
    pub(super) fn vouch(&mut self) {
        match &mut self.stretch {
            Some(stretch) => stretch.vouched = true,
            None => self.vouched = LongReader::beside(self.path),
        }
    }

    /// [`Self::query`] for a call that may not come, by a reader of its own: what the query of any
    /// call there could read has been read, was not refused and is where the index has it.
    pub(super) fn read_ahead(&mut self, contig: &str, start: i32, end: i32) -> Result<(), Thrown> {
        let far = add_exact(end, READS_LOOKAHEAD)?;
        let read = |(cached, from, to): &(String, i32, i32)| {
            cached == contig && *from <= start && far <= *to
        };
        if !self.cached.as_ref().is_some_and(read) {
            // A read that is refused leaves nothing held.
            self.cached = None;
        }
        self.lookahead = AHEAD_LOOKAHEAD;
        if self.ahead.is_none() {
            self.ahead = Some(LongReader::beside(self.path).ok_or_else(streamed_run_restart)?);
        }
        self.query(contig, start, end)
    }

    /// The query of `contig:start-end`, whose answer is in [`Self::found`].
    pub(super) fn query(&mut self, contig: &str, start: i32, end: i32) -> Result<(), Thrown> {
        match &mut self.cached {
            Some((cached, from, to)) if cached == contig && *from <= start && end <= *to => {
                *from = start;
                let covered = *to;
                if self.cut.is_some_and(|cut| cut <= i64::from(end)) {
                    self.read((contig, start, end), Some(covered))?;
                } else {
                    let start = i64::from(start);
                    go_past(&mut self.held, |held| {
                        (held.start < start).then_some(held.stop >= start)
                    });
                }
            }
            _ => self.read((contig, start, end), None)?,
        }
        for held in (self.held.iter_mut()).take_while(|held| held.start <= i64::from(end)) {
            if held.record.is_none() {
                let record = self.records.record(&held.line);
                held.record = Some(
                    record.map_err(|failure| refused_line(self.path, &held.line, failure, ""))?,
                );
            }
        }
        Ok(())
    }

    /// The records from `start` on, those up to `end` held at least. All that the cache is to cover
    /// is read, unless it is `covered`, as far as that: then nothing past what is held.
    fn read(
        &mut self,
        (contig, start, end): (&str, i32, i32),
        covered: Option<i32>,
    ) -> Result<(), Thrown> {
        let Self {
            path,
            vcf3,
            index: Some(index),
            records,
            cut,
            lookahead,
            iterates,
            stretch,
            ahead,
            vouched,
            most,
            held,
            ..
        } = self
        else {
            return Err(unindexed(self.path));
        };
        let to = covered.map_or_else(|| add_exact(end, *lookahead), Ok)?;
        held.clear();
        *cut = None;
        let mut text = 0;
        // The first feature a query gives names the contig it is taken to be on, and one on another
        // ends the block; so does one past the query.
        let mut named: Option<String> = None;
        let mut last = None;
        let span = std::cell::Cell::new(None);
        let mut take = |_: usize, line: &str| -> Result<bool, Thrown> {
            if covered.is_some() && cut.is_some() {
                return Ok(false);
            }
            let line = &*match vcf3 {
                true => gatk_engine::vcf3::line(line),
                false => line.into(),
            };
            let met = records.met(line).map_err(|failure| {
                let place = match (&named, last) {
                    (Some(name), Some((from, stop))) => {
                        format!("just after record at: {name}:{from}-{stop}")
                    }
                    _ => format!("at the first queried after {contig}:{start}"),
                };
                refused_line(path, line, failure, &place)
            })?;
            let Some(Met {
                start: from,
                stop,
                record,
            }) = met
            else {
                return Ok(true);
            };
            span.set(Some((from, stop)));
            let name = line.split('\t').next().unwrap_or_default();
            if from > i64::from(to) || named.as_ref().is_some_and(|named| named != name) {
                return Ok(false);
            }
            if stop < i64::from(start) {
                return Ok(true);
            }
            named.get_or_insert_with(|| name.to_string());
            last = Some((from, stop));
            if text > *most && from > i64::from(end) {
                cut.get_or_insert(from);
            }
            if cut.is_none() {
                text += line.len();
                held.push_back(Held {
                    start: from,
                    stop,
                    line: line.to_string(),
                    record,
                });
            }
            Ok(true)
        };
        let place = (contig, start, to);
        let unread = || match iterates {
            true => unqueried(path, (contig, start, end)),
            false => unprefetched(path, (contig, start, end)),
        };
        match (ahead, stretch) {
            (Some(ahead), _) => {
                let place = (contig, start.into(), to.into());
                let read = ahead.read(place, &mut |_, line| {
                    span.set(None);
                    take(0, line).ok()?;
                    Some(
                        span.get()
                            .map_or(Line::Skipped, |(from, to)| Line::At(from, to)),
                    )
                });
                read.ok_or_else(streamed_run_restart)?;
            }
            (None, Some(stretch)) => stretch.read(index, path, place, &unread, *most, &mut take)?,
            (None, None) => {
                if let Some(long) = vouched {
                    long.read((contig, start.into(), to.into()), &mut |_, line| {
                        Some(span_of(line).map_or(Line::Skipped, |(from, to)| Line::At(from, to)))
                    });
                    if long.misplaced {
                        return Err(streamed_run_restart());
                    }
                }
                index.read(path, place, &unread, &mut take)?
            }
        }
        self.cached = Some((contig.to_string(), start, to));
        Ok(())
    }

    /// The records the last query, which ended at `end`, found, in the file's order.
    pub(super) fn found(&self, end: i64) -> impl Iterator<Item = &VariantContext> {
        (self.held.iter())
            .take_while(move |held| held.start <= end)
            .filter_map(|held| held.record.as_ref())
    }
}

/// What the reader of the VCF at `path` throws at a `line` its codec refuses, `place` saying where.
fn refused_line(path: &str, line: &str, failure: Failure, place: &str) -> Thrown {
    match failure {
        Failure::Record(error) => {
            unread_line(Some(path), line, error.class(), error.message(), place)
        }
        Failure::Read(error) => broken_input(path, error),
    }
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
            let (class, message) = error.split_once(": ").expect("class: message");
            let class = [gatk_tools::main_entry::USER_EXCEPTION, ILLEGAL_ARGUMENT]
                .into_iter()
                .find(|known| *known == class)
                .expect("one of its two classes");
            Unread(class, message.to_string(), String::new())
        })?;
    Ok(Some((contig, start, end, None)))
}

/// The lines of a feature file, inflated when its name says that it is block compressed.
pub(super) fn lines_of(path: &str) -> std::io::Result<LineReader> {
    let file = BufReader::new(File::open(path)?);
    if !has_block_compressed_extension(path) {
        return Ok(LineReader::new(Box::new(file), false));
    }
    let text = gatk_tools::damaged_input::reader(path, file);
    Ok(LineReader::new(Box::new(BufReader::new(text)), true))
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

/// The evidence of structural variants the file holds as text.
fn evidence_kind(path: &str) -> Option<Kind> {
    let codec = gatk_tools::sv_feature_codecs::find(path)?;
    match codec.encoding {
        gatk_tools::sv_feature_codecs::Encoding::Text { .. } => Kind::of(codec.feature_type),
        gatk_tools::sv_feature_codecs::Encoding::Bci => None,
    }
}

/// The features, by their class's simple name, of a codec that asks for no more than a name.
fn unread_features(path: &str) -> Option<&'static str> {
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
    } else if ends(&[".config"]) && describes_a_table(path) {
        Some("XsvTableFeature")
    } else {
        None
    }
}

/// `XsvLocatableTableCodec.canDecode` of a `.config`: it has the nine properties of a table and the
/// file it names, beside it unless the path is absolute, can be read.
// shortcut: one `Properties.load` throws at (a malformed `\u`) describes none here, upgrade if a run
// has to say what GATK says of it.
fn describes_a_table(path: &str) -> bool {
    let bytes = std::fs::read(path).unwrap_or_default();
    let properties = super::funcotator::java_properties(&bytes).unwrap_or_default();
    let keys = [
        "src_file",
        "version",
        "origin_location",
        "preprocessing_script",
        "contig_column",
        "start_column",
        "end_column",
        "xsv_delimiter",
        "name",
    ];
    keys.iter().all(|key| properties.contains_key(*key)) && {
        let table = std::path::Path::new(path).with_file_name(&properties["src_file"]);
        table.is_file() && File::open(table).is_ok()
    }
}

/// The features of the codec that claims the file at `path`, which is no VCF's and no BED's.
pub(super) fn other_features(path: &str) -> Option<&'static str> {
    if interval_list::can_decode(path) {
        Some("Interval")
    } else if path.to_lowercase().ends_with(".table") {
        Some("TableFeature")
    } else if lines_of(path).is_ok_and(|mut lines| is_gff3(path, &mut lines)) {
        Some("Gff3Feature")
    } else {
        unread_features(path)
    }
}

/// The simple name of the feature class of the codec that claims the file, as `FeatureManager` finds
/// it.
pub(super) fn feature_type(path: &str) -> Option<&'static str> {
    use gatk_tools::feature_codec::{codec_for, Codec};
    match codec_for(path) {
        Some(Codec::Vcf) => Some("VariantContext"),
        Some(Codec::Bed) => Some("BEDFeature"),
        None => other_features(path),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// A query finds what a scan of the records does, through either index, however little text past
    /// it is held and however far it looks ahead.
    #[test]
    fn a_query_finds_what_a_scan_does() {
        let mut text = "##fileformat=VCFv4.2\n\
                        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n\
                        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            .to_string();
        for contig in ["1", "2"] {
            for index in 0..400 {
                let start = 1 + 700 * index;
                // One in nine reaches over the twenty that follow it.
                let end = start + if index % 9 == 0 { 14_000 } else { index % 5 };
                text += &format!("{contig}\t{start}\t.\tA\t<DEL>\t.\t.\tEND={end}\n");
            }
        }
        let whole = gatk_engine::feature_reader::read_vcf(&text)
            .unwrap()
            .records;
        let directory = std::env::temp_dir().join(format!("gatk-side-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        for name in ["side.vcf", "side.vcf.gz"] {
            let path = directory.join(name).to_string_lossy().into_owned();
            if name.ends_with(".gz") {
                let mut writer = htsjdk_bgzf::BgzfWriter::new(File::create(&path).unwrap());
                writer.write_all(text.as_bytes()).unwrap();
                writer.finish().unwrap();
            } else {
                std::fs::write(&path, &text).unwrap();
            }
            let indexed = crate::run(&["IndexFeatureFile".into(), "-I".into(), path.clone()]);
            assert_eq!(indexed.status, 0, "{}", indexed.stderr);
            let ways = [HELD_TEXT, 3000, 0].map(|most| [(most, false), (most, true)]);
            for (most, for_reads) in ways.concat() {
                let mut input = VariantInput::open(&path).ok().unwrap();
                let mut queries = input.queries(Calls::Read);
                queries.most = most;
                if for_reads {
                    queries.look_ahead_for_reads();
                }
                for contig in ["1", "2", "3"] {
                    for start in (1..300_000).step_by(1_234) {
                        let end = start + start % 900;
                        assert!(queries.query(contig, start, end).is_ok());
                        let found: Vec<_> = queries.found(end.into()).collect();
                        let (from, to) = (i64::from(start), i64::from(end));
                        let expected: Vec<_> = (whole.iter())
                            .filter(|record| record.contig == contig)
                            .filter(|record| record.start <= to && record.stop >= from)
                            .collect();
                        let way = format!("{name} {most} {for_reads}");
                        assert_eq!(found, expected, "{way} {contig}:{start}-{end}");
                    }
                }
            }
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
