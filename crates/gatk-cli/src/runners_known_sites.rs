//! `--known-sites` read through their indexes, a window at a time, as the reads reach it.
//!
//! GATK asks each file for the sites around every read. Reading the files whole before the first
//! read instead cost a scattered run all of dbSNP for its one shard, and 8 bytes of memory a site,
//! half a gigabyte of them for dbSNP over a genome.

use super::*;
use gatk_tools::base_recalibrator::KnownSites;
use htsjdk_bgzf::BgzfReader;
use htsjdk_tribble::bed::{self, StartOffset};
use htsjdk_tribble::index::TribbleIndex;
use htsjdk_tribble::tabix_reader::{latin1, TabixReadError, TabixReader};
use htsjdk_vcf::reader::VcfFile;
use std::borrow::Cow;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

const NUMBER_FORMAT: &str = "java.lang.NumberFormatException";
const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";

/// The files of `--known-sites`, in order, opened as `FeatureManager` opens them.
pub(super) struct IndexedSites {
    files: Mutex<Vec<SitesFile>>,
    damaged: AtomicBool,
}

struct SitesFile {
    path: String,
    /// The header and its line count; `None` for a BED.
    header: Option<(VcfFile, usize)>,
    /// `None` without an index, which refuses the first read's query.
    lines: Option<Lines>,
}

enum Lines {
    /// The `.tbi` is an empty file, which htsjdk reads as an index of no contig.
    Unnamed,
    Tabix(Box<TabixReader<BufReader<std::fs::File>>>),
    Tribble(TribbleIndex, BufReader<std::fs::File>),
}

impl IndexedSites {
    pub(super) fn open(paths: &[String]) -> Result<Self, Thrown> {
        let files = paths.iter().map(|path| SitesFile::open(path));
        Ok(Self {
            files: Mutex::new(files.collect::<Result<_, _>>()?),
            damaged: AtomicBool::new(false),
        })
    }

    /// The first file with no index, which is the one the first read's queries refuse.
    pub(super) fn unindexed(&self) -> Option<String> {
        let files = self.files.lock().expect("no other thread yet");
        let unindexed = files.iter().find(|file| file.lines.is_none());
        unindexed.map(|file| file.path.clone())
    }

    /// The known sites that overlap `contig:start-end`.
    pub(super) fn window(&self, contig: &str, start: i32, end: i32) -> Arc<KnownSites> {
        let mut sites = KnownSites::default();
        let mut files = self.files.lock().expect("a counting thread panicked");
        for file in files.iter_mut() {
            if file.query(contig, start, end, &mut 0, &mut sites).is_err() {
                self.damaged.store(true, Ordering::Relaxed);
            }
        }
        sites.sort();
        Arc::new(sites)
    }

    /// Whether a window ended at a line that does not decode, and so may lack sites.
    pub(super) fn damaged(&self) -> bool {
        self.damaged.load(Ordering::Relaxed)
    }

    /// The sites GATK reads for reads on `spans`, or its refusal of a damaged file: its queries
    /// are narrower than a window, so they may never reach the line that ended one. A read outside
    /// the span last asked for is a new query, `ahead` bases past the read's end
    /// (`FeatureDataSource.queryAndPrefetch`).
    pub(super) fn as_gatk_asks(
        &self,
        spans: impl Iterator<Item = (String, i32, i32)>,
        ahead: i32,
    ) -> Result<Arc<KnownSites>, Thrown> {
        let mut files = self.files.lock().expect("a counting thread panicked");
        // Each file's cached span, and the lines its one codec has counted.
        let mut caches: Vec<_> = files
            .iter()
            .map(|file| {
                let lines = file.header.as_ref().map_or(0, |(_, lines)| *lines);
                ((String::new(), 0, 0), lines)
            })
            .collect();
        let mut sites = KnownSites::default();
        for (contig, start, end) in spans {
            for (file, (cached, counted)) in files.iter_mut().zip(&mut caches) {
                if cached.0 == contig && start >= cached.1 && end <= cached.2 {
                    cached.1 = start;
                    continue;
                }
                let end = end.saturating_add(ahead);
                file.query(&contig, start, end, counted, &mut sites)?;
                *cached = (contig.clone(), start, end);
            }
        }
        sites.sort();
        Ok(Arc::new(sites))
    }
}

impl SitesFile {
    fn open(path: &str) -> Result<Self, Thrown> {
        use gatk_tools::feature_codec::{codec_for, Codec};
        let uri = gatk_tools::gatk_path::file_uri(path);
        let cannot_read = |_| {
            Thrown::user(format!(
                "Couldn't read file {uri}. Error was: It doesn't exist."
            ))
        };
        let mut file = BufReader::new(std::fs::File::open(path).map_err(cannot_read)?);
        let codec = codec_for(path).ok_or_else(|| {
            Thrown::user(format!(
                "Cannot read {uri} because no suitable codecs found"
            ))
        })?;
        if crate::bcf::is_bcf(path) {
            return Err(Thrown::non_user(
                PORT_LIMITATION,
                format!(
                    "{path} is a BCF, which GATK takes as known sites and this port does not. This \
                     message is the port's own and not GATK's."
                ),
            ));
        }
        // The Spark tools' `JoinReadsWithVariants` opens each one untagged; `BaseRecalibrator`'s are
        // `FeatureInput`s, already refused by the dispatcher with their tags.
        feature_index_refusal(&absolute_path(path), path)?;
        let not_opened = || {
            let message = format!("Error initializing feature reader for path {path}");
            Thrown::non_user(GATK_EXCEPTION, message)
        };
        let zipped = gatk_tools::read_walker_refusal::is_block_compressed(
            file.fill_buf().map_err(cannot_read)?,
        );
        let header = if codec == Codec::Bed {
            None
        } else if zipped {
            Some(header_of(BgzfReader::new(&mut file)).ok_or_else(not_opened)?)
        } else {
            Some(header_of(&mut file).ok_or_else(not_opened)?)
        };
        let lines = match std::fs::read(index_feature_file::default_output(path)) {
            Err(_) => None,
            Ok(index) if zipped && index.is_empty() => Some(Lines::Unnamed),
            Ok(index) if zipped => {
                file.rewind().map_err(cannot_read)?;
                let input = TabixReader::new(BgzfReader::new(file), &index).map_err(|error| {
                    if is_cut(&error) {
                        let index = index_feature_file::default_output(&absolute_path(path));
                        let class = "htsjdk.samtools.FileTruncatedException";
                        Thrown::non_user(class, format!("Premature end of file: {index}"))
                    } else {
                        not_opened()
                    }
                })?;
                Some(Lines::Tabix(Box::new(input)))
            }
            Ok(index) => {
                let read = TribbleIndex::read(&index).map_err(|_| unread_index(&index))?;
                Some(Lines::Tribble(read, file))
            }
        };
        Ok(Self {
            path: path.to_string(),
            header,
            lines,
        })
    }

    /// Adds the sites on the lines a query for `contig:start-end` reads, and the lines to
    /// `counted`. Refused as the feature readers refuse the first line they cannot decode.
    fn query(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        counted: &mut usize,
        sites: &mut KnownSites,
    ) -> Result<(), Thrown> {
        let Some(lines) = &mut self.lines else {
            return Ok(());
        };
        let (path, header) = (&self.path, &self.header);
        let tabix = matches!(lines, Lines::Tabix(_));
        // The first feature a query gives names the contig it is taken to be on, and one on another
        // ends the block.
        let mut named: Option<String> = None;
        let (mut last, mut refused) = (None, None);
        let read = lines.each(contig, start, end, |line| {
            if refused.is_some() {
                return false;
            }
            match site(line, header, *counted) {
                Ok(None) => true,
                Ok(Some((name, from, to))) => {
                    *counted += 1;
                    if from > end || named.as_ref().is_some_and(|named| *named != name) {
                        return false;
                    }
                    if to >= start {
                        named.get_or_insert_with(|| name.into_owned());
                        sites.push(contig, from, to);
                        last = Some((from, to));
                    }
                    true
                }
                Err((NUMBER_FORMAT, _)) => {
                    let message = if tabix {
                        format!("Error parsing line: {line}, for input source: {path}")
                    } else {
                        let place = match last {
                            None => format!("at the first queried after {contig}:{start}"),
                            Some((from, to)) => {
                                format!("just after record at: {contig}:{from}-{to}")
                            }
                        };
                        format!(
                            "Error parsing LineIteratorImpl(SynchronousLineReader) {place}, for \
                             input source: {path}"
                        )
                    };
                    let class = "htsjdk.tribble.TribbleException$MalformedFeatureFile";
                    refused = Some(Thrown::non_user(class, message));
                    false
                }
                Err((class, mut message)) => {
                    if class.starts_with("htsjdk.tribble.") {
                        message += &format!(", for input source: {path}");
                    }
                    refused = Some(Thrown::non_user(class, message));
                    false
                }
            }
        });
        match (refused, read) {
            (Some(refused), _) => Err(refused),
            (None, Ok(())) => Ok(()),
            (None, Err(TabixReadError::Io(_))) => Err(Thrown::non_user(
                GATK_EXCEPTION,
                format!("Error querying file {path} over interval {contig}:{start}-{end}"),
            )),
            (None, Err(error)) => Err(Thrown::non_user(NUMBER_FORMAT, error.message())),
        }
    }
}

impl Lines {
    /// Hands `take` the lines a query for `contig:start-end` reads, until it answers `false`.
    fn each(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        mut take: impl FnMut(&str) -> bool,
    ) -> Result<(), TabixReadError> {
        let mut take = |line: &[u8]| {
            let line = std::str::from_utf8(line).map_or_else(|_| latin1(line).into(), Cow::from);
            take(&line)
        };
        match self {
            Lines::Unnamed => {}
            Lines::Tabix(input) => {
                for line in input.query_name(contig, start - 1, end) {
                    if !take(&line?) {
                        break;
                    }
                }
            }
            Lines::Tribble(index, input) => {
                // A contig the index does not name has no sites.
                for block in index.blocks(contig, start - 1, end).unwrap_or_default() {
                    input.seek(SeekFrom::Start(block.start as u64))?;
                    let mut input = input.take(block.size as u64);
                    let mut line = Vec::new();
                    while input.read_until(b'\n', &mut line)? > 0 {
                        let ending = line.iter().rev().take_while(|b| b"\r\n".contains(b));
                        line.truncate(line.len() - ending.count());
                        if !take(&line) {
                            break;
                        }
                        line.clear();
                    }
                }
            }
        }
        Ok(())
    }
}

/// Whether a `.tbi` ends inside a block.
fn is_cut(error: &TabixReadError) -> bool {
    use htsjdk_bgzf::read::BgzfError;
    let TabixReadError::Io(error) = error else {
        return false;
    };
    let inner = error.get_ref().and_then(|inner| inner.downcast_ref());
    matches!(inner, Some(BgzfError::PrematureEnd))
}

/// `IndexFactory.loadIndex` of an `.idx` it cannot read.
fn unread_index(index: &[u8]) -> Thrown {
    let field = |at: usize| Some(i32::from_le_bytes(index.get(at..at + 4)?.try_into().ok()?));
    let (class, message) = match (field(0), field(4)) {
        (Some(htsjdk_tribble::index::MAGIC_NUMBER), Some(1 | 2)) => (
            "htsjdk.tribble.TribbleException",
            "Failed to create index from stream.".to_string(),
        ),
        (Some(magic), Some(kind)) => (
            "htsjdk.tribble.TribbleException$UnableToCreateCorrectIndexType",
            format!("Unknown index type.  magic number: 0x{magic:x}; type {kind}"),
        ),
        _ => (
            "htsjdk.tribble.TribbleException",
            "Problem detecting index type".to_string(),
        ),
    };
    Thrown::non_user(class, message)
}

/// The header a VCF starts with and how many lines it has, as `readActualHeader` reads it: up to
/// `#CHROM`, or to the first line that is no header line, which refuses the file.
fn header_of(mut input: impl BufRead) -> Option<(VcfFile, usize)> {
    let (mut head, mut lines, mut last) = (Vec::new(), 0, 0);
    while input.read_until(b'\n', &mut head).ok()? > 0 {
        lines += 1;
        if !head[last..].starts_with(b"##") {
            break;
        }
        last = head.len();
    }
    let head = String::from_utf8(head).unwrap_or_else(|bad| latin1(bad.as_bytes()));
    Some((htsjdk_vcf::reader::read_vcf(&head).ok()?, lines))
}

type Site<'l> = (Cow<'l, str>, i32, i32);

/// The contig and span of the site on `line`, the `counted + 1`st its codec decodes; `None` for a
/// line it skips, and its class and message for one it refuses.
///
/// `BEDCodec` has `StartOffset.ONE`: the file is half-open and zero-based and the locus it decodes
/// to is neither.
fn site<'l>(
    line: &'l str,
    header: &Option<(VcfFile, usize)>,
    counted: usize,
) -> Result<Option<Site<'l>>, (&'static str, String)> {
    let Some((file, _)) = header else {
        let feature = bed::decode(line, StartOffset::One).map_err(|e| (e.class(), e.message()))?;
        return Ok(feature.map(|site| (site.contig.into(), site.start, site.end)));
    };
    if let Some((contig, start, stop)) = plain_site_span(line, !file.header.samples.is_empty()) {
        return Ok(Some((contig.into(), start as i32, stop as i32)));
    }
    let record =
        htsjdk_vcf::record_parse::decode_line(line, &file.header, counted, file.codec_version)
            .map_err(|error| (error.class(), error.message().to_string()))?;
    // `Integer.valueOf`: `decode_line` takes places no int holds.
    let place = |place: i64, wrong: &str| {
        i32::try_from(place).map_err(|_| {
            let line = counted + 1;
            let malformed = "The provided VCF file is malformed at approximately line number";
            (
                "htsjdk.tribble.TribbleException",
                format!("{malformed} {line}: {wrong}"),
            )
        })
    };
    let Some(site) = record.map(|record| record.variant) else {
        return Ok(None);
    };
    let not_a_start = format!(
        "{} is not a valid start position in the VCF format",
        site.start
    );
    let start = place(site.start, &not_a_start)?;
    let stop = place(site.stop, "the END value in the INFO field is not valid")?;
    Ok(Some((site.contig.into(), start, stop)))
}

/// The span `decode_line` gives a site line that it can be shown to accept, without building the
/// record: decoding every INFO field of dbSNP's 1.4 million lines at chr20 was most of the CPU
/// spent before counting. `None` for any line this cannot vouch for, which `decode_line` then
/// decodes or refuses with its own message.
///
/// Vouched for, check by check against `decode_line` on a file without samples: exactly eight
/// non-empty columns (so the splitter's condensing never applies), a `POS` that parses, any `ID`,
/// a `QUAL` that is `.` or parses, a `FILTER` other than `0`, an INFO without a space and without
/// an `END` key (the one key that moves the stop), a reference of `ACGTN` in either case and
/// alternates of upper-case `ACGTN`, none equal to the reference or to another. The stop is then
/// the record's: the start plus the reference's length, less one.
///
/// With `genotypes` the header names samples, and a line has a FORMAT after its INFO: what follows
/// is not looked at, as the codec parses genotypes only when they are asked for.
fn plain_site_span(line: &str, genotypes: bool) -> Option<(&str, i64, i64)> {
    let plain = |allele: &[u8], any_case: bool| {
        !allele.is_empty()
            && allele.iter().all(|&base| {
                let base = if any_case {
                    base.to_ascii_uppercase()
                } else {
                    base
                };
                matches!(base, b'A' | b'C' | b'G' | b'T' | b'N')
            })
    };
    if line.starts_with('#') {
        return None;
    }
    let mut columns = line.split('\t');
    let mut next = || columns.next().filter(|column| !column.is_empty());
    let (contig, pos, _id, reference, alternates, qual, filter, info) = (
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
    );
    if columns.next().is_some() != genotypes {
        return None;
    }
    let start = i64::from(pos.parse::<i32>().ok()?);
    if qual != "." && qual.parse::<f64>().is_err() {
        return None;
    }
    if filter == "0" || info.contains(' ') {
        return None;
    }
    if info
        .split(';')
        .any(|field| field.split('=').next() == Some("END"))
    {
        return None;
    }
    if !plain(reference.as_bytes(), true) {
        return None;
    }
    let mut seen: Vec<&[u8]> = Vec::new();
    for alternate in alternates.split(',') {
        let alternate = alternate.as_bytes();
        if !plain(alternate, false)
            || alternate.eq_ignore_ascii_case(reference.as_bytes())
            || seen.contains(&alternate)
        {
            return None;
        }
        seen.push(alternate);
    }
    Some((contig, start, start + reference.len() as i64 - 1))
}

#[cfg(test)]
mod tests {
    use super::plain_site_span;

    /// Every line the fast path vouches for, `decode_line` decodes to the same span. The lines are
    /// the cases each check is there for; `GATK_RS_KNOWN_SITES_CHECK` names a real VCF (dbSNP, say)
    /// to hold every one of its lines to the same rule.
    #[test]
    fn a_span_vouched_for_is_the_decoded_records() {
        const HEADER: &str = "##fileformat=VCFv4.2\n\
            ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
            ##INFO=<ID=F,Number=0,Type=Flag,Description=\"Flag\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let crafted = [
            ("chr20\t100\trs1\tA\tC\t.\tPASS\tF;X=1", true),
            ("chr20\t100\t.\tACGT\tA,AC\t30.5\t.\t.", true),
            ("chr20\t100\t.\tacgn\tA\t1e3\tq10;s50\tX=a,b", true),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tXEND=5", true),
            ("chr20\t100\t.\tA\ta\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tEND=500", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tF;END", false),
            ("chr20\t100\t.\tA\t.\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tA\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC,C\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\t<DEL>\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\t*\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\t0\t.", false),
            ("chr20\t100\t.\tA\tC\tabc\tPASS\t.", false),
            ("chr20\tx\t.\tA\tC\t.\tPASS\t.", false),
            ("chr20\t4294967396\t.\tA\tC\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\t.\textra", false),
            ("chr20\t100\t\tA\tC\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tX=a b", false),
            ("#chr20\t100\t.\tA\tC\t.\tPASS\t.", false),
        ];
        let file = htsjdk_vcf::reader::read_vcf(HEADER).expect("the header parses");
        for (line, vouched) in crafted {
            assert_eq!(plain_site_span(line, false).is_some(), vouched, "{line}");
            agrees(line, &file);
        }
        // With a sample, FORMAT and whatever follows it is not read.
        let sampled = HEADER.replace("INFO\n", "INFO\tFORMAT\ts\n");
        let sampled = htsjdk_vcf::reader::read_vcf(&sampled).expect("the header parses");
        for (columns, vouched) in [("", false), ("\tGT\t0/1", true), ("\tGT\t0/9", true)] {
            let line = format!("chr20\t100\t.\tA\tC\t.\tPASS\t.{columns}");
            assert_eq!(plain_site_span(&line, true).is_some(), vouched, "{line}");
            agrees(&line, &sampled);
        }
        if let Ok(path) = std::env::var("GATK_RS_KNOWN_SITES_CHECK") {
            let text = std::fs::read_to_string(&path).expect("the file reads");
            let file = htsjdk_vcf::reader::read_vcf(
                &text
                    .lines()
                    .take_while(|line| line.starts_with('#'))
                    .map(|line| format!("{line}\n"))
                    .collect::<String>(),
            )
            .expect("the header parses");
            let (mut lines, mut vouched) = (0, 0);
            for line in text.lines().filter(|line| !line.starts_with('#')) {
                lines += 1;
                vouched += usize::from(agrees(line, &file));
            }
            println!("{path}: {vouched} of {lines} lines vouched for, every one as decoded");
        }
    }

    /// Whether the fast path vouched for `line`; panics if it did and `decode_line` disagrees.
    fn agrees(line: &str, file: &htsjdk_vcf::reader::VcfFile) -> bool {
        let Some((contig, start, stop)) = plain_site_span(line, !file.header.samples.is_empty())
        else {
            return false;
        };
        let decoded =
            htsjdk_vcf::record_parse::decode_line(line, &file.header, 1, file.codec_version)
                .unwrap_or_else(|error| panic!("{line}: vouched for, refused with {error:?}"))
                .unwrap_or_else(|| panic!("{line}: vouched for, skipped"));
        let record = decoded.variant;
        assert_eq!(
            (record.contig.as_str(), record.start, record.stop),
            (contig, start, stop),
            "{line}"
        );
        true
    }
}
