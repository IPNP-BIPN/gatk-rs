//! Where the index beside a file says that its lines are.
//!
//! GATK asks an indexed file about a kilobase or two at a time, and each time reads only the blocks
//! the index names, up to the first line past the query. The port reads a long stretch once instead.
//! The two find the same features while the lines are in order, each where the index has it. They do
//! not under an index made before the file was edited: a query misses a line that has moved, and
//! those behind one that starts too far ahead. So a long read looks at each line's place here, and
//! what it cannot vouch for is asked again query by query.

use crate::vcf_stream::LineReader;
use gatk_engine::interval::SimpleInterval;
use gatk_tools::feature_codec::Codec;
use htsjdk_bgzf::read::BgzfReader;
use htsjdk_tribble::index::{Block, ChrIndex, IntervalChrIndex, TribbleIndex};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::sync::mpsc::Receiver;
use std::sync::Arc;

/// A tabix window's bases, as a shift.
const WINDOW: i64 = 14;
/// The last window tabix's bins have.
const LAST_WINDOW: i64 = (1 << 15) - 1;
/// The first bin of each level, and how many of its bins' bits the level's bin covers.
const LEVELS: [(i64, i64); 6] = [(0, 15), (1, 12), (9, 9), (73, 6), (585, 3), (4681, 0)];

/// A contig of a `.tbi`: each bin's chunks, from a virtual offset to another, and the offset of the
/// first line over each window, 0 for an empty one.
pub(crate) struct TabixContig {
    bins: HashMap<i64, Vec<(u64, u64)>>,
    pub(crate) windows: Vec<u64>,
}

impl TabixContig {
    /// What a query that starts in `window` leaves out: the chunks that end there or before.
    fn floor(&self, window: i64) -> u64 {
        let last = self.windows.len().checked_sub(1);
        last.map_or(0, |last| self.windows[last.min(window as usize)])
    }

    /// The chunks of a query that is within `windows`, in no order.
    fn chunks(&self, (from, to): (i64, i64)) -> impl Iterator<Item = (u64, u64)> + '_ {
        let floor = self.floor(from);
        (LEVELS.iter())
            .flat_map(move |(first, shift)| first + (from >> shift)..=first + (to >> shift))
            .filter_map(|bin| self.bins.get(&bin))
            .flatten()
            .copied()
            .filter(move |(_, end)| floor < *end)
    }

    /// Whether every query of a base from the first to the last of these windows reads the line at
    /// `offset`: from which offset up to which other it does.
    fn names(&self, (from, to): (i64, i64), offset: u64) -> Option<(u64, u64)> {
        let within = |(start, end): &(u64, u64)| (*start..*end).contains(&offset);
        // The bin the line would be in, then the wider ones: each is read for all of its windows.
        let floor = (from..=to).map(|window| self.floor(window)).max()?;
        let whole = (LEVELS.iter().rev())
            .filter(|(_, shift)| from >> shift == to >> shift)
            .filter_map(|(first, shift)| self.bins.get(&(first + (from >> shift))))
            .flatten()
            .find(|chunk| floor < chunk.1 && within(chunk));
        let each = || (from..=to).all(|at| self.chunks((at, at)).any(|chunk| within(&chunk)));
        (whole.copied()).or_else(|| each().then_some((offset, offset + 1)))
    }
}

fn window(base: i64) -> i64 {
    ((base - 1).max(0) >> WINDOW).min(LAST_WINDOW)
}

/// The contigs of the `.tbi` at `index`, in the order its file holds them.
///
/// shortcut: a hand parse of the `.tbi`, since the htsjdk-rs pin's reader keeps the chunks and the
/// offsets to itself; htsjdk-rs #327 (perf/sprint-io) hands them over, and the pin bump replaces
/// this.
pub(crate) fn tabix_contigs(index: &str) -> Option<Vec<(String, TabixContig)>> {
    let mut bytes = Vec::new();
    BgzfReader::new(File::open(index).ok()?)
        .read_to_end(&mut bytes)
        .ok()?;
    let mut at = 0usize;
    let mut take = |n: usize| -> Option<&[u8]> {
        let slice = bytes.get(at..at.checked_add(n)?)?;
        at += n;
        Some(slice)
    };
    let int = |slice: &[u8]| i32::from_le_bytes(slice.try_into().expect("four bytes"));
    let long = |slice: &[u8]| u64::from_le_bytes(slice.try_into().expect("eight bytes"));
    if take(4)? != b"TBI\x01" {
        return None;
    }
    let references = int(take(4)?);
    // format, col_seq, col_beg, col_end, meta, skip
    take(24)?;
    let names_length = usize::try_from(int(take(4)?)).ok()?;
    let names: Vec<&str> = std::str::from_utf8(take(names_length)?)
        .ok()?
        .split('\0')
        .filter(|name| !name.is_empty())
        .collect();
    if usize::try_from(references).ok()? != names.len() {
        return None;
    }
    let mut contigs = Vec::with_capacity(names.len());
    for name in names {
        let mut bins = HashMap::new();
        for _ in 0..int(take(4)?) {
            let bin = int(take(4)?).into();
            let chunks = usize::try_from(int(take(4)?)).ok()?;
            let (chunks, _) = take(chunks.checked_mul(16)?)?.as_chunks::<16>();
            let chunks = (chunks.iter()).map(|chunk| (long(&chunk[..8]), long(&chunk[8..])));
            bins.insert(bin, chunks.collect());
        }
        let windows = usize::try_from(int(take(4)?)).ok()?;
        let (windows, _) = take(windows.checked_mul(8)?)?.as_chunks::<8>();
        let windows = windows.iter().map(|window| long(window)).collect();
        contigs.push((name.to_string(), TabixContig { bins, windows }));
    }
    Some(contigs)
}

enum Contig {
    Tabix(TabixContig),
    Linear(ChrIndex),
    Tree(IntervalChrIndex),
}

/// The index beside a file: tabix's, whose offsets are virtual, or Tribble's.
pub(crate) struct Places {
    contigs: HashMap<String, Contig>,
    tabix: bool,
}

impl Places {
    /// The index at `index`, `None` for one that cannot be read.
    pub(crate) fn read(index: &str) -> Option<Self> {
        if index.ends_with(".tbi") {
            let contigs = tabix_contigs(index)?.into_iter();
            let contigs = contigs.map(|(name, contig)| (name, Contig::Tabix(contig)));
            return Some(Places {
                contigs: contigs.collect(),
                tabix: true,
            });
        }
        let index = TribbleIndex::read(&std::fs::read(index).ok()?).ok()?;
        let linear = index.contigs.into_iter();
        let linear = linear.map(|contig| (contig.name.clone(), Contig::Linear(contig)));
        let trees = index.interval_contigs.into_iter();
        // The file holds them in the tree's order.
        let trees = trees.map(|mut contig| {
            (contig.intervals).sort_by_key(|interval| interval.block.start);
            (contig.name.clone(), Contig::Tree(contig))
        });
        Some(Places {
            contigs: linear.chain(trees).collect(),
            tabix: false,
        })
    }
}

impl Contig {
    /// Whether every query of a base from `first` to `last` reads the line at `offset`: from which
    /// offset up to which other it reads those over the same windows of tabix's.
    fn names(&self, (first, last): (i64, i64), offset: u64) -> Option<(u64, u64)> {
        let at = offset as i64;
        let named = match self {
            Contig::Tabix(contig) => return contig.names((window(first), window(last)), offset),
            // The blocks a query reads are one: from the first it could need to its last base's.
            Contig::Linear(contig) => {
                let block = |base: i64| contig.blocks_for(base as i32 - 1, base as i32).pop();
                block(last).is_some_and(|block| block.start <= at)
                    && block(first).is_some_and(|block| at < block.start + block.size)
            }
            // In the order of their blocks, see [`Places::read`].
            Contig::Tree(contig) => {
                let next =
                    (contig.intervals).partition_point(|interval| interval.block.start <= at);
                next.checked_sub(1).is_some_and(|at_most| {
                    let interval = &contig.intervals[at_most];
                    at < interval.block.start + interval.block.size
                        && i64::from(interval.start) <= first
                        && last <= i64::from(interval.end)
                })
            }
        };
        named.then_some((offset, offset + 1))
    }

    /// The blocks a query of `start` to `end` reads, through Tribble's index.
    fn blocks(&self, (start, end): (i64, i64)) -> Vec<Block> {
        match self {
            Contig::Linear(contig) => contig.blocks_for(start as i32 - 1, end as i32),
            Contig::Tree(contig) => contig.blocks_for(start as i32 - 1, end as i32),
            Contig::Tabix(_) => Vec::new(),
        }
    }

    /// Where the lines begin that queries from `start` on read, through tabix.
    fn begin(&self, start: i64) -> Option<u64> {
        let Contig::Tabix(contig) = self else {
            return None;
        };
        let at = window(start);
        let later = contig.windows.iter().skip(at as usize + 1);
        (contig.chunks((at, at)))
            .map(|(from, _)| from)
            .chain(later.copied().find(|offset| *offset != 0))
            .min()
    }

    /// Where the chunks begin that a query within `start` to `end` reads after `offset`.
    fn after(&self, (start, end): (i64, i64), offset: u64) -> Vec<u64> {
        let Contig::Tabix(contig) = self else {
            return Vec::new();
        };
        (contig.chunks((window(start), window(end))))
            .map(|(from, _)| from)
            .filter(|from| *from > offset)
            .collect()
    }
}

/// What a long read makes of a line.
pub(crate) enum Line {
    /// It holds no feature.
    Skipped,
    /// A feature's first and last base.
    At(i64, i64),
    /// The same, for the last line to read.
    Last(i64, i64),
}

/// A file read a stretch at a time, for the queries that are within one.
pub(crate) struct LongReader {
    places: Arc<Places>,
    text: Text,
    /// What a start on a line lacks to be the first base: 1 in a BED.
    before: i64,
    /// The contig and start of the line at an offset, of those looked at for [`Places::after`].
    heads: HashMap<u64, Option<(String, i64)>>,
    /// Whether the last [`Self::read`] met a line out of its place.
    pub(crate) misplaced: bool,
}

enum Text {
    Plain(File),
    BlockCompressed(Box<BgzfReader<BufReader<File>>>),
}

impl LongReader {
    /// The file at `path` and the index beside it, `None` where either cannot be read.
    pub(crate) fn beside(path: &str) -> Option<Self> {
        let index = gatk_tools::index_feature_file::default_output(path);
        Self::open(path, Arc::new(Places::read(&index)?))
    }

    /// The file at `path`, whose index says the `places`.
    pub(crate) fn open(path: &str, places: Arc<Places>) -> Option<Self> {
        let file = File::open(path).ok()?;
        let text = if places.tabix {
            Text::BlockCompressed(Box::new(BgzfReader::new(BufReader::new(file))))
        } else {
            Text::Plain(file)
        };
        let bed = gatk_tools::feature_codec::codec_for(path) == Some(Codec::Bed);
        Some(LongReader {
            places,
            text,
            before: bed.into(),
            heads: HashMap::new(),
            misplaced: false,
        })
    }

    /// Every line that a query within `contig:start-end` can find a feature on, in the file's order,
    /// up to the first past it, which `take` is handed too, each with its offset. The answer is how
    /// far that reaches: to `end`, or to the base before the line `take` stopped at. `None` where
    /// `take` does not say where a line's feature is, or where the queries might find something else.
    pub(crate) fn read(
        &mut self,
        (contig, start, end): (&str, i64, i64),
        take: &mut dyn FnMut(u64, &str) -> Option<Line>,
    ) -> Option<i64> {
        let mut last = 0;
        let mut to = end;
        self.misplaced = false;
        // A contig the index does not name has no line.
        let Some(place) = self.places.contigs.get(contig) else {
            return Some(end);
        };
        let misplaced = &mut self.misplaced;
        // The windows of a line, and between which offsets those over them are in their place.
        let mut named = ((0, 0), (0, 0));
        // Whether to go on, `None` for a line that is out of place.
        let mut met = |line: &str, offset: u64| -> Option<bool> {
            let (from, stop, over) = match take(offset, line)? {
                Line::Skipped => return Some(true),
                Line::At(from, stop) => (from, stop, false),
                Line::Last(from, stop) => (from, stop, true),
            };
            let stop = stop.max(from);
            let windows = (window(from), window(stop));
            if windows != named.0 || !(named.1 .0..named.1 .1).contains(&offset) {
                let range = place.names((from, stop), offset);
                named = (windows, range.unwrap_or_default());
            }
            if from < last || named.1 == (0, 0) {
                *misplaced = true;
                return None;
            }
            last = from;
            if over {
                to = to.min(from - 1);
            }
            Some(!over && from <= end)
        };
        let reader = match &mut self.text {
            Text::Plain(file) => {
                let mut line = Vec::new();
                for block in place.blocks((start, end)) {
                    let mut offset = block.start as u64;
                    file.seek(SeekFrom::Start(offset)).ok()?;
                    let mut text = BufReader::new(Read::take(&mut *file, block.size as u64));
                    loop {
                        line.clear();
                        let read = gatk_engine::vcf_text::read_line(&mut text, &mut line).ok()?;
                        if read == 0 {
                            break;
                        }
                        let end = line.strip_suffix(b"\n").unwrap_or(&line);
                        let end = end.strip_suffix(b"\r").unwrap_or(end);
                        if !met(&String::from_utf8_lossy(end), offset)? {
                            break;
                        }
                        offset += read as u64;
                    }
                }
                return Some(to);
            }
            Text::BlockCompressed(reader) => reader,
        };
        let mut offset = 0;
        if let Some(from) = place.begin(start) {
            reader.seek_virtual(from).ok()?;
            let mut line = Vec::new();
            loop {
                offset = reader.virtual_pos();
                line.clear();
                gatk_engine::vcf_text::read_line(reader, &mut line).ok()?;
                // `TabixReader` leaves out a last line that nothing ends.
                if line.pop() != Some(b'\n') {
                    break;
                }
                if matches!(line.first(), None | Some(b'#')) {
                    continue;
                }
                let on = (line.strip_prefix(contig.as_bytes()))
                    .is_some_and(|rest| rest.first() == Some(&b'\t'));
                if !on || !met(&gatk_engine::vcf_text::latin1(&line), offset)? {
                    break;
                }
            }
        }
        // A query goes on to its other chunks, whose first line has to be past it.
        for chunk in place.after((start, to), offset) {
            let head = match self.heads.get(&chunk) {
                Some(head) => head,
                None => {
                    let head = head_at(reader, chunk);
                    self.heads.entry(chunk).or_insert(head)
                }
            };
            if !(head.as_ref())
                .is_some_and(|(name, from)| name == contig && *from + self.before > to)
            {
                self.misplaced = true;
                return None;
            }
        }
        Some(to)
    }
}

/// The contig and the start on the line of a VCF or a BED at the virtual `offset`.
fn head_at(reader: &mut BgzfReader<BufReader<File>>, offset: u64) -> Option<(String, i64)> {
    reader.seek_virtual(offset).ok()?;
    let mut line = String::new();
    reader.read_line(&mut line).ok()?;
    let mut fields = line.split('\t');
    Some((fields.next()?.to_string(), fields.next()?.parse().ok()?))
}

/// The first and last bases of a VCF's line as `TabixReader.getIntv` has them.
pub(crate) fn span_of(line: &str) -> Option<(i64, i64)> {
    let mut fields = line.split('\t');
    let start: i64 = fields.nth(1)?.parse().ok()?;
    let reference = fields.nth(1)?;
    let info = fields.nth(3)?;
    let end = (info.strip_prefix("END=")).or_else(|| Some(info.split_once(";END=")?.1));
    let stop = match end {
        Some(end) => end.split(';').next()?.parse().ok()?,
        None => start + reference.len() as i64 - 1,
    };
    Some((start, stop))
}

/// Hands `deliver` the lines of the VCF of `long` near the `intervals`, once each and with some of
/// those between them, until it says to stop. `None` when it has, and where a query of one of the
/// intervals might find something else. With a line comes whether those before it are where the
/// index has them, with none left to come that starts before them.
fn near(
    long: &mut LongReader,
    intervals: &[SimpleInterval],
    deliver: &mut dyn FnMut(&str, bool) -> bool,
) -> Option<()> {
    /// How many bases apart two intervals are read without a seek.
    const TOGETHER: i32 = 1 << 16;
    let mut stretches: Vec<(&str, i32, i32)> = Vec::new();
    for SimpleInterval { contig, start, end } in intervals {
        match stretches.last_mut() {
            Some((name, _, to)) if name == contig && start.saturating_sub(*to) <= TOGETHER => {
                *to = (*to).max(*end);
            }
            _ => stretches.push((contig, *start, *end)),
        }
    }
    let mut next = 0;
    let mut last = ("", 0);
    for (contig, start, end) in stretches {
        long.read((contig, start.into(), end.into()), &mut |offset, line| {
            if line.starts_with('#') {
                return Some(Line::Skipped);
            }
            let (from, stop) = span_of(line).filter(|_| {
                line.strip_prefix(contig)
                    .is_some_and(|rest| rest.starts_with('\t'))
            })?;
            if offset >= next {
                next = offset + 1;
                let before = if last.0 == contig { last.1 } else { 0 };
                if from < before || !deliver(line, before <= i64::from(end)) {
                    return None;
                }
                last = (contig, from);
            }
            Some(Line::At(from, stop))
        })?;
    }
    Some(())
}

/// Whether the queries of `intervals`, sorted, find in the VCF at `path` what a scan of it does.
pub(crate) fn follows_index(path: &str, intervals: &[SimpleInterval]) -> bool {
    LongReader::beside(path)
        .is_some_and(|mut long| near(&mut long, intervals, &mut |_, _| true).is_some())
}

/// The lines of the VCF of `long` near `intervals`, sorted, read on a thread of their own. They end
/// in an error where a query of one of them might find something else than a scan does.
pub(crate) fn lines_near(mut long: LongReader, intervals: &[SimpleInterval]) -> LineReader {
    /// How much text is handed over at once, and how many times before the reader waits.
    const TOGETHER: usize = 1 << 16;
    const AHEAD: usize = 8;
    let intervals = intervals.to_vec();
    let (sender, texts) = std::sync::mpsc::sync_channel(AHEAD);
    std::thread::spawn(move || {
        let mut some = Vec::with_capacity(TOGETHER);
        // How much of it the queries find as well: who is handed a line past the intervals looks no
        // further, and would not see the error.
        let mut sure = 0;
        let read = near(&mut long, &intervals, &mut |line, settled| {
            if settled {
                sure = some.len();
            }
            if sure >= TOGETHER {
                let rest = some.split_off(sure);
                sure = 0;
                if sender
                    .send(Some(std::mem::replace(&mut some, rest)))
                    .is_err()
                {
                    return false;
                }
            }
            some.extend_from_slice(line.as_bytes());
            some.push(b'\n');
            true
        });
        // Nobody waits for what a reader that is gone is sent. What comes before a line that ends the
        // read may be refused first.
        if read.is_none() {
            some.truncate(sure);
        }
        let _ = sender.send(Some(some));
        if read.is_some() {
            let _ = sender.send(None);
        }
    });
    let text = Texts {
        texts,
        text: Vec::new(),
        at: 0,
        over: false,
    };
    LineReader::new(Box::new(text), false)
}

/// The text a thread hands over, which ends at a `None`.
struct Texts {
    texts: Receiver<Option<Vec<u8>>>,
    text: Vec<u8>,
    at: usize,
    over: bool,
}

impl BufRead for Texts {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.at == self.text.len() && !self.over {
            self.at = 0;
            self.text = match self.texts.recv() {
                Ok(Some(text)) => text,
                Ok(None) => {
                    self.over = true;
                    Vec::new()
                }
                Err(_) => return Err(std::io::Error::other("the index and the file differ")),
            };
        }
        Ok(&self.text[self.at..])
    }

    fn consume(&mut self, amount: usize) {
        self.at += amount;
    }
}

impl Read for Texts {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        let read = self.fill_buf()?.read(out)?;
        self.consume(read);
        Ok(read)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    /// The lines read near any interval of a file as it was indexed hold all of its records there,
    /// in the file's order: blocks that span windows, equal starts and empty windows included. Under
    /// the same index, a line that has moved ends the reads that meet it.
    #[test]
    fn a_file_as_it_was_indexed_is_read_whole_near_an_interval() {
        let dir =
            std::env::temp_dir().join(format!("gatk-cli-index-places-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        let header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400000>\n\
             ##contig=<ID=chr2,length=400000>\n##contig=<ID=chr3,length=400000>\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let mut records: Vec<(&str, i32, i32)> = Vec::new();
        for contig in ["chr1", "chr2"] {
            let mut position = 1;
            let mut step = 1;
            while position < 300_000 {
                let end = position + (step * 37) % 50_000;
                records.push((contig, position, end));
                records.push((contig, position, position));
                position = end + 1;
                step += 1;
            }
        }
        // Its first windows are empty, and htsjdk leaves 0 for them.
        records.push(("chr3", 100_000, 100_000));
        let line = |(contig, start, end): &(&str, i32, i32)| {
            format!("{contig}\t{start}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\n")
        };
        let write = |path: &str, records: &[(&str, i32, i32)]| {
            let text: String = records.iter().map(line).collect();
            let mut file = std::fs::File::create(path).expect("a file");
            if path.ends_with(".gz") {
                let mut writer = htsjdk_bgzf::BgzfWriter::new(file);
                (writer.write_all(header.as_bytes())).expect("written");
                writer.write_all(text.as_bytes()).expect("written");
                writer.finish().expect("finished");
            } else {
                write!(file, "{header}{text}").expect("written");
            }
        };
        let read = |path: &str, contig: &str, start: i32, end: i32| {
            let interval = SimpleInterval::new(contig, start, end).expect("an interval");
            let long = LongReader::beside(path).expect("an index");
            let mut lines = lines_near(long, &[interval]);
            let (mut read, mut line) = (Vec::new(), String::new());
            while lines.next_line(&mut line)? {
                read.push(format!("{line}\n"));
            }
            std::io::Result::Ok(read)
        };
        // So many with some so long have a tree for an index.
        let mut dense = records.clone();
        for contig in ["chr1", "chr2"] {
            dense.extend((1..300_000).step_by(400).map(|at| (contig, at, at)));
            dense.extend(
                (1..300_000)
                    .step_by(50_000)
                    .map(|at| (contig, at, at + 100_000)),
            );
        }
        dense.sort_by_key(|&(contig, start, _)| (contig, start));
        for (name, records) in [
            ("s.vcf", &records),
            ("s.vcf.gz", &records),
            ("t.vcf", &dense),
        ] {
            let path = dir.join(name).display().to_string();
            write(&path, records);
            let index = ["IndexFeatureFile", "-I", &path].map(str::to_string);
            let indexed = crate::run(&index);
            assert_eq!(indexed.status, 0, "{}", indexed.stderr);
            let places = LongReader::beside(&path).expect("an index").places;
            let tree = matches!(places.contigs["chr1"], Contig::Tree(_));
            assert_eq!(tree, name == "t.vcf");
            for contig in ["chr1", "chr2", "chr3", "chrX"] {
                for start in [
                    1, 2, 16_384, 16_385, 40_000, 99_999, 250_000, 299_999, 350_000,
                ] {
                    for end in [start, start + 1_000, start + 40_000] {
                        let place = format!("{name} {contig}:{start}-{end}");
                        let read = read(&path, contig, start, end).expect(&place);
                        let expected: Vec<String> = (records.iter())
                            .filter(|(name, from, to)| {
                                *name == contig && *from <= end && start <= *to
                            })
                            .map(line)
                            .collect();
                        let mut found = read;
                        found.retain(|line| expected.contains(line));
                        assert_eq!(found, expected, "{place}");
                    }
                }
            }
            // Two records of chr2 change places, on lines as long as each other.
            let mut moved = records.clone();
            let place = |least: i32| {
                (records.iter())
                    .position(|(contig, from, to)| {
                        *contig == "chr2" && *from > least && *to > *from
                    })
                    .expect("a record")
            };
            let (first, second) = (place(120_000), place(250_000));
            moved.swap(first, second);
            write(&path, &moved);
            for (_, start, end) in [records[first], records[second]] {
                assert!(read(&path, "chr2", start, end).is_err(), "{name}");
            }
            assert!(read(&path, "chr2", 1, 90_000).is_ok(), "{name}");
            // The lines before the one that ends the read come first.
            let all = SimpleInterval::new("chr2", 1, 400_000).expect("an interval");
            let mut lines = lines_near(LongReader::beside(&path).expect("an index"), &[all]);
            assert!(lines.next_line(&mut String::new()).expect(name), "{name}");
            // Not the moved one: past the interval, it would tell a walk to look no further.
            let (_, start, end) = records[first];
            let near = SimpleInterval::new("chr2", start - 20_000, end).expect("an interval");
            let mut lines = lines_near(LongReader::beside(&path).expect("an index"), &[near]);
            let mut line = String::new();
            while let Ok(more) = lines.next_line(&mut line) {
                assert!(more, "{name}: the read ends without an error");
                let (from, _) = span_of(&line).expect("a record");
                assert!(from <= i64::from(end), "{name}: {line}");
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
