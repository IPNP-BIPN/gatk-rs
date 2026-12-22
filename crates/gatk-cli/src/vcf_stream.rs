//! A VCF's records one at a time, for a tool that never needs two of them at once.
//!
//! `htsjdk_vcf::reader::read_vcf` decodes the whole file before the first record is looked at,
//! which on a chromosome of gnomAD is five million contexts held at once. This is its record loop
//! (the `Eager` branch of `read_vcf_with`) as an iterator: the same counter, the same `#` lines
//! skipped without a count, and the same lazy genotype context over the line's own text.

use gatk_engine::interval::SimpleInterval;
use gatk_engine::variant_source::intervals_for_traversal;
use htsjdk_vcf::genotype_parse::{parse_genotypes, GenotypeContext};
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::header_parse::VcfVersion;
use htsjdk_vcf::reader::VcfFile;
use htsjdk_vcf::record_parse::{decode_line_with, InfoTypes, RecordError};
use htsjdk_vcf::variant::VariantContext;
use htsjdk_vcf::VcfHeader;
use std::collections::{HashMap, VecDeque};
use std::sync::Arc;

/// Where the header ends: just past the `#CHROM` line, or `None` when there is none.
pub fn header_end(text: &str) -> Option<usize> {
    let mut at = 0;
    for line in text.split_inclusive('\n') {
        at += line.len();
        if line.starts_with("#CHROM") {
            return Some(at);
        }
    }
    None
}

/// A file's lines as `str::lines` splits them, read as they are needed.
///
/// A block compressed file is UTF-8 or refused, as `decompress_all` and `String::from_utf8` are
/// over the whole of it; a plain one is read lossily, line by line, which is the same text because
/// a newline is never part of a multi-byte sequence.
pub struct LineReader {
    reader: Box<dyn std::io::BufRead + Send>,
    strict: bool,
    bytes: Vec<u8>,
}

impl LineReader {
    pub fn new(reader: Box<dyn std::io::BufRead + Send>, strict: bool) -> Self {
        LineReader {
            reader,
            strict,
            bytes: Vec::new(),
        }
    }

    /// The next line into `line`, without its `\n` or `\r\n`; `false` at the end.
    pub fn next_line(&mut self, line: &mut String) -> std::io::Result<bool> {
        self.bytes.clear();
        if self.reader.read_until(b'\n', &mut self.bytes)? == 0 {
            return Ok(false);
        }
        if self.bytes.last() == Some(&b'\n') {
            self.bytes.pop();
            if self.bytes.last() == Some(&b'\r') {
                self.bytes.pop();
            }
        }
        line.clear();
        if self.strict {
            let text = std::str::from_utf8(&self.bytes)
                .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))?;
            line.push_str(text);
        } else {
            line.push_str(&String::from_utf8_lossy(&self.bytes));
        }
        Ok(true)
    }

    /// The next whole lines, some `size` bytes of them; none at the end.
    fn next_lines(&mut self, size: usize) -> std::io::Result<String> {
        let mut bytes = Vec::with_capacity(size + size / 8);
        while bytes.len() < size {
            let available = self.reader.fill_buf()?;
            let count = available.len();
            bytes.extend_from_slice(available);
            self.reader.consume(count);
            if count == 0 {
                break;
            }
        }
        self.reader.read_until(b'\n', &mut bytes)?;
        if self.strict {
            String::from_utf8(bytes)
                .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))
        } else {
            Ok(String::from_utf8_lossy(&bytes).into_owned())
        }
    }

    /// The lines up to and including `#CHROM`, or every line when there is none, and how many.
    pub fn read_header(&mut self) -> std::io::Result<(String, usize)> {
        let (mut header, mut count, mut line) = (String::new(), 0, String::new());
        while self.next_line(&mut line)? {
            header.push_str(&line);
            header.push('\n');
            count += 1;
            if line.starts_with("#CHROM") {
                break;
            }
        }
        Ok((header, count))
    }
}

/// Where the records come from: the rest of a text already in memory, or the rest of a file.
pub enum Body<'a> {
    Text(std::str::Lines<'a>),
    Stream(LineReader),
}

/// Why a record could not be read: the codec refused its line, or the file could not be read.
#[derive(Debug)]
pub enum Failure {
    Record(RecordError),
    Read(std::io::Error),
}

/// Which record lines [`Records::skipping`] passes over.
type Skip<'a> = Box<dyn FnMut(&str) -> bool + Send + 'a>;

/// What a file's record lines are decoded with, built once: `decode_line` rebuilds the header's INFO
/// types for every line.
pub struct LineDecoder<'a> {
    header: &'a VcfHeader,
    info_types: InfoTypes,
    version: VcfVersion,
    samples: Arc<[String]>,
    samples_were_already_sorted: bool,
}

impl<'a> LineDecoder<'a> {
    pub fn new(file: &'a VcfFile) -> Self {
        let header = &file.header;
        LineDecoder {
            header,
            info_types: InfoTypes::new(header),
            version: file.codec_version,
            samples: Arc::from(header.samples.clone()),
            samples_were_already_sorted: header.samples.windows(2).all(|pair| {
                htsjdk_vcf::genotype_type::compare_sample_names(&pair[0], &pair[1])
                    != std::cmp::Ordering::Greater
            }),
        }
    }

    /// The record of `line`, which `line_number` lines come before; `None` for a `#` line. A record
    /// of `sites` is without its genotypes, which are not parsed.
    pub fn decode(
        &self,
        line: &str,
        line_number: usize,
        sites: bool,
    ) -> Result<Option<VariantContext>, Failure> {
        let decoded = decode_line_with(
            line,
            self.header,
            &self.info_types,
            line_number,
            self.version,
        )
        .map_err(Failure::Record)?;
        let Some(decoded) = decoded else {
            return Ok(None);
        };
        let mut variant = decoded.variant;
        if let Some(block) = decoded.genotype_block.filter(|_| !sites) {
            let context = GenotypeContext {
                line,
                header: self.header,
                version: self.version,
                contig: &variant.contig,
                pos: variant.start,
                line_number: line_number + 1,
            };
            let genotypes =
                parse_genotypes(&block, &variant.alleles, &context).map_err(Failure::Record)?;
            variant.genotypes = GenotypesContext::lazy(genotypes, block, self.samples.clone());
            if !self.samples_were_already_sorted {
                variant.genotypes.decode();
            }
        }
        Ok(Some(variant))
    }
}

/// The records after a header `read_vcf` established from `header_lines` lines of text.
pub struct Records<'a> {
    body: Body<'a>,
    line: String,
    decoder: LineDecoder<'a>,
    line_number: usize,
    /// A record line this answers `true` for is counted and passed over without being decoded.
    skip: Option<Skip<'a>>,
    /// The genotype columns are passed over: the records are sites.
    sites: bool,
    traversal: Option<Traversal>,
}

impl<'a> Records<'a> {
    /// `body` is what follows the header, which was `header_lines` lines long.
    pub fn new(body: Body<'a>, file: &'a VcfFile, header_lines: usize) -> Self {
        Records {
            body,
            line: String::new(),
            decoder: LineDecoder::new(file),
            line_number: header_lines,
            skip: None,
            sites: false,
            traversal: None,
        }
    }

    /// The records a traversal of `intervals` hands over, which for a sorted file and a list that
    /// is sorted without overlaps are those overlapping one, once each and in the file's order.
    /// `None` for another list; a file that goes back is [`Failure::Read`] where it does. The lines
    /// after the last interval are not read.
    pub fn within(mut self, intervals: Option<&[SimpleInterval]>) -> Option<Self> {
        self.traversal = Traversal::of(intervals)?;
        Some(self)
    }

    /// The records within the intervals of a [`Traversal`] no line has been through yet.
    pub fn through(mut self, traversal: Option<Traversal>) -> Self {
        self.traversal = traversal;
        self
    }

    /// The same records without their genotypes, which are not even parsed: a malformed one is not
    /// refused.
    pub fn sites(mut self) -> Self {
        self.sites = true;
        self
    }

    /// The same records, less those whose line `skip` answers `true` for, which are counted as
    /// records (the line numbers of later refusals do not move) and never decoded.
    pub fn skipping(mut self, skip: impl FnMut(&str) -> bool + Send + 'a) -> Self {
        self.skip = Some(Box::new(skip));
        self
    }
}

/// A record, or what [`Records::next_with`]'s `take` made of a record line instead of decoding it.
// Boxing the record would allocate once per record for the variant that is nearly always it.
#[allow(clippy::large_enum_variant)]
pub enum Taken<T> {
    Line(T),
    Record(VariantContext),
}

impl Records<'_> {
    /// The next record, unless `take` makes something of its line first (after `skip` has passed
    /// it), in which case the line is counted as a record and never decoded.
    pub fn next_with<T>(
        &mut self,
        take: &mut dyn FnMut(&str) -> Option<T>,
    ) -> Option<Result<Taken<T>, Failure>> {
        loop {
            match self.read_line() {
                Ok(true) => {}
                Ok(false) => return None,
                Err(error) => return Some(Err(error)),
            }
            let mut unsure = false;
            if let Some(traversal) = &mut self.traversal {
                if self.line.starts_with('#') {
                    continue;
                }
                match traversal.place(&self.line) {
                    Some(Place::Inside) => {}
                    Some(Place::Unsure) => unsure = true,
                    Some(Place::Outside) => {
                        self.line_number += 1;
                        continue;
                    }
                    Some(Place::Past) => return None,
                    None => return Some(Err(out_of_order())),
                }
            }
            if !self.line.starts_with('#')
                && self.skip.as_mut().is_some_and(|skip| skip(&self.line))
            {
                self.line_number += 1;
                continue;
            }
            if !self.line.starts_with('#') && !unsure {
                if let Some(taken) = take(&self.line) {
                    self.line_number += 1;
                    return Some(Ok(Taken::Line(taken)));
                }
            }
            if let Some(decoded) = self.decode().transpose() {
                if let (true, Ok(record)) = (unsure, &decoded) {
                    if !(self.traversal.as_ref()).is_some_and(|spans| spans.overlaps(record.stop)) {
                        continue;
                    }
                    if let Some(taken) = take(&self.line) {
                        return Some(Ok(Taken::Line(taken)));
                    }
                }
                return Some(decoded.map(Taken::Record));
            }
        }
    }

    /// The next line into `self.line`; `false` at the end.
    fn read_line(&mut self) -> Result<bool, Failure> {
        match &mut self.body {
            Body::Text(lines) => {
                let Some(next) = lines.next() else {
                    return Ok(false);
                };
                self.line.clear();
                self.line.push_str(next);
                Ok(true)
            }
            Body::Stream(reader) => reader.next_line(&mut self.line).map_err(Failure::Read),
        }
    }

    /// The record of `self.line`: `None` for a `#` line, which is not counted.
    fn decode(&mut self) -> Result<Option<VariantContext>, Failure> {
        let (line, sites) = (&self.line, self.sites);
        let decoded = self.decoder.decode(line, self.line_number, sites)?;
        self.line_number += usize::from(decoded.is_some());
        Ok(decoded)
    }
}

/// A record line's contig, start and, when no `END` can move it, stop.
fn line_span(line: &str) -> Option<(&str, i64, Option<i64>)> {
    let mut fields = line.split('\t');
    let contig = fields.next()?;
    let start: i64 = fields.next()?.parse().ok()?;
    let reference = fields.nth(1)?;
    let info = fields.nth(3)?;
    let has_end = info.split(';').any(|field| field.starts_with("END"));
    let stop = (!has_end).then(|| start + reference.len() as i64 - 1);
    Some((contig, start, stop))
}

/// A file's record lines in pieces of some `size` bytes, each for [`Records`] of its own on any
/// thread. One a traversal is over is the last.
pub struct Pieces {
    reader: LineReader,
    traversal: Option<Traversal>,
    size: usize,
    over: bool,
}

impl Pieces {
    /// `traversal` is that of the pieces' records.
    pub fn new(reader: LineReader, traversal: Option<Traversal>, size: usize) -> Self {
        Pieces {
            reader,
            traversal,
            size,
            over: false,
        }
    }
}

/// The records of `piece`, one of a file's whose header `file` holds.
pub fn decode_piece(
    piece: &str,
    file: &VcfFile,
    traversal: Option<Traversal>,
) -> Result<Vec<VariantContext>, Failure> {
    Records::new(Body::Text(piece.lines()), file, 0)
        .through(traversal)
        .collect()
}

/// The size of the pieces of each of `inputs` read side by side: many hold smaller ones.
pub fn piece_size(inputs: usize) -> usize {
    ((1 << 20) / inputs.max(1)).clamp(1 << 13, 1 << 16)
}

/// What `take` waits for of each piece, asked for by its number with `put`, `ahead` of them in the
/// making while one is used. `None` is made of what comes after the last.
pub fn made_ahead<T, R, E>(
    ahead: usize,
    put: impl Fn(usize) -> T,
    take: impl Fn(T) -> Result<Option<Vec<R>>, E>,
) -> impl Iterator<Item = Result<R, E>> {
    let (mut asked, mut numbers) = (VecDeque::new(), 0..);
    let (mut made, mut over) = (Vec::new().into_iter(), false);
    std::iter::from_fn(move || loop {
        if let Some(one) = made.next() {
            return Some(Ok(one));
        }
        while !over && asked.len() <= ahead {
            asked.extend(numbers.next().map(&put));
        }
        match take(asked.pop_front()?) {
            Ok(Some(next)) => made = next.into_iter(),
            Ok(None) => over = true,
            Err(failure) => return Some(Err(failure)),
        }
    })
}

impl Iterator for Pieces {
    type Item = Result<String, Failure>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.over {
            return None;
        }
        let piece = match self.reader.next_lines(self.size) {
            Ok(piece) if piece.is_empty() => return None,
            Ok(piece) => piece,
            Err(error) => return Some(Err(Failure::Read(error))),
        };
        if let Some(traversal) = &mut self.traversal {
            // Each piece's records check the order inside it.
            let mut lines = piece.lines().filter(|line| !line.starts_with('#'));
            for line in [lines.next(), lines.next_back()].into_iter().flatten() {
                match traversal.place(line) {
                    Some(Place::Past) => self.over = true,
                    Some(_) => {}
                    None => return Some(Err(out_of_order())),
                }
            }
        }
        Some(Ok(piece))
    }
}

fn out_of_order() -> Failure {
    Failure::Read(std::io::Error::other(
        "the records are not in the traversal's order",
    ))
}

/// Where [`Records::within`] is in its intervals.
#[derive(Clone)]
pub struct Traversal {
    /// The intervals' starts and ends, and the part of them each contig has until the file reaches
    /// it.
    spans: Arc<[(i64, i64)]>,
    contigs: HashMap<String, Option<(usize, usize)>>,
    /// How many contigs the file has not reached.
    left: usize,
    contig: String,
    start: i64,
    /// The first interval that ends at or after the last line's start, and the end of its contig's.
    at: usize,
    end: usize,
}

enum Place {
    Inside,
    Outside,
    /// The record's `END` decides.
    Unsure,
    /// Neither this line nor one after it is inside.
    Past,
}

impl Traversal {
    /// The traversal of `intervals`, `Some(None)` when it is the whole file's; `None` for a list
    /// that is not sorted or that overlaps.
    pub fn of(intervals: Option<&[SimpleInterval]>) -> Option<Option<Self>> {
        match intervals_for_traversal(intervals) {
            Some(intervals) => Self::new(intervals).map(Some),
            None => Some(None),
        }
    }

    fn new(intervals: &[SimpleInterval]) -> Option<Self> {
        let mut contigs: HashMap<String, Option<(usize, usize)>> = HashMap::new();
        for (index, interval) in intervals.iter().enumerate() {
            match contigs.get_mut(&interval.contig) {
                None => {
                    contigs.insert(interval.contig.clone(), Some((index, index + 1)));
                }
                Some(Some((_, end)))
                    if *end == index && intervals[index - 1].end < interval.start =>
                {
                    *end = index + 1;
                }
                Some(_) => return None,
            }
        }
        Some(Traversal {
            spans: intervals
                .iter()
                .map(|interval| (i64::from(interval.start), i64::from(interval.end)))
                .collect(),
            left: contigs.len(),
            contigs,
            contig: String::new(),
            start: 0,
            at: 0,
            end: 0,
        })
    }

    /// `None` when the file goes back.
    fn place(&mut self, line: &str) -> Option<Place> {
        let (contig, start, stop) = line_span(line)?;
        if contig != self.contig {
            match self.contigs.get_mut(contig) {
                Some(part) => {
                    // A contig the file comes back to has no part left.
                    let (from, end) = part.take()?;
                    if from < self.end {
                        return None;
                    }
                    self.left -= 1;
                    (self.at, self.end) = (from, end);
                }
                None => self.at = self.end,
            }
            self.contig = contig.to_string();
            self.start = start;
        }
        if start < self.start {
            return None;
        }
        self.start = start;
        while self.at < self.end && self.spans[self.at].1 < start {
            self.at += 1;
        }
        Some(if self.at == self.end {
            if self.left == 0 {
                Place::Past
            } else {
                Place::Outside
            }
        } else {
            match stop {
                None => Place::Unsure,
                Some(stop) if self.overlaps(stop) => Place::Inside,
                Some(_) => Place::Outside,
            }
        })
    }

    /// Whether the last line's record, which stops at `stop`, overlaps an interval.
    fn overlaps(&self, stop: i64) -> bool {
        self.at < self.end && self.spans[self.at].0 <= stop
    }
}

/// A sorted VCF's sites about where a traversal is, read as the traversal moves forward: what a
/// tool that queries a feature input at each of its own records needs of it.
///
/// Lines the traversal has passed are not decoded, and lines it never reaches are not read: the
/// reference queries by the index, so it does not see them either.
// shortcut: everything before the traversal's first record is read and passed over; seek by the
// index when a feature input is much larger than the traversal it serves.
pub struct Window<'a> {
    records: Records<'a>,
    /// Each contig's rank in the traversal's order.
    ranks: HashMap<&'a str, usize>,
    held: VecDeque<VariantContext>,
    /// Whether `records.line` is a line past the last query, and where it starts and stops.
    pending: Option<((usize, i64), Option<i64>)>,
    ended: bool,
    /// The last line's contig and rank, `None` for one the traversal does not name.
    contig: (String, Option<usize>),
    read: (usize, i64),
    reached: (usize, i64),
}

impl<'a> Window<'a> {
    /// `order` is the contigs in the traversal's order.
    pub fn new(records: Records<'a>, order: impl Iterator<Item = &'a str>) -> Self {
        Window {
            records: records.sites(),
            ranks: order.enumerate().map(|(rank, name)| (name, rank)).collect(),
            held: VecDeque::new(),
            pending: None,
            ended: false,
            contig: (String::new(), None),
            read: (0, 0),
            reached: (0, 0),
        }
    }

    /// The window moved to `[start, stop]`, after which [`Self::sites`] holds every record that
    /// overlaps it or starts at `start`, in the file's order. `None` when that cannot be promised:
    /// the traversal or the file goes back, or a line does not decode.
    pub fn reach(&mut self, contig: &str, start: i64, stop: i64) -> Option<()> {
        let rank = *self.ranks.get(contig)?;
        if (rank, start) < self.reached {
            return None;
        }
        if rank > self.reached.0 {
            self.held.clear();
        }
        self.reached = (rank, start);
        self.held
            .retain(|record| record.stop >= start || record.start >= start);
        while !self.ended {
            let (at, ends) = match self.pending.take() {
                Some(at) => at,
                None => {
                    if !self.records.read_line().ok()? {
                        self.ended = true;
                        break;
                    }
                    if self.records.line.starts_with('#') {
                        continue;
                    }
                    let (name, position, stop) = line_span(&self.records.line)?;
                    if name != self.contig.0 {
                        self.contig = (name.to_string(), self.ranks.get(name).copied());
                    }
                    let Some(rank) = self.contig.1 else {
                        continue;
                    };
                    if (rank, position) < self.read {
                        return None;
                    }
                    self.read = (rank, position);
                    (self.read, stop)
                }
            };
            if at > (rank, stop) {
                self.pending = Some((at, ends));
                break;
            }
            if at.0 < rank || (at.1 < start && ends.is_some_and(|stop| stop < start)) {
                continue;
            }
            let record = self.records.decode().ok()??;
            if record.stop >= start || record.start >= start {
                self.held.push_back(record);
            }
        }
        Some(())
    }

    pub fn sites(&self) -> impl Iterator<Item = &VariantContext> {
        self.held.iter()
    }
}

impl Iterator for Records<'_> {
    type Item = Result<VariantContext, Failure>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_with(&mut |_| None::<()>).map(|taken| {
            taken.map(|taken| match taken {
                Taken::Record(variant) => variant,
                Taken::Line(()) => unreachable!("nothing is taken"),
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The iterator yields what `read_vcf` holds, record for record, refusals included, whether
    /// it reads the text or a stream of it.
    #[test]
    fn records_are_read_vcfs() {
        let text = "##fileformat=VCFv4.2\n\
                    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                    ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tb\ta\r\n\
                    1\t10\t.\tA\tC\t.\tPASS\t.\tGT:GQ\t0/1:3\t1/1:4\n\
                    #a comment\n\
                    1\t20\t.\tG\tT\t.\t.\t.\tGT\t0/0\t./.\r\n\
                    1\tx\t.\tG\tT\t.\t.\t.\tGT\t0/0\t./.";
        let whole = htsjdk_vcf::reader::read_vcf(text).unwrap_err();
        let expected = match &whole.error {
            htsjdk_vcf::reader::ReadError::Record(error) => error.message().to_string(),
            other => panic!("{other:?}"),
        };
        let check = |streamed: Vec<Result<VariantContext, Failure>>| {
            assert_eq!(streamed.len(), 3);
            let records: Vec<VariantContext> = streamed[..2]
                .iter()
                .map(|record| record.as_ref().unwrap().clone())
                .collect();
            assert_eq!(records, whole.records);
            match &streamed[2] {
                Err(Failure::Record(error)) => assert_eq!(error.message(), expected),
                other => panic!("{other:?}"),
            }
        };

        let end = header_end(text).unwrap();
        let file = htsjdk_vcf::reader::read_vcf(&text[..end]).unwrap();
        let lines = text[..end].lines().count();
        check(Records::new(Body::Text(text[end..].lines()), &file, lines).collect());

        let mut reader = LineReader::new(Box::new(text.as_bytes()), true);
        let (header, count) = reader.read_header().unwrap();
        assert_eq!(count, lines);
        let file = htsjdk_vcf::reader::read_vcf(&header).unwrap();
        check(Records::new(Body::Stream(reader), &file, count).collect());
    }

    /// At every query of a traversal that moves forward, the window holds what a scan of the file
    /// finds; one that goes back, or a file that does, is refused.
    #[test]
    fn a_window_holds_what_a_scan_finds() {
        let header = "##fileformat=VCFv4.2\n\
                      ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let body = "1\t10\t.\tA\tC\t.\t.\t.\n\
                    1\t12\t.\tACGTACGT\tA\t.\t.\t.\n\
                    1\t13\t.\tA\t<DEL>\t.\t.\tEND=40\n\
                    1\t19\t.\tA\tC\t.\t.\t.\n\
                    other\t5\t.\tA\tC\t.\t.\t.\n\
                    2\t7\t.\tAC\tA\t.\t.\t.\n\
                    2\t7\t.\tA\tG\t.\t.\t.\n\
                    3\t9\t.\tA\tG\t.\t.\t.\n";
        let whole = htsjdk_vcf::reader::read_vcf(&format!("{header}{body}")).unwrap();
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let window = |body: &'static str| {
            Window::new(
                Records::new(Body::Text(body.lines()), &file, 3),
                ["1", "2", "3"].into_iter(),
            )
        };
        let mut moving = window(body);
        for (contig, start, stop) in [
            ("1", 10, 10),
            ("1", 11, 14),
            ("1", 11, 11),
            ("1", 19, 19),
            ("1", 30, 31),
            ("1", 41, 50),
            ("2", 1, 7),
            ("2", 8, 8),
            ("3", 9, 9),
            ("3", 10, 10),
        ] {
            moving.reach(contig, start, stop).expect("a forward query");
            let overlapping = |record: &&VariantContext| {
                record.contig == contig && record.start <= stop && start <= record.stop
            };
            assert_eq!(
                moving.sites().filter(overlapping).collect::<Vec<_>>(),
                whole.records.iter().filter(overlapping).collect::<Vec<_>>(),
                "{contig}:{start}-{stop}"
            );
        }
        assert!(moving.reach("3", 9, 9).is_none());
        assert!(moving.reach("other", 5, 5).is_none());
        let unsorted = "1\t10\t.\tA\tC\t.\t.\t.\n1\t9\t.\tA\tC\t.\t.\t.\n";
        assert!(window(unsorted).reach("1", 20, 20).is_none());
    }

    /// Over a sorted file, `within` hands over what the traversal of the whole file's records does.
    #[test]
    fn records_within_intervals_are_the_traversals() {
        let header = "##fileformat=VCFv4.2\n\
                      ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let mut body = String::new();
        for contig in ["1", "2", "3"] {
            for start in (10..100).step_by(7) {
                let length = 1 + start % 5;
                let reference = "A".repeat(length);
                body.push_str(&format!("{contig}\t{start}\t.\t{reference}\tC\t.\t.\t.\n"));
                let end = start + start % 23;
                body.push_str(&format!(
                    "{contig}\t{start}\t.\tA\t<DEL>\t.\t.\tEND={end}\n"
                ));
            }
        }
        struct Span<'r>(&'r VariantContext);
        impl gatk_engine::variant_source::Located for Span<'_> {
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
        let whole = htsjdk_vcf::reader::read_vcf(&format!("{header}{body}")).unwrap();
        let spans: Vec<Span> = whole.records.iter().map(Span).collect();
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let interval = |contig: &str, start, end| SimpleInterval {
            contig: contig.to_string(),
            start,
            end,
        };
        let records = || Records::new(Body::Text(body.lines()), &file, 3);
        for intervals in [
            vec![interval("1", 1, 12)],
            vec![
                interval("2", 18, 18),
                interval("2", 20, 21),
                interval("2", 60, 61),
            ],
            vec![
                interval("1", 30, 40),
                interval("3", 25, 27),
                interval("3", 90, 500),
            ],
            vec![interval("absent", 1, 9), interval("3", 1, 9)],
        ] {
            let expected: Vec<&VariantContext> =
                gatk_engine::variant_source::traverse(&spans, Some(&intervals))
                    .into_iter()
                    .map(|span| span.0)
                    .collect();
            let streamed: Vec<VariantContext> = records()
                .within(Some(&intervals))
                .expect("a sorted list")
                .map(|record| record.unwrap())
                .collect();
            assert_eq!(
                streamed.iter().collect::<Vec<_>>(),
                expected,
                "{intervals:?}"
            );
        }
        let back = [interval("2", 1, 50), interval("1", 1, 50)];
        assert!(records()
            .within(Some(&back))
            .unwrap()
            .any(|record| record.is_err()));
        assert!(records()
            .within(Some(&[interval("1", 5, 9), interval("1", 9, 12)]))
            .is_none());
    }
}
