//! A VCF's records one at a time, for a tool that never needs two of them at once.
//!
//! `htsjdk_vcf::reader::read_vcf` decodes the whole file before the first record is looked at,
//! which on a chromosome of gnomAD is five million contexts held at once. This is its record loop
//! (the `Eager` branch of `read_vcf_with`) as an iterator: the same counter, the same `#` lines
//! skipped without a count, and the same lazy genotype context over the line's own text.

use gatk_engine::interval::SimpleInterval;
use gatk_engine::variant_source::intervals_for_traversal;
use gatk_tools::gvcf_blocks::number;
use htsjdk_vcf::genotype_parse::{
    parse_genotypes, DeferredVcfGenotypes, GenotypeContext, VcfGenotypeSource,
};
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::header_parse::VcfVersion;
use htsjdk_vcf::reader::VcfFile;
use htsjdk_vcf::record_parse::{decode_line_with, InfoTypes, RecordError};
use htsjdk_vcf::variant::VariantContext;
use htsjdk_vcf::VcfHeader;
use std::collections::{HashMap, HashSet, VecDeque};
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
    /// Where the next line starts, from where the reading did.
    offset: u64,
}

impl LineReader {
    pub fn new(reader: Box<dyn std::io::BufRead + Send>, strict: bool) -> Self {
        LineReader {
            reader,
            strict,
            bytes: Vec::new(),
            offset: 0,
        }
    }

    /// The next line into `line`, without its `\n` or `\r\n`; `false` at the end.
    pub fn next_line(&mut self, line: &mut String) -> std::io::Result<bool> {
        self.bytes.clear();
        let read = self.reader.read_until(b'\n', &mut self.bytes)?;
        if read == 0 {
            return Ok(false);
        }
        self.offset += read as u64;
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
        self.offset += bytes.len() as u64;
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

/// Where a deferred parse reads the header from, and the last record's contig.
type Deferred = (Arc<VcfGenotypeSource>, Arc<str>);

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

    /// The record of `line`, which `line_number` lines come before and which is counted there;
    /// `None` for a `#` line, which is not. A record of `sites` is without its genotypes, which are
    /// parsed only when the samples are not sorted; `deferred` leaves them for a later parse.
    pub fn decode(
        &self,
        line: &str,
        line_number: &mut usize,
        sites: bool,
        deferred: Option<&mut Deferred>,
    ) -> Result<Option<VariantContext>, Failure> {
        let decoded = decode_line_with(
            line,
            self.header,
            &self.info_types,
            *line_number,
            self.version,
        )
        .map_err(Failure::Record)?;
        let Some(decoded) = decoded else {
            return Ok(None);
        };
        *line_number += 1;
        let mut variant = decoded.variant;
        let parsed = !sites || !self.samples_were_already_sorted;
        if let Some(block) = decoded.genotype_block.filter(|_| parsed) {
            if let Some((source, contig)) = deferred {
                // The codec's state a late parse quotes: the line read last.
                source.advance(*line_number, line);
                if **contig != *variant.contig {
                    *contig = Arc::from(variant.contig.as_str());
                }
                let parser = DeferredVcfGenotypes::on_shared_contig(
                    source,
                    variant.alleles.clone(),
                    Arc::clone(contig),
                    variant.start,
                );
                variant.genotypes =
                    GenotypesContext::deferred_vcf(block, self.samples.clone(), parser);
                return Ok(Some(variant));
            }
            let context = GenotypeContext {
                line,
                header: self.header,
                version: self.version,
                contig: &variant.contig,
                pos: variant.start,
                line_number: *line_number,
            };
            let genotypes =
                parse_genotypes(&block, &variant.alleles, &context).map_err(Failure::Record)?;
            if sites {
                return Ok(Some(variant));
            }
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
    /// Where the line starts in the file, for a [`Body::Stream`].
    offset: u64,
    decoder: LineDecoder<'a>,
    line_number: usize,
    /// A record line this answers `true` for is counted and passed over without being decoded.
    skip: Option<Skip<'a>>,
    /// The records are sites: their genotypes are dropped, and not parsed when the samples are
    /// sorted.
    sites: bool,
    deferred: Option<Deferred>,
    traversal: Option<Traversal>,
    /// A line outside the traversal's intervals is refused when it does not decode, whatever its
    /// place in the file.
    queried: bool,
}

impl<'a> Records<'a> {
    /// `body` is what follows the header, which was `header_lines` lines long.
    pub fn new(body: Body<'a>, file: &'a VcfFile, header_lines: usize) -> Self {
        Records {
            body,
            line: String::new(),
            offset: 0,
            decoder: LineDecoder::new(file),
            line_number: header_lines,
            skip: None,
            sites: false,
            deferred: None,
            traversal: None,
            queried: false,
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
    /// refused. Samples not in sorted order are parsed at the read and then dropped, as
    /// `parseVCFLine` parses them whoever asks.
    pub fn sites(mut self) -> Self {
        self.sites = true;
        self
    }

    /// The same records, whose genotypes are not parsed until something looks at them, for a tool
    /// that copies them through: the reference never parses those, so a malformed sample column is
    /// copied rather than refused. A deferred block that fails to parse makes its `Deref` panic, so
    /// this is not for a tool that reads genotypes. Samples not in sorted order are parsed at the
    /// read, as `parseVCFLine` does.
    pub fn deferring(mut self, file: &VcfFile) -> Self {
        self.deferred = self.decoder.samples_were_already_sorted.then(|| {
            let source = VcfGenotypeSource::new(file.header.clone(), file.codec_version);
            (source, Arc::from(""))
        });
        self
    }

    /// The same records, less those whose line `skip` answers `true` for, which are counted as
    /// records (the line numbers of later refusals do not move) and never decoded.
    pub fn skipping(mut self, skip: impl FnMut(&str) -> bool + Send + 'a) -> Self {
        self.skip = Some(Box::new(skip));
        self
    }

    /// The line read last.
    pub fn line(&self) -> &str {
        &self.line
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
                // `TabixReader`'s query passes over an empty line as over a `#` one.
                let tabix = matches!(&self.body, Body::Stream(lines) if lines.strict);
                if self.line.starts_with('#') || (tabix && self.line.is_empty()) {
                    continue;
                }
                match traversal.place(&self.line) {
                    Some(Place::Inside) => {}
                    Some(Place::Unsure) => unsure = true,
                    Some(place @ (Place::Outside | Place::Past)) => {
                        if self.queried || traversal.decoded(self.offset) {
                            let ends = line_span(&self.line).and_then(|(.., stop)| stop);
                            if let Err(error) = self.pass_over(ends) {
                                return Some(Err(error));
                            }
                        } else {
                            self.line_number += 1;
                        }
                        if matches!(place, Place::Past) {
                            return None;
                        }
                        continue;
                    }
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
            Body::Stream(reader) => {
                self.offset = reader.offset;
                reader.next_line(&mut self.line).map_err(Failure::Read)
            }
        }
    }

    /// The line read last, whose record no one asks for, refused when it does not decode. `ends` is
    /// where the record stops, if [`line_span`] tells.
    fn pass_over(&mut self, ends: Option<i64>) -> Result<(), Failure> {
        if ends.is_none()
            || !self.decoder.samples_were_already_sorted
            || !ordinary(&self.line, !self.decoder.samples.is_empty())
        {
            self.decode()?;
        } else {
            self.line_number += 1;
        }
        Ok(())
    }

    /// The record of `self.line`: `None` for a `#` line, which is not counted.
    fn decode(&mut self) -> Result<Option<VariantContext>, Failure> {
        let (line, sites) = (&self.line, self.sites);
        (self.decoder).decode(line, &mut self.line_number, sites, self.deferred.as_mut())
    }
}

/// `line.split('\t')` for the first columns, which are short: a search of its own for each costs
/// more than reading their bytes.
pub fn columns(line: &str) -> impl Iterator<Item = &str> {
    let mut rest = Some(line);
    std::iter::from_fn(move || {
        let line = rest?;
        let end = line.bytes().position(|byte| byte == b'\t');
        rest = end.map(|end| &line[end + 1..]);
        Some(&line[..end.unwrap_or(line.len())])
    })
}

/// A record line's contig, start and, unless it takes decoding an `END`, stop.
fn line_span(line: &str) -> Option<(&str, i64, Option<i64>)> {
    let mut fields = columns(line);
    let contig = fields.next()?;
    let start: i64 = fields.next()?.parse().ok()?;
    let reference = fields.nth(1)?;
    let info = fields.nth(3)?;
    // A GVCF's block has its `END` there and nothing else.
    let stop = match info.strip_prefix("END=").and_then(number).map(i64::from) {
        Some(end) if start <= end => end,
        _ if info.split(';').any(|field| field.starts_with("END")) => {
            return Some((contig, start, None));
        }
        _ => start + reference.len() as i64 - 1,
    };
    Some((contig, start, Some(stop)))
}

/// Whether a record line whose stop [`line_span`] tells is one the codec decodes, whatever its
/// genotypes: the shapes nearly every line has. `false` only means that decoding it will tell.
fn ordinary(line: &str, genotypes: bool) -> bool {
    let bases = |allele: &str| {
        let plain =
            |base: u8| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N');
        !allele.is_empty() && allele.bytes().all(plain)
    };
    let mut fields = columns(line);
    let mut next = || fields.next().unwrap_or("");
    let (contig, start, id, reference) = (next(), next(), next(), next());
    let (alternates, quality, filter, info) = (next(), next(), next(), next());
    !contig.is_empty()
        && start.parse::<i64>().is_ok()
        && !id.is_empty()
        && bases(reference)
        && alternates.split(',').enumerate().all(|(index, allele)| {
            let mut before = alternates.split(',').take(index).chain([reference]);
            bases(allele) && !before.any(|other| other.eq_ignore_ascii_case(allele))
        })
        && (quality == "." || quality.parse::<f64>().is_ok())
        && !matches!(filter, "" | "0")
        && !info.is_empty()
        && !info.contains(' ')
        && fields.next().is_some() == genotypes
}

/// A file's record lines in pieces of some `size` bytes. One a traversal is over is the last.
pub struct Pieces {
    reader: LineReader,
    /// The traversal of the pieces' records, and where it is.
    fresh: Option<Traversal>,
    traversal: Option<Traversal>,
    size: usize,
    over: bool,
}

/// Whole lines of a file, for [`Records`] of their own on any thread.
pub struct Piece {
    pub text: String,
    traversal: Option<Traversal>,
    /// Whether an interval's block holds some of them.
    queried: bool,
}

impl Pieces {
    pub fn new(reader: LineReader, traversal: Option<Traversal>, size: usize) -> Self {
        Pieces {
            reader,
            fresh: traversal.clone(),
            traversal,
            size,
            over: false,
        }
    }
}

impl Piece {
    /// The records of the lines, `file` holding the file's header. Of a piece that an interval's
    /// block reaches into, a malformed line is refused even where htsjdk does not decode it.
    pub fn records<'a>(&'a self, file: &'a VcfFile) -> Records<'a> {
        let mut records =
            Records::new(Body::Text(self.text.lines()), file, 0).through(self.traversal.clone());
        records.queried = self.queried;
        records
    }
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
    type Item = Result<Piece, Failure>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.over {
            return None;
        }
        let from = self.reader.offset;
        let text = match self.reader.next_lines(self.size) {
            Ok(text) if text.is_empty() => return None,
            Ok(text) => text,
            Err(error) => return Some(Err(Failure::Read(error))),
        };
        let mut queried = false;
        if let Some(traversal) = &mut self.traversal {
            // Each piece's records check the order inside it.
            let mut lines = text.lines().filter(|line| !line.starts_with('#'));
            let mut first = None;
            for line in [lines.next(), lines.next_back()].into_iter().flatten() {
                match traversal.place(line) {
                    Some(Place::Past) => self.over = true,
                    Some(_) => {}
                    None => return Some(Err(out_of_order())),
                }
                first.get_or_insert(traversal.passed);
            }
            let read = traversal.read_from(first.unwrap_or(0));
            queried = (read.iter()).any(|&(start, end)| start < self.reader.offset && from < end);
        }
        Some(Ok(Piece {
            text,
            queried,
            traversal: self.fresh.clone(),
        }))
    }
}

/// The lines of a contig, or of a part of one, for a walk by locus on any thread.
pub struct Stretch {
    pub contig: String,
    /// The first and the last of the stretch's own loci: the next stretch has those after it.
    pub from: i64,
    pub to: i64,
    /// What the stretch's lines cover of its loci, in order and apart.
    pub covered: Vec<(i64, i64)>,
    /// Its lines, after those of the stretches before that reach into it.
    piece: Piece,
}

impl Stretch {
    /// [`Piece::records`], those of the stretches before that reach into this one among them.
    pub fn records<'a>(&'a self, file: &'a VcfFile) -> Records<'a> {
        self.piece.records(file)
    }

    /// The lines that reach past [`Self::to`], now that it is known.
    fn close(&mut self, to: i64) -> Result<String, Failure> {
        self.to = to;
        let mut past = String::new();
        for line in (self.piece.text.lines()).filter(|line| !line.starts_with('#')) {
            let (_, start, stop) = line_span(line).ok_or_else(out_of_order)?;
            let stop = match stop {
                Some(stop) => stop,
                None => only_end(line).ok_or_else(out_of_order)?.max(start),
            };
            // The file goes back.
            if start > to.saturating_add(1) {
                return Err(out_of_order());
            }
            if stop > to {
                past.push_str(line);
                past.push('\n');
            }
            let (start, stop) = (start.max(self.from), stop.min(to));
            match self.covered.last_mut() {
                Some((_, last)) if start <= *last + 1 => *last = stop.max(*last),
                _ if start <= stop => self.covered.push((start, stop)),
                _ => {}
            }
        }
        Ok(past)
    }
}

/// The value of a line's one `END`.
fn only_end(line: &str) -> Option<i64> {
    let mut ends = (line.split('\t').nth(7)?.split(';')).filter(|field| field.starts_with("END"));
    let end = ends.next()?.strip_prefix("END=")?;
    number(end).filter(|_| ends.next().is_none()).map(i64::from)
}

/// The stretches a file's pieces make: one for each contig a piece has. A file whose contigs are
/// not each in one block, or whose starts go back, is a [`Failure::Read`].
pub struct Stretches<I> {
    pieces: I,
    /// The last one is open: its lines are not all read, or where the next one starts is not.
    ready: VecDeque<Stretch>,
    contigs: HashSet<String>,
    over: bool,
}

impl<I: Iterator<Item = Result<Piece, Failure>>> Stretches<I> {
    pub fn new(pieces: I) -> Self {
        Stretches {
            pieces,
            ready: VecDeque::new(),
            contigs: HashSet::new(),
            over: false,
        }
    }

    fn cut(&mut self, piece: Piece) -> Result<(), Failure> {
        let Piece {
            text,
            traversal,
            queried,
        } = piece;
        let mut rest = text.as_str();
        while let Some(line) = rest.lines().find(|line| !line.starts_with('#')) {
            let (contig, from, _) = line_span(line).ok_or_else(out_of_order)?;
            let mut length = 0;
            for line in rest.split_inclusive('\n') {
                let named = (line.strip_prefix(contig)).is_some_and(|line| line.starts_with('\t'));
                if !named && !line.starts_with('#') {
                    break;
                }
                length += line.len();
            }
            if (self.ready.back()).is_none_or(|last| last.contig != contig)
                && !self.contigs.insert(contig.to_string())
            {
                return Err(out_of_order());
            }
            self.ready.push_back(Stretch {
                contig: contig.to_string(),
                from,
                to: i64::MAX,
                covered: Vec::new(),
                piece: Piece {
                    text: rest[..length].to_string(),
                    traversal: traversal.clone(),
                    queried,
                },
            });
            rest = &rest[length..];
        }
        Ok(())
    }

    fn whole(&mut self) -> Result<Option<Stretch>, Failure> {
        while self.ready.len() < 2 && !self.over {
            match self.pieces.next().transpose()? {
                Some(piece) => self.cut(piece)?,
                None => self.over = true,
            }
        }
        let Some(mut stretch) = self.ready.pop_front() else {
            return Ok(None);
        };
        match self.ready.front_mut() {
            Some(next) if next.contig == stretch.contig => {
                let past = stretch.close(next.from - 1)?;
                next.piece.text.insert_str(0, &past);
            }
            _ => drop(stretch.close(i64::MAX - 1)?),
        }
        Ok(Some(stretch))
    }
}

impl<I: Iterator<Item = Result<Piece, Failure>>> Iterator for Stretches<I> {
    type Item = Result<Stretch, Failure>;

    fn next(&mut self) -> Option<Self::Item> {
        self.whole().transpose()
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
    /// The first of the intervals that ended between the last line and the one before it.
    passed: usize,
    /// [`Self::queried`]'s blocks, one per interval.
    queried: Arc<[(u64, u64)]>,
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
            passed: 0,
            queried: Arc::default(),
        })
    }

    /// The traversal of a file with a Tribble index, which reads `blocks`, from a first byte to a
    /// last, for the intervals: htsjdk decodes all a block holds, up to one record past the interval,
    /// so it refuses a malformed line there that no interval has.
    pub fn queried(mut self, blocks: Vec<(u64, u64)>) -> Self {
        self.queried = blocks.into();
        self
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
        self.passed = self.at;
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

    /// Whether the last line, outside the intervals and `offset` bytes into the file, is in a block
    /// read for the next interval, or for one it is the first line past.
    fn decoded(&self, offset: u64) -> bool {
        (self.read_from(self.passed).iter()).any(|&(from, to)| (from..to).contains(&offset))
    }

    /// The blocks of the intervals from the one at `first` to the last line's next one.
    fn read_from(&self, first: usize) -> &[(u64, u64)] {
        let asked = first..self.end.min(self.at + 1);
        self.queried.get(asked).unwrap_or(&[])
    }

    /// Whether the last line's record, which stops at `stop`, overlaps an interval.
    fn overlaps(&self, stop: i64) -> bool {
        self.at < self.end && self.spans[self.at].0 <= stop
    }
}

/// A sorted VCF's records about where a traversal is, read as the traversal moves forward: what a
/// tool that queries a feature input at each of its own records needs of it. Their genotypes are
/// what the records given to [`Window::new`] do with them.
///
/// Lines the traversal has passed are not decoded, but for one that may be malformed, and lines it
/// never reaches are not read: the reference queries by the index, so it does not see them either.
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
    /// How far the reference has read: see [`LOOKAHEAD`].
    cached: (usize, i64),
}

/// `VariantWalkerBase.DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES`: a query its feature cache does not hold decodes
/// every record from its start to this many bases past its end.
pub(crate) const LOOKAHEAD: i64 = 100_000;

impl<'a> Window<'a> {
    /// `order` is the contigs in the traversal's order.
    pub fn new(records: Records<'a>, order: impl Iterator<Item = &'a str>) -> Self {
        Window {
            records,
            ranks: order.enumerate().map(|(rank, name)| (name, rank)).collect(),
            held: VecDeque::new(),
            pending: None,
            ended: false,
            contig: (String::new(), None),
            read: (0, 0),
            reached: (0, 0),
            cached: (0, 0),
        }
    }

    /// The next record line's rank and start, and its stop if [`line_span`] tells it, or what is
    /// pending; `None` at the end. The outer `None` is [`Self::reach`]'s.
    #[allow(clippy::type_complexity)]
    fn next_line(&mut self) -> Option<Option<((usize, i64), Option<i64>)>> {
        if let Some(pending) = self.pending.take() {
            return Some(Some(pending));
        }
        while !self.ended {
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
            return Some(Some((self.read, stop)));
        }
        Some(None)
    }

    /// `None` when the line, which no query asks for, does not decode.
    fn pass_over(&mut self, ends: Option<i64>) -> Option<()> {
        self.records.pass_over(ends).ok()
    }

    /// The rest of what the reference read, once the traversal is over. `None` when a line of it
    /// does not decode.
    pub fn finish(mut self) -> Option<()> {
        while let Some((at, ends)) = self.next_line()? {
            if at > self.cached {
                break;
            }
            self.pass_over(ends)?;
        }
        Some(())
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
        if self.cached < (rank, stop) {
            self.cached = (rank, stop + LOOKAHEAD);
        }
        while let Some((at, ends)) = self.next_line()? {
            if at > (rank, stop) {
                self.pending = Some((at, ends));
                break;
            }
            if at.0 < rank || (at.1 < start && ends.is_some_and(|stop| stop < start)) {
                self.pass_over(ends)?;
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

    /// Whatever the pieces, the stretches walk each base some record covers once and in order, with
    /// the records a scan finds over it; `covered` is those bases.
    #[test]
    fn stretches_walk_each_base_once() {
        let header = "##fileformat=VCFv4.2\n\
                      ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                      ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let body = "1\t10\ta\tA\t<DEL>\t.\t.\tEND=80\n\
                    1\t12\tb\tACGTACGT\tA\t.\t.\t.\n\
                    #a comment\n\
                    1\t13\tc\tA\t<DEL>\t.\t.\tDP=4;END=40\n\
                    1\t13\td\tA\tC\t.\t.\t.\n\
                    1\t19\te\tA\t<DEL>\t.\t.\tEND=19\n\
                    1\t90\tf\tAC\tA\t.\t.\t.\n\
                    1\t95\tg\tA\t<DEL>\t.\t.\tEND=99\n\
                    12\t95\th\tA\t<DEL>\t.\t.\tEND=99\n\
                    2\t7\ti\tAC\tA\t.\t.\t.\n\
                    2\t8\tj\tA\tG\t.\t.\t.\n";
        let whole = htsjdk_vcf::reader::read_vcf(&format!("{header}{body}")).unwrap();
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let mut scanned = Vec::new();
        for contig in ["1", "12", "2"] {
            for locus in 1..100 {
                let over: String = (whole.records.iter())
                    .filter(|r| r.contig == contig && (r.start..=r.stop).contains(&locus))
                    .map(|r| r.id.as_str())
                    .collect();
                if !over.is_empty() {
                    scanned.push((contig.to_string(), locus, over));
                }
            }
        }
        for size in 1..body.len() + 2 {
            let lines = LineReader::new(Box::new(body.as_bytes()), true);
            let (mut walked, mut covered) = (Vec::new(), Vec::new());
            for stretch in Stretches::new(Pieces::new(lines, None, size)) {
                let stretch = stretch.unwrap();
                let mut window = gatk_tools::genotype_gvcfs::LocusWindow::new(stretch.to);
                let mut records = stretch.records(&file).map(Result::unwrap);
                loop {
                    let record = records.next();
                    let until = record.as_ref().map_or(i64::MAX, |record| record.start);
                    let visited = window.walk_to(until, |locus, over: &[VariantContext]| {
                        if locus >= stretch.from {
                            let over = over.iter().map(|record| record.id.as_str()).collect();
                            walked.push((stretch.contig.clone(), locus, over));
                        }
                        Ok::<_, ()>(())
                    });
                    visited.unwrap();
                    let Some(record) = record else { break };
                    assert!(window.push(record));
                }
                for &(from, to) in &stretch.covered {
                    covered.extend((from..=to).map(|locus| (stretch.contig.clone(), locus)));
                }
            }
            assert_eq!(walked, scanned, "size {size}");
            let loci = scanned
                .iter()
                .map(|(contig, locus, _)| (contig.clone(), *locus));
            assert_eq!(covered, loci.collect::<Vec<_>>(), "size {size}");
        }
        // A contig in two blocks, and a start that goes back.
        for more in ["1\t100\t.\tA\tC\t.\t.\t.\n", "2\t6\t.\tA\tC\t.\t.\t.\n"] {
            let body = format!("{body}{more}");
            for size in 1..body.len() + 2 {
                let lines = LineReader::new(Box::new(std::io::Cursor::new(body.clone())), true);
                let mut stretches = Stretches::new(Pieces::new(lines, None, size));
                assert!(stretches.any(|stretch| match stretch {
                    // The records' own order is checked as they are read.
                    Ok(stretch) => {
                        let starts: Vec<_> = stretch
                            .records(&file)
                            .map(|record| record.unwrap().start)
                            .collect();
                        !starts.is_sorted()
                    }
                    Err(_) => true,
                }));
            }
        }
    }

    /// At every query of a traversal that moves forward, the window holds what a scan of the file
    /// finds, genotypes included; one that goes back, or a file that does, is refused.
    #[test]
    fn a_window_holds_what_a_scan_finds() {
        let header = "##fileformat=VCFv4.2\n\
                      ##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n\
                      ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        let body = "1\t10\t.\tA\tC\t.\t.\t.\tGT\t0/1\n\
                    1\t12\t.\tACGTACGT\tA\t.\t.\t.\tGT\t0/1\n\
                    1\t13\t.\tA\t<DEL>\t.\t.\tEND=40\tGT\t0/1\n\
                    1\t19\t.\tA\tC\t.\t.\t.\tGT\t0/1\n\
                    other\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\n\
                    2\t7\t.\tAC\tA\t.\t.\t.\tGT\t0/1\n\
                    2\t7\t.\tA\tG\t.\t.\t.\tGT\t0/1\n\
                    3\t9\t.\tA\tG\t.\t.\t.\tGT\t0/1\n";
        let whole = htsjdk_vcf::reader::read_vcf(&format!("{header}{body}")).unwrap();
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let window = |body: &'static str| {
            Window::new(
                Records::new(Body::Text(body.lines()), &file, 4),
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
        let unsorted = "1\t10\t.\tA\tC\t.\t.\t.\tGT\t0/1\n1\t9\t.\tA\tC\t.\t.\t.\tGT\t0/1\n";
        assert!(window(unsorted).reach("1", 20, 20).is_none());
    }

    /// A line no query asks for is refused all the same when the codec refuses it, up to where the
    /// reference has read, and `ordinary` vouches for none that it does.
    #[test]
    fn a_malformed_line_passed_over_is_refused() {
        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let passes = |position: i64, rest: &str| {
            let body = format!("1\t{position}\t{rest}\n");
            let records = Records::new(Body::Text(body.lines()), &file, 2);
            let mut window = Window::new(records, ["1", "2"].into_iter());
            let after = window.reach("1", 50, 50).is_some() && window.finish().is_some();
            // Passed over in the middle of the traversal, and with its contig.
            let records = Records::new(Body::Text(body.lines()), &file, 2);
            let mut window = Window::new(records, ["1", "2"].into_iter());
            let within = window.reach("2", 50, 50).is_some();
            (after, within)
        };
        let good = [
            ".\tA\tC\t.\t.\t.",
            "rs1\tac\tT,<DEL>,*\t50.1\tq10;q20\tDP=1;AF=0.1,0.2",
            ".\tN\t.\t-1\tPASS\tEND=70",
            ".\tA\tC\t.\t.\tEND=70",
            ".\tA\tA[2:7[\t1e3\tPASS\tDB",
        ];
        let bad = [
            "\tA\tC\t.\t.\t.",
            ".\t\tC\t.\t.\t.",
            ".\tA\t\t.\t.\t.",
            ".\tA\tC,\t.\t.\t.",
            ".\tA\ta\t.\t.\t.",
            ".\tA\tC,c\t.\t.\t.",
            ".\tR\tC\t.\t.\t.",
            ".\t<A>\tC\t.\t.\t.",
            ".\tA\tI2\t.\t.\t.",
            ".\tA\tC\tx\t.\t.",
            ".\tA\tC\t\t.\t.",
            ".\tA\tC\t.\t0\t.",
            ".\tA\tC\t.\t\t.",
            ".\tA\tC\t.\t.\t",
            ".\tA\tC\t.\t.\tA B",
            ".\tA\tC\t.\t.\tEND=x",
            ".\tA\tC\t.\t.\t.\tGT\t0/1",
        ];
        for position in [10, 60, 100_050] {
            for rest in good {
                assert_eq!(passes(position, rest), (true, true), "{position} {rest}");
            }
            for rest in bad {
                assert_eq!(passes(position, rest), (false, false), "{position} {rest}");
            }
        }
        assert_eq!(passes(100_051, bad[0]), (true, false));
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

    /// What an interval's block holds is refused up to the first line past the interval, and no
    /// other line outside is.
    #[test]
    fn a_malformed_line_in_an_intervals_block_is_refused() {
        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let intervals = [(140, 150), (180, 180)].map(|(start, end)| SimpleInterval {
            contig: "1".to_string(),
            start,
            end,
        });
        let line = |index: usize, bad: usize| {
            let reference = if index == bad { "!" } else { "A" };
            format!("1\t{}\t.\t{reference}\tC\t.\t.\t.\n", 110 + 10 * index)
        };
        let length = line(0, 0).len() as u64;
        // Which of ten lines, malformed, is refused; the blocks count in lines.
        let refused = |blocks: &[(u64, u64)]| -> Vec<usize> {
            let blocks: Vec<_> = (blocks.iter())
                .map(|(from, to)| (from * length, to * length))
                .collect();
            let refuses = |bad: &usize| {
                let body: String = (0..10).map(|index| line(index, *bad)).collect();
                let reader = std::io::Cursor::new(body.into_bytes());
                let lines = LineReader::new(Box::new(reader), false);
                let traversal = Traversal::of(Some(&intervals)).unwrap();
                let traversal = traversal.map(|traversal| traversal.queried(blocks.clone()));
                let mut records = Records::new(Body::Stream(lines), &file, 2).through(traversal);
                records.any(|record| record.is_err())
            };
            (0..10).filter(refuses).collect()
        };
        assert_eq!(refused(&[]), [3, 4, 7]);
        assert_eq!(refused(&[(2, 7), (7, 10)]), [2, 3, 4, 5, 7, 8]);
        assert_eq!(refused(&[(3, 5), (6, 8)]), [3, 4, 6, 7]);
    }
}
