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
    /// The lines are a VCF 3.3's, handed over as a VCF 4's.
    vcf3: bool,
    bytes: Vec<u8>,
    /// Where the next line starts, from where the reading did.
    offset: u64,
}

impl LineReader {
    pub fn new(reader: Box<dyn std::io::BufRead + Send>, strict: bool) -> Self {
        LineReader {
            reader,
            strict,
            vcf3: false,
            bytes: Vec::new(),
            offset: 0,
        }
    }

    /// The same lines, as the codec of the file at `path` reads them.
    pub fn of(mut self, path: &str) -> Self {
        self.vcf3 = gatk_tools::feature_codec::is_vcf3(path);
        self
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
        if self.vcf3 {
            *line = gatk_engine::vcf3::line(line).into_owned();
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
        let text = if self.strict {
            String::from_utf8(bytes)
                .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))?
        } else {
            String::from_utf8_lossy(&bytes).into_owned()
        };
        Ok(match self.vcf3 {
            true => gatk_engine::vcf3::lines(&text),
            false => text,
        })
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
        Ok((gatk_tools::feature_codec::declare_pl(header), count))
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

/// Where the record of a line is, with the record when only decoding the line could tell.
pub struct Met {
    pub start: i64,
    pub stop: i64,
    pub record: Option<VariantContext>,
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
        );
        let decoded = match decoded {
            Ok(decoded) => decoded,
            Err(error) => {
                return match without_empty_alts(line) {
                    Some(line) => self.decode(&line, line_number, sites, deferred),
                    None => Err(Failure::Record(error)),
                }
            }
        };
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

/// Whether a query of a [`Traversal`]'s intervals, from one of them on, reads a line that does not
/// say where it is and comes after the start of a record of a contig.
type Unplaced = Arc<dyn Fn(usize, &str, i64) -> bool + Send + Sync>;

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
                let span = line_span(&self.line);
                if let (None, Some(unplaced)) = (&span, &traversal.unplaced) {
                    if !unplaced(traversal.at, &traversal.contig, traversal.start) {
                        self.line_number += 1;
                        continue;
                    }
                }
                match span.and_then(|span| traversal.place(span)) {
                    Some(Place::Inside) => {}
                    Some(Place::Unsure) => unsure = true,
                    Some(place @ (Place::Outside | Place::Past)) => {
                        if self.queried || traversal.decoded(self.offset) {
                            if let Err(error) = self.meet() {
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

    /// [`next_with`](Self::next_with) for a tool that only counts the records: one whose line
    /// plainly holds a record at a valid interval is not decoded.
    pub fn next_counted(&mut self) -> Option<Result<Taken<()>, Failure>> {
        let sorted = self.decoder.samples_were_already_sorted;
        let genotypes = !self.decoder.samples.is_empty();
        self.next_with(&mut |line| {
            let span = line_span(line).filter(|(_, start, stop)| *start > 0 && stop.is_some());
            (sorted && span.is_some() && ordinary(line, genotypes)).then_some(())
        })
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

    /// `line` met by a query: refused when the codec refuses it, `None` for a `#` line, else where
    /// its record is.
    pub fn met(&mut self, line: &str) -> Result<Option<Met>, Failure> {
        self.line.clear();
        self.line.push_str(line);
        if line.starts_with('#') {
            return Ok(None);
        }
        self.meet()
    }

    /// [`Self::met`] of the line read last.
    fn meet(&mut self) -> Result<Option<Met>, Failure> {
        if let Some((_, start, Some(stop))) = line_span(&self.line) {
            if self.decoder.samples_were_already_sorted
                && ordinary(&self.line, !self.decoder.samples.is_empty())
            {
                self.line_number += 1;
                return Ok(Some(Met {
                    start,
                    stop,
                    record: None,
                }));
            }
        }
        Ok(self.decode()?.map(|record| Met {
            start: record.start,
            stop: record.stop,
            record: Some(record),
        }))
    }

    /// The record of `line`, which [`Self::met`] has taken and counted.
    pub fn record(&mut self, line: &str) -> Result<VariantContext, Failure> {
        self.line.clear();
        self.line.push_str(line);
        self.line_number -= 1;
        Ok(self.decode()?.expect("a record line"))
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
pub fn line_span(line: &str) -> Option<(&str, i64, Option<i64>)> {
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

/// A record line less the empty alleles that end its ALT, which htsjdk's `String.split` drops.
/// shortcut: not in a file read whole by `read_vcf`, which refuses them: htsjdk-rs's to fix.
fn without_empty_alts(line: &str) -> Option<String> {
    let mut fields: Vec<&str> = line.split('\t').collect();
    let alts = fields.get(4)?.strip_suffix(',')?.trim_end_matches(',');
    fields[4] = if alts.is_empty() { "." } else { alts };
    Some(fields.join("\t"))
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
    /// Where the traversal is at the start of the next piece, whose records go on from there.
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
        let (before, mut queried) = (self.traversal.clone(), false);
        if let Some(traversal) = &mut self.traversal {
            // Each piece's records check the order inside it, and see to a line that does not say
            // where it is.
            let mut spans = (text.lines())
                .filter(|line| !line.starts_with('#'))
                .filter_map(line_span);
            let mut first = None;
            for span in [spans.next(), spans.next_back()].into_iter().flatten() {
                match traversal.place(span) {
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
            traversal: before,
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
                if !past.is_empty() {
                    next.piece.text.insert_str(0, &past);
                    // The traversal is not further on than the first of the lines.
                    next.piece.traversal.clone_from(&stretch.piece.traversal);
                }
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
    unplaced: Option<Unplaced>,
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
            unplaced: None,
        })
    }

    /// The traversal of a file with a Tribble index, which reads `blocks`, from a first byte to a
    /// last, for the intervals: htsjdk decodes all a block holds, up to one record past the interval,
    /// so it refuses a malformed line there that no interval has. `unplaced` tells a line without a
    /// POS that a query reads from one that none does.
    pub fn queried(
        mut self,
        blocks: Vec<(u64, u64)>,
        unplaced: impl Fn(usize, &str, i64) -> bool + Send + Sync + 'static,
    ) -> Self {
        self.queried = blocks.into();
        self.unplaced = Some(Arc::new(unplaced));
        self
    }

    /// Where the next line of the file is, by its [`line_span`]; `None` when the file goes back.
    fn place(&mut self, (contig, start, stop): (&str, i64, Option<i64>)) -> Option<Place> {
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
        let intervals = [
            ("1", 11, 15),
            ("1", 17, 30),
            ("1", 78, 92),
            ("12", 90, 200),
            ("2", 8, 8),
        ];
        let intervals = intervals.map(|(contig, start, end)| {
            SimpleInterval::new(contig, start, end).expect("an interval")
        });
        for walk in [None, Some(&intervals[..])] {
            let traversal = Traversal::of(walk).unwrap();
            let within = |contig: &str, locus: i64| {
                walk.is_none_or(|intervals| {
                    (intervals.iter()).any(|interval| {
                        let loci = i64::from(interval.start)..=i64::from(interval.end);
                        interval.contig == contig && loci.contains(&locus)
                    })
                })
            };
            let mut scanned = scanned.clone();
            scanned.retain(|(contig, locus, _)| within(contig, *locus));
            for size in 1..body.len() + 2 {
                let lines = LineReader::new(Box::new(body.as_bytes()), true);
                let (mut walked, mut covered) = (Vec::new(), Vec::new());
                for stretch in Stretches::new(Pieces::new(lines, traversal.clone(), size)) {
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
                // A record no interval has is not handed over.
                walked.retain(|(contig, locus, _)| within(contig, *locus));
                assert_eq!(walked, scanned, "size {size}");
                covered.retain(|(contig, locus)| within(contig, *locus));
                let loci = scanned
                    .iter()
                    .map(|(contig, locus, _)| (contig.clone(), *locus));
                assert_eq!(covered, loci.collect::<Vec<_>>(), "size {size}");
            }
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

    /// A line a query meets is refused where the codec refuses it, and `ordinary` vouches for none
    /// that it does; the record of one it takes is the codec's.
    #[test]
    fn a_line_met_is_refused_as_the_codec_refuses_it() {
        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let taken = |rest: &str| {
            let line = format!("1\t60\t{rest}");
            let mut records = Records::new(Body::Text("".lines()), &file, 2);
            let Ok(met) = records.met(&line) else {
                return false;
            };
            let (met, record) = (met.unwrap(), records.record(&line).unwrap());
            let line = without_empty_alts(&line).unwrap_or(line);
            let whole = htsjdk_vcf::reader::read_vcf(&format!("{header}{line}\n")).unwrap();
            assert_eq!((met.start, met.stop), (record.start, record.stop), "{rest}");
            assert_eq!([record], whole.records[..], "{rest}");
            true
        };
        let good = [
            ".\tA\tC\t.\t.\t.",
            "rs1\tac\tT,<DEL>,*\t50.1\tq10;q20\tDP=1;AF=0.1,0.2",
            ".\tN\t.\t-1\tPASS\tEND=70",
            ".\tA\tC\t.\t.\tEND=70",
            ".\tA\tA[2:7[\t1e3\tPASS\tDB",
            // `String.split` drops the empty alleles at the end, and those only.
            ".\tA\tC,\t.\t.\t.",
            ".\tA\tC,,\t.\t.\t.",
            ".\tA\t,\t.\t.\t.",
        ];
        let bad = [
            "\tA\tC\t.\t.\t.",
            ".\t\tC\t.\t.\t.",
            ".\tA\t\t.\t.\t.",
            ".\tA\t,C\t.\t.\t.",
            ".\tA\tC,,T\t.\t.\t.",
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
        for rest in good {
            assert!(taken(rest), "{rest}");
        }
        for rest in bad {
            assert!(!taken(rest), "{rest}");
        }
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
                let traversal =
                    traversal.map(|traversal| traversal.queried(blocks.clone(), |_, _, _| true));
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
