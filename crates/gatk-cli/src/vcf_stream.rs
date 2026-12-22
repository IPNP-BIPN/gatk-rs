//! A VCF's records one at a time, for a tool that never needs two of them at once.
//!
//! `htsjdk_vcf::reader::read_vcf` decodes the whole file before the first record is looked at,
//! which on a chromosome of gnomAD is five million contexts held at once. This is its record loop
//! (the `Eager` branch of `read_vcf_with`) as an iterator: the same counter, the same `#` lines
//! skipped without a count, and the same lazy genotype context over the line's own text.

use htsjdk_vcf::genotype_parse::{parse_genotypes, GenotypeContext};
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::header_parse::VcfVersion;
use htsjdk_vcf::reader::VcfFile;
use htsjdk_vcf::record_parse::{decode_line_with, InfoTypes, RecordError};
use htsjdk_vcf::variant::VariantContext;
use htsjdk_vcf::VcfHeader;
use std::collections::VecDeque;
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
    reader: Box<dyn std::io::BufRead>,
    strict: bool,
    bytes: Vec<u8>,
}

impl LineReader {
    pub fn new(reader: Box<dyn std::io::BufRead>, strict: bool) -> Self {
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
type Skip<'a> = Box<dyn FnMut(&str) -> bool + 'a>;

/// The records after a header `read_vcf` established from `header_lines` lines of text.
pub struct Records<'a> {
    body: Body<'a>,
    line: String,
    header: &'a VcfHeader,
    /// The header's INFO types, built once: `decode_line` rebuilds them for every line.
    info_types: InfoTypes,
    version: VcfVersion,
    line_number: usize,
    samples: Arc<[String]>,
    samples_were_already_sorted: bool,
    /// A record line this answers `true` for is counted and passed over without being decoded.
    skip: Option<Skip<'a>>,
}

impl<'a> Records<'a> {
    /// `body` is what follows the header, which was `header_lines` lines long.
    pub fn new(body: Body<'a>, file: &'a VcfFile, header_lines: usize) -> Self {
        let header = &file.header;
        Records {
            body,
            line: String::new(),
            header,
            info_types: InfoTypes::new(header),
            version: file.codec_version,
            line_number: header_lines,
            samples: Arc::from(header.samples.clone()),
            samples_were_already_sorted: header.samples.windows(2).all(|pair| {
                htsjdk_vcf::genotype_type::compare_sample_names(&pair[0], &pair[1])
                    != std::cmp::Ordering::Greater
            }),
            skip: None,
        }
    }

    /// The same records, less those whose line `skip` answers `true` for, which are counted as
    /// records (the line numbers of later refusals do not move) and never decoded.
    pub fn skipping(mut self, skip: impl FnMut(&str) -> bool + 'a) -> Self {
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
            match &mut self.body {
                Body::Text(lines) => {
                    let next = lines.next()?;
                    self.line.clear();
                    self.line.push_str(next);
                }
                Body::Stream(reader) => match reader.next_line(&mut self.line) {
                    Ok(true) => {}
                    Ok(false) => return None,
                    Err(error) => return Some(Err(Failure::Read(error))),
                },
            }
            if !self.line.starts_with('#')
                && self.skip.as_mut().is_some_and(|skip| skip(&self.line))
            {
                self.line_number += 1;
                continue;
            }
            if !self.line.starts_with('#') {
                if let Some(taken) = take(&self.line) {
                    self.line_number += 1;
                    return Some(Ok(Taken::Line(taken)));
                }
            }
            let line = self.line.as_str();
            let decoded = match decode_line_with(
                line,
                self.header,
                &self.info_types,
                self.line_number,
                self.version,
            ) {
                Ok(Some(decoded)) => decoded,
                // A `#` line: no record and no increment of the counter.
                Ok(None) => continue,
                Err(error) => return Some(Err(Failure::Record(error))),
            };
            self.line_number += 1;
            let mut variant = decoded.variant;
            if let Some(block) = decoded.genotype_block {
                let context = GenotypeContext {
                    line,
                    header: self.header,
                    version: self.version,
                    contig: &variant.contig,
                    pos: variant.start,
                    line_number: self.line_number,
                };
                match parse_genotypes(&block, &variant.alleles, &context) {
                    Ok(genotypes) => {
                        variant.genotypes =
                            GenotypesContext::lazy(genotypes, block, self.samples.clone());
                        if !self.samples_were_already_sorted {
                            variant.genotypes.decode();
                        }
                    }
                    Err(error) => return Some(Err(Failure::Record(error))),
                }
            }
            return Some(Ok(Taken::Record(variant)));
        }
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

/// A sorted feature file read along a traversal sorted as it is, holding only the records around
/// the one at hand: what `FeatureContext.getValues` is to a walker.
pub struct FeatureWindow<'a> {
    records: Records<'a>,
    /// The file's contigs, in its header's order.
    contigs: Vec<String>,
    /// The records read and not yet passed, with their contig's rank.
    window: VecDeque<(usize, VariantContext)>,
    /// The rank and start of the last record read, and of the last query.
    read: (usize, i64),
    asked: (usize, i64),
    finished: bool,
    /// The file from its start, for [`all_declared`](Self::all_declared) to be answered once.
    again: Box<dyn Fn() -> Option<LineReader> + 'a>,
    all_declared: Option<bool>,
}

impl<'a> FeatureWindow<'a> {
    pub fn new(
        records: Records<'a>,
        contigs: Vec<String>,
        again: impl Fn() -> Option<LineReader> + 'a,
    ) -> Self {
        FeatureWindow {
            records,
            contigs,
            window: VecDeque::new(),
            read: (0, 0),
            asked: (0, 0),
            finished: false,
            again: Box::new(again),
            all_declared: None,
        }
    }

    /// Whether the header declares the contig of every record, which a header need not.
    fn all_declared(&self) -> Option<bool> {
        let mut lines = (self.again)()?;
        let (mut line, mut last) = (String::new(), String::new());
        while lines.next_line(&mut line).ok()? {
            let contig = line.split('\t').next().unwrap_or_default();
            if contig == last || line.is_empty() || line.starts_with('#') {
                continue;
            }
            if !self.contigs.iter().any(|name| name == contig) {
                return Some(false);
            }
            last = contig.to_string();
        }
        Some(true)
    }

    /// The records overlapping `start..=stop` of `contig`, in file order. `None` when the file
    /// cannot be read, or when it or the queries are not sorted as its header's contigs are: the
    /// caller then reads the file whole.
    pub fn overlapping(
        &mut self,
        contig: &str,
        start: i64,
        stop: i64,
    ) -> Option<impl Iterator<Item = &VariantContext>> {
        if self.contigs.is_empty() {
            return None;
        }
        let rank = self.contigs.iter().position(|name| name == contig);
        if rank.is_none() {
            // No telling where in the file the records of such a contig would be, if it has any.
            if self.all_declared.is_none() {
                self.all_declared = Some(self.all_declared()?);
            }
            if self.all_declared == Some(false) {
                return None;
            }
        }
        if let Some(rank) = rank {
            if (rank, start) < self.asked {
                return None;
            }
            self.asked = (rank, start);
            // The next contig's first record is read ahead of the last queries of this one.
            self.window
                .retain(|(at, record)| *at > rank || *at == rank && record.stop >= start);
            while !self.finished && self.read <= (rank, stop) {
                let Some(record) = self.records.next() else {
                    self.finished = true;
                    break;
                };
                let record = record.ok()?;
                let at = self
                    .contigs
                    .iter()
                    .position(|name| *name == record.contig)?;
                if (at, record.start) < self.read {
                    return None;
                }
                self.read = (at, record.start);
                if at > rank || (at == rank && record.stop >= start) {
                    self.window.push_back((at, record));
                }
            }
        }
        Some(
            self.window
                .iter()
                .filter(move |(at, record)| {
                    Some(*at) == rank && record.start <= stop && start <= record.stop
                })
                .map(|(_, record)| record),
        )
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

    /// Each query sees the records over it, a long one included, however many contigs the file
    /// has between them, and a query or a file that goes back is refused.
    #[test]
    fn a_feature_window_follows_a_sorted_traversal() {
        let header = "##fileformat=VCFv4.2\n##contig=<ID=1>\n##contig=<ID=2>\n##contig=<ID=3>\n\
                      ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
                      #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let file = htsjdk_vcf::reader::read_vcf(header).unwrap();
        let contigs = || ["1", "2", "3"].map(str::to_string).to_vec();
        let body = "1\t10\t.\tA\t<DEL>\t.\t.\tEND=50\n1\t20\t.\tA\tC\t.\t.\t.\n\
                    2\t5\t.\tA\tC\t.\t.\t.\n3\t7\t.\tACG\tA\t.\t.\t.\n";
        let records = |body: &'static str| Records::new(Body::Text(body.lines()), &file, 6);
        let again =
            |body: &'static str| move || Some(LineReader::new(Box::new(body.as_bytes()), true));
        let mut window = FeatureWindow::new(records(body), contigs(), again(body));
        let mut starts = |contig, start, stop| -> Option<Vec<i64>> {
            let found = window.overlapping(contig, start, stop)?;
            Some(found.map(|record| record.start).collect())
        };
        assert_eq!(starts("1", 1, 5), Some(vec![]));
        assert_eq!(starts("1", 20, 22), Some(vec![10, 20]));
        assert_eq!(starts("1", 40, 40), Some(vec![10]));
        assert_eq!(starts("1", 60, 60), Some(vec![]));
        assert_eq!(starts("1", 70, 70), Some(vec![]));
        assert_eq!(starts("2", 5, 5), Some(vec![5]));
        assert_eq!(starts("3", 9, 9), Some(vec![7]));
        assert_eq!(starts("4", 9, 9), Some(vec![]));
        assert_eq!(starts("2", 5, 5), None);

        let body = "1\t20\t.\tA\tC\t.\t.\t.\n1\t10\t.\tA\tC\t.\t.\t.\n";
        let mut unsorted = FeatureWindow::new(records(body), contigs(), again(body));
        assert!(unsorted.overlapping("1", 30, 30).is_none());

        let body = "1\t20\t.\tA\tC\t.\t.\t.\n4\t10\t.\tA\tC\t.\t.\t.\n";
        let mut undeclared = FeatureWindow::new(records(body), contigs(), again(body));
        assert!(undeclared.overlapping("1", 5, 5).is_some());
        assert!(undeclared.overlapping("4", 10, 10).is_none());
    }
}
