//! htsjdk's feature readers: the records they hand over, and what they throw at a line that a codec
//! refuses.
//!
//! Every VCF of this workspace is read through here and not through `htsjdk_vcf` directly, which
//! takes a few records that htsjdk's `AbstractVCFCodec` refuses or reads otherwise.

use htsjdk_vcf::genotype_parse::{parse_genotypes, GenotypeContext};
use htsjdk_vcf::header_parse::VcfVersion;
pub use htsjdk_vcf::reader::{GenotypeParsing, ReadError, ReadFailure, VcfFile};
use htsjdk_vcf::record_parse::{self, DecodedRecord, InfoTypes, RecordError};
use htsjdk_vcf::variant::{VariantContext, NO_LOG10_PERROR};
use htsjdk_vcf::VcfHeader;

/// [`htsjdk_vcf::reader::read_vcf`].
pub fn read_vcf(text: &str) -> Result<VcfFile, ReadFailure> {
    read_vcf_with(text, GenotypeParsing::Eager)
}

/// [`htsjdk_vcf::reader::read_vcf_with`].
pub fn read_vcf_with(text: &str, parsing: GenotypeParsing) -> Result<VcfFile, ReadFailure> {
    let text = &*samples_named_once(text);
    let mut read = htsjdk_vcf::reader::read_vcf_with(text, parsing);
    if read.is_err() {
        let lines = text.split('\n');
        let plain: Vec<_> = lines.map(|line| plainly_spelt(line).ok_or(line)).collect();
        if plain.iter().any(Result::is_ok) {
            let plain: Vec<&str> = (plain.iter())
                .map(|line| line.as_deref().unwrap_or_else(|line| line))
                .collect();
            read = htsjdk_vcf::reader::read_vcf_with(&plain.join("\n"), parsing);
        }
    }
    let records = match &mut read {
        Ok(file) => &mut file.records,
        Err(failure) => &mut failure.records,
    };
    let refused = (records.iter_mut().enumerate())
        .find_map(|(at, record)| settle(record).err().map(|message| (at, message)));
    let Some((at, message)) = refused else {
        return read;
    };
    let mut records = std::mem::take(records);
    records.truncate(at);
    let header = text.lines().take_while(|line| !line.starts_with("#CHROM"));
    let line = header.count() + 1 + at + 1;
    Err(ReadFailure {
        error: ReadError::Record(malformed(line, &message)),
        records,
    })
}

/// `parseHeaderFromLines` keeps the samples in a `LinkedHashSet`: a name given twice is one sample,
/// and `ParsingUtils.split` leaves the columns that are then too many unread.
fn samples_named_once(text: &str) -> std::borrow::Cow<'_, str> {
    let mut start = 0;
    for line in text
        .split_inclusive('\n')
        .take_while(|line| line.starts_with('#'))
    {
        if line.starts_with("#CHROM") {
            let columns: Vec<&str> = line.trim_end_matches(['\n', '\r']).split('\t').collect();
            let mut seen = std::collections::HashSet::new();
            let kept: Vec<&str> = (columns.iter().enumerate())
                .filter(|(at, name)| *at < 9 || seen.insert(**name))
                .map(|(_, name)| *name)
                .collect();
            if kept.len() < columns.len() {
                let (before, after) = (&text[..start], &text[start + line.len()..]);
                return format!("{before}{}\n{after}", kept.join("\t")).into();
            }
            break;
        }
        start += line.len();
    }
    text.into()
}

/// [`htsjdk_vcf::record_parse::decode_line_with`].
pub fn decode_line_with(
    line: &str,
    header: &VcfHeader,
    info_types: &InfoTypes,
    line_number: usize,
    version: VcfVersion,
) -> Result<Option<DecodedRecord>, RecordError> {
    let decode =
        |line: &str| record_parse::decode_line_with(line, header, info_types, line_number, version);
    let mut decoded = decode(line).or_else(|error| match plainly_spelt(line) {
        Some(line) => decode(&line),
        None => Err(error),
    })?;
    if let Some(decoded) = &mut decoded {
        settle(&mut decoded.variant).map_err(|message| malformed(line_number + 1, &message))?;
    }
    Ok(decoded)
}

/// A record line that `htsjdk_vcf` refuses for a spelling that Java takes, in one that both take:
/// the empty alleles that end its ALT, which `String.split` drops, and a QUAL that
/// `Double.parseDouble` reads. `None` for a line without.
fn plainly_spelt(line: &str) -> Option<String> {
    let mut fields: Vec<&str> = line.split('\t').collect();
    if line.starts_with('#') || fields.len() < 6 {
        return None;
    }
    let mut plain = false;
    if let Some(alternates) = fields[4].strip_suffix(',') {
        let alternates = alternates.trim_end_matches(',');
        fields[4] = if alternates.is_empty() {
            "."
        } else {
            alternates
        };
        plain = true;
    }
    let quality = Some(fields[5])
        .filter(|quality| quality.parse::<f64>().is_err())
        .and_then(htsjdk_vcf::genotype_likelihoods::parse_java_double)
        .map(|quality| quality.to_string());
    if let Some(quality) = &quality {
        fields[5] = quality;
        plain = true;
    }
    plain.then(|| fields.join("\t"))
}

/// `VCFHeader.samplesWereAlreadySorted`.
pub fn samples_are_sorted(header: &VcfHeader) -> bool {
    header.samples.windows(2).all(|pair| {
        htsjdk_vcf::genotype_type::compare_sample_names(&pair[0], &pair[1])
            != std::cmp::Ordering::Greater
    })
}

/// `AbstractVCFCodec.decodeLoc` over the lines after a header: where each record is, refused where
/// the codec refuses it. Its genotypes are parsed where the samples are not sorted, as
/// `parseVCFLine` parses them whoever asks.
pub struct Sites {
    file: VcfFile,
    sorted: bool,
    info_types: InfoTypes,
    line_number: usize,
}

impl Sites {
    pub fn after(header: &str) -> Result<Sites, ReadError> {
        let file = read_vcf(header).map_err(|failure| failure.error)?;
        Ok(Sites {
            info_types: InfoTypes::new(&file.header),
            line_number: header.lines().count(),
            sorted: samples_are_sorted(&file.header),
            file,
        })
    }

    /// The contig, start and stop of a line's record; `None` for a `#` line.
    pub fn span<'l>(&mut self, line: &'l str) -> Result<Option<(&'l str, i64, i64)>, RecordError> {
        if line.starts_with('#') {
            return Ok(None);
        }
        let header = &self.file.header;
        if let Some((contig, start, Some(stop))) = line_span(line) {
            if self.sorted && ordinary(line, !header.samples.is_empty()) {
                self.line_number += 1;
                return Ok(Some((contig, start, stop)));
            }
        }
        let version = self.file.codec_version;
        let decoded = decode_line_with(line, header, &self.info_types, self.line_number, version)?;
        self.line_number += 1;
        let contig = line.split('\t').next().unwrap_or(line);
        let Some(DecodedRecord {
            variant,
            genotype_block,
            ..
        }) = decoded
        else {
            return Ok(None);
        };
        if let Some(block) = genotype_block.filter(|_| !self.sorted) {
            let context = GenotypeContext {
                line,
                header,
                version,
                contig,
                pos: variant.start,
                line_number: self.line_number,
            };
            parse_genotypes(&block, &variant.alleles, &context)?;
        }
        Ok(Some((contig, variant.start, variant.stop)))
    }
}

/// A record line's contig, start and, unless only decoding it tells, stop.
pub fn line_span(line: &str) -> Option<(&str, i64, Option<i64>)> {
    let mut fields = crate::vcf_text::columns(line);
    let contig = fields.next()?;
    let start: i32 = fields.next()?.parse().ok()?;
    let start = i64::from(start);
    let reference = fields.nth(1)?;
    let info = fields.nth(3)?;
    // Most records have none: one search is cheaper than a look at each key.
    let has_end = memchr::memmem::find(info.as_bytes(), b"END").is_some();
    let keys = has_end.then(|| info.split(';')).into_iter().flatten();
    let mut ends = keys.filter(|field| field.starts_with("END"));
    let stop = match (ends.next(), ends.next()) {
        (None, _) => Some(start + reference.len() as i64 - 1),
        (Some(end), None) => (end.strip_prefix("END="))
            .and_then(|end| end.parse::<i32>().ok())
            .map(i64::from)
            .filter(|end| *end >= start),
        _ => None,
    };
    Some((contig, start, stop))
}

/// Whether a record line with a [`line_span`] to its stop is one the codec decodes, whatever its
/// genotypes: the shapes nearly every line has. `false` only means that decoding it will tell.
pub fn ordinary(line: &str, genotypes: bool) -> bool {
    let bases = |allele: &str| {
        let plain =
            |base: u8| matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N');
        !allele.is_empty() && allele.bytes().all(plain)
    };
    let named = |allele: &str| {
        allele == "*" || (allele.len() > 2 && allele.starts_with('<') && allele.ends_with('>'))
    };
    let mut fields = crate::vcf_text::columns(line);
    let mut next = || fields.next().unwrap_or("");
    let (contig, start, id, reference) = (next(), next(), next(), next());
    let (alternates, quality, filter, info) = (next(), next(), next(), next());
    !contig.is_empty()
        && start.parse::<i32>().is_ok()
        && !id.is_empty()
        && bases(reference)
        && (alternates == "."
            || alternates.split(',').enumerate().all(|(index, allele)| {
                let mut before = alternates.split(',').take(index).chain([reference]);
                (bases(allele) || named(allele))
                    && !before.any(|other| other.eq_ignore_ascii_case(allele))
            }))
        && (quality == "." || quality.parse::<f64>().is_ok_and(|quality| quality >= 0.0))
        && ordinary_filter(filter)
        && !info.is_empty()
        && memchr::memchr(b' ', info.as_bytes()).is_none()
        && fields.next().is_some() == genotypes
}

/// Whether a FILTER column names nothing that the codec refuses.
pub fn ordinary_filter(column: &str) -> bool {
    !matches!(column, "" | "0")
        && column.bytes().all(|byte| byte.is_ascii_graphic())
        && !column.starts_with(';')
        && !column.contains(";;")
}

/// What htsjdk's codec does with a record that `htsjdk_vcf` has taken: its refusal, or the filters
/// it leaves.
fn settle(record: &mut VariantContext) -> Result<(), String> {
    // `Integer.parseInt`.
    let past_an_int = |position: i64| i32::try_from(position).is_err();
    if past_an_int(record.start) {
        return Err(format!(
            "{} is not a valid start position in the VCF format",
            record.start
        ));
    }
    if past_an_int(record.stop) && record.attributes.iter().any(|(key, _)| key == "END") {
        return Err("the END value in the INFO field is not valid".to_string());
    }
    // `CommonInfo.setLog10PError`, which quotes what it held before.
    if record.log10_p_error > 0.0 && record.log10_p_error != NO_LOG10_PERROR {
        return Err("BUG: log10PError cannot be > 0 : 1.0".to_string());
    }
    if let Some(filters) = record.filters.as_mut().filter(|filters| filters.len() > 1) {
        // `String.split` leaves out the empty names at the end, and a set holds each name once.
        while filters.last().is_some_and(String::is_empty) {
            filters.pop();
        }
        for at in (1..filters.len()).rev() {
            if filters[..at].contains(&filters[at]) {
                filters.remove(at);
            }
        }
    }
    check_filters(record.filters.as_deref())
}

/// `VariantContext.validateFilters`, whose message has a stray `;'`.
pub fn check_filters(filters: Option<&[String]>) -> Result<(), String> {
    let named = |name: &String| {
        let plain = |byte: u8| byte.is_ascii_graphic() && byte != b';';
        !name.is_empty() && name.bytes().all(plain)
    };
    match filters.into_iter().flatten().find(|name| !named(name)) {
        Some(name) => Err(format!(
            "Filter '{name}' contains an illegal character. It must conform to the regex \
             ;'^[!-:<-~]+$"
        )),
        None => Ok(()),
    }
}

/// `AbstractVCFCodec.generateException`.
fn malformed(line: usize, message: &str) -> RecordError {
    RecordError::Tribble(format!(
        "The provided VCF file is malformed at approximately line number {line}: {message}"
    ))
}

/// The class and the message of what the reader of the feature file `source` throws when its codec
/// refuses `line` with `class` and `message`, `place` saying where it was; without a source, what a
/// tool that reads the record's genotypes only later throws there.
pub fn unread(
    source: Option<&str>,
    line: &str,
    class: &'static str,
    message: &str,
    place: &str,
) -> (&'static str, String) {
    let alternates = line.split('\t').nth(4).unwrap_or_default().split(',');
    let alleles = 1 + alternates.filter(|allele| *allele != ".").count();
    if let Some(thrown) = negative_allele_index(message, alleles) {
        return thrown;
    }
    match source {
        // Where the line should be, Java prints the reader it came from.
        Some(source) if class == "java.lang.NumberFormatException" => {
            let what = if has_block_compressed_extension(source) {
                format!("Error parsing line: {line}")
            } else {
                format!("Error parsing LineIteratorImpl(SynchronousLineReader) {place}")
            };
            let refusal =
                format!("{what}, for input source: {source}\nCaused by: {class}: {message}");
            (MALFORMED_FEATURE_FILE, refusal)
        }
        // Not `CodecLineParsingException`, which keeps its message as it is.
        Some(source) if class.starts_with("htsjdk.tribble.TribbleException") => {
            (class, format!("{message}, for input source: {source}"))
        }
        _ => (class, message.to_string()),
    }
}

/// Where a file read from its start stops, past its `last` feature.
pub fn place_after(last: Option<(&str, i64, i64)>) -> String {
    last.map_or_else(
        || "at the first record".to_string(),
        |(contig, start, stop)| format!("just after record at: {contig}:{start}-{stop}"),
    )
}

pub const MALFORMED_FEATURE_FILE: &str = "htsjdk.tribble.TribbleException$MalformedFeatureFile";

/// The refusal of a genotype whose allele index is negative, which htsjdk leaves to the list of the
/// record's `alleles`; `None` when `message` is another refusal.
pub fn negative_allele_index(message: &str, alleles: usize) -> Option<(&'static str, String)> {
    let index: i32 = message
        .strip_prefix("The following invalid GT allele index was encountered in the file: ")?
        .parse()
        .ok()?;
    Some((
        "java.lang.IndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {alleles}"),
    ))
}

/// `FileExtensions.BLOCK_COMPRESSED`.
const BLOCK_COMPRESSED: [&str; 4] = [".gz", ".gzip", ".bgz", ".bgzf"];

/// `IOUtil.hasBlockCompressedExtension(String)` (htsjdk 5.0.0):
///
/// ```java
/// String cleanedPath = stripQueryStringIfPathIsAnHttpUrl(fileName);
/// for (final String extension : FileExtensions.BLOCK_COMPRESSED) {
///     if (cleanedPath.toLowerCase().endsWith(extension)) return true;
/// }
/// return false;
/// ```
///
/// The first line is not ported: a name starting `http://` or `https://` keeps its query string
/// here, so `https://h/x.rd.txt.gz?y` is not block compressed in this port and is in
/// htsjdk.
pub fn has_block_compressed_extension(name: &str) -> bool {
    let lower = name.to_lowercase();
    BLOCK_COMPRESSED
        .iter()
        .any(|extension| lower.ends_with(extension))
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    const GOOD: &str = "1\t5\t.\tA\tC\t.\t.\t.\n";

    #[test]
    fn a_sample_named_twice_is_one_sample() {
        let header = HEADER.replace("INFO\n", "INFO\tFORMAT\tb\ta\tb\n");
        assert_eq!(read_vcf(&header).unwrap().header.samples, ["b", "a"]);
        let record = "1\t5\t.\tA\tC\t.\t.\t.\tGT\t0/1\t1/1\t0/0\n";
        let file = read_vcf(&format!("{header}{record}")).unwrap();
        let genotypes = file.records[0].genotypes.try_get().unwrap();
        let of = |sample: usize| {
            (
                &genotypes[sample].sample_name[..],
                genotypes[sample].is_het(),
            )
        };
        assert_eq!([of(0), of(1)], [("b", true), ("a", false)]);
    }

    /// The refusal of the record after a good one, by the whole read and by the line's.
    fn refused(record: &str) -> String {
        let failure = read_vcf(&format!("{HEADER}{GOOD}{record}\n{GOOD}")).unwrap_err();
        assert_eq!(failure.records.len(), 1, "{record}");
        let ReadError::Record(error) = failure.error else {
            panic!("{record}");
        };
        let header = read_vcf(HEADER).unwrap();
        let types = InfoTypes::new(&header.header);
        let line = decode_line_with(record, &header.header, &types, 3, header.codec_version);
        assert_eq!(line.unwrap_err(), error, "{record}");
        let mut sites = Sites::after(HEADER).unwrap();
        assert_eq!(sites.span(GOOD.trim_end()), Ok(Some(("1", 5, 5))));
        assert_eq!(sites.span(record), Err(error.clone()), "{record}");
        error.message().to_string()
    }

    /// The first two as GATK 4.7.0.0 answered every tool of the VCF review.
    #[test]
    fn a_record_htsjdk_refuses_is_refused() {
        let at = "The provided VCF file is malformed at approximately line number 4: ";
        assert_eq!(
            refused("1\t3000000000\t.\tA\tC\t.\t.\t."),
            format!("{at}3000000000 is not a valid start position in the VCF format")
        );
        assert_eq!(
            refused("1\t9\t.\tA\t<DEL>\t.\t.\tEND=3000000000"),
            format!("{at}the END value in the INFO field is not valid")
        );
        assert_eq!(
            refused("1\t9\t.\tA\tC\t-5\t.\t."),
            format!("{at}BUG: log10PError cannot be > 0 : 1.0")
        );
        for (column, name) in [(";q", ""), ("q;;r", ""), ("low q", "low q")] {
            let told = format!("{at}Filter '{name}' contains an illegal character. ");
            let refusal = refused(&format!("1\t9\t.\tA\tC\t.\t{column}\t."));
            assert!(refusal.starts_with(&told), "{refusal}");
        }
    }

    #[test]
    fn a_line_spelt_as_java_allows_is_read() {
        let read = |alternates: &str, quality: &str| {
            let line = format!("1\t9\t.\tA\t{alternates}\t{quality}\t.\t.");
            let whole = read_vcf(&format!("{HEADER}{line}\n"))
                .unwrap()
                .records
                .remove(0);
            let header = read_vcf(HEADER).unwrap();
            let types = InfoTypes::new(&header.header);
            let one = decode_line_with(&line, &header.header, &types, 2, header.codec_version);
            let one = one.unwrap().unwrap().variant;
            let seen = |record: &VariantContext| {
                let alleles = record
                    .alternate_alleles()
                    .iter()
                    .map(|a| a.display_string());
                (alleles.collect::<Vec<_>>(), record.log10_p_error * -10.0)
            };
            assert_eq!(seen(&whole), seen(&one));
            seen(&whole)
        };
        let of =
            |alleles: &[&str]| -> Vec<String> { alleles.iter().map(|a| a.to_string()).collect() };
        for quality in ["50f", "50d", " 50 ", "0x1.9p5"] {
            assert_eq!(read("C", quality), (of(&["C"]), 50.0), "{quality}");
        }
        assert_eq!(read("C,", "50"), (of(&["C"]), 50.0));
        assert_eq!(read("C,G,,", "50f"), (of(&["C", "G"]), 50.0));
        assert_eq!(read(",", "50"), (of(&[]), 50.0));
        assert!(read_vcf(&format!("{HEADER}1\t9\t.\tA\tC\tx\t.\t.\n")).is_err());
    }

    #[test]
    fn filters_are_the_set_that_a_split_leaves() {
        let filters = |column: &str| {
            let text = format!("{HEADER}1\t9\t.\tA\tC\t.\t{column}\t.\n");
            read_vcf(&text).unwrap().records.remove(0).filters
        };
        let named = |names: &[&str]| Some(names.iter().map(ToString::to_string).collect());
        assert_eq!(filters("q10;"), named(&["q10"]));
        assert_eq!(filters("q10;s50;q10"), named(&["q10", "s50"]));
        assert_eq!(filters(";"), named(&[]));
        assert_eq!(filters("."), None);
        // Minus one is a missing quality in VCF 3, and minus ten is stored as one.
        for quality in ["-1", "-10", "0"] {
            let text = format!("{HEADER}1\t9\t.\tA\tC\t{quality}\t.\t.\n");
            assert!(read_vcf(&text).is_ok(), "{quality}");
        }
    }
}
