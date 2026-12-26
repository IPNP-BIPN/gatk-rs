//! A VCF data line as GATK writes it, made readable by a strict reader.
//!
//! GATK 4.7.0.0 writes an allele-specific INFO value with an empty element where an allele has no
//! data: Mutect2's GVCF carries `AS_MQ=57.52,`, the second element being `<NON_REF>`'s. VCF 4.5
//! §1 says "Zero length fields are not allowed, a dot (.) must be used instead", and §1.6.1.8
//! gives INFO as `key[=value[,...,value]]`. noodles refuses the line and keeps refusing it
//! (zaeleus/noodles#514); bcftools 1.25 reads the empty element as missing. Reading goes through
//! [`fill_empty_list_elements`] first, so `57.52,` is read as `57.52,.`, and so does writing: the
//! port writes `AS_MQ=57.52,.` where GATK 4.7.0.0 writes `AS_MQ=57.52,`, a deliberate divergence
//! (decision 0056, Benjamin, 2026-12-09) with the same value, both meaning missing.

use std::borrow::Cow;
use std::collections::HashSet;
use std::io::BufRead;

/// `line` with every empty element of an INFO list value replaced by `.`.
///
/// A whole empty value (`NS=`) is left as it is, an error for the reader as it is for noodles.
/// Header lines and lines without an INFO column come back unchanged. FORMAT values are not
/// touched: no golden written by GATK has an empty element there.
///
/// `is_list` says whether an INFO key holds a list. A key the header declares `Number=1` does not: its
/// commas are data, as in the base qualities of FlowFeatureMapper's `t0=,7@9`.
pub fn fill_empty_list_elements(line: &str, is_list: impl Fn(&str) -> bool) -> Cow<'_, str> {
    if line.starts_with('#') {
        return Cow::Borrowed(line);
    }
    let body = line.strip_suffix('\n').unwrap_or(line);
    let Some(info) = columns(body).nth(7) else {
        return Cow::Borrowed(line);
    };
    // Beside a comma there is an empty element where the value starts, ends or has another comma.
    let empty = |at: usize| {
        info[..at].ends_with('=') || matches!(info.as_bytes().get(at + 1), None | Some(b',' | b';'))
    };
    if !memchr::memchr_iter(b',', info.as_bytes()).any(empty) {
        return Cow::Borrowed(line);
    }
    let fixed: Vec<String> = info
        .split(';')
        .map(|entry| match entry.split_once('=') {
            Some((key, v)) if v.contains(',') && is_list(key) => {
                let v: Vec<&str> = v
                    .split(',')
                    .map(|e| if e.is_empty() { "." } else { e })
                    .collect();
                format!("{key}={}", v.join(","))
            }
            _ => entry.to_string(),
        })
        .collect();
    let fixed = fixed.join(";");
    if fixed == info {
        return Cow::Borrowed(line);
    }
    let mut columns: Vec<&str> = body.split('\t').collect();
    columns[7] = &fixed;
    Cow::Owned(columns.join("\t") + &line[body.len()..])
}

/// `line.split('\t')`, whose tabs `memchr` finds faster than the standard search of a character.
pub fn columns(line: &str) -> impl Iterator<Item = &str> {
    let mut tabs = memchr::memchr_iter(b'\t', line.as_bytes());
    let mut start = Some(0);
    std::iter::from_fn(move || {
        let from = start?;
        let tab = tabs.next();
        start = tab.map(|tab| tab + 1);
        Some(&line[from..tab.unwrap_or(line.len())])
    })
}

/// `reader.read_until(b'\n', line)`, whose newline `memchr` finds faster than the standard search.
pub fn read_line(reader: &mut impl BufRead, line: &mut Vec<u8>) -> std::io::Result<usize> {
    let before = line.len();
    loop {
        let available = match reader.fill_buf() {
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
            available => available?,
        };
        let newline = memchr::memchr(b'\n', available);
        let taken = newline.map_or(available.len(), |at| at + 1);
        line.extend_from_slice(&available[..taken]);
        reader.consume(taken);
        if newline.is_some() || taken == 0 {
            return Ok(line.len() - before);
        }
    }
}

/// The value of the first `END` of an INFO column.
pub fn end_value(info: &str) -> Option<&str> {
    let mut keys = memchr::memmem::find_iter(info.as_bytes(), b"END=");
    let at = keys.find(|&at| at == 0 || info.as_bytes()[at - 1] == b';')?;
    info[at + 4..].split(';').next()
}

/// What a VCF being written needs to fill its empty list elements: the INFO keys its header
/// declares `Number=1`, whose commas are data.
pub struct ListFiller {
    single: HashSet<String>,
}

impl ListFiller {
    /// From the header's text, or a whole VCF's.
    pub fn new(header: &str) -> ListFiller {
        let single = header
            .lines()
            .take_while(|line| line.starts_with('#'))
            .filter_map(|line| {
                let fields = line
                    .strip_prefix("##INFO=<")?
                    .split(",Description=")
                    .next()?;
                let mut fields = fields.split(',');
                let id = fields.clone().find_map(|field| field.strip_prefix("ID="))?;
                fields
                    .any(|field| field == "Number=1")
                    .then(|| id.to_string())
            })
            .collect();
        ListFiller { single }
    }

    /// [`fill_empty_list_elements`] of one line, with its newline or without.
    pub fn line<'a>(&self, line: &'a str) -> Cow<'a, str> {
        fill_empty_list_elements(line, |key| !self.single.contains(key))
    }

    /// [`fill_empty_list_elements`] of every line of a text.
    pub fn text<'a>(&self, text: &'a str) -> Cow<'a, str> {
        let mut filled = String::new();
        let mut copied = 0;
        let mut at = 0;
        for line in text.split_inclusive('\n') {
            if let Cow::Owned(new) = self.line(line) {
                filled.push_str(&text[copied..at]);
                filled.push_str(&new);
                copied = at + line.len();
            }
            at += line.len();
        }
        if copied == 0 {
            return Cow::Borrowed(text);
        }
        filled.push_str(&text[copied..]);
        Cow::Owned(filled)
    }
}

/// [`fill_empty_list_elements`] of every record of a whole VCF.
pub fn fill_text(text: &str) -> Cow<'_, str> {
    ListFiller::new(text).text(text)
}

/// The bytes of a VCF's text as htsjdk writes it: `VCFEncoder.VCF_CHARSET` is ISO-8859-1, a byte a
/// character, with `?` for one that has none there, which is what is read of a byte that is not UTF-8.
pub fn written(text: &str) -> Cow<'_, [u8]> {
    if text.is_ascii() {
        return Cow::Borrowed(text.as_bytes());
    }
    let byte = |character: char| u8::try_from(u32::from(character)).unwrap_or(b'?');
    Cow::Owned(text.chars().map(byte).collect())
}

/// Text whose every byte is a character, as `TabixReader.readLine` makes it: [`written`] gives the
/// bytes back.
pub fn latin1(bytes: &[u8]) -> Cow<'_, str> {
    match std::str::from_utf8(bytes) {
        Ok(text) if text.is_ascii() => Cow::Borrowed(text),
        _ => Cow::Owned(bytes.iter().map(|&byte| char::from(byte)).collect()),
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    #[test]
    fn a_character_is_written_as_one_byte() {
        let read = String::from_utf8_lossy(b"\xe9");
        for (text, bytes) in [
            ("d\u{e9}c", &b"d\xe9c"[..]),
            ("a\u{2192}b\u{1f600}", b"a?b?"),
            (&read, b"?"),
        ] {
            assert_eq!(&*super::written(text), bytes);
        }
        let utf8 = "\u{2192}".as_bytes();
        assert_eq!(&*super::written(&super::latin1(utf8)), utf8);
    }

    #[test]
    fn columns_are_what_a_split_gives_and_an_end_is_a_whole_key() {
        for line in ["", "\t", "a", "a\tb", "\ta\t\t", "a\u{e9}\tb\t"] {
            let split: Vec<&str> = line.split('\t').collect();
            assert_eq!(super::columns(line).collect::<Vec<_>>(), split, "{line:?}");
        }
        for (info, end) in [
            (".", None),
            ("CIEND=1;AEND=2", None),
            ("CIEND=1,2;END=30;END=40", Some("30")),
            ("END=;DP=1", Some("")),
        ] {
            assert_eq!(super::end_value(info), end, "{info}");
        }
    }

    #[test]
    fn a_line_is_read_over_the_ends_of_the_buffer() {
        let mut reader = std::io::BufReader::with_capacity(3, &b"\nab\nabcdefg\nlast"[..]);
        let mut lines = Vec::new();
        loop {
            let mut line = Vec::new();
            if super::read_line(&mut reader, &mut line).unwrap() == 0 {
                break;
            }
            lines.push(line);
        }
        assert_eq!(lines, [&b"\n"[..], b"ab\n", b"abcdefg\n", b"last"]);
    }

    fn fill(line: &str) -> Cow<'_, str> {
        super::fill_empty_list_elements(line, |key| key != "t0")
    }

    fn info(i: &str) -> String {
        format!("chr1\t10\t.\tA\tC,<NON_REF>\t.\t.\t{i}\tGT\t0/1")
    }

    #[test]
    fn empty_elements_become_missing() {
        assert_eq!(fill(&info("AS_MQ=57.52,")), info("AS_MQ=57.52,."));
        assert_eq!(fill(&info("X=,5")), info("X=.,5"));
        assert_eq!(fill(&info("DP=3;X=1,,2;DB")), info("DP=3;X=1,.,2;DB"));
    }

    #[test]
    fn everything_else_is_left_alone() {
        for i in [
            "NS=",
            "DB",
            "AS_MQ=57.52,60.00",
            "AS_MQ=57.52,.",
            ".",
            "t0=,7@9,,/3<",
        ] {
            assert!(matches!(fill(&info(i)), Cow::Borrowed(_)), "{i}");
        }
        let header = "##INFO=<ID=AS_MQ,Number=A,Type=Float,Description=\"a,\">";
        assert_eq!(fill(header), header);
        assert_eq!(fill("chr1\t10\t."), "chr1\t10\t.");
    }

    #[test]
    fn a_sites_only_line_keeps_its_newline() {
        let line = |mq: &str| format!("chr1\t10\t.\tA\tC,<NON_REF>\t.\t.\tDP=3;AS_MQ={mq}\n");
        assert_eq!(fill(&line("57.52,")), line("57.52,."));
    }

    #[test]
    fn a_whole_file_is_filled_but_for_the_single_values_its_header_declares() {
        let vcf = |mq: &str| {
            format!(
                "##fileformat=VCFv4.2\n\
                 ##INFO=<ID=AS_MQ,Number=A,Type=Float,Description=\"not ,Number=1, here\">\n\
                 ##INFO=<ID=t0,Number=1,Type=String,Description=\"base qualities\">\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 chr1\t9\t.\tA\tC\t.\t.\tDP=3\n\
                 chr1\t10\t.\tA\tC\t.\t.\tAS_MQ={mq};t0=,7@9\n\
                 chr1\t11\t.\tA\tC\t.\t.\tDP=4\n"
            )
        };
        assert_eq!(super::fill_text(&vcf("57.52,")), vcf("57.52,."));
        let filled = vcf("57.52,.");
        assert!(matches!(super::fill_text(&filled), Cow::Borrowed(_)));
    }
}
