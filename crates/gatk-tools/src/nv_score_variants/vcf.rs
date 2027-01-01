//! What pysam 0.22 and its htslib 1.18 do to a VCF that goes through them unchanged.
//!
//! `create_output_vcf.py` does not copy lines. It parses each record into BCF and formats it back,
//! so a float in INFO or FORMAT comes out with six significant digits, an integer loses its leading
//! zeros, a sample short of fields gets them as dots, and a tag the header does not define ends the
//! run. This is the part of `vcf.c` and `kstring.c` that a text VCF round trip goes through.
//!
//! The reference is GATK 4.7.0.0's Python. `create_output_vcf.py`, `models/wrapper.py`,
//! `encoders.py` and `nvscorevariants.py` are unchanged since 4.6.2.0, the image the port was
//! measured against (`docs/nvscorevariants.md`). The 4.7.0.0 tree pins `bioconda::pysam=0.22.0`
//! (`scripts/gatkcondaenv.yml.template`). No htslib source is in this checkout, so the htslib
//! functions each item models are named and not quoted. `NVScoreVariants.java` checks the Python
//! environment, extracts the model files, builds the script's command line and returns the
//! script's exit value; it opens neither the input VCF nor the output.
//!
//! # What is read and what is written
//!
//! The VCF half of the reference is `create_output_vcf.py`. Its loop, lines 23 to 37:
//!
//! ```python
//!     with open(scores_file) as scoredVariants:
//!         sv = next(scoredVariants)
//!         for variant in variant_file:
//!             scoredVariant = sv.split('\t')
//!             if variant.contig == scoredVariant[CONTIG_INDEX] and \
//!                variant.pos == int(scoredVariant[POS_INDEX]) and \
//!                variant.ref == scoredVariant[REF_INDEX] and \
//!                ', '.join(variant.alts or []) == re.sub('[\[\]]', '', scoredVariant[ALT_INDEX]):
//!
//!                     if len(scoredVariant) > KEY_INDEX:
//!                         variant.info.update({label: float(scoredVariant[KEY_INDEX])})
//!
//!                     vcfWriter.write(variant)
//!
//!                     sv = next(scoredVariants, None)
//! ```
//!
//! - **Read**: CHROM, POS, REF and ALT for the match above and for the encoders; INFO values by
//!   key, through `encoders.py:161`, `encoding[i] = variant.info.get(key, 0.0)` (which keys is
//!   `encode.rs`'s business); and `variant.stop` (`encoders.py:541`), which is [`Record::stop`]
//!   and so depends on an INFO `END`. FORMAT is never read by the tool.
//! - **Written by the tool**: one INFO value, `CNN_1D` or `CNN_2D` ([`Record::set_float`]), and one
//!   header line for it ([`Header::add_info`]).
//! - **Written by htslib on its own**: `END`, added, rewritten or dropped by `bcf_sync_end`
//!   (`Record::sync_end`), and every other field, which is parsed into BCF and printed back, not
//!   copied. That is where the bytes move, as the next four items say.
//! - Every Float, in INFO, FORMAT and QUAL, is held as a 32-bit float and printed by [`kputd`]
//!   with at most six significant digits.
//! - Every Integer is printed from its value, so `007` and `+7` come out as `7`, and a value out
//!   of range comes out as `.` (`parse_integers`).
//! - A sample with fewer fields than FORMAT names gets `.` for the rest (`render_sample`).
//! - A contig, FILTER, INFO or FORMAT tag the header does not define, or a symbolic allele that
//!   needs an `END` the header does not define, ends the run with `OSError` after the lines
//!   before it were written ([`Record::format_line`]). The docs record `Tool returned 1` and a
//!   truncated VCF on each of these.
//!
//! # The score's bytes
//!
//! The score goes through text twice. `models/wrapper.py` line 43 writes it to the temporary file:
//!
//! ```python
//!                 self.tmp_file.write('%s\t%d\t%s\t[%s]\t%.3f\n' % (batch['chrom'][i],
//! ```
//!
//! and line 33 above reads that text back with `float(...)`. pysam stores the Python `float` in
//! the record as a BCF Float, which is 32 bits, and htslib prints that with [`kputd`]. So what
//! the VCF shows is not the `%.3f` text: trailing zeros go (`1.500` is `1.5`, `0.000` is `0`,
//! `-0.000` is `-0`), and a score of 1000 or more keeps six significant digits, so `1234.568` in
//! the score file is `1234.57` in the VCF. `nan`, `inf` and `-inf` come out as themselves.
//!
//! # Header lines
//!
//! See [`Header::parse`] and [`Header::add_info`]: `##FILTER=<ID=PASS,...>` with htslib's own
//! description is put after the input's first line, and a PASS line later in the input is dropped;
//! any line whose key and ID (or whole value) repeat an earlier one is dropped, and so is one that
//! [`Line::parse`] cannot read; the score's `##INFO` line goes last, unless the input already
//! defines that ID. Every line is printed from its parts, and the `#CHROM` line is rebuilt.
//!
//! The `HashMap`s in [`Header`] are lookups only. Output order comes from `Header::lines` and
//! from each record's `info` list, which keep the input's order and append what is new.
//!
//! # Reading this file without reading Rust
//!
//! - `Option<T>` is a value or nothing (`Some(x)` or `None`); `Result<T, String>` is a value or an
//!   error message (`Ok(x)` or `Err(why)`). `?` after an expression returns its `None` or `Err`
//!   from the enclosing function at once, Java's `throws` at one call site.
//! - `&str` is a borrowed, read-only view of text; `text[a..b]` is the bytes `a` to `b - 1` of it,
//!   and `&[T]` is the same for an array. `bytes.get(i)` is `None` past the end where `bytes[i]`
//!   would panic, which is how the parsers below read "the next character, if any".
//! - `match` must cover every case, and the compiler checks that it does. `matches!(x, A | B)` is
//!   a one-line `match` that answers true or false.
//! - `let Some(x) = y else { ... };` unwraps `y` or runs the block, which must leave the
//!   enclosing function or closure.
//! - `x as f32` from an `f64` rounds to nearest; `x as u64` from an `f64` truncates toward zero.
//! - `.iter().map(..).collect()` is Java's `stream().map(..).collect(..)`; `.any(..)` and
//!   `.find(..)` are `anyMatch` and `findFirst` with the predicate inline.
//! - A function's last expression, with no `;`, is its return value.

use super::Stop;
use std::collections::HashMap;

/// A header line's `Type`.
///
/// `String` and `Character`, and any `Type` this does not know, are all [`Kind::Text`]: the value
/// is kept as the text it was and printed back unchanged. (`#[derive(...)]` asks the compiler for
/// copying, printing and `==`, which Java would write by hand or get from a record.)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Flag,
    Integer,
    Float,
    Text,
}

/// A header line's `Number`: a count, `A`, `R`, `G`, or `.`. A missing one is [`Number::Variable`],
/// and one that is no number is a count that nothing has. Only `encode.rs` reads it; nothing in this
/// file's output depends on it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Number {
    Fixed(i64),
    PerAlternate,
    PerAllele,
    PerGenotype,
    Variable,
}

/// A tag's definition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Definition {
    pub kind: Kind,
    pub number: Number,
}

/// `bcf_hdr_t`, as far as a text round trip uses it.
///
/// `Vec<T>` is Java's `ArrayList<T>` and `HashMap` is Java's `HashMap`, iteration order undefined
/// in both languages.
#[derive(Clone, Debug, Default)]
pub struct Header {
    /// The `##` lines in the order `bcf_hdr_format` prints them.
    pub lines: Vec<Line>,
    /// The `#CHROM` line's columns after the ninth (`FORMAT`), in order.
    pub samples: Vec<String>,
    /// The `##INFO` IDs and their definitions, the first line for each ID winning.
    pub info: HashMap<String, Definition>,
    /// The `##FORMAT` IDs, as [`Header::info`].
    pub format: HashMap<String, Definition>,
    /// The `##FILTER` IDs, `PASS` always among them.
    pub filters: Vec<String>,
    /// The `##contig` IDs. A record on any other contig cannot be written.
    pub contigs: Vec<String>,
    /// Each contig's place in BCF's dictionary of them (`IDX`).
    pub contig_ids: Vec<i32>,
    /// The place of each FILTER, INFO and FORMAT ID in BCF's one dictionary of the three.
    pub ids: HashMap<String, i32>,
}

/// `bcf_hrec_t`: one `##` line, as `##key=value` or as `##key=<name=value,...>`.
///
/// htslib keeps the parts of a line and not its text, and prints it again from them. That is why
/// `##INFO=<ID=DP , Number=1>` comes out without its spaces: they belong to no part.
#[derive(Clone, Debug)]
pub struct Line {
    /// What stands between `##` and the first `=`.
    key: String,
    /// The text after `=`, for a line that is not a `<...>` list; `fields` is empty then.
    value: Option<String>,
    /// The names and values of a `<...>` list in the order read, a quoted value with its quotes,
    /// so that printing needs no memory of which ones had them.
    fields: Vec<(String, String)>,
}

impl Line {
    /// `bcf_hdr_parse_line`: `None` for a line it cannot read, which the header goes on without.
    ///
    /// **How**: a name is letters, digits, `_` and `.`; a value runs to its closing quote, with
    /// the quotes kept, to the `]` of a list, or to the next comma or `>` outside inner `<...>`.
    /// The line ends at the `>` that closes it, whatever comes after, or where the text does.
    fn parse(line: &str) -> Result<Option<Line>, Stop> {
        let Some((key, text)) = (line.strip_prefix("##")).and_then(|text| text.split_once('='))
        else {
            return Ok(None);
        };
        let mut read = Line {
            key: key.to_string(),
            value: None,
            fields: Vec::new(),
        };
        if key.is_empty() {
            return Ok(None);
        }
        let Some(mut rest) = text.strip_prefix('<') else {
            read.value = Some(text.to_string());
            return Ok(Some(read));
        };
        // How many `<` are not closed yet: the one just taken off, and any inside a value.
        let mut open = 1;
        // One turn for each `name=value`, `rest` being what is still to be read.
        loop {
            rest = rest.trim_start_matches(' ');
            // A name starts with a letter or `_`; anything else leaves it empty, refused below.
            let named = |c: char| c.is_ascii_alphanumeric() || c == '_' || c == '.';
            let after = match rest.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
                true => rest.trim_start_matches(named),
                false => rest,
            };
            let name = &rest[..rest.len() - after.len()];
            let Some(value) = after.trim_start_matches(' ').strip_prefix('=') else {
                return Ok(None);
            };
            if name.is_empty() {
                return Ok(None);
            }
            rest = value.trim_start_matches(' ');
            let bytes = rest.as_bytes();
            let mut end = 0;
            let value = if bytes.first() == Some(&b'"') {
                end = 1;
                // `is_escaped`: an odd number of backslashes just before.
                let escaped = |at: usize| {
                    let before = bytes[1..at].iter().rev();
                    before.take_while(|byte| **byte == b'\\').count() % 2 == 1
                };
                while end < bytes.len() && (bytes[end] != b'"' || escaped(end)) {
                    end += 1;
                }
                // A quote that never closes is closed at the end of the line.
                let value = format!("\"{}\"", rest[1..end].trim_end_matches(' '));
                end = (end + 1).min(bytes.len());
                value
            } else if bytes.first() == Some(&b'[') {
                // The one fault htslib does not pass over: pysam makes an exception of it.
                let close = rest.find(']').ok_or_else(|| {
                    Stop::Python(format!("ValueError: Missing ']' in header line {line}"))
                })?;
                end = close + 1;
                rest[..end].to_string()
            } else {
                // A bare value may hold a list of its own, `Values=<a,b>`, whose commas are its own.
                while end < bytes.len() {
                    match bytes[end] {
                        b'<' => open += 1,
                        b'>' => open -= 1,
                        _ => {}
                    }
                    if open == 0 || (bytes[end] == b',' && open == 1) {
                        break;
                    }
                    end += 1;
                }
                rest[..end].trim_end_matches(' ').to_string()
            };
            read.fields.push((name.to_string(), value));
            // The `>` that ends the line stops a bare value, or comes right after a closing quote or `]`.
            if end >= bytes.len() || bytes[end] == b'>' {
                return Ok(Some(read));
            }
            // The byte after a value is a comma, or is taken for one.
            let Some(after) = rest.get(end + 1..) else {
                return Ok(None);
            };
            rest = after;
        }
    }

    /// `bcf_hrec_find_key`: the first field of that name, in capitals or not.
    fn find(&self, name: &str) -> Option<&str> {
        let field = (self.fields.iter()).find(|(field, _)| field.eq_ignore_ascii_case(name));
        field.map(|(_, value)| value.as_str())
    }

    /// The last field of exactly that name, as `bcf_hdr_register_hrec` reads INFO and its like.
    fn last(&self, name: &str) -> Option<&str> {
        let field = self.fields.iter().rev().find(|(field, _)| field == name);
        field.map(|(_, value)| value.as_str())
    }

    /// `_bcf_hrec_format`, whose VCF leaves the `IDX` out.
    ///
    /// `IDX` is the ID's place in the dictionary BCF records refer to by number. A text VCF names
    /// its IDs, so `places` is true for the header of a BCF only.
    fn format(&self, places: bool) -> String {
        let Line { key, value, fields } = self;
        if let Some(value) = value {
            return format!("##{key}={value}");
        }
        let shown = (fields.iter()).filter(|(name, _)| places || name != "IDX");
        let shown: Vec<String> = shown
            .map(|(name, value)| format!("{name}={value}"))
            .collect();
        format!("##{key}=<{}>", shown.join(","))
    }
}

/// `strtol`: the number a text starts with and what comes after it, or `None` with no digit.
///
/// Java's `Long.parseLong` refuses `12abc`; C's `strtol` reads 12 and says where it stopped, and
/// each caller decides whether what is left matters. A number too large for 64 bits is the largest
/// there is, or the smallest, as in C.
fn strtol(text: &str) -> Option<(i64, &str)> {
    let text = text.trim_start_matches(|c: char| c.is_ascii_whitespace() || c == '\x0b');
    let digits = text.strip_prefix(['+', '-']).unwrap_or(text);
    let rest = digits.trim_start_matches(|c: char| c.is_ascii_digit());
    if rest.len() == digits.len() {
        return None;
    }
    let number = &text[..text.len() - rest.len()];
    let bound = if number.starts_with('-') {
        i64::MIN
    } else {
        i64::MAX
    };
    Some((number.parse().unwrap_or(bound), rest))
}

/// `bcf_hdr_set_idx`: the place asked for, unless another ID has it, or the one after the last.
fn free_place<'a>(
    taken: impl Iterator<Item = &'a i32> + Clone,
    asked: Option<i32>,
) -> Result<i32, Stop> {
    match asked {
        Some(place) if taken.clone().any(|held| *held == place) => Err(Stop::Python(format!(
            "ValueError: the header gives IDX={place} to two IDs"
        ))),
        Some(place) => Ok(place),
        None => Ok(taken.max().map_or(0, |last| last + 1)),
    }
}

// `impl Header { ... }` holds the methods of `Header`; Java would write them inside the class.
impl Header {
    /// `bcf_hdr_parse`: the `##` lines in file order, and the `#CHROM` line.
    ///
    /// **What comes out that did not go in**: htslib's own PASS line,
    /// `##FILTER=<ID=PASS,Description="All filters passed">`, straight after the first line.
    /// Because it is added before the rest of the input and `Header::add_line` keeps the first of
    /// two lines with one ID, a PASS line anywhere but first in the input is dropped, whatever its
    /// description says.
    pub fn parse(meta: &[&str], columns: &str) -> Result<Header, Stop> {
        let invalid = || {
            Stop::Python(format!(
                "ValueError: Could not parse the \"#CHROM..\" line: {columns}"
            ))
        };
        const MANDATORY: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        // `..Header::default()` fills every field not named with its empty value.
        let mut header = Header::default();
        // What is taken already, for the duplicate test in `add_line`.
        let mut seen: Vec<String> = Vec::new();
        if let Some(first) = meta.first() {
            header.add_line(first, &mut seen)?;
            // pysam copies the header more than once, and a line nothing identifies is not known
            // for a duplicate: at the head of the file, each copy adds it again.
            if (header.lines.iter()).any(|line| line.value.is_none() && line.find("ID").is_none()) {
                return Err(Stop::Limitation(format!(
                    "the header starts with {first}, which htslib repeats at each copy"
                )));
            }
        }
        // The filter every header has, whatever it says about it later.
        header.add_line(
            "##FILTER=<ID=PASS,Description=\"All filters passed\">",
            &mut seen,
        )?;
        for line in meta.iter().skip(1) {
            header.add_line(line, &mut seen)?;
        }
        // `bcf_hdr_parse_sample_line`. The eight columns are fixed, and so is `FORMAT` when a sample
        // follows. A file without samples ends at `INFO`.
        let columns = columns.strip_prefix(MANDATORY).ok_or_else(invalid)?;
        if columns.is_empty() {
            return Ok(header);
        }
        let samples = columns.strip_prefix("\tFORMAT\t").ok_or_else(invalid)?;
        // shortcut: htslib lets one last tab go in a BCF whose text has no final newline; this
        // refuses it, until such a file is met.
        for sample in samples.split('\t') {
            // An empty name, or one there already.
            if sample.trim_ascii().is_empty() || header.samples.iter().any(|name| name == sample) {
                return Err(invalid());
            }
            header.samples.push(sample.to_string());
        }
        Ok(header)
    }

    /// `vcf_hdr_read`'s last step: the contigs of the index beside the file that no line names.
    pub fn add_contigs(&mut self, names: &[String]) -> Result<(), Stop> {
        for name in names {
            if !self.contigs.contains(name) {
                self.add_line(&format!("##contig=<ID={name}>"), &mut Vec::new())?;
            }
        }
        Ok(())
    }

    /// The ID at a place of BCF's dictionary.
    pub fn name(&self, id: i32) -> Option<String> {
        let found = self.ids.iter().find(|(_, place)| **place == id);
        found.map(|(name, _)| name.clone())
    }

    /// `bcf_hdr_register_hrec`'s last step: `id` gets `place`, or the next one, unless it has one.
    fn register(&mut self, id: &str, place: Option<i32>) -> Result<i32, Stop> {
        if let Some(place) = self.ids.get(id) {
            return Ok(*place);
        }
        let place = free_place(self.ids.values(), place)?;
        self.ids.insert(id.to_string(), place);
        Ok(place)
    }

    /// `bcf_hdr_add_hrec`, which ignores what it already has.
    ///
    /// **What**: append one `##key=value` line, and record what it defines.
    ///
    /// **How**: a structured line is identified by its key and its `ID`, one without an `ID` by
    /// nothing, and any other by its whole value. A line identified as an earlier one is dropped,
    /// so the **first** definition of an ID wins, both for what is printed and for the `Type` the
    /// records are parsed with. So is a `FILTER`, `INFO`, `FORMAT` or `contig` line without an
    /// `ID`, or whose `IDX` or `length` is no number.
    fn add_line(&mut self, line: &str, seen: &mut Vec<String>) -> Result<(), Stop> {
        let Some(mut line) = Line::parse(line)? else {
            return Ok(());
        };
        // `bcf_hdr_register_hrec` reads a contig line with `bcf_hrec_find_key`, the first field of a
        // name in any case, and the other three with a loop of its own, the last field of that name.
        let contig = line.key == "contig";
        let of_dictionary = contig || ["FILTER", "INFO", "FORMAT"].contains(&line.key.as_str());
        let field = |name| match contig {
            true => line.find(name),
            false => line.last(name),
        };
        let identity = match field("ID") {
            Some(id) if of_dictionary => id.to_string(),
            None if of_dictionary => return Ok(()),
            // The other keys define nothing a record uses; they are told apart to be printed once.
            _ => match (&line.value, line.find("ID")) {
                (Some(value), _) => value.clone(),
                (None, Some(id)) => format!("<ID={id}>"),
                (None, None) => {
                    self.lines.push(line);
                    return Ok(());
                }
            },
        };
        let known = format!("##{}={identity}", line.key);
        if seen.contains(&known) {
            return Ok(());
        }
        // An input BCF says where each ID is, and its records count on it; a VCF says nothing, and
        // the ID gets the next place.
        let place = match field("IDX") {
            Some(text) if of_dictionary => {
                // No digit at all is a zero, where nothing else is there either.
                let (place, rest) = strtol(text).unwrap_or((0, text));
                if !rest.is_empty() || !(0..i64::from(i32::MAX) - 1).contains(&place) {
                    return Ok(());
                }
                Some(place as i32)
            }
            _ => None,
        };
        let taken = match line.key.as_str() {
            "FILTER" => {
                self.filters.push(identity.clone());
                self.register(&identity, place)?
            }
            "contig" => {
                let length = line.find("length");
                if length.is_some_and(|text| strtol(text).is_none_or(|(length, _)| length < 0)) {
                    return Ok(());
                }
                self.contigs.push(identity.clone());
                let taken = free_place(self.contig_ids.iter(), place)?;
                self.contig_ids.push(taken);
                taken
            }
            "INFO" | "FORMAT" => {
                let kind = match line.last("Type") {
                    Some("Integer") => Kind::Integer,
                    Some("Float") => Kind::Float,
                    Some("Flag") => Kind::Flag,
                    _ => Kind::Text,
                };
                let number = match line.last("Number") {
                    Some("A") => Number::PerAlternate,
                    Some("R") => Number::PerAllele,
                    Some("G") => Number::PerGenotype,
                    Some(".") | None => Number::Variable,
                    Some(text) => Number::Fixed(strtol(text).map_or(-1, |(number, _)| number)),
                };
                let definition = Definition { kind, number };
                let taken = self.register(&identity, place)?;
                if line.key == "INFO" {
                    self.info.insert(identity.clone(), definition);
                } else {
                    self.format.insert(identity.clone(), definition);
                }
                taken
            }
            _ => 0,
        };
        // The line keeps the place it was given, for the header of a BCF.
        if of_dictionary && place.is_none() {
            line.fields.push(("IDX".to_string(), taken.to_string()));
        }
        seen.push(known);
        self.lines.push(line);
        Ok(())
    }

    /// `header.info.add`, which leaves a line it already has where it is.
    ///
    /// `create_output_vcf.py` lines 18 and 19 (line 18 is one line in the reference, wrapped here
    /// before `description=`; line 19 is verbatim):
    ///
    /// ```python
    ///     variant_file.header.info.add(id=label, number=1, type='Float',
    ///                                  description='Log odds of being a true variant versus \
    ///                     being false under the trained Convolutional Neural Network')
    /// ```
    ///
    /// The backslash continues the string literal, so the space before it and the twenty that open
    /// line 19 are all in the description (`SCORE_DESCRIPTION` in `mod.rs` carries the 21). The
    /// line is appended after every input line, so it is the last `##` line of the output. It is
    /// added to the reader's header before `header.copy()` (line 20) makes the writer's, which is
    /// why the writer knows it.
    ///
    /// `false` when the input already defines the ID, which `header.info.add` refuses.
    pub fn add_info(&mut self, id: &str, description: &str) -> bool {
        let line = format!("##INFO=<ID={id},Number=1,Type=Float,Description=\"{description}\">");
        // The place after the last is always free.
        !self.info.contains_key(id) && self.add_line(&line, &mut Vec::new()).is_ok()
    }

    /// `bcf_hdr_format`: the `##` lines, then a `#CHROM` line built from the sample names.
    ///
    /// The `#CHROM` line is not the input's. `FORMAT` is printed only when there are samples, so a
    /// sites-only input whose `#CHROM` line ends in `FORMAT` loses that column.
    pub fn format_text(&self) -> String {
        self.format_text_with(false)
    }

    /// [`Header::format_text`], with each ID's `IDX` as a BCF has it.
    pub fn format_text_with(&self, places: bool) -> String {
        let mut text = String::new();
        for line in &self.lines {
            text.push_str(&line.format(places));
            text.push('\n');
        }
        text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO");
        if !self.samples.is_empty() {
            text.push_str("\tFORMAT");
            for sample in &self.samples {
                text.push('\t');
                text.push_str(sample);
            }
        }
        text.push('\n');
        text
    }
}

/// `hts_str2dbl`: short decimals by integer arithmetic, and `strtod` for what does not fit.
///
/// Returns the value and how much of the text it read, or `None` where nothing could be read.
/// (`(f64, usize)` is a pair; Java would return a small object.) This is how htslib reads every
/// Float in INFO and FORMAT.
///
/// **How**: skip spaces and one sign; skip leading zeros; read the digits, then a point and more
/// digits, into one integer `n`; divide by ten to the number of digits after the point. A budget
/// of 15 is spent on **every check**, the one that finds a non-digit included, so the integer
/// path takes at most 13 digits without a point and 12 with one (leading zeros before the point
/// do not count, zeros after it do). Text that spends the budget, has an exponent, is hex
/// (`0x...`) or does not start with a digit (`.5`, `inf`, `nan`) goes to `strtod` instead.
///
/// **Why both paths give one answer**: `n` is below 2^53 and every divisor used is a power of ten
/// no larger than `1e12`, so both are exact doubles and the one division rounds once, to the
/// double nearest the decimal, which is what a correct `strtod` returns too. Where the split
/// matters is hex, which goes to `strtod`, and which that function here does not model.
pub fn hts_str2dbl(text: &str) -> Option<(f64, usize)> {
    let bytes = text.as_bytes();
    let mut v = 0;
    while bytes.get(v).is_some_and(u8::is_ascii_whitespace) {
        v += 1;
    }
    let negative = bytes.get(v) == Some(&b'-');
    if negative || bytes.get(v) == Some(&b'+') {
        v += 1;
    }
    match bytes.get(v) {
        Some(b'1'..=b'9') => {}
        Some(b'0') if !matches!(bytes.get(v + 1), Some(b'x' | b'X')) => {}
        _ => return strtod(text),
    }
    while bytes.get(v) == Some(&b'0') {
        v += 1;
    }
    // `start` is the first significant digit, or the point, after the leading zeros.
    let start = v;
    // `15i32`: the literal 15 as a 32-bit `int`.
    let mut budget = 15i32;
    let mut n = 0u64;
    let mut point: Option<usize> = None;
    loop {
        budget -= 1;
        if budget == 0 || !bytes.get(v).is_some_and(u8::is_ascii_digit) {
            break;
        }
        n = n * 10 + u64::from(bytes[v] - b'0');
        v += 1;
    }
    if budget != 0 && bytes.get(v) == Some(&b'.') {
        point = Some(v - start);
        v += 1;
        loop {
            budget -= 1;
            if budget == 0 || !bytes.get(v).is_some_and(u8::is_ascii_digit) {
                break;
            }
            n = n * 10 + u64::from(bytes[v] - b'0');
            v += 1;
        }
    }
    // No point: as if it were just past the last digit, so the divisor below is one.
    let point = point.unwrap_or(v - start);
    if budget == 0 || matches!(bytes.get(v), Some(b'e' | b'E')) {
        return strtod(text);
    }
    const POWERS: [f64; 22] = [
        1.0, 1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
        1e16, 1e17, 1e18, 1e19, 1e20,
    ];
    // `v - start - point` counts the point itself as well as the digits after it, so the table
    // is shifted by one: slot 0 is the no-point case, slot 1 a point with no digit after it
    // (`5.`), and slot k is 10^(k - 1), which is why the table starts with two ones.
    // `n as f64` is exact here (see the item comment).
    let value = n as f64 / POWERS[v - start - point];
    Some((if negative { -value } else { value }, v))
}

/// glibc's `strtod` on the decimal forms, `inf` and `nan`, which it rounds correctly as `parse`
/// does.
///
/// **How**: find the longest prefix `strtod` would take (a sign, digits with at most one point, and
/// an exponent only when a digit follows the `e`), and hand that prefix to Rust's own correctly
/// rounded `parse`. `inf`, `infinity` and `nan` are matched without regard to case.
///
/// Not modelled: glibc's hexadecimal floats. `0x10` reads as `0`, with one character taken, where
/// glibc reads 16. Every caller here drops the length, so only the value matters.
fn strtod(text: &str) -> Option<(f64, usize)> {
    let bytes = text.as_bytes();
    let mut at = 0;
    while bytes.get(at).is_some_and(u8::is_ascii_whitespace) {
        at += 1;
    }
    let number_start = at;
    if matches!(bytes.get(at), Some(b'+' | b'-')) {
        at += 1;
    }
    let lower = text[at..].to_ascii_lowercase();
    for (word, value) in [
        ("infinity", f64::INFINITY),
        ("inf", f64::INFINITY),
        ("nan", f64::NAN),
    ] {
        if lower.starts_with(word) {
            let signed = if bytes[number_start] == b'-' {
                -value
            } else {
                value
            };
            return Some((signed, at + word.len()));
        }
    }
    // `is_some_and(f)`: there is a next byte and `f` holds for it.
    let digits_start = at;
    while bytes.get(at).is_some_and(u8::is_ascii_digit) {
        at += 1;
    }
    let mut digits = at - digits_start;
    if bytes.get(at) == Some(&b'.') {
        at += 1;
        let fraction = at;
        while bytes.get(at).is_some_and(u8::is_ascii_digit) {
            at += 1;
        }
        digits += at - fraction;
    }
    if digits == 0 {
        return None;
    }
    if matches!(bytes.get(at), Some(b'e' | b'E')) {
        let mut exponent = at + 1;
        if matches!(bytes.get(exponent), Some(b'+' | b'-')) {
            exponent += 1;
        }
        if bytes.get(exponent).is_some_and(u8::is_ascii_digit) {
            while bytes.get(exponent).is_some_and(u8::is_ascii_digit) {
                exponent += 1;
            }
            at = exponent;
        }
    }
    // `.ok()` turns a parse error into `None`; Rust's `parse` accepts `1.` and `.5` as `strtod`
    // does, and gives infinity on overflow as `strtod` does.
    text[number_start..at].parse().ok().map(|value| (value, at))
}

/// `hts_str2int` over a C `long`, and how much of the text it read.
///
/// Returns the value, whether it overflowed a 64-bit `long`, and the length read; `None` when
/// there is no digit after the optional sign. Unlike [`hts_str2dbl`] it skips no spaces. The
/// digits are gathered unsigned and the sign applied last, so `-9223372036854775808` (Java's
/// `Long.MIN_VALUE`) is in range and one more is not.
fn hts_str2int(text: &str) -> Option<(i64, bool, usize)> {
    let bytes = text.as_bytes();
    let mut at = 0;
    let negative = bytes.first() == Some(&b'-');
    if negative || bytes.first() == Some(&b'+') {
        at = 1;
    }
    let digits = at;
    let mut value: u64 = 0;
    let mut overflow = false;
    // `while let Some(x) = ...` loops for as long as the expression is `Some`. `checked_mul` and
    // `checked_add` give `None` on overflow where Java's `long` arithmetic would wrap silently.
    while let Some(digit) = bytes.get(at).filter(|b| b.is_ascii_digit()) {
        match value
            .checked_mul(10)
            .and_then(|v| v.checked_add(u64::from(digit - b'0')))
        {
            Some(next) => value = next,
            None => overflow = true,
        }
        at += 1;
    }
    if at == digits {
        return None;
    }
    let limit = if negative {
        1u64 << 63
    } else {
        (1u64 << 63) - 1
    };
    if value > limit {
        overflow = true;
    }
    // Two's complement: negating `2^63` as unsigned and reading the bits as `i64` gives
    // `i64::MIN`, which a signed negation could not reach. `as` between integer types keeps the
    // bits, never checks the range.
    let signed = if negative {
        value.wrapping_neg() as i64
    } else {
        value as i64
    };
    Some((signed, overflow, at))
}

/// C's `printf("%g", d)` with the default precision of six, for the values [`kputd`] hands it.
///
/// **How**: C's own rule. Write the value in scientific form with six significant digits; if its
/// exponent is below -4 or at least 6, print that form, otherwise print fixed-point with
/// `5 - exponent` decimals; then strip trailing zeros and a trailing point. Rust's `{:.5e}` and
/// `{:.N}` are both correctly rounded from the exact binary value, as glibc's `printf` is.
///
/// The exponent is rewritten because Rust prints `1.23457e6` where C prints `1.23457e+06`: a sign
/// always, and at least two digits. The sign of a NaN is not printed; [`kputd`] only sends this
/// non-negative numbers, infinity and NaN.
fn percent_g(d: f64) -> String {
    if d.is_nan() {
        return "nan".to_string();
    }
    if d.is_infinite() {
        return "inf".to_string();
    }
    let scientific = format!("{d:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').unwrap_or((&scientific, "0"));
    let exponent: i32 = exponent.parse().unwrap_or(0);
    if !(-4..6).contains(&exponent) {
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        let sign = if exponent < 0 { '-' } else { '+' };
        return format!("{mantissa}e{sign}{:02}", exponent.abs());
    }
    // `{:.*}` takes the number of decimals from the argument before the value.
    let fixed = format!("{d:.*}", (5 - exponent) as usize);
    if fixed.contains('.') {
        fixed
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string()
    } else {
        fixed
    }
}

/// `kputd`, which is not `%g` between 0.0001 and 999999: it scales by 1e10, in a double, and rounds
/// by adding half of the last digit it keeps.
///
/// **What**: how htslib prints every Float of a record (QUAL, INFO, FORMAT) and so the score:
/// six significant digits, trailing zeros and a trailing point removed. The callers pass a
/// 32-bit float widened to `f64` (`f64::from`, which is exact), so `12.345` arrives as
/// `12.345000267028809` and the six digits are what hide the 32-bit error.
///
/// **How**, between 0.0001 and 999999: `i = (d * 1e10) as u64`, so `i` holds the value with ten
/// decimals, truncated. Adding 5 at the position just past the sixth significant digit, then
/// keeping six digits, rounds half up on that truncated double. Outside the range, `percent_g`.
///
/// **Why not `%g` everywhere**: the two disagree on ties. `590384.5` (exact in 32 bits too) prints
/// `590385` here and `590384` under `%g`, which rounds half to even; and the product `d * 1e10`
/// is itself rounded, so a value just below a tie can land on it. Zero is `0` and negative zero
/// is `-0`.
pub fn kputd(value: f64) -> String {
    if value == 0.0 {
        return if value.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    let mut out = String::new();
    let mut d = value;
    if d < 0.0 {
        out.push('-');
        d = -d;
    }
    if !(0.0001..=999999.0).contains(&d) {
        out.push_str(&percent_g(d));
        return out;
    }
    // Truncated toward zero. `d` is at most 999999 here, so `d * 1e10` is below 2^64 and the
    // cast never saturates.
    let mut i = (d * 1e10) as u64;
    i += if d < 0.001 {
        5
    } else if d < 0.01 {
        50
    } else if d < 0.1 {
        500
    } else if d < 1.0 {
        5000
    } else if d < 10.0 {
        50000
    } else if d < 100.0 {
        500000
    } else if d < 1000.0 {
        5000000
    } else if d < 10000.0 {
        50000000
    } else if d < 100000.0 {
        500000000
    } else {
        5000000000
    };
    // The decimal digits of `i`, as bytes. Ten of them are below the point.
    let digits = i.to_string().into_bytes();
    let count = digits.len();
    let mut text: Vec<u8> = Vec::new();
    if count <= 10 {
        // Below one: six digits from the first that is not a zero, once the zeros go in front.
        text.extend_from_slice(b"0.");
        text.extend(std::iter::repeat_n(b'0', 10 - count));
        let kept = 6.min(count);
        text.extend_from_slice(&digits[..kept]);
    } else {
        // Seven characters, the point among them, and a point left last goes.
        let whole = count - 10;
        text.extend_from_slice(&digits[..whole]);
        text.push(b'.');
        text.extend_from_slice(&digits[whole..]);
        text.truncate(7);
        if text.last() == Some(&b'.') {
            text.pop();
        }
    }
    // Trailing zeros only after a point: `100` keeps its zeros, `1.50` loses one.
    if text.contains(&b'.') {
        while text.last() == Some(&b'0') {
            text.pop();
        }
        if text.last() == Some(&b'.') {
            text.pop();
        }
    }
    out.push_str(&String::from_utf8_lossy(&text));
    out
}

/// A value of an INFO key, as encoded in BCF.
///
/// A Rust `enum` variant can carry data, so this is one type with four shapes, which Java would
/// write as a sealed interface with four records. `None` in a list is a `.` in the text.
#[derive(Clone, Debug, PartialEq)]
pub enum InfoValue {
    /// A key with no value, which is how a Flag looks.
    Nothing,
    /// A String, Character or Flag value, or the value of a key the header does not define: kept
    /// as the text it was.
    Text(String),
    /// An Integer list. BCF holds 32-bit integers, hence `i32`.
    Integers(Vec<Option<i32>>),
    /// A Float list. BCF holds 32-bit floats, hence `f32`: Java's `float`, not `double`.
    Floats(Vec<Option<f32>>),
    /// A sample's GT: for each allele its index and one, doubled, plus one after a `|`.
    Genotype(Vec<i32>),
}

/// One INFO entry, and whether the header defines it.
///
/// An undefined key is kept, as its text, until the record is written: [`Record::format_line`]
/// is where it stops the run.
#[derive(Clone, Debug, PartialEq)]
pub struct InfoEntry {
    pub key: String,
    pub value: InfoValue,
    pub defined: bool,
}

/// `bcf1_t` after `vcf_parse`: pysam's `VariantRecord`.
///
/// The fields are what [`Record::format_line`] prints back.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    pub contig: String,
    /// 1-based, as `variant.pos`.
    pub pos: i64,
    pub id: String,
    pub reference: String,
    pub alternates: Vec<String>,
    /// `None` is a `.`; a number is held in 32 bits, as BCF holds it.
    pub quality: Option<f32>,
    pub filters: Vec<String>,
    /// In the order of the line, followed by what [`Record::set_float`] and
    /// `Record::sync_end` add.
    pub info: Vec<InfoEntry>,
    /// The FORMAT keys; empty for a sites-only file or a FORMAT of `.`.
    pub format: Vec<String>,
    /// For each sample, its fields.
    pub samples: Vec<Vec<InfoValue>>,
    /// `rlen`: the length of REF unless an INFO/END says otherwise.
    pub reference_length: i64,
    /// A contig, filter or FORMAT tag the header does not define.
    pub undefined: Option<String>,
    /// It comes from a BCF whose bytes for it are not those htslib gives these values, so that a
    /// BCF of it would have to copy them.
    pub rewritten: bool,
}

/// The lowest integer an INFO or FORMAT Integer may hold, above the eight that BCF reserves;
/// anything below is read as `.`.
const INT32_LOWEST: i64 = -2147483640;
/// Java's `Integer.MAX_VALUE`.
const INT32_MAX: i64 = 2147483647;

/// The comma-separated values of an Integer field, as BCF would hold them.
///
/// A value that is `.`, has no digits, overflows a `long`, or falls outside
/// `INT32_LOWEST..=INT32_MAX` becomes `None`, so the output shows `.` where the input had
/// a number. Text after the digits is ignored: `12abc` is 12.
fn parse_integers(text: &str) -> Vec<Option<i32>> {
    text.split(',')
        .map(|one| match hts_str2int(one) {
            Some((value, false, _)) if (INT32_LOWEST..=INT32_MAX).contains(&value) => {
                Some(value as i32)
            }
            _ => None,
        })
        .collect()
}

/// The comma-separated values of a Float field, as BCF would hold them: [`hts_str2dbl`], then
/// rounded to 32 bits. `.` and other text with no number become `None`.
fn parse_floats(text: &str) -> Vec<Option<f32>> {
    text.split(',')
        .map(|one| hts_str2dbl(one).map(|(value, _)| value as f32))
        .collect()
}

/// A Float list as htslib prints it: [`kputd`] for each value, `.` for each missing one.
fn render_floats(values: &[Option<f32>]) -> String {
    values
        .iter()
        .map(|v| v.map_or(".".to_string(), |v| kputd(f64::from(v))))
        .collect::<Vec<_>>()
        .join(",")
}

/// An Integer list as htslib prints it: plain decimal, `.` for each missing one.
fn render_integers(values: &[Option<i32>]) -> String {
    values
        .iter()
        .map(|v| v.map_or(".".to_string(), |v| v.to_string()))
        .collect::<Vec<_>>()
        .join(",")
}

impl Record {
    /// `vcf_parse`. Why a record cannot be parsed is what the reference's `OSError` would be about.
    ///
    /// **What**: one tab-separated data line, read against `header`. ID, REF, ALT, FILTER and
    /// text values are kept as written; numbers are parsed into what BCF would hold, so they print
    /// back differently ([`kputd`], `parse_integers`).
    ///
    /// **Not an error here, an error later**: a contig, FILTER or FORMAT key the header does not
    /// define is noted in `undefined` (the first one found, in that order) and an undefined INFO
    /// key in its entry. The record still parses, because the reader reads it and the encoders
    /// score it; it is `VariantFile.write` that refuses it ([`Record::format_line`]).
    pub fn parse(header: &Header, line: &str) -> Result<Record, String> {
        let mut fields = line.split('\t');
        // A closure that takes the next column or names the missing one as an error. It is
        // `mut` because each call advances `fields`, which it borrows.
        let mut next = |name: &str| {
            fields
                .next()
                .ok_or_else(|| format!("no {name} in the VCF line: {line}"))
        };
        let contig = next("CHROM")?.to_string();
        let position = next("POS")?;
        let pos: i64 = position
            .parse()
            .map_err(|_| format!("Could not parse the position '{position}'"))?;
        let id = next("ID")?.to_string();
        let reference = next("REF")?.to_string();
        let alternates: Vec<String> = match next("ALT")? {
            "." => Vec::new(),
            text => text.split(',').map(str::to_string).collect(),
        };
        let quality = match next("QUAL")? {
            "." => None,
            // `atof`, into the record's float.
            text => Some(strtod(text).map_or(0.0, |(value, _)| value) as f32),
        };
        let filters: Vec<String> = match next("FILTER")? {
            "." => Vec::new(),
            text => text
                .split(';')
                .filter(|f| !f.is_empty())
                .map(str::to_string)
                .collect(),
        };
        let mut undefined = None;
        if !header.contigs.contains(&contig) {
            undefined = Some(format!("contig {contig}"));
        }
        for filter in &filters {
            if !header.filters.contains(filter) && undefined.is_none() {
                undefined = Some(format!("FILTER {filter}"));
            }
        }
        // `rlen`. `.len()` of a `String` is its length in bytes.
        let mut reference_length = reference.len() as i64;
        let mut info = Vec::new();
        for entry in next("INFO")?.split(';') {
            if entry.is_empty() || entry == "." {
                continue;
            }
            let (key, text) = match entry.split_once('=') {
                Some((key, text)) => (key, Some(text)),
                None => (entry, None),
            };
            // How a value is held follows the header's `Type`, not the text: `AF=0.50` under a
            // Float definition prints back as `AF=0.5`. A key the header does not define is kept
            // as text. The `match` on a pair tries the arms top to bottom.
            let definition = header.info.get(key);
            let value = match (text, definition.map(|d| d.kind)) {
                (None, _) => InfoValue::Nothing,
                (Some(text), None | Some(Kind::Flag | Kind::Text)) => {
                    InfoValue::Text(text.to_string())
                }
                (Some(text), Some(Kind::Integer)) => InfoValue::Integers(parse_integers(text)),
                (Some(text), Some(Kind::Float)) => InfoValue::Floats(parse_floats(text)),
            };
            // An `END` changes `rlen`, and so `variant.stop` and the reads fetched for the 2D
            // model, only when the header makes it an Integer, it is one value, and it is at or
            // after POS. `if let [Some(end)] = values[..]` matches a list of exactly one present
            // value.
            if key == "END" {
                if let InfoValue::Integers(values) = &value {
                    if let [Some(end)] = values[..] {
                        if i64::from(end) > pos - 1 {
                            reference_length = i64::from(end) - (pos - 1);
                        }
                    }
                }
            }
            info.push(InfoEntry {
                key: key.to_string(),
                value,
                defined: definition.is_some(),
            });
        }
        // FORMAT and the samples. The header's sample list decides how many sample columns
        // there are: extra columns on the line are ignored, a missing one is an error unless FORMAT
        // is `.`, and with no samples in the header the FORMAT column is ignored altogether.
        let mut format = Vec::new();
        let mut samples = Vec::new();
        if let Ok(layout) = next("FORMAT") {
            if !header.samples.is_empty() && layout != "." {
                format = layout.split(':').map(str::to_string).collect();
                for key in &format {
                    if !header.format.contains_key(key) && undefined.is_none() {
                        undefined = Some(format!("FORMAT {key}"));
                    }
                }
            }
            let columns: Vec<&str> = fields.take(header.samples.len()).collect();
            let wanted = header.samples.len();
            if wanted > 0 && columns.is_empty() {
                return Err(format!(
                    "FORMAT column with no sample columns starting at {contig}:{pos}"
                ));
            }
            for text in &columns {
                let sample = parse_sample(header, &format, text);
                samples.push(sample.map_err(|why| format!("{why} at {contig}:{pos}"))?);
            }
            if samples.len() < wanted && !format.is_empty() {
                return Err(format!(
                    "Number of columns at {contig}:{pos} does not match the number of samples ({} \
                     vs {wanted})",
                    samples.len()
                ));
            }
            samples.resize(wanted, Vec::new());
            // In no sample, it has no values at all.
            if let Some(at) = format.iter().position(|key| key == "GT") {
                let dropped = InfoValue::Genotype(vec![super::bcf::MISSING]);
                if samples.iter().all(|sample| sample[at] == dropped) {
                    let none = |sample: &mut Vec<_>| sample[at] = InfoValue::Genotype(Vec::new());
                    samples.iter_mut().for_each(none);
                }
            }
        }
        Ok(Record {
            contig,
            pos,
            id,
            reference,
            alternates,
            quality,
            filters,
            info,
            format,
            samples,
            reference_length,
            undefined,
            rewritten: false,
        })
    }

    /// `variant.stop`: the 0-based end, exclusive, which is the 1-based end, inclusive.
    /// `encoders.py:541`, `stop = variant.stop`, bounds the reads the 2D model fetches.
    pub fn stop(&self) -> i64 {
        self.pos - 1 + self.reference_length
    }

    /// `has_symbolic_allele`: some ALT is `<...>`, such as `<DEL>` or `<NON_REF>`. A breakend is
    /// not symbolic by this test.
    fn has_symbolic_allele(&self) -> bool {
        self.alternates
            .iter()
            .any(|a| a.starts_with('<') && a.ends_with('>'))
    }

    /// `variant.info.update({key: value})` for a Float of `Number=1`.
    ///
    /// `create_output_vcf.py` line 33:
    /// `variant.info.update({label: float(scoredVariant[KEY_INDEX])})`. An INFO key already on
    /// the record keeps its place and takes the new value; a new one goes last, so the score is
    /// normally the last INFO entry (before an `END` that `Record::sync_end` adds). The value is
    /// held in 32 bits, which is why the VCF shows six digits of it and not the `%.3f` text
    /// (module header, "The score's bytes"). `defined` is set because [`Header::add_info`] has
    /// put the ID in the header.
    pub fn set_float(&mut self, key: &str, value: f32) {
        let replacement = InfoValue::Floats(vec![Some(value)]);
        if let Some(entry) = self.info.iter_mut().find(|e| e.key == key) {
            entry.value = replacement;
            entry.defined = true;
        } else {
            self.info.push(InfoEntry {
                key: key.to_string(),
                value: replacement,
                defined: true,
            });
        }
    }

    /// `bcf_sync_end`, which `VariantFile.write` does first. Where the header has no `END`, one is
    /// added to the record's header and not to the writer's copy of it.
    ///
    /// **What it does to the bytes**: a record with no symbolic ALT and a span equal to its REF
    /// loses its `END`, even one that was correct, when the header defines `END`. Any other
    /// record gets `END` set to [`Record::stop`], appended if it was not there.
    fn sync_end(&mut self, header: &Header) {
        let defined = header.info.contains_key("END");
        if !self.has_symbolic_allele()
            && (self.reference.is_empty() || self.reference_length == self.reference.len() as i64)
        {
            if defined {
                self.info.retain(|entry| entry.key != "END");
            }
            return;
        }
        // `as i32` from `i64` keeps the low 32 bits; a stop past `Integer.MAX_VALUE` would wrap.
        let end = InfoValue::Integers(vec![Some((self.stop()) as i32)]);
        if let Some(entry) = self.info.iter_mut().find(|e| e.key == "END") {
            entry.value = end;
        } else {
            self.info.push(InfoEntry {
                key: "END".to_string(),
                value: end,
                defined,
            });
        }
    }

    /// `VariantFile.write`: the line, or which tag ended the run. A tag the reader's header took in
    /// while reading this record was never in the copy the writer has.
    ///
    /// `create_output_vcf.py` line 35, `vcfWriter.write(variant)`, with the writer opened on
    /// line 21 from a copy of the header taken on line 20:
    ///
    /// ```python
    ///     header = variant_file.header.copy()
    ///     vcfWriter = VariantFile(vcf_out, 'w', header=header)
    /// ```
    ///
    /// **The checks, in the order they fire**: the `END` that `Record::sync_end` needs; then the
    /// first undefined contig, FILTER or FORMAT key from [`Record::parse`]; then the first INFO key
    /// the header does not define. Each `Err` becomes the reference's `OSError`, and the caller
    /// stops there, after the lines already written.
    ///
    /// **The line**: the columns in VCF order; `.` for no ALT, no QUAL, no FILTER and no INFO;
    /// QUAL and every Float through [`kputd`]; a Flag, and a text key given an empty value
    /// (`X=`), as the bare key; the FORMAT column and the samples only when the header has
    /// samples, and `.` for each sample when there are no FORMAT keys.
    ///
    /// `bcf_write` has no such check of the `END` that `bcf_sync_end` adds: its number is the one
    /// the record's own header gave it, one past the last that the file's header has.
    pub fn ready(&mut self, header: &Header, binary: bool) -> Result<(), String> {
        // A line without a FORMAT column has no sample at all.
        if self.samples.len() != header.samples.len() {
            return Err(format!(
                "ValueError: Invalid VariantRecord.  Number of samples does not match header ({} vs {})",
                self.samples.len(),
                header.samples.len()
            ));
        }
        self.sync_end(header);
        if let Some(what) = &self.undefined {
            return Err(format!("Invalid BCF, {what} not present in the header"));
        }
        let undefined = |entry: &&InfoEntry| !entry.defined && !(binary && entry.key == "END");
        if let Some(entry) = self.info.iter().find(undefined) {
            return Err(format!(
                "Invalid BCF, the INFO tag {} is too large at {}:{}",
                entry.key, self.contig, self.pos
            ));
        }
        Ok(())
    }

    /// The missing value of the GT of a sample whose column ends before it, which `bcf_format_gt`
    /// prints as an allele's number: the lowest integer of the width the others' codes take.
    fn missing_genotype(&self) -> i32 {
        let codes = self.samples.iter().flatten().flat_map(|value| match value {
            InfoValue::Genotype(codes) => &codes[..],
            _ => &[],
        });
        match super::bcf::width(&codes.copied().collect::<Vec<_>>()) {
            super::bcf::INT8 => i8::MIN.into(),
            super::bcf::INT16 => i16::MIN.into(),
            _ => i32::MIN,
        }
    }

    /// `vcf_format`, once `Record::ready`.
    pub fn format_line(&mut self, header: &Header) -> Result<String, String> {
        self.ready(header, false)?;
        let mut line = format!(
            "{}\t{}\t{}\t{}\t",
            self.contig, self.pos, self.id, self.reference
        );
        if self.alternates.is_empty() {
            line.push('.');
        } else {
            line.push_str(&self.alternates.join(","));
        }
        line.push('\t');
        match self.quality {
            None => line.push('.'),
            Some(quality) => line.push_str(&kputd(f64::from(quality))),
        }
        line.push('\t');
        if self.filters.is_empty() {
            line.push('.');
        } else {
            line.push_str(&self.filters.join(";"));
        }
        line.push('\t');
        if self.info.is_empty() {
            line.push('.');
        } else {
            for (at, entry) in self.info.iter().enumerate() {
                if at > 0 {
                    line.push(';');
                }
                line.push_str(&entry.key);
                let value = entry.value.render();
                if entry.value != InfoValue::Nothing && !value.is_empty() {
                    line.push('=');
                    line.push_str(&value);
                }
            }
        }
        if !self.samples.is_empty() {
            line.push('\t');
            if self.format.is_empty() {
                line.push('.');
                for _ in 0..self.samples.len() {
                    line.push_str("\t.");
                }
            } else {
                line.push_str(&self.format.join(":"));
                let missing = self.missing_genotype();
                let field = |value: &InfoValue| match value {
                    InfoValue::Genotype(codes) if *codes == [super::bcf::MISSING] => {
                        ((missing >> 1) - 1).to_string()
                    }
                    InfoValue::Nothing => ".".to_string(),
                    _ => value.render(),
                };
                for sample in &self.samples {
                    line.push('\t');
                    let fields: Vec<String> = sample.iter().map(field).collect();
                    line.push_str(&fields.join(":"));
                }
            }
        }
        line.push('\n');
        Ok(line)
    }
}

impl InfoValue {
    /// A GT that its FORMAT names and no sample has.
    pub fn is_no_genotype(&self) -> bool {
        matches!(self, InfoValue::Genotype(codes) if codes.is_empty())
    }

    /// `bcf_fmt_array`, or `bcf_format_gt`.
    fn render(&self) -> String {
        match self {
            InfoValue::Nothing => String::new(),
            InfoValue::Text(text) => text.clone(),
            InfoValue::Integers(values) => render_integers(values),
            InfoValue::Floats(values) => render_floats(values),
            InfoValue::Genotype(codes) if codes.is_empty() => ".".to_string(),
            InfoValue::Genotype(codes) => {
                let mut text = String::new();
                for (at, code) in codes.iter().enumerate() {
                    if at > 0 {
                        text.push(if code & 1 == 1 { '|' } else { '/' });
                    }
                    match code >> 1 {
                        0 => text.push('.'),
                        allele => text.push_str(&(allele - 1).to_string()),
                    }
                }
                text
            }
        }
    }
}

/// `vcf_parse_format` for one sample: a value for each FORMAT key, one missing value where the text
/// ends before it.
fn parse_sample(header: &Header, format: &[String], text: &str) -> Result<Vec<InfoValue>, String> {
    let mut values = text.split(':');
    let parse = |key: &String| {
        let held = values.next();
        let text = held.unwrap_or(".");
        let kind = header.format.get(key).map(|definition| definition.kind);
        // What is not read of a number or a GT is an error, and not of a text.
        let (value, read) = match (held, kind) {
            (None, _) if key == "GT" => return Ok(InfoValue::Genotype(vec![super::bcf::MISSING])),
            (Some(_), _) if key == "GT" => {
                let (codes, read) = parse_genotype(text)?;
                (InfoValue::Genotype(codes), read)
            }
            (_, Some(Kind::Integer)) => {
                let (values, read) = numbers(text, |one| {
                    let (number, overflow, read) = hts_str2int(one)?;
                    let held = (INT32_LOWEST..=INT32_MAX).contains(&number) && !overflow;
                    Some((held.then_some(number as i32), read))
                });
                (InfoValue::Integers(values), read)
            }
            (_, Some(Kind::Float)) => {
                let (values, read) = numbers(text, |one| {
                    hts_str2dbl(one).map(|(number, read)| (Some(number as f32), read))
                });
                (InfoValue::Floats(values), read)
            }
            _ => {
                let text = held.map(|text| InfoValue::Text(text.to_string()));
                return Ok(text.unwrap_or(InfoValue::Nothing));
            }
        };
        match text.get(read..).and_then(|rest| rest.chars().next()) {
            None => Ok(value),
            Some(other) => Err(format!(
                "Invalid character '{other}' in '{key}' FORMAT field"
            )),
        }
    };
    format.iter().map(parse).collect()
}
/// A FORMAT field's list of numbers, `.` or no number at all being a missing one, and how much of
/// the text it is.
fn numbers<T>(
    text: &str,
    read: impl Fn(&str) -> Option<(Option<T>, usize)>,
) -> (Vec<Option<T>>, usize) {
    let (mut values, mut at) = (Vec::new(), 0);
    loop {
        let rest = &text[at..];
        let digit = rest.as_bytes().get(1).is_some_and(u8::is_ascii_digit);
        let (value, length) = match rest.starts_with('.') && !digit {
            true => (None, 1),
            false => read(rest).unwrap_or((None, 0)),
        };
        values.push(value);
        at += length;
        if !text[at..].starts_with(',') {
            return (values, at);
        }
        at += 1;
    }
}

/// A GT's text as BCF holds it, and how much of it that is.
fn parse_genotype(text: &str) -> Result<(Vec<i32>, usize), String> {
    let mut codes = Vec::new();
    let (mut rest, mut phased) = (text, 0);
    loop {
        let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
        let allele = if let Some(after) = rest.strip_prefix('.') {
            rest = after;
            0
        } else if digits == 0 {
            return Err("Couldn't read GT data: value not a number or '.'".to_string());
        } else {
            let allele = rest[..digits].parse().ok();
            let allele: i32 = allele
                .filter(|allele| *allele < i32::MAX >> 1)
                .ok_or("Couldn't read GT data: value too large")?;
            rest = &rest[digits..];
            allele + 1
        };
        codes.push(allele << 1 | phased);
        phased = i32::from(rest.starts_with('|'));
        match rest.strip_prefix(['|', '/']) {
            Some(after) => rest = after,
            None => return Ok((codes, text.len() - rest.len())),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kputd_keeps_six_significant_digits_and_no_more() {
        for (value, text) in [
            (0.0, "0"),
            (-0.0, "-0"),
            (1.5, "1.5"),
            (100.0, "100"),
            (12.345000267028809, "12.345"),
            (577.4400024414062, "577.44"),
            (1234567.875, "1.23457e+06"),
            (0.00005000000237487257, "5e-05"),
            (123456.0, "123456"),
            (-16.118000030517578, "-16.118"),
            (0.03200000151991844, "0.032"),
        ] {
            assert_eq!(kputd(value), text, "{value}");
        }
    }

    #[test]
    fn a_header_line_is_read_and_printed_as_htslib_does() {
        // The answers of pysam in `broadinstitute/gatk:4.7.0.0`, measured on this header.
        let kept = [
            "##fileformat=VCFv4.2",
            "##FILTER=<ID=PASS,Description=\"All filters passed\">",
            // An IDX that is no number drops a FILTER, INFO, FORMAT or contig line, and not this one.
            "##ALT=<ID=Q,Description=\"q\">",
            "##INFO=<ID=NX,Number=x,Type=Integer,Description=\"d\">",
            "##INFO=<ID=KEY,Number=1,Type=Integer,Description=\"d\",My_Key=a,My.Key=b,_x=c>",
            "##contig=<ID=c1,length=2600>",
            "##contig=<ID=z0,length=0>",
            "##contig=<ID=q3,length=\t5>",
        ];
        let mut given = kept.to_vec();
        given[2] = "##ALT=<ID=Q,Description=\"q\",IDX=zz>";
        given.push("##contig=<ID=q1,length=\" 5\">");
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        let Ok(header) = Header::parse(&given, columns) else {
            panic!("pysam reads this header");
        };
        let shown = header.format_text();
        assert_eq!(shown.trim_end(), format!("{}\n{columns}", kept.join("\n")));
        // pysam gives a Number it cannot read as 1048575, so its values are a tuple and not a scalar.
        assert!(header.info["NX"].number != Number::Fixed(1));
        assert!(header.info["KEY"].number == Number::Fixed(1));
    }

    #[test]
    fn the_fast_parser_and_strtod_divide_where_htslib_does() {
        assert_eq!(hts_str2dbl("12.5"), Some((12.5, 4)));
        assert_eq!(hts_str2dbl("-0.25"), Some((-0.25, 5)));
        assert_eq!(hts_str2dbl("1.5e-7"), Some((1.5e-7, 6)));
        assert_eq!(hts_str2dbl("7abc"), Some((7.0, 1)));
        assert_eq!(hts_str2dbl("abc"), None);
        assert_eq!(hts_str2dbl("."), None);
    }
}
