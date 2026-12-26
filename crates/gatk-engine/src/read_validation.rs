//! `SAMRecord.isValid`, which htsjdk asks of each read of a BAM and of a CRAM as it is read, and of
//! each line of SAM text, unless the validation stringency is SILENT. No library has it: noodles
//! says whether a record can be decoded, and nothing of what its fields say of each other. And what
//! htsjdk leaves out of an ill-formed header, which noodles refuses whole.

use std::collections::HashSet;
use std::sync::Arc;

use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::text_parse::ValidationStringency;

use crate::reads::{ReadsError, SAM_FORMAT};

/// What `SAMTextHeaderCodec.decode` says of a line, or of a field of one, that is not as it should
/// be.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HeaderError {
    reason: String,
    /// The number of the line and the name of the `SAMValidationError`'s type; not for a sort order,
    /// which LENIENT only logs.
    of_line: Option<(usize, &'static str)>,
}

/// `SAMTextHeaderCodec.decode`: the header of the leading `@` lines of `text` without the lines and
/// the fields it leaves out, and what is wrong with it, for [`report`]. The rest is refused at any
/// stringency.
pub fn decode_header(text: &str) -> Result<(SamHeader, Vec<HeaderError>), ReadsError> {
    let refused = |class, message| Err(ReadsError::Thrown { class, message });
    const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";
    let mut errors = Vec::new();
    // A new `SAMFileHeader` has its version, which an `@HD` line then replaces.
    let mut kept = "@HD\tVN:1.6\n".to_string();
    let (mut sequences, mut programs) = (HashSet::new(), HashSet::new());
    // `BufferedLineReader` ends a line at a lone `\r` too.
    let text = text.replace("\r\n", "\n").replace('\r', "\n");
    let lines = text.lines().take_while(|line| line.starts_with('@'));
    for (line, number) in lines.zip(1..) {
        // `reportErrorParsingLine`.
        let error = |kind, reason: String| HeaderError {
            reason: format!("Error parsing SAM header. {reason}. Line:\n{line}"),
            of_line: Some((number, kind)),
        };
        let mut fields: Vec<&str> = line.split('\t').collect();
        // `StringUtil.split` leaves out a last one that is empty.
        if fields.len() > 1 && fields.ends_with(&[""]) {
            fields.pop();
        }
        let record = &fields[0][1..];
        let required: &[&str] = match record {
            "CO" => {
                // `addComment` puts its own `@CO` before what does not begin with one and a tab.
                let prefix = if line == "@CO" { "@CO\t" } else { "" };
                kept.extend([prefix, line, "\n"]);
                continue;
            }
            "HD" => &["VN"],
            "SQ" => &["SN", "LN"],
            "RG" | "PG" => &["ID"],
            _ => {
                let reason = "Unrecognized header record type".to_string();
                errors.push(error("UNRECOGNIZED_HEADER_TYPE", reason));
                continue;
            }
        };
        let mut tags: Vec<(&str, &str)> = Vec::new();
        for field in &fields[1..] {
            let problem = format!("Problem parsing @{record} key:value pair");
            let pair = field.split_once(':').filter(|(_, value)| !value.is_empty());
            let Some((key, value)) = pair else {
                errors.push(error("POORLY_FORMATTED_HEADER_TAG", problem));
                continue;
            };
            match tags.iter().find(|(known, _)| *known == key) {
                Some((_, known)) if *known == value => {}
                Some((_, known)) => errors.push(error(
                    "HEADER_TAG_MULTIPLY_DEFINED",
                    format!("{problem} {key}:{value} clashes with {key}:{known}"),
                )),
                None if key.encode_utf16().count() != 2 => errors.push(error(
                    "HEADER_TAG_INVALID_KEY",
                    format!("{problem} {key}:<value> key is not two characters"),
                )),
                None if key == "SO" && !SORT_ORDERS.contains(&value) => {
                    errors.push(HeaderError {
                        reason: format!(
                            "Found non-conforming header SO tag: {value}, exiting because \
                             VALIDATION_STRINGENCY=STRICT"
                        ),
                        of_line: None,
                    });
                    tags.push((key, "unknown"));
                }
                None => tags.push((key, value)),
            }
        }
        let value = |key: &str| Some(tags.iter().find(|(known, _)| *known == key)?.1);
        let missing = |tag: &str| {
            error(
                "HEADER_RECORD_MISSING_REQUIRED_TAG",
                format!("@{record} line missing {tag} tag"),
            )
        };
        if let Some(tag) = required.iter().find(|tag| value(tag).is_none()) {
            errors.push(missing(tag));
            continue;
        }
        match record {
            "HD" => {
                let orders = ["none", "query", "reference"];
                if let Some(order) = value("GO").filter(|order| !orders.contains(order)) {
                    errors.push(error(
                        "HEADER_TAG_NON_CONFORMING_VALUE",
                        format!("@HD line has non-conforming GO tag value: {order}."),
                    ));
                }
            }
            "SQ" => {
                let length = value("LN").unwrap_or_default();
                if length.parse::<i32>().is_err() {
                    let message = format!("For input string: \"{length}\"");
                    return refused("java.lang.NumberFormatException", message);
                }
                let name = sequence_name(value("SN").unwrap_or_default());
                if !is_sequence_name(name) {
                    let message =
                        format!("Sequence name '{name}' doesn't match regex: '{SEQUENCE_NAME}' ");
                    return refused("htsjdk.samtools.SAMException", message);
                }
                if !sequences.insert(name) {
                    let message = format!(
                        "Cannot add sequence that already exists in SAMSequenceDictionary: {name}"
                    );
                    return refused(ILLEGAL_ARGUMENT, message);
                }
                let given = tags.iter_mut().filter(|(key, _)| *key == "SN");
                given.for_each(|(_, given)| *given = name);
            }
            "RG" => {
                if value("SM").is_none() {
                    errors.push(missing("SM"));
                }
                if let Some(size) = value("PI").filter(|size| size.parse::<i32>().is_err()) {
                    errors.push(error(
                        "INVALID_PREDICTED_MEDIAN_INSERT_SIZE",
                        format!("PI is not numeric: {size}"),
                    ));
                }
                // shortcut: a date of another form has its numbers and passes, which Java does only
                // where `Date.parse` takes it. Port that if a file ever says otherwise.
                let undated = |date: &&str| {
                    htsjdk_bam::iso8601_date::normalize(date).is_none()
                        && !date.contains(|c: char| c.is_ascii_digit())
                };
                if let Some(date) = value("DT").filter(undated) {
                    errors.push(error(
                        "INVALID_DATE_STRING",
                        format!("DT tag value '{date}' is not parseable as a date"),
                    ));
                }
            }
            _ => {
                let id = value("ID").unwrap_or_default();
                if !programs.insert(id) {
                    let message = format!(
                        "Program record with group id {id} already exists in SAMFileHeader!"
                    );
                    return refused(ILLEGAL_ARGUMENT, message);
                }
            }
        }
        kept.extend(["@", record]);
        for (key, value) in tags {
            kept.extend(["\t", key, ":", value]);
        }
        kept.push('\n');
    }
    Ok((htsjdk_bam::reader::parse_header_text(&kept), errors))
}

/// `SAMSequenceRecord.truncateSequenceName`: up to the first whitespace.
pub fn sequence_name(name: &str) -> &str {
    let blank = [' ', '\t', '\n', '\x0b', '\x0c', '\r'];
    name.split(blank).next().unwrap_or_default()
}

/// What `stringency` makes of the `errors` of the header of `file`, if it has a name: STRICT refuses
/// it for the first, and LENIENT prints them.
pub fn report(
    errors: &[HeaderError],
    file: Option<&str>,
    stringency: ValidationStringency,
) -> Result<(), ReadsError> {
    match (stringency, errors.first()) {
        (ValidationStringency::Strict, Some(HeaderError { reason, of_line })) => {
            let file = file.map_or(String::new(), |file| format!("File {file}"));
            Err(ReadsError::Thrown {
                class: SAM_FORMAT,
                message: match of_line {
                    Some((number, _)) => format!("{reason}; {file}; Line number {number}"),
                    None => reason.clone(),
                },
            })
        }
        (ValidationStringency::Lenient, _) => {
            let file = file.map_or(String::new(), |file| format!("File {file}, "));
            for HeaderError { reason, of_line } in errors {
                let Some((_, kind)) = of_line else { continue };
                let severity = match *kind {
                    "INVALID_DATE_STRING" => "WARNING",
                    _ => "ERROR",
                };
                eprintln!("Ignoring SAM validation error: {severity}::{kind}:{file}{reason}");
            }
            Ok(())
        }
        _ => Ok(()),
    }
}

/// `SAMFileHeader.SortOrder`.
const SORT_ORDERS: [&str; 5] = [
    "unsorted",
    "queryname",
    "coordinate",
    "duplicate",
    "unknown",
];

/// `SAMSequenceRecord.LEGAL_RNAME_PATTERN`.
const SEQUENCE_NAME: &str = "[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*";

fn is_sequence_name(name: &str) -> bool {
    let legal = |byte: u8| byte.is_ascii_alphanumeric() || b"!#$%&*+./:;=?@^_|~-".contains(&byte);
    !name.is_empty() && !name.starts_with(['*', '=']) && name.bytes().all(legal)
}

/// One `SAMValidationError` of a read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Invalid {
    /// The name of its type.
    pub kind: &'static str,
    pub message: String,
    /// Whether it is `getCigar`'s, which is reported as the CIGAR is first decoded and without the
    /// number of the record.
    pub of_cigar: bool,
}

fn invalid(kind: &'static str, message: impl Into<String>) -> Invalid {
    Invalid {
        kind,
        message: message.into(),
        of_cigar: false,
    }
}

/// How the reads of one file are validated, at a stringency other than SILENT.
pub struct Validation {
    strict: bool,
    of_cram: bool,
    /// The name and the length of each.
    sequences: Vec<(String, i32)>,
    read_groups: HashSet<String>,
}

impl Validation {
    /// `None` at SILENT. `header` is the file's own, and `of_cram` whether it is a CRAM.
    pub fn new(
        header: &SamHeader,
        stringency: ValidationStringency,
        of_cram: bool,
    ) -> Option<Arc<Self>> {
        (stringency != ValidationStringency::Silent).then(|| {
            let sequences = header.sequences.iter();
            Arc::new(Validation {
                strict: stringency == ValidationStringency::Strict,
                of_cram,
                sequences: sequences.map(|it| (it.name.clone(), it.length)).collect(),
                read_groups: header.read_groups.iter().map(|it| it.id.clone()).collect(),
            })
        })
    }

    /// `SAMUtils.processValidationErrors` for `errors` of `read`, the `number`th of its file: the
    /// message of what STRICT throws, for the first of them. LENIENT prints them all, the CIGAR's
    /// first.
    pub fn process(&self, read: &BamRecord, number: u64, errors: &[Invalid]) -> Result<(), String> {
        let text = |error: &Invalid| {
            let severity = match error.kind {
                "PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND" | "ADJACENT_INDEL_IN_CIGAR" => {
                    "WARNING"
                }
                _ => "ERROR",
            };
            let number = match number {
                0 => String::new(),
                _ if error.of_cigar => String::new(),
                number => format!("Record {number}, "),
            };
            format!(
                "SAM validation error: {severity}::{}:{number}Read name {}, {}",
                error.kind, read.read_name, error.message
            )
        };
        if self.strict {
            return errors.first().map_or(Ok(()), |error| Err(text(error)));
        }
        let of_cigar = errors.iter().filter(|error| error.of_cigar);
        for error in of_cigar.chain(errors.iter().filter(|error| !error.of_cigar)) {
            eprintln!("Ignoring {}", text(error));
        }
        Ok(())
    }

    /// What `BAMFileIterator.advance` or `CRAMIterator.next` does of `read`, the `number`th it
    /// reads: the message of what STRICT throws. The latter numbers them from 0, which is not
    /// printed, and has made their CIGARs itself, which are then not validated alone.
    ///
    /// That of a read without bases is validated only if the tool `asks_for_cigars`.
    pub fn check(
        &self,
        read: &BamRecord,
        number: u64,
        asks_for_cigars: bool,
    ) -> Result<(), String> {
        if self.of_cram {
            return self.process(read, number - 1, &self.errors(read, false));
        }
        self.process(read, number, &self.errors(read, true))?;
        if !read.read_bases.is_empty() {
            crate::reads::ask_for_cigar(read);
        } else if asks_for_cigars {
            self.process(read, 0, &self.of_cigar(read))?;
        }
        Ok(())
    }

    fn sequence(&self, index: i32) -> Option<&(String, i32)> {
        self.sequences.get(usize::try_from(index).ok()?)
    }

    /// `SAMRecord.isValid(false)` of a read of a BAM or a CRAM, in the order a BAM's is looked
    /// through. `decodes_cigar` is whether that decodes the CIGAR, which is then validated alone:
    /// a CRAM's was never text or bytes.
    pub fn errors(&self, read: &BamRecord, decodes_cigar: bool) -> Vec<Invalid> {
        let name = |index| Some(self.sequence(index)?.0.as_str());
        let names = [name(read.reference_index), name(read.mate_reference_index)];
        let decodes_cigar = decodes_cigar && !read.read_bases.is_empty();
        self.errors_as_named(read, names, decodes_cigar, self.strict && !self.of_cram)
    }

    /// [`Self::errors`] of a read whose reference and mate's reference have `names`, which SAM text
    /// may give where the header does not know them. `first_only` is `isValid`'s own argument, for
    /// which all that is wrong with the flags stands.
    pub fn errors_as_named(
        &self,
        read: &BamRecord,
        [reference, mate]: [Option<&str>; 2],
        decodes_cigar: bool,
        first_only: bool,
    ) -> Vec<Invalid> {
        let mut errors = Vec::new();
        let flag = |mask| read.flags & mask != 0;
        let (start, mate_start) = (read.alignment_start, read.mate_alignment_start);
        if flag(0x1) {
            self.position(mate, read.mate_reference_index, mate_start, |error| {
                errors.push(Invalid {
                    message: format!("Mate {}", error.message),
                    ..error
                });
            });
            if mate.is_none() && !flag(0x8) {
                errors.push(invalid(
                    "INVALID_FLAG_MATE_UNMAPPED",
                    "Mapped mate should have mate reference name",
                ));
            }
            if !flag(0x40 | 0x80) {
                errors.push(invalid(
                    "PAIRED_READ_NOT_MARKED_AS_FIRST_OR_SECOND",
                    "Paired read should be marked as first of pair or second of pair.",
                ));
            }
        } else {
            for (mask, kind, name) in [
                (0x2, "INVALID_FLAG_PROPER_PAIR", "Proper pair"),
                (0x8, "INVALID_FLAG_MATE_UNMAPPED", "Mate unmapped"),
                (0x20, "INVALID_FLAG_MATE_NEG_STRAND", "Mate negative strand"),
                (0x40, "INVALID_FLAG_FIRST_OF_PAIR", "First of pair"),
                (0x80, "INVALID_FLAG_SECOND_OF_PAIR", "Second of pair"),
            ] {
                if flag(mask) {
                    let message = format!("{name} flag should not be set for unpaired read.");
                    errors.push(invalid(kind, message));
                }
            }
            if self.sequence(read.mate_reference_index).is_some() {
                errors.push(invalid(
                    "INVALID_MATE_REF_INDEX",
                    "MRNM should not be set for unpaired read.",
                ));
            }
            if let Some(mate) = mate {
                errors.push(invalid(
                    "INVALID_UNPAIRED_MATE_REFERENCE",
                    format!("Unpaired read mate reference is {mate} not * for unpaired read"),
                ));
            }
        }
        // It is compared with `Integer.MAX_VALUE` and its opposite.
        if read.inferred_insert_size == i32::MIN {
            errors.push(invalid("INVALID_INSERT_SIZE", "Insert size out of range"));
        }
        if flag(0x4) {
            for (mask, kind, name) in [
                (0x100, "INVALID_FLAG_NOT_PRIM_ALIGNMENT", "Secondary"),
                (
                    0x800,
                    "INVALID_FLAG_SUPPLEMENTARY_ALIGNMENT",
                    "Supplementary",
                ),
            ] {
                if flag(mask) {
                    let message =
                        format!("{name} alignment flag should not be set for unmapped read.");
                    errors.push(invalid(kind, message));
                }
            }
            if read.mapping_quality != 0 {
                errors.push(invalid(
                    "INVALID_MAPPING_QUALITY",
                    "MAPQ should be 0 for unmapped read.",
                ));
            }
        } else {
            if read.cigar.elements.is_empty() {
                errors.push(invalid(
                    "INVALID_CIGAR",
                    "CIGAR should have > zero elements for mapped read.",
                ));
            }
            if self.sequences.is_empty() {
                errors.push(invalid(
                    "MISSING_SEQUENCE_DICTIONARY",
                    "Empty sequence dictionary.",
                ));
            }
            if reference.is_none() {
                errors.push(invalid(
                    "INVALID_FLAG_READ_UNMAPPED",
                    "Mapped read should have valid reference name",
                ));
            }
        }
        // A read group that is no text is refused as it is asked for.
        if first_only && !errors.is_empty() {
            return errors;
        }
        crate::read::read_group(read, |id| {
            if !self.read_groups.contains(id) {
                errors.push(invalid(
                    "READ_GROUP_NOT_FOUND",
                    format!("RG ID on SAMRecord not found in header: {id}"),
                ));
            }
        });
        self.position(reference, read.reference_index, start, |error| {
            errors.push(error);
        });
        let (bases, qualities) = (read.read_bases.len(), read.base_qualities.len());
        let mismatched = qualities != 0 && bases != qualities;
        if mismatched {
            errors.push(invalid(
                "MISMATCH_READ_LENGTH_AND_QUALS_LENGTH",
                "Read length does not match quals length",
            ));
        }
        if mate.is_none() && mate_start != 0 {
            // The read's own start, as htsjdk has it.
            errors.push(invalid(
                "INVALID_UNALIGNED_MATE_START",
                format!("The unaligned mate start position is {start}, should be 0"),
            ));
        }
        if decodes_cigar {
            errors.extend(self.of_cigar(read));
        }
        let covered = read.cigar.read_length() as usize;
        if bases != 0 && covered != 0 && covered != bases {
            errors.push(invalid(
                "MISMATCH_CIGAR_SEQ_LENGTH",
                format!("CIGAR covers {covered} bases but the sequence is {bases} read bases "),
            ));
        }
        if mismatched {
            errors.push(invalid(
                "MISMATCH_SEQ_QUAL_LENGTH",
                format!("Read length is  {bases} bases but have {qualities} qualities "),
            ));
        }
        errors
    }

    /// `isValidReferenceIndexAndPosition`, for a read or for its mate.
    fn position(&self, name: Option<&str>, index: i32, start: i32, mut add: impl FnMut(Invalid)) {
        const KIND: &str = "INVALID_ALIGNMENT_START";
        if name.is_none() {
            if start != 0 {
                let message = "Alignment start should be 0 because reference name = *.";
                add(invalid(KIND, message));
            }
            return;
        }
        if start == 0 {
            let message = "Alignment start should != 0 because reference name != *.";
            add(invalid(KIND, message));
        }
        match self.sequence(index) {
            _ if self.sequences.is_empty() => {}
            None => add(invalid(
                "INVALID_REFERENCE_INDEX",
                "Reference sequence not found in sequence dictionary.",
            )),
            Some((name, length)) if start > *length => add(invalid(
                KIND,
                format!(
                    "Alignment start ({start}) must be <= reference sequence length ({length}) on \
                     reference {name}"
                ),
            )),
            Some(_) => {}
        }
    }

    /// `SAMRecord.validateCigar`: a mapped read's CIGAR alone, then against its reference.
    fn of_cigar(&self, read: &BamRecord) -> Vec<Invalid> {
        const KIND: &str = "INVALID_CIGAR";
        let mut errors = Vec::new();
        if read.read_unmapped() {
            return errors;
        }
        let mut add = |kind: &'static str, message: String| {
            errors.push(Invalid {
                of_cigar: true,
                ..invalid(kind, message)
            });
        };
        let elements = &read.cigar.elements;
        let is = |at: usize, op| elements[at].op == op;
        let indel = |op| matches!(op, Op::I | Op::D);
        let real = |op| !matches!(op, Op::S | Op::H | Op::P);
        let last = elements.len().saturating_sub(1);
        for (at, element) in elements.iter().enumerate() {
            if element.length == 0 {
                add(KIND, "CIGAR element with zero length".to_string());
            }
            let inside = at != 0 && at != last;
            match element.op {
                Op::H if inside => add(
                    KIND,
                    "Hard clipping operator not at start or end of CIGAR".to_string(),
                ),
                Op::S if inside && at != 1 && at != last - 1 => add(
                    KIND,
                    "Soft clipping CIGAR operator can at start or end of read, or be inside of \
                     hard clipping operator"
                        .to_string(),
                ),
                Op::S if inside => {
                    let clipped = match at {
                        1 => is(0, Op::H) || last == 2 && is(2, Op::H),
                        _ => is(last, Op::H),
                    };
                    if !clipped {
                        add(
                            KIND,
                            "Soft clipping CIGAR operator can only be inside of hard clipping \
                             operator"
                                .to_string(),
                        );
                    }
                }
                op @ (Op::I | Op::D) => {
                    let after = elements[at + 1..].iter().map(|element| element.op);
                    let up_to =
                        after.take_while(|next| indel(*next) || !real(*next) && *next != Op::P);
                    for _ in up_to.filter(|next| *next == op) {
                        add(
                            "ADJACENT_INDEL_IN_CIGAR",
                            format!(
                                "No M or N operator between pair of {} operators in CIGAR",
                                char::from(op.to_char())
                            ),
                        );
                    }
                }
                Op::P if at != 0 && at == last => {
                    add(
                        KIND,
                        "Padding operator not valid at end of CIGAR".to_string(),
                    );
                }
                Op::P if inside && !(real(elements[at - 1].op) && real(elements[at + 1].op)) => {
                    add(
                        KIND,
                        "Padding operator not between real operators in CIGAR".to_string(),
                    );
                }
                _ => {}
            }
        }
        if !elements.is_empty() && !elements.iter().any(|element| real(element.op)) {
            add(KIND, "No real operator (M|I|D|N) in CIGAR".to_string());
        }
        let mut end = read.alignment_start.wrapping_sub(1);
        let mut aligned = end;
        for element in elements {
            if matches!(element.op, Op::M | Op::Eq | Op::X | Op::D | Op::N) {
                end = end.wrapping_add(element.length as i32);
            }
            if matches!(element.op, Op::M | Op::Eq | Op::X) {
                aligned = end;
            }
        }
        if self
            .sequence(read.reference_index)
            .is_some_and(|(_, length)| aligned > *length)
        {
            add(
                "CIGAR_MAPS_OFF_REFERENCE",
                "Read CIGAR M operator maps off end of reference".to_string(),
            );
        }
        errors
    }
}
