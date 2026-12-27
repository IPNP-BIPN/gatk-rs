//! BCF 2.2 as pysam 0.22 and its htslib 1.18 read and write it: the two ends of a [`Record`] that are
//! not text. An integer list takes the narrowest of three widths its values fit, as `bcf_enc_vint`
//! has it, and a FORMAT field is one array, each sample's part padded to the longest.

use super::vcf::{Header, InfoEntry, InfoValue, Record};

pub const INT8: u8 = 1;
pub const INT16: u8 = 2;
const INT32: u8 = 3;
const FLOAT: u8 = 5;
const CHAR: u8 = 7;

/// `bcf_int32_missing` and `bcf_int32_vector_end`; the narrower widths' own are their two lowest.
pub const MISSING: i32 = i32::MIN;
const VECTOR_END: i32 = i32::MIN + 1;
const FLOAT_MISSING: u32 = 0x7f80_0001;
const FLOAT_VECTOR_END: u32 = 0x7f80_0002;

/// What the two files start with, before the header's length.
pub const MAGIC: &[u8; 5] = b"BCF\x02\x02";

/// `bcf_enc_size`.
fn put_size(out: &mut Vec<u8>, size: usize, kind: u8) {
    if size < 15 {
        return out.push((size as u8) << 4 | kind);
    }
    out.push(15 << 4 | kind);
    put_ints(out, &[size as i32], 1);
}

/// The width of a list, which its missing values and padding have no part in.
pub fn width(values: &[i32]) -> u8 {
    let held = || values.iter().filter(|value| **value > VECTOR_END);
    let fits = |low: i32, high: i32| held().all(|value| (low..=high).contains(value));
    if fits(-120, 127) {
        INT8
    } else if fits(-32760, 32767) {
        INT16
    } else {
        INT32
    }
}

/// `bcf_enc_vint`: `values`, `each` to a sample.
fn put_ints(out: &mut Vec<u8>, values: &[i32], each: usize) {
    if values.is_empty() {
        return put_size(out, 0, 0);
    }
    let kind = width(values);
    put_size(out, each, kind);
    for value in values {
        // The sentinels are the lowest two of each width.
        let low = value.wrapping_sub(MISSING);
        match kind {
            INT8 if *value <= VECTOR_END => out.push((i8::MIN as i32 + low) as u8),
            INT16 if *value <= VECTOR_END => {
                out.extend_from_slice(&((i16::MIN as i32 + low) as i16).to_le_bytes());
            }
            INT8 => out.push(*value as u8),
            INT16 => out.extend_from_slice(&(*value as i16).to_le_bytes()),
            _ => out.extend_from_slice(&value.to_le_bytes()),
        }
    }
}

/// `bcf_enc_vchar`.
fn put_text(out: &mut Vec<u8>, text: &str) {
    put_size(out, text.len(), CHAR);
    out.extend_from_slice(text.as_bytes());
}

fn integers(values: &[Option<i32>]) -> impl Iterator<Item = i32> + '_ {
    values.iter().map(|value| value.unwrap_or(MISSING))
}

fn floats(values: &[Option<f32>]) -> impl Iterator<Item = u32> + '_ {
    let bits = |value: &Option<f32>| value.map_or(FLOAT_MISSING, f32::to_bits);
    values.iter().map(bits)
}

/// A FORMAT field over every sample.
fn put_samples(out: &mut Vec<u8>, values: &[&InfoValue]) {
    let longest_or = |least: usize, length: fn(&InfoValue) -> usize| {
        let lengths = values.iter().map(|value| length(value));
        lengths.fold(least, usize::max)
    };
    let longest = |length| longest_or(1, length);
    match values.first() {
        None => {}
        Some(InfoValue::Text(_) | InfoValue::Nothing) => {
            // Room for each text and the NUL that ended its column, and none for a tag that every
            // column ends before.
            let each = longest_or(0, |value| match value {
                InfoValue::Text(text) => text.len() + 1,
                _ => 0,
            });
            put_size(out, each, CHAR);
            for value in values {
                let mut bytes = match value {
                    InfoValue::Text(text) => text.clone().into_bytes(),
                    _ => b".".to_vec(),
                };
                bytes.resize(each, 0);
                out.extend_from_slice(&bytes);
            }
        }
        Some(InfoValue::Floats(_)) => {
            let each = longest(|value| match value {
                InfoValue::Floats(values) => values.len(),
                _ => 0,
            });
            put_size(out, each, FLOAT);
            for value in values {
                let InfoValue::Floats(values) = value else {
                    continue;
                };
                let padding = std::iter::repeat(FLOAT_VECTOR_END);
                let padded = floats(values).chain(padding).take(each);
                padded.for_each(|bits| out.extend_from_slice(&bits.to_le_bytes()));
            }
        }
        Some(InfoValue::Genotype(_)) if values.iter().all(|value| value.is_no_genotype()) => {
            put_size(out, 0, 0);
        }
        Some(InfoValue::Integers(_) | InfoValue::Genotype(_)) => {
            let each = longest(|value| match value {
                InfoValue::Integers(values) => values.len(),
                InfoValue::Genotype(codes) => codes.len(),
                _ => 0,
            });
            let mut all = Vec::with_capacity(each * values.len());
            for (sample, value) in values.iter().enumerate() {
                match value {
                    InfoValue::Integers(values) => all.extend(integers(values)),
                    InfoValue::Genotype(codes) => all.extend(codes),
                    _ => {}
                }
                all.resize(each * (sample + 1), VECTOR_END);
            }
            put_ints(out, &all, each);
        }
    }
}

/// `bcf_hdr_write`: the magic, the length and the header's text, its dictionary's places in it.
pub fn header(header: &Header) -> Vec<u8> {
    let mut text = header.format_text_with(true).into_bytes();
    text.push(0);
    let mut out = MAGIC.to_vec();
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(&text);
    out
}

/// `bcf_write` of a record whose every tag the header defines.
pub fn record(header: &Header, record: &Record) -> Result<Vec<u8>, String> {
    let id = |name: &str| {
        // An `END` of the record's own header, which had the next place for it.
        let next = || (name == "END").then(|| header.ids.values().max().map_or(0, |last| last + 1));
        let found = header.ids.get(name).copied().or_else(next);
        found.ok_or_else(|| format!("Invalid BCF, {name} not present in the header"))
    };
    let contig = header
        .contigs
        .iter()
        .position(|name| *name == record.contig);
    let contig = contig.ok_or_else(|| format!("contig {} is not defined", record.contig))?;

    let mut shared = Vec::new();
    shared.extend_from_slice(&header.contig_ids[contig].to_le_bytes());
    shared.extend_from_slice(&((record.pos - 1) as i32).to_le_bytes());
    shared.extend_from_slice(&(record.reference_length as i32).to_le_bytes());
    let quality = record.quality.map_or(FLOAT_MISSING, f32::to_bits);
    shared.extend_from_slice(&quality.to_le_bytes());
    let alleles = 1 + record.alternates.len() as u32;
    shared.extend_from_slice(&(alleles << 16 | record.info.len() as u32).to_le_bytes());
    let samples = record.samples.len() as u32;
    shared.extend_from_slice(&((record.format.len() as u32) << 24 | samples).to_le_bytes());
    put_text(&mut shared, if record.id == "." { "" } else { &record.id });
    put_text(&mut shared, &record.reference);
    for alternate in &record.alternates {
        put_text(&mut shared, alternate);
    }
    let filters: Vec<i32> = (record.filters.iter())
        .map(|name| id(name))
        .collect::<Result<_, _>>()?;
    put_ints(&mut shared, &filters, filters.len());
    for entry in &record.info {
        put_ints(&mut shared, &[id(&entry.key)?], 1);
        match &entry.value {
            InfoValue::Nothing => put_size(&mut shared, 0, 0),
            InfoValue::Text(text) => put_text(&mut shared, text),
            InfoValue::Integers(values) => {
                put_ints(
                    &mut shared,
                    &integers(values).collect::<Vec<_>>(),
                    values.len(),
                );
            }
            InfoValue::Floats(values) => {
                put_size(&mut shared, values.len(), FLOAT);
                floats(values).for_each(|bits| shared.extend_from_slice(&bits.to_le_bytes()));
            }
            InfoValue::Genotype(_) => return Err("a genotype in INFO".to_string()),
        }
    }

    let mut each = Vec::new();
    for (at, key) in record.format.iter().enumerate() {
        put_ints(&mut each, &[id(key)?], 1);
        let values: Vec<&InfoValue> = record.samples.iter().map(|sample| &sample[at]).collect();
        put_samples(&mut each, &values);
    }

    let mut out = Vec::with_capacity(8 + shared.len() + each.len());
    out.extend_from_slice(&(shared.len() as u32).to_le_bytes());
    out.extend_from_slice(&(each.len() as u32).to_le_bytes());
    out.extend_from_slice(&shared);
    out.extend_from_slice(&each);
    Ok(out)
}

/// The bytes of a record not yet read. Each read answers `None` past their end.
struct Bytes<'b>(&'b [u8]);

impl<'b> Bytes<'b> {
    fn take(&mut self, count: usize) -> Option<&'b [u8]> {
        let (taken, rest) = self.0.split_at_checked(count)?;
        self.0 = rest;
        Some(taken)
    }

    fn word(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(*self.take(4)?.first_chunk()?))
    }

    /// `bcf_dec_size`: how many, and of what.
    fn size(&mut self) -> Option<(usize, u8)> {
        let byte = self.take(1)?[0];
        let count = match byte >> 4 {
            15 => self.integer()? as usize,
            count => usize::from(count),
        };
        Some((count, byte & 15))
    }

    /// `bcf_dec_typed_int1`.
    fn integer(&mut self) -> Option<i32> {
        let (count, kind) = self.size()?;
        self.integers(count, kind)?.first().copied()
    }

    /// The integers of any width, its sentinels those of the widest.
    fn integers(&mut self, count: usize, kind: u8) -> Option<Vec<i32>> {
        let wide = |value: i32, lowest: i32| match value - lowest {
            low @ (0 | 1) => MISSING + low,
            _ => value,
        };
        let wide16 = |bytes: &[u8]| {
            wide(
                i16::from_le_bytes([bytes[0], bytes[1]]).into(),
                i16::MIN.into(),
            )
        };
        let wide32 = |bytes: &[u8]| i32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        Some(match kind {
            0 if count == 0 => Vec::new(),
            INT8 => {
                let bytes = self.take(count)?.iter();
                bytes
                    .map(|byte| wide((*byte as i8).into(), i8::MIN.into()))
                    .collect()
            }
            INT16 => self
                .take(count.checked_mul(2)?)?
                .chunks(2)
                .map(wide16)
                .collect(),
            INT32 => self
                .take(count.checked_mul(4)?)?
                .chunks(4)
                .map(wide32)
                .collect(),
            _ => return None,
        })
    }

    fn text(&mut self) -> Option<String> {
        let (count, kind) = self.size()?;
        match (count, kind) {
            (_, CHAR) | (0, _) => self.value(count, CHAR).map(|value| match value {
                InfoValue::Text(text) => text,
                _ => String::new(),
            }),
            _ => None,
        }
    }

    /// `count` values of `kind`, up to the one that ends them.
    fn value(&mut self, count: usize, kind: u8) -> Option<InfoValue> {
        Some(match kind {
            0 | CHAR if count == 0 => InfoValue::Nothing,
            CHAR => {
                let bytes = self.take(count)?;
                let end = bytes.iter().position(|byte| *byte == 0).unwrap_or(count);
                InfoValue::Text(String::from_utf8_lossy(&bytes[..end]).into_owned())
            }
            FLOAT => {
                let bits = self.take(count.checked_mul(4)?)?.chunks(4);
                let bits = bits.map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]));
                let held = bits.take_while(|bits| *bits != FLOAT_VECTOR_END);
                let value = |bits| (bits != FLOAT_MISSING).then(|| f32::from_bits(bits));
                InfoValue::Floats(held.map(value).collect())
            }
            _ => {
                let held = self.integers(count, kind)?.into_iter();
                let held = held.take_while(|value| *value != VECTOR_END);
                InfoValue::Integers(
                    held.map(|value| (value != MISSING).then_some(value))
                        .collect(),
                )
            }
        })
    }
}

/// `bcf_unpack` of a record's two parts, which `bcf_read` took off the file. `None` for bytes that
/// are no record of this header.
pub fn parse(header: &Header, shared: &[u8], each: &[u8]) -> Option<Record> {
    let mut bytes = Bytes(shared);
    let contig = bytes.word()? as i32;
    let contig = header.contig_ids.iter().position(|id| *id == contig)?;
    let pos = i64::from(bytes.word()? as i32) + 1;
    let reference_length = i64::from(bytes.word()? as i32);
    let quality = bytes.word()?;
    let (counts, samples) = (bytes.word()?, bytes.word()?);
    let (info_count, alleles) = (counts & 0xffff, counts >> 16);
    let (samples, formats) = ((samples & 0xff_ffff) as usize, samples >> 24);
    let id = bytes.text()?;
    let mut names = (0..alleles)
        .map(|_| bytes.text())
        .collect::<Option<Vec<_>>>()?;
    let alternates = names.split_off(names.len().min(1));
    let (count, kind) = bytes.size()?;
    let filters = bytes.integers(count, kind)?;
    let filters = filters.iter().map(|id| header.name(*id));
    let mut info = Vec::with_capacity(info_count as usize);
    for _ in 0..info_count {
        let key = header.name(bytes.integer()?)?;
        let (count, kind) = bytes.size()?;
        info.push(InfoEntry {
            defined: header.info.contains_key(&key),
            key,
            value: bytes.value(count, kind)?,
        });
    }
    let mut record = Record {
        contig: header.contigs[contig].clone(),
        pos,
        id: if id.is_empty() { ".".to_string() } else { id },
        reference: names.pop()?,
        alternates,
        quality: (quality != FLOAT_MISSING).then(|| f32::from_bits(quality)),
        filters: filters.collect::<Option<_>>()?,
        info,
        format: Vec::new(),
        samples: vec![Vec::new(); samples],
        reference_length,
        undefined: None,
        rewritten: false,
    };
    let mut bytes = Bytes(each);
    for _ in 0..formats {
        let key = header.name(bytes.integer()?)?;
        let (count, kind) = bytes.size()?;
        for sample in &mut record.samples {
            sample.push(if key == "GT" {
                let codes = bytes.integers(count, kind)?.into_iter();
                InfoValue::Genotype(codes.take_while(|code| *code != VECTOR_END).collect())
            } else {
                bytes.value(count, kind)?
            });
        }
        record.format.push(key);
    }
    let same = self::record(header, &record).ok()?;
    record.rewritten = same[8..].strip_prefix(shared) != Some(each);
    Some(record)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Type 0 is for no value at all, as `bcf_record_check` has it.
    #[test]
    fn values_of_no_type_are_no_integers() {
        assert_eq!(Bytes(&[]).integers(0, 0), Some(vec![]));
        assert_eq!(Bytes(&[1, 2]).integers(2, 0), None);
    }
}
