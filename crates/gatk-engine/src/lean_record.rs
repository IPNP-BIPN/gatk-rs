//! A BAM record decoded for what will be done with it, where `BamRecord::decode` costs more than
//! the inflation: five allocations a read, its bases unpacked and its tags copied.
//!
//! Both ways take only what they can answer for exactly as `BamRecord::decode` does. For anything
//! else, a damaged record first of all, they give the record back to it.

use std::borrow::Borrow;

use std::rc::Rc;

use htsjdk_bam::bases::NIBBLE_TO_BASE;
use htsjdk_bam::bin;
use htsjdk_bam::cigar::{CigarElement, Op};
use htsjdk_bam::record::{BamRecord, READ_UNMAPPED_FLAG};
use htsjdk_bam::tag::{write_tag, Tag, TagValue, Tags};

/// Where a record's name starts, past its length and its fixed fields.
const NAME: usize = 36;

/// Both bases of each packed byte, the high nibble's first.
const BYTE_TO_BASES: [[u8; 2]; 256] = {
    let mut table = [[0; 2]; 256];
    let mut at = 0;
    while at < 256 {
        table[at] = [NIBBLE_TO_BASE[at >> 4], NIBBLE_TO_BASE[at & 0xf]];
        at += 1;
    }
    table
};

fn int(bytes: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(std::array::from_fn(|byte| bytes[at + byte]))
}

fn short(bytes: &[u8], at: usize) -> u16 {
    u16::from_le_bytes([bytes[at], bytes[at + 1]])
}

/// The variable fields of one record's bytes, its length word first.
struct Sections<'a> {
    name: &'a [u8],
    cigar: &'a [u8],
    bases: &'a [u8],
    qualities: &'a [u8],
    tags: &'a [u8],
}

fn sections(bytes: &[u8]) -> Option<Sections<'_>> {
    let rest = bytes.get(NAME..)?;
    let length = usize::try_from(int(bytes, 20)).ok()?;
    let (name, rest) = rest.split_at_checked(usize::from(bytes[12]))?;
    let (cigar, rest) = rest.split_at_checked(4 * usize::from(short(bytes, 16)))?;
    let (bases, rest) = rest.split_at_checked(length.div_ceil(2))?;
    let (qualities, tags) = rest.split_at_checked(length)?;
    // `xSyN`, which another in the tags may stand for: `decode_record` can say.
    if cigar.len() == 8 && int(cigar, 0) & 0xf == 4 && int(cigar, 4) & 0xf == 3 {
        return None;
    }
    Some(Sections {
        name,
        cigar,
        bases,
        qualities,
        tags,
    })
}

/// The first tag of `block`, name and type included, and what follows it. `None` for an `H` and
/// for all that `BinaryTagCodec` refuses.
fn next_tag(block: &[u8]) -> Option<(&[u8], &[u8])> {
    let width = match *block.get(2)? {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'Z' => memchr::memchr(0, &block[3..])? + 1,
        b'B' => {
            let element = match *block.get(3)? {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            let count = usize::try_from(int(block.get(..8)?, 4)).ok()?;
            5 + element * count
        }
        _ => return None,
    };
    block.split_at_checked(3 + width)
}

/// The most tags a [`Listed`] holds.
const MOST_TAGS: usize = 32;

/// The tags of a record, in the order `SAMRecord` lists them.
struct Listed<'a> {
    tags: [(Tag, &'a [u8]); MOST_TAGS],
    count: usize,
    /// Whether they were in that order.
    in_order: bool,
}

impl<'a> Listed<'a> {
    /// `None` where it takes `Tags` to say what the list is, for a name twice say.
    fn new(mut rest: &'a [u8]) -> Option<Self> {
        let mut tags: [(Tag, &[u8]); MOST_TAGS] = [(Tag::new(b"\0\0"), &[]); MOST_TAGS];
        let mut count = 0;
        let mut in_order = true;
        while !rest.is_empty() {
            let (tag, after) = next_tag(rest)?;
            let name = Tag::new(&[tag[0], tag[1]]);
            // Inserted where it goes: there are few, and most follow the last.
            let mut at = count;
            while at > 0 && tags[at - 1].0 > name {
                at -= 1;
            }
            if count == MOST_TAGS || at > 0 && tags[at - 1].0 == name {
                return None;
            }
            in_order &= at == count;
            tags.copy_within(at..count, at + 1);
            tags[at] = (name, tag);
            count += 1;
            rest = after;
        }
        Some(Listed {
            tags,
            count,
            in_order,
        })
    }

    fn iter(&self) -> impl Iterator<Item = &(Tag, &'a [u8])> {
        self.tags[..self.count].iter()
    }

    /// The tags but the `dropped` ones behind the fields of a record in `out`, as the list writes
    /// them once one has been set or dropped: each integer in its smallest type.
    fn write(&self, dropped: impl Fn(Tag) -> bool, out: &mut Vec<u8>) -> Option<()> {
        for (name, tag) in self.iter().filter(|(name, _)| !dropped(*name)) {
            let value = &tag[3..];
            let value = match tag[2] {
                b'c' => i64::from(value[0] as i8),
                b'C' => i64::from(value[0]),
                b's' => i64::from(short(value, 0) as i16),
                b'S' => i64::from(short(value, 0)),
                b'i' => i64::from(int(value, 0)),
                b'I' => i64::from(int(value, 0) as u32),
                _ => {
                    out.extend_from_slice(tag);
                    continue;
                }
            };
            write_tag(out, *name, &TagValue::Int(value)).ok()?;
        }
        set_length(out);
        Some(())
    }
}

/// The length word of a record's bytes, which leaves itself out.
fn set_length(bytes: &mut [u8]) {
    let length = bytes.len() as i32 - 4;
    bytes[..4].copy_from_slice(&length.to_le_bytes());
}

/// The same record with its tags as `SAMRecord` writes them once one has been set or dropped. For
/// a caller that changes a tag of every read, and would make that list of an aligner's own order
/// each time.
///
/// `None` where the tags are in order already or take the list to answer.
pub(crate) fn ordered<'a>(bytes: &[u8], out: &'a mut Vec<u8>) -> Option<&'a [u8]> {
    let tags = sections(bytes)?.tags;
    let listed = Listed::new(tags)?;
    if listed.in_order {
        return None;
    }
    out.clear();
    out.extend_from_slice(&bytes[..bytes.len() - tags.len()]);
    listed.write(|_| false, out)?;
    Some(out)
}

/// What a reader of [`Lean`] records looks at beyond the fields every one has: the name, the
/// flags, the places, the cigar and the qualities.
#[derive(Clone, Copy)]
pub struct Fields {
    /// Whether the bases are decoded. If not there are as many, each an `N`.
    pub bases: bool,
    /// The tags kept. The record holds no other. With none to keep they are not read at all, so that
    /// a damaged one is not refused: htsjdk decodes them the first time that one is asked for.
    pub tags: &'static [[u8; 2]],
}

/// One record, decoded into again for each read its last holder has let go of.
pub struct Lean {
    fields: Fields,
    record: Rc<BamRecord>,
    /// The shortest record of the tags `record` holds, which is what `Tags` takes a block as part
    /// of, and room for the next read's.
    held: Vec<u8>,
    wanted: Vec<u8>,
    /// Such records and their tags that `record` held before: those of the other read groups.
    known: Vec<(Vec<u8>, Tags)>,
}

/// The most of [`Lean::known`], where the tags asked for are a read's own and never come back.
const MOST_KNOWN: usize = 16;

impl Lean {
    pub fn new(fields: Fields) -> Self {
        Lean {
            fields,
            record: Rc::default(),
            held: Vec::new(),
            wanted: Vec::new(),
            known: Vec::new(),
        }
    }

    /// The record of `bytes`, its length word first, or `None` where only `BamRecord::decode` can
    /// say what it is.
    pub fn decode(&mut self, bytes: &[u8]) -> Option<&Rc<BamRecord>> {
        let Sections {
            name,
            cigar,
            bases,
            qualities,
            tags,
        } = sections(bytes)?;
        let name = name.split_last().map_or(name, |(_, name)| name);
        let name = str::from_utf8(name).ok().filter(|name| name.is_ascii())?;
        self.wanted.clear();
        self.wanted.extend_from_slice(&[0; NAME + 1]);
        self.wanted[12] = 1;
        let mut rest = match self.fields.tags {
            [] => &[],
            _ => tags,
        };
        while !rest.is_empty() {
            let (tag, after) = next_tag(rest)?;
            if self.fields.tags.iter().any(|name| tag[..2] == *name) {
                self.wanted.extend_from_slice(tag);
            }
            rest = after;
        }

        if Rc::get_mut(&mut self.record).is_none() {
            self.record = Rc::default();
            self.held.clear();
        }
        let record = Rc::get_mut(&mut self.record).expect("just made, or held here alone");
        record.cigar.elements.clear();
        for element in cigar.as_chunks::<4>().0 {
            let element = u32::from_le_bytes(*element);
            record.cigar.elements.push(CigarElement {
                length: element >> 4,
                op: Op::from_binary(element & 0xf)?,
            });
        }
        // Told apart past the length, which is only set below.
        if self.wanted[4..] != *self.held.get(4..).unwrap_or_default() {
            // The end first: two read groups of a file most often begin alike.
            let end = self.wanted.last_chunk::<8>();
            let wanted = |(held, _): &(Vec<u8>, Tags)| {
                held.last_chunk() == end && held.get(4..) == self.wanted.get(4..)
            };
            if let Some(at) = self.known.iter().position(wanted) {
                let (held, tags) = &mut self.known[at];
                std::mem::swap(&mut self.held, held);
                std::mem::swap(&mut record.tags, tags);
            } else {
                set_length(&mut self.wanted);
                let tags = BamRecord::decode(&self.wanted).ok()??.0.tags;
                let tags = std::mem::replace(&mut record.tags, tags);
                std::mem::swap(&mut self.held, &mut self.wanted);
                if self.known.len() < MOST_KNOWN && !self.wanted.is_empty() {
                    self.known.push((std::mem::take(&mut self.wanted), tags));
                }
            }
        }
        record.read_name.clear();
        record.read_name.push_str(name);
        record.flags = short(bytes, 18);
        record.reference_index = int(bytes, 4);
        record.alignment_start = int(bytes, 8) + 1;
        record.mapping_quality = bytes[13];
        record.mate_reference_index = int(bytes, 24);
        record.mate_alignment_start = int(bytes, 28) + 1;
        record.inferred_insert_size = int(bytes, 32);
        let length = qualities.len();
        if self.fields.bases {
            record.read_bases.resize(2 * bases.len(), 0);
            for (pair, packed) in record
                .read_bases
                .as_chunks_mut::<2>()
                .0
                .iter_mut()
                .zip(bases)
            {
                *pair = BYTE_TO_BASES[usize::from(*packed)];
            }
        }
        record.read_bases.resize(length, b'N');
        record.base_qualities.clear();
        record.base_qualities.extend_from_slice(given(qualities));
        Some(&self.record)
    }
}

/// A read for a caller that writes it as it is, or with a change that can be made in its bytes:
/// what `BamRecord::encode` would give, else the whole record.
pub struct AsRead {
    record: Rc<BamRecord>,
    bytes: Option<Box<[u8]>>,
}

impl AsRead {
    /// The read of `bytes`, to be written as what `rewrite` makes of them and of the record `lean`
    /// reads there. `None` where either makes nothing.
    pub(crate) fn new(
        bytes: &[u8],
        lean: &mut Lean,
        rewrite: impl FnOnce(&[u8], &BamRecord) -> Option<Box<[u8]>>,
    ) -> Option<Self> {
        let record = lean.decode(bytes)?;
        rewrite(bytes, record).map(|bytes| AsRead {
            record: record.clone(),
            bytes: Some(bytes),
        })
    }

    /// Gives a read, which [`without`] left without `tag`, these flags, and the tag this value if
    /// any. What the read is looked at as keeps the flags it came with.
    pub fn mark(&mut self, flags: u16, tag: Tag, value: Option<&str>) {
        let Some(bytes) = &mut self.bytes else {
            let record = Rc::make_mut(&mut self.record);
            record.flags = flags;
            record.tags.remove(tag);
            if let Some(value) = value {
                record.tags.insert(tag, TagValue::Str(value.to_string()));
            }
            return;
        };
        bytes[18..20].copy_from_slice(&flags.to_le_bytes());
        if let Some(value) = value {
            let mut rest = sections(bytes).map_or(&[][..], |sections| sections.tags);
            while let Some((first, after)) = next_tag(rest) {
                if Tag::new(&[first[0], first[1]]) > tag {
                    break;
                }
                rest = after;
            }
            let (before, after) = bytes.split_at(bytes.len() - rest.len());
            let mut marked = [before, &tag.name(), b"Z", value.as_bytes(), b"\0", after].concat();
            set_length(&mut marked);
            *bytes = marked.into();
        }
    }

    /// The bytes, or the record there are none for.
    pub fn into_parts(self) -> Result<Box<[u8]>, Box<BamRecord>> {
        self.bytes
            .ok_or_else(|| Box::new(Rc::unwrap_or_clone(self.record)))
    }
}

impl From<BamRecord> for AsRead {
    fn from(record: BamRecord) -> Self {
        AsRead {
            record: Rc::new(record),
            bytes: None,
        }
    }
}

impl Borrow<BamRecord> for AsRead {
    fn borrow(&self) -> &BamRecord {
        &self.record
    }
}

/// Whether encoding `record`, which `bytes` were just read as, gives the same bytes. The tags of
/// a record nobody changed are written as they were read, so what is left is the bin, which is
/// computed again, the name's terminator, and the half byte after an odd number of bases.
fn written_alike(bytes: &[u8], record: &BamRecord) -> bool {
    let bin = match record.alignment_start {
        bin::NO_ALIGNMENT_START => Ok(0),
        start => bin::compute_indexing_bin(start, record.alignment_end()),
    };
    let name = usize::from(bytes[12]);
    let length = record.read_bases.len();
    let bases = NAME + name + 4 * usize::from(short(bytes, 16));
    bin.is_ok_and(|bin| bin as u16 == short(bytes, 14))
        && name > 0
        && bytes[NAME + name - 1] == 0
        && (length.is_multiple_of(2) || bytes[bases + length / 2] & 0xf == 0)
}

/// The bytes themselves, for a read written as it is.
pub fn unchanged(bytes: &[u8], record: &BamRecord) -> Option<Box<[u8]>> {
    written_alike(bytes, record).then(|| bytes.into())
}

/// The read without its `dropped`, whether it has one or not.
pub fn without(dropped: Tag, bytes: &[u8], record: &BamRecord) -> Option<Box<[u8]>> {
    let Sections {
        qualities, tags, ..
    } = sections(bytes)?;
    if partly_given(qualities) {
        return None;
    }
    let mut out = Vec::with_capacity(bytes.len());
    out.extend_from_slice(&bytes[..bytes.len() - tags.len()]);
    Listed::new(tags)?.write(|name| name == dropped, &mut out)?;
    written_alike(bytes, record).then(|| out.into())
}

/// The qualities of a record: a first of `0xFF` says that there are none, whatever follows it.
fn given(qualities: &[u8]) -> &[u8] {
    match qualities.first() {
        Some(0xff) => &[],
        _ => qualities,
    }
}

/// Whether some follow such a first, which a read that is decoded loses.
fn partly_given(qualities: &[u8]) -> bool {
    given(qualities).is_empty() && qualities.iter().any(|&quality| quality != 0xff)
}

/// The read group a record names, its qualities if it has them, and how many bases it has. `None`
/// where only the record's own reader can say.
pub fn group_and_qualities(bytes: &[u8]) -> Option<(Option<&str>, &[u8], usize)> {
    let Sections {
        qualities,
        tags: mut rest,
        ..
    } = sections(bytes)?;
    let mut group = None;
    while !rest.is_empty() && group.is_none() {
        let (tag, after) = next_tag(rest)?;
        if tag.starts_with(b"RGZ") {
            let id = &tag[3..tag.len() - 1];
            group = Some(std::str::from_utf8(id).ok().filter(|id| id.is_ascii())?);
        }
        rest = after;
    }
    Some((group, given(qualities), qualities.len()))
}

/// The complement of both bases of each packed byte, the second first.
const BYTE_REVERSED: [u8; 256] = {
    const fn complement(base: usize) -> usize {
        match base {
            1 => 8,
            2 => 4,
            4 => 2,
            8 => 1,
            other => other,
        }
    }
    let mut table = [0; 256];
    let mut at = 0;
    while at < 256 {
        table[at] = (complement(at & 0xf) << 4 | complement(at >> 4)) as u8;
        at += 1;
    }
    table
};

/// The read as the sequencer gave it, without the `dropped` tags: of no place and no cigar, on the
/// forward strand, its original qualities back if `restore` and if it has them, and `flags` its own.
///
/// `None` for a read whose tags are to be turned with it.
pub fn unplaced(
    bytes: &[u8],
    flags: u16,
    reverse: bool,
    restore: bool,
    dropped: &[Tag],
) -> Option<Box<[u8]>> {
    let Sections {
        name,
        bases,
        qualities,
        tags,
        ..
    } = sections(bytes)?;
    let listed = Listed::new(tags)?;
    if name.last() != Some(&0) || partly_given(qualities) {
        return None;
    }
    let original = Tag::new(b"OQ");
    let mut restored = None;
    for (name, tag) in listed.iter() {
        if *name == original && restore {
            let text = tag[3..].strip_suffix(b"\0").filter(|_| tag[2] == b'Z')?;
            let phred = text.iter().all(|value| (33..=126).contains(value));
            if !phred || text.len() != qualities.len() || text.is_empty() {
                return None;
            }
            restored = Some(text);
        } else if reverse && [b"E2", b"SQ", b"OQ", b"U2"].map(Tag::new).contains(name) {
            return None;
        }
    }

    let mut out = Vec::with_capacity(bytes.len());
    out.extend_from_slice(&[0; 4]);
    for unplaced in [-1i32, -1] {
        out.extend_from_slice(&unplaced.to_le_bytes());
    }
    out.extend_from_slice(&[bytes[12], 0, 0, 0, 0, 0]);
    out.extend_from_slice(&flags.to_le_bytes());
    for field in [qualities.len() as i32, -1, -1, 0] {
        out.extend_from_slice(&field.to_le_bytes());
    }
    out.extend_from_slice(name);
    let odd = qualities.len() % 2 == 1;
    match (reverse, odd) {
        (false, _) => out.extend_from_slice(bases),
        (true, false) => {
            out.extend(
                bases
                    .iter()
                    .rev()
                    .map(|&pair| BYTE_REVERSED[usize::from(pair)]),
            );
        }
        (true, true) => {
            // The half byte the last base leaves comes first: each byte out is made of two.
            let mut reversed = bases
                .iter()
                .rev()
                .map(|&pair| BYTE_REVERSED[usize::from(pair)]);
            let mut held = reversed.next()?;
            for next in reversed {
                out.push(held << 4 | next >> 4);
                held = next;
            }
            out.push(held << 4);
        }
    }
    if odd {
        *out.last_mut()? &= 0xf0;
    }
    let start = out.len();
    match restored {
        Some(text) => out.extend(text.iter().map(|value| value - 33)),
        None => out.extend_from_slice(qualities),
    }
    if reverse {
        out[start..].reverse();
    }
    let dropped = |name| dropped.contains(&name) || restored.is_some() && name == original;
    listed.write(dropped, &mut out)?;
    Some(out.into())
}

/// Where the bytes of a record place it, as the indexer of a BAM asks: its reference, its start and
/// end, and whether it is unmapped. `None` for a CIGAR that is not there whole or has no such operator.
pub fn place(bytes: &[u8]) -> Option<(i32, i32, i32, bool)> {
    let unmapped = short(bytes, 18) & READ_UNMAPPED_FLAG != 0;
    let start = int(bytes, 8) + 1;
    let mut end = start - 1;
    let cigar = NAME + usize::from(bytes[12]);
    let cigar = bytes.get(cigar..cigar + 4 * usize::from(short(bytes, 16)))?;
    for element in cigar.as_chunks::<4>().0 {
        let element = u32::from_le_bytes(*element);
        if Op::from_binary(element & 0xf)?.consumes_reference_bases() {
            end += (element >> 4) as i32;
        }
    }
    if unmapped {
        end = bin::NO_ALIGNMENT_START;
    }
    Some((int(bytes, 4), start, end, unmapped))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record's bytes with these tags, as a file holds it.
    fn read(name: &str, cigar: &[u32], bases: &[u8], quality: u8, tags: &[u8]) -> Vec<u8> {
        let mut bytes = BamRecord {
            read_name: name.into(),
            flags: 0x53,
            reference_index: 3,
            alignment_start: 1_000,
            mapping_quality: 60,
            cigar: htsjdk_bam::cigar::Cigar::decode(cigar).unwrap(),
            mate_reference_index: -1,
            mate_alignment_start: 0,
            inferred_insert_size: -300,
            read_bases: bases.to_vec(),
            base_qualities: vec![quality; bases.len()],
            ..BamRecord::default()
        }
        .encode()
        .unwrap();
        bytes.extend_from_slice(tags);
        let length = bytes.len() as i32 - 4;
        bytes[..4].copy_from_slice(&length.to_le_bytes());
        bytes
    }

    const TAGS: [&[u8]; 11] = [
        b"",
        b"NMC\x01MDZ101\0ASC\x65RGZg1\0",
        // An integer wider than it need be, signed ones, and arrays of both kinds.
        b"XSi\x05\0\0\0NMc\xffXAs\xfe\xffXBS\xff\xffXCI\xff\xff\xff\xffBCBs\x02\0\0\0\x01\0\x02\0",
        b"ZZf\0\0\x80?AABf\x01\0\0\0\0\0\x80?",
        // A name twice, a hexadecimal value, a type and an array there are not.
        b"NMC\x01ASC\x02NMC\x03",
        b"XXH1F\0ASC\x02",
        b"NMC\x01ASq\x02",
        b"NMC\x01ASBq\x01\0\0\0\x02",
        // In order already, and holding the tag that goes.
        b"ASC\x02DTZLB\0",
        b"RGZg1\0DTZLB\0ASC\x02",
        b"RGZg2\0ACAXTTZ\0",
    ];

    #[test]
    fn ordered_tags_write_what_the_list_writes_after_a_change() {
        for tags in TAGS {
            let bytes = read("r1", &[3 << 4], b"ACG", 30, tags);
            let Ok(Some((mut listed, _))) = BamRecord::decode(&bytes) else {
                assert_eq!(ordered(&bytes, &mut Vec::new()), None, "{tags:?}");
                continue;
            };
            let mut out = Vec::new();
            let ordered = ordered(&bytes, &mut out).unwrap_or(&bytes);
            let mut ordered = BamRecord::decode(ordered).unwrap().unwrap().0;
            for record in [&mut listed, &mut ordered] {
                record.tags.remove(Tag::new(b"DT"));
            }
            assert_eq!(ordered.encode(), listed.encode(), "{tags:?}");
            assert_eq!(ordered, listed, "{tags:?}");
        }
    }

    #[test]
    fn a_marked_read_is_written_as_the_record_marked() {
        let mut lean = Lean::new(Fields {
            bases: false,
            tags: const { &[*b"RG"] },
        });
        let dt = Tag::new(b"DT");
        let mut kept = 0;
        for tags in TAGS {
            let bytes = read("r1", &[3 << 4], b"ACG", 30, tags);
            let without_type = |bytes: &[u8], record: &BamRecord| without(dt, bytes, record);
            let Some(mut read) = AsRead::new(&bytes, &mut lean, without_type) else {
                continue;
            };
            kept += 1;
            for value in [None, Some("SQ")] {
                let mut record = BamRecord::decode(&bytes).unwrap().unwrap().0;
                record.flags = 0x453;
                record.tags.remove(dt);
                if let Some(value) = value {
                    record.tags.insert(dt, TagValue::Str(value.to_string()));
                }
                read.mark(0x453, dt, value);
                let written = read.bytes.as_deref().unwrap();
                assert_eq!(written, record.encode().unwrap(), "{tags:?}");
                let mut whole = AsRead::from(BamRecord::decode(&bytes).unwrap().unwrap().0);
                whole.mark(0x453, dt, value);
                assert_eq!(*whole.into_parts().unwrap_err(), record);
            }
        }
        assert_eq!(kept, 7);
    }

    /// `RevertSamSpark` over the record, for every base a nibble spells and reads of odd and even
    /// lengths, on both strands.
    #[test]
    fn a_read_unplaced_in_its_bytes_is_written_as_the_record() {
        let (oq, nm) = (Tag::new(b"OQ"), Tag::new(b"NM"));
        let letters = b"=ACMGRSVTWYHKDBN";
        let mut kept = 0;
        for length in [0, 1, 2, 15, 16] {
            let quality = "I".repeat(length);
            let own = [
                format!("OQZ{quality}\0"),
                format!("NMC\x01OQZ{quality}J\0"),
                format!("OQZ{quality}\0U2ZAC\0RGZg1\0"),
            ];
            let own = own.iter().map(String::as_bytes);
            for tags in TAGS.into_iter().chain(own) {
                let cigar = [(length as u32) << 4];
                for case in 0..16 {
                    let (reverse, restore, drop) = (case & 1 > 0, case & 2 > 0, case & 4 > 0);
                    let cigar = if case & 8 > 0 { &cigar[..] } else { &[] };
                    let bytes = read("r1", cigar, &letters[..length], 30, tags);
                    let dropped = if drop { &[nm][..] } else { &[] };
                    let Some(unplaced) = unplaced(&bytes, 0x4d, reverse, restore, dropped) else {
                        continue;
                    };
                    kept += 1;
                    let mut record = BamRecord::decode(&bytes).unwrap().unwrap().0;
                    let original = match record.tags.get(oq) {
                        Some(TagValue::Str(text)) if restore => Some(text.clone()),
                        _ => None,
                    };
                    if let Some(original) = original {
                        record.base_qualities = original.bytes().map(|value| value - 33).collect();
                        record.tags.remove(oq);
                    }
                    if reverse {
                        htsjdk_bam::sequence::reverse_complement(&mut record.read_bases);
                        record.base_qualities.reverse();
                    }
                    if drop {
                        record.tags.remove(nm);
                    }
                    record.tags.forget_raw();
                    let look = group_and_qualities(&unplaced).unwrap();
                    let group = match record.tags.get(Tag::new(b"RG")) {
                        Some(TagValue::Str(id)) => Some(id.as_str()),
                        _ => None,
                    };
                    assert_eq!(look, (group, &record.base_qualities[..], length));
                    let record = BamRecord {
                        read_name: record.read_name,
                        flags: 0x4d,
                        reference_index: -1,
                        mate_reference_index: -1,
                        read_bases: record.read_bases,
                        base_qualities: record.base_qualities,
                        tags: record.tags,
                        ..BamRecord::default()
                    };
                    assert_eq!(
                        *unplaced,
                        record.encode().unwrap(),
                        "{length} {case} {tags:?}"
                    );
                }
            }
        }
        assert_eq!(kept, 668);
    }

    #[test]
    fn a_read_kept_as_its_bytes_is_written_as_them() {
        let mut lean = Lean::new(Fields {
            bases: false,
            tags: const { &[*b"RG"] },
        });
        let encoded = |bytes: &[u8]| BamRecord::decode(bytes).unwrap().unwrap().0.encode();
        let mut kept = 0;
        for tags in TAGS {
            let plain = read("r1", &[3 << 4], b"ACG", 30, tags);
            // The bin, the name's terminator, the half byte after the last base, a start of none.
            let bases = NAME + 3 + 4;
            for change in [None, Some(14), Some(NAME + 2), Some(bases + 1), Some(8)] {
                let mut bytes = plain.clone();
                match change {
                    Some(8) => bytes[8..12].fill(0xff),
                    Some(at) => bytes[at] ^= 1,
                    None => {}
                }
                if let Some(read) = AsRead::new(&bytes, &mut lean, unchanged) {
                    assert_eq!(encoded(&bytes).unwrap(), bytes, "{change:?} {tags:?}");
                    assert_eq!(*read.into_parts().unwrap(), *bytes);
                    kept += 1;
                } else if change.is_none() {
                    assert!(tags.contains(&b'q') || tags.contains(&b'H'), "{tags:?}");
                }
            }
        }
        assert_eq!(kept, 8);
    }

    #[test]
    fn a_place_is_the_record_s_own() {
        let every_operator: Vec<u32> = (0..9).map(|op| (op + 1) << 4 | op).collect();
        for cigar in [&[][..], &[3 << 4], &every_operator] {
            for change in [None, Some(18), Some(8)] {
                let mut bytes = read("r1", cigar, b"ACG", 30, b"NMC\x01");
                match change {
                    // Of no place, and unmapped where its mate is.
                    Some(8) => bytes[8..12].fill(0xff),
                    Some(at) => bytes[at] |= 4,
                    None => {}
                }
                let record = BamRecord::decode(&bytes).unwrap().unwrap().0;
                assert_eq!(
                    place(&bytes),
                    Some((
                        record.reference_index,
                        record.alignment_start,
                        record.alignment_end(),
                        record.read_unmapped()
                    )),
                    "{cigar:?} {change:?}"
                );
            }
        }
        let mut bytes = read("r1", &[3 << 4], b"ACG", 30, b"");
        bytes[NAME + 3] |= 0xf;
        assert_eq!(place(&bytes), None);
        bytes.truncate(NAME + 3);
        assert_eq!(place(&bytes), None);
    }

    #[test]
    fn tags_that_are_not_asked_for_are_not_read() {
        let mut lean = Lean::new(Fields {
            bases: false,
            tags: &[],
        });
        for tags in TAGS {
            let bytes = read("r1", &[3 << 4], b"ACG", 30, tags);
            let bare = BamRecord::decode(&read("r1", &[3 << 4], b"NNN", 30, b""));
            assert_eq!(**lean.decode(&bytes).unwrap(), bare.unwrap().unwrap().0);
        }
    }

    #[test]
    fn a_lean_record_is_the_record_without_what_was_not_asked_for() {
        let shapes: [(&str, &[u32], &[u8], u8); 4] = [
            ("r1", &[3 << 4], b"ACG", 30),
            ("another", &[2 << 4 | 4, 5 << 4], b"NACGTAC", 2),
            ("", &[], b"", 0),
            ("noqualities", &[4 << 4], b"ACGT", 0xff),
        ];
        for bases in [false, true] {
            const TAGS_KEPT: &[[u8; 2]] = &[*b"RG", *b"NM"];
            let mut lean = Lean::new(Fields {
                bases,
                tags: TAGS_KEPT,
            });
            // Held on to, a record is not decoded into again.
            let mut kept = Vec::new();
            // Twice: the tags of a record come back.
            for tags in TAGS.into_iter().chain(TAGS) {
                for (name, cigar, sequence, quality) in shapes {
                    let bytes = read(name, cigar, sequence, quality, tags);
                    let whole = BamRecord::decode(&bytes);
                    let Some(record) = lean.decode(&bytes) else {
                        assert!(tags.contains(&b'q') || tags.contains(&b'H'), "{tags:?}");
                        continue;
                    };
                    let mut whole = whole.unwrap().unwrap().0;
                    for name in [b"RG", b"NM", b"AS"] {
                        let expected = match name == b"AS" {
                            true => None,
                            false => whole.tags.find(Tag::new(name)),
                        };
                        assert_eq!(record.tags.find(Tag::new(name)), expected, "{tags:?}");
                    }
                    if !bases {
                        whole.read_bases.fill(b'N');
                    }
                    whole.tags = record.tags.clone();
                    assert_eq!(**record, whole, "{tags:?}");
                    if kept.len() < 3 {
                        kept.push((record.clone(), whole));
                    }
                }
            }
            for (record, whole) in &kept {
                assert_eq!(**record, *whole);
            }
        }
    }
}
