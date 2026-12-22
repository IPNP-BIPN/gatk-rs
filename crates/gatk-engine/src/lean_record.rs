//! A BAM record decoded for what will be done with it, where `BamRecord::decode` costs more than
//! the inflation: five allocations a read, its bases unpacked and its tags copied.
//!
//! Both ways take only what they can answer for exactly as `BamRecord::decode` does. For anything
//! else, a damaged record first of all, they give the record back to it.

use std::borrow::Borrow;
use std::ffi::CStr;
use std::rc::Rc;

use htsjdk_bam::bases::NIBBLE_TO_BASE;
use htsjdk_bam::bin;
use htsjdk_bam::cigar::{CigarElement, Op};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{write_tag, Tag, TagValue};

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
        b'Z' => CStr::from_bytes_until_nul(&block[3..]).ok()?.count_bytes() + 1,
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

    /// The tags but `dropped` behind the `fields` of a record, as the list writes them once one has
    /// been set or dropped: each integer in its smallest type.
    fn write(&self, fields: &[u8], dropped: Option<Tag>, out: &mut Vec<u8>) -> Option<()> {
        out.clear();
        out.extend_from_slice(fields);
        for (name, tag) in &self.tags[..self.count] {
            if dropped == Some(*name) {
                continue;
            }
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
    listed.write(&bytes[..bytes.len() - tags.len()], None, out)?;
    Some(out)
}

/// What a reader of [`Lean`] records looks at beyond the fields every one has: the name, the
/// flags, the places, the cigar and the qualities.
#[derive(Clone, Copy)]
pub struct Fields {
    /// Whether the bases are decoded. If not there are as many, each an `N`.
    pub bases: bool,
    /// The tags kept. The record holds no other.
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
}

impl Lean {
    pub fn new(fields: Fields) -> Self {
        Lean {
            fields,
            record: Rc::default(),
            held: Vec::new(),
            wanted: Vec::new(),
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
        let mut rest = tags;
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
            set_length(&mut self.wanted);
            record.tags = BamRecord::decode(&self.wanted).ok()??.0.tags;
            std::mem::swap(&mut self.held, &mut self.wanted);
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
        // All 0xFF is how a file spells no qualities.
        if qualities.iter().any(|&quality| quality != 0xff) {
            record.base_qualities.extend_from_slice(qualities);
        }
        Some(&self.record)
    }
}

/// A read for a caller that writes it as it is: the bytes it was read from where
/// `BamRecord::encode` would give them back, else the whole record.
pub struct AsRead {
    record: Rc<BamRecord>,
    bytes: Option<Box<[u8]>>,
}

impl AsRead {
    /// `None` where `lean` gives none, or what it gives would not be written as these bytes.
    pub(crate) fn new(bytes: &[u8], lean: &mut Lean) -> Option<Self> {
        let record = lean.decode(bytes)?;
        written_alike(bytes, record).then(|| AsRead {
            record: record.clone(),
            bytes: Some(bytes.into()),
        })
    }

    /// [`Self::new`] for a read that is written without `dropped`, whether it has one or not.
    pub(crate) fn without(
        dropped: Tag,
        bytes: &[u8],
        lean: &mut Lean,
        out: &mut Vec<u8>,
    ) -> Option<Self> {
        let record = lean.decode(bytes)?;
        let tags = sections(bytes)?.tags;
        let fields = &bytes[..bytes.len() - tags.len()];
        Listed::new(tags)?.write(fields, Some(dropped), out)?;
        written_alike(bytes, record).then(|| AsRead {
            record: record.clone(),
            bytes: Some(out.as_slice().into()),
        })
    }

    /// Gives a read of [`Self::without`] these flags, and the tag it was left without this value
    /// if any. What the read is looked at as keeps the flags it came with.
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
            tags: &[],
        });
        let dt = Tag::new(b"DT");
        let mut out = Vec::new();
        let mut kept = 0;
        for tags in TAGS {
            let bytes = read("r1", &[3 << 4], b"ACG", 30, tags);
            let Some(mut read) = AsRead::without(dt, &bytes, &mut lean, &mut out) else {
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

    #[test]
    fn a_read_kept_as_its_bytes_is_written_as_them() {
        let mut lean = Lean::new(Fields {
            bases: false,
            tags: &[],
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
                if let Some(read) = AsRead::new(&bytes, &mut lean) {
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
            for tags in TAGS {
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
