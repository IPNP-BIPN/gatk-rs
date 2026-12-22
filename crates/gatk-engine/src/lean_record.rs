//! A BAM record decoded for what will be done with it, where `BamRecord::decode` costs more than
//! the inflation: five allocations a read, its bases unpacked and its tags copied.
//!
//! It takes only what it can answer for exactly as `BamRecord::decode` does. Anything else, a damaged
//! record first of all, it gives back to it.

use std::rc::Rc;

use htsjdk_bam::bases::NIBBLE_TO_BASE;
use htsjdk_bam::bin;
use htsjdk_bam::cigar::{CigarElement, Op};
use htsjdk_bam::record::{BamRecord, READ_UNMAPPED_FLAG};
use htsjdk_bam::tag::Tags;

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

/// The length word of a record's bytes, which leaves itself out.
fn set_length(bytes: &mut [u8]) {
    let length = bytes.len() as i32 - 4;
    bytes[..4].copy_from_slice(&length.to_le_bytes());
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

/// The qualities of a record: a first of `0xFF` says that there are none, whatever follows it.
fn given(qualities: &[u8]) -> &[u8] {
    match qualities.first() {
        Some(0xff) => &[],
        _ => qualities,
    }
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
    use htsjdk_bam::tag::Tag;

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
