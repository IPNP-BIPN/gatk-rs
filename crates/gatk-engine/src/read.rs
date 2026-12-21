//! The `GATKRead` accessors, ported from `SAMRecordToGATKReadAdapter` (GATK 4.6.2.0).
//!
//! Every walker, filter and annotation sees a read through this adapter, and three of its
//! accessors are not the flag test they look like. `isUnmapped` is:
//!
//! ```java
//! samRecord.getReadUnmappedFlag()
//!     || samRecord.getReferenceName() == null
//!     || samRecord.getReferenceName().equals(SAMRecord.NO_ALIGNMENT_REFERENCE_NAME)
//!     || samRecord.getAlignmentStart() == SAMRecord.NO_ALIGNMENT_START
//! ```
//!
//! Three criteria, of which the 0x4 flag is one. A record with the flag clear, a reference index
//! of -1 and a start of 0 is mapped by the flag and unmapped by GATK. The same shape applies to
//! `mateIsUnmapped`, and `isFirstOfPair` is `isPaired() && firstOfPairFlag`, not the 0x40 flag on
//! its own.
//!
//! They live in one place because a second implementation of them is a second definition of what
//! a read *is*.

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::Tag;

/// The SAM flag bits, as `SAMFlag` defines them.
pub mod flags {
    pub const READ_PAIRED: u16 = 0x1;
    pub const PROPER_PAIR: u16 = 0x2;
    pub const READ_UNMAPPED: u16 = 0x4;
    pub const MATE_UNMAPPED: u16 = 0x8;
    pub const READ_REVERSE_STRAND: u16 = 0x10;
    pub const MATE_REVERSE_STRAND: u16 = 0x20;
    pub const FIRST_OF_PAIR: u16 = 0x40;
    pub const SECOND_OF_PAIR: u16 = 0x80;
    pub const NOT_PRIMARY_ALIGNMENT: u16 = 0x100;
    pub const READ_FAILS_VENDOR_QUALITY_CHECK: u16 = 0x200;
    pub const DUPLICATE_READ: u16 = 0x400;
    pub const SUPPLEMENTARY_ALIGNMENT: u16 = 0x800;
}

/// `SAMRecord.NO_ALIGNMENT_START`.
pub const NO_ALIGNMENT_START: i32 = 0;
/// The index htsjdk uses for `SAMRecord.NO_ALIGNMENT_REFERENCE_NAME` ("*").
pub const NO_ALIGNMENT_REFERENCE_INDEX: i32 = -1;
/// `QualityUtils.MAPPING_QUALITY_UNAVAILABLE`.
pub const MAPPING_QUALITY_UNAVAILABLE: u8 = 255;

/// The `GATKRead` accessors the filters are written against.
///
/// They live here rather than inside each filter because their definitions are where the
/// divergences hide: three of them are not the flag test they look like.
pub fn is_paired(read: &BamRecord) -> bool {
    read.flags & flags::READ_PAIRED != 0
}

/// `SAMRecordToGATKReadAdapter.isUnmapped`: the flag, an absent reference, or a zero start.
pub fn is_unmapped(read: &BamRecord) -> bool {
    read.flags & flags::READ_UNMAPPED != 0
        || read.reference_index == NO_ALIGNMENT_REFERENCE_INDEX
        || read.alignment_start == NO_ALIGNMENT_START
}

/// `SAMRecordToGATKReadAdapter.mateIsUnmapped`, same three criteria applied to the mate.
///
/// The Java asserts `isPaired()` first and throws otherwise; here that is the caller's job, and
/// every caller in this crate is a filter that has already tested pairing.
pub fn mate_is_unmapped(read: &BamRecord) -> bool {
    read.flags & flags::MATE_UNMAPPED != 0
        || read.mate_reference_index == NO_ALIGNMENT_REFERENCE_INDEX
        || read.mate_alignment_start == NO_ALIGNMENT_START
}

/// `isPaired() && firstOfPairFlag`, not the 0x40 flag alone.
pub fn is_first_of_pair(read: &BamRecord) -> bool {
    is_paired(read) && read.flags & flags::FIRST_OF_PAIR != 0
}

/// `isPaired() && secondOfPairFlag`.
pub fn is_second_of_pair(read: &BamRecord) -> bool {
    is_paired(read) && read.flags & flags::SECOND_OF_PAIR != 0
}

pub fn is_proper_pair(read: &BamRecord) -> bool {
    is_paired(read) && read.flags & flags::PROPER_PAIR != 0
}

pub fn is_duplicate(read: &BamRecord) -> bool {
    read.flags & flags::DUPLICATE_READ != 0
}

pub fn is_secondary_alignment(read: &BamRecord) -> bool {
    read.flags & flags::NOT_PRIMARY_ALIGNMENT != 0
}

pub fn is_supplementary_alignment(read: &BamRecord) -> bool {
    read.flags & flags::SUPPLEMENTARY_ALIGNMENT != 0
}

pub fn fails_vendor_quality_check(read: &BamRecord) -> bool {
    read.flags & flags::READ_FAILS_VENDOR_QUALITY_CHECK != 0
}

pub fn is_reverse_strand(read: &BamRecord) -> bool {
    read.flags & flags::READ_REVERSE_STRAND != 0
}

pub fn mate_is_reverse_strand(read: &BamRecord) -> bool {
    read.flags & flags::MATE_REVERSE_STRAND != 0
}

pub fn fragment_length(read: &BamRecord) -> i32 {
    read.inferred_insert_size
}

/// `GATKRead.getLength()`: the number of bases, which is what the record carries.
pub fn length(read: &BamRecord) -> usize {
    read.read_bases.len()
}

/// `GATKRead.getBaseQualityCount()`.
///
/// htsjdk encodes "qualities absent" as a run of 0xFF of the read's length, and htsjdk-rs
/// represents that as an empty vector, so an absent quality array counts as zero here exactly
/// as `SAMRecord.getBaseQualities()` returns an empty array for it.
pub fn base_quality_count(read: &BamRecord) -> usize {
    read.base_qualities.len()
}

pub fn mapping_quality(read: &BamRecord) -> u8 {
    read.mapping_quality
}

/// Whether the record carries an `RG` tag at all.
///
/// Presence is the whole semantics, and this was worth checking rather than assuming: an
/// earlier version of this comment claimed the reference resolves the tag against the header's
/// `@RG` lines and drops a read naming an undeclared group. It does not.
/// `SAMRecordToGATKReadAdapter.getReadGroup` returns the raw string attribute, so a read whose
/// `RG` is `rg_absent` passes `HasReadGroupReadFilter` on a header that has never heard of it.
/// The conformance corpus now carries exactly that record, and the reference keeps it.
pub fn has_read_group(read: &BamRecord) -> bool {
    // Asked of the block itself: iterating would parse every tag of every read.
    read.tags.contains(Tag::new(b"RG"))
}

/// Puts the tags of a read that still holds them as its aligner wrote them in htsjdk's order, for
/// a caller about to change one of them.
///
/// A change makes `SAMRecord` write every tag from its list, which is in the order of the names.
/// The list costs an allocation a tag; the block sorted as it lies gives the same bytes for none.
/// What only the list can answer for, a name twice or an `H`, is left to it.
pub fn order_tags(read: &mut BamRecord) {
    // Past this many, the record is encoded with its cigar in a tag it does not have.
    if !read.tags.holds_raw() || read.cigar.elements.len() > usize::from(u16::MAX) {
        return;
    }
    let mut encoded = Vec::with_capacity(512);
    if read.encode_into(&mut encoded).is_err() {
        return;
    }
    // The tags are what is left of the record.
    let tags = 36
        + usize::from(encoded[12])
        + 4 * read.cigar.elements.len()
        + read.read_bases.len().div_ceil(2)
        + read.read_bases.len();
    let Some(ordered) = ordered_tags(&encoded[tags..]) else {
        return;
    };
    // `Tags` reads a block lazily only as part of a record: the shortest there is, with no name,
    // no cigar and no bases.
    let mut shell = Vec::with_capacity(37 + ordered.len());
    shell.extend_from_slice(&(33 + ordered.len() as i32).to_le_bytes());
    shell.extend_from_slice(&[0; 33]);
    shell[12] = 1;
    shell.extend_from_slice(&ordered);
    if let Ok(Some((shell, _))) = BamRecord::decode(&shell) {
        read.tags = shell.tags;
    }
}

/// A BAM record's tags sorted by name, or `None` where a name comes twice or a type is not one
/// whose width is known here.
fn ordered_tags(block: &[u8]) -> Option<Vec<u8>> {
    let mut tags: Vec<(Tag, &[u8])> = Vec::with_capacity(16);
    let mut rest = block;
    while !rest.is_empty() {
        let width = match *rest.get(2)? {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' => rest[3..].iter().position(|&byte| byte == 0)? + 1,
            b'B' => {
                let element = match *rest.get(3)? {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return None,
                };
                let count = u32::from_le_bytes(rest.get(4..8)?.try_into().ok()?);
                5 + element * count as usize
            }
            _ => return None,
        };
        let (tag, after) = rest.split_at_checked(3 + width)?;
        tags.push((Tag::new(&[tag[0], tag[1]]), tag));
        rest = after;
    }
    tags.sort_unstable_by_key(|(name, _)| *name);
    if tags.windows(2).any(|pair| pair[0].0 == pair[1].0) {
        return None;
    }
    Some(
        tags.iter()
            .flat_map(|(_, tag)| tag.iter().copied())
            .collect(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::tag::TagValue;

    /// A record of one name, a cigar, three bases and these tags, as a file holds it.
    fn read(tags: &[u8]) -> BamRecord {
        let mut bytes = BamRecord {
            read_name: "r1".into(),
            cigar: htsjdk_bam::cigar::Cigar::decode(&[3 << 4]).unwrap(),
            read_bases: b"ACG".to_vec(),
            base_qualities: vec![30; 3],
            ..BamRecord::default()
        }
        .encode()
        .unwrap();
        bytes.extend_from_slice(tags);
        let length = bytes.len() as i32 - 4;
        bytes[..4].copy_from_slice(&length.to_le_bytes());
        BamRecord::decode(&bytes).unwrap().unwrap().0
    }

    #[test]
    fn ordered_tags_write_what_the_list_writes_after_a_change() {
        let blocks: [&[u8]; 8] = [
            b"",
            b"NMC\x01MDZ101\0ASC\x65RGZg1\0",
            // An integer wider than it need be, and arrays of both kinds.
            b"XSi\x05\0\0\0NMC\x01BCBs\x02\0\0\0\x01\0\x02\0ZZf\0\0\x80?AABf\x01\0\0\0\0\0\x80?",
            // One name twice, a hexadecimal value: for the list.
            b"NMC\x01ASC\x02NMC\x03",
            b"XXH1F\0ASC\x02",
            // In order already, and holding the tag that goes.
            b"ASC\x02DTZLB\0",
            b"RGZg1\0DTZLB\0ASC\x02",
            b"YTACXTZ\0",
        ];
        for block in blocks {
            for change in [None, Some("SQ")] {
                let changed = |mut read: BamRecord| {
                    read.tags.remove(Tag::new(b"DT"));
                    if let Some(kind) = change {
                        read.tags
                            .insert(Tag::new(b"DT"), TagValue::Str(kind.into()));
                    }
                    read
                };
                let mut ordered = read(block);
                order_tags(&mut ordered);
                let (ordered, listed) = (changed(ordered), changed(read(block)));
                assert_eq!(
                    ordered.encode().unwrap(),
                    listed.encode().unwrap(),
                    "{block:?}"
                );
                assert_eq!(ordered, listed, "{block:?}");
            }
        }
    }
}
