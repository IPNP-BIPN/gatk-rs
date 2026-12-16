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
use noodles::core::Position;
use noodles::sam::alignment::RecordBuf;

/// What the adapter reads from a record, in noodles' shapes: an absent reference, position or
/// mapping quality is `None`, not htsjdk's -1, 0 and 255. Implemented for htsjdk-bam's
/// [`BamRecord`], which gatk-rs holds today, and for noodles' [`RecordBuf`], which it will hold
/// (IPNP-BIPN/gatk-rs#1727, step 2c). `tests/noodles_convert.rs` checks that both give the same
/// answers on every golden BAM.
pub trait Record {
    fn flags(&self) -> u16;
    fn reference_sequence_id(&self) -> Option<usize>;
    /// 1-based.
    fn alignment_start(&self) -> Option<Position>;
    fn mapping_quality(&self) -> Option<u8>;
    fn mate_reference_sequence_id(&self) -> Option<usize>;
    fn mate_alignment_start(&self) -> Option<Position>;
    fn template_length(&self) -> i32;
    fn sequence_len(&self) -> usize;
    /// 0 when the qualities are absent (`*`, or 0xFF on disk).
    fn quality_scores_len(&self) -> usize;
    fn has_tag(&self, tag: [u8; 2]) -> bool;
}

/// A `&&BamRecord` from an iterator's closure reads as the record it points at.
impl<R: Record + ?Sized> Record for &R {
    fn flags(&self) -> u16 {
        (**self).flags()
    }
    fn reference_sequence_id(&self) -> Option<usize> {
        (**self).reference_sequence_id()
    }
    fn alignment_start(&self) -> Option<Position> {
        (**self).alignment_start()
    }
    fn mapping_quality(&self) -> Option<u8> {
        (**self).mapping_quality()
    }
    fn mate_reference_sequence_id(&self) -> Option<usize> {
        (**self).mate_reference_sequence_id()
    }
    fn mate_alignment_start(&self) -> Option<Position> {
        (**self).mate_alignment_start()
    }
    fn template_length(&self) -> i32 {
        (**self).template_length()
    }
    fn sequence_len(&self) -> usize {
        (**self).sequence_len()
    }
    fn quality_scores_len(&self) -> usize {
        (**self).quality_scores_len()
    }
    fn has_tag(&self, tag: [u8; 2]) -> bool {
        (**self).has_tag(tag)
    }
}

/// htsjdk's -1 (reference) and 0 (position) are the absent values; nothing below them is valid.
fn present_index(index: i32) -> Option<usize> {
    usize::try_from(index).ok()
}

fn present_position(position: i32) -> Option<Position> {
    usize::try_from(position).ok().and_then(Position::new)
}

impl Record for BamRecord {
    fn flags(&self) -> u16 {
        self.flags
    }
    fn reference_sequence_id(&self) -> Option<usize> {
        present_index(self.reference_index)
    }
    fn alignment_start(&self) -> Option<Position> {
        present_position(self.alignment_start)
    }
    fn mapping_quality(&self) -> Option<u8> {
        (self.mapping_quality != MAPPING_QUALITY_UNAVAILABLE).then_some(self.mapping_quality)
    }
    fn mate_reference_sequence_id(&self) -> Option<usize> {
        present_index(self.mate_reference_index)
    }
    fn mate_alignment_start(&self) -> Option<Position> {
        present_position(self.mate_alignment_start)
    }
    fn template_length(&self) -> i32 {
        self.inferred_insert_size
    }
    fn sequence_len(&self) -> usize {
        self.read_bases.len()
    }
    fn quality_scores_len(&self) -> usize {
        self.base_qualities.len()
    }
    fn has_tag(&self, tag: [u8; 2]) -> bool {
        // Asked of the block itself: iterating would parse every tag of every read.
        self.tags.contains(Tag::new(&tag))
    }
}

impl Record for RecordBuf {
    fn flags(&self) -> u16 {
        self.flags().bits()
    }
    fn reference_sequence_id(&self) -> Option<usize> {
        self.reference_sequence_id()
    }
    fn alignment_start(&self) -> Option<Position> {
        self.alignment_start()
    }
    fn mapping_quality(&self) -> Option<u8> {
        self.mapping_quality().map(u8::from)
    }
    fn mate_reference_sequence_id(&self) -> Option<usize> {
        self.mate_reference_sequence_id()
    }
    fn mate_alignment_start(&self) -> Option<Position> {
        self.mate_alignment_start()
    }
    fn template_length(&self) -> i32 {
        self.template_length()
    }
    fn sequence_len(&self) -> usize {
        self.sequence().len()
    }
    fn quality_scores_len(&self) -> usize {
        self.quality_scores().len()
    }
    fn has_tag(&self, tag: [u8; 2]) -> bool {
        self.data()
            .get(&noodles::sam::alignment::record::data::field::Tag::from(
                tag,
            ))
            .is_some()
    }
}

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
pub fn is_paired<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::READ_PAIRED != 0
}

/// `SAMRecordToGATKReadAdapter.isUnmapped`: the flag, an absent reference, or a zero start.
pub fn is_unmapped<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::READ_UNMAPPED != 0
        || read.reference_sequence_id().is_none()
        || read.alignment_start().is_none()
}

/// `SAMRecordToGATKReadAdapter.mateIsUnmapped`, same three criteria applied to the mate.
///
/// The Java asserts `isPaired()` first and throws otherwise; here that is the caller's job, and
/// every caller in this crate is a filter that has already tested pairing.
pub fn mate_is_unmapped<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::MATE_UNMAPPED != 0
        || read.mate_reference_sequence_id().is_none()
        || read.mate_alignment_start().is_none()
}

/// `isPaired() && firstOfPairFlag`, not the 0x40 flag alone.
pub fn is_first_of_pair<R: Record + ?Sized>(read: &R) -> bool {
    is_paired(read) && read.flags() & flags::FIRST_OF_PAIR != 0
}

/// `isPaired() && secondOfPairFlag`.
pub fn is_second_of_pair<R: Record + ?Sized>(read: &R) -> bool {
    is_paired(read) && read.flags() & flags::SECOND_OF_PAIR != 0
}

pub fn is_proper_pair<R: Record + ?Sized>(read: &R) -> bool {
    is_paired(read) && read.flags() & flags::PROPER_PAIR != 0
}

pub fn is_duplicate<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::DUPLICATE_READ != 0
}

pub fn is_secondary_alignment<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::NOT_PRIMARY_ALIGNMENT != 0
}

pub fn is_supplementary_alignment<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::SUPPLEMENTARY_ALIGNMENT != 0
}

pub fn fails_vendor_quality_check<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::READ_FAILS_VENDOR_QUALITY_CHECK != 0
}

pub fn is_reverse_strand<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::READ_REVERSE_STRAND != 0
}

pub fn mate_is_reverse_strand<R: Record + ?Sized>(read: &R) -> bool {
    read.flags() & flags::MATE_REVERSE_STRAND != 0
}

pub fn fragment_length<R: Record + ?Sized>(read: &R) -> i32 {
    read.template_length()
}

/// `GATKRead.getLength()`: the number of bases, which is what the record carries.
pub fn length<R: Record + ?Sized>(read: &R) -> usize {
    read.sequence_len()
}

/// `GATKRead.getBaseQualityCount()`.
///
/// htsjdk encodes "qualities absent" as a run of 0xFF of the read's length, and htsjdk-rs
/// represents that as an empty vector, so an absent quality array counts as zero here exactly
/// as `SAMRecord.getBaseQualities()` returns an empty array for it.
pub fn base_quality_count<R: Record + ?Sized>(read: &R) -> usize {
    read.quality_scores_len()
}

pub fn mapping_quality<R: Record + ?Sized>(read: &R) -> u8 {
    read.mapping_quality()
        .unwrap_or(MAPPING_QUALITY_UNAVAILABLE)
}

/// Whether the record carries an `RG` tag at all.
///
/// Presence is the whole semantics, and this was worth checking rather than assuming: an
/// earlier version of this comment claimed the reference resolves the tag against the header's
/// `@RG` lines and drops a read naming an undeclared group. It does not.
/// `SAMRecordToGATKReadAdapter.getReadGroup` returns the raw string attribute, so a read whose
/// `RG` is `rg_absent` passes `HasReadGroupReadFilter` on a header that has never heard of it.
/// The conformance corpus now carries exactly that record, and the reference keeps it.
pub fn has_read_group<R: Record + ?Sized>(read: &R) -> bool {
    read.has_tag(*b"RG")
}
