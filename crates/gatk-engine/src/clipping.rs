//! Ported from `org.broadinstitute.hellbender.utils.clipping.ClippingOp`, `ClippingRepresentation`
//! and `ReadClipper` (GATK 4.6.2.0).
//!
//! Clipping rewrites the read itself: its bases, its qualities, its cigar, its alignment start and,
//! for a flow read group, some of its tags. Everything downstream reads the clipped read, so a
//! wrong clip is not a wrong number, it is a different read.
//!
//! Three things here are decisions rather than mechanics:
//!
//!  * a hard clip that would remove every base returns an **empty read**, which is unmapped with a
//!    mapping quality of zero and no attributes except its read group. It is not a read of length
//!    zero at the old position;
//!  * a soft clip cannot take the whole read. `applySoftClipBases` caps the clip two bases short
//!    (GATK issue #2022), and the cap uses the *capped* stop for the cigar and the **uncapped**
//!    stop for the alignment-start shift;
//!  * reverting soft clips can move a read's start before the contig, which SAM cannot represent.
//!    The reference sets the position to 1, hard-clips the overhang away, and sets it to 1 again,
//!    because the first assignment is what makes the read's cached length right for the clip.

use std::borrow::Cow;

use htsjdk_bam::cigar::{Cigar, Op};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use crate::cigar_builder::CigarError;
use crate::cigar_utils::{
    alignment_start_shift, clip_cigar, count_ref_bases_and_clips, revert_soft_clips,
};
use crate::read;
use crate::read_utils;

/// `ClippingRepresentation`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClippingRepresentation {
    /// Clipped bases become N.
    WriteNs,
    /// Clipped bases get a quality of zero.
    WriteQ0s,
    /// Both.
    WriteNsQ0s,
    SoftclipBases,
    HardclipBases,
    RevertSoftclippedBases,
}

/// What the reference throws rather than returning a read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ClipError {
    /// A cigar the builder refuses; see [`CigarError`].
    Cigar(CigarError),
    /// The clippers' own refusals, and the JVM's on an index past an array.
    Refused {
        class: &'static str,
        message: String,
    },
}

const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";

impl ClipError {
    fn refused(class: &'static str, message: impl Into<String>) -> Self {
        ClipError::Refused {
            class,
            message: message.into(),
        }
    }

    fn out_of_bounds(message: String) -> Self {
        Self::refused("java.lang.ArrayIndexOutOfBoundsException", message)
    }

    /// The Java class the reference throws.
    pub fn java_class(&self) -> &'static str {
        match self {
            ClipError::Cigar(error) => error.java_class(),
            ClipError::Refused { class, .. } => class,
        }
    }

    pub fn message(&self) -> String {
        match self {
            ClipError::Cigar(error) => error.message().to_string(),
            ClipError::Refused { message, .. } => message.clone(),
        }
    }
}

impl From<CigarError> for ClipError {
    fn from(error: CigarError) -> Self {
        ClipError::Cigar(error)
    }
}

/// `System.arraycopy(source, start, new byte[length], 0, length)` with its own refusal.
fn array_copy(source: &[u8], start: usize, length: usize) -> Result<Vec<u8>, ClipError> {
    source
        .get(start..start + length)
        .map(<[u8]>::to_vec)
        .ok_or_else(|| past_the_end(source, start + length))
}

/// `System.arraycopy`'s refusal of a copy that ends at `end`, past `source`'s own end.
fn past_the_end(source: &[u8], end: usize) -> ClipError {
    ClipError::out_of_bounds(format!(
        "arraycopy: last source index {end} out of bounds for byte[{}]",
        source.len()
    ))
}

/// `FlowBasedRead.HARD_CLIPPED_TAGS`: the per-base tags a hard clip trims with the read.
const HARD_CLIPPED_TAGS: [&[u8; 2]; 7] = [b"tp", b"kr", b"ti", b"kh", b"kf", b"kd", b"t0"];

/// `ReadUtils.emptyRead`.
///
/// Unmapped, mapping quality zero, no cigar, no bases, no qualities, and **no attributes except
/// the read group**, which is copied back after the rest are cleared.
pub fn empty_read(record: &BamRecord) -> BamRecord {
    let read_group = record
        .tags
        .iter()
        .find(|(tag, _)| tag.name() == *b"RG")
        .map(|(tag, value)| (*tag, value.clone()));
    let mut empty = record.clone();
    empty.flags |= read::flags::READ_UNMAPPED;
    empty.mapping_quality = 0;
    empty.cigar = Cigar::default();
    empty.read_bases.clear();
    empty.base_qualities.clear();
    empty.tags = htsjdk_bam::tag::Tags::new();
    if let Some((tag, value)) = read_group {
        empty.tags.insert(tag, value);
    }
    empty
}

/// `SAMRecordToGATKReadAdapter.hardClipAttributes`.
///
/// Applies **only** to reads in a read group that declares a flow order, and only to a fixed
/// whitelist of tags whose length matches the original read's. Everything else is left alone, so a
/// hard clip on an ordinary read touches no tag at all.
fn hard_clip_attributes(
    record: &mut BamRecord,
    header: Option<&SamHeader>,
    new_start: usize,
    new_length: usize,
    original_length: usize,
) {
    let Some(header) = header else { return };
    let has_flow_order = crate::read_group::flow_order(record, header).is_some();
    if !has_flow_order {
        return;
    }
    for name in HARD_CLIPPED_TAGS {
        let tag = htsjdk_bam::Tag::new(name);
        let Some(value) = record.tags.get(tag).cloned() else {
            continue;
        };
        let clipped = match value {
            htsjdk_bam::tag::TagValue::ByteArray { values, unsigned } => {
                if values.len() != original_length {
                    continue;
                }
                htsjdk_bam::tag::TagValue::ByteArray {
                    values: values[new_start..new_start + new_length].to_vec(),
                    unsigned,
                }
            }
            htsjdk_bam::tag::TagValue::Str(text) => {
                if text.len() != original_length {
                    continue;
                }
                htsjdk_bam::tag::TagValue::Str(text[new_start..new_start + new_length].to_string())
            }
            // Any other type is left alone: the reference skips a value that is neither an array
            // nor a string.
            _ => continue,
        };
        record.tags.insert(tag, clipped);
    }
}

/// `ClippingOp`: a half-open-looking but **inclusive** span of read offsets.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ClippingOp {
    pub start: i32,
    pub stop: i32,
}

impl ClippingOp {
    /// `ClippingOp.apply`.
    pub fn apply(
        &self,
        algorithm: ClippingRepresentation,
        record: &BamRecord,
        header: Option<&SamHeader>,
    ) -> Result<BamRecord, ClipError> {
        match algorithm {
            ClippingRepresentation::WriteNs => {
                let mut copy = record.clone();
                self.write_ns(&mut copy);
                Ok(copy)
            }
            ClippingRepresentation::WriteQ0s => {
                let mut copy = record.clone();
                self.write_q0s(&mut copy);
                Ok(copy)
            }
            ClippingRepresentation::WriteNsQ0s => {
                let mut copy = record.clone();
                self.write_ns(&mut copy);
                self.write_q0s(&mut copy);
                Ok(copy)
            }
            ClippingRepresentation::HardclipBases => {
                hard_clip_bases(record, self.start, self.stop, header)
            }
            ClippingRepresentation::SoftclipBases => self.soft_clip_bases(record.clone()),
            ClippingRepresentation::RevertSoftclippedBases => {
                revert_softclipped_bases(record, header)
            }
        }
    }

    /// [`ClippingOp::apply`] to a read the caller hands over, which a hard or a soft clip cuts in
    /// place.
    pub fn apply_owned(
        &self,
        algorithm: ClippingRepresentation,
        record: BamRecord,
        header: Option<&SamHeader>,
    ) -> Result<BamRecord, ClipError> {
        match algorithm {
            ClippingRepresentation::HardclipBases => {
                hard_clip_bases_owned(record, self.start, self.stop, header)
            }
            ClippingRepresentation::SoftclipBases => self.soft_clip_bases(record),
            _ => self.apply(algorithm, &record, header),
        }
    }

    /// `overwriteFromStartToStop`, which stops at the array's end rather than failing.
    fn overwrite(&self, values: &mut [u8], new_value: u8) {
        let start = self.start as usize;
        let stop = (self.stop as usize + 1).min(values.len());
        if start < stop {
            values[start..stop].fill(new_value);
        }
    }

    fn write_ns(&self, record: &mut BamRecord) {
        // Nucleotide.N.encodeAsByte() is upper-case N.
        let mut bases = record.read_bases.clone();
        self.overwrite(&mut bases, b'N');
        record.read_bases = bases;
        // `setBases` leaves htsjdk's record stale even when no base changed, so its tags are
        // written again from the sorted list rather than from the bytes read.
        record.tags.forget_raw();
    }

    fn write_q0s(&self, record: &mut BamRecord) {
        let mut quals = record.base_qualities.clone();
        self.overwrite(&mut quals, 0);
        read::set_base_qualities(record, quals);
        // `setBaseQualities`, stale whatever it set, as `setBases` in `write_ns`.
        record.tags.forget_raw();
    }

    /// `applySoftClipBases`.
    fn soft_clip_bases(&self, mut record: BamRecord) -> Result<BamRecord, ClipError> {
        if read::is_unmapped(&record) {
            return Err(ClipError::refused(
                "java.lang.IllegalArgumentException",
                "Read Clipper cannot soft clip unmapped reads",
            ));
        }
        let length = record.read_bases.len() as i32;
        // GATK issue #2022: a read cannot be entirely soft-clipped.
        if length <= 2 {
            return Ok(record);
        }
        let my_stop = self.stop.min(self.start + length - 2);
        if !(self.start <= 0 || my_stop == length - 1) {
            return Err(ClipError::refused(
                "java.lang.IllegalStateException",
                format!(
                    "Cannot apply soft clipping operator to the middle of a read: {} to be clipped at {}-{my_stop}",
                    record.read_name, self.start
                ),
            ));
        }
        let cigar = clip_cigar(&record.cigar, self.start, my_stop + 1, Op::S)?;
        // The shift uses the *uncapped* stop while the cigar used the capped one. That asymmetry
        // is the reference's, and it only shows on a read the cap actually changed.
        let shift = if self.start == 0 {
            alignment_start_shift(&record.cigar, self.stop + 1)
        } else {
            0
        };
        record.alignment_start = read_utils::start(&record) + shift;
        record.cigar = cigar;
        Ok(record)
    }
}

/// `ClippingOp.applyHardClipBases`.
pub fn hard_clip_bases(
    record: &BamRecord,
    start: i32,
    stop: i32,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    let original_length = record.read_bases.len();
    let new_length = original_length as i32 - (stop - start + 1);
    // A hard clip that removes everything is an empty read, not a zero-length one: the difference
    // is the mapping quality, the flags and the attributes.
    if new_length == 0 {
        return Ok(empty_read(record));
    }
    let new_cigar = if read::is_unmapped(record) {
        Cigar::default()
    } else {
        clip_cigar(&record.cigar, start, stop + 1, Op::H)?
    };
    let copy_start = if start == 0 { (stop + 1) as usize } else { 0 };
    let new_length = new_length as usize;

    // Everything but the bases, the qualities and the cigar, which are replaced below: copying
    // them only to drop them was most of a clip.
    let mut clipped = BamRecord {
        read_name: record.read_name.clone(),
        flags: record.flags,
        reference_index: record.reference_index,
        alignment_start: record.alignment_start,
        mapping_quality: record.mapping_quality,
        cigar: Cigar::default(),
        mate_reference_index: record.mate_reference_index,
        mate_alignment_start: record.mate_alignment_start,
        inferred_insert_size: record.inferred_insert_size,
        read_bases: Vec::new(),
        base_qualities: Vec::new(),
        tags: record.tags.clone(),
    };
    hard_clip_attributes(
        &mut clipped,
        header,
        copy_start,
        new_length,
        original_length,
    );
    // `System.arraycopy` from the read's bases and qualities. A read whose qualities are absent
    // has an empty array, and the copy then runs past its end: the reference raises
    // ArrayIndexOutOfBoundsException rather than producing a read with no qualities. Measured on
    // the corpus record that carries no qualities, which this port first got wrong by treating
    // absent qualities as a special case worth surviving.
    clipped.read_bases = array_copy(&record.read_bases, copy_start, new_length)?;
    let kept = array_copy(&record.base_qualities, copy_start, new_length)?;
    read::set_base_qualities(&mut clipped, kept);
    // `hasBaseIndelQualities`: either tag present, and then BOTH are written back clipped, the
    // absent one from its Q45 default. Mutect2's overlapping-mate correction is what usually
    // writes them, and a region's clip then has to keep them aligned with the bases.
    let insertion = htsjdk_bam::Tag::new(&read_utils::BQSR_BASE_INSERTION_QUALITIES);
    let deletion = htsjdk_bam::Tag::new(&read_utils::BQSR_BASE_DELETION_QUALITIES);
    if record.tags.contains(insertion) || record.tags.contains(deletion) {
        for (tag, quals) in [
            (insertion, read_utils::base_insertion_qualities(record)),
            (deletion, read_utils::base_deletion_qualities(record)),
        ] {
            let text: String = array_copy(&quals, copy_start, new_length)?
                .iter()
                .map(|&q| (q + 33) as char)
                .collect();
            clipped
                .tags
                .insert(tag, htsjdk_bam::tag::TagValue::Str(text));
        }
    }
    clipped.cigar = new_cigar;
    if start == 0 && !read::is_unmapped(record) {
        clipped.alignment_start =
            read_utils::start(record) + alignment_start_shift(&record.cigar, stop + 1);
    }
    Ok(clipped)
}

/// [`hard_clip_bases`] of a read the caller hands over: cut in place, its name and tags kept
/// rather than copied.
pub fn hard_clip_bases_owned(
    mut record: BamRecord,
    start: i32,
    stop: i32,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    let original_length = record.read_bases.len();
    let new_length = original_length as i32 - (stop - start + 1);
    if new_length == 0 {
        return Ok(empty_read(&record));
    }
    let unmapped = read::is_unmapped(&record);
    let new_cigar = if unmapped {
        Cigar::default()
    } else {
        clip_cigar(&record.cigar, start, stop + 1, Op::H)?
    };
    let copy_start = if start == 0 { (stop + 1) as usize } else { 0 };
    let new_length = new_length as usize;
    let new_start = (start == 0 && !unmapped)
        .then(|| read_utils::start(&record) + alignment_start_shift(&record.cigar, stop + 1));
    hard_clip_attributes(&mut record, header, copy_start, new_length, original_length);
    let end = copy_start + new_length;
    for values in [&record.read_bases, &record.base_qualities] {
        if values.len() < end {
            return Err(past_the_end(values, end));
        }
    }
    // The indel qualities are read before the bases are cut, as the copy reads them from the
    // original; `hard_clip_attributes` touches neither tag.
    let insertion = htsjdk_bam::Tag::new(&read_utils::BQSR_BASE_INSERTION_QUALITIES);
    let deletion = htsjdk_bam::Tag::new(&read_utils::BQSR_BASE_DELETION_QUALITIES);
    let indel = (record.tags.contains(insertion) || record.tags.contains(deletion)).then(|| {
        [
            (insertion, read_utils::base_insertion_qualities(&record)),
            (deletion, read_utils::base_deletion_qualities(&record)),
        ]
    });
    record.read_bases.truncate(end);
    record.read_bases.drain(..copy_start);
    let mut kept = std::mem::take(&mut record.base_qualities);
    kept.truncate(end);
    kept.drain(..copy_start);
    read::set_base_qualities(&mut record, kept);
    if let Some(indel) = indel {
        for (tag, quals) in indel {
            if quals.len() < end {
                return Err(past_the_end(&quals, end));
            }
            let text: String = quals[copy_start..end]
                .iter()
                .map(|&q| (q + 33) as char)
                .collect();
            record
                .tags
                .insert(tag, htsjdk_bam::tag::TagValue::Str(text));
        }
    }
    record.cigar = new_cigar;
    if let Some(new_start) = new_start {
        record.alignment_start = new_start;
    }
    Ok(record)
}

/// `ClippingOp.applyRevertSoftClippedBases`.
pub fn revert_softclipped_bases(
    record: &BamRecord,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    let elements = &record.cigar.elements;
    let clipped_at_an_end = elements
        .first()
        .is_some_and(|e| matches!(e.op, Op::S | Op::H))
        || elements
            .last()
            .is_some_and(|e| matches!(e.op, Op::S | Op::H));
    if elements.is_empty() || !clipped_at_an_end {
        return Ok(record.clone());
    }
    let mut unclipped = record.clone();
    unclipped.cigar = revert_soft_clips(&record.cigar)?;
    let new_start = read_utils::soft_start(record);
    if new_start <= 0 {
        // The unclipped read would start before the contig, which SAM cannot hold: the reference
        // sets the position to 1, hard-clips the overhang, and sets it to 1 again, because the
        // first assignment is what makes the read's length right for the clip.
        unclipped.alignment_start = 1;
        let mut unclipped = hard_clip_bases(&unclipped, 0, -new_start, header)?;
        if !read::is_unmapped(&unclipped) {
            unclipped.alignment_start = 1;
        }
        Ok(unclipped)
    } else {
        unclipped.alignment_start = new_start;
        Ok(unclipped)
    }
}

/// `ReadClipper`: a read plus the clips to apply to it.
pub struct ReadClipper<'a> {
    // Borrowed: the first op applied makes the one copy a clip needs.
    read: &'a BamRecord,
    header: Option<&'a SamHeader>,
    ops: Vec<ClippingOp>,
}

impl<'a> ReadClipper<'a> {
    pub fn new(read: &'a BamRecord, header: Option<&'a SamHeader>) -> ReadClipper<'a> {
        ReadClipper {
            read,
            header,
            ops: Vec::new(),
        }
    }

    pub fn add_op(&mut self, op: ClippingOp) {
        self.ops.push(op);
    }

    /// `ReadClipper.clipRead`.
    ///
    /// An op whose start is past the current read is skipped entirely, and one whose stop is past
    /// it is shortened: the read shrinks as ops are applied, so the second op of a pair is
    /// interpreted against a read the first one already cut.
    pub fn clip_read(&mut self, algorithm: ClippingRepresentation) -> Result<BamRecord, ClipError> {
        self.clip_read_cow(algorithm).map(Cow::into_owned)
    }

    /// [`ReadClipper::clip_read`], borrowing the read back when no op touched it.
    pub fn clip_read_cow(
        &mut self,
        algorithm: ClippingRepresentation,
    ) -> Result<Cow<'a, BamRecord>, ClipError> {
        if self.ops.is_empty() {
            return Ok(Cow::Borrowed(self.read));
        }
        let mut clipped = Cow::Borrowed(self.read);
        for op in &self.ops {
            let read_length = clipped.read_bases.len() as i32;
            if op.start < read_length {
                let fixed = if op.stop >= read_length {
                    ClippingOp {
                        start: op.start,
                        stop: read_length - 1,
                    }
                } else {
                    *op
                };
                clipped = Cow::Owned(fixed.apply(algorithm, &clipped, self.header)?);
            }
        }
        self.ops.clear();
        if clipped.read_bases.is_empty() {
            return Ok(Cow::Owned(empty_read(&clipped)));
        }
        Ok(clipped)
    }

    /// `ReadClipper.clipByReferenceCoordinates`: exactly one of the two bounds is `< 0`.
    pub fn clip_by_reference_coordinates(
        &mut self,
        ref_start: i32,
        ref_stop: i32,
        algorithm: ClippingRepresentation,
    ) -> Result<BamRecord, ClipError> {
        match reference_clip_op(self.read, ref_start, ref_stop, algorithm)? {
            None => Ok(self.read.clone()),
            Some(op) => {
                self.add_op(op);
                self.clip_read(algorithm)
            }
        }
    }
}

/// The op `clipByReferenceCoordinates` adds for a read, or `None` where it hands the read back
/// unchanged.
fn reference_clip_op(
    read: &BamRecord,
    ref_start: i32,
    ref_stop: i32,
    algorithm: ClippingRepresentation,
) -> Result<Option<ClippingOp>, ClipError> {
    if read.read_bases.is_empty() {
        return Ok(None);
    }
    if algorithm == ClippingRepresentation::SoftclipBases && read::is_unmapped(read) {
        return Err(ClipError::refused(
            GATK_EXCEPTION,
            format!(
                "Cannot soft-clip read {} UNMAPPED by reference coordinates because it is unmapped",
                read.read_name
            ),
        ));
    }
    let (start, stop) = if ref_start < 0 {
        if ref_stop < 0 {
            return Err(ClipError::refused(
                GATK_EXCEPTION,
                format!(
                    "Only one of refStart or refStop must be < 0, not both ({ref_start}, {ref_stop})"
                ),
            ));
        }
        let (index, operator) = read_utils::read_index_for_read(read, ref_stop);
        // A reference coordinate inside a deletion returns the position *after* it, and the
        // stop here is inclusive, so it is decremented: the deletion is left unclipped rather
        // than one base too much being taken.
        let stop = index
            - if operator.is_some_and(|op| op.consumes_read_bases()) {
                0
            } else {
                1
            };
        (0, stop)
    } else {
        if ref_stop >= 0 {
            return Err(ClipError::refused(
                GATK_EXCEPTION,
                format!("Either refStart or refStop must be < 0 ({ref_start}, {ref_stop})"),
            ));
        }
        let (index, _) = read_utils::read_index_for_read(read, ref_start);
        (index, read.read_bases.len() as i32 - 1)
    };

    if start == read_utils::READ_INDEX_NOT_FOUND || stop == read_utils::READ_INDEX_NOT_FOUND {
        return Ok(None);
    }
    if start < 0 || stop > read.read_bases.len() as i32 - 1 {
        return Err(ClipError::refused(
            GATK_EXCEPTION,
            "Trying to clip before the start or after the end of a read",
        ));
    }
    if start > stop {
        // shortcut: GATK follows the name with the read's span, which needs the header here.
        return Err(ClipError::refused(
            GATK_EXCEPTION,
            format!(
                "START ({start}) > ({stop}) STOP -- this should never happen, please check read: {} (CIGAR: {})",
                read.read_name,
                read.cigar.to_text()
            ),
        ));
    }
    if start > 0 && stop < read.read_bases.len() as i32 - 1 {
        // Clipping the middle of a read is refused, whatever the representation.
        return Err(ClipError::refused(
            GATK_EXCEPTION,
            format!(
                "Trying to clip the middle of the read: start {start}, stop {stop}, cigar: {}",
                read.cigar.to_text()
            ),
        ));
    }
    Ok(Some(ClippingOp { start, stop }))
}

/// [`ReadClipper::clip_read`] of a read the caller hands over, for one op: in place for a hard or a
/// soft clip.
fn clip_read_owned(
    read: BamRecord,
    header: Option<&SamHeader>,
    op: ClippingOp,
    algorithm: ClippingRepresentation,
) -> Result<BamRecord, ClipError> {
    let read_length = read.read_bases.len() as i32;
    let clipped = if op.start < read_length {
        ClippingOp {
            start: op.start,
            stop: op.stop.min(read_length - 1),
        }
        .apply_owned(algorithm, read, header)?
    } else {
        read
    };
    if clipped.read_bases.is_empty() {
        return Ok(empty_read(&clipped));
    }
    Ok(clipped)
}

/// `clipByReferenceCoordinates` of a read the caller hands over.
fn clip_by_reference_coordinates_owned(
    read: BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
    ref_stop: i32,
    algorithm: ClippingRepresentation,
) -> Result<BamRecord, ClipError> {
    match reference_clip_op(&read, ref_start, ref_stop, algorithm)? {
        Some(op) => clip_read_owned(read, header, op, algorithm),
        None => Ok(read),
    }
}

/// [`hard_clip_to_region`] of a read the caller hands over.
pub fn hard_clip_to_region_owned(
    read: BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
    ref_stop: i32,
) -> Result<BamRecord, ClipError> {
    let alignment_start = read_utils::start(&read);
    let alignment_stop = read_utils::end(&read);
    if alignment_start > ref_stop || alignment_stop < ref_start {
        return Ok(empty_read(&read));
    }
    let hard = ClippingRepresentation::HardclipBases;
    if alignment_start < ref_start && alignment_stop > ref_stop {
        // `hardClipBothEndsByReferenceCoordinates(read, refStart - 1, refStop + 1)`.
        let (left, right) = (ref_start - 1, ref_stop + 1);
        if read.read_bases.is_empty() || left == right {
            return Ok(empty_read(&read));
        }
        // A right-tail clip moves neither the start nor the read group, so an empty read of what
        // it leaves is the empty read of the original.
        let left_tail = clip_by_reference_coordinates_owned(read, header, right, -1, hard)?;
        if left > read_utils::end(&left_tail) {
            return Ok(empty_read(&left_tail));
        }
        clip_by_reference_coordinates_owned(left_tail, header, -1, left, hard)
    } else if alignment_start < ref_start {
        clip_by_reference_coordinates_owned(read, header, -1, ref_start - 1, hard)
    } else if alignment_stop > ref_stop {
        clip_by_reference_coordinates_owned(read, header, ref_stop + 1, -1, hard)
    } else {
        Ok(read)
    }
}

/// [`hard_clip_adaptor_sequence`] of a read the caller hands over.
pub fn hard_clip_adaptor_sequence_owned(
    read: BamRecord,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    let Some(boundary) = read_utils::adaptor_boundary(&read) else {
        return Ok(read);
    };
    if !read_utils::is_inside_read(&read, boundary) {
        return Ok(read);
    }
    let hard = ClippingRepresentation::HardclipBases;
    if read::is_reverse_strand(&read) {
        clip_by_reference_coordinates_owned(read, header, -1, boundary, hard)
    } else {
        clip_by_reference_coordinates_owned(read, header, boundary, -1, hard)
    }
}

/// `ReadClipper.hardClipByReferenceCoordinatesLeftTail`.
pub fn hard_clip_by_reference_coordinates_left_tail(
    read: &BamRecord,
    header: Option<&SamHeader>,
    ref_stop: i32,
) -> Result<BamRecord, ClipError> {
    ReadClipper::new(read, header).clip_by_reference_coordinates(
        -1,
        ref_stop,
        ClippingRepresentation::HardclipBases,
    )
}

/// `ReadClipper.hardClipByReferenceCoordinatesRightTail`.
pub fn hard_clip_by_reference_coordinates_right_tail(
    read: &BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
) -> Result<BamRecord, ClipError> {
    ReadClipper::new(read, header).clip_by_reference_coordinates(
        ref_start,
        -1,
        ClippingRepresentation::HardclipBases,
    )
}

/// `ReadClipper.hardClipBothEndsByReferenceCoordinates`.
///
/// The right tail goes first, and the left bound is then checked against the **clipped** read:
/// hard-clipping one end can remove adjacent deletions, which moves the other end's coordinate.
pub fn hard_clip_both_ends_by_reference_coordinates(
    read: &BamRecord,
    header: Option<&SamHeader>,
    left: i32,
    right: i32,
) -> Result<BamRecord, ClipError> {
    if read.read_bases.is_empty() || left == right {
        return Ok(empty_read(read));
    }
    let left_tail = hard_clip_by_reference_coordinates_right_tail(read, header, right)?;
    if left > read_utils::end(&left_tail) {
        return Ok(empty_read(read));
    }
    hard_clip_by_reference_coordinates_left_tail(&left_tail, header, left)
}

/// `ReadClipper.hardClipToRegion`.
pub fn hard_clip_to_region(
    read: &BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
    ref_stop: i32,
) -> Result<BamRecord, ClipError> {
    hard_clip_to_region_cow(read, header, ref_start, ref_stop).map(Cow::into_owned)
}

/// [`hard_clip_to_region`], borrowing the read back when it lies inside the region.
pub fn hard_clip_to_region_cow<'a>(
    read: &'a BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
    ref_stop: i32,
) -> Result<Cow<'a, BamRecord>, ClipError> {
    let alignment_start = read_utils::start(read);
    let alignment_stop = read_utils::end(read);
    if alignment_start <= ref_stop && alignment_stop >= ref_start {
        if alignment_start < ref_start && alignment_stop > ref_stop {
            hard_clip_both_ends_by_reference_coordinates(read, header, ref_start - 1, ref_stop + 1)
                .map(Cow::Owned)
        } else if alignment_start < ref_start {
            hard_clip_by_reference_coordinates_left_tail(read, header, ref_start - 1)
                .map(Cow::Owned)
        } else if alignment_stop > ref_stop {
            hard_clip_by_reference_coordinates_right_tail(read, header, ref_stop + 1)
                .map(Cow::Owned)
        } else {
            Ok(Cow::Borrowed(read))
        }
    } else {
        Ok(Cow::Owned(empty_read(read)))
    }
}

/// `ReadClipper.revertSoftClippedBases`.
pub fn revert_soft_clipped_bases(
    read: &BamRecord,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    if read.read_bases.is_empty() {
        return Ok(read.clone());
    }
    let mut clipper = ReadClipper::new(read, header);
    // The op is (0, 0) and is ignored by the representation, which rewrites the whole cigar.
    clipper.add_op(ClippingOp { start: 0, stop: 0 });
    clipper.clip_read(ClippingRepresentation::RevertSoftclippedBases)
}

/// [`revert_soft_clipped_bases`] of a read the caller hands over: reverted in place, without the
/// copy, unless the soft start falls before the contig.
pub fn revert_soft_clipped_bases_owned(
    mut read: BamRecord,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    let elements = &read.cigar.elements;
    let clipped_at_an_end = elements
        .first()
        .is_some_and(|e| matches!(e.op, Op::S | Op::H))
        || elements
            .last()
            .is_some_and(|e| matches!(e.op, Op::S | Op::H));
    if read.read_bases.is_empty() || elements.is_empty() || !clipped_at_an_end {
        return Ok(read);
    }
    let new_start = read_utils::soft_start(&read);
    if new_start <= 0 {
        return revert_soft_clipped_bases(&read, header);
    }
    read.cigar = revert_soft_clips(&read.cigar)?;
    read.alignment_start = new_start;
    Ok(read)
}

/// `ReadClipper.clipLowQualEnds`.
///
/// The right end is found first and the ops are added right-then-left, which matters: `clipRead`
/// applies them in order against a read that the previous op has already shortened.
pub fn clip_low_qual_ends(
    read: &BamRecord,
    header: Option<&SamHeader>,
    low_qual: u8,
    algorithm: ClippingRepresentation,
) -> Result<BamRecord, ClipError> {
    clip_low_qual_ends_cow(read, header, low_qual, algorithm).map(Cow::into_owned)
}

/// [`clip_low_qual_ends`], borrowing the read back when no end is clipped.
pub fn clip_low_qual_ends_cow<'a>(
    read: &'a BamRecord,
    header: Option<&'a SamHeader>,
    low_qual: u8,
    algorithm: ClippingRepresentation,
) -> Result<Cow<'a, BamRecord>, ClipError> {
    if read.read_bases.is_empty() {
        return Ok(Cow::Borrowed(read));
    }
    // The length is the read's, and the qualities are indexed with it: a read whose qualities are
    // absent has an empty array, and `getBaseQuality` runs past its end rather than answering.
    let read_length = read.read_bases.len() as i32;
    // Java compares `byte`s, signed: a threshold of -1 (`(byte) (0 - 1)`) clips nothing.
    let low_qual = low_qual as i8;
    let quality = |index: i32| match read.base_qualities.get(index as usize) {
        Some(&quality) => Ok(quality as i8),
        None => Err(ClipError::out_of_bounds(format!(
            "Index {index} out of bounds for length {}",
            read.base_qualities.len()
        ))),
    };
    let mut right = read_length - 1;
    while right >= 0 && quality(right)? <= low_qual {
        right -= 1;
    }
    let mut left = 0;
    while left < read_length && quality(left)? <= low_qual {
        left += 1;
    }
    if left > right {
        return Ok(Cow::Owned(empty_read(read)));
    }
    let mut clipper = ReadClipper::new(read, header);
    if right < read_length - 1 {
        clipper.add_op(ClippingOp {
            start: right + 1,
            stop: read_length - 1,
        });
    }
    if left > 0 {
        clipper.add_op(ClippingOp {
            start: 0,
            stop: left - 1,
        });
    }
    clipper.clip_read_cow(algorithm)
}

/// `ReadClipper.hardClipSoftClippedBases`, with `clipExtraBases` as the reference's
/// `extraBasesToClip`.
///
/// Two things here are the reference's rather than the obvious implementation's:
///
///  * only the **first** soft clip on each side is recorded. `cutLeft` is overwritten by every
///    leading soft clip and `cutRight` by every trailing one, so a cigar with two soft clips on
///    the same side keeps the last one seen, not their union;
///  * the right cut is applied **first**, because applying the left one would shift every read
///    coordinate the right cut is expressed in. The reference's own comment says "extremely
///    important", and it is: the ops are interpreted against a read the previous op has shortened.
///
/// `extra_bases_to_clip` moves both cuts *inwards*, so a positive value takes aligned bases too.
pub fn hard_clip_soft_clipped_bases(
    read: &BamRecord,
    header: Option<&SamHeader>,
    extra_bases_to_clip: i32,
) -> Result<BamRecord, ClipError> {
    hard_clip_soft_clipped_bases_cow(read, header, extra_bases_to_clip).map(Cow::into_owned)
}

/// [`hard_clip_soft_clipped_bases`], borrowing the read back when it has no soft clip.
pub fn hard_clip_soft_clipped_bases_cow<'a>(
    read: &'a BamRecord,
    header: Option<&'a SamHeader>,
    extra_bases_to_clip: i32,
) -> Result<Cow<'a, BamRecord>, ClipError> {
    if read.read_bases.is_empty() {
        return Ok(Cow::Borrowed(read));
    }

    let mut read_index = 0i32;
    let mut cut_left = -1i32; // first position to hard clip, inclusive
    let mut cut_right = -1i32;
    let mut right_tail = false;

    for element in &read.cigar.elements {
        match element.op {
            Op::S => {
                if right_tail {
                    cut_right = read_index;
                } else {
                    cut_left = read_index + element.length as i32 - 1;
                }
            }
            Op::H => {}
            _ => right_tail = true,
        }
        if element.op.consumes_read_bases() {
            read_index += element.length as i32;
        }
    }

    let mut clipper = ReadClipper::new(read, header);
    if cut_right >= 0 {
        clipper.add_op(ClippingOp {
            start: cut_right - extra_bases_to_clip,
            stop: read.read_bases.len() as i32 - 1,
        });
    }
    if cut_left >= 0 {
        clipper.add_op(ClippingOp {
            start: 0,
            stop: cut_left + extra_bases_to_clip,
        });
    }
    clipper.clip_read_cow(ClippingRepresentation::HardclipBases)
}

/// `ReadClipper.hardClipAdaptorSequence`.
///
/// The read comes back untouched in two cases that look alike and are not: the boundary cannot be
/// computed at all (`CANNOT_COMPUTE_ADAPTOR_BOUNDARY`), or it can and it falls outside the read.
/// The second is the common one on a short fragment, where the inferred boundary lands past the
/// last aligned base.
pub fn hard_clip_adaptor_sequence(
    read: &BamRecord,
    header: Option<&SamHeader>,
) -> Result<BamRecord, ClipError> {
    hard_clip_adaptor_sequence_cow(read, header).map(Cow::into_owned)
}

/// [`hard_clip_adaptor_sequence`], borrowing the read back when it is left untouched.
pub fn hard_clip_adaptor_sequence_cow<'a>(
    read: &'a BamRecord,
    header: Option<&SamHeader>,
) -> Result<Cow<'a, BamRecord>, ClipError> {
    let Some(boundary) = read_utils::adaptor_boundary(read) else {
        return Ok(Cow::Borrowed(read));
    };
    if !read_utils::is_inside_read(read, boundary) {
        return Ok(Cow::Borrowed(read));
    }
    if read::is_reverse_strand(read) {
        hard_clip_by_reference_coordinates_left_tail(read, header, boundary).map(Cow::Owned)
    } else {
        hard_clip_by_reference_coordinates_right_tail(read, header, boundary).map(Cow::Owned)
    }
}

/// The owned read a `*_cow` clip gave, or `None` when it gave its input back unchanged, so the
/// caller can keep the read it already owns instead of a copy.
pub fn changed(clipped: Cow<'_, BamRecord>) -> Option<BamRecord> {
    match clipped {
        Cow::Owned(read) => Some(read),
        Cow::Borrowed(_) => None,
    }
}

/// `ReadClipper.softClipByReferenceCoordinates`, the soft twin of the hard clip above.
fn soft_clip_by_reference_coordinates(
    read: BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
    ref_stop: i32,
) -> Result<BamRecord, ClipError> {
    let soft = ClippingRepresentation::SoftclipBases;
    clip_by_reference_coordinates_owned(read, header, ref_start, ref_stop, soft)
}

/// `ReadClipper.softClipBothEndsByReferenceCoordinates`.
///
/// Same shape as the hard version, including the re-check of the left bound against the read the
/// right clip returned, and the same answer for `left == right`: an empty read, because clipping
/// both ends at one coordinate clips everything.
pub fn soft_clip_both_ends_by_reference_coordinates(
    read: BamRecord,
    header: Option<&SamHeader>,
    left: i32,
    right: i32,
) -> Result<BamRecord, ClipError> {
    if read.read_bases.is_empty() || left == right {
        return Ok(empty_read(&read));
    }
    // The right clip changes the cigar alone, which an empty read has not.
    let left_tail = soft_clip_by_reference_coordinates(read, header, right, -1)?;
    if left > read_utils::end(&left_tail) {
        return Ok(empty_read(&left_tail));
    }
    soft_clip_by_reference_coordinates(left_tail, header, -1, left)
}

/// `ReadClipper.softClipToRegionIncludingClippedBases`.
///
/// The span it tests is **not** the alignment: it starts at `getUnclippedStart` and runs for
/// `countRefBasesAndClips` bases, so soft *and* hard clipped bases count towards whether the read
/// reaches the region. A read whose aligned part sits outside the region can still be clipped to
/// it on the strength of its clipped tails, which is the whole point of the "including clipped
/// bases" in the name.
pub fn soft_clip_to_region_including_clipped_bases(
    read: BamRecord,
    header: Option<&SamHeader>,
    ref_start: i32,
    ref_stop: i32,
) -> Result<BamRecord, ClipError> {
    let start = read_utils::unclipped_start(&read);
    let stop = start + count_ref_bases_and_clips(&read.cigar.elements) - 1;

    if start <= ref_stop && stop >= ref_start {
        if start < ref_start && stop > ref_stop {
            soft_clip_both_ends_by_reference_coordinates(read, header, ref_start - 1, ref_stop + 1)
        } else if start < ref_start {
            soft_clip_by_reference_coordinates(read, header, -1, ref_start - 1)
        } else if stop > ref_stop {
            soft_clip_by_reference_coordinates(read, header, ref_stop + 1, -1)
        } else {
            Ok(read)
        }
    } else {
        Ok(empty_read(&read))
    }
}

/// `ReadClipper.softClipByReadCoordinates`.
///
/// Clipping the whole read by read coordinates returns an empty read rather than an error, which
/// is where this differs from the reference-coordinate path: there, a clip covering everything
/// goes through `clipRead` and comes back empty by arithmetic; here it is checked up front.
pub fn soft_clip_by_read_coordinates(
    read: BamRecord,
    header: Option<&SamHeader>,
    start: i32,
    stop: i32,
) -> Result<BamRecord, ClipError> {
    if read.read_bases.is_empty() {
        return Ok(empty_read(&read));
    }
    if start == 0 && stop == read.read_bases.len() as i32 - 1 {
        return Ok(empty_read(&read));
    }
    let soft = ClippingRepresentation::SoftclipBases;
    clip_read_owned(read, header, ClippingOp { start, stop }, soft)
}
