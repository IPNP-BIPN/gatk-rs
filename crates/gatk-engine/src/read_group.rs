//! `ReadUtils.getSAMReadGroupRecord`: a read's `RG` resolved against the header's `@RG` lines.
//!
//! Ported from `org.broadinstitute.hellbender.utils.read.ReadUtils` (GATK 4.6.2.0).
//!
//! The resolution is where "the record mentions a group" and "the header knows that group" stop
//! being the same statement. A read whose `RG` names a group the header does not declare resolves
//! to nothing here, while `HasReadGroupReadFilter`, which tests the raw attribute, keeps it.

use htsjdk_bam::header::{ReadGroup, SamHeader};
use htsjdk_bam::record::BamRecord;

/// The `@RG` line the read's `RG` attribute names, if the header declares it.
pub fn resolve<'a>(record: &BamRecord, header: &'a SamHeader) -> Option<&'a ReadGroup> {
    // Read where the tags lie, without decoding the read's whole list for one of them.
    let tag = htsjdk_bam::tag::Tag::new(b"RG");
    // The last byte first: a run's group names share a long prefix and differ in the lane.
    let find = |id: &str| {
        header
            .read_groups
            .iter()
            .find(|group| group.id.as_bytes().last() == id.as_bytes().last() && group.id == id)
    };
    match record.tags.with_str(tag, |id| id.map(find)) {
        Some(group) => group,
        // An `RG` that is not a string is looked up as the empty name.
        None => record.tags.contains(tag).then(|| find("")).flatten(),
    }
}

/// One field of the resolved `@RG` line.
pub fn attribute<'a>(record: &BamRecord, header: &'a SamHeader, key: &str) -> Option<&'a str> {
    resolve(record, header)?.attributes.get(key)
}

/// `SAMReadGroupRecord.getFlowOrder`, which is what marks a read group as flow-based.
pub fn flow_order<'a>(record: &BamRecord, header: &'a SamHeader) -> Option<&'a str> {
    attribute(record, header, "FO")
}

/// The place of the first `@RG` line of this id. The ids of one header mostly differ near their
/// ends, a lane or a barcode after the same sample, so they are compared from there.
pub fn position(header: &SamHeader, id: &str) -> Option<usize> {
    header
        .read_groups
        .iter()
        .position(|group| group.id.len() == id.len() && group.id.bytes().rev().eq(id.bytes().rev()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_group_is_found_by_its_whole_id() {
        let ids = ["a.1", "b.1", "a.1", "a.12", "", "é.1"];
        let header = SamHeader {
            read_groups: ids.map(ReadGroup::new).to_vec(),
            ..Default::default()
        };
        let places = ["b.1", "a.1", "a.12", "", "é.1", ".1", "c.1"].map(|id| position(&header, id));
        assert_eq!(
            places,
            [Some(1), Some(0), Some(3), Some(4), Some(5), None, None]
        );
    }
}
