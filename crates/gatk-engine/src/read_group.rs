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
    // Looked up in the tags as read, which decoding the whole list would undo: a record written
    // back with its list made has every tag encoded again.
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
