//! Ported from `org.broadinstitute.hellbender.engine.ReadWalker` and the parts of `GATKTool` it
//! runs on (GATK 4.6.2.0).
//!
//! Every read-based tool is this traversal, so what it hands to `apply` is what the tool sees.
//! Three things in it are decisions rather than plumbing:
//!
//!  * **the filter sits between the two transformers.** `getTransformedReadStream` is
//!    `map(preTransformer).filter(filter).map(postTransformer)`, so the filter judges a read the
//!    walker never sees, and the walker sees a read the filter never judged;
//!  * **`getReadInterval` returns null for a mapped read too.** It is null when the read is
//!    unmapped *or* when its coordinates do not form a valid `SimpleInterval`. A mapped read with
//!    an empty cigar has an alignment end one before its start, so it reaches `apply` with an
//!    empty `ReferenceContext`: a read with no reference under it, and no error anywhere;
//!  * **intervals change which reads exist, not just which are reported.** With `-L` the data
//!    source is bounded before the traversal starts, and unplaced unmapped reads are excluded
//!    unless the user asked for them by name.

use std::borrow::Borrow;
use std::rc::Rc;

use gatk_engine::context::ReferenceContext;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::lean_record::{AsRead, Fields, Lean};
use gatk_engine::read;
use gatk_engine::reads::{ReadsDataSource, ReadsError, Records};
use gatk_engine::reference::ReferenceFileSource;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

/// One `apply` call: the read, and the reference context built from its interval.
pub struct Applied {
    pub read: BamRecord,
    pub context: ReferenceContext,
}

/// `ReadWalker.getReadInterval`.
///
/// Both halves matter. `isUnmapped` is the adapter's three criteria, not the flag; and
/// `SimpleInterval.isValid` is what excludes a mapped read whose end precedes its start.
pub fn read_interval(record: &BamRecord, header: &SamHeader) -> Option<SimpleInterval> {
    if read::is_unmapped(record) {
        return None;
    }
    let contig = header.sequences.get(record.reference_index as usize)?;
    SimpleInterval::new(&contig.name, record.alignment_start, record.alignment_end())
}

/// The reads a traversal presents, in order.
///
/// `intervals` empty is an unbounded traversal, which includes the unplaced unmapped reads at the
/// tail; with intervals the data source is bounded and they are excluded, because
/// `getTraversalParameters` only sets `traverseUnmappedReads` when the user names them. When they
/// did, the source carries it ([`ReadsDataSource::traverses_unmapped`]) and the traversal is the
/// bounded one below.
pub fn traverse(
    source: &ReadsDataSource,
    intervals: &[SimpleInterval],
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<Vec<BamRecord>, ReadsError> {
    traverse_with_bounds(source, intervals, false, filter)
}

/// The same, with `-L unmapped` honoured.
///
/// `ReadsPathDataSource.setTraversalBounds` makes a traversal bounded when it has intervals **or**
/// when unmapped reads were asked for, and `SamReaderQueryingIterator.loadNextIterator` runs the
/// interval query first and the unmapped query second. So the order is not a choice: the unplaced
/// reads arrive as a tail after every interval, and `-L unmapped` on its own is a bounded
/// traversal of nothing but that tail rather than an unbounded one.
///
/// The distinction the reference draws twice, in two comments, is between an unmapped read with no
/// position and an unmapped read carrying its mate's: only the first is in this tail, the second is
/// returned by an interval query overlapping that position.
pub fn traverse_with_bounds(
    source: &ReadsDataSource,
    intervals: &[SimpleInterval],
    traverse_unmapped: bool,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<Vec<BamRecord>, ReadsError> {
    traverse_with_bounds_mut(source, intervals, traverse_unmapped, &mut |read| {
        filter(read)
    })
}

/// The same traversal, with a filter that may keep state.
///
/// The reference's filter always does: `getTransformedReadStream` is given a `CountingReadFilter`,
/// whose counters are what the summary line is made of, so "the filter is a pure predicate" is an
/// assumption of the callers here rather than of the engine. The multi-pass read walker is the
/// first caller that needs the counts, and it goes through this form; the one above stays for the
/// tools that pass a predicate and read nothing back.
pub fn traverse_with_bounds_mut(
    source: &ReadsDataSource,
    intervals: &[SimpleInterval],
    traverse_unmapped: bool,
    filter: &mut dyn FnMut(&BamRecord) -> bool,
) -> Result<Vec<BamRecord>, ReadsError> {
    traverse_iter(source, intervals, traverse_unmapped, filter)?.collect()
}

/// [`traverse_with_bounds_mut`] a read at a time, which is what keeps a traversal's memory the
/// size of a read rather than of the file.
///
/// The unmapped tail is opened only once the interval query has run out, which is when the `Vec`
/// form opened it, so a refusal of either comes in the same order.
pub fn traverse_iter<'a, F>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    traverse_unmapped: bool,
    filter: F,
) -> Result<impl Iterator<Item = Result<BamRecord, ReadsError>> + 'a, ReadsError>
where
    F: FnMut(&BamRecord) -> bool + 'a,
{
    traverse_as(
        source,
        intervals,
        traverse_unmapped,
        |records| records,
        filter,
    )
}

/// [`traverse_iter`], the reads as [`Records::lean`] gives them. `filter` looks at `fields` too.
pub fn traverse_lean<'a>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    fields: Fields,
    filter: impl FnMut(&BamRecord) -> bool + 'a,
) -> Result<impl Iterator<Item = Result<Rc<BamRecord>, ReadsError>> + 'a, ReadsError> {
    let lean = move |records: Records<'a>| records.lean(fields);
    traverse_as(source, intervals, false, lean, filter)
}

/// [`traverse_iter`], the reads as [`Records::next_as_read`] gives them. `filter` looks at
/// `fields`.
pub fn traverse_as_read<'a>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    fields: Fields,
    rewrite: impl Fn(&[u8], &BamRecord) -> Option<Box<[u8]>> + Clone + 'a,
    filter: impl FnMut(&BamRecord) -> bool + 'a,
) -> Result<impl Iterator<Item = Result<AsRead, ReadsError>> + 'a, ReadsError> {
    let as_read = move |mut records: Records<'a>| {
        let (mut lean, rewrite) = (Lean::new(fields), rewrite.clone());
        std::iter::from_fn(move || records.next_as_read(&mut lean, &rewrite))
    };
    traverse_as(source, intervals, false, as_read, filter)
}

/// [`traverse_iter`], the reads as [`Records::undecoded`] gives them. `lean` is as in
/// [`crate::sam_output::copy_to`].
pub fn traverse_undecoded<'a>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    lean: Option<&'static [[u8; 2]]>,
    filter: impl FnMut(&BamRecord) -> bool + 'a,
) -> Result<impl Iterator<Item = Result<AsRead, ReadsError>> + 'a, ReadsError> {
    // The one tag that `lean` may name is there.
    let undecoded = move |records: Records<'a>| records.undecoded(lean.is_some());
    traverse_as(source, intervals, false, undecoded, filter)
}

/// [`traverse_iter`], the reads as [`Records::with_ordered_tags`] gives them.
pub fn traverse_with_ordered_tags<'a>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    changed: bool,
    filter: impl FnMut(&BamRecord) -> bool + 'a,
) -> Result<impl Iterator<Item = Result<BamRecord, ReadsError>> + 'a, ReadsError> {
    let ordered = move |records: Records<'a>| records.with_ordered_tags(changed);
    traverse_as(source, intervals, false, ordered, filter)
}

/// [`traverse_iter`], the reads as `read` takes them from the file's records.
pub fn traverse_as<'a, T, R>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    traverse_unmapped: bool,
    read: impl Fn(Records<'a>) -> R + 'a,
    mut filter: impl FnMut(&BamRecord) -> bool + 'a,
) -> Result<impl Iterator<Item = Result<T, ReadsError>> + 'a, ReadsError>
where
    T: Borrow<BamRecord> + 'a,
    R: Iterator<Item = Result<T, ReadsError>> + 'a,
{
    let mut parts = parts(source, intervals, traverse_unmapped)?;
    let mut current: Option<R> = None;
    let mut refused = false;
    let records = std::iter::from_fn(move || loop {
        if refused {
            // A refusal ends the traversal: the tail is not opened after it.
            return None;
        }
        if let Some(record) = current.as_mut().and_then(Iterator::next) {
            refused = record.is_err();
            return Some(record);
        }
        match parts.next()? {
            Ok(records) => current = Some(read(records)),
            Err(error) => return Some(Err(error)),
        }
    });
    // map(pre).filter(f).map(post): both transformers are the identity for a tool that declares
    // none, which is every tool measured here. The order is kept because a tool that declares one
    // changes what the filter sees, not only what apply sees.
    Ok(records.filter(move |read| match read {
        Ok(read) => filter(read.borrow()),
        Err(_) => true,
    }))
}

/// What a traversal reads one after the other: the intervals or the whole file, then the unplaced
/// reads where they are asked for, opened only once what is before them has run out.
pub(crate) fn parts<'a>(
    source: &'a ReadsDataSource,
    intervals: &[SimpleInterval],
    traverse_unmapped: bool,
) -> Result<impl Iterator<Item = Result<Records<'a>, ReadsError>> + 'a, ReadsError> {
    let unmapped = traverse_unmapped || source.traverses_unmapped();
    // One pass over a source that scans gives the unplaced reads too.
    let scans = unmapped && source.scans();
    let first = match intervals.is_empty() && !scans {
        false => Some(source.query_iter(intervals)?),
        true if unmapped => None,
        true => Some(source.records_all()?),
    };
    let tail = (unmapped && !scans).then_some(()).into_iter();
    let tail = tail.map(move |()| source.query_unmapped_iter());
    Ok(first.map(Ok).into_iter().chain(tail))
}

/// The traversal with its reference contexts, which is what `apply` actually receives.
pub fn traverse_with_reference(
    source: &ReadsDataSource,
    reference: Option<&mut ReferenceFileSource>,
    intervals: &[SimpleInterval],
    traverse_unmapped: bool,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> Result<Vec<Applied>, ReadsError> {
    let header = source.header().clone();
    let records = traverse_with_bounds(source, intervals, traverse_unmapped, filter)?;

    let mut applied = Vec::with_capacity(records.len());
    match reference {
        // No reference: the context still carries the read's interval as its window, and only its
        // *bases* are empty. Measured, not assumed: the golden shows the reference reporting
        // `chr1:10-19` with no bases for a read a tool ran over without `-R`.
        None => {
            for read in records {
                let interval = read_interval(&read, &header);
                let context = ReferenceContext::without_source(interval, 0, 0)
                    .unwrap_or_else(|_| ReferenceContext::empty());
                applied.push(Applied { read, context });
            }
        }
        Some(reference) => {
            for read in records {
                let interval = read_interval(&read, &header);
                // `new ReferenceContext(reference, readInterval)` is windowless: the window is the
                // read's own span, with no extra bases either side.
                let context = ReferenceContext::new(reference, interval, 0, 0)
                    .unwrap_or_else(|_| ReferenceContext::empty());
                applied.push(Applied { read, context });
            }
        }
    }
    Ok(applied)
}
