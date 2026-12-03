//! The iterators between a shard of reads and an activity profile, ported from
//! `utils.iterators.ShardedIntervalIterator`, `utils.iterators.IntervalLocusIterator`,
//! `utils.iterators.ReadCachingIterator` and
//! `utils.locusiterator.IntervalAlignmentContextIterator` (GATK 4.7.0.0; these four files and
//! `IntervalUtils.java` are unchanged since 4.6.2.0).
//!
//! # Why an empty pileup is a value and not an absence
//!
//! `LocusIteratorByState` yields nothing at all for a locus no read covers: a position with zero
//! depth is silently absent from its output. The assembly-region traversal cannot work that way,
//! because the activity profile has to see the gap in order to close a region over it. So
//! `AssemblyRegionIterator` wraps the locus iterator in `IntervalAlignmentContextIterator`, whose
//! whole job is to walk **every base of every interval** and manufacture an empty
//! `AlignmentContext` wherever the wrapped iterator has none. The comment upstream is unusually
//! direct about the stakes, in `AssemblyRegionIterator`'s constructor: "This is critical for
//! reproducing GATK 3.x behavior!"
//!
//! A port that skipped the wrapper would produce regions that end at the last covered base instead
//! of where the activity actually dies, which moves every boundary downstream of a coverage gap.
//!
//! # The shard arithmetic is absolute, not relative
//!
//! `ShardedIntervalIterator` does not cut an interval into `shardSize` chunks starting at the
//! interval's own start. It computes shard *indices* over the interval's length with
//! `IntervalUtils.shardIndex`, then converts each index back to coordinates and adds the interval's
//! start. The consequence is visible with any shard size above 1: the first shard of `chr1:10-20`
//! at size 3 is `chr1:10-12`, and the last one is truncated against the interval's end rather than
//! running past it. At size 1, which is the only size `IntervalLocusIterator` ever uses, every
//! shard is one base and the arithmetic is invisible. It is ported anyway because the class is
//! shared.
//!
//! # Reading this file without reading Rust
//!
//! - `&dyn Located` is a borrowed value of any type that implements the `Located` trait (Java's
//!   `Locatable` interface); `T: Located` and `C: Located` are the generic forms, Java's
//!   `<T extends Locatable>`.
//! - `Option<std::cmp::Ordering>` is a comparison that may be refused: `None` is where the
//!   reference throws. A `?` after such a call returns `None` from the function at once.
//! - `impl FnMut(..) -> Result<(), E>` is a callback the walk calls once per locus; returning an
//!   `Err` stops the walk, and `?` after the call passes that error out.
//! - `.flat_map(..)` is Java's `Stream.flatMap`, and `start..=end` is the closed range.

use crate::interval::SimpleInterval;
use crate::variant_source::Located;
use htsjdk_bam::header::SamHeader;

/// `IntervalUtils.shardIndex`: which shard a 1-based offset falls in, numbered from zero.
///
/// `return ((oneBasedOffset-1) / shardSize);`, with `/` truncating toward zero in both languages.
pub fn shard_index(one_based_offset: i32, shard_size: i32) -> i32 {
    (one_based_offset - 1) / shard_size
}

/// `IntervalUtils.beginOfShard`, 1-based.
pub fn begin_of_shard(shard_index: i32, shard_size: i32) -> i32 {
    shard_index * shard_size + 1
}

/// `IntervalUtils.endOfShard`, 1-based and inclusive.
pub fn end_of_shard(shard_index: i32, shard_size: i32) -> i32 {
    begin_of_shard(shard_index + 1, shard_size) - 1
}

/// `IntervalUtils.compareContigs`: the two contigs' dictionary indices, compared.
///
/// `None` is the `IllegalArgumentException` the reference throws when either contig is absent from
/// the dictionary: the comparison is refused rather than answered with an arbitrary order.
pub fn compare_contigs(left: &str, right: &str, header: &SamHeader) -> Option<std::cmp::Ordering> {
    // A traversal asks about the same contig over and over: the last answer is tried first, and
    // kept only when that sequence has the name (a header's names are unique).
    // One slot per thread, so threads never contend for it. It is shared by every header the
    // thread sees, which is safe because a hit is checked against THIS header's sequence: an
    // index left by another header either names the contig here too or falls to the scan.
    thread_local! {
        static LAST: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }
    // `dictionary.getSequenceIndex(contig)`, `None` for a name it lacks.
    let index = |contig: &str| {
        let last = LAST.get();
        // `get` answers `None` past the end, so a stale index from a longer header is a miss.
        if header.sequences.get(last).is_some_and(|s| s.name == contig) {
            return Some(last);
        }
        // The scan the reference's map lookup stands for; `?` refuses an unknown contig before
        // the slot is touched, so a miss never replaces a good answer.
        let found = header
            .sequences
            .iter()
            .position(|sequence| sequence.name == contig)?;
        LAST.set(found);
        Some(found)
    };
    let left_index = index(left)?;
    let right_index = index(right)?;
    Some(left_index.cmp(&right_index))
}

/// `IntervalUtils.compareLocatables`: contig, then start, then **end**.
///
/// The end is the third key and it matters here: two loci at the same start but different ends are
/// ordered, and the interval iterator relies on that ordering to decide whether to advance.
///
/// The reference also answers 0 without looking when `first == second` is the same object; equal
/// keys give `Equal` here anyway, so the shortcut changes nothing.
pub fn compare_locatables(
    left: &dyn Located,
    right: &dyn Located,
    header: &SamHeader,
) -> Option<std::cmp::Ordering> {
    let contigs = compare_contigs(left.contig(), right.contig(), header)?;
    if contigs != std::cmp::Ordering::Equal {
        return Some(contigs);
    }
    Some(
        left.start()
            .cmp(&right.start())
            .then(left.stop().cmp(&right.stop())),
    )
}

/// `IntervalUtils.isAfter`: the first starts after the second **ends**.
///
/// `return contigComparison == 1 || (contigComparison == 0 && first.getStart() > second.getEnd());`
pub fn is_after(left: &dyn Located, right: &dyn Located, header: &SamHeader) -> Option<bool> {
    let contigs = compare_contigs(left.contig(), right.contig(), header)?;
    Some(
        contigs == std::cmp::Ordering::Greater
            || (contigs == std::cmp::Ordering::Equal && left.start() > right.stop()),
    )
}

/// `IntervalUtils.isBefore`: the first **ends** before the second starts.
pub fn is_before(left: &dyn Located, right: &dyn Located, header: &SamHeader) -> Option<bool> {
    let contigs = compare_contigs(left.contig(), right.contig(), header)?;
    Some(
        contigs == std::cmp::Ordering::Less
            || (contigs == std::cmp::Ordering::Equal && left.stop() < right.start()),
    )
}

/// `ShardedIntervalIterator`, run to exhaustion.
///
/// `None` is the `Utils.validate` on a shard size of zero or less.
///
/// Each shard is the reference's `calculateShardedInterval`: from the interval's start plus
/// `beginOfShard(index, shardSize) - 1`, to the interval's start plus
/// `endOfShard(index, shardSize) - 1`, cut by `Integer.min` at the interval's end.
pub fn sharded_intervals(
    intervals: &[SimpleInterval],
    shard_size: i32,
) -> Option<Vec<SimpleInterval>> {
    if shard_size <= 0 {
        return None;
    }
    let mut out = Vec::new();
    for interval in intervals {
        // `lastOffsetInCurrentInterval`: the index of the shard holding the interval's last base.
        let last = shard_index(interval.size(), shard_size);
        for index in shard_index(1, shard_size)..=last {
            let start = interval.start + begin_of_shard(index, shard_size) - 1;
            let end = (interval.start + end_of_shard(index, shard_size) - 1).min(interval.end);
            // `SimpleInterval::new` validates and answers a `Result`; `.expect(..)` unwraps it,
            // panicking with that text on an `Err`, which `start <= end` within the interval
            // rules out.
            out.push(
                SimpleInterval::new(&interval.contig, start, end)
                    .expect("a shard of a valid interval is a valid interval"),
            );
        }
    }
    Some(out)
}

/// `IntervalLocusIterator`, run to exhaustion: one single-base interval per base of the input.
///
/// It is `ShardedIntervalIterator` at shard size 1, and nothing else. Worth writing out rather than
/// aliasing, because the constant is the entire behaviour.
pub fn interval_loci(intervals: &[SimpleInterval]) -> Vec<SimpleInterval> {
    sharded_intervals(intervals, 1).expect("a shard size of 1 is valid")
}

/// What `IntervalAlignmentContextIterator` emitted at one locus.
///
/// A covered locus carries the index of the wrapped iterator's context; an uncovered one carries
/// nothing, and upstream is a freshly constructed `AlignmentContext` with an empty `ReadPileup`.
/// Keeping it as an index rather than a clone is what lets the caller keep the pileup's borrows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EmittedLocus {
    /// The single-base locus.
    pub interval: SimpleInterval,
    /// The index of the covering context in the wrapped iterator's order, or `None` for an empty
    /// one.
    pub context: Option<usize>,
}

/// `IntervalAlignmentContextIterator`, run to exhaustion.
///
/// `contexts` is what `LocusIteratorByState` produced, in order; `intervals` is the interval list
/// the traversal was given, **before** being cut into loci, exactly as `AssemblyRegionIterator`
/// hands it over.
///
/// The state machine is the reference's, including the part that reads like an off-by-one and is
/// not: in the *uncovered* branch it calls `advanceAlignmentContextToCurrentInterval` only when
/// the new locus is strictly after the context (`if (comparison > 0)`). That guard is the very
/// test the called method loops on (`compareLocatables` of the two greater than zero), so the
/// guarded call and an unguarded one agree. What must not happen is stepping the wrapped iterator
/// regardless: that would drop the covered context that follows any uncovered locus.
///
/// The exhaustion rule is also the reference's, and it is what makes the loop terminate: once the
/// wrapped iterator runs dry, `advanceAlignmentContext` manufactures an empty context **at the
/// current locus**, so the comparison is an equality and the advance loop stops instead of
/// spinning.
pub fn interval_alignment_contexts<T: Located>(
    contexts: &[T],
    intervals: &[SimpleInterval],
    header: &SamHeader,
) -> Vec<EmittedLocus> {
    let mut out = Vec::new();
    // The callback never fails (its error type is `()`), so the `Result` is discarded with
    // `let _ =`. `Option<&&T>` is a borrow of a borrowed context, which this ignores.
    let _ = for_each_interval_context(
        contexts.iter(),
        intervals,
        header,
        |locus: &EmittedLocus, _: Option<&&T>| -> Result<(), ()> {
            out.push(locus.clone());
            Ok(())
        },
    );
    out
}

/// A span, borrowed, for the comparisons below.
///
/// The loci the interval iterator walks are `SimpleInterval`s upstream, one allocated per base.
/// This holds the contig as a borrow of the interval it came from, so a locus costs no
/// allocation; [`Located`] makes it comparable with a context exactly as a `SimpleInterval` is.
#[derive(Clone, Copy)]
pub(crate) struct Span<'s> {
    pub(crate) contig: &'s str,
    pub(crate) start: i32,
    pub(crate) end: i32,
}

impl Located for Span<'_> {
    fn contig(&self) -> &str {
        self.contig
    }
    fn start(&self) -> i32 {
        self.start
    }
    fn stop(&self) -> i32 {
        self.end
    }
}

/// Position of the current context for comparison purposes: an exhausted iterator's context sits
/// at the current locus, so it compares equal to it.
fn context_position<'s, C: Located>(context: &'s Option<(usize, C)>, locus: &Span<'s>) -> Span<'s> {
    match context {
        Some((_, context)) => Span {
            contig: context.contig(),
            start: context.start(),
            end: context.stop(),
        },
        None => *locus,
    }
}

/// The locus handed to `f`, rewritten in place: its contig is copied only when it changes.
///
/// `f` sees the same values a fresh `EmittedLocus` per base would hold; only the storage is reused,
/// which is why `f` takes it by reference and must clone what it keeps.
fn emitted<'e>(
    scratch: &'e mut EmittedLocus,
    locus: &Span<'_>,
    context: Option<usize>,
) -> &'e EmittedLocus {
    if scratch.interval.contig != locus.contig {
        scratch.interval.contig.clear();
        scratch.interval.contig.push_str(locus.contig);
    }
    scratch.interval.start = locus.start;
    scratch.interval.end = locus.end;
    scratch.context = context;
    scratch
}

/// `IntervalAlignmentContextIterator` as the iterator it is upstream: each locus is handed to `f`
/// with the context it carries, and neither the loci nor the contexts are held past their turn.
/// `EmittedLocus::context` counts the contexts drawn from `contexts`. The first error `f` answers
/// stops the walk.
pub fn for_each_interval_context<C: Located, E>(
    contexts: impl Iterator<Item = C>,
    intervals: &[SimpleInterval],
    header: &SamHeader,
    mut f: impl FnMut(&EmittedLocus, Option<&C>) -> Result<(), E>,
) -> Result<(), E> {
    // `IntervalLocusIterator`: `interval_loci`, one base at a time.
    let mut loci = intervals.iter().flat_map(|interval| {
        (interval.start..=interval.end).map(move |position| Span {
            contig: &interval.contig,
            start: position,
            end: position,
        })
    });
    // The one `EmittedLocus` every call to `f` sees, filled in by [`emitted`] for each locus.
    // Built as a literal: start 0 fails `isValid`, so `SimpleInterval::new` would refuse it, and
    // every field is overwritten before `f` ever reads it.
    let mut scratch = EmittedLocus {
        interval: SimpleInterval {
            contig: String::new(),
            start: 0,
            end: 0,
        },
        context: None,
    };
    // `.enumerate()` numbers the contexts as they are drawn, for `EmittedLocus::context`.
    let mut contexts = contexts.enumerate();

    // `currentInterval` and `currentAlignmentContext`. The context is `Some` when it is one of the
    // wrapped iterator's, and `None` when it is a manufactured empty one at the locus.
    let mut current_locus = loci.next();
    let mut current_context = contexts.next();

    // `advanceAlignmentContextToCurrentInterval`, as a closure: a local function that can read
    // `header` from the enclosing scope. `*current_context = ..` writes through the `&mut` it was
    // given.
    //
    // The reference loops while `compareLocatables(currentInterval, currentAlignmentContext,
    // dictionary) > 0`. A refused comparison (`None`, an unknown contig) ends the loop here,
    // where the reference throws.
    let catch_up = |current_locus: &Option<Span<'_>>,
                    current_context: &mut Option<(usize, C)>,
                    contexts: &mut dyn Iterator<Item = (usize, C)>| {
        let Some(locus) = current_locus else {
            *current_context = None;
            return;
        };
        loop {
            let position = context_position(current_context, locus);
            match compare_locatables(locus, &position, header) {
                Some(std::cmp::Ordering::Greater) => {
                    *current_context = contexts.next();
                }
                _ => break,
            }
        }
    };
    // The constructor: `advanceIntervalLocus`, `advanceAlignmentContext`, then catch up.
    catch_up(&current_locus, &mut current_context, &mut contexts);

    // `hasNext()` is `currentInterval != null`. `.take()` moves the locus out and leaves `None`,
    // which the branches below replace with the next locus.
    while let Some(locus) = current_locus.take() {
        let position = context_position(&current_context, &locus);
        // `SimpleInterval.overlaps`, which is `overlapsWithMargin(other, 0)`: the same contig and
        // closed ranges that meet. Written out, as `Span` has no method of its own for it.
        let overlaps = locus.contig == position.contig
            && locus.start <= position.end
            && position.start <= locus.end;

        // `currentInterval.overlaps(currentAlignmentContext)`.
        if overlaps {
            let context = current_context.as_ref();
            f(
                emitted(&mut scratch, &locus, context.map(|(index, _)| *index)),
                context.map(|(_, context)| context),
            )?;
            current_locus = loci.next();
            catch_up(&current_locus, &mut current_context, &mut contexts);
        } else {
            // `createEmptyAlignmentContext(currentInterval)`, then the guarded catch-up.
            f(emitted(&mut scratch, &locus, None), None)?;
            current_locus = loci.next();
            if let Some(next) = &current_locus {
                let position = context_position(&current_context, next);
                if compare_locatables(next, &position, header) == Some(std::cmp::Ordering::Greater)
                {
                    catch_up(&current_locus, &mut current_context, &mut contexts);
                }
            }
        }
    }
    Ok(())
}

/// `ReadCachingIterator`: hand each item through and keep a copy until the client takes them.
///
/// A wrapper this thin is worth porting only because of what it guarantees to
/// `AssemblyRegionIterator`: the cache comes back in the order the wrapped iterator produced it,
/// which for a coordinate-sorted shard is coordinate order, and the region filler depends on that
/// to stop at the first read past the region rather than scanning the rest.
///
/// The items are borrowed (`&'a T`), so the cache holds references rather than copies, as the
/// reference's `List<GATKRead>` holds the same objects the iterator handed out.
pub struct ReadCachingIterator<'a, T> {
    /// The wrapped iterator: `items` from [`ReadCachingIterator::new`], consumed front to back.
    source: std::vec::IntoIter<&'a T>,
    /// Everything handed out since the last `consumeCachedReads`.
    cache: Vec<&'a T>,
}

impl<'a, T> ReadCachingIterator<'a, T> {
    /// `new ReadCachingIterator(wrappedIter)`, over an already collected list.
    pub fn new(items: Vec<&'a T>) -> ReadCachingIterator<'a, T> {
        ReadCachingIterator {
            source: items.into_iter(),
            cache: Vec::new(),
        }
    }

    /// `consumeCachedReads`: everything cached so far, and the cache is emptied by the call.
    /// `std::mem::take` hands the list over and leaves an empty one in its place, which is the
    /// reference's swap of `cache` for a new `ArrayList`.
    pub fn consume_cached_reads(&mut self) -> Vec<&'a T> {
        std::mem::take(&mut self.cache)
    }
}

/// `hasNext`/`next`: each item is cached as it is handed out.
impl<'a, T> Iterator for ReadCachingIterator<'a, T> {
    type Item = &'a T;

    fn next(&mut self) -> Option<&'a T> {
        let item = self.source.next()?;
        self.cache.push(item);
        Some(item)
    }
}

/// `SimpleInterval implements Locatable`: `stop` is `getEnd`.
impl Located for SimpleInterval {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.start
    }
    fn stop(&self) -> i32 {
        self.end
    }
}
