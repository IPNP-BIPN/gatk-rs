//! Ported from `org.broadinstitute.hellbender.utils` (GATK 4.7.0.0; the three files are unchanged
//! since 4.6.2.0): `locusiterator.IntervalAlignmentContextIterator`,
//! `iterators.IntervalLocusIterator` and `iterators.IntervalOverlappingIterator`.
//!
//! What [`crate::locus_iterator`] yields is one context per *covered* locus. A tool that asked for
//! empty loci wants one per *requested* locus, covered or not, and a tool that asked for intervals
//! without empty loci wants the covered ones filtered to those intervals. Those are two different
//! iterators wrapped around the same source, and which one a walker gets is decided by
//! `AlignmentContextIteratorBuilder`.
//!
//! Three behaviours here are decisions:
//!
//!  * **an empty locus carries an empty pileup, not an absent one.** `createEmptyAlignmentContext`
//!    builds a real context at the requested position whose pileup has no elements, so a tool sees
//!    a position with zero depth rather than not seeing the position;
//!  * **the source is advanced past, not rewound.** `advanceAlignmentContextToCurrentInterval`
//!    walks the covered contexts forward while they sit before the requested locus. A covered
//!    locus that no requested interval contains is therefore consumed and dropped, and it cannot
//!    come back if a later interval would have wanted it, which is why the intervals must be
//!    sorted and merged before they get here;
//!  * **the filter and the emitter disagree about what to do at the end.** When the source runs
//!    out, `IntervalOverlappingIterator` stops, while the empty-loci iterator keeps producing
//!    empty contexts until the requested loci run out.
//!
//! The reference's iterators are lazy; these functions take the covered contexts as a list and
//! return a list, in the order the iterators would yield them.
//!
//! The two cursors, [`OverlapCursor`] and [`EmptyLociCursor`], are the same walks for a caller
//! that has the contexts one at a time (the locus walker, which hands each context to `apply` as
//! it is made). They hold only the position in the intervals, so they decide context by context
//! what the list functions decide over the whole list, and the two answers are the same contexts
//! in the same order.
//!
//! # Reading this file without reading Rust
//!
//! - `std::cmp::Ordering` is `Less`, `Equal` or `Greater`, Java's negative, zero or positive
//!   `compare` result, and `a.cmp(&b).then(c.cmp(&d))` is "compare by a, then by c on a tie".
//! - `contexts.into_iter().peekable()` is a one-pass iterator that can look at its next item
//!   without taking it (`peek`), the way the reference keeps a `currentAlignmentContext`.
//! - `interval.start..=interval.end` is the closed range, both ends included.
//! - `Option<&[SimpleInterval]>` is a nullable list; `Some([])` matches an empty one and
//!   `Some(_)` any other.
//! - `emit: &mut dyn FnMut(AlignmentContext) -> bool` is a callback the cursor hands each
//!   context to, Java's `Predicate` with side effects; its `false` means "stop", and the cursor
//!   passes that back to its own caller.
//! - In a function that returns an `Option`, `value?` returns `None` at once when `value` is
//!   `None`, the way an early `return null` would.

use crate::interval::SimpleInterval;
use crate::locus_iterator::AlignmentContext;
use crate::read_pileup::ReadPileup;
use htsjdk_bam::header::SamHeader;

/// `IntervalUtils.compareLocatables`: contig index in the dictionary, then start, then end.
///
/// A contig the dictionary lacks sorts after every known one here (`usize::MAX`), where the
/// reference's `compareContigs` throws `IllegalArgumentException` ("Can't do comparison because
/// Locatables' contigs not found in sequence dictionary"). The tuples are (contig, start, end).
fn compare_locatables(
    left: (&str, i32, i32),
    right: (&str, i32, i32),
    header: &SamHeader,
) -> std::cmp::Ordering {
    // `dictionary.getSequenceIndex(contig)`, a scan of the header's `@SQ` lines in order.
    let index = |contig: &str| {
        header
            .sequences
            .iter()
            .position(|s| s.name == contig)
            .unwrap_or(usize::MAX)
    };
    // Contig first, then start, then end, each deciding only on a tie of the ones before.
    index(left.0)
        .cmp(&index(right.0))
        .then(left.1.cmp(&right.1))
        .then(left.2.cmp(&right.2))
}

/// `IntervalLocusIterator`: each interval split into its single-base loci, in order.
///
/// The reference splits each interval with `new ShardedIntervalIterator(dummyList.iterator(), 1)`,
/// shards of one base.
pub fn interval_loci(intervals: &[SimpleInterval]) -> Vec<SimpleInterval> {
    let mut loci = Vec::new();
    // Interval by interval in the order given, and within one, every base from start to end:
    // the order the sharded iterator hands them over in.
    for interval in intervals {
        for position in interval.start..=interval.end {
            loci.push(SimpleInterval {
                contig: interval.contig.clone(),
                start: position,
                end: position,
            });
        }
    }
    loci
}

/// `IntervalOverlappingIterator`: the covered contexts that overlap the requested intervals.
///
/// The interval cursor only advances, as the source cursor does, so this is a merge of two sorted
/// streams rather than a containment test per context.
///
/// The reference's `advance()`, one step per pass of the inner `loop`:
///
/// ```java
/// if(currentInterval.overlaps(next)) {
///     // keep the next because it overlaps
///     return;
/// } else {
///     int comparison = IntervalUtils.compareLocatables(currentInterval, next, dictionary);
/// ```
///
/// A negative comparison takes the next interval, a positive one the next context. Zero cannot
/// happen, because equal locatables overlap. The `RejectedEmptyIntervalList` route is decided
/// before this is called; given no intervals, this keeps nothing.
pub fn overlapping<'a>(
    contexts: Vec<AlignmentContext<'a>>,
    intervals: &[SimpleInterval],
    header: &SamHeader,
) -> Vec<AlignmentContext<'a>> {
    let mut kept = Vec::new();
    let mut cursor = OverlapCursor::default();
    for context in contexts {
        match cursor.keeps(&context, intervals, header) {
            Some(true) => kept.push(context),
            Some(false) => {}
            // Out of intervals: the reference's `currentInterval == null` ends the iteration,
            // and every remaining context is dropped.
            None => return kept,
        }
    }
    kept
}

/// [`overlapping`]'s interval cursor, for contexts that come one at a time.
///
/// `IntervalOverlappingIterator`'s state alone: the interval it is on. The contexts arrive in
/// coordinate order and the intervals are sorted, so the cursor only ever moves forward, and a
/// context is kept exactly when [`overlapping`] would keep it.
#[derive(Debug, Default)]
pub struct OverlapCursor {
    /// `currentInterval`, as an index into the intervals each call is given.
    interval_index: usize,
}

impl OverlapCursor {
    /// Whether `context` overlaps the intervals, the cursor moved past those behind it; `None`
    /// once every interval is behind, where no later context can overlap one.
    ///
    /// The context is only borrowed: the caller keeps it, to hand on when the answer is `true`.
    pub fn keeps(
        &mut self,
        context: &AlignmentContext<'_>,
        intervals: &[SimpleInterval],
        header: &SamHeader,
    ) -> Option<bool> {
        loop {
            // `?` answers `None` once the index is past the last interval.
            let interval = intervals.get(self.interval_index)?;
            // The context as a one-base locatable, and the interval, for `compareLocatables`.
            let here = (context.contig.as_str(), context.position, context.position);
            let there = (interval.contig.as_str(), interval.start, interval.end);
            // `SimpleInterval.overlaps` against a one-base context.
            if interval.contig == context.contig
                && interval.start <= context.position
                && context.position <= interval.end
            {
                return Some(true);
            }
            // Not overlapping, so one is wholly before the other; which one decides what moves.
            match compare_locatables(there, here, header) {
                // The interval is behind the context: take the next interval.
                std::cmp::Ordering::Less => self.interval_index += 1,
                // The interval is ahead: drop this context and take the next one.
                _ => return Some(false),
            }
        }
    }
}

/// `IntervalAlignmentContextIterator`: one context per requested locus, empty where uncovered.
///
/// The reference fills an exhausted source with an empty context at the current locus
/// (`advanceAlignmentContext` calls `createEmptyAlignmentContext(currentInterval)`), and returns
/// that when it overlaps; the output is the same empty context the uncovered branch builds here.
pub fn with_empty_loci<'a>(
    contexts: Vec<AlignmentContext<'a>>,
    intervals: &[SimpleInterval],
    header: &SamHeader,
) -> Vec<AlignmentContext<'a>> {
    // One output context per requested locus, so the locus count is the exact capacity.
    let loci = interval_loci(intervals);
    let mut out = Vec::with_capacity(loci.len());
    // `currentAlignmentContext`: the next covered context, looked at before it is taken.
    let mut source = contexts.into_iter().peekable();

    for locus in loci {
        // `advanceAlignmentContextToCurrentInterval`: consume every covered context that sits
        // before this locus. They are dropped, not buffered.
        while let Some(context) = source.peek() {
            let here = (context.contig.as_str(), context.position, context.position);
            let there = (locus.contig.as_str(), locus.start, locus.end);
            if compare_locatables(there, here, header) == std::cmp::Ordering::Greater {
                source.next();
            } else {
                break;
            }
        }

        // `currentInterval.overlaps(currentAlignmentContext)`. `is_some_and` is false for an
        // exhausted source.
        let covered = source.peek().is_some_and(|context| {
            context.contig == locus.contig
                && locus.start <= context.position
                && context.position <= locus.end
        });
        if covered {
            out.push(source.next().expect("peeked"));
        } else {
            // `createEmptyAlignmentContext`: `new ReadPileup(interval)`, no elements.
            out.push(AlignmentContext {
                contig: locus.contig.clone(),
                position: locus.start,
                pileup: ReadPileup::new(&locus.contig, locus.start, Vec::new()),
            });
        }
    }
    out
}

/// [`with_empty_loci`] for contexts that come one at a time: the requested loci walked as the
/// covered contexts arrive, each one answered by its context or by an empty one.
///
/// The output is [`with_empty_loci`]'s, context for context: the locus walk is
/// `IntervalLocusIterator`'s, one base at a time through each interval in order, and each covered
/// context either answers its locus or, sitting between requested loci, is dropped. What changes
/// is that neither the contexts nor the loci are collected first, so a whole-genome walk that
/// emits empty loci does not hold a list of every base.
pub struct EmptyLociCursor<'i> {
    /// The requested intervals, walked in the order given.
    intervals: &'i [SimpleInterval],
    /// `intervals[interval]` is the one the next locus is in; past the end, none is left.
    interval: usize,
    /// The next locus's 1-based position within `intervals[interval]`.
    position: i32,
}

impl<'i> EmptyLociCursor<'i> {
    /// A cursor at the first base of the first interval; with no interval, at nothing.
    pub fn new(intervals: &'i [SimpleInterval]) -> Self {
        EmptyLociCursor {
            intervals,
            interval: 0,
            position: intervals.first().map_or(0, |interval| interval.start),
        }
    }

    /// The next requested locus, if any is left.
    ///
    /// `&mut self` because stepping off the end of one interval moves the cursor to the start of
    /// the next; the locus itself is consumed only by [`Self::advance`].
    fn peek(&mut self) -> Option<(&'i str, i32)> {
        // A loop: after stepping to the next interval, its first base is checked the same way.
        loop {
            let interval = self.intervals.get(self.interval)?;
            if self.position <= interval.end {
                return Some((interval.contig.as_str(), self.position));
            }
            // This interval is used up: the next one from its first base. Past the last
            // interval the position is never read again.
            self.interval += 1;
            self.position = self
                .intervals
                .get(self.interval)
                .map_or(0, |next| next.start);
        }
    }

    /// The locus [`Self::peek`] answered is done: the next base of the same interval.
    fn advance(&mut self) {
        self.position += 1;
    }

    /// Every locus `context` answers or passes, in order: the empty ones before it, then the
    /// context itself if it is the next locus; a context before the next locus answers none.
    /// `emit` returns false to stop, and so does this.
    pub fn take<'a>(
        &mut self,
        context: AlignmentContext<'a>,
        header: &SamHeader,
        emit: &mut dyn FnMut(AlignmentContext<'a>) -> bool,
    ) -> bool {
        // Each requested locus, until one is at or past the context.
        while let Some((contig, position)) = self.peek() {
            let here = (context.contig.as_str(), context.position, context.position);
            // Both are one base wide, so `compareLocatables` (contig, start, end) is equal only
            // when the locus is the context's own.
            match compare_locatables((contig, position, position), here, header) {
                // A requested locus no context covers: `createEmptyAlignmentContext` for it.
                std::cmp::Ordering::Less => {
                    self.advance();
                    if !emit(empty_context(contig, position)) {
                        return false;
                    }
                }
                // The context answers its own locus, and the cursor waits for the next context.
                std::cmp::Ordering::Equal => {
                    self.advance();
                    return emit(context);
                }
                // The context sits before the next requested locus: no locus asked for it, and
                // it is dropped, as `advanceAlignmentContextToCurrentInterval` drops it.
                std::cmp::Ordering::Greater => return true,
            }
        }
        // No locus is left: this context, and every later one, is past the intervals.
        true
    }

    /// The loci left after the last context, each an empty one.
    ///
    /// The reference's exhausted source: `advanceAlignmentContext` fills in an empty context at
    /// the current locus, so every remaining locus is answered by an empty one.
    pub fn finish<'a>(&mut self, emit: &mut dyn FnMut(AlignmentContext<'a>) -> bool) -> bool {
        while let Some((contig, position)) = self.peek() {
            self.advance();
            // An empty context per locus left; a `false` from `emit` stops the walk there.
            if !emit(empty_context(contig, position)) {
                return false;
            }
        }
        true
    }
}

/// `createEmptyAlignmentContext`: `new ReadPileup(interval)` at one base, no elements; the same
/// context [`with_empty_loci`] builds for an uncovered locus.
fn empty_context<'a>(contig: &str, position: i32) -> AlignmentContext<'a> {
    AlignmentContext {
        contig: contig.to_string(),
        position,
        pileup: ReadPileup::new(contig, position, Vec::new()),
    }
}

/// `AlignmentContextIteratorBuilder.createAlignmentContextIterator`, as a routing decision.
///
/// `areIntervalsSpecified` is `intervals != null`, so `Some(vec![])` is *specified* while `None` is
/// not. That distinction is the whole reason this is an enum rather than a slice.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Route {
    /// No intervals and no empty loci: the covered contexts, unfiltered.
    Unbounded,
    /// Intervals without empty loci: filtered to them.
    Overlapping,
    /// Empty loci: one context per requested locus.
    EmptyLoci,
    /// `Utils.nonEmpty` in `IntervalOverlappingIterator`'s constructor: intervals were specified
    /// as an empty list, and empty loci were not asked for.
    RejectedEmptyIntervalList,
}

/// Which iterator the builder returns.
///
/// ```java
/// if (emitEmptyLoci) {
/// ```
///
/// comes first, then `areIntervalsSpecified(finalIntervals)`, then the bare `libs`. The builder's
/// `validateEmitEmptyLociParameters` refusals are not decided here.
pub fn route(emit_empty_loci: bool, intervals: Option<&[SimpleInterval]>) -> Route {
    if emit_empty_loci {
        // With no intervals at all the builder substitutes the whole reference, so the route is
        // the same either way.
        return Route::EmptyLoci;
    }
    match intervals {
        // `libs` itself: every covered context, no interval in the way.
        None => Route::Unbounded,
        // `new IntervalOverlappingIterator(libs, intervals, dictionary)` refuses an empty list.
        Some([]) => Route::RejectedEmptyIntervalList,
        Some(_) => Route::Overlapping,
    }
}
