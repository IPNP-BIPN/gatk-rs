//! An assembly region traversal spread over threads (#1467): the loci are walked and the regions
//! called on every core, while what one region hands the next (the generator's draws, the
//! genotyping engine's memory) stays in order on the calling thread, and the output is written
//! behind it.

use crate::main_entry::Thrown;
use gatk_engine::assembly_region_walker::{RegionWalk, Step, WalkedWindow, WalkerError, Window};
use gatk_engine::java_random::JavaRandom;
use std::collections::{HashMap, VecDeque};
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::sync::{Condvar, Mutex, MutexGuard};

/// `RAYON_NUM_THREADS` when it is a positive count, else the cores: the one knob
/// `tools/coverage/thread_independence.py` turns, as for the Spark tools' BWA.
pub fn threads() -> usize {
    std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|text| text.parse().ok())
        .filter(|threads| *threads > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |count| count.get()))
}

/// The threads but this one, for a tool that runs on one: until they are dropped, the long
/// computations it meets are spread over them.
#[must_use]
pub fn idle_threads() -> Vec<gatk_engine::idle::Idle> {
    (1..threads()).map(|_| Default::default()).collect()
}

/// `work`, with what it hands out taken by `take` in order, on a thread of its own when there is
/// more than one.
pub fn write_behind<T: Send, O>(
    mut take: impl FnMut(T) + Send,
    work: impl FnOnce(&mut dyn FnMut(T)) -> O,
) -> O {
    if threads() <= 1 {
        return work(&mut take);
    }
    std::thread::scope(|scope| {
        let (sender, receiver) = std::sync::mpsc::sync_channel(256);
        let writer = scope.spawn(move || receiver.into_iter().for_each(take));
        // Only a writer that panicked is gone.
        let out = work(&mut |item| drop(sender.send(item)));
        drop(sender);
        if let Err(panic) = writer.join() {
            resume_unwind(panic);
        }
        out
    })
}

/// What `read` streams for each question, asked in turn, read ahead of `work` on a thread of its own
/// when there is more than one.
///
/// An exception thrown while an item is read takes that item's place, whatever the number of
/// threads: `work` meets it in its turn, and what fails before it is what the run ends with.
pub fn read_ahead<'r, Q: Clone + Send, T: Send + 'static, O>(
    read: impl Fn(&Q) -> Stream<'r, T> + Send,
    work: impl FnOnce(&dyn Fn(&Q) -> Stream<'r, T>) -> O,
) -> O {
    read_ahead_on(threads(), read, work)
}

/// Items as they are read, or why one cannot be.
pub type Stream<'r, T> = Box<dyn Iterator<Item = Result<T, Thrown>> + 'r>;

fn read_ahead_on<'r, Q: Clone + Send, T: Send + 'static, O>(
    threads: usize,
    read: impl Fn(&Q) -> Stream<'r, T> + Send,
    work: impl FnOnce(&dyn Fn(&Q) -> Stream<'r, T>) -> O,
) -> O {
    use std::sync::mpsc::{channel, sync_channel, SyncSender};
    /// How many are handed over at once, and how many times before the reader waits.
    const TOGETHER: usize = 256;
    const AHEAD: usize = 8;
    let read = move |question: &Q| -> Stream<'r, T> {
        let mut items = Thrown::catch(|| Ok(read(question)))
            .unwrap_or_else(|thrown| Box::new(std::iter::once(Err(thrown))));
        Box::new(std::iter::from_fn(move || {
            Thrown::catch(|| items.next().transpose()).transpose()
        }))
    };
    if threads <= 1 {
        return work(&read);
    }
    std::thread::scope(|scope| {
        let (ask, asked) = channel::<(Q, SyncSender<Vec<Result<T, Thrown>>>)>();
        let reader = scope.spawn(move || {
            for (question, answer) in asked {
                let mut stream = read(&question);
                loop {
                    let some: Vec<_> = stream.by_ref().take(TOGETHER).collect();
                    // The stream is over, or nobody reads it any more.
                    if some.is_empty() || answer.send(some).is_err() {
                        break;
                    }
                }
            }
        });
        // Only a reader that panicked, by a fault of the port's, is gone, and its streams end there.
        let out = work(&|question| {
            let (answer, stream) = sync_channel(AHEAD);
            let _ = ask.send((question.clone(), answer));
            Box::new(stream.into_iter().flatten())
        });
        drop(ask);
        if let Err(panic) = reader.join() {
            resume_unwind(panic);
        }
        out
    })
}

/// Jobs for the threads, answered in any order and taken back by number.
struct Board<J, R> {
    state: Mutex<State<J, R>>,
    /// A job came, or the end.
    jobs: Condvar,
    /// The answer the caller sleeps for came.
    answered: Condvar,
}

struct State<J, R> {
    jobs: VecDeque<(usize, J)>,
    answers: HashMap<usize, std::thread::Result<R>>,
    /// The threads asleep, so a job wakes one only when there is one.
    idle: usize,
    awaited: [Option<usize>; 2],
    /// The caller is gone: the jobs left are dropped, not worked.
    stop: bool,
}

/// Stops the threads when the caller leaves, by an error or a panic too.
struct StopOnDrop<'b, J, R>(&'b Board<J, R>);

impl<J, R> Drop for StopOnDrop<'_, J, R> {
    fn drop(&mut self) {
        self.0.lock().stop = true;
        self.0.jobs.notify_all();
    }
}

impl<J, R> Board<J, R> {
    fn new() -> Self {
        Board {
            state: Mutex::new(State {
                jobs: VecDeque::new(),
                answers: HashMap::new(),
                idle: 0,
                awaited: [None; 2],
                stop: false,
            }),
            jobs: Condvar::new(),
            answered: Condvar::new(),
        }
    }

    fn lock(&self) -> MutexGuard<'_, State<J, R>> {
        self.state.lock().expect("no job runs under the lock")
    }

    /// A thread's life: a job, its answer, the next one, under one lock each time.
    fn serve(&self, work: &impl Fn(J) -> R) {
        let mut state = self.lock();
        while !state.stop {
            let Some((number, job)) = state.jobs.pop_front() else {
                state.idle += 1;
                let idle = gatk_engine::idle::Idle::default();
                state = self.jobs.wait(state).expect("no job runs under the lock");
                drop(idle);
                state.idle -= 1;
                continue;
            };
            drop(state);
            let answer = catch_unwind(AssertUnwindSafe(|| work(job)));
            state = self.lock();
            state.answers.insert(number, answer);
            if state.awaited.contains(&Some(number)) {
                self.answered.notify_one();
            }
        }
    }

    fn put(&self, number: usize, job: J) {
        let mut state = self.lock();
        state.jobs.push_back((number, job));
        let wake = state.idle > 0;
        drop(state);
        if wake {
            self.jobs.notify_one();
        }
    }

    /// The answer to the first of `wanted` that has one, waited for. With `alone`, no thread
    /// serves: the jobs are worked here, in their order, until one answers. A panic in a job is
    /// resumed here.
    fn take(&self, wanted: [Option<usize>; 2], alone: Option<&dyn Fn(J) -> R>) -> R {
        let mut state = self.lock();
        loop {
            for number in wanted.iter().flatten() {
                if let Some(answer) = state.answers.remove(number) {
                    drop(state);
                    return answer.unwrap_or_else(|panic| resume_unwind(panic));
                }
            }
            if let Some(work) = alone {
                let (number, job) = state.jobs.pop_front().expect("what is wanted was put");
                drop(state);
                let answer = work(job);
                state = self.lock();
                state.answers.insert(number, Ok(answer));
            } else {
                state.awaited = wanted;
                state = (self.answered.wait(state)).expect("no job runs under the lock");
                state.awaited = [None; 2];
            }
        }
    }
}

/// Threads that work the jobs put to them, each answer taken when it is wanted.
pub struct Pool<'p, J, R> {
    board: &'p Board<J, R>,
    alone: Option<&'p dyn Fn(J) -> R>,
    put: std::cell::Cell<usize>,
}

/// A job put to a [`Pool`].
pub struct Ticket(usize);

impl<J, R> Pool<'_, J, R> {
    pub fn put(&self, job: J) -> Ticket {
        let number = self.put.replace(self.put.get() + 1);
        self.board.put(number, job);
        Ticket(number)
    }

    pub fn take(&self, ticket: Ticket) -> R {
        self.board.take([Some(ticket.0), None], self.alone)
    }
}

/// `body` with a pool of `threads` threads doing `work`; with one or none, the calling thread does
/// it when an answer is wanted.
pub fn with_pool<J: Send, R: Send, O>(
    threads: usize,
    work: impl Fn(J) -> R + Sync,
    body: impl FnOnce(&Pool<'_, J, R>) -> O,
) -> O {
    let alone: Option<&dyn Fn(J) -> R> = if threads <= 1 { Some(&work) } else { None };
    let board = Board::new();
    std::thread::scope(|scope| {
        let _stop = StopOnDrop(&board);
        if alone.is_none() {
            for _ in 0..threads {
                scope.spawn(|| board.serve(&work));
            }
        }
        body(&Pool {
            board: &board,
            alone,
            put: std::cell::Cell::new(0),
        })
    })
}

/// `work` over `jobs` on `threads` threads, each answer handed to `finish` in the jobs' order on the
/// calling thread, which also asks for the jobs, a few more than the threads are at.
pub fn each_in_order<J: Send, R: Send, E>(
    threads: usize,
    jobs: impl IntoIterator<Item = J>,
    work: impl Fn(J) -> R + Sync,
    mut finish: impl FnMut(R) -> Result<(), E>,
) -> Result<(), E> {
    let most = if threads <= 1 { 1 } else { 2 * threads };
    with_pool(threads, work, |pool| {
        let mut jobs = jobs.into_iter().fuse();
        let mut asked = VecDeque::new();
        loop {
            while asked.len() < most {
                let Some(job) = jobs.next() else { break };
                asked.push_back(pool.put(job));
            }
            let Some(next) = asked.pop_front() else {
                return Ok(());
            };
            finish(pool.take(next))?;
        }
    })
}

/// [`each_in_order`] for jobs that may fail to come, with `finish` on a thread of its own: jobs that
/// take a while to pull and answers that take a while to finish would, one after the other, hold up
/// the threads. The first failure of either ends it, once every answer before it is finished.
pub fn each_in_order_apart<J: Send, R: Send, E: Send>(
    threads: usize,
    jobs: impl Iterator<Item = Result<J, E>>,
    work: impl Fn(J) -> R + Sync,
    mut finish: impl FnMut(R) -> Result<(), E> + Send,
) -> Result<(), E> {
    let mut failed = false;
    let jobs = jobs.take_while(|job| !std::mem::replace(&mut failed, job.is_err()));
    let work = |job: Result<J, E>| job.map(&work);
    let mut finish = move |answer: Result<R, E>| finish(answer?);
    if threads <= 1 {
        return each_in_order(threads, jobs, work, finish);
    }
    std::thread::scope(|scope| {
        let (give, answers) = std::sync::mpsc::sync_channel(threads);
        let finisher = scope.spawn(move || answers.into_iter().try_for_each(&mut finish));
        // A finisher that failed takes no more answers, and no more jobs are pulled then.
        let _ = each_in_order(threads, jobs, work, |answer| give.send(answer));
        drop(give);
        (finisher.join()).unwrap_or_else(|panic| resume_unwind(panic))
    })
}

/// How many items that are little work each, such as reads, a thread takes at once.
const BATCH: usize = 128;

/// The items by [`BATCH`]es, an error after the last batch before it.
pub fn batches<T, E>(
    items: impl Iterator<Item = Result<T, E>>,
) -> impl Iterator<Item = Result<Vec<T>, E>> {
    let mut items = items.fuse();
    let mut failure = None;
    std::iter::from_fn(move || {
        let mut batch = Vec::new();
        while failure.is_none() && batch.len() < BATCH {
            match items.next() {
                Some(Ok(item)) => batch.push(item),
                Some(Err(error)) => failure = Some(error),
                None => break,
            }
        }
        match batch.is_empty() {
            true => failure.take().map(Err),
            false => Some(Ok(batch)),
        }
    })
}

/// Things that are costly to make and that one piece of work leaves for the next, so that there are
/// no more of them than threads.
pub struct Spares<T>(Mutex<Vec<T>>);

impl<T> Default for Spares<T> {
    fn default() -> Self {
        Spares(Mutex::default())
    }
}

impl<T> Spares<T> {
    pub fn take(&self, new: impl FnOnce() -> T) -> T {
        let spare = self.0.lock().expect("no panic holds it").pop();
        spare.unwrap_or_else(new)
    }

    pub fn put(&self, thing: T) {
        self.0.lock().expect("no panic holds it").push(thing);
    }

    pub fn with<R>(&self, new: impl FnOnce() -> T, work: impl FnOnce(&mut T) -> R) -> R {
        let mut thing = self.take(new);
        let result = work(&mut thing);
        self.put(thing);
        result
    }
}

/// An iterator any thread takes from, each item by its number.
pub struct Numbered<I> {
    /// The number of the next item.
    items: Mutex<(usize, I)>,
    taken: Condvar,
}

impl<I: Iterator> Numbered<I> {
    pub fn new(items: I) -> Self {
        Numbered {
            items: Mutex::new((0, items)),
            taken: Condvar::new(),
        }
    }

    /// The item of that number, which is taken once those before it are: a thread that waits needs
    /// others to ask for them.
    pub fn take(&self, number: usize) -> Option<I::Item> {
        /// Wakes the waiting threads even if the iterator panics, which ends them as well.
        struct Told<'t>(&'t Condvar);
        impl Drop for Told<'_> {
            fn drop(&mut self) {
                self.0.notify_all();
            }
        }
        let items = self.items.lock().expect("no iterator panics");
        let waited = (self.taken).wait_while(items, |(next, _)| *next != number);
        let mut items = waited.expect("no iterator panics");
        let _told = Told(&self.taken);
        items.0 += 1;
        items.1.next()
    }
}

enum Job<T> {
    Window(Window),
    Region(T),
}

enum Answer<A, S, P> {
    Window(WalkedWindow<A>, S),
    Region(P),
}

/// What a tool does at each step of [`call_regions`].
pub struct Stages<L, B, N, P, F> {
    /// A window walked, on any thread: each locus's answer, and what else was seen there.
    pub look: L,
    /// A window taken back ([`RegionWalk::take_back`]), in order, on the calling thread.
    pub take_back: B,
    /// The next region ([`RegionWalk::next_region`]) as `prepare` wants it, on the calling thread.
    pub next: N,
    /// A region's work, on any thread: no effect beyond its result.
    pub prepare: P,
    /// The rest of it, in order, on the calling thread, with the generator.
    pub finish: F,
}

/// Calls every region of `walk` on `threads` threads as one thread would: the generator is drawn
/// from by the downsampler and by `finish` in the reference's order.
///
/// The regions a failure comes after are finished first, whatever the number of threads: those
/// of the windows before the one that failed. `finish`'s own failure ends the run at its region.
pub fn call_regions<A, S, T, R, E>(
    walk: &mut RegionWalk<'_, '_>,
    threads: usize,
    random: &mut JavaRandom,
    mut stages: Stages<
        impl Fn(Window) -> (WalkedWindow<A>, S) + Sync,
        impl FnMut(&mut RegionWalk<'_, '_>, WalkedWindow<A>, S) -> Result<(), E>,
        impl FnMut(&mut RegionWalk<'_, '_>) -> Option<Result<T, E>>,
        impl Fn(T) -> R + Sync,
        impl FnMut(R, &mut JavaRandom) -> Result<(), E>,
    >,
) -> Result<(), E>
where
    A: Send,
    S: Send,
    T: Send,
    R: Send,
    E: From<WalkerError>,
{
    // Enough windows that the next regions are cut before the threads run out of these, and enough
    // regions that the others work on behind one that takes ten times as long as most.
    let (most_windows, most_regions) = match threads {
        0 | 1 => (1, 1),
        _ => (threads + 1, 8 * threads),
    };
    let (look, prepare) = (&stages.look, &stages.prepare);
    let work = |job: Job<T>| match job {
        Job::Window(window) => {
            let (walked, seen) = look(window);
            Answer::Window(walked, seen)
        }
        Job::Region(region) => Answer::Region(prepare(region)),
    };
    let alone: Option<&dyn Fn(_) -> _> = if threads <= 1 { Some(&work) } else { None };
    let board = Board::new();
    std::thread::scope(|scope| {
        let _stop = StopOnDrop(&board);
        if alone.is_none() {
            for _ in 0..threads {
                scope.spawn(|| board.serve(&work));
            }
        }
        let (mut windows, mut regions) = (VecDeque::new(), VecDeque::new());
        let mut number = 0;
        let mut put = |queue: &mut VecDeque<usize>, job| {
            board.put(number, job);
            queue.push_back(number);
            number += 1;
        };
        // What ended the walk, and whether the regions it cut may still be handed out.
        let (mut failure, mut whole) = (None, true);
        loop {
            let waiting = whole && walk.is_releasable();
            if waiting && regions.len() < most_regions {
                match (stages.next)(walk).expect("one is waiting") {
                    Ok(region) => put(&mut regions, Job::Region(region)),
                    // The regions handed out before it are still finished.
                    Err(error) => {
                        (failure, whole) = (Some(error), false);
                        windows.clear();
                    }
                }
                continue;
            }
            if failure.is_none() && windows.len() < most_windows {
                let quiet = windows.is_empty() && regions.is_empty();
                match walk.step(random) {
                    Ok(Step::Window(window)) => {
                        put(&mut windows, Job::Window(window));
                        continue;
                    }
                    Ok(step) if quiet && !walk.is_releasable() => match step {
                        Step::Draws => {
                            walk.draw(random);
                            continue;
                        }
                        _ => return Ok(()),
                    },
                    Ok(_) => {}
                    Err(error) => failure = Some(E::from(error)),
                }
            }
            // A window is taken back once every region before it is handed out, so a failure in it
            // comes after the same regions whatever the threads did first.
            let window = windows.front().copied().filter(|_| !waiting);
            let wanted = [regions.front().copied(), window];
            if wanted == [None; 2] {
                match failure {
                    Some(error) => return Err(error),
                    None => continue,
                }
            }
            match board.take(wanted, alone) {
                Answer::Region(prepared) => {
                    regions.pop_front();
                    (stages.finish)(prepared, random)?;
                }
                Answer::Window(walked, seen) => {
                    windows.pop_front();
                    if let Err(error) = (stages.take_back)(walk, walked, seen) {
                        (failure, whole) = (Some(error), false);
                        windows.clear();
                    }
                }
            }
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use gatk_engine::assembly_region_iterator::{ActivityAnswer, AssemblyRegionArgs};
    use gatk_engine::assembly_region_walker::{make_read_shards, Downsampler, WalkerReads};
    use gatk_engine::downsampling::positional_downsample_with;
    use gatk_engine::interval::SimpleInterval;
    use gatk_engine::java_exception;
    use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
    use htsjdk_bam::record::BamRecord;

    /// Reads every few bases, with piles the downsampler draws from.
    fn reads(random: &mut JavaRandom) -> Vec<BamRecord> {
        let mut out = Vec::new();
        let mut start = 1;
        while start < 19_000 {
            let pile = match random.next_int_bound(60) {
                0 => 6,
                _ => 1 + random.next_int_bound(3),
            };
            for _ in 0..pile {
                let mut tags = htsjdk_bam::tag::Tags::new();
                tags.insert(
                    htsjdk_bam::tag::Tag::new(b"RG"),
                    htsjdk_bam::tag::TagValue::Str("rg1".to_string()),
                );
                out.push(BamRecord {
                    read_name: format!("r{}", out.len()),
                    reference_index: 0,
                    alignment_start: start,
                    mapping_quality: 60,
                    read_bases: vec![b'A'; 50],
                    base_qualities: vec![30; 50],
                    cigar: htsjdk_bam::text_parse::parse_cigar("50M").expect("a cigar"),
                    tags,
                    ..Default::default()
                });
            }
            start += 1 + random.next_int_bound(12);
        }
        out
    }

    /// What a run hands out, in order, up to a failure at the locus `fail_at`. The regions draw
    /// from the generator, and `panic_at` makes the one there panic on its thread.
    fn run(threads: usize, fail_at: i32, panic_at: i32) -> (Vec<String>, Result<(), WalkerError>) {
        run_until(threads, fail_at, panic_at, usize::MAX)
    }

    /// [`run`], ended by `finish` itself after `most` regions.
    fn run_until(
        threads: usize,
        fail_at: i32,
        panic_at: i32,
        most: usize,
    ) -> (Vec<String>, Result<(), WalkerError>) {
        let mut header = SamHeader::default();
        header.sequences.push(SequenceRecord::new("chr1", 20_000));
        let mut group = ReadGroup::new("rg1");
        group.attributes.set("SM", "sample1");
        header.read_groups.push(group);
        let mut random = JavaRandom::new(7);
        let reads = reads(&mut random);
        let mut walker = WalkerReads::held(&reads, &header);
        walker.window = Some(700);
        let args = AssemblyRegionArgs {
            max_reads_per_alignment_start: 3,
            ..Default::default()
        };
        let shard = [SimpleInterval::new("chr1", 1, 20_000).unwrap()];
        let shards = make_read_shards(&shard, 100, &header).unwrap();
        let downsampler = Downsampler {
            exists: true,
            new_batch: &|_, previous, next| previous.alignment_start != next.alignment_start,
            run: &|reads, random| positional_downsample_with(reads, 3, random, false),
        };
        let mut walk = RegionWalk::new(&walker, shards, &args, &header, downsampler, true);
        let mut log = Vec::new();
        let outcome = call_regions(
            &mut walk,
            threads,
            &mut random,
            Stages {
                look: |window: Window| {
                    let mut failed = false;
                    let samples = [Some("sample1".to_string())];
                    let walked = window.walk(&samples, &header, &mut |locus, context| {
                        failed |= locus.start == fail_at;
                        let depth = context.map_or(0, |context| context.pileup.elements.len());
                        (f64::from(depth % 7 == 5), None)
                    });
                    (walked, failed)
                },
                take_back: |walk: &mut RegionWalk<'_, '_>, walked, failed| {
                    if failed {
                        return Err(WalkerError::Reads("failed".to_string()));
                    }
                    walk.take_back(walked, &mut |_, answer: ActivityAnswer| answer)
                },
                next: |walk: &mut RegionWalk<'_, '_>| walk.next_region(&|active| active),
                prepare: |mut region: gatk_engine::assembly_region_iterator::TraversedRegion| {
                    region.fill(&header).expect("the reads fit");
                    let span = region.region.span().clone();
                    assert!(!(span.start..=span.end).contains(&panic_at), "a region's");
                    // Uneven work.
                    let pause = (span.start * 7919) % 200;
                    std::thread::sleep(std::time::Duration::from_micros(pause as u64));
                    let names: Vec<String> = (region.region.reads().iter())
                        .map(|read| read.read_name.clone())
                        .collect();
                    format!("{}-{} {}", span.start, span.end, names.join(","))
                },
                finish: |region: String, random: &mut JavaRandom| {
                    if log.len() == most {
                        return Err(WalkerError::Reads("refused".to_string()));
                    }
                    log.push(format!("{region} next={}", random.next_int()));
                    Ok(())
                },
            },
        );
        (log, outcome)
    }

    #[test]
    fn any_number_of_threads_calls_what_one_does() {
        let (alone, outcome) = run(1, -1, -1);
        assert_eq!(outcome, Ok(()));
        assert!(alone.len() > 60, "{} regions", alone.len());
        for threads in [2, 7] {
            assert_eq!(run(threads, -1, -1), (alone.clone(), Ok(())), "{threads}");
        }
    }

    /// The regions before a failure are the same ones, and the first ones.
    #[test]
    fn a_failure_ends_every_run_at_the_same_region() {
        let (whole, _) = run(1, -1, -1);
        let (alone, outcome) = run(1, 9000, -1);
        assert_eq!(outcome, Err(WalkerError::Reads("failed".to_string())));
        assert!(!alone.is_empty() && alone[..] == whole[..alone.len()]);
        for threads in [2, 7] {
            assert_eq!(run(threads, 9000, -1), (alone.clone(), outcome.clone()));
        }
    }

    #[test]
    fn a_region_refused_in_turn_is_the_last() {
        let (whole, _) = run(1, -1, -1);
        for threads in [1, 2, 7] {
            let (log, outcome) = run_until(threads, -1, -1, 20);
            assert_eq!(outcome, Err(WalkerError::Reads("refused".to_string())));
            assert_eq!(log, whole[..20]);
        }
    }

    /// Streams longer than what is held, left before their end or empty, and asked for again.
    #[test]
    fn what_is_read_ahead_is_what_is_read() {
        let read = |from: &u32| -> Stream<'_, u32> { Box::new((*from..5_000).map(Ok)) };
        let asked = [(0, 5_000), (10, 3), (4_999, 9), (5_000, 1), (0, 4_000)];
        let ahead = read_ahead(read, |stream| {
            asked.map(|(from, most)| stream(&from).take(most).flatten().collect::<Vec<_>>())
        });
        let here = asked.map(|(from, most)| read(&from).take(most).flatten().collect::<Vec<_>>());
        assert_eq!(ahead, here);
    }

    /// A job that fails while the reader is already past an exception further on, and the exception
    /// alone.
    #[test]
    fn the_first_failure_wins_over_what_is_read_ahead() {
        let read = |_: &()| -> Stream<'_, u32> {
            Box::new((0..900).map(|item| match item {
                600 => java_exception::throw("java.lang.IllegalStateException", "read".to_string()),
                _ => Ok(item),
            }))
        };
        for threads in [1, 2, 8] {
            let run = |fails: u32| {
                let outcome = read_ahead_on(threads, read, |stream| {
                    let job = |item: Result<u32, Thrown>| {
                        std::thread::sleep(std::time::Duration::from_micros(20));
                        match item? {
                            item if item == fails => Err(Thrown::user("region")),
                            _ => Ok(()),
                        }
                    };
                    each_in_order(threads, stream(&()), job, |answer| answer)
                });
                outcome.expect_err("one fails").message
            };
            assert_eq!(run(590).as_deref(), Some("region"), "{threads}");
            assert_eq!(run(610).as_deref(), Some("read"), "{threads}");
        }
    }

    #[test]
    fn answers_come_in_the_jobs_order_up_to_a_failure() {
        for threads in [1, 2, 5] {
            let mut seen = Vec::new();
            let outcome = each_in_order(
                threads,
                0..200u64,
                |job| {
                    std::thread::sleep(std::time::Duration::from_micros(job * 7919 % 90));
                    job * job
                },
                |answer| {
                    seen.push(answer);
                    if answer == 150 * 150 {
                        return Err("150");
                    }
                    Ok(())
                },
            );
            assert_eq!(outcome, Err("150"));
            assert_eq!(seen, (0..=150u64).map(|job| job * job).collect::<Vec<_>>());
        }
    }

    /// Batches or single items, finished on a thread of its own or not: the items finished are those
    /// before the first failure of either side.
    #[test]
    fn finishing_apart_ends_at_the_first_failure() {
        let last = 3 * BATCH + 7;
        for (refused, pulled, ends) in [
            (usize::MAX, usize::MAX, None),
            (BATCH + 1, usize::MAX, Some("refused")),
            (usize::MAX, BATCH + 1, Some("pulled")),
            (2 * BATCH, 2 * BATCH + 1, Some("refused")),
            (40, 41, Some("refused")),
        ] {
            for threads in [1, 3] {
                let items = (0..last).map(|item| match item == pulled {
                    true => Err("pulled"),
                    false => Ok(item),
                });
                let mut finished = Vec::new();
                let mut finish = |batch: Vec<usize>| {
                    batch.into_iter().try_for_each(|item| {
                        if item == refused {
                            return Err("refused");
                        }
                        finished.push(item);
                        Ok(())
                    })
                };
                let outcome =
                    each_in_order_apart(threads, batches(items), |batch| batch, &mut finish);
                assert_eq!(outcome.err(), ends);
                let expected = last.min(refused).min(pulled);
                assert_eq!(finished, (0..expected).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn a_numbered_item_is_the_same_on_any_thread() {
        for threads in [1, 3] {
            let items = Numbered::new((0..500u32).map(|item| item * 3));
            let mut seen = Vec::new();
            let outcome: Result<(), ()> = each_in_order(
                threads,
                0..510,
                |number| (number, items.take(number)),
                |taken| {
                    seen.push(taken);
                    Ok(())
                },
            );
            assert_eq!(outcome, Ok(()));
            let expected = (0..510).map(|number| (number, (0..500).nth(number).map(|n| n * 3)));
            assert_eq!(seen, expected.collect::<Vec<_>>());
        }
    }

    #[test]
    fn a_panic_in_a_numbered_iterator_reaches_the_caller() {
        let items = Numbered::new((0..9).inspect(|item| assert_ne!(*item, 4, "an item's")));
        let caught = catch_unwind(AssertUnwindSafe(|| {
            each_in_order(4, 0..9, |number| items.take(number), |_| Ok::<(), ()>(()))
        }));
        assert!(caught.is_err());
    }

    #[test]
    fn a_panic_on_a_thread_reaches_the_caller() {
        for threads in [1, 4] {
            assert!(catch_unwind(|| run(threads, -1, 5000)).is_err());
        }
    }
}
