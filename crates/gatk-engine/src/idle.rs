//! What a thread pool's idle threads do meanwhile: parts of the long computation another is at.

use std::sync::atomic::{AtomicIsize, Ordering};
use std::sync::Mutex;

/// The threads with nothing to do, less those that compute a part in their place.
static IDLE: AtomicIsize = AtomicIsize::new(0);

/// Counts for `by` until it is dropped.
struct Counted(isize);

impl Drop for Counted {
    fn drop(&mut self) {
        IDLE.fetch_sub(self.0, Ordering::Relaxed);
    }
}

/// Kept by a thread of a pool while it has nothing to do.
#[must_use]
pub struct Idle(#[allow(dead_code)] Counted);

impl Default for Idle {
    fn default() -> Self {
        IDLE.fetch_add(1, Ordering::Relaxed);
        Idle(Counted(1))
    }
}

/// The place of an idle thread, if there is one.
fn place() -> Option<Counted> {
    let taken = IDLE.fetch_update(Ordering::Relaxed, Ordering::Relaxed, |idle| {
        (idle > 0).then(|| idle - 1)
    });
    // Made only for a place that was taken: dropping it gives one back.
    taken.is_ok().then(|| Counted(-1))
}

/// `work` on each of `parts`, in their order, here and in the place of the threads that are idle or
/// become so meanwhile: a part is worth starting a thread for, a few milliseconds.
pub fn spread<T: Send, R: Send>(
    parts: impl ExactSizeIterator<Item = T> + Send,
    work: impl Fn(T) -> R + Sync,
) -> Vec<R> {
    if parts.len() < 2 {
        return parts.map(work).collect();
    }
    let parts = Mutex::new(parts.enumerate());
    let done = Mutex::new(Vec::new());
    // Computes the next part, if one is left.
    let one = || {
        let (number, part) = parts.lock().expect("no part is made twice").next()?;
        let answer = work(part);
        done.lock().expect("a push").push((number, answer));
        Some(())
    };
    let one = &one;
    std::thread::scope(|scope| loop {
        let left = parts.lock().expect("no part is made twice").len();
        // This thread takes one of them.
        for taken in (1..left).map_while(|_| place()) {
            scope.spawn(move || {
                let _taken = taken;
                while one().is_some() {}
            });
        }
        if one().is_none() {
            break;
        }
    });
    let mut done = done.into_inner().expect("a push");
    done.sort_unstable_by_key(|(number, _)| *number);
    done.into_iter().map(|(_, answer)| answer).collect()
}

/// How many of `count` things of `cells` cells in all make a part of about `size` cells.
pub fn part(count: usize, cells: usize, size: usize) -> usize {
    count.div_ceil((cells / size).max(1)).max(1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn the_answers_are_in_the_parts_order_whoever_computes_them() {
        for idle in [0, 3] {
            let _idle: Vec<Idle> = (0..idle).map(|_| Idle::default()).collect();
            for count in [0, 1, 2, 40] {
                let answers = spread((0..count).map(|part| part * 7), |part| {
                    std::thread::sleep(std::time::Duration::from_micros(200));
                    (part + 1, std::thread::current().id())
                });
                let (answers, threads): (Vec<_>, HashSet<_>) = answers.into_iter().unzip();
                assert_eq!(
                    answers,
                    (0..count).map(|part| part * 7 + 1).collect::<Vec<_>>()
                );
                // This one, and no more than there are places.
                assert!(threads.len() <= 1 + idle, "{threads:?} for {idle}");
            }
        }
        assert_eq!(
            (part(100, 1000, 10), part(100, 19, 10), part(0, 0, 10)),
            (1, 100, 1)
        );
    }
}
