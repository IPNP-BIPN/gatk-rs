//! HaplotypeCaller's and Mutect2's regions called on several threads, their results taken in
//! region order (docs/hc-m2-threads.md).

use std::collections::BTreeMap;
use std::sync::{mpsc, Mutex};

/// The worker threads: `RAYON_NUM_THREADS`, the knob bwa-mem4's pool already reads
/// (docs/spark-parallel.md), else every core.
pub fn threads() -> usize {
    std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|text| text.parse().ok())
        .filter(|threads: &usize| *threads > 0)
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |count| count.get()))
}

/// `GATK_RS_REGION_CHECK`: each region a worker called is called again on the calling thread and
/// the two must agree, and the count of regions called again is printed to standard error. The
/// gate runs it (`tools/coverage/thread_independence.py --window`).
pub fn checking() -> bool {
    std::env::var_os("GATK_RS_REGION_CHECK").is_some()
}

/// Under [`checking`]: a worker's result, which its region's own call on the calling thread must
/// equal when the worker read nothing it could not see.
pub fn check<T: std::fmt::Debug>(worker: &T, again: &T, independent: bool) {
    if independent {
        assert_eq!(
            format!("{worker:?}"),
            format!("{again:?}"),
            "a region called on a worker differs from its call here"
        );
    }
}

/// Regions handed out and not yet committed, per thread: what bounds memory, whatever the core
/// count, to that many regions' reads and results.
pub const IN_FLIGHT_PER_THREAD: usize = 2;

/// Runs `work` over `inputs` on `threads` workers and hands each result to `commit` in the order
/// of `inputs`, which is drawn on the calling thread. At most `IN_FLIGHT_PER_THREAD * threads`
/// inputs are out at once. The first error, of an input or of a commit, in input order, ends it:
/// what came before it is committed and nothing after it is.
pub fn ordered<I, T, E>(
    threads: usize,
    mut inputs: impl Iterator<Item = Result<I, E>>,
    work: impl Fn(I) -> T + Sync,
    mut commit: impl FnMut(T) -> Result<(), E>,
) -> Result<(), E>
where
    I: Send,
    T: Send,
{
    let window = IN_FLIGHT_PER_THREAD * threads.max(1);
    let (task_tx, task_rx) = mpsc::channel::<(usize, I)>();
    let task_rx = Mutex::new(task_rx);
    std::thread::scope(|scope| {
        // Dropped as this returns, which lets the workers go.
        let task_tx = task_tx;
        let (done_tx, done_rx) = mpsc::channel();
        for _ in 0..threads.max(1) {
            let (task_rx, work, done_tx) = (&task_rx, &work, done_tx.clone());
            scope.spawn(move || loop {
                let next = task_rx.lock().expect("the task queue").recv();
                let Ok((index, input)) = next else { break };
                // A panic goes back to the caller, which re-raises it, rather than leaving it
                // waiting on a result that never comes.
                let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| work(input)));
                if done_tx.send((index, result)).is_err() {
                    break;
                }
            });
        }
        drop(done_tx);
        let (mut sent, mut next) = (0usize, 0usize);
        let mut ready = BTreeMap::new();
        let mut stop: Option<E> = None;
        loop {
            while stop.is_none() && sent - next < window {
                match inputs.next() {
                    Some(Ok(input)) => {
                        task_tx
                            .send((sent, input))
                            .expect("the workers outlive the queue");
                        sent += 1;
                    }
                    Some(Err(error)) => stop = Some(error),
                    None => break,
                }
            }
            if next == sent {
                return stop.map_or(Ok(()), Err);
            }
            while !ready.contains_key(&next) {
                let (index, result) = done_rx.recv().expect("a worker per task");
                ready.insert(index, result);
            }
            match ready.remove(&next).expect("just received") {
                Ok(result) => commit(result)?,
                Err(panic) => std::panic::resume_unwind(panic),
            }
            next += 1;
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn commits_in_input_order_whatever_finishes_first() {
        let mut seen = Vec::new();
        let inputs = (0..200u64).map(Ok::<_, ()>);
        ordered(
            8,
            inputs,
            |i| {
                // Later inputs finish first.
                std::thread::sleep(std::time::Duration::from_micros(200 - i));
                i * 2
            },
            |value| {
                seen.push(value);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(seen, (0..200).map(|i| i * 2).collect::<Vec<_>>());
    }

    #[test]
    fn an_input_error_comes_after_everything_before_it() {
        let mut seen = Vec::new();
        let inputs = (0..10).map(|i| if i == 6 { Err(i) } else { Ok(i) });
        let result = ordered(
            3,
            inputs,
            |i| i,
            |value| {
                seen.push(value);
                Ok(())
            },
        );
        assert_eq!(result, Err(6));
        assert_eq!(seen, vec![0, 1, 2, 3, 4, 5]);
    }

    #[test]
    fn a_commit_error_stops_the_commits() {
        let mut seen = Vec::new();
        let result = ordered(
            4,
            (0..50).map(Ok),
            |i| i,
            |value| {
                if value == 7 {
                    return Err(value);
                }
                seen.push(value);
                Ok(())
            },
        );
        assert_eq!(result, Err(7));
        assert_eq!(seen, (0..7).collect::<Vec<_>>());
    }
}
