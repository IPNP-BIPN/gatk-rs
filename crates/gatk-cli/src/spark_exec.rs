//! The Spark tools' two schedulers, over one stage graph.
//!
//! A tool written for this module is a driver and a set of stages. A stage is a pure function of
//! the tool's command line, a blob the driver computed, a partition index and that partition's
//! input; what it emits is frames, each sent to a partition of the next stage or back to the
//! driver. The driver only ever sees the frames sent back to it.
//!
//! * Locally (`local`, `local[N]`, `local[*]`) the stages run on N threads in this process, and a
//!   shuffle is a buffer per (target, source) pair.
//! * Under `spark-submit` the driver runs as a child of `GatkRsBridge`, a small JVM program that is
//!   the Spark driver. For each stage it runs one Spark task per partition, which starts this
//!   binary again in task mode and pipes the partition through it; the frames are shuffled by
//!   Spark with an identity partitioner on the target this side computed.
//!
//! The layout never depends on the scheduler: a reduce-side task sees its input grouped by source
//! partition in source order, which is the order a local Spark master fetches it in, whatever
//! order the cluster delivered it. So the output is the same at any thread count and whichever
//! executor ran a task.

use std::io::{BufReader, BufWriter, Read, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use super::{Failure, Thrown, PORT_FAILURE};

/// Where a stage's frame goes: a partition of the next stage, or the driver.
pub(crate) const TO_DRIVER: i32 = -1;

/// The environment variable that puts this binary in task mode, set by the bridge.
const TASK_ENV: &str = "GATK_RS_SPARK_TASK";
/// The environment variable holding the bridge's port, set for the driver it starts.
const BRIDGE_ENV: &str = "GATK_RS_SPARK_BRIDGE";
/// The size a task's frames for one target are sent in.
const CHUNK: usize = 4 << 20;

/// A stage's body: `(stage, blob, partition, inputs, emit)`. Each input (two for a zip, else one)
/// is one buffer per source partition, in source order, each a run of frames ([`frames`]).
pub(crate) type Tasks<'a> = dyn Fn(&str, &[u8], usize, &[Vec<&[u8]>], &mut dyn FnMut(i32, &[u8])) -> Result<(), Thrown>
    + Sync
    + 'a;

/// The frames of one input, sources in order.
pub(crate) fn input_frames<'b>(input: &'b [&'b [u8]]) -> impl Iterator<Item = &'b [u8]> {
    input.iter().flat_map(|buffer| frames(buffer))
}

/// The frames of one buffer: a little-endian length, then that many bytes.
pub(crate) fn frames(buffer: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut at = 0;
    std::iter::from_fn(move || {
        if at >= buffer.len() {
            return None;
        }
        let length = u32::from_le_bytes(buffer[at..at + 4].try_into().unwrap()) as usize;
        let frame = &buffer[at + 4..at + 4 + length];
        at += 4 + length;
        Some(frame)
    })
}

fn push_frame(buffer: &mut Vec<u8>, frame: &[u8]) {
    buffer.extend_from_slice(&(frame.len() as u32).to_le_bytes());
    buffer.extend_from_slice(frame);
}

/// A shuffled dataset: the partitions of the next stage.
pub(crate) enum Dataset {
    /// `[target][source]`: the frames each source sent each target.
    Local(Vec<Vec<Vec<u8>>>),
    /// An RDD the bridge holds.
    Remote { id: i32, partitions: usize },
}

impl Dataset {
    pub(crate) fn partitions(&self) -> usize {
        match self {
            Dataset::Local(partitions) => partitions.len(),
            Dataset::Remote { partitions, .. } => *partitions,
        }
    }
}

/// What a stage runs over: one task per descriptor, or the partitions of a dataset, kept for a
/// later stage or consumed by this one, or two datasets of as many partitions zipped.
pub(crate) enum Input<'d> {
    Tasks(Vec<Vec<u8>>),
    Data(&'d Dataset),
    Consume(Dataset),
    Zip(&'d Dataset, Dataset),
}

/// What a stage gives back: its shuffled output, if it has one, and the frames sent to the
/// driver, each with the partition that sent it, in partition order.
pub(crate) struct Output {
    pub(crate) data: Option<Dataset>,
    pub(crate) collected: Vec<(usize, Vec<u8>)>,
}

enum Scheduler {
    Local(usize),
    Bridge(
        BufReader<std::net::TcpStream>,
        BufWriter<std::net::TcpStream>,
    ),
}

/// The driver's handle on the scheduler.
pub(crate) struct Cluster<'a> {
    tasks: &'a Tasks<'a>,
    scheduler: Scheduler,
}

/// Whether the bridge started this process, as its driver or as a task.
pub(crate) fn on_cluster() -> bool {
    std::env::var_os(BRIDGE_ENV).is_some() || std::env::var_os(TASK_ENV).is_some()
}

/// `spark-submit`s this command line to `master`, in client mode, through the bridge jar, with the
/// tool's `--conf` properties. Returns only if it cannot start it.
///
/// spark-submit is `$SPARK_SUBMIT`, else `$SPARK_HOME/bin/spark-submit`, else the one on the path;
/// the jar is `$GATK_RS_SPARK_BRIDGE_JAR`, else `gatk-rs-spark-bridge.jar` beside this binary.
pub(crate) fn submit(master: &str, properties: &[String]) -> Thrown {
    use std::os::unix::process::CommandExt;
    let exe = match std::env::current_exe().and_then(std::fs::canonicalize) {
        Ok(exe) => exe,
        Err(error) => return bridge_failure(&format!("cannot find this binary: {error}")),
    };
    let jar = std::env::var_os("GATK_RS_SPARK_BRIDGE_JAR")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| exe.with_file_name("gatk-rs-spark-bridge.jar"));
    if !jar.is_file() {
        return bridge_failure(&format!(
            "no bridge jar at {}; set GATK_RS_SPARK_BRIDGE_JAR",
            jar.display()
        ));
    }
    let spark_submit = std::env::var_os("SPARK_SUBMIT")
        .map(std::path::PathBuf::from)
        .or_else(|| {
            std::env::var_os("SPARK_HOME")
                .map(|home| std::path::Path::new(&home).join("bin/spark-submit"))
        })
        .unwrap_or_else(|| "spark-submit".into());
    let mut command = std::process::Command::new(&spark_submit);
    command.args([
        "--master",
        master,
        "--deploy-mode",
        "client",
        "--class",
        "org.gatkrs.spark.Bridge",
    ]);
    for property in properties {
        command.args(["--conf", property]);
    }
    command
        .arg(&jar)
        .arg(&exe)
        .args(std::env::args_os().skip(1));
    let error = command.exec();
    bridge_failure(&format!("cannot run {}: {error}", spark_submit.display()))
}

/// The threads a local master gives: `local` is one, `local[N]` and `local[N,F]` are N, and
/// `local[*]` is the machine's.
pub(crate) fn local_threads(master: &str) -> usize {
    let all = || std::thread::available_parallelism().map_or(1, |count| count.get());
    let inside = master
        .strip_prefix("local[")
        .and_then(|rest| rest.strip_suffix(']'))
        .map(|inside| inside.split(',').next().unwrap_or(inside));
    match inside {
        None => 1,
        Some("*") => all(),
        Some(count) => count.parse().unwrap_or(1).max(1),
    }
}

/// Runs a tool's stage graph: in task mode, serves the one task the bridge piped in and exits;
/// otherwise runs `driver` over the scheduler the master asks for.
pub(crate) fn run<T>(
    master: &str,
    tasks: &Tasks,
    driver: impl FnOnce(&mut Cluster) -> Result<T, Thrown>,
) -> Result<T, Thrown> {
    if std::env::var_os(TASK_ENV).is_some() {
        let status = match serve_task(tasks) {
            Ok(()) => 0,
            Err(error) => {
                eprintln!("gatk-rs task failed: {error}");
                3
            }
        };
        let _ = std::io::stdout().flush();
        std::process::exit(status);
    }
    let scheduler = match std::env::var(BRIDGE_ENV) {
        Ok(port) => {
            let stream = std::net::TcpStream::connect(("127.0.0.1", port.parse().unwrap_or(0)))
                .map_err(|error| bridge_failure(&format!("cannot reach the bridge: {error}")))?;
            Scheduler::Bridge(
                BufReader::new(
                    stream
                        .try_clone()
                        .map_err(|e| bridge_failure(&e.to_string()))?,
                ),
                BufWriter::new(stream),
            )
        }
        Err(_) => Scheduler::Local(local_threads(master)),
    };
    let mut cluster = Cluster { tasks, scheduler };
    let result = driver(&mut cluster);
    if let Scheduler::Bridge(_, writer) = &mut cluster.scheduler {
        let _ = writer.write_all(&[0]).and_then(|()| writer.flush());
    }
    result
}

fn bridge_failure(message: &str) -> Thrown {
    Thrown::non_user(
        PORT_FAILURE,
        format!("Spark bridge: {message}. This message is the port's own and not GATK's."),
    )
}

/// A task's failure, as a frame to the driver: the class, the kind and the message.
fn encode_failure(error: &Thrown) -> Vec<u8> {
    let kind = match error.failure {
        Failure::User => 0u8,
        Failure::CommandLine => 1,
        Failure::PicardNonZero => 2,
        Failure::OutOfMemory => 3,
        Failure::Other => 4,
    };
    let mut out = vec![1u8, kind];
    out.extend_from_slice(error.exception.as_bytes());
    out.push(0);
    if let Some(message) = &error.message {
        out.extend_from_slice(message.as_bytes());
    }
    out
}

fn decode_failure(frame: &[u8]) -> Thrown {
    let failure = match frame[1] {
        0 => Failure::User,
        1 => Failure::CommandLine,
        2 => Failure::PicardNonZero,
        3 => Failure::OutOfMemory,
        _ => Failure::Other,
    };
    let rest = &frame[2..];
    let split = rest.iter().position(|b| *b == 0).unwrap_or(rest.len());
    let exception: &'static str = Box::leak(
        String::from_utf8_lossy(&rest[..split])
            .into_owned()
            .into_boxed_str(),
    );
    let message = rest
        .get(split + 1..)
        .map(|m| String::from_utf8_lossy(m).into_owned());
    Thrown {
        failure,
        exception,
        message,
    }
}

impl Cluster<'_> {
    /// Runs stage `name` over `input`, shuffling what it emits into `partitions` partitions
    /// (none: the stage only reports to the driver).
    pub(crate) fn stage(
        &mut self,
        name: &str,
        blob: &[u8],
        input: Input,
        partitions: usize,
    ) -> Result<Output, Thrown> {
        let consumed: Vec<i32> = match &input {
            Input::Consume(Dataset::Remote { id, .. })
            | Input::Zip(_, Dataset::Remote { id, .. }) => {
                vec![*id]
            }
            _ => Vec::new(),
        };
        let output = match &mut self.scheduler {
            Scheduler::Local(threads) => {
                local_stage(self.tasks, *threads, name, blob, input, partitions)?
            }
            Scheduler::Bridge(reader, writer) => {
                bridge_stage(reader, writer, name, blob, input, partitions)
                    .map_err(|error| bridge_failure(&error.to_string()))?
            }
        };
        // Driver frames carry a tag: 0 for the stage's own, 1 for a task's failure, which the
        // lowest failing partition reports.
        let mut collected = Vec::with_capacity(output.collected.len());
        for (partition, frame) in output.collected {
            if frame.first() == Some(&1) {
                return Err(decode_failure(&frame));
            }
            collected.push((partition, frame[1..].to_vec()));
        }
        for id in consumed {
            self.release(Dataset::Remote { id, partitions: 0 });
        }
        Ok(Output {
            data: output.data,
            collected,
        })
    }

    /// Lets the bridge forget a dataset no stage will read again.
    pub(crate) fn release(&mut self, data: Dataset) {
        if let (Scheduler::Bridge(_, writer), Dataset::Remote { id, .. }) =
            (&mut self.scheduler, data)
        {
            let _ = writer
                .write_all(&[2])
                .and_then(|()| writer.write_all(&id.to_be_bytes()));
        }
    }
}

/// One task, wherever it runs: its frames, each target's in a buffer, and the driver's.
struct TaskOutput {
    targets: Vec<Vec<u8>>,
    driver: Vec<u8>,
}

fn run_task(
    tasks: &Tasks,
    name: &str,
    blob: &[u8],
    partition: usize,
    input: &[Vec<&[u8]>],
    partitions: usize,
) -> TaskOutput {
    let mut output = TaskOutput {
        targets: vec![Vec::new(); partitions],
        driver: Vec::new(),
    };
    let mut frame = Vec::new();
    let result = tasks(name, blob, partition, input, &mut |target, bytes| {
        if target == TO_DRIVER {
            frame.clear();
            frame.push(0);
            frame.extend_from_slice(bytes);
            push_frame(&mut output.driver, &frame);
        } else {
            push_frame(&mut output.targets[target as usize], bytes);
        }
    });
    if let Err(error) = result {
        // What the task sent before failing goes nowhere: the stage fails.
        output.targets.iter_mut().for_each(Vec::clear);
        output.driver.clear();
        push_frame(&mut output.driver, &encode_failure(&error));
    }
    output
}

fn local_stage(
    tasks: &Tasks,
    threads: usize,
    name: &str,
    blob: &[u8],
    input: Input,
    partitions: usize,
) -> Result<Output, Thrown> {
    /// One input of a task: kept by the caller, or taken when the task runs so it is freed as
    /// soon as the task is done.
    enum Part<'d> {
        Kept(&'d [Vec<Vec<u8>>]),
        Taken(Vec<Mutex<Option<Vec<Vec<u8>>>>>),
    }
    fn local(data: &Dataset) -> &[Vec<Vec<u8>>] {
        match data {
            Dataset::Local(data) => data.as_slice(),
            Dataset::Remote { .. } => unreachable!("a local stage over a bridge dataset"),
        }
    }
    let taken = |data: Dataset| match data {
        Dataset::Local(data) => Part::Taken(
            data.into_iter()
                .map(|sources| Mutex::new(Some(sources)))
                .collect(),
        ),
        Dataset::Remote { .. } => unreachable!("a local stage over a bridge dataset"),
    };
    let parts: Vec<Part> = match input {
        Input::Tasks(descriptors) => vec![Part::Taken(
            descriptors
                .into_iter()
                .map(|descriptor| {
                    let mut buffer = Vec::new();
                    push_frame(&mut buffer, &descriptor);
                    Mutex::new(Some(vec![buffer]))
                })
                .collect(),
        )],
        Input::Data(data) => vec![Part::Kept(local(data))],
        Input::Consume(data) => vec![taken(data)],
        Input::Zip(kept, data) => vec![Part::Kept(local(kept)), taken(data)],
    };
    let count = match &parts[0] {
        Part::Kept(data) => data.len(),
        Part::Taken(data) => data.len(),
    };
    let results: Vec<Mutex<Option<TaskOutput>>> = (0..count).map(|_| Mutex::new(None)).collect();
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..threads.min(count).max(1) {
            scope.spawn(|| loop {
                let partition = next.fetch_add(1, Ordering::Relaxed);
                if partition >= count {
                    break;
                }
                let owned: Vec<Vec<Vec<u8>>> = parts
                    .iter()
                    .map(|part| match part {
                        Part::Kept(_) => Vec::new(),
                        Part::Taken(data) => {
                            data[partition].lock().unwrap().take().unwrap_or_default()
                        }
                    })
                    .collect();
                let borrowed: Vec<Vec<&[u8]>> = parts
                    .iter()
                    .zip(&owned)
                    .map(|(part, owned)| match part {
                        Part::Kept(data) => data[partition].iter().map(Vec::as_slice).collect(),
                        Part::Taken(_) => owned.iter().map(Vec::as_slice).collect(),
                    })
                    .collect();
                let output = run_task(tasks, name, blob, partition, &borrowed, partitions);
                drop(borrowed);
                drop(owned);
                *results[partition].lock().unwrap() = Some(output);
            });
        }
    });
    let mut data: Vec<Vec<Vec<u8>>> = (0..partitions).map(|_| Vec::with_capacity(count)).collect();
    let mut collected = Vec::new();
    for (partition, result) in results.into_iter().enumerate() {
        let output = result.into_inner().unwrap().expect("every task ran");
        for frame in frames(&output.driver) {
            collected.push((partition, frame.to_vec()));
        }
        for (target, buffer) in output.targets.into_iter().enumerate() {
            data[target].push(buffer);
        }
    }
    Ok(Output {
        data: (partitions > 0).then_some(Dataset::Local(data)),
        collected,
    })
}

// The wire, in Java's `DataOutputStream` order: big-endian ints and `writeUTF` strings.

fn write_int(out: &mut impl Write, value: i32) -> std::io::Result<()> {
    out.write_all(&value.to_be_bytes())
}

fn write_bytes(out: &mut impl Write, bytes: &[u8]) -> std::io::Result<()> {
    write_int(out, bytes.len() as i32)?;
    out.write_all(bytes)
}

fn write_utf(out: &mut impl Write, text: &str) -> std::io::Result<()> {
    out.write_all(&(text.len() as u16).to_be_bytes())?;
    out.write_all(text.as_bytes())
}

fn read_int(input: &mut impl Read) -> std::io::Result<i32> {
    let mut bytes = [0u8; 4];
    input.read_exact(&mut bytes)?;
    Ok(i32::from_be_bytes(bytes))
}

fn read_bytes(input: &mut impl Read) -> std::io::Result<Vec<u8>> {
    let length = read_int(input)?;
    let mut bytes = vec![0u8; length.max(0) as usize];
    input.read_exact(&mut bytes)?;
    Ok(bytes)
}

fn read_utf(input: &mut impl Read) -> std::io::Result<String> {
    let mut length = [0u8; 2];
    input.read_exact(&mut length)?;
    let mut bytes = vec![0u8; u16::from_be_bytes(length) as usize];
    input.read_exact(&mut bytes)?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// A stage's frame on the wire carries the partition that sent it, so the far side can put a
/// reduce task's input back in source order.
fn bridge_stage(
    reader: &mut impl Read,
    writer: &mut impl Write,
    name: &str,
    blob: &[u8],
    input: Input,
    partitions: usize,
) -> std::io::Result<Output> {
    writer.write_all(&[1])?;
    write_utf(writer, name)?;
    write_bytes(writer, blob)?;
    match &input {
        Input::Tasks(descriptors) => {
            writer.write_all(&[0])?;
            write_int(writer, descriptors.len() as i32)?;
            for descriptor in descriptors {
                write_bytes(writer, descriptor)?;
            }
        }
        Input::Data(Dataset::Remote { id, .. }) | Input::Consume(Dataset::Remote { id, .. }) => {
            writer.write_all(&[1])?;
            write_int(writer, *id)?;
        }
        Input::Zip(Dataset::Remote { id, .. }, Dataset::Remote { id: other, .. }) => {
            writer.write_all(&[2])?;
            write_int(writer, *id)?;
            write_int(writer, *other)?;
        }
        _ => unreachable!("a bridge stage over a local dataset"),
    }
    write_int(writer, partitions as i32)?;
    writer.flush()?;
    let mut status = [0u8];
    reader.read_exact(&mut status)?;
    if status[0] != 0 {
        let message = read_utf(reader)?;
        return Err(std::io::Error::other(message));
    }
    let id = read_int(reader)?;
    let count = read_int(reader)?;
    let mut collected = Vec::with_capacity(count as usize);
    for _ in 0..count {
        let frame = read_bytes(reader)?;
        let source = u32::from_be_bytes(frame[..4].try_into().unwrap()) as usize;
        collected.push((source, frame[4..].to_vec()));
    }
    // Spark hands them back in the order it fetched them; the sort puts them in source order and
    // keeps each source's own order.
    collected.sort_by_key(|(source, _)| *source);
    Ok(Output {
        data: (id >= 0).then_some(Dataset::Remote { id, partitions }),
        collected,
    })
}

/// Task mode: the stage, the blob, the partition and the input on stdin, the frames on stdout.
///
/// Input: `writeUTF(stage)`, the blob, the partition, the stage's output partitions, then a kind
/// byte. Kind 0 is one descriptor; otherwise the partition's shuffled chunks, each led by its
/// source, a length of -1 between the two inputs of a zip. Output: per driver frame, and per chunk
/// of a target's frames, the target (-1 for the driver) and the bytes, led by this partition.
fn serve_task(tasks: &Tasks) -> std::io::Result<()> {
    let mut stdin = BufReader::with_capacity(1 << 20, std::io::stdin().lock());
    let name = read_utf(&mut stdin)?;
    let blob = read_bytes(&mut stdin)?;
    let partition = read_int(&mut stdin)? as usize;
    let partitions = read_int(&mut stdin)? as usize;
    let mut kind = [0u8];
    stdin.read_exact(&mut kind)?;
    let mut inputs: Vec<Vec<Vec<u8>>> = vec![Vec::new()];
    loop {
        let mut length = [0u8; 4];
        match stdin.read_exact(&mut length) {
            Ok(()) => {}
            Err(error) if error.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(error) => return Err(error),
        }
        let length = i32::from_be_bytes(length);
        if length < 0 {
            inputs.push(Vec::new());
            continue;
        }
        let sources = inputs.last_mut().unwrap();
        let mut frame = vec![0u8; length as usize];
        stdin.read_exact(&mut frame)?;
        if kind[0] == 0 {
            sources.resize_with(1, Vec::new);
            push_frame(&mut sources[0], &frame);
            continue;
        }
        // A chunk of one source's frames, already framed.
        let source = u32::from_be_bytes(frame[..4].try_into().unwrap()) as usize;
        if sources.len() <= source {
            sources.resize_with(source + 1, Vec::new);
        }
        sources[source].extend_from_slice(&frame[4..]);
    }
    let borrowed: Vec<Vec<&[u8]>> = inputs
        .iter()
        .map(|sources| sources.iter().map(Vec::as_slice).collect())
        .collect();
    let output = run_task(tasks, &name, &blob, partition, &borrowed, partitions);
    drop(borrowed);
    drop(inputs);
    let mut stdout = BufWriter::with_capacity(1 << 20, std::io::stdout().lock());
    let me = (partition as u32).to_be_bytes();
    let mut send = |target: i32, frame: &[u8]| -> std::io::Result<()> {
        write_int(&mut stdout, target)?;
        write_int(&mut stdout, (frame.len() + 4) as i32)?;
        stdout.write_all(&me)?;
        stdout.write_all(frame)
    };
    for frame in frames(&output.driver) {
        send(TO_DRIVER, frame)?;
    }
    // A target's frames go in chunks of a few MiB, cut between frames: few enough for the
    // shuffle not to pay per record, small enough for a JVM array.
    for (target, buffer) in output.targets.iter().enumerate() {
        let mut start = 0;
        while start < buffer.len() {
            let mut end = start;
            while end < buffer.len() && (end == start || end - start < CHUNK) {
                end += 4 + u32::from_le_bytes(buffer[end..end + 4].try_into().unwrap()) as usize;
            }
            send(target as i32, &buffer[start..end])?;
            start = end;
        }
    }
    stdout.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A shuffle by value parity, run at 1 and 3 threads: the same partitions, in source order.
    #[test]
    fn local_stages_do_not_depend_on_threads() {
        let tasks = |stage: &str,
                     _: &[u8],
                     partition: usize,
                     input: &[Vec<&[u8]>],
                     emit: &mut dyn FnMut(i32, &[u8])|
         -> Result<(), Thrown> {
            match stage {
                "spread" => {
                    for value in 0..10u8 {
                        emit((value % 2) as i32, &[partition as u8, value]);
                    }
                }
                _ => {
                    let seen: Vec<u8> = input_frames(&input[0]).flatten().copied().collect();
                    emit(TO_DRIVER, &seen);
                    if partition == 1 {
                        return Err(Thrown::user("odd"));
                    }
                }
            }
            Ok(())
        };
        let mut answers = Vec::new();
        for threads in [1, 3] {
            let mut cluster = Cluster {
                tasks: &tasks,
                scheduler: Scheduler::Local(threads),
            };
            let spread = cluster
                .stage("spread", &[], Input::Tasks(vec![vec![]; 4]), 2)
                .unwrap();
            assert!(spread.collected.is_empty());
            let failed = cluster.stage("gather", &[], Input::Consume(spread.data.unwrap()), 0);
            answers.push(failed.err().unwrap().message);
            let spread = cluster
                .stage("spread", &[], Input::Tasks(vec![vec![]; 2]), 1)
                .unwrap();
            let gathered = cluster
                .stage("gather", &[], Input::Consume(spread.data.unwrap()), 0)
                .unwrap();
            answers.push(Some(format!("{:?}", gathered.collected)));
        }
        assert_eq!(answers[0], Some("odd".to_string()));
        assert_eq!(answers[0..2], answers[2..4]);
        assert!(answers[1]
            .as_ref()
            .unwrap()
            .starts_with("[(0, [0, 0, 0, 1, 0, 2"));
    }
}
