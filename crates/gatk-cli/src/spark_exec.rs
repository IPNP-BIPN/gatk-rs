//! The Spark tools' two schedulers, over one stage graph.
//!
//! A tool written for this module is a driver and a set of stages. A stage is a pure function of
//! the tool's command line, a blob the driver computed, a partition index and that partition's
//! input; what it emits is frames, each sent to a partition of the next stage or back to the
//! driver. The driver only ever sees the frames sent back to it.
//!
//! * Locally (`local`, `local[N]`, `local[*]`) the stages run on N threads in this process, and a
//!   shuffle is a buffer per (target, source) pair, held as zstd blocks of a MiB as Spark keeps
//!   its shuffle files compressed.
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
/// The size a local task's frames for one target are compressed in.
const BLOCK: usize = 256 << 10;

thread_local! {
    /// A thread's zstd contexts, made once: a context a call is a large allocation a block.
    static ZSTD: std::cell::RefCell<(zstd::bulk::Compressor<'static>, zstd::bulk::Decompressor<'static>)> =
        std::cell::RefCell::new((
            zstd::bulk::Compressor::new(1).expect("a zstd context"),
            zstd::bulk::Decompressor::new().expect("a zstd context"),
        ));
}

/// Compresses `raw`, a run of frames, onto `sealed` as one block, and empties it.
fn seal(raw: &mut Vec<u8>, sealed: &mut Vec<u8>) {
    if raw.is_empty() {
        return;
    }
    let start = sealed.len();
    sealed.resize(start + 8 + zstd::zstd_safe::compress_bound(raw.len()), 0);
    let length = ZSTD
        .with_borrow_mut(|(compressor, _)| {
            compressor.compress_to_buffer(raw, &mut sealed[start + 8..])
        })
        .expect("zstd compresses a buffer");
    sealed[start..start + 4].copy_from_slice(&(raw.len() as u32).to_le_bytes());
    sealed[start + 4..start + 8].copy_from_slice(&(length as u32).to_le_bytes());
    sealed.truncate(start + 8 + length);
    raw.clear();
}

/// Decompresses one [`seal`]ed block, its `raw` bytes, into `out`.
fn unseal(compressed: &[u8], raw: usize, out: &mut Vec<u8>) {
    out.clear();
    out.resize(raw, 0);
    ZSTD.with_borrow_mut(|(_, decompressor)| decompressor.decompress_to_buffer(compressed, out))
        .expect("a block this process sealed decompresses");
}

/// Where a local stage keeps its output: in memory up to `budget` bytes held in all, as Spark's
/// unified memory holds shuffle blocks, and past it in spill files under `directory`.
#[derive(Debug, Clone)]
pub(crate) struct Memory {
    pub(crate) budget: usize,
    pub(crate) directory: std::path::PathBuf,
}

/// The sealed bytes local datasets hold in memory now.
static HELD: AtomicUsize = AtomicUsize::new(0);

/// One source's sealed frames for one target: in memory, or a range of a spill file.
pub(crate) struct Block(Held);

enum Held {
    Memory(Vec<u8>),
    Spilled {
        file: std::sync::Arc<Spill>,
        offset: u64,
        length: usize,
    },
}

/// A spill file, removed when the last block in it goes.
struct Spill {
    path: std::path::PathBuf,
    file: std::fs::File,
}

impl Drop for Spill {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

impl Block {
    fn memory(sealed: Vec<u8>) -> Block {
        HELD.fetch_add(sealed.len(), Ordering::Relaxed);
        Block(Held::Memory(sealed))
    }

    fn len(&self) -> usize {
        match &self.0 {
            Held::Memory(sealed) => sealed.len(),
            Held::Spilled { length, .. } => *length,
        }
    }

    /// The block at `*offset` decompressed into `out`, and `*offset` past it; false past the end.
    /// A spilled one is read through `compressed`.
    fn next_block(&self, offset: &mut usize, compressed: &mut Vec<u8>, out: &mut Vec<u8>) -> bool {
        use std::os::unix::fs::FileExt;
        let at = *offset;
        if at >= self.len() {
            return false;
        }
        let length = |header: &[u8]| {
            (
                u32::from_le_bytes(header[..4].try_into().unwrap()) as usize,
                u32::from_le_bytes(header[4..8].try_into().unwrap()) as usize,
            )
        };
        match &self.0 {
            Held::Memory(sealed) => {
                let (raw, size) = length(&sealed[at..]);
                unseal(&sealed[at + 8..at + 8 + size], raw, out);
                *offset += 8 + size;
            }
            Held::Spilled {
                file, offset: base, ..
            } => {
                let mut header = [0u8; 8];
                let read = |bytes: &mut [u8], from: usize| {
                    file.file
                        .read_exact_at(bytes, base + from as u64)
                        .expect("a spill file this process wrote reads back")
                };
                read(&mut header, at);
                let (raw, size) = length(&header);
                compressed.resize(size, 0);
                read(compressed, at + 8);
                unseal(compressed, raw, out);
                *offset += 8 + size;
            }
        }
        true
    }
}

impl Drop for Block {
    fn drop(&mut self) {
        if let Held::Memory(sealed) = &self.0 {
            HELD.fetch_sub(sealed.len(), Ordering::Relaxed);
        }
    }
}

/// A task's sealed output, one buffer a target, held in memory if the budget has room for all of
/// it, else written to one spill file.
fn hold(targets: Vec<Vec<u8>>, memory: &Memory) -> std::io::Result<Vec<Block>> {
    let total: usize = targets.iter().map(Vec::len).sum();
    if HELD.load(Ordering::Relaxed) + total <= memory.budget {
        return Ok(targets.into_iter().map(Block::memory).collect());
    }
    spill(&targets, &memory.directory)
}

/// Sealed buffers written to one spill file under `directory`, a block each.
fn spill(buffers: &[Vec<u8>], directory: &std::path::Path) -> std::io::Result<Vec<Block>> {
    let mut file = SpillFile::new(directory)?;
    buffers.iter().map(|sealed| file.append(sealed)).collect()
}

/// A spill file being written, a block at a time.
struct SpillFile {
    file: std::sync::Arc<Spill>,
    length: u64,
}

impl SpillFile {
    fn new(directory: &std::path::Path) -> std::io::Result<SpillFile> {
        static SPILLS: AtomicUsize = AtomicUsize::new(0);
        let path = directory.join(format!(
            "gatk-rs-spark-{}-{}.spill",
            std::process::id(),
            SPILLS.fetch_add(1, Ordering::Relaxed)
        ));
        let file = std::fs::OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)?;
        Ok(SpillFile {
            file: std::sync::Arc::new(Spill { path, file }),
            length: 0,
        })
    }

    fn append(&mut self, sealed: &[u8]) -> std::io::Result<Block> {
        use std::os::unix::fs::FileExt;
        self.file.file.write_all_at(sealed, self.length)?;
        let block = Block(Held::Spilled {
            file: self.file.clone(),
            offset: self.length,
            length: sealed.len(),
        });
        self.length += sealed.len() as u64;
        Ok(block)
    }
}

/// A stage's body: `(stage, blob, partition, inputs, emit)`. Each input (two for a zip, else one)
/// is one source per source partition, in source order, read with [`reader`].
pub(crate) type Tasks<'a> = dyn Fn(&str, &[u8], usize, &[Vec<Source>], &mut dyn FnMut(i32, &[u8])) -> Result<(), Thrown>
    + Sync
    + 'a;

/// One source partition's frames for a task: as the bridge piped them, or the sealed block a local
/// stage holds.
#[derive(Clone, Copy)]
pub(crate) enum Source<'d> {
    Raw(&'d [u8]),
    Sealed(&'d Block),
}

/// Frames one at a time, each borrowed until the next is asked for.
pub(crate) trait Frames {
    fn next_frame(&mut self) -> Option<&[u8]>;
}

/// The frames of one input, its sources in order, a sealed block decompressed at a time.
pub(crate) struct Reader<'d> {
    sources: std::slice::Iter<'d, Source<'d>>,
    raw: &'d [u8],
    sealed: Option<(&'d Block, usize)>,
    block: Vec<u8>,
    compressed: Vec<u8>,
    at: usize,
}

pub(crate) fn reader<'d>(input: &'d [Source<'d>]) -> Reader<'d> {
    Reader {
        sources: input.iter(),
        raw: &[],
        sealed: None,
        block: Vec::new(),
        compressed: Vec::new(),
        at: 0,
    }
}

/// The frame at the head of `buffer`, and where the next starts.
fn frame_at(buffer: &[u8], at: usize) -> (usize, usize) {
    let length = u32::from_le_bytes(buffer[at..at + 4].try_into().unwrap()) as usize;
    (at + 4, at + 4 + length)
}

impl Frames for Reader<'_> {
    fn next_frame(&mut self) -> Option<&[u8]> {
        loop {
            if !self.raw.is_empty() {
                let (start, end) = frame_at(self.raw, 0);
                let frame = &self.raw[start..end];
                self.raw = &self.raw[end..];
                return Some(frame);
            }
            if self.at < self.block.len() {
                let (start, end) = frame_at(&self.block, self.at);
                self.at = end;
                return Some(&self.block[start..end]);
            }
            if let Some((block, offset)) = &mut self.sealed {
                if block.next_block(offset, &mut self.compressed, &mut self.block) {
                    self.at = 0;
                    continue;
                }
                self.sealed = None;
            }
            match self.sources.next()? {
                Source::Raw(raw) => self.raw = raw,
                Source::Sealed(block) => self.sealed = Some((block, 0)),
            }
        }
    }
}

/// [`Frames`] in `compare` order, stably, sorted in runs of at most `memory.budget` bytes; past one
/// run, each is sealed into a spill file under `memory.directory` and the runs are merged.
pub(crate) fn sort(
    frames: &mut dyn Frames,
    compare: fn(&[u8], &[u8]) -> std::cmp::Ordering,
    memory: &Memory,
) -> std::io::Result<Sorted> {
    let mut runs = Vec::new();
    let mut file: Option<SpillFile> = None;
    let (mut buffer, mut ranges) = (Vec::new(), Vec::new());
    let sort_run = |buffer: &[u8], ranges: &mut Vec<std::ops::Range<usize>>| {
        ranges.sort_by(|a, b| compare(&buffer[a.clone()], &buffer[b.clone()]));
    };
    loop {
        let frame = frames.next_frame();
        let full =
            !buffer.is_empty() && buffer.len() + frame.map_or(0, <[u8]>::len) > memory.budget;
        if (full || (frame.is_none() && !runs.is_empty())) && !buffer.is_empty() {
            sort_run(&buffer, &mut ranges);
            let (mut raw, mut sealed) = (Vec::new(), Vec::new());
            for range in ranges.drain(..) {
                push_frame(&mut raw, &buffer[range]);
                if raw.len() >= BLOCK {
                    seal(&mut raw, &mut sealed);
                }
            }
            seal(&mut raw, &mut sealed);
            buffer.clear();
            let file = match &mut file {
                Some(file) => file,
                None => file.insert(SpillFile::new(&memory.directory)?),
            };
            runs.push(file.append(&sealed)?);
        }
        let Some(frame) = frame else { break };
        let start = buffer.len();
        buffer.extend_from_slice(frame);
        ranges.push(start..buffer.len());
    }
    if runs.is_empty() {
        sort_run(&buffer, &mut ranges);
        return Ok(Sorted::Memory {
            buffer,
            ranges,
            next: 0,
        });
    }
    let mut runs: Vec<Run> = runs
        .into_iter()
        .map(|block| Run {
            block,
            offset: 0,
            compressed: Vec::new(),
            buffer: Vec::new(),
            at: 0,
            frame: 0..0,
        })
        .collect();
    let mut order = Vec::new();
    for index in 0..runs.len() {
        if runs[index].advance() {
            insert(&runs, &mut order, index, compare);
        }
    }
    Ok(Sorted::Merged {
        runs,
        order,
        pending: None,
        compare,
    })
}

/// One spilled run of a [`sort`], read a block at a time.
pub(crate) struct Run {
    block: Block,
    offset: usize,
    compressed: Vec<u8>,
    buffer: Vec<u8>,
    at: usize,
    frame: std::ops::Range<usize>,
}

impl Run {
    fn advance(&mut self) -> bool {
        while self.at >= self.buffer.len() {
            if !self
                .block
                .next_block(&mut self.offset, &mut self.compressed, &mut self.buffer)
            {
                return false;
            }
            self.at = 0;
        }
        let (start, end) = frame_at(&self.buffer, self.at);
        self.frame = start..end;
        self.at = end;
        true
    }

    fn current(&self) -> &[u8] {
        &self.buffer[self.frame.clone()]
    }
}

/// Puts run `index` into `order`, the runs by their current frame and, on a tie, by index.
fn insert(
    runs: &[Run],
    order: &mut Vec<usize>,
    index: usize,
    compare: fn(&[u8], &[u8]) -> std::cmp::Ordering,
) {
    let at = order.partition_point(|other| {
        compare(runs[*other].current(), runs[index].current())
            .then(other.cmp(&index))
            .is_lt()
    });
    order.insert(at, index);
}

/// What [`sort`] gives back.
pub(crate) enum Sorted {
    Memory {
        buffer: Vec<u8>,
        ranges: Vec<std::ops::Range<usize>>,
        next: usize,
    },
    Merged {
        runs: Vec<Run>,
        order: Vec<usize>,
        /// The run whose frame went out last, advanced when the next is asked for.
        pending: Option<usize>,
        compare: fn(&[u8], &[u8]) -> std::cmp::Ordering,
    },
}

impl Frames for Sorted {
    fn next_frame(&mut self) -> Option<&[u8]> {
        match self {
            Sorted::Memory {
                buffer,
                ranges,
                next,
            } => {
                let range = ranges.get(*next)?.clone();
                *next += 1;
                Some(&buffer[range])
            }
            Sorted::Merged {
                runs,
                order,
                pending,
                compare,
            } => {
                if let Some(index) = pending.take() {
                    if runs[index].advance() {
                        insert(runs, order, index, *compare);
                    }
                }
                if order.is_empty() {
                    return None;
                }
                let index = order.remove(0);
                *pending = Some(index);
                Some(runs[index].current())
            }
        }
    }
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
    Local(Vec<Vec<Block>>),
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
    Local(usize, Memory),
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

fn tracing() -> bool {
    std::env::var_os("GATK_RS_SPARK_TRACE").is_some()
}

/// With `GATK_RS_SPARK_TRACE` set, `what` on stderr with the time since the first trace and the
/// process's resident size.
pub(crate) fn trace(what: &str) {
    static START: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();
    if !tracing() {
        return;
    }
    let at = START.get_or_init(std::time::Instant::now).elapsed();
    let rss = std::process::Command::new("ps")
        .args(["-o", "rss=", "-p", &std::process::id().to_string()])
        .output()
        .map(|out| String::from_utf8_lossy(&out.stdout).trim().to_string())
        .unwrap_or_default();
    eprintln!(
        "spark trace at {:.1} s, RSS {rss} KiB: {what}",
        at.as_secs_f64()
    );
}

/// Runs a tool's stage graph: in task mode, serves the one task the bridge piped in and exits;
/// otherwise runs `driver` over the scheduler the master asks for.
pub(crate) fn run<T>(
    master: &str,
    memory: Memory,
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
        Err(_) => Scheduler::Local(local_threads(master), memory),
    };
    let mut cluster = Cluster { tasks, scheduler };
    trace("start");
    let result = driver(&mut cluster);
    trace("end");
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
        trace(&format!("stage {name} starts"));
        let started = std::time::Instant::now();
        let output = match &mut self.scheduler {
            Scheduler::Local(threads, memory) => {
                local_stage(self.tasks, *threads, memory, name, blob, input, partitions)?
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
        if tracing() {
            let held: usize = match &output.data {
                Some(Dataset::Local(data)) => data.iter().flatten().map(Block::len).sum(),
                _ => 0,
            };
            let parts = output.data.as_ref().map_or(0, Dataset::partitions);
            let collected: usize = collected.iter().map(|(_, frame)| frame.len()).sum();
            trace(&format!(
                "stage {name}: {:.2} s, output {held} B sealed in {parts} partitions ({} B in memory), {collected} B to the driver",
                started.elapsed().as_secs_f64(),
                HELD.load(Ordering::Relaxed)
            ));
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

/// Runs one task. `sealed`: each target's frames are [`seal`]ed blocks, which a local stage
/// holds; else as they are, for the bridge.
fn run_task(
    tasks: &Tasks,
    name: &str,
    blob: &[u8],
    partition: usize,
    input: &[Vec<Source>],
    partitions: usize,
    sealed: bool,
) -> TaskOutput {
    let mut output = TaskOutput {
        targets: vec![Vec::new(); partitions],
        driver: Vec::new(),
    };
    // A target's frames not yet sealed; at most a block a target, so a task over many targets
    // holds little more than what it has sealed.
    let mut raws: Vec<Vec<u8>> = vec![Vec::new(); if sealed { partitions } else { 0 }];
    let mut frame = Vec::new();
    let result = tasks(name, blob, partition, input, &mut |target, bytes| {
        if target == TO_DRIVER {
            frame.clear();
            frame.push(0);
            frame.extend_from_slice(bytes);
            push_frame(&mut output.driver, &frame);
        } else if sealed {
            let raw = &mut raws[target as usize];
            push_frame(raw, bytes);
            if raw.len() >= BLOCK {
                seal(raw, &mut output.targets[target as usize]);
            }
        } else {
            push_frame(&mut output.targets[target as usize], bytes);
        }
    });
    for (raw, sealed) in raws.iter_mut().zip(&mut output.targets) {
        seal(raw, sealed);
        // Held until the stage reads it, so at its size.
        sealed.shrink_to_fit();
    }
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
    memory: &Memory,
    name: &str,
    blob: &[u8],
    input: Input,
    partitions: usize,
) -> Result<Output, Thrown> {
    /// One input of a task: kept by the caller, or taken when the task runs so it is freed as
    /// soon as the task is done.
    enum Part<'d> {
        Kept(&'d [Vec<Block>]),
        Taken(Vec<Mutex<Option<Vec<Block>>>>),
    }
    fn local(data: &Dataset) -> &[Vec<Block>] {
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
                    let (mut buffer, mut sealed) = (Vec::new(), Vec::new());
                    push_frame(&mut buffer, &descriptor);
                    seal(&mut buffer, &mut sealed);
                    Mutex::new(Some(vec![Block::memory(sealed)]))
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
    // Each task's frames for the driver and its blocks, by partition.
    type Done = Mutex<Option<(Vec<u8>, Vec<Block>)>>;
    let results: Vec<Done> = (0..count).map(|_| Mutex::new(None)).collect();
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..threads.min(count).max(1) {
            scope.spawn(|| {
                loop {
                    let partition = next.fetch_add(1, Ordering::Relaxed);
                    if partition >= count {
                        break;
                    }
                    // A consumed input's blocks are the task's, and go when it ends.
                    let taken: Vec<Vec<Block>> = parts
                        .iter()
                        .map(|part| match part {
                            Part::Kept(_) => Vec::new(),
                            Part::Taken(data) => {
                                data[partition].lock().unwrap().take().unwrap_or_default()
                            }
                        })
                        .collect();
                    let sources: Vec<Vec<Source>> = parts
                        .iter()
                        .zip(&taken)
                        .map(|(part, taken)| match part {
                            Part::Kept(data) => {
                                data[partition].iter().map(Source::Sealed).collect()
                            }
                            Part::Taken(_) => taken.iter().map(Source::Sealed).collect(),
                        })
                        .collect();
                    let output = run_task(tasks, name, blob, partition, &sources, partitions, true);
                    drop(sources);
                    drop(taken);
                    let held = hold(output.targets, memory).map_err(|error| {
                        bridge_failure(&format!(
                            "cannot spill to {}: {error}",
                            memory.directory.display()
                        ))
                    });
                    *results[partition].lock().unwrap() = Some(match held {
                        Ok(held) => (output.driver, held),
                        Err(error) => {
                            let mut driver = Vec::new();
                            push_frame(&mut driver, &encode_failure(&error));
                            (driver, Vec::new())
                        }
                    });
                }
            });
        }
    });
    let mut data: Vec<Vec<Block>> = (0..partitions).map(|_| Vec::with_capacity(count)).collect();
    let mut collected = Vec::new();
    for (partition, result) in results.into_iter().enumerate() {
        let (driver, held) = result.into_inner().unwrap().expect("every task ran");
        for frame in frames(&driver) {
            collected.push((partition, frame.to_vec()));
        }
        let mut held = held.into_iter();
        for target in &mut data {
            target.push(held.next().unwrap_or_else(|| Block::memory(Vec::new())));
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
    let borrowed: Vec<Vec<Source>> = inputs
        .iter()
        .map(|sources| sources.iter().map(|raw| Source::Raw(raw)).collect())
        .collect();
    let output = run_task(tasks, &name, &blob, partition, &borrowed, partitions, false);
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
                     input: &[Vec<Source>],
                     emit: &mut dyn FnMut(i32, &[u8])|
         -> Result<(), Thrown> {
            match stage {
                "spread" => {
                    for value in 0..10u8 {
                        emit((value % 2) as i32, &[partition as u8, value]);
                    }
                }
                _ => {
                    let mut seen = Vec::new();
                    let mut frames = reader(&input[0]);
                    while let Some(frame) = frames.next_frame() {
                        seen.extend_from_slice(frame);
                    }
                    emit(TO_DRIVER, &seen);
                    if stage == "gather" && partition == 1 {
                        return Err(Thrown::user("odd"));
                    }
                }
            }
            Ok(())
        };
        let mut answers = Vec::new();
        // One thread holding everything, three spilling everything.
        for (threads, budget) in [(1, usize::MAX), (3, 0)] {
            let memory = Memory {
                budget,
                directory: std::env::temp_dir(),
            };
            let mut cluster = Cluster {
                tasks: &tasks,
                scheduler: Scheduler::Local(threads, memory),
            };
            let spread = cluster
                .stage("spread", &[], Input::Tasks(vec![vec![]; 4]), 2)
                .unwrap();
            assert!(spread.collected.is_empty());
            let failed = cluster.stage("gather", &[], Input::Consume(spread.data.unwrap()), 0);
            answers.push(failed.err().unwrap().message);
            let spread = cluster
                .stage("spread", &[], Input::Tasks(vec![vec![]; 3]), 2)
                .unwrap();
            let gathered = cluster
                .stage("collect", &[], Input::Consume(spread.data.unwrap()), 0)
                .unwrap();
            answers.push(Some(format!("{:?}", gathered.collected)));
        }
        assert_eq!(answers[0], Some("odd".to_string()));
        assert_eq!(answers[0..2], answers[2..4]);
        assert!(answers[1]
            .as_ref()
            .unwrap()
            .starts_with("[(0, [0, 0, 0, 2, 0, 4, 0, 6, 0, 8, 1, 0"));
    }

    #[test]
    fn a_sort_past_its_budget_merges_its_runs_stably() {
        // Frames of a key byte and their place; the sort looks at the key only.
        let mut state = 0x2545_f491_u32;
        let frames: Vec<Vec<u8>> = (0..5000u32)
            .map(|at| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                let mut frame = vec![(state % 7) as u8];
                frame.extend_from_slice(&at.to_le_bytes());
                frame
            })
            .collect();
        let mut expected = frames.clone();
        expected.sort_by_key(|frame| frame[0]);
        let mut raw = Vec::new();
        for frame in &frames {
            push_frame(&mut raw, frame);
        }
        let by_key: fn(&[u8], &[u8]) -> std::cmp::Ordering = |a, b| a[0].cmp(&b[0]);
        for budget in [usize::MAX, 64, 1 << 12] {
            let memory = Memory {
                budget,
                directory: std::env::temp_dir(),
            };
            let input = [Source::Raw(&raw)];
            let mut sorted = sort(&mut reader(&input), by_key, &memory).unwrap();
            let mut out = Vec::new();
            while let Some(frame) = sorted.next_frame() {
                out.push(frame.to_vec());
            }
            assert_eq!(out, expected, "{budget}");
        }
    }
}
