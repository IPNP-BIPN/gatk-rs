//! `MarkDuplicatesSpark` as Spark runs it: Disq's partitions, the queryname `sortByKey` and its
//! same-name fix-up, `groupByKey` over the keys, the names zipped back, the metrics folded, and
//! the coordinate `sortByKey` written a partition at a time. Each step is a stage of
//! [`spark_exec`], so the same partitions are computed whichever scheduler runs them.
//!
//! The two samplers are Spark's own ([`sampler`]); their seeds are the ids of the RDDs they sketch,
//! counted as GATK 4.7.0.0 builds them (measured with `--spark-verbosity INFO`).

use super::super::spark_exec::{self, input_frames, Cluster, Dataset, Input, TO_DRIVER};
use super::*;
use gatk_tools::mark_duplicates_spark as md;
use gatk_tools::spark_sampler::{self as sampler, RangeLayout, Sketch};
use htsjdk_bam::record::BamRecord;

type Compare = fn(&BamRecord, &BamRecord) -> std::cmp::Ordering;

/// What every stage reads off the command line, the same in the driver and in each task.
pub(super) struct Job<'a> {
    pub(super) parser: &'a Parser,
    pub(super) header: &'a SamHeader,
    pub(super) own_headers: &'a [SamHeader],
    pub(super) sources: &'a [ReadsDataSource],
    pub(super) filters: &'a [gatk_tools::filter_resolution::ResolvedFilter],
    pub(super) translate: bool,
    pub(super) settings: &'a md::MarkArguments,
    pub(super) grouped: bool,
    pub(super) remove_all: bool,
    pub(super) remove_sequencing: bool,
    pub(super) output: &'a str,
    pub(super) metrics: Option<(String, Vec<String>)>,
}

// SAFETY: every field but the parser is `Sync`, which the compiler checked before this line was
// added; the parser is `!Sync` only for the validators it holds, which run while it parses and
// never after. The stages only read the parsed values.
unsafe impl Sync for Job<'_> {}

fn encode(record: &BamRecord) -> Vec<u8> {
    record.encode().expect("a read the port decoded encodes")
}

fn decode(bytes: &[u8]) -> BamRecord {
    BamRecord::decode(bytes)
        .ok()
        .flatten()
        .expect("a read this stage graph encoded decodes")
        .0
}

/// Reads as one blob: each led by its length.
fn pack(records: &[BamRecord]) -> Vec<u8> {
    let mut out = Vec::new();
    for record in records {
        let bytes = encode(record);
        out.extend_from_slice(&(bytes.len() as u32).to_le_bytes());
        out.extend_from_slice(&bytes);
    }
    out
}

fn unpack(bytes: &[u8]) -> Vec<BamRecord> {
    spark_exec::frames(bytes).map(decode).collect()
}

fn u64_at(bytes: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap())
}

fn u32_at(bytes: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}

/// A sketch as a frame: the count, then the sample.
fn pack_sketch(sketch: &Sketch<BamRecord>) -> Vec<u8> {
    let mut out = sketch.count.to_le_bytes().to_vec();
    out.extend(pack(&sketch.sample));
    out
}

fn unpack_sketch(bytes: &[u8]) -> Sketch<BamRecord> {
    Sketch {
        count: u64_at(bytes, 0),
        sample: unpack(&bytes[8..]),
    }
}

/// Whether a header promises its reads come grouped by name: `isReadNameGroupedBam`.
fn name_grouped(header: &SamHeader) -> bool {
    header.attributes.get("SO") == Some("queryname") || header.attributes.get("GO") == Some("query")
}

/// A partition with a same-name fix-up ([`same_name_fix`]) applied: its head dropped, the next
/// partition's taken in.
fn fixed_partition(fix: &[u8], partition: usize, frames: &[&[u8]]) -> Vec<BamRecord> {
    let mut records: Vec<BamRecord> = input_frames(frames).map(decode).collect();
    let count = u32_at(fix, 0) as usize;
    let mut at = 4;
    let mut skip = 0;
    let mut appended: &[u8] = &[];
    for index in 0..count {
        let drop = u32_at(fix, at) as usize;
        let length = u32_at(fix, at + 4) as usize;
        if index == partition {
            skip = drop;
            appended = &fix[at + 8..at + 8 + length];
        }
        at += 8 + length;
    }
    records.drain(..skip.min(records.len()));
    records.extend(unpack(appended));
    records
}

/// The RDD ids the samplers are seeded with, as GATK 4.7.0.0 counts them. Measured; see the module
/// comment. Before the queryname sort: 14 for one input, five more for each `-I` past the first
/// (its header is read through Disq, even when the path was given before), eight more for each
/// other file, and four for each file grouped by name (its own same-name fix-up). The coordinate
/// sort's follows from the RDDs built between the two.
fn rdd_ids(job: &Job, queryname_resampled: bool) -> (i32, i32) {
    let given = arguments(job.parser, "input").len() as i32;
    let files = job.sources.len() as i32;
    let fixed = job
        .own_headers
        .iter()
        .filter(|header| name_grouped(header))
        .count() as i32;
    let queryname = 14 + 5 * (given - 1) + 8 * (files - 1) + 4 * fixed;
    let mut coordinate = if job.grouped {
        queryname + 17
    } else {
        queryname + 26 + if queryname_resampled { 3 } else { 0 }
    };
    if job.metrics.is_none() {
        coordinate -= 3;
    }
    if job.remove_all || job.remove_sequencing {
        coordinate += 1;
    }
    (queryname, coordinate)
}

/// One of Disq's partitions: which input, and the chunk of it, if any record starts there.
fn split_descriptor(
    input: usize,
    partition: usize,
    chunk: Option<&gatk_engine::reads::Chunk>,
) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(&(input as u32).to_le_bytes());
    out.extend_from_slice(&(partition as u32).to_le_bytes());
    if let Some(chunk) = chunk {
        out.extend_from_slice(&chunk.start.to_le_bytes());
        out.extend_from_slice(&chunk.end.to_le_bytes());
    }
    out
}

impl Job<'_> {
    /// `getReads()` over one partition: Disq's records, under the merged dictionary, filtered.
    fn split_reads(&self, descriptor: &[u8]) -> Result<(usize, Vec<BamRecord>), Thrown> {
        let (partition, mut records) = self.unfiltered_reads(descriptor)?;
        let filter = read_filter(self.parser, self.filters, self.header)?;
        records.retain(|record| filter(record));
        Ok((partition, records))
    }

    /// [`Self::split_reads`] before the filter: `getParallelReads`.
    fn unfiltered_reads(&self, descriptor: &[u8]) -> Result<(usize, Vec<BamRecord>), Thrown> {
        let input = u32_at(descriptor, 0) as usize;
        let partition = u32_at(descriptor, 4) as usize;
        if descriptor.len() < 24 {
            return Ok((partition, Vec::new()));
        }
        let chunk = gatk_engine::reads::Chunk {
            start: u64_at(descriptor, 8),
            end: u64_at(descriptor, 16),
        };
        let reads = DisqReads {
            source: &self.sources[input],
            chunks: vec![Some(chunk)],
            intervals: &[],
        };
        let mut records = gatk_tools::read_metadata::ReadPartitions::reads(&reads, 0)
            .map_err(traversal_failure)?;
        if self.translate {
            let own = &self.own_headers[input];
            let index = |old: i32| match usize::try_from(old) {
                Ok(at) => own
                    .sequences
                    .get(at)
                    .and_then(|sequence| {
                        self.header
                            .sequences
                            .iter()
                            .position(|merged| merged.name == sequence.name)
                    })
                    .map_or(old, |at| at as i32),
                Err(_) => old,
            };
            for record in &mut records {
                record.reference_index = index(record.reference_index);
                record.mate_reference_index = index(record.mate_reference_index);
            }
        }
        Ok((partition, records))
    }

    /// A partition of `sortedReadsForMarking`: the sorted partition with its first name group
    /// moved to the partition before, and the next partition's taken in. Input already grouped by
    /// name has the same fix-up from `getParallelReads`, before the filter.
    fn marking_partition(
        &self,
        fix: &[u8],
        partition: usize,
        sorted: &[&[u8]],
    ) -> Result<Vec<BamRecord>, Thrown> {
        let mut records = fixed_partition(fix, partition, sorted);
        if self.grouped {
            let filter = read_filter(self.parser, self.filters, self.header)?;
            records.retain(|record| filter(record));
        }
        Ok(records)
    }

    /// A partition of `getReads`: Disq's, or, when `fix` is the read stage's same-name fix-up
    /// (some input is grouped by name), that stage's partition fixed up and filtered.
    fn reads_of(
        &self,
        fix: &[u8],
        partition: usize,
        input: &[Vec<&[u8]>],
    ) -> Result<(usize, Vec<BamRecord>), Thrown> {
        if fix.is_empty() {
            let descriptor = input[0]
                .first()
                .and_then(|b| spark_exec::frames(b).next())
                .unwrap_or(&[]);
            return self.split_reads(descriptor);
        }
        let mut records = fixed_partition(fix, partition, &input[0]);
        let filter = read_filter(self.parser, self.filters, self.header)?;
        records.retain(|record| filter(record));
        Ok((partition, records))
    }

    /// `MarkDuplicatesSpark.mark`'s zip over one partition: its reads marked by the names the
    /// grouping sent it, the metrics they add, and those `runTool` keeps.
    fn marked(
        &self,
        partition: usize,
        records: Vec<BamRecord>,
        names: &[&[u8]],
        metrics: &mut md::Metrics,
    ) -> Result<Vec<BamRecord>, Thrown> {
        let names = input_frames(names).map(|frame| {
            (
                String::from_utf8_lossy(&frame[4..]).into_owned(),
                i32::from_le_bytes(frame[..4].try_into().unwrap()),
            )
        });
        let mut answers =
            md::Answers::of_partition(names, self.settings).map_err(|f| self.failure(f))?;
        let _ = partition;
        let mut kept = Vec::with_capacity(records.len());
        for mut record in records {
            let optical = answers.mark(0, &mut record);
            metrics.add(&record, optical, self.header);
            let removed = if self.remove_all {
                gatk_engine::read::is_duplicate(&record)
            } else {
                self.remove_sequencing
                    && matches!(
                        record.tags.get(htsjdk_bam::tag::Tag::new(b"DT")),
                        Some(htsjdk_bam::tag::TagValue::Str(kind)) if kind == "SQ"
                    )
            };
            if !removed {
                kept.push(record);
            }
        }
        Ok(kept)
    }

    fn failure(&self, failure: md::TaskFailure) -> Thrown {
        // The task's own line, as a local master logs it.
        let (stage, task) = match (self.grouped, failure.late) {
            (true, false) => (1, 1),
            (true, true) => (3, 3),
            (false, false) => (3, 2),
            (false, true) => (5, 4),
        };
        eprintln!("ERROR Executor - Exception in task 0.0 in stage {stage}.0 (TID {task})");
        Thrown::non_user("org.apache.spark.SparkException", failure.message)
    }

    /// The stages, by name.
    fn task(
        &self,
        stage: &str,
        blob: &[u8],
        partition: usize,
        input: &[Vec<&[u8]>],
        emit: &mut dyn FnMut(i32, &[u8]),
    ) -> Result<(), Thrown> {
        let descriptor = || {
            input[0]
                .first()
                .and_then(|b| spark_exec::frames(b).next())
                .unwrap_or(&[])
        };
        match stage {
            // The sketch of the queryname sort over one of Disq's partitions.
            "qn.sketch" => {
                let layout = layout_of(blob);
                let (index, records) = self.reads_of(&blob[16..], partition, input)?;
                let sketch = layout.sketch(index, records.into_iter());
                emit(TO_DRIVER, &pack_sketch(&sketch));
            }
            // The resample of an imbalanced partition: the layout, the total, the partitions.
            "qn.resample" | "coord.resample" => {
                let layout = layout_of(blob);
                let total = u64_at(blob, 16);
                let count = u32_at(blob, 24) as usize;
                let imbalanced: Vec<usize> = blob[28..28 + 4 * count]
                    .chunks(4)
                    .map(|c| u32_at(c, 0) as usize)
                    .collect();
                let fix = &blob[28 + 4 * count..];
                let (index, records) = if stage == "qn.resample" && fix.is_empty() {
                    self.split_reads(descriptor())?
                } else if !imbalanced.contains(&partition) {
                    return Ok(());
                } else if stage == "qn.resample" {
                    self.reads_of(fix, partition, input)?
                } else {
                    (partition, input_frames(&input[0]).map(decode).collect())
                };
                if imbalanced.contains(&index) {
                    let sample = layout.resample(&imbalanced, index, total, records.into_iter());
                    emit(TO_DRIVER, &pack(&sample));
                }
            }
            // Each read to the partition of the queryname order its key falls in.
            "qn.shuffle" => {
                let length = u32_at(blob, 0) as usize;
                let bounds = unpack(&blob[4..4 + length]);
                let (_, records) = self.reads_of(&blob[4 + length..], partition, input)?;
                for record in &records {
                    let target =
                        sampler::partition_of(&bounds, record, htsjdk_bam::query_name::compare);
                    emit(target as i32, &encode(record));
                }
            }
            // Input grouped by name: Disq's partitions, and the first name group of each.
            "read" => {
                let (index, records) = self.unfiltered_reads(descriptor())?;
                let first = records
                    .iter()
                    .take_while(|record| record.read_name == records[0].read_name)
                    .count();
                emit(TO_DRIVER, &pack(&records[..first]));
                for record in &records {
                    emit(index as i32, &encode(record));
                }
            }
            // The shuffle's reduce side, sorted stably, and the first name group of the partition.
            "qn.sort" => {
                let mut records: Vec<BamRecord> = input_frames(&input[0]).map(decode).collect();
                records.sort_by(htsjdk_bam::query_name::compare);
                let first = records
                    .iter()
                    .take_while(|record| record.read_name == records[0].read_name)
                    .count();
                emit(TO_DRIVER, &pack(&records[..first]));
                for record in &records {
                    emit(partition as i32, &encode(record));
                }
            }
            // `transformToDuplicateNames`'s keying: each entry to the partition of its key, each
            // name answered here to the partition it came from, through the same shuffle.
            "md.key" => {
                let reducers = u32_at(blob, 0) as usize;
                let records = self.marking_partition(&blob[4..], partition, &input[0])?;
                let libraries = md::library_index(self.header);
                let summaries: Vec<md::Summary> = records
                    .iter()
                    .enumerate()
                    .filter(|(_, record)| !gatk_engine::read::is_unmapped(record))
                    .map(|(ordinal, record)| {
                        md::summarize(
                            record,
                            ordinal as u64,
                            self.header,
                            self.settings,
                            &libraries,
                        )
                    })
                    .collect();
                let mut render = |_: usize, ordinals: &[u64]| -> Vec<String> {
                    ordinals
                        .iter()
                        .map(|at| {
                            gatk_engine::assembly_region::render_read(
                                &records[*at as usize],
                                self.header,
                            )
                        })
                        .collect()
                };
                let (entries, names) =
                    md::keyed(partition, &summaries, &mut render).map_err(|f| self.failure(f))?;
                let mut frame = Vec::new();
                for entry in &entries {
                    frame.clear();
                    frame.push(0);
                    entry.encode(&mut frame);
                    emit((entry.key_hash() % reducers as u64) as i32, &frame);
                }
                for (from, name, value) in names {
                    emit(from as i32, &name_frame(from, &name, value));
                }
            }
            // `groupByKey` and `markDuplicateRecords`: each name to the partition it came from.
            "md.groups" => {
                let mut entries = Vec::new();
                for frame in input_frames(&input[0]) {
                    if frame[0] == 0 {
                        entries.push(md::Entry::decode(&frame[1..]));
                    } else {
                        emit(u32_at(frame, 1) as i32, &frame[5..]);
                    }
                }
                for (from, name, value) in md::mark_groups(&entries, self.settings) {
                    emit(from as i32, &name_frame(from, &name, value)[5..]);
                }
            }
            // The zip: the reads marked, the metrics, the coordinate sketch, and the reads kept.
            "md.zip" => {
                let layout = layout_of(&blob[..16]);
                let records = self.marking_partition(&blob[16..], partition, &input[0])?;
                let mut metrics = md::Metrics::default();
                let kept = self.marked(partition, records, &input[1], &mut metrics)?;
                let metrics = metrics.encode();
                let mut frame = (metrics.len() as u32).to_le_bytes().to_vec();
                frame.extend(metrics);
                let sketch = layout.sketch(partition, kept.iter());
                frame.extend(pack_sketch(&Sketch {
                    count: sketch.count,
                    sample: sketch.sample.into_iter().cloned().collect(),
                }));
                emit(TO_DRIVER, &frame);
                for record in &kept {
                    emit(partition as i32, &encode(record));
                }
            }
            // Each read to the partition of the coordinate order its key falls in.
            "coord.shuffle" => {
                let bounds = unpack(blob);
                for frame in input_frames(&input[0]) {
                    let record = decode(frame);
                    let target =
                        sampler::partition_of(&bounds, &record, htsjdk_bam::coordinate::compare);
                    emit(target as i32, frame);
                }
            }
            // Disq's writer over one partition, sorted stably.
            "write" => {
                let mut records: Vec<BamRecord> = input_frames(&input[0]).map(decode).collect();
                records.sort_by(htsjdk_bam::coordinate::compare);
                let report = write_part(self, partition, &records)?;
                emit(TO_DRIVER, &report);
            }
            _ => unreachable!("no stage {stage}"),
        }
        Ok(())
    }
}

/// A name the grouping answered: its partition, the value, the name.
fn name_frame(partition: usize, name: &str, value: i32) -> Vec<u8> {
    let mut frame = vec![1u8];
    frame.extend_from_slice(&(partition as u32).to_le_bytes());
    frame.extend_from_slice(&value.to_le_bytes());
    frame.extend_from_slice(name.as_bytes());
    frame
}

fn layout_blob(layout: &RangeLayout) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(&(layout.partitions as u32).to_le_bytes());
    out.extend_from_slice(&(layout.inputs as u32).to_le_bytes());
    out.extend_from_slice(&(layout.rdd_id as i64).to_le_bytes());
    out
}

fn layout_of(blob: &[u8]) -> RangeLayout {
    RangeLayout {
        partitions: u32_at(blob, 0) as usize,
        inputs: u32_at(blob, 4) as usize,
        rdd_id: i64::from_le_bytes(blob[8..16].try_into().unwrap()) as i32,
    }
}

/// The temporary directory Disq writes its parts to.
fn parts_directory(job: &Job) -> std::path::PathBuf {
    match argument(job.parser, "output-shard-tmp-dir") {
        Some(directory) => std::path::PathBuf::from(directory),
        None => std::path::PathBuf::from(format!("{}.parts", job.output)),
    }
}

/// Writes `path` by a scratch name renamed over it, so a task attempt that dies or runs twice
/// never leaves half a part behind.
fn write_atomically(path: &std::path::Path, bytes: &[u8]) -> std::io::Result<()> {
    let scratch = path.with_extension(format!("tmp-{}", std::process::id()));
    std::fs::write(&scratch, bytes)?;
    std::fs::rename(&scratch, path)
}

/// One part: a whole BAM for `--sharded-output`, SAM lines for a `.sam`, else the part's BGZF
/// blocks with no header and no terminator. Reports its record count and, for a BAM part, the
/// offsets the `.sbi` keeps, relative to the part.
fn write_part(job: &Job, partition: usize, records: &[BamRecord]) -> Result<Vec<u8>, Thrown> {
    use std::io::Write;
    let output = job.output;
    let failed = |error: String| {
        Thrown::non_user(PORT_FAILURE, format!("could not write {output}: {error}"))
    };
    let (level, deflater) = output_compression(job.parser);
    let (header, _) = disq_header(&sorted_header(job.header));
    let mut report = (records.len() as u64).to_le_bytes().to_vec();
    if flag(job.parser, "sharded-output") {
        let mut writer =
            htsjdk_bam::writer::BamWriter::with_compression(Vec::new(), &header, level, deflater)
                .map_err(|e| failed(e.to_string()))?;
        for record in records {
            writer.write(record).map_err(|e| failed(e.to_string()))?;
        }
        let bytes = writer.finish().map_err(|e| failed(e.to_string()))?;
        let path = std::path::Path::new(output).join(format!("part-r-{partition:05}.bam"));
        write_atomically(&path, &bytes).map_err(|e| failed(e.to_string()))?;
        return Ok(report);
    }
    let directory = parts_directory(job);
    std::fs::create_dir_all(&directory).map_err(|e| failed(e.to_string()))?;
    let path = directory.join(format!("part-r-{partition:05}"));
    if output.ends_with(".sam") {
        let name_of = |index: i32| -> &str {
            usize::try_from(index)
                .ok()
                .and_then(|index| header.sequences.get(index))
                .map_or("*", |sequence| sequence.name.as_str())
        };
        let mut text = Vec::new();
        for record in records {
            let line = htsjdk_bam::text::write_alignment(
                record,
                name_of(record.reference_index),
                name_of(record.mate_reference_index),
            )
            .ok_or_else(|| failed("the SAM text could not be built".to_string()))?;
            text.extend_from_slice(line.as_bytes());
            text.push(b'\n');
        }
        write_atomically(&path, &text).map_err(|e| failed(e.to_string()))?;
        return Ok(report);
    }
    let granularity = number_or(job.parser, "splitting-index-granularity", 4096).max(1) as u64;
    let mut stream = htsjdk_bgzf::BgzfWriter::with_deflater(Vec::new(), level, deflater);
    let mut encoded = Vec::new();
    for (index, record) in records.iter().enumerate() {
        if (index as u64).is_multiple_of(granularity) {
            let pointer = stream.file_pointer().map_err(|e| failed(e.to_string()))?;
            report.extend_from_slice(&pointer.to_le_bytes());
        }
        encoded.clear();
        record
            .encode_into(&mut encoded)
            .map_err(|e| failed(format!("{e:?}")))?;
        stream
            .write_all(&encoded)
            .map_err(|e| failed(e.to_string()))?;
    }
    let bytes = stream
        .into_inner_without_terminator()
        .map_err(|e| failed(e.to_string()))?;
    write_atomically(&path, &bytes).map_err(|e| failed(e.to_string()))?;
    Ok(report)
}

/// The header the reads are written under: the merged one, coordinate-sorted.
fn sorted_header(header: &SamHeader) -> SamHeader {
    let mut sorted = header.clone();
    sorted.set_sort_order("coordinate");
    sorted
}

/// The driver's half of the write: the parts joined under the header, and the indices beside.
fn assemble(job: &Job, reports: &[Vec<u8>]) -> Result<(), Thrown> {
    use std::io::Read;
    let output = job.output;
    let failed = |what: &str, error: String| {
        Thrown::non_user(PORT_FAILURE, format!("could not write {what}: {error}"))
    };
    if flag(job.parser, "sharded-output") {
        return std::fs::write(std::path::Path::new(output).join("_SUCCESS"), b"")
            .map_err(|e| failed(output, e.to_string()));
    }
    let (header, _) = disq_header(&sorted_header(job.header));
    let directory = parts_directory(job);
    let part = |index: usize| directory.join(format!("part-r-{index:05}"));
    let path = std::path::Path::new(output);
    if output.ends_with(".sam") {
        let written = gatk_tools::sam_output::write_file(path, |out| {
            let io = |error: std::io::Error| failed(output, error.to_string());
            out.write_all(header.encode().as_bytes()).map_err(io)?;
            for index in 0..reports.len() {
                let mut file = std::fs::File::open(part(index)).map_err(io)?;
                std::io::copy(&mut file, out).map_err(io)?;
            }
            Ok(())
        })?;
        written.map_err(|e| failed(output, e.to_string()))?;
        let _ = std::fs::remove_dir_all(&directory);
        return Ok(());
    }
    let (level, deflater) = output_compression(job.parser);
    let write_bai = flag(job.parser, "create-output-bam-index");
    let write_sbi = flag(job.parser, "create-output-bam-splitting-index");
    let granularity = number_or(job.parser, "splitting-index-granularity", 4096).max(1) as u64;
    let mut indexer = write_bai.then(|| {
        htsjdk_bam::index::BamIndexer::new(header.sequences.iter().map(|s| s.length).collect())
    });
    let mut sbi = htsjdk_bam::sbi::SbiIndexWriter::new(1);
    let mut records = 0u64;
    let written = gatk_tools::sam_output::write_file(path, |out| {
        let io = |error: std::io::Error| failed(output, error.to_string());
        let mut header_part =
            htsjdk_bam::writer::BamWriter::with_compression(Vec::new(), &header, level, deflater)
                .and_then(|writer| writer.finish())
                .map_err(io)?;
        header_part.truncate(header_part.len() - htsjdk_bgzf::EMPTY_GZIP_BLOCK.len());
        out.write_all(&header_part).map_err(io)?;
        let mut length = header_part.len() as u64;
        for (index, report) in reports.iter().enumerate() {
            let shift = length << 16;
            records += u64_at(report, 0);
            for offset in report[8..].chunks(8) {
                sbi.process_record(shift + u64_at(offset, 0))
                    .map_err(|error| failed(&format!("{output}.sbi"), error))?;
            }
            let mut bytes = Vec::new();
            std::fs::File::open(part(index))
                .and_then(|mut file| file.read_to_end(&mut bytes))
                .map_err(io)?;
            out.write_all(&bytes).map_err(io)?;
            if let Some(indexer) = &mut indexer {
                index_part(indexer, &header, &bytes, shift)
                    .map_err(|e| failed(&format!("{output}.bai"), e))?;
            }
            length += bytes.len() as u64;
        }
        out.write_all(&htsjdk_bgzf::EMPTY_GZIP_BLOCK).map_err(io)?;
        Ok(length)
    })?;
    let length = written.map_err(|e| failed(output, e.to_string()))?;
    let _ = std::fs::remove_dir_all(&directory);
    if let Some(indexer) = indexer {
        std::fs::write(format!("{output}.bai"), indexer.finish())
            .map_err(|e| failed(&format!("{output}.bai"), e.to_string()))?;
    }
    if write_sbi {
        let mut index = sbi
            .finish(
                length << 16,
                length + htsjdk_bgzf::EMPTY_GZIP_BLOCK.len() as u64,
                None,
                None,
            )
            .map_err(|error| failed(&format!("{output}.sbi"), error))?;
        // The merged header carries every record and the parts' granularity.
        index[44..52].copy_from_slice(&records.to_le_bytes());
        index[52..60].copy_from_slice(&granularity.to_le_bytes());
        std::fs::write(format!("{output}.sbi"), index)
            .map_err(|e| failed(&format!("{output}.sbi"), e.to_string()))?;
    }
    Ok(())
}

/// What `BuildBamIndex` records of one part's reads, the part starting at virtual offset `shift`:
/// a read's chunk ends where the next starts, and the part's last where the part ends.
fn index_part(
    indexer: &mut htsjdk_bam::index::BamIndexer,
    header: &SamHeader,
    part: &[u8],
    shift: u64,
) -> Result<(), String> {
    let mut reader = htsjdk_bgzf::BgzfReader::new(part);
    // The part's bytes, with each block's place in the part and in the inflated stream.
    let mut data = Vec::new();
    let mut blocks: Vec<(u64, usize)> = Vec::new();
    while let Some(block) = reader.next_block().map_err(|e| format!("{e:?}"))? {
        blocks.push((block.block_address, data.len()));
        data.extend_from_slice(&block.data);
    }
    let pointer = |at: usize| -> u64 {
        let index = blocks.partition_point(|(_, start)| *start <= at);
        if index == 0 {
            return shift;
        }
        let (address, start) = blocks[index - 1];
        if at == data.len() {
            return shift + ((part.len() as u64) << 16);
        }
        shift + (address << 16) + (at - start) as u64
    };
    let mut at = 0;
    while at < data.len() {
        let (record, used) = BamRecord::decode(&data[at..])
            .map_err(|e| format!("{e:?}"))?
            .ok_or("a truncated read")?;
        let chunk = htsjdk_bam::index::Chunk {
            start: pointer(at),
            end: pointer(at + used),
        };
        index_read(indexer, header, &record, chunk);
        at += used;
    }
    Ok(())
}

/// `MarkDuplicatesSpark.runTool` past its startup, as a stage graph.
pub(super) fn run(job: &Job) -> Result<(), Thrown> {
    let master = scalar(job.parser, "spark-master").unwrap_or_else(|| "local[*]".to_string());
    let tasks =
        |stage: &str,
         blob: &[u8],
         partition: usize,
         input: &[Vec<&[u8]>],
         emit: &mut dyn FnMut(i32, &[u8])| job.task(stage, blob, partition, input, emit);
    spark_exec::run(&master, &tasks, |cluster| drive(job, cluster))
}

fn drive(job: &Job, cluster: &mut Cluster) -> Result<(), Thrown> {
    // Disq's partitions, input after input, as the union of `getReads` takes them.
    let mut descriptors = Vec::new();
    let mut input_of = Vec::new();
    for (input, source) in job.sources.iter().enumerate() {
        let reads = disq_reads(job.parser, source, &[])?;
        for chunk in &reads.chunks {
            descriptors.push(split_descriptor(input, descriptors.len(), chunk.as_ref()));
            input_of.push(input);
        }
    }
    let inputs = descriptors.len();
    let reducers = recommended_reducers(job.parser);

    // `getParallelReads`: an input grouped by name has its own same-name fix-up.
    let grouped_inputs: Vec<bool> = job.own_headers.iter().map(name_grouped).collect();
    let read = if job.grouped || grouped_inputs.contains(&true) {
        let read = cluster.stage("read", &[], Input::Tasks(descriptors.clone()), inputs)?;
        let fix = read_fix(&read.collected, &input_of, &grouped_inputs);
        Some((read.data.expect("a shuffle"), fix))
    } else {
        None
    };

    // `querynameSortReadsIfNecessary`.
    let mut queryname_resampled = false;
    let (sorted, fix) = if job.grouped {
        read.expect("read by name")
    } else {
        let (read, read_fix) = match read {
            Some((data, fix)) => (Some(data), fix),
            None => (None, Vec::new()),
        };
        let reads = || match &read {
            Some(data) => Input::Data(data),
            None => Input::Tasks(descriptors.clone()),
        };
        let (queryname_id, _) = rdd_ids(job, false);
        let layout = RangeLayout {
            partitions: reducers,
            inputs,
            rdd_id: queryname_id,
        };
        let (bounds, resampled) = range_bounds(
            cluster,
            &layout,
            "qn",
            reads(),
            if read.is_some() {
                None
            } else {
                Some(&descriptors)
            },
            read.as_ref(),
            htsjdk_bam::query_name::compare,
            &read_fix,
        )?;
        queryname_resampled = resampled;
        let packed = pack(&bounds);
        let mut blob = (packed.len() as u32).to_le_bytes().to_vec();
        blob.extend(packed);
        blob.extend_from_slice(&read_fix);
        let shuffled = cluster
            .stage("qn.shuffle", &blob, reads(), bounds.len() + 1)?
            .data
            .expect("a shuffle");
        if let Some(read) = read {
            cluster.release(read);
        }
        let partitions = shuffled.partitions();
        let sorted = cluster.stage("qn.sort", &[], Input::Consume(shuffled), partitions)?;
        let fix = same_name_fix(&sorted.collected);
        (sorted.data.expect("a shuffle"), fix)
    };
    let partitions = sorted.partitions();

    // `transformToDuplicateNames`, and the names back to the partitions they came from.
    let mut blob = (partitions as u32).to_le_bytes().to_vec();
    blob.extend_from_slice(&fix);
    let keyed = cluster
        .stage("md.key", &blob, Input::Data(&sorted), partitions)?
        .data
        .expect("a shuffle");
    let names = cluster
        .stage("md.groups", &[], Input::Consume(keyed), partitions)?
        .data
        .expect("a shuffle");

    // The zip, with the metrics and the coordinate sketch.
    let (_, coordinate_id) = rdd_ids(job, queryname_resampled);
    let layout = RangeLayout {
        partitions: reducers,
        inputs: partitions,
        rdd_id: coordinate_id,
    };
    let mut blob = layout_blob(&layout);
    blob.extend_from_slice(&fix);
    let zipped = cluster.stage("md.zip", &blob, Input::Zip(&sorted, names), partitions)?;
    cluster.release(sorted);
    let marked = zipped.data.expect("a shuffle");
    let mut metrics = md::Metrics::default();
    let mut sketches = Vec::new();
    for (_, frame) in &zipped.collected {
        let length = u32_at(frame, 0) as usize;
        metrics.merge(md::Metrics::decode(&frame[4..4 + length]));
        sketches.push(unpack_sketch(&frame[4 + length..]));
    }
    if let Some((path, headers)) = &job.metrics {
        std::fs::write(path, metrics.file(job.header, headers))
            .map_err(|e| Thrown::non_user(PORT_FAILURE, format!("could not write {path}: {e}")))?;
    }
    refuse_spark_cram_3_0(job.parser, job.output)?;

    // `writeReads`: the coordinate `sortByKey`, and Disq's writer.
    let bounds = sketched_bounds(
        cluster,
        &layout,
        "coord",
        sketches,
        None,
        Some(&marked),
        htsjdk_bam::coordinate::compare,
        &[],
    )?
    .0;
    let shuffled = cluster
        .stage(
            "coord.shuffle",
            &pack(&bounds),
            Input::Consume(marked),
            bounds.len() + 1,
        )?
        .data
        .expect("a shuffle");
    if flag(job.parser, "sharded-output") {
        std::fs::create_dir_all(job.output).map_err(|e| {
            Thrown::non_user(PORT_FAILURE, format!("could not write {}: {e}", job.output))
        })?;
    }
    let written = cluster.stage("write", &[], Input::Consume(shuffled), 0)?;
    let reports: Vec<Vec<u8>> = written
        .collected
        .into_iter()
        .map(|(_, report)| report)
        .collect();
    assemble(job, &reports)
}

/// `putReadsWithTheSameNameInTheSamePartition` from the first name group of each partition: how
/// many reads each partition drops from its head, and the reads it takes from the next.
fn same_name_fix(collected: &[(usize, Vec<u8>)]) -> Vec<u8> {
    encode_fix(&fix_entries(collected))
}

/// The read stage's fix-up: each input grouped by name fixed up on its own, as each input's
/// `getParallelReads` is; the others left as they are.
fn read_fix(collected: &[(usize, Vec<u8>)], input_of: &[usize], grouped: &[bool]) -> Vec<u8> {
    let mut entries = Vec::new();
    let mut start = 0;
    while start < collected.len() {
        let input = input_of[start];
        let end = start
            + input_of[start..]
                .iter()
                .take_while(|at| **at == input)
                .count();
        if grouped[input] {
            entries.extend(fix_entries(&collected[start..end]));
        } else {
            entries.extend((start..end).map(|_| (0, Vec::new())));
        }
        start = end;
    }
    encode_fix(&entries)
}

fn encode_fix(entries: &[(usize, Vec<BamRecord>)]) -> Vec<u8> {
    let mut out = (entries.len() as u32).to_le_bytes().to_vec();
    for (drop, group) in entries {
        let packed = pack(group);
        out.extend_from_slice(&(*drop as u32).to_le_bytes());
        out.extend_from_slice(&(packed.len() as u32).to_le_bytes());
        out.extend(packed);
    }
    out
}

/// Per partition, how many reads it drops from its head and the reads it takes from the next.
fn fix_entries(collected: &[(usize, Vec<u8>)]) -> Vec<(usize, Vec<BamRecord>)> {
    let first: Vec<Vec<BamRecord>> = collected.iter().map(|(_, frame)| unpack(frame)).collect();
    let count = first.len();
    let mut next: Vec<Vec<BamRecord>> = first[1..].to_vec();
    next.push(Vec::new());
    for index in (1..count).rev() {
        if next[index].is_empty() {
            continue;
        }
        let name = next[index][0].read_name.clone();
        let mut previous = index;
        while previous > 0 {
            previous -= 1;
            if !next[previous].is_empty() {
                if next[previous][0].read_name == name {
                    let moved = std::mem::take(&mut next[index]);
                    next[previous].extend(moved);
                }
                break;
            }
        }
    }
    next.into_iter()
        .enumerate()
        .map(|(index, group)| (if index == 0 { 0 } else { first[index].len() }, group))
        .collect()
}

/// `RangePartitioner`'s bounds: the sketch of every input partition, then the resample of the
/// imbalanced ones. Returns whether there was a resample, which builds three RDDs.
#[allow(clippy::too_many_arguments)]
fn range_bounds(
    cluster: &mut Cluster,
    layout: &RangeLayout,
    prefix: &str,
    input: Input,
    descriptors: Option<&[Vec<u8>]>,
    data: Option<&Dataset>,
    compare: Compare,
    fix: &[u8],
) -> Result<(Vec<BamRecord>, bool), Thrown> {
    if layout.partitions <= 1 {
        return Ok((Vec::new(), false));
    }
    let mut blob = layout_blob(layout);
    blob.extend_from_slice(fix);
    let sketched = cluster.stage(&format!("{prefix}.sketch"), &blob, input, 0)?;
    let sketches = sketched
        .collected
        .iter()
        .map(|(_, frame)| unpack_sketch(frame))
        .collect();
    sketched_bounds(
        cluster,
        layout,
        prefix,
        sketches,
        descriptors,
        data,
        compare,
        fix,
    )
}

/// [`range_bounds`] once the sketches are in.
#[allow(clippy::too_many_arguments)]
fn sketched_bounds(
    cluster: &mut Cluster,
    layout: &RangeLayout,
    prefix: &str,
    sketches: Vec<Sketch<BamRecord>>,
    descriptors: Option<&[Vec<u8>]>,
    data: Option<&Dataset>,
    compare: Compare,
    fix: &[u8],
) -> Result<(Vec<BamRecord>, bool), Thrown> {
    if layout.partitions <= 1 {
        return Ok((Vec::new(), false));
    }
    let imbalanced = layout.imbalanced(&sketches);
    let mut resampled = Vec::new();
    if !imbalanced.is_empty() {
        let total: u64 = sketches.iter().map(|sketch| sketch.count).sum();
        let mut blob = layout_blob(layout);
        blob.extend_from_slice(&total.to_le_bytes());
        blob.extend_from_slice(&(imbalanced.len() as u32).to_le_bytes());
        for index in &imbalanced {
            blob.extend_from_slice(&(*index as u32).to_le_bytes());
        }
        blob.extend_from_slice(fix);
        let input = match (descriptors, data) {
            (Some(descriptors), _) => Input::Tasks(
                imbalanced
                    .iter()
                    .map(|at| descriptors[*at].clone())
                    .collect(),
            ),
            (None, Some(data)) => Input::Data(data),
            (None, None) => unreachable!("a resample over nothing"),
        };
        let output = cluster.stage(&format!("{prefix}.resample"), &blob, input, 0)?;
        for (_, frame) in &output.collected {
            resampled.extend(unpack(frame));
        }
    }
    Ok((
        layout.bounds(sketches, resampled, compare),
        !imbalanced.is_empty(),
    ))
}
