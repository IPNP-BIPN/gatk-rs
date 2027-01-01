//! `GenomicsDBImport`: the checks around the native importer, and the workspace it writes.
//!
//! Every file of a workspace is the reference's byte for byte; only the names of the fragments and
//! of the `genomicsdb_meta_*.json` files, which hold a random UUID, a thread id and the wall clock,
//! and the `Date` of the command line in `vcfheader.vcf` are this run's own, as they are from one
//! run of the reference to the next. `gatk_tools::genomicsdb` says how each file is made.
//!
//! What the port has not measured is refused with its own message rather than written. A refusal
//! once the workspace exists removes what was written of it, so nothing is left that reads as the
//! reference's output. So does a failure the reference has words for, where the reference leaves
//! the part it had written, which depends on its buffers and threads: the words are the same and
//! the leftovers are not reproduced.

use super::*;
use crate::index_places::{lines_near, LongReader, Places};
use gatk_tools::genomicsdb as gdb;
use htsjdk_vcf::header::{HeaderLine, VcfHeader};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn limitation(what: &str) -> Thrown {
    Thrown::non_user(
        PORT_LIMITATION,
        format!("{what} This message is the port's own and not GATK's."),
    )
}

/// One input as `SampleNameMap` holds it, with what the reader will open.
struct Sample {
    name: String,
    path: String,
    index: Option<String>,
}

/// `new URI(path)`, whose only failure a local path can reach is an illegal character.
fn check_uri(path: &str) -> Result<(), Thrown> {
    if path.contains("://") {
        return Err(limitation(
            "An input or workspace on a remote file system needs a client this port does not \
             carry.",
        ));
    }
    if path.chars().any(|character| {
        character.is_whitespace()
            || matches!(
                character,
                '"' | '<' | '>' | '\\' | '^' | '`' | '{' | '|' | '}'
            )
    }) {
        return Err(limitation(
            "A path that java.net.URI refuses fails with a message quoting URI's own parser, \
             which this port does not carry.",
        ));
    }
    Ok(())
}

/// A feature file's header lines, read as far as they go and no further, and their parse, which
/// is all `getHeaderFromPath` reads.
fn read_header(path: &str) -> Result<(String, htsjdk_vcf::reader::VcfFile), Thrown> {
    if !Path::new(path).exists() {
        let absolute = java_absolute_path(path);
        return Err(Thrown::non_user(
            "htsjdk.tribble.TribbleException$MalformedFeatureFile",
            format!(
                "Unable to parse header with error: {absolute}, for input source: {}",
                java_path_uri(path)
            ),
        ));
    }
    claimed_codec(path)?;
    if has_block_compressed_extension(path) {
        // Its reader opens the index at once, and the other one where it is asked for.
        gatk_engine::feature_index::refusal(path).map_err(|error| {
            // What a walker's `FeatureDataSource` words another way.
            if error.class.ends_with(".GATKException") {
                let source = java_path_uri(path);
                return Thrown::non_user(
                    "htsjdk.tribble.TribbleException$MalformedFeatureFile",
                    format!(
                        "Unable to create BasicFeatureReader using feature file , for input \
                         source: {source}"
                    ),
                );
            }
            error.into()
        })?;
    }
    let mut reader = feature_lines(path)?;
    // Up to the `#CHROM` line, or up to the first record without one.
    let (mut text, mut line) = (String::new(), String::new());
    while reader.next_line(&mut line).map_err(|_| unreadable(path))? && line.starts_with('#') {
        text.push_str(&line);
        text.push('\n');
        if line.starts_with("#CHROM") {
            break;
        }
    }
    let file = gatk_engine::feature_reader::read_vcf(&text).map_err(|failure| Thrown {
        failure: Failure::User,
        exception: "htsjdk.tribble.TribbleException",
        message: Some(failure.error.message()),
    })?;
    Ok((text, file))
}

/// An input that stops being readable part way.
fn unreadable(path: &str) -> Thrown {
    limitation(&format!("{path} could not be read to its end."))
}

/// `SampleNameMap(Path, boolean)`.
fn load_sample_name_map(path: &str, check_compressed: bool) -> Result<Vec<Sample>, Thrown> {
    let text = std::fs::read_to_string(path).map_err(|_| {
        Thrown::user(format!(
            "Couldn't read file file://{}. Error was: exception while reading sample->filename \
             mapping file",
            java_absolute_path(path)
        ))
    })?;
    // `Files.readAllLines`.
    let lines: Vec<&str> = text
        .split('\n')
        .map(|line| line.strip_suffix('\r').unwrap_or(line))
        .collect();
    let lines = match lines.split_last() {
        Some((&"", rest)) => rest,
        _ => &lines[..],
    };
    if lines.is_empty() {
        return Err(Thrown::user(
            "Bad input: At least 1 sample is required but none were found in the sample mapping \
             file",
        ));
    }
    let mut samples: Vec<Sample> = Vec::new();
    for line in lines {
        let split: Vec<&str> = line.split('\t').collect();
        if split.len() != 2 && split.len() != 3 {
            return Err(Thrown::user(format!(
                "Bad input: Sample name map file must have 2 or 3 fields per line in the \
                 format:\nSample\tFile\nor:\nSample\tFile\tIndex\nbut found line: \"{line}\" with \
                 {} fields",
                split.len()
            )));
        }
        let legal = !split[0].trim().is_empty() && split[0].trim() == split[0];
        if !legal || split[1].trim().is_empty() {
            return Err(Thrown::user(format!(
                "Bad input: Sample name map file must have lines in the \
                 format:\nSample\tFile\nor:\nSample\tFile\tIndex\n but found line: '{line}'\nValid \
                 sample names must be non-empty strings that cannot begin or end with whitespace \
                 and valid file names must be non-empty and not all whitespace"
            )));
        }
        let vcf = split[1].trim().to_string();
        let index = match split.get(2) {
            Some(index) if index.trim().is_empty() => {
                return Err(Thrown::user(format!(
                    "Bad input: Found a line in the sample name map file with an empty or \
                     all-whitespace value for the index:\n\"{line}\""
                )))
            }
            Some(index) => Some(index.trim().to_string()),
            None => None,
        };
        check_uri(&vcf)?;
        if let Some(existing) = samples.iter().find(|sample| sample.name == split[0]) {
            return Err(Thrown::user(format!(
                "Bad input: Found two mappings for the same sample: {}\n{vcf}\n{}",
                split[0], existing.path
            )));
        }
        if check_compressed {
            assert_compressed_and_indexed(&vcf, index.as_deref())?;
        }
        samples.push(Sample {
            name: split[0].to_string(),
            path: vcf,
            index,
        });
    }
    samples.sort_by(|left, right| left.name.cmp(&right.name));
    Ok(samples)
}

/// `GATKGenomicsDBUtils.assertVariantFileIsCompressedAndIndexed`.
fn assert_compressed_and_indexed(path: &str, index: Option<&str>) -> Result<(), Thrown> {
    if !path.to_lowercase().ends_with(".vcf.gz") {
        return Err(Thrown::user(format!(
            "Input variant files must be block compressed vcfs when using bypass-feature-reader, \
             but {path} does not end with the standard file extension .vcf.gz"
        )));
    }
    let index_path = match index {
        Some(index) => index.to_string(),
        None => format!("{path}.tbi"),
    };
    if !Path::new(&index_path).is_file() {
        return Err(limitation(
            "A missing index fails in IOUtils.assertFileIsReadable with a message this port has \
             not measured.",
        ));
    }
    Ok(())
}

/// `GATKGenomicsDBUtils.genomicsDBGetAbsolutePath`, which TileDB's `real_dir` answers without
/// touching the file system.
fn workspace_absolute_path(path: &str) -> String {
    let absolute = java_absolute_path(path);
    let mut parts: Vec<&str> = Vec::new();
    for part in absolute.split('/') {
        match part {
            "" | "." => {}
            ".." => {
                parts.pop();
            }
            other => parts.push(other),
        }
    }
    format!("/{}", parts.join("/"))
}

/// A random identifier in the shape of `uuid_generate`, for the names that hold one.
fn uuid_like(counter: &mut u64) -> String {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|elapsed| elapsed.as_nanos() as u64)
        .unwrap_or(0);
    *counter += 1;
    let mix = |seed: u64| {
        let mut value = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^ (value >> 31)
    };
    let high = mix(nanos ^ (std::process::id() as u64) << 32 ^ *counter);
    let low = mix(high ^ nanos.rotate_left(17));
    format!(
        "{:08x}-{:04x}-4{:03x}-{:04x}-{:012x}",
        (high >> 32) as u32,
        (high >> 16) as u16,
        (high & 0x0fff) as u16,
        ((low >> 48) as u16 & 0x3fff) | 0x8000,
        low & 0xffff_ffff_ffff
    )
}

fn write_file(path: &Path, bytes: &[u8]) -> Result<(), Thrown> {
    std::fs::write(path, bytes).map_err(|error| {
        limitation(&format!(
            "Writing {} failed ({error}), which the native importer reports in words this port \
             has not measured.",
            path.display()
        ))
    })
}

/// A run's progress on disk, removed unless it ran to the end.
struct Workspace {
    path: PathBuf,
    finished: bool,
    /// An update: only what this run added is taken away, and `callset.json` put back.
    update: Option<Update>,
}

struct Update {
    added: Vec<PathBuf>,
    callset: Vec<u8>,
}

impl Drop for Workspace {
    fn drop(&mut self) {
        if self.finished {
            return;
        }
        match &self.update {
            None => {
                let _ = std::fs::remove_dir_all(&self.path);
            }
            Some(update) => {
                for path in update.added.iter().rev() {
                    let _ = std::fs::remove_dir_all(path).or_else(|_| std::fs::remove_file(path));
                }
                let _ = std::fs::write(self.path.join("callset.json"), &update.callset);
            }
        }
    }
}

/// `GenomicsDBUtils.listGenomicsDBArrays`, in the file system's own order, which is the order
/// `--output-interval-list-to-file` prints them in.
fn workspace_arrays(workspace: &Path) -> Vec<String> {
    std::fs::read_dir(workspace)
        .into_iter()
        .flatten()
        .flatten()
        .filter(|entry| is_tiledb_directory(&entry.path(), "__array_schema.tdb"))
        .filter_map(|entry| entry.file_name().into_string().ok())
        .collect()
}

/// `generateIntervalListFromWorkspace`: the interval of each array named `contig$start$end`, any
/// other array skipped.
fn workspace_intervals(arrays: &[String]) -> Vec<gatk_engine::interval::SimpleInterval> {
    arrays
        .iter()
        .filter_map(|name| {
            let parts: Vec<&str> = name.split('$').collect();
            let [contig, start, end] = parts[..] else {
                return None;
            };
            Some(gatk_engine::interval::SimpleInterval {
                contig: contig.to_string(),
                start: start.parse().ok()?,
                end: end.parse().ok()?,
            })
        })
        .collect()
}

/// One array of the workspace and what of each input goes into it: one interval, or the contigs
/// `--merge-contigs-into-num-partitions` lays one after another.
struct Partition {
    name: String,
    begin: i64,
    end: i64,
    /// Each with where its contig is among the workspace's columns.
    intervals: Vec<(gatk_engine::interval::SimpleInterval, i64)>,
}

/// The arrays of the import: those between the `merged` columns, or else one for each interval.
fn partitions(
    vid: &gdb::VidMap,
    intervals: &[gatk_engine::interval::SimpleInterval],
    merged: Option<Vec<(i64, i64)>>,
) -> Vec<Partition> {
    let Some(merged) = merged else {
        let one = |interval: &gatk_engine::interval::SimpleInterval| {
            let contig = (vid
                .contigs
                .iter()
                .find(|contig| contig.name == interval.contig))
            .expect("the interval was validated against this dictionary");
            Partition {
                name: format!("{}${}${}", interval.contig, interval.start, interval.end),
                begin: contig.offset - 1 + i64::from(interval.start),
                end: contig.offset - 1 + i64::from(interval.end),
                intervals: vec![(interval.clone(), contig.offset)],
            }
        };
        return intervals.iter().map(one).collect();
    };
    let whole = |contig: &gdb::Contig| {
        let interval = gatk_engine::interval::SimpleInterval {
            contig: contig.name.clone(),
            start: 1,
            end: contig.length as i32,
        };
        (interval, contig.offset)
    };
    let between = |(rank, (begin, end)): (usize, (i64, i64))| Partition {
        // `updateConfigPartitionsAndLbUb` names an array that is not on one contig by its place in
        // the list: the names' order for a workspace being updated, so "10" comes before "2".
        name: rank.to_string(),
        begin,
        end,
        intervals: (vid.contigs.iter())
            .filter(|contig| (begin..=end).contains(&contig.offset))
            .map(whole)
            .collect(),
    };
    merged.into_iter().enumerate().map(between).collect()
}

/// `VariantArrayInfo::get_max_valid_row_idx` and the lowest `lb_row_idx`, over an array's
/// `genomicsdb_meta_*.json` files.
fn row_bounds(array: &Path) -> (i64, i64) {
    let (mut lower, mut max_valid) = (i64::MAX, 0i64);
    for entry in std::fs::read_dir(array.join("genomicsdb_meta_dir"))
        .into_iter()
        .flatten()
        .flatten()
    {
        let name = entry.file_name().to_string_lossy().to_string();
        if !(name.starts_with("genomicsdb_meta") && name.ends_with(".json")) {
            continue;
        }
        let text = std::fs::read_to_string(entry.path()).unwrap_or_default();
        let value = |key: &str| -> Option<i64> {
            let rest = &text[text.find(&format!("\"{key}\":"))? + key.len() + 3..];
            rest.trim_start()
                .split(|c: char| !(c.is_ascii_digit() || c == '-'))
                .next()?
                .parse()
                .ok()
        };
        if let Some(found) = value("max_valid_row_idx_in_array") {
            max_valid = max_valid.max(found);
        }
        if let Some(found) = value("lb_row_idx") {
            lower = lower.min(found);
        }
    }
    (if lower == i64::MAX { 0 } else { lower }, max_valid)
}

pub fn genomics_db_import(parser: &Parser) -> Outcome {
    let _ = resolve_read_filters(parser, "GenomicsDBImport")?;

    // `initializeWorkspaceAndToolMode`.
    let update_workspace = argument(parser, "genomicsdb-update-workspace-path")
        .filter(|workspace| !workspace.is_empty());
    let interval_list_output =
        argument(parser, "output-interval-list-to-file").filter(|output| !output.is_empty());
    let incremental = update_workspace.is_some();
    let intervals_from_workspace = incremental && interval_list_output.is_some();
    let variants = arguments(parser, "variant");
    let sample_name_map = argument(parser, "sample-name-map");
    let bypass = flag(parser, "bypass-feature-reader");
    let avoid_nio = flag(parser, "avoid-nio");
    let header_override = argument(parser, "header");
    let overwrite = flag(parser, "overwrite-existing-genomicsdb-workspace");

    // `assertVariantPathsOrSampleNameFileWasSpecified`.
    if variants.is_empty() && sample_name_map.is_none() && !intervals_from_workspace {
        return Err(Thrown::command_line(
            "Argument variant was missing: One of --variant or --sample-name-map must be specified",
        ));
    }
    // `assertOverwriteWorkspaceAndIncrementalImportMutuallyExclusive`.
    if overwrite && incremental {
        return Err(Thrown::command_line(
            "overwrite-existing-genomicsdb-workspace cannot be set to true when \
             genomicsdb-update-workspace-path is set",
        ));
    }
    // `assertAvoidNioConditionsAreValid`.
    if avoid_nio && (!bypass || header_override.is_none()) {
        let mut missing = Vec::new();
        if !bypass {
            missing.push("bypass-feature-reader");
        }
        if header_override.is_none() {
            missing.push("header");
        }
        return Err(Thrown::command_line(format!(
            "Argument {} was missing: If --avoid-nio is set then --bypass-feature-reader and \
             --header must also be specified.",
            missing.join(" and ")
        )));
    }
    let update_path = update_workspace
        .as_deref()
        .map(|path| PathBuf::from(workspace_absolute_path(path)));

    // `initializeHeaderAndSampleMappings`.
    let mut samples: Vec<Sample> = Vec::new();
    let mut merged: Vec<HeaderLine>;
    if !variants.is_empty() {
        let mut headers = Vec::with_capacity(variants.len());
        if let Some(path) = &header_override {
            check_uri(path)?;
            let (_, file) = read_header(path)?;
            merged = file.meta_data_in_input_order();
        } else {
            for path in &variants {
                check_uri(path)?;
                if bypass {
                    assert_compressed_and_indexed(path, None)?;
                }
                let (_, file) = read_header(path)?;
                let count = file.header.samples.len();
                if count != 1 {
                    return Err(Thrown::user(format!(
                        "Input GVCF: {path} was expected to contain a single sample but actually \
                         contained {count} samples."
                    )));
                }
                let name = file.header.samples[0].clone();
                if let Some(existing) = samples.iter().find(|sample| sample.name == name) {
                    return Err(Thrown::user(format!(
                        "Bad input: Duplicate sample: {name}. Sample was found in both {path} and \
                         {}.",
                        existing.path
                    )));
                }
                samples.push(Sample {
                    name,
                    path: path.clone(),
                    index: None,
                });
                headers.push(file);
            }
            let versions: Vec<Option<String>> = headers
                .iter()
                .map(|file| {
                    file.header_version
                        .map(|version| version.version_string().to_string())
                })
                .collect();
            let sources: Vec<htsjdk_vcf::merge::Source> = headers
                .iter()
                .zip(&versions)
                .map(|(file, version)| htsjdk_vcf::merge::Source {
                    header: &file.header,
                    version: version.as_deref(),
                })
                .collect();
            merged = htsjdk_vcf::merge::smart_merge_headers(&sources, true)
                .map_err(|error| Thrown::non_user(error.class(), error.message()))?
                .0;
        }
        // `sampleNameToVcfPath` is a `TreeMap`, so the rows are in the order of the names.
        samples.sort_by(|left, right| left.name.cmp(&right.name));
    } else if let Some(map) = &sample_name_map {
        samples = load_sample_name_map(map, bypass && !avoid_nio)?;
        let (_, file) = if let Some(path) = &header_override {
            read_header(path)?
        } else {
            read_header(&samples[0].path)?
        };
        merged = file.meta_data_in_input_order();
    } else {
        // `getIntervalsFromExistingWorkspace`: the dictionary is the workspace's header's.
        let path = update_path.as_ref().expect("only an update reaches here");
        let header = path.join("vcfheader.vcf");
        if !header.is_file() {
            return Err(Thrown::user(format!(
                "Couldn't read file {}. Error was: It doesn't exist.",
                header.display()
            )));
        }
        let (_, file) = read_header(&header.display().to_string())?;
        merged = file.meta_data_in_input_order();
    }
    // `mergedHeaderLines.addAll(getDefaultToolVCFHeaderLines())`: a set, so a line already there
    // keeps its place.
    for line in default_tool_vcf_header_lines(parser, "GenomicsDBImport") {
        if !merged.contains(&line) {
            merged.push(line);
        }
    }

    // `new VCFHeader(mergedHeaderLines).getSequenceDictionary()`.
    let has_contig = merged
        .iter()
        .any(|line| matches!(line, HeaderLine::Contig { .. }));
    if !has_contig {
        return Err(Thrown::user(
            "The merged vcf header has no sequence dictionary. Please provide a header that \
             contains a sequence dictionary.",
        ));
    }
    if samples.iter().any(|sample| sample.index.is_some()) && bypass {
        return Err(Thrown::user(
            "Indices were specified for some VCFs in the sample name map file, but \
             --bypass-feature-reader was also specified. Specifying explicit indices is not \
             supported when running with --bypass-feature-reader",
        ));
    }
    let dictionary_text: String = merged
        .iter()
        .filter(|line| matches!(line, HeaderLine::Contig { .. }))
        .map(|line| format!("##{}\n", line.render()))
        .collect();
    let dictionary = vcf_dictionary(&dictionary_text);

    // `initializeIntervals`.
    let given = !arguments(parser, "intervals").is_empty()
        || !arguments(parser, "exclude-intervals").is_empty();
    if !given && !incremental {
        return Err(Thrown::user("No intervals specified"));
    }
    // The columns of each array that holds merged contigs.
    let mut merged_arrays: Option<Vec<(i64, i64)>> = None;
    let mut intervals = if let Some(path) = &update_path {
        if given {
            eprintln!(
                "WARN  GenomicsDBImport - genomicsdb-update-workspace-path was set, so ignoring \
                 specified intervals.The tool will use the intervals specified by the initial import"
            );
        }
        let mut arrays = workspace_arrays(path);
        let mut intervals = workspace_intervals(&arrays);
        if intervals.is_empty() && !arrays.is_empty() {
            // `generateIntervalListFromVidMap` and `generatePartitionListFromWorkspace`.
            let workspace = gatk_tools::genomicsdb_query::Workspace::open(path)
                .map_err(|reason| limitation(&reason))?;
            let place = |held: &&gatk_tools::genomicsdb_query::ArrayDir| {
                (arrays.iter()).position(|name| held.path().ends_with(name))
            };
            let mut held: Vec<_> = workspace.arrays().iter().collect();
            held.sort_by_key(place);
            intervals = (held.into_iter())
                .map(|held| gatk_engine::interval::SimpleInterval {
                    contig: held.contig.clone(),
                    start: held.start as i32,
                    end: held.end as i32,
                })
                .collect();
            arrays.sort();
            merged_arrays = (arrays.iter())
                .map(|name| gatk_tools::genomicsdb_query::column_bounds(&path.join(name)))
                .collect();
        }
        intervals
    } else {
        interval_arguments(parser, &dictionary)?
            .map(|parameters| parameters.intervals)
            .unwrap_or_default()
    };
    if !incremental && flag(parser, "merge-input-intervals") {
        // `IntervalUtils.getSpanningIntervals`.
        let mut spanning: Vec<gatk_engine::interval::SimpleInterval> = Vec::new();
        for interval in intervals {
            match spanning
                .iter_mut()
                .find(|existing| existing.contig == interval.contig)
            {
                Some(existing) => {
                    existing.start = existing.start.min(interval.start);
                    existing.end = existing.end.max(interval.end);
                }
                None => spanning.push(interval),
            }
        }
        intervals = spanning;
    }

    // The rest of `GATKTool.onStartup`.
    let master = master_dictionary(parser)?;
    let reference = reference_dictionary(parser)?;
    let reads = unread_reads_dictionary(parser)?;
    validate_dictionaries(
        parser,
        [master.as_ref(), reference.as_ref(), reads.as_ref()],
        &argument_dictionaries(parser),
        Some(&dictionary).filter(|merged| !merged.sequences.is_empty()),
    )?;

    let merge_contigs = if incremental {
        0
    } else {
        number(parser, "merge-contigs-into-num-partitions")
    };
    if merge_contigs != 0 {
        // `assertIntervalsCoverEntireContigs`.
        for interval in &intervals {
            let length = dictionary
                .sequences
                .iter()
                .find(|sequence| sequence.name == interval.contig)
                .map_or(0, |sequence| sequence.length);
            if interval.start != 1 || interval.end < length {
                return Err(Thrown::user(format!(
                    "--merge-contigs-into-num-partitions requires that entire contigs be \
                     specified for input intervals. Input interval contained: Contig:{contig}, \
                     Start:{}, End:{} while reference contig was: Contig:{contig}, Start:1, \
                     End:{length}",
                    interval.start,
                    interval.end,
                    contig = interval.contig
                )));
            }
        }
    }
    let asked_batch = number(parser, "batch-size");
    // The native importer takes every sample for a batch under one, its rows end before they start.
    let mut batch_size = if asked_batch <= 0 {
        samples.len()
    } else {
        asked_batch as usize
    };
    let consolidated = flag(parser, "consolidate");
    if consolidated && !incremental {
        // TileDB's consolidation of the batches' fragments, and of their row-bounds files, leaves
        // what one batch of every sample writes: measured equal, file for file, on GATK 4.7.0.0.
        batch_size = samples.len();
    }

    // An update: `overwriteCreateOrCheckWorkspace` wants the workspace there, the interval list
    // is all `traverse` writes when one is asked for, and the vid map and the header are the
    // workspace's own, read back rather than rewritten.
    let mut first_row = 0i64;
    let mut lowest_bound = 0i64;
    let mut existing: Vec<gdb::Callset> = Vec::new();
    // Under `--bypass-feature-reader` the native library reads the file itself and names it.
    let callsets = |first_row: i64| {
        let of = move |(row, sample): (i64, &Sample)| gdb::Callset {
            sample: sample.name.clone(),
            row,
            stream: if bypass {
                sample.path.clone()
            } else {
                format!("{}_stream", sample.name)
            },
        };
        (first_row..).zip(&samples).map(of)
    };
    let mut original_callset = Vec::new();
    if let Some(path) = &update_path {
        check_uri(update_workspace.as_deref().unwrap_or_default())?;
        if !is_tiledb_directory(path, "__tiledb_workspace.tdb") {
            return Err(Thrown::user(
                "We require an existing valid workspace when incremental import is set",
            ));
        }
        if let Some(output) = &interval_list_output {
            let mut text = String::from("@HD\tVN:1.6\n");
            for line in &merged {
                if let HeaderLine::Contig { .. } = line {
                    let sequence = vcf_dictionary(&format!("##{}\n", line.render()));
                    for one in &sequence.sequences {
                        text.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", one.name, one.length));
                    }
                }
            }
            for interval in &intervals {
                text.push_str(&format!(
                    "{}\t{}\t{}\t+\t.\n",
                    interval.contig, interval.start, interval.end
                ));
            }
            write_file(Path::new(output), text.as_bytes())?;
            return Ok(Some("true".to_string()));
        }
        let (_, file) = read_header(&path.join("vcfheader.vcf").display().to_string())?;
        merged = file.meta_data_in_input_order();
        original_callset = std::fs::read(path.join("callset.json")).unwrap_or_default();
        existing =
            gdb::callsets_of(&String::from_utf8_lossy(&original_callset)).ok_or_else(|| {
                limitation(
                    "The workspace's callset.json does not give its rows from 0 on, each once.",
                )
            })?;
        // `checkDuplicateCallsetsForIncrementalImport`.
        for gdb::Callset { sample: name, .. } in &existing {
            if let Some(sample) = samples.iter().find(|sample| &sample.name == name) {
                return Err(Thrown::non_user(
                    "org.genomicsdb.exception.GenomicsDBException",
                    format!(
                        "Duplicate sample name found: {name}. Sample was originally in {}",
                        sample.path
                    ),
                ));
            }
        }
        // `getMaxValidRowIndex` over the first partition's array.
        if let Some(array) = workspace_arrays(path).first() {
            let (lower, max_valid) = row_bounds(&path.join(array));
            first_row = max_valid + 1;
            lowest_bound = lower;
        }
        if first_row != existing.len() as i64 {
            return Err(limitation(
                "A workspace whose row bounds and callsets disagree is not updated.",
            ));
        }
    }

    // The vid map and the schema come first: a refusal here leaves nothing behind. An update reads
    // the workspace's own (`generateVidMapFromFile`).
    let mut vid = match &update_path {
        Some(path) => std::fs::read_to_string(path.join("vidmap.json"))
            .map_err(|error| error.to_string())
            .and_then(|text| gdb::VidMap::from_json(&text))
            .map_err(|reason| {
                limitation(&format!(
                    "The workspace's vidmap.json is not read ({reason})."
                ))
            })?,
        None => gdb::vid_map(&merged).map_err(|reason| limitation(&reason))?,
    };
    if merge_contigs != 0 {
        vid.retain_contigs(|name| intervals.iter().any(|interval| interval.contig == name));
        merged_arrays = Some(vid.coalesce(merge_contigs.into()));
    }
    let partitions = partitions(&vid, &intervals, merged_arrays);
    let schema = gdb::Schema::new(&vid, &merged).map_err(|reason| limitation(&reason))?;

    let (workspace_path, mut workspace) = if let Some(path) = &update_path {
        for partition in &partitions {
            let array = path.join(&partition.name);
            let stored = std::fs::read(array.join("__array_schema.tdb")).unwrap_or_default();
            if !schema.is_that_of(&stored) {
                return Err(limitation(&format!(
                    "The array {} is laid out other than its workspace's vidmap.json says.",
                    partition.name
                )));
            }
        }
        existing.extend(callsets(first_row));
        let workspace = Workspace {
            path: path.clone(),
            finished: false,
            update: Some(Update {
                added: Vec::new(),
                callset: original_callset,
            }),
        };
        write_file(
            &path.join("callset.json"),
            gdb::callset_json(&existing).as_bytes(),
        )?;
        (path.clone(), workspace)
    } else {
        // `overwriteCreateOrCheckWorkspace`.
        let workspace_argument = argument(parser, "genomicsdb-workspace-path")
            .expect("the parser requires one of the two workspace arguments");
        check_uri(&workspace_argument)?;
        let workspace_path = PathBuf::from(workspace_absolute_path(&workspace_argument));
        create_workspace(&workspace_path, &workspace_argument, overwrite)?;
        let workspace = Workspace {
            path: workspace_path.clone(),
            finished: false,
            update: None,
        };
        write_file(&workspace_path.join("__tiledb_workspace.tdb"), &[])?;

        write_file(
            &workspace_path.join("callset.json"),
            gdb::callset_json(&callsets(0).collect::<Vec<_>>()).as_bytes(),
        )?;
        write_file(
            &workspace_path.join("vidmap.json"),
            vid.to_json().as_bytes(),
        )?;
        let header = VcfHeader {
            lines: merged.clone(),
            samples: Vec::new(),
        };
        write_file(
            &workspace_path.join("vcfheader.vcf"),
            header.write().as_bytes(),
        )?;
        (workspace_path, workspace)
    };

    // `executeImport`: batch after batch, each partition in turn, each sample in sorted order.
    if samples.is_empty() {
        // `--header` with `--variant` names no sample, and the count of batches divides by theirs.
        return Err(Thrown::non_user(
            "java.lang.ArithmeticException",
            "/ by zero",
        ));
    }
    let opened = open_samples(&samples)?;
    // `lb + batchSize - 1` in Java's `int`, under the first row: the native loader then has room for
    // one sample's stream, and a second one is past the end of the array that lists them.
    let last_of_batch = (first_row as i32).wrapping_add(asked_batch).wrapping_sub(1);
    if asked_batch < 0 && i64::from(last_of_batch) < first_row && samples.len() > 1 {
        if bypass {
            return Err(limitation(
                "GATK imports the first sample alone under a negative --batch-size with \
                 --bypass-feature-reader, and says nothing of the others.",
            ));
        }
        return Err(Thrown::non_user(
            "java.lang.ArrayIndexOutOfBoundsException",
            "Index 3 out of bounds for length 3",
        ));
    }
    if number_or(parser, "genomicsdb-segment-size", 1) == 0 {
        return Err(limitation(
            "GATK's native importer ends the whole process under --genomicsdb-segment-size 0.",
        ));
    }
    let mut counter = 0u64;
    let mut last_stamp = 0u128;
    let last_row = first_row + samples.len() as i64 - 1;
    let row_count = first_row as usize + samples.len();
    let mut lower = 0usize;
    while lower < samples.len() {
        let upper = (lower + batch_size).min(samples.len());
        for sample in &samples[lower..upper] {
            assert_index(sample)?;
        }
        for partition in &partitions {
            let array = workspace_path.join(&partition.name);
            let meta = array.join("genomicsdb_meta_dir");
            if lower == 0 && update_path.is_none() {
                std::fs::create_dir_all(&meta).map_err(|error| {
                    limitation(&format!("Creating the array failed ({error})."))
                })?;
                write_file(&array.join(".__consolidation_lock"), &[])?;
                write_file(
                    &array.join("__array_schema.tdb"),
                    &schema.serialize(&array.display().to_string()),
                )?;
                write_file(
                    &meta.join("genomicsdb_column_bounds.json"),
                    gdb::column_bounds_json(partition.begin, partition.end).as_bytes(),
                )?;
            }
            let row_bound = (first_row + (upper as i64) - 1).min(last_row);
            let meta_file = meta.join(format!("genomicsdb_meta_{}.json", uuid_like(&mut counter)));
            write_file(
                &meta_file,
                gdb::row_bounds_json(lowest_bound, row_bound).as_bytes(),
            )?;
            if let Some(update) = workspace.update.as_mut() {
                update.added.push(meta_file);
            }

            let rows: Vec<Row> = (lower..upper)
                .map(|row| Row {
                    sample: &samples[row],
                    opened: &opened[row],
                    intervals: &partition.intervals,
                    row: first_row + row as i64,
                    bypass,
                })
                .collect();
            let (name, stamp) = fragment_name(&mut counter, last_stamp);
            let fragment = array.join(name);
            if let Some(update) = workspace.update.as_mut() {
                update.added.push(fragment.clone());
            }
            if write_fragment(&schema, &rows, row_count, partition.begin, fragment)? {
                last_stamp = stamp;
            }
        }
        lower = upper;
    }

    if consolidated && incremental {
        // Every array's fragments are first written as one beside them, under a name TileDB does not
        // look at: a failure so far leaves the workspace as it was.
        let mut whole = Vec::with_capacity(partitions.len());
        for partition in &partitions {
            let array = workspace_path.join(&partition.name);
            let (name, stamp) = fragment_name(&mut counter, last_stamp);
            last_stamp = stamp;
            let hidden = array.join(format!(".{name}"));
            if let Some(update) = workspace.update.as_mut() {
                update.added.push(hidden.clone());
            }
            let fragments = consolidate(&schema, &array, hidden.clone())?;
            whole.push((array, name, hidden, fragments));
        }
        workspace.finished = true;
        for (array, name, hidden, fragments) in whole {
            let meta = array.join("genomicsdb_meta_dir");
            let failed = |error: std::io::Error| {
                limitation(&format!(
                    "Putting the consolidated fragment of {} in place failed ({error}).",
                    array.display()
                ))
            };
            let bounds: Vec<PathBuf> = (std::fs::read_dir(&meta).map_err(failed)?.flatten())
                .filter(|entry| {
                    (entry.file_name().to_string_lossy()).starts_with("genomicsdb_meta_")
                })
                .map(|entry| entry.path())
                .collect();
            write_file(
                &meta.join(format!("genomicsdb_meta_{}.json", uuid_like(&mut counter))),
                gdb::row_bounds_json(lowest_bound, last_row).as_bytes(),
            )?;
            bounds
                .iter()
                .try_for_each(std::fs::remove_file)
                .map_err(failed)?;
            if hidden.is_dir() {
                std::fs::rename(&hidden, array.join(name)).map_err(failed)?;
                (fragments.iter())
                    .try_for_each(std::fs::remove_dir_all)
                    .map_err(failed)?;
            }
        }
    }

    workspace.finished = true;
    Ok(Some("true".to_string()))
}

/// A fragment's directory name and the milliseconds in it, which are past `last`.
fn fragment_name(counter: &mut u64, last: u128) -> (String, u128) {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|elapsed| elapsed.as_millis())
        .unwrap_or(0)
        .max(last + 1);
    let thread = 140_000_000_000_000u64 + u64::from(std::process::id());
    let name = format!("__{}{thread}_{stamp}", uuid_like(counter));
    (name, stamp)
}

/// `tiledb_array_consolidate` of one array: its fragments written as one to `directory`, which the
/// caller puts in their place. The fragments, of which nothing is written when there is only one.
fn consolidate(
    schema: &gdb::Schema,
    array: &Path,
    directory: PathBuf,
) -> Result<Vec<PathBuf>, Thrown> {
    use gatk_tools::in_order::{threads, with_pool};
    let failed = |reason: String| limitation(&reason);
    let mut writer = gdb::FragmentWriter::new(schema, directory);
    let threads = threads();
    let work = |tile: gdb::Tile| schema.encode(&tile);
    let fragments = with_pool(threads, work, |pool| -> Result<_, gdb::Reason> {
        let mut tiles = gdb::Tiles::new(schema);
        let mut asked = std::collections::VecDeque::new();
        let mut written = Ok(());
        let mut finish = |ticket| {
            let tile = pool.take(ticket);
            if written.is_ok() {
                written = writer.append(tile);
            }
        };
        let fragments = schema.stored_cells(array, |cell| {
            asked.extend(tiles.push(cell).map(|tile| pool.put(tile)));
            if asked.len() > 2 * threads {
                asked.pop_front().into_iter().for_each(&mut finish);
            }
        })?;
        asked.extend(tiles.rest().map(|tile| pool.put(tile)));
        asked.into_iter().for_each(&mut finish);
        written.map(|()| fragments)
    });
    let fragments = fragments.map_err(failed)?;
    writer.finish().map_err(failed)?;
    Ok(fragments)
}

/// `TileDBUtils::initialize_workspace`, with the reference's words for what it returns.
fn create_workspace(path: &Path, argument: &str, overwrite: bool) -> Result<(), Thrown> {
    let not_created = || Thrown::user(format!("Error creating GenomicsDB workspace: {argument}"));
    if path.is_file() {
        return Err(Thrown::user(format!(
            "Error creating GenomicsDB workspace: {argument} already exists and is not a directory"
        )));
    }
    if is_tiledb_directory(path, "__tiledb_workspace.tdb") {
        if !overwrite {
            return Err(Thrown::user(format!(
                "Error creating GenomicsDB workspace: {argument} already exists"
            )));
        }
        std::fs::remove_dir_all(path).map_err(|_| not_created())?;
    }
    // `StorageManager::workspace_create`.
    if let Some(parent) = path.parent() {
        for marker in [
            "__tiledb_workspace.tdb",
            "__tiledb_group.tdb",
            "__array_schema.tdb",
            "__metadata_schema.tdb",
        ] {
            if is_tiledb_directory(parent, marker) {
                return Err(not_created());
            }
        }
    }
    std::fs::create_dir(path).map_err(|_| not_created())
}

fn is_tiledb_directory(path: &Path, marker: &str) -> bool {
    path.is_dir() && path.join(marker).is_file()
}

/// What `getReaderFromPath` refuses of an input's index, the one the sample map names or the one
/// beside the input: that there is none, or what it holds.
fn assert_index(sample: &Sample) -> Result<(), Thrown> {
    let source = format!("file://{}", java_absolute_path(&sample.path));
    let refused = |message: &str| {
        Thrown::user(format!(
            "Failed to create reader from {source} because of the following error:\n\t{message}, \
             for input source: {source}"
        ))
    };
    let has = |ending: &str| Path::new(&format!("{}{ending}", sample.path)).exists();
    let indexed = if sample.path.ends_with(".gz") {
        has(".tbi")
    } else {
        has(".idx")
    };
    let named = |index: &String| Path::new(index).exists();
    if !indexed && !sample.index.as_ref().is_some_and(named) {
        return Err(refused(
            "An index is required, but none found with file ending .idx",
        ));
    }
    let index = index_of(sample);
    if sample.path.ends_with(".gz") {
        return match gatk_engine::feature_index::tabix(&index)? {
            Some(_) => Ok(()),
            None => Err(gatk_engine::feature_index::cut(&index).into()),
        };
    }
    let bytes = std::fs::read(&index).map_err(|_| unreadable(&index))?;
    match gatk_engine::feature_index::tribble(&bytes) {
        Ok(_) => Ok(()),
        Err(error) if error.class.starts_with("htsjdk.tribble.") => {
            Err(refused(&error.message.unwrap_or_default()))
        }
        Err(error) => Err(error.into()),
    }
}

/// The index the sample map names, or the one beside the input.
fn index_of(sample: &Sample) -> String {
    let beside = || gatk_tools::index_feature_file::default_output(&sample.path);
    sample.index.clone().unwrap_or_else(beside)
}

/// Each sample's header.
fn open_samples(samples: &[Sample]) -> Result<Vec<htsjdk_vcf::reader::VcfFile>, Thrown> {
    let header = |sample: &Sample| read_header(&sample.path).map(|(_, file)| file);
    samples.iter().map(header).collect()
}

/// The contigs the `.tbi` at `index` lists, in the file's order: htsjdk and htslib both name a
/// contig when they meet its first record.
pub(crate) fn tabix_contigs(index: &str) -> Option<Vec<String>> {
    let contigs = gatk_engine::feature_index::tabix(index).ok()??;
    Some(contigs.into_iter().map(|(name, _)| name).collect())
}

/// One sample of a batch and what of it goes into one array.
struct Row<'a> {
    sample: &'a Sample,
    /// Its header.
    opened: &'a htsjdk_vcf::reader::VcfFile,
    /// The one interval, or the contigs of the array, one query after another
    /// (`MultiChromosomeIterator`), each with where its contig is among the columns.
    intervals: &'a [(gatk_engine::interval::SimpleInterval, i64)],
    row: i64,
    bypass: bool,
}

/// Some of a sample's lines, read for the interval of that number, and whether the one before them
/// is on its contig.
struct Lines {
    text: String,
    interval: usize,
    seen_contig: bool,
}

/// The pieces of a sample's lines in one interval.
type Read<'a> = Box<dyn Iterator<Item = Result<Lines, Thrown>> + Send + 'a>;

impl Row<'_> {
    /// The sample's lines, interval after interval. The first is opened here, the others when the
    /// one before is read.
    fn lines(
        &self,
        size: usize,
    ) -> Result<impl Iterator<Item = Result<Lines, Thrown>> + '_, Thrown> {
        let places = Places::read(&index_of(self.sample)).map(Arc::new);
        let open = move |at: usize| self.lines_in(at, places.as_ref(), size);
        let first = (!self.intervals.is_empty()).then(|| open(0)).transpose()?;
        let later = (1..self.intervals.len()).flat_map(move |at| {
            open(at).unwrap_or_else(|thrown| Box::new(std::iter::once(Err(thrown))) as Read)
        });
        Ok(first.into_iter().flatten().chain(later))
    }

    /// Its lines in interval `at`: those the reference's index query reads where `places` says, and
    /// all of them when there is no index this reads.
    fn lines_in<'s>(
        &'s self,
        at: usize,
        places: Option<&Arc<Places>>,
        size: usize,
    ) -> Result<Read<'s>, Thrown> {
        let path = &self.sample.path;
        let interval = &self.intervals[at].0;
        let (contig, end) = (interval.contig.as_str(), interval.end);
        let long = places.and_then(|places| LongReader::open(path, places.clone()));
        let indexed = long.is_some();
        let reader = match long {
            Some(long) => lines_near(long, std::slice::from_ref(interval)),
            None => {
                let (_, mut reader) = open_feature_stream(path)?;
                reader.read_header().map_err(|_| unreadable(path))?;
                reader
            }
        };
        let mut pieces = crate::vcf_stream::Pieces::new(reader, None, size);
        let (mut on_contig, mut over) = (false, false);
        Ok(Box::new(std::iter::from_fn(move || {
            if over {
                return None;
            }
            let text = match pieces.next()? {
                Ok(piece) => piece.text,
                Err(_) if indexed => {
                    return Some(Err(limitation(&misindexed(path))));
                }
                Err(_) => return Some(Err(self.unread())),
            };
            let seen_contig = on_contig;
            let mut last = text.lines().next_back().unwrap_or_default().split('\t');
            on_contig = last.next() == Some(contig);
            // A sorted file has nothing for the interval after a line past it.
            over = if on_contig {
                let position = last.next().and_then(|text| text.parse::<i32>().ok());
                position.is_some_and(|position| position > end)
            } else {
                let on = |line: &str| line.split('\t').next() == Some(contig);
                seen_contig || text.lines().any(on)
            };
            Some(Ok(Lines {
                text,
                interval: at,
                seen_contig,
            }))
        })))
    }

    fn unread(&self) -> Thrown {
        limitation(&format!(
            "{} has a record this port's reader refuses, and the reference only refuses it, in \
             its own words, if an interval reaches it.",
            self.sample.path
        ))
    }

    /// `reader.query(contig, start, end)` through the `NoMnpIterator`, which `bypass` goes without
    /// as the native reader does, then the conversion: the cells of `lines` in the interval.
    ///
    /// A record line on another contig or past the interval is never decoded, as the reference's
    /// index query never reads it.
    fn cells(
        &self,
        schema: &gdb::Schema,
        plain: Option<&gdb::PlainCells>,
        lines: &Lines,
    ) -> Vec<Result<gdb::Cell, Thrown>> {
        use crate::vcf_stream::{Body, Records, Taken};
        /// What a line is without decoding it.
        enum Line {
            Cell(gdb::Cell),
            OtherContig,
            Past,
        }
        let file = self.opened;
        let (interval, contig_offset) = &self.intervals[lines.interval];
        let contig = interval.contig.as_str();
        let (from, to) = (i64::from(interval.start), i64::from(interval.end));
        let mut packer = gdb::Packer::new(schema);
        let mut plain_packer = gdb::Packer::new(schema);
        let mut seen_contig = lines.seen_contig;
        let mut take = |line: &str| -> Option<Line> {
            let mut fields = line.split('\t');
            let on_contig = fields.next() == Some(contig);
            let position = fields.next().and_then(|text| text.parse::<i64>().ok());
            seen_contig |= on_contig;
            if (seen_contig && !on_contig) || (on_contig && position.is_some_and(|at| at > to)) {
                return Some(Line::Past);
            }
            if !on_contig {
                return Some(Line::OtherContig);
            }
            // A plain reference block line in the interval becomes its cell without being
            // decoded. A line whose position does not parse is decoded, and refused there.
            let cell = plain?.cell(&mut plain_packer, line, contig, self.row, *contig_offset)?;
            // What the decoded record's interval test lets through, read off the cell.
            let stop = cell.end() - contig_offset + 1;
            (stop >= from).then_some(Line::Cell(cell))
        };
        // `parseVCFLine` parses the genotypes of a header whose samples are not in their names'
        // order, and the stream then has them as they are written again.
        let samples = &file.header.samples;
        let rewritten = !self.bypass && !samples.is_sorted();
        let encoder = rewritten.then(|| htsjdk_vcf::encoder::VcfEncoder::new(&file.header));
        let mut records = Records::new(Body::Text(lines.text.lines()), file, 0).deferring(file);
        let mut cells = Vec::new();
        let refused = loop {
            let mut record = match records.next_with(&mut take) {
                // Past the interval, or past the lines.
                None | Some(Ok(Taken::Line(Line::Past))) => return cells,
                Some(Ok(Taken::Line(Line::Cell(cell)))) => {
                    cells.push(Ok(cell));
                    continue;
                }
                Some(Ok(Taken::Line(Line::OtherContig))) => continue,
                Some(Ok(Taken::Record(record))) => record,
                Some(Err(_)) => break self.unread(),
            };
            if record.contig != contig || record.start > to || record.stop < from {
                continue;
            }
            if !self.bypass
                && gatk_tools::reference_confidence_merger::is_unmixed_mnp_ignoring_non_ref(&record)
            {
                break Thrown::user(format!(
                    "Bad input: GenomicsDBImport does not support GVCFs with MNPs. MNP found at \
                     {}:{:2} in VCF {}",
                    record.contig,
                    record.start,
                    java_absolute_path(&self.sample.path)
                ));
            }
            // htsjdk hands the library a set of filters, which its encoder writes sorted.
            if let (false, Some(filters)) = (self.bypass, &mut record.filters) {
                filters.sort();
                filters.dedup();
            }
            let encoded = encoder.as_ref().map(|encoder| encoder.encode(&record));
            let line = match &encoded {
                Some(Ok(line)) => line,
                Some(Err(_)) => break self.unread(),
                None => records.line(),
            };
            let columns = line.trim_end_matches(['\n', '\r']).splitn(9, '\t').nth(8);
            match schema.cell(&mut packer, &record, columns, self.row, *contig_offset) {
                Ok(cell) => cells.push(Ok(cell)),
                Err(reason) if reason == gdb::NATIVE_FAILURE => break Thrown::user(reason),
                Err(reason) => break limitation(&reason),
            }
        };
        cells.push(Err(refused));
        cells
    }
}

/// The fragment of `rows`, one partition of a batch, written to `directory`; whether there was a
/// cell to write. The threads make the cells and compress the tiles; the loader between them,
/// which orders the cells, is the calling thread's.
fn write_fragment(
    schema: &gdb::Schema,
    rows: &[Row],
    row_count: usize,
    partition_begin: i64,
    directory: PathBuf,
) -> Result<bool, Thrown> {
    use crate::vcf_stream::{made_ahead, piece_size};
    use gatk_tools::in_order::{threads, with_pool, write_behind, Numbered};
    enum Job {
        /// Those of the piece of that number of a row's lines.
        Cells(usize, usize),
        Tile(gdb::Tile),
    }
    enum Answer {
        Cells(Result<Option<Vec<Result<gdb::Cell, Thrown>>>, Thrown>),
        Tile(gdb::EncodedTile),
    }
    let plain = schema.plain_cells();
    let inputs = (rows.iter())
        .map(|row| row.lines(piece_size(rows.len())).map(Numbered::new))
        .collect::<Result<Vec<_>, _>>()?;
    let work = |job: Job| match job {
        Job::Cells(row, number) => {
            let lines = inputs[row].take(number).transpose();
            let cells = |lines: Lines| rows[row].cells(schema, plain.as_ref(), &lines);
            Answer::Cells(lines.map(|lines| lines.map(cells)))
        }
        Job::Tile(tile) => Answer::Tile(schema.encode(&tile)),
    };
    let mut writer = gdb::FragmentWriter::new(schema, directory);
    let mut unwritten = None;
    let write = |tile| {
        if unwritten.is_none() {
            unwritten = writer.append(tile).err();
        }
    };
    let refused = std::cell::RefCell::new(None);
    let threads = threads();
    let most = 2 * threads;
    let loaded = with_pool(threads, work, |pool| {
        write_behind(write, |write| -> Result<(), gdb::Reason> {
            let mut cells: Vec<Box<dyn Iterator<Item = Result<gdb::Cell, String>> + '_>> =
                Vec::with_capacity(rows.len());
            for row in 0..rows.len() {
                let mut made = made_ahead(
                    most.div_ceil(rows.len()),
                    move |number| pool.put(Job::Cells(row, number)),
                    move |ticket| match pool.take(ticket) {
                        Answer::Cells(cells) => cells,
                        Answer::Tile(_) => unreachable!("the lines' ticket"),
                    },
                );
                let mut over = false;
                let refused = &refused;
                cells.push(Box::new(std::iter::from_fn(move || {
                    if over {
                        return None;
                    }
                    match made.next()?.flatten() {
                        Ok(cell) => Some(Ok(cell)),
                        Err(thrown) => {
                            over = true;
                            *refused.borrow_mut() = Some(thrown);
                            Some(Err("refused".to_string()))
                        }
                    }
                })));
            }
            let mut asked = std::collections::VecDeque::new();
            let mut finish = |ticket| match pool.take(ticket) {
                Answer::Tile(tile) => write(tile),
                Answer::Cells(_) => unreachable!("a tile's ticket"),
            };
            let mut tiles = gdb::Tiles::new(schema);
            gdb::load(cells, row_count, partition_begin, &mut |cell| {
                if let Some(tile) = tiles.push(cell) {
                    asked.push_back(pool.put(Job::Tile(tile)));
                    if asked.len() > most {
                        let first = asked.pop_front().expect("one was just asked for");
                        finish(first);
                    }
                }
                Ok(())
            })?;
            asked.extend(tiles.rest().map(|tile| pool.put(Job::Tile(tile))));
            asked.into_iter().for_each(finish);
            Ok(())
        })
    });
    if let Some(thrown) = refused.into_inner() {
        return Err(thrown);
    }
    let failed = |reason: String| limitation(&reason);
    loaded.map_err(failed)?;
    unwritten.map_or(Ok(()), Err).map_err(failed)?;
    writer.finish().map_err(failed)
}
