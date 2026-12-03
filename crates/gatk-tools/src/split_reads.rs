//! Ported from `org.broadinstitute.hellbender.tools.SplitReads` (GATK 4.7.0.0; `SplitReads.java`
//! is unchanged since 4.6.2.0), with the `readersplitters` package it uses.
//!
//! The seventh whole tool of the record-transform archetype, and the first whose `-O` is a
//! **directory** and whose run opens more than one writer. Its `apply` is one line; everything
//! worth porting is in which files exist and what header each one got.
//!
//! ```java
//! public void apply(GATKRead read, ReferenceContext r, FeatureContext f) {
//!     outs.computeIfAbsent(getKey(splitters, read), this::createUnknownOutOnDemand).addRead(read);
//! }
//! ```
//!
//! # Every output file of a run has a different header
//!
//! `createSAMWriter` calls `getHeaderForSAMWriter`, which **adds** a `@PG` record to the reads
//! header in place and hands back the same object. A writer serialises the header when it is
//! created, so the nth writer's file carries n records for this one tool, `GATK SplitReads`, then
//! `GATK SplitReads.1`, `.2`. Measured: splitting by library writes four files whose `@PG` lists
//! are one, two, three and four entries long, and the fourth is the on-demand `unknown` writer,
//! created during the traversal rather than before it.
//!
//! Nothing in this archetype's first six tools could show that, because they open one writer.
//! [`crate::sam_output::header_for_sam_writer`] already reproduced the in-place mutation; here it
//! is observable.
//!
//! # The files come from the header, not from the reads
//!
//! `createWriters` takes the cross product of each splitter's `getSplitsBy(header)`, and
//! `ReadGroupSplitter.getSplitsBy` maps `header.getReadGroups()` through its selector. A read group
//! that no read belongs to still gets a file, and that file is a valid empty BAM with an index.
//!
//! The cross product **does not deduplicate**: two read groups with the same sample give the same
//! key twice, so `prepareSAMFileWriter` runs twice on one path and only the second writer is ever
//! closed. The file that survives is the second writer's, and it carries the first writer's `@PG`
//! record too, because that record was added to the shared header before the second writer read
//! it.
//!
//! # A null value is spelled two ways, and on three splitters that aborts the run
//!
//! `addKey` concatenates the value as an `Object`, so a read group with no `LB` contributes the
//! four characters `null` to the key built from the header. `getKey` substitutes
//! `UNKNOWN_OUT_PREFIX` for the same null, so the key built from a read says `unknown`. The read's
//! key is therefore not in the map, and `createUnknownOutOnDemand` accepts exactly one string,
//! `.unknown`:
//!
//! * with one splitter the read's key **is** `.unknown`, so a writer is made on demand and the run
//!   finishes with one empty `.null` file and one `.unknown` file holding the reads;
//! * with three splitters it is `.s2.rg3.unknown`, which is refused:
//!   `ShouldNeverReachHereException`, and the whole run dies.
//!
//! # A read with no read group at all is a null pointer
//!
//! `ReadGroupSplitter.getSplitBy` runs its selector on `getSAMReadGroupRecord(record, header)`,
//! which is null when the read carries no `RG`. What saves the tool is a filter rather than the
//! tool: `WellformedReadFilter`'s `HAS_READ_GROUP` drops the read first. Measured with that filter
//! disabled, the run ends in `java.lang.NullPointerException`.
//!
//! # Reading this file without reading Rust
//!
//! - `Option<String>` is "a string or nothing", the Java `String` that may be null; the
//!   compiler makes every use say what to do with the nothing, which is how the two spellings
//!   of null below stay apart (`unwrap_or("null")` against `unwrap_or("unknown")`);
//! - `Result<T, E>` is "a value or an error", how this file models a Java exception; a `?`
//!   after a call hands its error straight back to the caller;
//! - [`RunResult`] nests two of them: the outer error is an I/O failure reading or writing, the
//!   inner one is the tool's own refusal;
//! - `&[Splitter]` is a borrowed, read-only view of an array; the caller keeps ownership;
//! - `.iter().position(..)` is the index of the first match, or `None`: the stand-in here for
//!   the `LinkedHashMap` lookup.

use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

use gatk_engine::reads::{ReadsDataSource, ReadsError};

use crate::sam_output::{header_for_sam_writer, Options};

/// `GATKTool.getToolName()` for this tool.
pub const TOOL_NAME: &str = "GATK SplitReads";

/// `UNKNOWN_OUT_PREFIX`: what a **read** contributes when its splitter has no value for it.
///
/// ```java
/// return key == null ? UNKNOWN_OUT_PREFIX : key.toString();
/// ```
pub const UNKNOWN_OUT_PREFIX: &str = "unknown";

/// What a **header** contributes for the same missing value, because `addKey` concatenates the
/// value as an `Object` and Java prints a null reference as these four characters:
///
/// ```java
/// addKey(listKeys, listIndex + 1, key + "." + newKey, adder);
/// ```
pub const NULL_FROM_THE_HEADER: &str = "null";

/// The three `ReaderSplitter`s this tool offers, in the order `onTraversalStart` adds them: the
/// order of the key's components is the order of the arguments in the source, not the order they
/// were given on the command line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Splitter {
    /// `--split-sample`, `SampleNameSplitter`.
    Sample,
    /// `--split-read-group`, `ReadGroupIdSplitter`.
    ReadGroupId,
    /// `--split-library-name`, `LibraryNameSplitter`.
    LibraryName,
}

impl Splitter {
    /// The selector a `ReadGroupSplitter` applies to a read group: `getSplitByFunction()`, which
    /// is `SAMReadGroupRecord::getSample`, `::getId` or `::getLibrary`. The ID is always present;
    /// `SM` and `LB` may be absent, which is Java's null.
    fn value(self, group: &htsjdk_bam::header::ReadGroup) -> Option<String> {
        match self {
            Splitter::Sample => group.attributes.get("SM").map(str::to_string),
            Splitter::ReadGroupId => Some(group.id.clone()),
            Splitter::LibraryName => group.attributes.get("LB").map(str::to_string),
        }
    }

    /// `getSplitsBy(header)`: the selector over **every** read group, duplicates and nulls kept.
    pub fn splits_by(self, header: &SamHeader) -> Vec<Option<String>> {
        header
            .read_groups
            .iter()
            .map(|group| self.value(group))
            .collect()
    }

    /// `getSplitBy(record, header)`: the selector over the read's own read group.
    ///
    /// [`NoReadGroup`] is the null pointer the reference dereferences: the selector is applied to
    /// a null read group rather than guarded against one.
    pub fn split_by(
        self,
        read: &BamRecord,
        header: &SamHeader,
    ) -> Result<Option<String>, NoReadGroup> {
        // `ReadUtils.getSAMReadGroupRecord(record, header)`: the read's `RG` tag looked up in the
        // header. A read with no `RG`, or one naming a group the header lacks, both give Java a
        // null group; both are the error here. `let ... = match` binds the tag's string or
        // returns early.
        let id = match read.tags.get(Tag::new(b"RG")) {
            Some(TagValue::Str(id)) => id.clone(),
            _ => return Err(NoReadGroup),
        };
        let group = header
            .read_groups
            .iter()
            .find(|group| group.id == id)
            .ok_or(NoReadGroup)?;
        Ok(self.value(group))
    }
}

/// The read had no read group to ask, and the reference asked it anyway:
///
/// ```java
/// return getSplitByFunction().apply(ReadUtils.getSAMReadGroupRecord(record, header));
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NoReadGroup;

impl NoReadGroup {
    /// The reference throws out of a method reference applied to null, and the message is empty.
    pub fn message(&self) -> String {
        "null".to_string()
    }

    /// The class of what the reference throws.
    pub fn class(&self) -> &'static str {
        "java.lang.NullPointerException"
    }
}

/// Why a run stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SplitError {
    /// A read that cannot answer any splitter.
    NoReadGroup(NoReadGroup),
    /// `createUnknownOutOnDemand` was handed a key it does not recognise, which is any key with a
    /// missing value in it other than the whole key being `.unknown`.
    UnrecognizedKey(String),
}

impl SplitError {
    /// The message of what the reference throws. The unrecognised key's is
    /// `"Unrecognized attribute value found: " + attributeValue`.
    pub fn message(&self) -> String {
        match self {
            SplitError::NoReadGroup(error) => error.message(),
            SplitError::UnrecognizedKey(key) => {
                format!("Unrecognized attribute value found: {key}")
            }
        }
    }

    /// The class of what the reference throws; `$` is how Java names the nested class
    /// `GATKException.ShouldNeverReachHereException`.
    pub fn class(&self) -> &'static str {
        match self {
            SplitError::NoReadGroup(error) => error.class(),
            SplitError::UnrecognizedKey(_) => {
                "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException"
            }
        }
    }
}

/// `addKey`: the cross product of the splitters' header values, **in order and with duplicates**.
///
/// One `.value` per splitter, and a missing value spelled [`NULL_FROM_THE_HEADER`]. With no
/// splitters at all this is a single empty key, which is what makes a run with no `--split-*`
/// write one file named after the input.
///
/// Java recurses (`addKey(listKeys, listIndex + 1, ...)`); the loop here builds the same list
/// level by level, the first splitter's value varying slowest, which is the recursion's order.
pub fn keys_from_header(header: &SamHeader, splitters: &[Splitter]) -> Vec<String> {
    let mut keys = vec![String::new()];
    for splitter in splitters {
        let values = splitter.splits_by(header);
        let mut next = Vec::with_capacity(keys.len() * values.len());
        for key in &keys {
            for value in &values {
                // `as_deref` views an `Option<String>` as an `Option<&str>` so the fallback can be
                // a plain string literal.
                next.push(format!(
                    "{key}.{}",
                    value.as_deref().unwrap_or(NULL_FROM_THE_HEADER)
                ));
            }
        }
        keys = next;
    }
    keys
}

/// `getKey`: the same shape for one read, with a missing value spelled [`UNKNOWN_OUT_PREFIX`].
///
/// ```java
/// .reduce("", (acc, item) -> acc + "." + item);
/// ```
///
/// The first splitter that finds no read group ends it with [`NoReadGroup`], as the Java
/// `map` throws on the first.
pub fn key_for_read(
    read: &BamRecord,
    header: &SamHeader,
    splitters: &[Splitter],
) -> Result<String, NoReadGroup> {
    let mut key = String::new();
    for splitter in splitters {
        let value = splitter.split_by(read, header)?;
        key.push('.');
        key.push_str(value.as_deref().unwrap_or(UNKNOWN_OUT_PREFIX));
    }
    Ok(key)
}

/// One file the run left behind: its name, the BAM bytes, and the index bytes when
/// `--create-output-bam-index` is on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OutputFile {
    /// `<input base name><key><input extension>`.
    pub name: String,
    pub bam: Vec<u8>,
    pub index: Option<Vec<u8>>,
}

/// `prepareSAMFileWriter`: the file a key is written to.
///
/// ```java
/// pathSpec.getBaseName().orElse("") + keyName + pathSpec.getExtension().get()).toString());
/// ```
///
/// The directory is the caller's to add: `OUTPUT_DIRECTORY.toPath().resolve(...)`.
pub fn file_name(base_name: &str, key: &str, extension: &str) -> String {
    format!("{base_name}{key}{extension}")
}

/// What a run produces: every file in its output directory, or the refusal.
pub type RunResult = Result<Result<Vec<OutputFile>, SplitError>, ReadsError>;

/// `SplitReads`: the reads the traversal reaches, written into one file per key.
///
/// The order of the returned files is the order their writers were created, which is the order
/// their headers grew in: the nth carries n `@PG` records for this tool. A caller that wants them
/// by name sorts them itself, as the reference's own directory listing does.
pub fn split_reads(
    source: &ReadsDataSource,
    options: &Options,
    splitters: &[Splitter],
    base_name: &str,
    extension: &str,
    filter: &dyn Fn(&BamRecord) -> bool,
) -> RunResult {
    split_reads_with(
        source,
        options,
        splitters,
        base_name,
        extension,
        filter,
        htsjdk_bgzf::DEFAULT_COMPRESSION_LEVEL,
        htsjdk_bgzf::Deflater::Jdk,
    )
}

/// The same run with the writer's compression named, which is what a command line decides.
#[allow(clippy::too_many_arguments)]
pub fn split_reads_with(
    source: &ReadsDataSource,
    options: &Options,
    splitters: &[Splitter],
    base_name: &str,
    extension: &str,
    filter: &dyn Fn(&BamRecord) -> bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> RunResult {
    let input_header = source.header().clone();
    let records = crate::read_walker::traverse(source, &options.intervals, filter)?;

    // `outs`, a LinkedHashMap: a key put twice keeps its first position and takes the second
    // value, and the writer the first put made is never closed. What survives on disk is the
    // second writer's file, and it carries the @PG record the first writer's creation added.
    let mut keys: Vec<String> = Vec::new();
    let mut headers: Vec<SamHeader> = Vec::new();
    // The reads header the reference mutates in place, once per writer created.
    let mut growing = input_header.clone();
    // `prepareSAMFileWriter` plus `outs.put`, as a closure (a lambda that captures and updates
    // `growing`). `keys` and `headers` are passed in as `&mut`, borrowed writable references,
    // rather than captured, because the loop below also reads them between calls.
    let mut open_writer = |key: &str, keys: &mut Vec<String>, headers: &mut Vec<SamHeader>| {
        growing = header_for_sam_writer(&growing, TOOL_NAME, options);
        match keys.iter().position(|existing| existing == key) {
            Some(at) => headers[at] = growing.clone(),
            None => {
                keys.push(key.to_string());
                headers.push(growing.clone());
            }
        }
    };

    for key in keys_from_header(&input_header, splitters) {
        open_writer(&key, &mut keys, &mut headers);
    }

    let mut written: Vec<Vec<BamRecord>> = vec![Vec::new(); keys.len()];
    // `apply`, one read at a time: `outs.computeIfAbsent(getKey(...), ...)`.
    for record in &records {
        let key = match key_for_read(record, &input_header, splitters) {
            Ok(key) => key,
            Err(error) => return Ok(Err(SplitError::NoReadGroup(error))),
        };
        let at = match keys.iter().position(|existing| *existing == key) {
            Some(at) => at,
            None => {
                // `createUnknownOutOnDemand` accepts exactly one string and refuses every other.
                if key != format!(".{UNKNOWN_OUT_PREFIX}") {
                    return Ok(Err(SplitError::UnrecognizedKey(key)));
                }
                open_writer(&key, &mut keys, &mut headers);
                written.push(Vec::new());
                keys.len() - 1
            }
        };
        written[at].push(record.clone());
    }

    // `closeTool`: every writer in `outs` closed in insertion order. `.zip` walks two lists in
    // step, pairing each key with its header and its reads.
    let mut files = Vec::with_capacity(keys.len());
    for ((key, header), records) in keys.iter().zip(&headers).zip(&written) {
        let (bam, index) = crate::sam_output::write_records_with(
            header,
            records,
            options.create_output_bam_index,
            level,
            deflater,
        )?;
        files.push(OutputFile {
            name: file_name(base_name, key, extension),
            bam,
            index,
        });
    }
    Ok(Ok(files))
}

/// A file [`split_reads_to`] left, and its `.bai` when one was written.
pub type SplitFile = (std::path::PathBuf, Option<Vec<u8>>);

/// [`split_reads_with`] into `directory` as the reads come, holding neither the reads nor the
/// files: each file is written to a scratch file beside it, renamed once every read is written. The
/// first refusal, the traversal's or a key's, removes the scratch files and leaves `directory` as it
/// was. Returns each file in the order the files were opened.
///
/// The files hold what [`split_reads_with`] returns for them: the same keys, headers and reads in
/// the same order. Only where the reads wait differs, a writer per file instead of a list per
/// file, so peak memory no longer grows with the input.
// Nine arguments, each a command-line setting or a source; a struct would only rename them.
#[allow(clippy::too_many_arguments)]
pub fn split_reads_to(
    directory: &std::path::Path,
    source: &ReadsDataSource,
    options: &Options,
    splitters: &[Splitter],
    base_name: &str,
    extension: &str,
    filter: &dyn Fn(&BamRecord) -> bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<Vec<SplitFile>, crate::sam_output::RewriteError<SplitError>> {
    use crate::sam_output::RewriteError;
    // One BAM writer over a buffered file: the type every output file is written through.
    type Writer = htsjdk_bam::writer::BamWriter<std::io::BufWriter<std::fs::File>>;
    let input_header = source.header();
    // The reads, pulled one at a time by the loop in `run`; a source that cannot be queried
    // fails here, before any file is created.
    let records = crate::read_walker::traverse_iter(source, &options.intervals, false, filter)
        .map_err(RewriteError::Traversal)?;

    // As in `split_reads_with`: a key put twice keeps its first place and the second header.
    // The headers are settled before any file is opened, because a repeated key changes the
    // header of a file an earlier key named; opening the files only afterwards writes each with
    // the header that survives, as the second writer's file is the one the reference leaves.
    let mut keys: Vec<String> = Vec::new();
    let mut headers: Vec<SamHeader> = Vec::new();
    // The reads header the reference mutates in place, once per writer created: every
    // `prepareSAMFileWriter` adds one more `@PG` to it.
    let mut growing = input_header.clone();
    for key in keys_from_header(input_header, splitters) {
        growing = header_for_sam_writer(&growing, TOOL_NAME, options);
        match keys.iter().position(|existing| *existing == key) {
            Some(at) => headers[at] = growing.clone(),
            None => {
                keys.push(key);
                headers.push(growing.clone());
            }
        }
    }

    // Each file opened so far: where it goes, the scratch file it is written to meanwhile, and
    // whether it is indexed. `writers` runs alongside, one writer per entry, in the same order.
    let mut files: Vec<(std::path::PathBuf, std::path::PathBuf, bool)> = Vec::new();
    let mut writers: Vec<Writer> = Vec::new();
    // `prepareSAMFileWriter`'s file: create the scratch file and a writer over it, recording the
    // scratch file BEFORE the header is written, so a failure from here on still removes it.
    let open = |key: &str,
                header: &SamHeader,
                files: &mut Vec<(std::path::PathBuf, std::path::PathBuf, bool)>,
                writers: &mut Vec<Writer>|
     -> std::io::Result<()> {
        let path = directory.join(file_name(base_name, key, extension));
        let scratch = crate::sam_output::scratch_beside(&path);
        let file = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&scratch)?);
        files.push((path, scratch, false));
        let writer =
            htsjdk_bam::writer::BamWriter::with_compression(file, header, level, deflater)?;
        // htsjdk indexes only a coordinate-sorted BAM, whatever `--create-output-bam-index` says.
        let index = options.create_output_bam_index && crate::sam_output::indexes(header);
        files.last_mut().expect("just pushed").2 = index;
        writers.push(if index { writer.with_index() } else { writer });
        Ok(())
    };

    // The traversal, as a closure so that every `?` inside it lands in `ended` below and the
    // clean-up after it runs on every way out.
    let run = || -> Result<(), RewriteError<SplitError>> {
        // `onTraversalStart`: one file per key the header names, in `outs`'s order.
        for (key, header) in keys.iter().zip(&headers) {
            open(key, header, &mut files, &mut writers).map_err(RewriteError::Io)?;
        }
        // `apply`, one read at a time: `outs.computeIfAbsent(getKey(...), ...)`.
        for record in records {
            let record = record.map_err(RewriteError::Traversal)?;
            // A read with no read group, or one the header lacks, is the reference's
            // `NullPointerException` out of `getKey` (see [`NoReadGroup`]).
            let key = key_for_read(&record, input_header, splitters)
                .map_err(|error| RewriteError::Refusal(SplitError::NoReadGroup(error)))?;
            let at = match keys.iter().position(|existing| *existing == key) {
                Some(at) => at,
                None => {
                    // `createUnknownOutOnDemand` accepts exactly one string and refuses every other.
                    if key != format!(".{UNKNOWN_OUT_PREFIX}") {
                        return Err(RewriteError::Refusal(SplitError::UnrecognizedKey(key)));
                    }
                    // The unknown file opens on its first read, with one more `@PG` on the
                    // growing header, and takes the next place in `outs`.
                    growing = header_for_sam_writer(&growing, TOOL_NAME, options);
                    open(&key, &growing, &mut files, &mut writers).map_err(RewriteError::Io)?;
                    keys.push(key);
                    keys.len() - 1
                }
            };
            // `getWriter(key).addRead(read)`; a writer error is an I/O failure.
            writers[at]
                .write(&record)
                .map_err(|error| RewriteError::Io(std::io::Error::other(format!("{error:?}"))))?;
        }
        Ok(())
    };
    let ended = run();
    // `closeTool`: every writer finished in the order it was opened, each with its `.bai` when
    // it is indexed. Skipped once the traversal failed, whose files are removed below.
    let mut done = Vec::with_capacity(files.len());
    let mut finished = ended.and_then(|()| {
        for (writer, (path, scratch, index)) in writers.into_iter().zip(&files) {
            let (out, bai) = if *index {
                let (out, bai) = writer.finish_with_index().map_err(RewriteError::Io)?;
                (out, Some(bai))
            } else {
                (writer.finish().map_err(RewriteError::Io)?, None)
            };
            // `into_inner` flushes the buffer to the scratch file; its error is the flush's.
            out.into_inner()
                .map_err(|error| RewriteError::Io(error.into_error()))?;
            done.push((path.clone(), scratch.clone(), bai));
        }
        Ok(())
    });
    // Only when every file is complete does any of them take its real name, so a refusal or a
    // write error leaves no file. A rename that fails stops the rest and fails the run; the
    // files renamed before it stay.
    if finished.is_ok() {
        for (path, scratch, _) in &done {
            if let Err(error) = std::fs::rename(scratch, path) {
                finished = Err(RewriteError::Io(error));
                break;
            }
        }
    }
    // On any failure, every scratch file goes. `let _ =` ignores a removal that fails, as one
    // already renamed has no scratch file left to remove; the run's own error is the one kept.
    if let Err(error) = finished {
        for (_, scratch, _) in &files {
            let _ = std::fs::remove_file(scratch);
        }
        return Err(error);
    }
    // The files under their real names, in the order they were opened.
    Ok(done.into_iter().map(|(path, _, bai)| (path, bai)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use htsjdk_bam::header::ReadGroup;

    // Three read groups: two share sample `s1`, and `rg3` has no `LB`, which is Java's null
    // library. Those two features are what the tests below turn on.
    fn header() -> SamHeader {
        let mut header = SamHeader::default();
        for (id, sample, library) in [
            ("rg1", "s1", Some("lib1")),
            ("rg2", "s1", Some("lib2")),
            ("rg3", "s2", None),
        ] {
            let mut group = ReadGroup::new(id);
            group.attributes.set("SM", sample);
            if let Some(library) = library {
                group.attributes.set("LB", library);
            }
            header.read_groups.push(group);
        }
        header
    }

    // A read with its `RG` tag set to `group`, or with no `RG` at all for `None`.
    fn read(group: Option<&str>) -> BamRecord {
        let mut read = BamRecord::default();
        if let Some(group) = group {
            read.tags
                .insert(Tag::new(b"RG"), TagValue::Str(group.to_string()));
        }
        read
    }

    #[test]
    fn the_header_decides_the_keys_and_keeps_the_duplicates() {
        // One key per read group, not per sample: `getSplitsBy` maps every group and keeps the
        // repeat, which is what makes the reference open two writers for `.s1`.
        let keys = keys_from_header(&header(), &[Splitter::Sample]);
        assert_eq!(keys, [".s1", ".s1", ".s2"], "two read groups, one sample");
    }

    #[test]
    fn a_missing_library_is_null_from_the_header_and_unknown_from_a_read() {
        // The same missing `LB` is spelled two ways: the header's key concatenates Java's null
        // as "null", while a read's key falls back to "unknown". So `rg3`'s reads never find
        // the file the header opened for them.
        let header = header();
        assert_eq!(
            keys_from_header(&header, &[Splitter::LibraryName]),
            [".lib1", ".lib2", ".null"]
        );
        assert_eq!(
            key_for_read(&read(Some("rg3")), &header, &[Splitter::LibraryName]).unwrap(),
            ".unknown"
        );
    }

    #[test]
    fn no_splitters_at_all_is_one_empty_key() {
        // The recursion's base case with nothing to add: one key, empty, so one file named after
        // the input with no suffix.
        assert_eq!(keys_from_header(&header(), &[]), [""]);
        assert_eq!(
            key_for_read(&read(Some("rg1")), &header(), &[]).unwrap(),
            ""
        );
        assert_eq!(file_name("plain", "", ".bam"), "plain.bam");
    }

    #[test]
    fn a_read_with_no_read_group_is_the_reference_s_null_pointer() {
        // No `RG` tag: the selector is applied to a null read group, and the run dies with a
        // `NullPointerException` whose message is the string "null".
        let error = key_for_read(&read(None), &header(), &[Splitter::Sample]).unwrap_err();
        assert_eq!(error.class(), "java.lang.NullPointerException");
        assert_eq!(error.message(), "null");
    }

    /// The key that kills the run: three splitters, and the third has no value.
    #[test]
    fn three_splitters_build_a_key_the_on_demand_writer_refuses() {
        let header = header();
        let splitters = [
            Splitter::Sample,
            Splitter::ReadGroupId,
            Splitter::LibraryName,
        ];
        // `rg3`'s read builds `.unknown` for its missing library, which no header key has, and
        // only the bare `.unknown` key may be created on demand.
        let key = key_for_read(&read(Some("rg3")), &header, &splitters).unwrap();
        assert_eq!(key, ".s2.rg3.unknown");
        assert!(
            !keys_from_header(&header, &splitters).contains(&key),
            "the header spells the same read group .s2.rg3.null"
        );
        let error = SplitError::UnrecognizedKey(key);
        assert_eq!(
            error.message(),
            "Unrecognized attribute value found: .s2.rg3.unknown"
        );
    }

    #[test]
    fn the_cross_product_is_over_read_groups_not_over_tuples() {
        // Three read groups, three splitters, 27 combinations and 18 distinct keys: the product is
        // taken per splitter, so combinations no read group actually has are keys too.
        let keys = keys_from_header(
            &header(),
            &[
                Splitter::Sample,
                Splitter::ReadGroupId,
                Splitter::LibraryName,
            ],
        );
        // 3 x 3 x 3 with the repeats kept; distinct, 2 samples x 3 ids x 3 libraries.
        assert_eq!(keys.len(), 27);
        let mut distinct = keys.clone();
        distinct.sort();
        distinct.dedup();
        assert_eq!(distinct.len(), 18);
        assert!(distinct.contains(&".s1.rg3.lib1".to_string()));
    }
}
