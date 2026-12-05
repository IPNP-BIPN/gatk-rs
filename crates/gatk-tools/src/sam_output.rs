//! What every read-writing tool pays before it does anything of its own.
//!
//! Ported from `org.broadinstitute.hellbender.engine.GATKTool`: `getHeaderForSAMWriter`,
//! `createProgramGroupID` and `createSAMWriter` (GATK 4.6.2.0).
//!
//! This module exists because of a measurement rather than a taste for structure. `PrintReads` was
//! the first whole tool in this crate, and the question G2's calibration gate asks is what the
//! *second* one costs. Splitting the shared part out is the only way to answer it honestly: what
//! stays here is what the first tool paid for once, and what a new tool file contains is its
//! marginal cost.
//!
//! # The `@PG` record is where the bytes are decided
//!
//! Three things about it are observable and easy to get wrong:
//!
//!  * **the tool name and the command line are different strings.** `getToolName()` returns
//!    `GATK PrintReads`, with a space; the command line the tool records begins `PrintReads`. Both
//!    land in the same `@PG` record, in different fields;
//!  * **the ID is made unique by suffixing.** `.1`, `.2`, and so on until one is free, so running a
//!    tool over its own output appends a second record rather than replacing or duplicating the
//!    first;
//!  * **the attribute order is the order the setters run**, not alphabetical and not the order the
//!    SAM specification lists: `VN`, then `CL`, then `PN`, after the `ID` every `@PG` line leads
//!    with.
//!
//! `getHeaderForSAMWriter` mutates the reads header in place rather than copying it. That is not
//! observable in a single run's output, and is reproduced anyway.

use gatk_engine::reads::ReadsError;
use htsjdk_bam::header::{ProgramRecord, SamHeader};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::writer::BamWriter;

use gatk_engine::interval::SimpleInterval;

/// The arguments a read-writing tool has in common. Only those that change the output bytes.
///
/// Every tool in this archetype declares the same 42 common arguments through Barclay, and all but
/// these are either inputs or have no effect on what is written.
pub struct Options<'a> {
    /// `-L`. Empty is an unbounded traversal.
    pub intervals: Vec<SimpleInterval>,
    /// `--create-output-bam-index`, whose default is true.
    pub create_output_bam_index: bool,
    /// `--add-output-sam-program-record`, whose default is true.
    pub add_output_sam_program_record: bool,
    /// The expanded command line the tool records in `CL`. An input, not something a port can
    /// invent: Barclay builds it from every argument including the defaults.
    pub command_line: &'a str,
    /// `--version`, which lands in `VN`.
    pub version: &'a str,
}

impl Default for Options<'_> {
    fn default() -> Self {
        Options {
            intervals: Vec::new(),
            create_output_bam_index: true,
            add_output_sam_program_record: true,
            command_line: "",
            version: "4.7.0.0",
        }
    }
}

/// `GATKTool.createProgramGroupID`: the tool name, then the tool name with `.1`, `.2`, until one
/// is free.
pub fn create_program_group_id(header: &SamHeader, tool_name: &str) -> String {
    let taken = |id: &str| header.programs.iter().any(|record| record.id == id);
    if !taken(tool_name) {
        return tool_name.to_string();
    }
    let mut count = 1;
    loop {
        let candidate = format!("{tool_name}.{count}");
        if !taken(&candidate) {
            return candidate;
        }
        count += 1;
    }
}

/// `GATKTool.getHeaderForSAMWriter`: the reads header with the tool's `@PG` appended.
pub fn header_for_sam_writer(header: &SamHeader, tool_name: &str, options: &Options) -> SamHeader {
    let mut header = header.clone();
    if !options.add_output_sam_program_record {
        return header;
    }
    let mut record = ProgramRecord::new(&create_program_group_id(&header, tool_name));
    record.attributes.set("VN", options.version);
    record.attributes.set("CL", options.command_line);
    record.attributes.set("PN", tool_name);
    header.programs.push(record);
    header
}

/// `createSAMWriter(OUTPUT, true)` and everything written through it, as bytes.
///
/// The `true` is `preSorted`, which every tool in this archetype passes: the traversal emits reads
/// in the order the source held them, so the writer is not asked to sort and the index it builds
/// is the index of that order.
pub fn write_records(
    header: &SamHeader,
    records: &[BamRecord],
    create_index: bool,
) -> Result<(Vec<u8>, Option<Vec<u8>>), ReadsError> {
    write_records_with(
        header,
        records,
        create_index,
        htsjdk_bgzf::DEFAULT_COMPRESSION_LEVEL,
        htsjdk_bgzf::Deflater::Jdk,
    )
}

/// The same, with the BGZF compression named.
///
/// htsjdk writes with the JDK deflater at level five and GATK does not: `GATKConfig` sets
/// `samjdk.compression_level` to TWO and GATK replaces the static factory with Intel's GKL, so a
/// tool run from a command line writes different bytes from the same records
/// (`gatk-config`, #1032). The suites here call the first form because a dump reaches the tool
/// through `instanceMain` and never installs the config; a runner calls this one.
pub fn write_records_with(
    header: &SamHeader,
    records: &[BamRecord],
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(Vec<u8>, Option<Vec<u8>>), ReadsError> {
    write_stream(
        Vec::new(),
        header,
        records.iter().cloned().map(Ok),
        create_index,
        level,
        deflater,
    )
}

/// The same, a record at a time into `out`: the BAM is written as the reads arrive and the `.bai`
/// is built beside it, so neither the reads nor the output are held.
///
/// A refusal from the traversal stops the writing where it came, and `out` holds what came
/// before it; a caller that must leave no file behind writes to a scratch path, as
/// [`write_bam_file`] does.
pub fn write_stream<W: std::io::Write>(
    out: W,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<(W, Option<Vec<u8>>), ReadsError> {
    // `SAMFileWriterFactory.initializeBAMWriter` indexes only a writer whose sort order is
    // `coordinate`, whatever was asked: a queryname or unsorted BAM gets no `.bai`.
    let create_index = create_index && header.attributes.get("SO") == Some("coordinate");
    let writer = BamWriter::with_compression(out, header, level, deflater)
        .map_err(|e| ReadsError::Io(e.to_string()))?;
    let mut writer = if create_index {
        writer.with_index()
    } else {
        writer
    };
    for record in records {
        writer
            .write(&record?)
            .map_err(|e| ReadsError::Malformed(format!("{e:?}")))?;
    }
    if create_index {
        let (bam, bai) = writer
            .finish_with_index()
            .map_err(|e| ReadsError::Io(e.to_string()))?;
        Ok((bam, Some(bai)))
    } else {
        let bam = writer.finish().map_err(|e| ReadsError::Io(e.to_string()))?;
        Ok((bam, None))
    }
}

/// What a BAM written to disk leaves: its `.bai` when one was asked for, and the MD5 of its bytes
/// when one was, taken as they were written rather than read back.
pub struct Written {
    pub index: Option<Vec<u8>>,
    pub md5: Option<String>,
}

/// [`write_stream`] to `path`, through a scratch file beside it that is renamed over `path` only
/// once everything is written: a refusal partway leaves `path` as it was, which is what writing
/// the bytes only after the traversal had finished did.
pub fn write_bam_file(
    path: &std::path::Path,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
) -> Result<Result<Written, std::io::Error>, ReadsError> {
    let written = write_file(path, |out| {
        let out = Md5Writer {
            inner: out,
            // Hashing every byte costs as much as a tenth of the deflate, so only when asked.
            md5: md5.then(<md5::Md5 as md5::Digest>::new),
        };
        let (out, index) = write_stream(out, header, records, create_index, level, deflater)?;
        let md5 = out.md5.map(|md5| {
            format!(
                "{:032x}",
                u128::from_be_bytes(md5::Digest::finalize(md5).into())
            )
        });
        Ok((index, md5))
    })?;
    Ok(written.map(|(index, md5)| Written { index, md5 }))
}

/// `write` given a stream to `path` through a scratch file beside it, renamed over `path` only
/// once `write` has succeeded. A refusal from `write` leaves `path` as it was; an error of the
/// file's own is the inner one.
pub fn write_file<T, E>(
    path: &std::path::Path,
    write: impl FnOnce(&mut dyn std::io::Write) -> Result<T, E>,
) -> Result<Result<T, std::io::Error>, E> {
    // A device, a pipe or a directory is written, or refused, where it is: there is nothing to
    // rename over it.
    let in_place = std::fs::metadata(path).is_ok_and(|metadata| !metadata.is_file());
    let scratch = if in_place {
        path.to_path_buf()
    } else {
        scratch_beside(path)
    };
    let file = match std::fs::File::create(&scratch) {
        Ok(file) => file,
        Err(error) => return Ok(Err(error)),
    };
    let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
    let value = match write(&mut out) {
        Ok(value) => value,
        Err(error) => {
            if !in_place {
                let _ = std::fs::remove_file(&scratch);
            }
            return Err(error);
        }
    };
    let finished = out
        .into_inner()
        .map_err(|error| error.into_error())
        .and_then(|_| {
            if in_place {
                Ok(())
            } else {
                std::fs::rename(&scratch, path)
            }
        });
    if let Err(error) = finished {
        if !in_place {
            let _ = std::fs::remove_file(&scratch);
        }
        return Ok(Err(error));
    }
    Ok(Ok(value))
}

/// Why a [`rewrite_to`] run stopped: the traversal refused a read, the tool's own `apply` refused
/// one, or the file could not be written.
#[derive(Debug)]
pub enum RewriteError<E> {
    Traversal(ReadsError),
    Refusal(E),
    Io(std::io::Error),
}

/// A read walker whose `apply` rewrites a read and hands it to the writer: each read of `records`
/// through `rewrite`, then to `path` through [`write_bam_file`], so neither the reads nor the BAM
/// are held. The first refusal, the traversal's or `rewrite`'s, ends the run and leaves `path` as
/// it was, as writing only once the whole traversal had been rewritten did.
pub fn rewrite_to<E>(
    path: &std::path::Path,
    header: &SamHeader,
    records: impl IntoIterator<Item = Result<BamRecord, ReadsError>>,
    mut rewrite: impl FnMut(&mut BamRecord) -> Result<(), E>,
    create_index: bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
) -> Result<Written, RewriteError<E>> {
    let mut refusal = None;
    let rewritten = records.into_iter().map(|record| {
        let mut read = record?;
        match rewrite(&mut read) {
            Ok(()) => Ok(read),
            Err(error) => {
                refusal = Some(error);
                // Only stops the writer; the refusal itself is the one kept above.
                Err(ReadsError::Malformed(String::new()))
            }
        }
    });
    // shortcut: always hashed, as these tools did before `write_bam_file` learnt to skip it; pass
    // `--create-output-bam-md5` down if the hash shows in a rewrite tool's profile.
    let written = write_bam_file(path, header, rewritten, create_index, level, deflater, true);
    match (written, refusal) {
        (Err(_), Some(error)) => Err(RewriteError::Refusal(error)),
        (Err(error), None) => Err(RewriteError::Traversal(error)),
        (Ok(Err(error)), _) => Err(RewriteError::Io(error)),
        (Ok(Ok(written)), _) => Ok(written),
    }
}

/// Whether htsjdk's writer indexes a BAM with this header: only a `SO:coordinate` one, whatever
/// `--create-output-bam-index` says. The test is the runners' own, on the `@HD` line as written.
pub fn indexes(header: &SamHeader) -> bool {
    let mut line = String::from("@HD");
    for (key, value) in header.attributes.iter() {
        line.push_str(&format!("\t{key}:{value}"));
    }
    line.contains("SO:coordinate")
}

/// A name in `path`'s directory that no other writer uses.
pub fn scratch_beside(path: &std::path::Path) -> std::path::PathBuf {
    let name = path
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    path.with_file_name(format!(".{name}.{}.partial", std::process::id()))
}

/// The bytes on their way to the file, hashed as they pass.
struct Md5Writer<W> {
    inner: W,
    md5: Option<md5::Md5>,
}

impl<W: std::io::Write> std::io::Write for Md5Writer<W> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let written = self.inner.write(bytes)?;
        if let Some(md5) = &mut self.md5 {
            md5::Digest::update(md5, &bytes[..written]);
        }
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reads() -> Vec<BamRecord> {
        (0..3)
            .map(|i| BamRecord {
                read_name: format!("r{i}"),
                flags: 0x4 | 0x400,
                ..BamRecord::default()
            })
            .collect()
    }

    #[test]
    fn a_rewrite_writes_what_the_whole_traversal_wrote() {
        let header = SamHeader::default();
        let mut expected = reads();
        for read in &mut expected {
            read.flags &= !0x400;
        }
        let (whole, _) =
            write_records_with(&header, &expected, false, 2, htsjdk_bgzf::Deflater::Jdk).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        let written = rewrite_to::<()>(
            &path,
            &header,
            reads().into_iter().map(Ok),
            |read| {
                read.flags &= !0x400;
                Ok(())
            },
            false,
            2,
            htsjdk_bgzf::Deflater::Jdk,
        )
        .unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), whole);
        assert_eq!(written.md5, Some(crate::gather_bam_files::md5_file(&whole)));
    }

    #[test]
    fn a_refusal_partway_leaves_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        let mut seen = 0;
        let result = rewrite_to(
            &path,
            &SamHeader::default(),
            reads().into_iter().map(Ok),
            |_| {
                seen += 1;
                if seen == 2 {
                    Err("refused")
                } else {
                    Ok(())
                }
            },
            false,
            2,
            htsjdk_bgzf::Deflater::Jdk,
        );
        assert!(matches!(result, Err(RewriteError::Refusal("refused"))));
        assert!(!path.exists());
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
    }

    #[test]
    fn only_a_coordinate_sorted_bam_is_indexed() {
        let mut header = SamHeader::new();
        header.set_sort_order("queryname");
        assert!(write_records(&header, &[], true).unwrap().1.is_none());
        header.set_sort_order("coordinate");
        assert!(write_records(&header, &[], true).unwrap().1.is_some());
        assert!(write_records(&header, &[], false).unwrap().1.is_none());
    }
}

#[cfg(test)]
mod indexed_writer_tests {
    use super::*;

    /// The `.bai` and the BAM are `BamWriter::with_index`'s byte for byte, over record counts that
    /// put the last record's end at every place in a block, an unmapped tail included.
    #[test]
    fn the_index_is_the_one_the_indexing_writer_builds() {
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000\n");
        for index in 0..900 {
            let length = 40 + (index * 37) % 211;
            let bases: String = (0..length)
                .map(|i| ['A', 'C', 'G', 'T'][(i + index) % 4])
                .collect();
            let qualities: String = (0..length)
                .map(|i| (b'#' + (i % 40) as u8) as char)
                .collect();
            if index < 880 {
                text.push_str(&format!(
                    "r{index}\t0\tchr1\t{}\t60\t{length}M\t*\t0\t0\t{bases}\t{qualities}\n",
                    1 + index * 97
                ));
            } else {
                text.push_str(&format!(
                    "u{index}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{qualities}\n"
                ));
            }
        }
        let (header, records) = htsjdk_bam::sam_file::read_sam(&text).unwrap();
        for count in (0..=records.len()).step_by(7).chain([1, 2, records.len()]) {
            let mut expected =
                BamWriter::with_compression(Vec::new(), &header, 5, htsjdk_bgzf::Deflater::Jdk)
                    .unwrap()
                    .with_index();
            for record in &records[..count] {
                expected.write(record).unwrap();
            }
            let (expected_bam, expected_bai) = expected.finish_with_index().unwrap();
            let (bam, bai) = write_stream(
                Vec::new(),
                &header,
                records[..count].iter().cloned().map(Ok),
                true,
                5,
                htsjdk_bgzf::Deflater::Jdk,
            )
            .unwrap();
            assert_eq!(bam, expected_bam, "{count} records");
            assert_eq!(bai.unwrap(), expected_bai, "{count} records");
        }
    }
}
