//! A VCF written as its records arrive (#1452): the file, the md5 and the index
//! [`super::write_variant_file`] writes, without the records or the text ever held whole.
//!
//! The bytes wait in a [`Scratch`] file and are put in place when the run finishes, so a run that
//! ends in a refusal before the old writer would have written anything still leaves the output as
//! it found it. The index is built as the lines go out: a `.idx` from each line's byte
//! offset, a `.tbi` from the virtual offset the block writer reports before each line, which is
//! what [`super::write_variant_file`] recovers by reading the file back.

use std::io::Write;
use std::path::Path;

use gatk_engine::bgzf::WriterExt as _;

use gatk_tools::index_feature_file::{self, DisqTabix, TabixStream};
use md5::{Digest, Md5};

use gatk_barclay::Parser;
use gatk_tools::main_entry::{Failure, Thrown, PORT_FAILURE};
use gatk_tools::output_file::Scratch;

use super::spark_runners::evidence_task_failure as task_failure;

/// The file's bytes as they reach it, counted and, when asked, digested.
struct Counted {
    file: std::io::BufWriter<std::fs::File>,
    written: u64,
    md5: Option<Md5>,
}

impl Write for Counted {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let n = self.file.write(bytes)?;
        self.written += n as u64;
        if let Some(md5) = &mut self.md5 {
            md5.update(&bytes[..n]);
        }
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.file.flush()
    }
}

enum Body {
    Plain(Counted),
    Block(Box<gatk_engine::bgzf::Writer<Counted>>),
    /// A `.bcf`, which [`crate::bcf::write_text`] writes from the whole text.
    Bcf {
        text: String,
        create_index: bool,
        create_md5: bool,
    },
}

enum Index {
    None,
    Tribble(super::OnTheFlyIndex),
    Tabix(Box<TabixStream>),
    /// Disq's, and where the records start.
    Disq(Box<DisqTabix>, u64),
}

pub(crate) struct VcfStream {
    output: String,
    /// Where the bytes wait for [`VcfStream::finish`], and what writes them there; `None` when the
    /// file could not be made.
    body: Option<(Scratch, Body)>,
    index: Index,
    dictionary: Vec<(String, i32)>,
    level: u32,
    spark: bool,
    /// An empty INFO list element is written `.`: see `docs/known-limits.md` section 5.
    lists: gatk_engine::vcf_text::ListFiller,
    /// The first write that failed, reported when the file is finished.
    failed: Option<std::io::Error>,
}

impl VcfStream {
    /// The output opened and its header written, with the md5 and index the arguments ask for.
    pub(crate) fn open(parser: &Parser, output: &str, header_text: &str) -> VcfStream {
        Self::open_as(parser, output, header_text, false)
    }

    /// [`Self::open`] for `VariantsSparkSink`'s single file, which Disq joins from its parts: the
    /// header in blocks of its own, an index only beside a block compressed file, no md5, and the
    /// name taken from what had it.
    pub(crate) fn open_spark(parser: &Parser, output: &str, header_text: &str) -> VcfStream {
        Self::open_as(parser, output, header_text, true)
    }

    fn open_as(parser: &Parser, output: &str, header_text: &str, spark: bool) -> VcfStream {
        let block_compressed = output.ends_with(".gz") || output.ends_with(".bgz");
        // `write_variant_file`'s dictionary, without which there is no index.
        let own = super::header_dictionary(header_text);
        let best = if spark {
            Ok(Some(own))
        } else {
            super::best_index_dictionary(parser, own, None)
        };
        let (dictionary, failed) = match best {
            Ok(dictionary) => (dictionary, None),
            Err(thrown) => {
                let message = thrown.message.unwrap_or_default();
                (None, Some(std::io::Error::other(message)))
            }
        };
        let create_index = super::flag(parser, "create-output-variant-index")
            && (!spark || block_compressed)
            && dictionary.is_some();
        let create_md5 = super::flag(parser, "create-output-variant-md5") && !spark;
        let (level, _) = super::output_compression(parser);
        // The name alone says which, as htsjdk has it: what the output holds is about to go, and a
        // pipe has nothing to read.
        let index = if !create_index {
            Index::None
        } else if spark {
            let contigs = dictionary.iter().flatten().map(|(name, _)| name.clone());
            Index::Disq(Box::new(DisqTabix::new(contigs.collect())), 0)
        } else if block_compressed {
            let path = super::java_absolute_path(output);
            let codec = index_feature_file::Codec::Vcf;
            Index::Tabix(Box::new(TabixStream::new(codec, &path)))
        } else {
            Index::Tribble(super::OnTheFlyIndex::new())
        };
        let mut stream = VcfStream {
            output: output.to_string(),
            body: None,
            index,
            dictionary: dictionary.unwrap_or_default(),
            level,
            spark,
            lists: gatk_engine::vcf_text::ListFiller::new(header_text),
            failed,
        };
        match Scratch::create(Path::new(output)) {
            Ok((scratch, _)) if !spark && crate::bcf::is_bcf(output) => {
                stream.index = Index::None;
                let body = Body::Bcf {
                    text: String::new(),
                    create_index,
                    create_md5,
                };
                stream.body = Some((scratch, body));
            }
            Ok((scratch, file)) => {
                let counted = Counted {
                    file: std::io::BufWriter::with_capacity(1 << 20, file),
                    written: 0,
                    md5: create_md5.then(Md5::new),
                };
                let body = if block_compressed {
                    Body::Block(Box::new(gatk_engine::bgzf::writer(counted, level)))
                } else {
                    Body::Plain(counted)
                };
                stream.body = Some((scratch, body));
            }
            Err(error) => stream.failed = Some(error),
        }
        for line in header_text.split_inclusive('\n') {
            stream.write_line(line);
        }
        if let (true, Some((_, Body::Block(writer)))) = (spark, &mut stream.body) {
            match (
                writer.flush().and_then(|()| writer.file_pointer()),
                &mut stream.index,
            ) {
                (Ok(records), Index::Disq(_, start)) => *start = records,
                (Ok(_), _) => {}
                (Err(error), _) => {
                    stream.failed.get_or_insert(error);
                }
            }
        }
        stream
    }

    /// The dictionary the `.idx` lists, where the tool's best one is not its header's.
    pub(crate) fn index_by(&mut self, dictionary: Vec<(String, i32)>) {
        self.dictionary = dictionary;
    }

    /// One line of the file, its newline included.
    pub(crate) fn write_line(&mut self, line: &str) {
        if self.failed.is_some() {
            return;
        }
        let Some((_, body)) = &mut self.body else {
            return;
        };
        let line = &*self.lists.line(line);
        let written = match body {
            Body::Plain(counted) => {
                if let Index::Tribble(index) = &mut self.index {
                    index.add_line(line);
                }
                counted.write_all(line.as_bytes())
            }
            Body::Block(writer) => {
                if !matches!(self.index, Index::None) {
                    if let Some(feature) =
                        index_feature_file::feature_of_line(line, index_feature_file::Codec::Vcf)
                    {
                        match writer.file_pointer() {
                            Ok(offset) => match &mut self.index {
                                Index::Tabix(index) => index.add(feature, offset as i64),
                                Index::Disq(index, start) => {
                                    index.add(&feature, (offset - *start) as i64);
                                }
                                _ => {}
                            },
                            Err(error) => {
                                self.failed = Some(error);
                                return;
                            }
                        }
                    }
                }
                writer.write_all(line.as_bytes())
            }
            Body::Bcf { text, .. } => {
                text.push_str(line);
                Ok(())
            }
        };
        if let Err(error) = written {
            self.failed = Some(error);
        }
    }

    /// The file closed and put in place, then its md5, then its index: the order and the
    /// refusals of [`super::write_variant_file`].
    pub(crate) fn finish(self) -> Result<(), Thrown> {
        let output = self.output;
        let could_not = |error: std::io::Error| {
            Thrown::non_user(PORT_FAILURE, format!("could not write {output}: {error}"))
        };
        if let Some(error) = self.failed {
            return Err(could_not(error));
        }
        let (scratch, body) = self.body.expect("a file, or why there is none");
        let (counted, end) = match body {
            Body::Plain(counted) => (counted, None),
            Body::Bcf {
                text,
                create_index,
                create_md5,
            } => {
                let dictionary = create_index.then_some(self.dictionary);
                return crate::bcf::write_text(&output, &text, dictionary.as_deref(), create_md5);
            }
            Body::Block(mut writer) => {
                // The index ends where the last block ends, before the empty block that closes
                // the file.
                writer.flush().map_err(could_not)?;
                let end = writer.file_pointer().map_err(could_not)?;
                ((*writer).finish().map_err(could_not)?, Some(end as i64))
            }
        };
        let Counted {
            mut file,
            written,
            md5,
        } = counted;
        file.flush().map_err(could_not)?;
        drop(file);
        if let Index::Disq(index, _) = &self.index {
            // Disq's tasks make the index as they write the records, before any file has its name.
            if let Some(cause) = index.refusal() {
                return Err(task_failure(cause));
            }
        }
        let place = if self.spark {
            Scratch::take_name
        } else {
            Scratch::put_in_place
        };
        place(scratch, Path::new(&output)).map_err(could_not)?;
        if let Some(md5) = md5 {
            let digest = u128::from_be_bytes(md5.finalize().into());
            super::write_file(
                &format!("{output}.md5"),
                format!("{digest:032x}").as_bytes(),
            )?;
        }
        let companion = index_feature_file::default_output(&output);
        if !self.spark && !matches!(self.index, Index::None) {
            index_can_follow(&output)?;
        }
        let end = end.unwrap_or(0);
        let index = match self.index {
            Index::None => return Ok(()),
            Index::Tribble(index) => index.finish(
                &self.dictionary,
                &super::java_absolute_path(&output),
                written as i64,
                super::modified_millis(&output),
            ),
            Index::Tabix(index) => index.finish(end, self.level).map_err(refused)?,
            Index::Disq(index, start) => index
                .finish(start, end - start as i64, self.level)
                .map_err(|cause| task_failure(&cause))?,
        };
        std::fs::write(&companion, index).map_err(|error| {
            Thrown::non_user(
                PORT_FAILURE,
                format!("could not write {companion}: {error}"),
            )
        })
    }
}

/// htsjdk writes the records to a pipe and then refuses the index it was asked for.
pub(super) fn index_can_follow(output: &str) -> Result<(), Thrown> {
    if !std::fs::metadata(output).is_ok_and(|meta| !meta.is_file()) {
        return Ok(());
    }
    if [".vcf", ".vcf.gz", ".vcf.bgz"]
        .iter()
        .any(|end| output.ends_with(end))
    {
        return Err(Thrown::non_user(
            "htsjdk.samtools.util.RuntimeIOException",
            format!(
                "Unable to close index for file://{}",
                super::java_absolute_path(output)
            ),
        ));
    }
    Err(Thrown::non_user(
        "java.lang.NullPointerException",
        "Cannot invoke \"java.nio.file.Path.toAbsolutePath()\" because \"featurePath\" is null",
    ))
}

/// An index refusal as the tool reports it.
fn refused(refusal: index_feature_file::Refusal) -> Thrown {
    Thrown {
        failure: Failure::User,
        exception: refusal.java_class(),
        message: Some(refusal.message()),
    }
}
