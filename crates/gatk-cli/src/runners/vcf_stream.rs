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

use gatk_tools::index_feature_file::{self, TabixStream};
use md5::{Digest, Md5};

use gatk_barclay::Parser;
use gatk_tools::main_entry::{Failure, Thrown, PORT_FAILURE};
use gatk_tools::output_file::Scratch;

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
    /// `FeatureManager` knows no codec for the name: the refusal `build_tabix` gives.
    Refused(index_feature_file::Refusal),
}

pub(crate) struct VcfStream {
    output: String,
    /// Where the bytes wait for [`VcfStream::finish`], and what writes them there; `None` when the
    /// file could not be made.
    body: Option<(Scratch, Body)>,
    index: Index,
    dictionary: Vec<(String, i32)>,
    level: u32,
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

    /// [`Self::open`] for `VariantsSparkSink`'s single file, [`super::spark_runners`]'
    /// `write_spark_vcf`: the header in blocks of its own, an index only beside a block compressed
    /// file, and no md5.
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
        let index = if !create_index {
            Index::None
        } else {
            match index_feature_file::index_kind(output) {
                index_feature_file::IndexKind::Tabix => {
                    let path = if spark {
                        output.to_string()
                    } else {
                        super::java_absolute_path(output)
                    };
                    match index_feature_file::codec_by_name(output) {
                        Some(codec) => Index::Tabix(Box::new(TabixStream::new(codec, &path))),
                        None => {
                            Index::Refused(index_feature_file::Refusal::NoSuitableCodecs { path })
                        }
                    }
                }
                _ => Index::Tribble(super::OnTheFlyIndex::new()),
            }
        };
        let mut stream = VcfStream {
            output: output.to_string(),
            body: None,
            index,
            dictionary: dictionary.unwrap_or_default(),
            level,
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
            if let Err(error) = writer.flush() {
                stream.failed.get_or_insert(error);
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
                if let Index::Tabix(index) = &mut self.index {
                    if let Some(feature) =
                        index_feature_file::feature_of_line(line, index_feature_file::Codec::Vcf)
                    {
                        match writer.file_pointer() {
                            Ok(offset) => index.add(feature, offset as i64),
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
        scratch
            .put_in_place(Path::new(&output))
            .map_err(could_not)?;
        if let Some(md5) = md5 {
            let digest = u128::from_be_bytes(md5.finalize().into());
            super::write_file(
                &format!("{output}.md5"),
                format!("{digest:032x}").as_bytes(),
            )?;
        }
        let companion = index_feature_file::default_output(&output);
        if !matches!(self.index, Index::None) {
            index_can_follow(&output)?;
        }
        let index = match self.index {
            Index::None => return Ok(()),
            Index::Tribble(index) => index.finish(
                &self.dictionary,
                &super::java_absolute_path(&output),
                written as i64,
                super::modified_millis(&output),
            ),
            Index::Tabix(index) => index
                .finish(end.unwrap_or(0), self.level)
                .map_err(refused)?,
            Index::Refused(refusal) => return Err(refused(refusal)),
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
