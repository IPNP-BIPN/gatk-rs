//! Conformance for `ConvertCountsToDepthFile` against GATK 4.7.0.0, compared as the whole output
//! of every run: the text, or the BGZF bytes and their tabix index.
//!
//! Golden from `tools/readfilter-conformance/ConvertCountsToDepthFileDump.java`.
//!
//! # What this suite is for
//!
//!  * **the one-based counts written zero-based**, under the one sample the header names;
//!  * **`--sample-name` and `-n` winning over the read group's `SM`**;
//!  * **the block-compressed bytes at each level and the index beside them**;
//!  * **a header without a sample refused by the reader, wrapped twice**, whatever
//!    `--sample-name` says;
//!  * **and the two output-name refusals.**
//!
//! The refusals the engine makes before the tool runs (the parser's range, a missing or
//! wrong-typed input, `-L` without a dictionary) are the runner's, not this module's.

use gatk_corpus as corpus;
use gatk_tools::condense_depth_evidence::DepthEvidence;
use gatk_tools::convert_counts_to_depth_file::{
    check_output, header_error_chain, read_counts, Counts, HeaderError,
};
use gatk_tools::sv_evidence_text::{Kind, Sink};
use gatk_tools::sv_feature_codecs::Encoding;
use htsjdk_bam::header::SequenceRecord;
use htsjdk_bgzf::Deflater;

/// Where the golden lands once a CI run has produced it.
const GOLDEN: &str = "tests/data/convert_counts_to_depth_file.txt.gz";

fn golden() -> Option<String> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(GOLDEN);
    // `golden-pending`: the first CI run on real x86-64 publishes the file this reads.
    path.exists().then(|| corpus::read_golden(&path))
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn field<'a>(text: &'a str, kind: &str, label: &str) -> &'a str {
    let prefix = format!("{kind}\t{label}=");
    text.lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .unwrap_or_else(|| panic!("the golden carries {kind}/{label}"))
}

/// The input of one run, through the codec: its header, or what refuses it.
fn read(
    text: &str,
    label: &str,
) -> Result<Counts<impl FnMut(&mut String) -> std::io::Result<bool>>, HeaderError> {
    let lines: Vec<String> = unescape(field(text, "input", label))
        .lines()
        .map(str::to_string)
        .collect();
    let mut lines = lines.into_iter();
    read_counts(move |line: &mut String| {
        let next = lines.next();
        Ok(next.map(|next| *line = next).is_some())
    })
}

/// The sample, the dictionary and the records of a well-formed input.
fn input(text: &str, label: &str) -> (String, Vec<SequenceRecord>, Vec<DepthEvidence>) {
    let mut counts = read(text, label).unwrap_or_else(|error| panic!("{label}: {error:?}"));
    let (sample, sequences) = (counts.sample.clone(), counts.header.sequences.clone());
    let records = counts.by_ref().map(|count| count.expect("a count"));
    (sample, sequences, records.collect())
}

/// What the tool's sink writes, and the index beside it.
fn written(
    sample: &str,
    sequences: &[SequenceRecord],
    records: Vec<DepthEvidence>,
    levels: Option<(u32, u32)>,
) -> (Vec<u8>, Option<Vec<u8>>) {
    let (mut data, mut line) = (Vec::new(), String::new());
    let (level, index_level) = levels.unwrap_or_default();
    let mut sink = Sink::new(
        Kind::Depth,
        &mut data,
        Encoding::Text {
            block_compressed: levels.is_some(),
        },
        &[sample.to_string()],
        sequences,
        level,
        Deflater::Jdk,
    )
    .expect("a sink");
    for record in records {
        let written = sink.write(&record.into(), &mut line);
        written.unwrap_or_else(|error| panic!("{error:?}"));
    }
    let index = sink.finish(index_level, Deflater::Jdk);
    let index = index.unwrap_or_else(|error| panic!("{error:?}"));
    (data, index)
}

fn text_of(sample: &str, records: Vec<DepthEvidence>) -> String {
    String::from_utf8(written(sample, &[], records, None).0).expect("text")
}

/// `error` then every `cause`, as `class:message`.
fn refusals(text: &str, label: &str) -> Vec<String> {
    text.lines()
        .filter_map(|line| {
            let (kind, rest) = line.split_once('\t')?;
            let rest = rest.strip_prefix(label)?.strip_prefix('\t')?;
            (kind == "error" || kind == "cause").then(|| unescape(rest))
        })
        .collect()
}

#[test]
fn every_text_output_matches_the_golden() {
    let Some(text) = golden() else { return };
    for (label, sample) in [
        ("plain", None),
        ("sample-name", Some("delta")),
        ("sample-name-short", Some("epsilon")),
        ("plain-level-9", None),
        ("empty", None),
    ] {
        let (own, _, records) = input(&text, label);
        assert_eq!(
            text_of(sample.unwrap_or(&own), records),
            unescape(field(&text, "out", label)),
            "{label}"
        );
    }
    // -L chr1:150-160 -L chr1:180-250 -L chr2: the second count overlaps two and is written once.
    let (sample, _, mut records) = input(&text, "intervals");
    records.retain(|count| {
        (count.contig == "chr1" && count.start <= 250 && count.end >= 150) || count.contig == "chr2"
    });
    assert_eq!(
        text_of(&sample, records),
        unescape(field(&text, "out", "intervals"))
    );
}

#[test]
fn every_block_compressed_output_and_index_match_the_golden() {
    let Some(text) = golden() else { return };
    // The index is deflated at htsjdk's own level, whatever --compression-level says: the dump
    // calls `instanceMain` directly, so `Main` never installs GATKConfig's two.
    let index_level = gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL;
    for (label, level) in [
        ("gz", 4),
        ("gz-level-1", 1),
        ("gz-level-9", 9),
        ("gz-empty", 4),
    ] {
        let (sample, sequences, records) = input(&text, label);
        let (data, index) = written(&sample, &sequences, records, Some((level, index_level)));
        let index = index.expect("an index");
        let plain = gatk_engine::bgzf::decompress_all(&data).expect("BGZF");
        assert_eq!(
            String::from_utf8(plain).expect("text"),
            unescape(field(&text, "depth", label)),
            "{label}"
        );
        // By content, not deflate bytes (htsjdk-rs decision 0055): the text, then what the index
        // points at in it.
        let (golden_data, golden_index) = (
            corpus::decode_base64(field(&text, "gz", label)),
            corpus::decode_base64(field(&text, "tbi", label)),
        );
        corpus::assert_same_bgzf_content(label, &data, &golden_data);
        assert_eq!(
            corpus::tabix_content(&index, &data),
            corpus::tabix_content(&golden_index, &golden_data),
            "{label}"
        );
    }
}

#[test]
fn a_header_without_a_sample_is_refused_by_the_reader() {
    let Some(text) = golden() else { return };
    // With --sample-name or without: the reader refuses before the tool reads it.
    for label in ["no-sample", "no-sample-named", "no-read-groups"] {
        let inner = read(&text, label).err().expect("a header refusal");
        let path = format!("<dir>/{label}/input.counts.tsv");
        let ours: Vec<String> = header_error_chain(&path, &inner)
            .into_iter()
            .map(|(class, message)| format!("{class}:{message}"))
            .collect();
        assert_eq!(ours, refusals(&text, label), "{label}");
    }
}

#[test]
fn the_two_output_refusals_match_the_golden() {
    let Some(text) = golden() else { return };
    let error = check_output(
        "<dir>/wrong-output-type/out.baf.txt",
        "file://<dir>/wrong-output-type/out.baf.txt",
    )
    .expect_err("another feature type");
    assert_eq!(
        vec![format!("{}:{}", error.java_class(), error.message())],
        refusals(&text, "wrong-output-type")
    );
    let error = check_output("<dir>/no-output-codec/out.txt", "").expect_err("no codec");
    assert_eq!(
        vec![format!("{}:{}", error.java_class(), error.message())],
        refusals(&text, "no-output-codec")
    );
    assert_eq!(
        check_output("x.RD.TXT.GZ", ""),
        Ok(Encoding::Text {
            block_compressed: true
        })
    );
}
