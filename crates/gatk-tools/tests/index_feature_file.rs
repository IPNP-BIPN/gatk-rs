//! Conformance for `IndexFeatureFile` against GATK 4.6.2.0, compared as the whole index file of
//! every run.
//!
//! Golden from `tools/readfilter-conformance/IndexFeatureFileDump.java`, whose inputs and indexes
//! all travel as base64.
//!
//! # What this suite is for
//!
//!  * **the index bytes**, for the dynamic branch and the linear one, over a vcf and a bed;
//!  * **the same records under two names giving two different files**, `reads.vcf` a dynamic index
//!    and `reads.g.vcf` a linear one with a bin width of 128000;
//!  * **the default output**, appended to the whole name rather than replacing an extension;
//!  * **the refusal a block compressed input raises for an output that is not a `.tbi`**, whose
//!    message quotes the input;
//!  * **and the two refusals before any index is built**, an unreadable file and one in no
//!    supported format.
//!
//! # What the golden does not pin down here
//!
//! The tabix branch. Its bytes are in the golden for a later brick, and this port answers
//! `IndexKind::Tabix` for those names, and `build_tabix` writes one. The suite asserts the choice and
//! the naming, not the bytes.
//!
//! The timestamp the reference embeds is zeroed by the dump, so the bytes compared here are the
//! reference's with those eight bytes cleared, which is what `Source::new` produces.

use gatk_corpus as corpus;
use gatk_tools::index_feature_file::{
    build, build_from, build_tabix, build_tabix_streamed, codec_for, default_output, index_kind,
    IndexKind, Refusal, Source,
};
use htsjdk_tribble::index_write::Feature;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/index_feature_file.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn row(text: &str, kind: &str, label: &str) -> String {
    let prefix = format!("{kind}\t{label}\t");
    text.lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .unwrap_or_else(|| panic!("the golden carries {kind}/{label}"))
        .to_string()
}

fn bytes(text: &str, kind: &str, label: &str) -> Vec<u8> {
    corpus::decode_base64(&row(text, kind, label))
}

fn refusal(text: &str, label: &str) -> String {
    unescape(&row(text, "error", label))
}

/// The directory the dump ran in, which every index header quotes.
const DIR: &str = "/work/index-feature-file-dump";

/// The file each label was written under.
fn name(label: &str) -> &'static str {
    match label {
        "plain" => "reads.vcf",
        "gvcf" => "reads.g.vcf",
        "bed" => "regions.bed",
        "compressed" => "reads.vcf.gz",
        "unsorted" => "unsorted.vcf",
        "unknown" => "notes.txt",
        other => panic!("{other} is in the golden but not named here"),
    }
}

fn source(label: &str) -> Source {
    Source::new(&format!("{DIR}/{}", name(label)))
}

fn input(text: &str, label: &str) -> String {
    String::from_utf8(bytes(text, "input", label)).expect("a text fixture")
}

#[test]
fn every_index_matches_the_golden() {
    let text = golden();
    let mut compared = 0;
    // The three runs with no output given, plus the two explicit ones, which index the same file
    // and so must produce the same bytes.
    for (label, fixture) in [
        ("plain", "plain"),
        ("gvcf", "gvcf"),
        ("bed", "bed"),
        ("explicit", "plain"),
        ("explicit-tbi-name", "plain"),
    ] {
        let ours = build(&input(&text, fixture), &source(fixture), name(fixture))
            .expect("a run the tool allows");
        assert_eq!(ours, bytes(&text, "index", label), "{label}");
        compared += 1;
    }
    assert_eq!(compared, 5, "the golden's indexes");
}

/// The same records under two names are two different files, which is the whole point of the
/// extension rule.
#[test]
fn the_two_names_give_two_different_indexes() {
    let text = golden();
    assert_eq!(input(&text, "plain"), input(&text, "gvcf"));
    assert_ne!(
        bytes(&text, "index", "plain"),
        bytes(&text, "index", "gvcf")
    );
    assert_eq!(index_kind("reads.vcf"), IndexKind::Dynamic);
    assert_eq!(index_kind("reads.g.vcf"), IndexKind::Linear);
    assert_eq!(index_kind("reads.vcf.gz"), IndexKind::Tabix);
}

#[test]
fn the_default_output_is_appended_to_the_whole_name() {
    let text = golden();
    for label in ["plain", "gvcf", "bed", "compressed"] {
        assert_eq!(
            row(&text, "returned", label),
            format!("<dir>/{}", default_output(name(label))),
            "{label}"
        );
    }
    assert_eq!(default_output("reads.vcf"), "reads.vcf.idx");
    assert_eq!(default_output("reads.vcf.gz"), "reads.vcf.gz.tbi");
}

/// The `.tbi` a block compressed input gets, against the reference's own bytes.
///
/// The golden carries the compressed FILE as well as its index, which is what makes this
/// comparable at all: a tabix index's positions are the pointers a BGZF reader reports, so they
/// depend on where the blocks fall and not only on the features.
#[test]
fn a_block_compressed_input_gets_the_reference_tabix_index() {
    let text = golden();
    let compressed = bytes(&text, "input", "compressed");
    let ours = build_tabix(
        &compressed,
        &source("compressed"),
        name("compressed"),
        // FIVE, not GATKConfig's two. This dump calls `new IndexFeatureFile().instanceMain(...)`
        // directly, so `Main` never installs the config and htsjdk's own default stands. A real
        // `gatk` invocation writes at two, which is #1032's row and the covering array's.
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
    )
    .expect("the tabix index");
    // The one-pass build writes the same bytes, and declines what the whole one refuses.
    let streamed = build_tabix_streamed(
        &compressed,
        &source("compressed"),
        name("compressed"),
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
    );
    assert_eq!(streamed.as_deref(), Some(ours.as_slice()));
    assert!(build_tabix_streamed(
        b"not a bgzf stream at all",
        &source("compressed"),
        name("compressed"),
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
    )
    .is_none());
    // What the index points at, not how it is deflated (htsjdk-rs decision 0055).
    let ours = gatk_corpus::tabix_content(&ours, &compressed);
    assert_eq!(
        ours,
        gatk_corpus::tabix_content(&bytes(&text, "index", "compressed"), &compressed)
    );
    // The explicit-output case is the same index under another name, so the same content answers it.
    assert_eq!(
        ours,
        gatk_corpus::tabix_content(&bytes(&text, "index", "compressed-explicit"), &compressed)
    );
}

/// A file whose name promises BGZF and whose bytes are not, which is the one refusal here that is
/// no `UserException`.
#[test]
fn a_stream_that_is_not_block_compressed_is_not_a_user_error() {
    let refusal = build_tabix(
        b"not a bgzf stream at all",
        &source("compressed"),
        name("compressed"),
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
    )
    .expect_err("plain bytes are not a BGZF stream");
    assert!(!refusal.is_user());
    assert_eq!(refusal.java_class(), "htsjdk.samtools.SAMFormatException");
    assert!(refusal.message().contains("is not a block compressed file"));
}

#[test]
fn a_block_compressed_input_refuses_an_output_that_is_not_a_tbi() {
    let text = golden();
    let error = Refusal::WrongIndexExtension {
        path: format!("<dir>/{}", name("compressed")),
    };
    assert_eq!(
        format!("{}:{}", error.java_class(), error.message()),
        refusal(&text, "compressed-wrong-extension")
    );
}

#[test]
fn the_refusals_before_any_index_match_the_golden() {
    let text = golden();
    // No codec for a name the manager does not know.
    assert_eq!(codec_for("notes.txt"), None);
    let error = Refusal::NoSuitableCodecs {
        path: "<dir>/notes.txt".to_string(),
    };
    assert_eq!(
        format!("{}:{}", error.java_class(), error.message()),
        refusal(&text, "unknown")
    );

    let error = Refusal::CouldNotReadInputFile {
        path: "<dir>/absent.vcf".to_string(),
    };
    assert_eq!(
        format!("{}:{}", error.java_class(), error.message()),
        refusal(&text, "absent")
    );
}

/// A file whose last record is before its first is refused by the ordering check, and the port's
/// message is the reference's down to the two positions Tribble names.
#[test]
fn an_unsorted_file_is_refused_by_the_ordering_check() {
    let text = golden();
    let error = build(
        &input(&text, "unsorted"),
        &source("unsorted"),
        name("unsorted"),
    )
    .expect_err("the ordering refusal");
    let expected = refusal(&text, "unsorted");
    // The golden masks the dump's directory; the port has no reason to, so the mask is applied
    // here rather than invented in the port.
    let ours = format!("{}:{}", error.java_class(), error.message()).replace(DIR, "<dir>");
    assert_eq!(ours, expected);
}

/// htsjdk parses the path in the header as a URI, and refuses the index where it is none.
#[test]
fn the_header_names_the_file_by_its_uri() {
    let text = golden();
    for (path, uri) in [
        (
            "/data of 2026/a.vcf",
            "file:///data%20of%202026/a.vcf".to_string(),
        ),
        ("//data//./a.vcf", "file:///data/./a.vcf".to_string()),
        (
            "a.vcf",
            format!("{}a.vcf", gatk_tools::gatk_path::file_uri("")),
        ),
    ] {
        let index = build(&input(&text, "plain"), &Source::new(path), path).expect("an index");
        let header = String::from_utf8_lossy(&index[..200.min(index.len())]).to_string();
        assert!(header.contains(&format!("{uri}\0")), "{header:?}");
    }
}

/// GATK's replayed tests index an Ensembl GTF, a Gencode one and a SAM pileup: a gene is one
/// feature with everything under it, a comment loses the one it is in, and a pileup line is one base.
#[test]
fn a_gtf_is_indexed_by_gene_and_a_pileup_by_line() {
    let gene = |span: &str| {
        let line = |kind: &str| {
            format!("chr1\tena\t{kind}\t{span}\t.\t+\t.\tgene_id b; gene_biotype c; gene_name d;\n")
        };
        ["gene", "transcript", "exon"].map(line).concat()
    };
    let gtf = format!(
        "#!genome-build ASM584v2\n{}{}#!a comment\n{}",
        gene("190\t255"),
        gene("300\t310"),
        gene("337\t2799")
    );
    // The second line's bases and qualities disagree, which an index does not look at.
    let pileup = "chr1\t10\tA\t1\t.\tI\nchr1 12 C 2 .. I\n";
    for (name, text, features) in [
        (
            "genes.gtf",
            &gtf[..],
            [(190, 255, "gene\t190"), (337, 2799, "gene\t300")],
        ),
        (
            "reads.pileup",
            pileup,
            [(10, 10, "chr1\t10"), (12, 12, "chr1 12")],
        ),
    ] {
        let expected: Vec<_> = features
            .into_iter()
            .map(|(start, end, within)| {
                let found = text.find(within).expect("the feature's line");
                let line = text[..found].rfind('\n').map_or(0, |end| end + 1);
                let contig = "chr1".to_string();
                (Feature { contig, start, end }, line as i64)
            })
            .collect();
        assert_eq!(
            build(text, &Source::new(name), name),
            build_from(&expected, text.len() as i64, &Source::new(name), name),
            "{name}"
        );
    }
}

/// `decodeLoc` makes every check of a site, and the tool wraps a `TribbleException` alone. The
/// iterator reads a feature ahead, so the order of the last good one is not looked at.
#[test]
fn a_line_the_codec_refuses_is_refused() {
    let vcf = |records: &[&str]| {
        let header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let record = |record: &&str| match record.contains('\t') {
            true => format!("chr1\t{record}\t.\t.\n"),
            false => format!("{record}\n"),
        };
        header.to_string() + &records.iter().map(record).collect::<String>()
    };
    let [first, back, next] = ["20\t.\tA\tC\t.", "10\t.\tA\tC\t.", "30\t.\tA\tC\t."];
    let bad = "x\t.\tA\tC\t.";
    let position = |line: usize| {
        format!(
            "TribbleException: The provided VCF file is malformed at approximately line number \
             {line}: x is not a valid start position in the VCF format"
        )
    };
    let number = |text: &str| Err(format!("For input string: \"{text}\""));
    for (name, text, message) in [
        ("a.vcf", vcf(&[first, bad]), Ok(position(4))),
        (
            "a.vcf",
            vcf(&[first, "chr1"]),
            Ok(
                "TribbleException: Line 3: there aren't enough columns for line chr1 (we expected \
                9 tokens, and saw 1 )"
                    .to_string(),
            ),
        ),
        (
            "a.vcf",
            "##fileformat=VCFv4.2\n".to_string(),
            Ok(
                "TribbleException.InvalidHeader: Your input file has a malformed header: We never \
                saw the required CHROM header line (starting with one #) for the input VCF file"
                    .to_string(),
            ),
        ),
        ("a.vcf", vcf(&["10\t.\tA\tC\t50x"]), number("50x")),
        ("a.bed", "chr1\t1x\t9\n".to_string(), number("1x")),
        (
            "a.pileup",
            "chr1 1 A 0\n chr1 2 A 0\n".to_string(),
            Err("The SAM pileup line had unexpected position: chr1".to_string()),
        ),
        (
            "a.pileup",
            "chr1 1 A 0\n\n".to_string(),
            Err("Index 1 out of bounds for length 1".to_string()),
        ),
        (
            "a.vcf",
            vcf(&[first, back, next, bad]),
            Ok(
                "TribbleException.MalformedFeatureFile: Input file is not sorted by start \
                position. \nWe saw a record with a start of chr1:10 after a record with a start \
                of chr1:20, for input source: a"
                    .to_string(),
            ),
        ),
        ("a.vcf", vcf(&[first, back, bad]), Ok(position(5))),
    ] {
        let expected = match &message {
            Ok(tribble) => format!(
                "Error while trying to create index for a. Error was: htsjdk.tribble.{tribble}"
            ),
            Err(raw) => raw.clone(),
        };
        let source = Source::new("a");
        let mut compressed = gatk_engine::bgzf::writer(Vec::new(), 2);
        std::io::Write::write_all(&mut compressed, text.as_bytes()).expect("a vector");
        let compressed = compressed.finish().expect("a vector");
        let packed = format!("{name}.gz");
        assert_eq!(
            build_tabix_streamed(&compressed, &source, &packed, 2),
            None,
            "{expected}"
        );
        for refusal in [
            build(&text, &source, name).unwrap_err(),
            build_tabix(&compressed, &source, &packed, 2).unwrap_err(),
        ] {
            assert_eq!(refusal.message(), expected);
            assert_eq!(refusal.is_user(), message.is_ok(), "{expected}");
        }
    }
}

/// `FeatureIterator` takes a feature's position before it reads what comes ahead of it.
#[test]
fn a_line_without_a_feature_counts_with_the_next() {
    let bed = "#a\ntrack b\nchr1\t0\t5\n\ntrack c\nchr2\t0\t5\n";
    let index = build(bed, &Source::new("a.bed"), "a.bed").expect("the index");
    let index = htsjdk_tribble::index::TribbleIndex::read(&index).expect("an index");
    for (contig, line) in [("chr1", "chr1"), ("chr2", "\ntrack c")] {
        let blocks = index.blocks(contig, 1, 5).expect("the contig");
        assert_eq!(blocks[0].start, bed.find(line).unwrap() as i64, "{contig}");
    }
}

/// `IndexFeatureFileIntegrationTest#testCompressedBCF2_2Index`: no codec, whatever the output's name.
#[test]
fn a_compressed_bcf_has_no_codec() {
    let refusal =
        gatk_tools::index_feature_file::check_codec("a.bcf.blockgz.gz", "/a.bcf.blockgz.gz");
    assert_eq!(
        refusal.unwrap_err().message(),
        "Cannot read file:///a.bcf.blockgz.gz because no suitable codecs found"
    );
    assert!(gatk_tools::index_feature_file::check_codec("a.vcf.gz", "/a.vcf.gz").is_ok());
}
