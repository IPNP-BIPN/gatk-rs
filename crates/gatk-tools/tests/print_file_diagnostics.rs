//! Conformance for `PrintFileDiagnostics` against GATK 4.6.2.0, compared as the whole report.
//!
//! Golden from `tools/readfilter-conformance/PrintFileDiagnosticsDump.java`, whose index files
//! travel as base64.
//!
//! # What this suite is for
//!
//!  * **the BAI report, whole**: bin summaries, hexadecimal chunk offsets, the metadata bin, the
//!    linear index and the no-coordinate count;
//!  * **the empty reference's spacing**, `n_bin=0` where every other line writes `n_bin= 4`;
//!  * **the CRAI report**, a header and one line per entry;
//!  * **the CRAM report, whole**: containers of one contig, of two and of unmapped reads, two slices
//!    to a container, their encodings, their blocks and the totals, with and without a count limit;
//!  * **and the refusals**: an extension no analyzer claims, which quotes the raw argument, and a
//!    CRAM cut short, changed, malformed or not a CRAM, with what the report holds by then.

use gatk_corpus as corpus;
use gatk_tools::print_file_diagnostics::{
    analyzer_for, bai_report, crai_report, cram_report, Analyzer, DiagnosticsError,
};

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/print_file_diagnostics.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn fixture(text: &str, label: &str) -> Vec<u8> {
    let prefix = format!("fixture\t{label}\t");
    corpus::decode_base64(
        text.lines()
            .find_map(|line| line.strip_prefix(prefix.as_str()))
            .unwrap_or_else(|| panic!("the golden carries fixture/{label}")),
    )
}

fn report(text: &str, label: &str) -> String {
    let prefix = format!("report\t{label}=");
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(prefix.as_str()))
            .unwrap_or_else(|| panic!("the golden carries report/{label}")),
    )
}

fn refusal(text: &str, label: &str) -> String {
    let prefix = format!("error\t{label}\t");
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(prefix.as_str()))
            .unwrap_or_else(|| panic!("the golden carries error/{label}")),
    )
}

/// `<class>:<message>`, with Java's `null` where there is no message.
fn thrown(error: &DiagnosticsError) -> String {
    let message = error.message();
    format!(
        "{}:{}",
        error.java_class(),
        message.as_deref().unwrap_or("null")
    )
}

#[test]
fn the_bai_report_matches_the_golden() {
    let text = golden();
    let ours = bai_report(&fixture(&text, "bai")).expect("a bai the tool reads");
    assert_eq!(ours, report(&text, "bai"));
}

/// The reference with no reads is written with its own spacing, which is the difference a port is
/// most likely to smooth over.
#[test]
fn an_empty_reference_is_printed_without_the_space() {
    let text = golden();
    let ours = bai_report(&fixture(&text, "bai")).expect("a bai the tool reads");
    assert!(ours.contains("Reference 1 has n_bin=0\n"));
    assert!(ours.contains("Reference 1 has n_intv=0\n"));
    // While the references that do have bins carry one.
    assert!(ours.contains("Reference 0 has n_bin= 4\n"));
    assert!(ours.contains("Reference 0 has n_intv= 4\n"));
}

/// The pseudo-bin is counted in `n_bin` and printed after the real bins, out of numeric order,
/// with the counts in the same hexadecimal as the offsets.
#[test]
fn the_metadata_bin_is_counted_and_printed_apart() {
    let text = golden();
    let ours = bai_report(&fixture(&text, "bai")).expect("a bai the tool reads");
    let lines: Vec<&str> = ours.lines().collect();
    let bins: Vec<&&str> = lines
        .iter()
        .filter(|line| line.starts_with("  Ref 0 bin "))
        .collect();
    // Three real bins and the pseudo-bin last, though 37450 is the largest number of the four.
    assert_eq!(bins.len(), 4);
    assert!(bins[3].starts_with("  Ref 0 bin 37450 has n_chunk= 2"));
    // Two unmapped reads, so the second pseudo-chunk holds 3 aligned and 0 unaligned for
    // reference 0.
    assert!(ours.contains("     Chunk:  start: 3 end: 0\n"));
    assert_eq!(ours.lines().last(), Some("No Coordinate Count=2"));
}

#[test]
fn the_analyzer_is_chosen_by_the_name() {
    let text = golden();
    assert_eq!(analyzer_for("reads.bai"), Ok(Analyzer::Bai));
    assert_eq!(analyzer_for("reads.cram.crai"), Ok(Analyzer::Crai));
    assert_eq!(analyzer_for("reads.cram"), Ok(Analyzer::Cram));

    let error = analyzer_for("<dir>/notes.txt").expect_err("the refusal");
    assert_eq!(
        error,
        DiagnosticsError::Unsupported {
            raw: "<dir>/notes.txt".to_string()
        }
    );
    assert_eq!(thrown(&error), refusal(&text, "unsupported"));
}

#[test]
fn the_crai_report_matches_the_golden() {
    let text = golden();
    let mut ours = Vec::new();
    crai_report(fixture(&text, "crai").as_slice(), &mut ours).expect("a crai the tool reads");
    assert_eq!(String::from_utf8(ours).unwrap(), report(&text, "crai"));
}

/// The report over `cram`, and the refusal as the golden spells one.
fn cram(name: &str, cram: &[u8], limit: i64) -> (String, Option<String>) {
    let mut ours = Vec::new();
    let refusal = cram_report(name, cram, limit, &mut ours)
        .err()
        .map(|error| thrown(&error));
    (String::from_utf8(ours).unwrap(), refusal)
}

#[test]
fn the_cram_report_matches_the_golden() {
    let text = golden();
    let bytes = fixture(&text, "cram");
    for (label, limit) in [("cram", 1000), ("cram-limit", 2), ("cram-none", 0)] {
        let (ours, refusal) = cram("<dir>/reads.cram", &bytes, limit);
        assert_eq!(refusal, None, "{label}");
        assert_eq!(ours, report(&text, label), "{label}");
    }
    // A container with the end-of-file one's start, and data.
    let (ours, refusal) = cram("<dir>/eof-start.cram", &fixture(&text, "eof-start"), 1000);
    assert_eq!(refusal, None);
    assert_eq!(ours, report(&text, "eof-start"));
}

/// What is written before the refusal stays in the report.
#[test]
fn a_damaged_cram_is_refused_where_the_reference_refuses_it() {
    let text = golden();
    let bytes = fixture(&text, "cram");
    let mut changed = bytes.clone();
    changed[bytes.len() * 3 / 4] ^= 1;
    // The cuts fall before a block, in a block's checksum, in its content and in the file header.
    let cuts = [bytes.len() * 3 / 4, bytes.len() / 2, bytes.len() / 4, 100]
        .map(|length| (format!("cram-cut-{length}"), "cut", &bytes[..length]));
    let others = [
        ("cram-changed".to_string(), "changed", &changed[..]),
        ("cram-text".to_string(), "text", &b"not a cram\n"[..]),
    ];
    let malformed = [
        "container-context",
        "slice-context",
        "core-twice",
        "external-twice",
        "embedded-absent",
        "tag-type",
        "tag-cut",
        "encodings-gzipped",
        "slice-gzipped",
        "core-id",
    ]
    .map(|label| (label, fixture(&text, label)));
    let malformed = malformed
        .iter()
        .map(|(label, bytes)| (label.to_string(), *label, &bytes[..]));
    for (label, name, bytes) in cuts.into_iter().chain(others).chain(malformed) {
        let (ours, found) = cram(&format!("<dir>/{name}.cram"), bytes, 1000);
        assert_eq!(found, Some(refusal(&text, &label)), "{label}");
        let prefix = format!("partial\t{label}=");
        let partial = text
            .lines()
            .find_map(|line| line.strip_prefix(prefix.as_str()));
        assert_eq!(
            ours,
            unescape(partial.expect("the golden carries it")),
            "{label}"
        );
    }
}
