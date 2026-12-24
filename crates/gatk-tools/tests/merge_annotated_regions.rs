//! Conformance for `MergeAnnotatedRegions` against GATK 4.6.2.0, compared as the whole output file
//! of every run.
//!
//! Golden from `tools/readfilter-conformance/MergeAnnotatedRegionsDump.java`.
//!
//! # What this suite is for
//!
//!  * **abutting regions are not merged**, `IntervalUtils.overlaps` being a real overlap;
//!  * **a conflicting annotation is split on the separator, deduplicated, sorted and rejoined**,
//!    so `b`, `a`, `b` gives `a__b` and a value that already carries the separator is split first;
//!  * **an annotation missing from one side passes through unchanged**;
//!  * **the annotation columns come out alphabetical** and the locatable ones renamed;
//!  * **`Position` names both the start and the end**, so a file with one coordinate column parses
//!    as one-base regions;
//!  * **the rows are sorted by the dictionary first**, which is what lets a chain merge;
//!  * **an unknown contig passes through** rather than being refused;
//!  * **and a file of no rows throws**, the annotations being read off the first record.

use gatk_corpus as corpus;
use gatk_tools::annotated_interval::{
    merge_regions, read, CollectionError, CONTIG_COLUMNS, DEFAULT_SEPARATOR, END_COLUMNS,
};

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/merge_annotated_regions.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn value(text: &str, kind: &str, label: &str) -> Option<String> {
    let prefix = format!("{kind}\t{label}=");
    text.lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .map(unescape)
}

fn refusal(text: &str, label: &str) -> String {
    let prefix = format!("error\t{label}\t");
    text.lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .map(unescape)
        .unwrap_or_else(|| panic!("the golden carries error/{label}"))
}

fn dictionary() -> Vec<String> {
    vec!["chr1".to_string(), "chr2".to_string()]
}

/// The input file of each labelled run, as the dump wrote it.
fn input(label: &str) -> &'static str {
    match label {
        "plain" => {
            "CONTIG\tSTART\tEND\tname\tvalue\tcall\n\
             chr1\t1\t100\tone\t0.5\t+\n\
             chr1\t50\t150\ttwo\t0.5\t+\n\
             chr1\t300\t400\tthree\t1.5\t-\n"
        }
        "abutting" => "CONTIG\tSTART\tEND\tname\nchr1\t1\t100\ta\nchr1\t101\t200\tb\n",
        "chain" => {
            "CONTIG\tSTART\tEND\tname\n\
             chr1\t1\t100\tb\n\
             chr1\t50\t150\ta\n\
             chr1\t120\t200\tb\n"
        }
        "skipped-overlap" => {
            "CONTIG\tSTART\tEND\tname\n\
             chr1\t1\t100\ta\n\
             chr1\t120\t130\tb\n\
             chr1\t90\t200\tc\n"
        }
        "missing-annotation" => {
            "CONTIG\tSTART\tEND\tname\tvalue\nchr1\t1\t100\ta\t\nchr1\t50\t150\tb\t7\n"
        }
        "separator-in-value" => {
            "CONTIG\tSTART\tEND\tname\nchr1\t1\t100\tb__c\nchr1\t50\t150\ta__b\n"
        }
        "unsorted" => {
            "CONTIG\tSTART\tEND\tname\n\
             chr2\t1\t100\tz\n\
             chr1\t200\t240\ty\n\
             chr1\t1\t100\tx\n"
        }
        "other-column-names" => {
            "Chromosome\tStart_Position\tEnd_Position\tname\nchr1\t1\t100\ta\nchr1\t50\t150\tb\n"
        }
        "position-column" => "chrom\tPosition\tname\nchr1\t10\ta\nchr1\t10\tb\nchr1\t20\tc\n",
        "comments" => "#a note\n#another\nCONTIG\tSTART\tEND\tname\nchr1\t1\t100\ta\n",
        "sam-header" => {
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:240\nCONTIG\tSTART\tEND\tname\nchr1\t1\t100\ta\n"
        }
        "no-rows" => "CONTIG\tSTART\tEND\tname\n",
        "unknown-contig" => "CONTIG\tSTART\tEND\tname\nchrX\t1\t100\ta\n",
        "no-locatable-columns" => "name\tvalue\na\t1\n",
        other => panic!("{other} is in the golden but not configured here"),
    }
}

#[test]
fn every_run_writes_what_the_reference_writes() {
    let text = golden();
    let mut compared = 0;
    for label in [
        "plain",
        "abutting",
        "chain",
        "skipped-overlap",
        "missing-annotation",
        "separator-in-value",
        "unsorted",
        "other-column-names",
        "position-column",
        "comments",
        "sam-header",
        "unknown-contig",
    ] {
        let mut collection = read(input(label)).expect("a file the codec accepts");
        collection.records = merge_regions(&collection.records, &dictionary(), DEFAULT_SEPARATOR);
        assert_eq!(
            collection.write(),
            value(&text, "merged", label).expect("the golden carries the output"),
            "{label}"
        );
        compared += 1;
    }
    assert_eq!(compared, 12, "the golden's outputs");
}

#[test]
fn the_two_refusals_carry_the_references_messages() {
    let text = golden();
    for (label, expected) in [
        ("no-rows", CollectionError::NoRecords),
        (
            "no-locatable-columns",
            CollectionError::NoLocatableColumns(&CONTIG_COLUMNS),
        ),
    ] {
        let error = read(input(label)).expect_err("a file the collection refuses");
        assert_eq!(error, expected);
        // The tribble message names the whole contig list and then the input's URI, which is the
        // container's working directory: the reader here is given text rather than a path, so the
        // source is supplied to the message.
        let source = "file:///work/merge-annotated-regions-dump/no-locatable-columns.seg";
        let line = format!(
            "{}:{}",
            error.java_class(),
            error.message_with_source(if label == "no-locatable-columns" {
                source
            } else {
                ""
            })
        );
        assert_eq!(line, refusal(&text, label), "{label}");
    }
}

/// What `XsvLocatableTableCodec` and `XsvTableFeature` refuse, and what they read otherwise than a
/// table of columns would. By their source: no run of the golden has such a file.
#[test]
fn a_row_the_codec_refuses_is_refused() {
    let refused = |text: &str| {
        let error = read(text).expect_err("a file the codec refuses");
        format!("{}: {}", error.java_class(), error.message())
    };
    let malformed = |value: &str| {
        format!(
            "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile: Unknown file is \
             malformed: Could not convert value (For input string: \"{value}\") from input file \
             into a number for Data Source: "
        )
    };
    let columns = "CONTIG\tSTART\tEND\tname\n";
    for (row, value) in [
        ("chr1\t1x\t2x\tone\n", "1x"),
        ("chr1\t1\t3000000000\tone\n", "3000000000"),
        ("chr1\t1\n", ""),
        ("\n", ""),
    ] {
        let text = format!("{columns}chr1\t1\t2\tone\n{row}");
        assert_eq!(refused(&text), malformed(value), "{row:?}");
    }
    for (row, interval) in [
        ("chr1\t0\t5\tone\n", "Contig:chr1 start:0 end:5"),
        ("chr1\t5\t4\tone\n", "Contig:chr1 start:5 end:4"),
    ] {
        assert_eq!(
            refused(&format!("{columns}{row}")),
            format!("java.lang.IllegalArgumentException: Invalid interval. {interval}")
        );
    }
    assert_eq!(
        refused(&format!("#one\n{columns}\t\t\n")),
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput: Bad input: XSV file has \
         a line with no delimiter at line number: 5"
    );
    let header = |what: &str| {
        format!(
            "htsjdk.tribble.TribbleException$MalformedFeatureFile: Unable to parse header with \
             error: {what}"
        )
    };
    let no_header = "Bad input: Given file is malformed - does not contain a header!";
    assert_eq!(refused("#one\n"), header(no_header));
    assert_eq!(
        refused("CONTIG\tSTART\tEND\tname\tSTART\n"),
        header("Duplicate key START (attempted merging values 1 and 4)")
    );
    let no_column = "Bad input: Input did not contain any headers from the list: ";
    assert_eq!(
        refused("CONTIG\tSTART\nchr1\t1\n"),
        header(&format!("{no_column}{}", END_COLUMNS.join(",")))
    );
    // A SAM header's lines are no comments where the file does not start with `@HD`.
    assert_eq!(
        refused(&format!("@SQ\tSN:chr1\tLN:9\n{columns}")),
        header(&format!("{no_column}{}", CONTIG_COLUMNS.join(",")))
    );

    // The column line again, before the first record; two contig columns, the list's first one
    // taken; a short row, a long one and a comment past the header.
    let read = read(
        "#one\nchr\tCONTIG\tSTART\tEND\tname\nchr\tCONTIG\tSTART\tEND\tname\n\
         a\tb\t1\t2\n#two\na\tb\t3\t4\tn\tmore\n",
    )
    .expect("a file the codec reads");
    assert_eq!(read.comments, ["one"]);
    assert_eq!(read.annotations, ["chr", "name"]);
    let rows: Vec<_> = read
        .records
        .iter()
        .map(|record| {
            let values: Vec<&str> = record
                .annotations
                .values()
                .map(|value| &value[..])
                .collect();
            (&record.contig[..], record.start, record.end, values)
        })
        .collect();
    assert_eq!(
        rows,
        [("b", 1, 2, vec!["a", ""]), ("b", 3, 4, vec!["a", "n"])]
    );
}
