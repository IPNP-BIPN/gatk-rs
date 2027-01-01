//! `ConvertCountsToDepthFile`, `PrintReadCounts` and `CondenseDepthEvidence` where their input is
//! refused: how the run ends and what it leaves on disk, as GATK 4.7.0.0 was seen to do on these
//! files.

use std::path::{Path, PathBuf};

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n";
const COLUMNS: &str = "CONTIG\tSTART\tEND\tCOUNT\n";

/// One directory per test, since the tests run at once.
fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-counts-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    std::fs::write(dir.join("two.dict"), HEADER).expect("a dictionary");
    dir
}

fn write(dir: &Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    std::fs::write(&path, text).expect("an input");
    path.to_string_lossy().into_owned()
}

fn counts(records: &str) -> String {
    format!("{HEADER}@RG\tID:x\tSM:alpha\n{COLUMNS}{records}")
}

/// The exit status, and the line that says why.
fn run(dir: &Path, args: &[&str]) -> (i32, String) {
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    let args: Vec<String> = args
        .iter()
        .map(|arg| arg.strip_prefix("./").map_or(arg.to_string(), path))
        .collect();
    let outcome = gatk_cli::run(&args);
    let says = |line: &&str| line.contains("USER ERROR") || line.contains("Exception");
    let reason = outcome.stderr.lines().find(says).unwrap_or_default();
    (outcome.status, reason.to_string())
}

fn read(dir: &Path, name: &str) -> Option<String> {
    std::fs::read_to_string(dir.join(name)).ok()
}

/// What `PrintReadCounts` has written when it stops: the SAM header, and not the column line.
fn printed_header(sample: &str) -> Option<String> {
    Some(format!("{HEADER}@RG\tID:GATKCopyNumber\tSM:{sample}\n"))
}

#[test]
fn a_refused_count_stops_both_tools_before_the_record_ahead_of_it() {
    let dir = scratch("record");
    for (name, records, status, reason) in [
        (
            "bad",
            "chr1\t1\t100\t5\nchr1\t101\t200\t6\nchr1\t201\tx\t7\nchr2\t1\t100\t8\n",
            2,
            "A USER ERROR has occurred: Unknown file is malformed: Line = chr1\t201\tx\t7 is not \
             formatted correctly.",
        ),
        (
            "blank",
            "chr1\t1\t100\t5\nchr1\t101\t200\t6\n\nchr2\t1\t100\t8\n",
            3,
            "java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length 1",
        ),
    ] {
        write(&dir, &format!("{name}.counts.tsv"), &counts(records));
        let input = format!("./{name}.counts.tsv");
        for output in ["./depth.rd.txt", "./depth.rd.txt.gz"] {
            let args = [
                "ConvertCountsToDepthFile",
                "--counts-filename",
                &input,
                "-O",
                output,
            ];
            assert_eq!(run(&dir, &args), (status, reason.to_string()), "{output}");
        }
        assert_eq!(
            read(&dir, "depth.rd.txt").as_deref(),
            Some("#Chr\tStart\tEnd\talpha\nchr1\t0\t100\t5\n")
        );
        // Nothing closes the output, whose only block was not full.
        assert_eq!(read(&dir, "depth.rd.txt.gz").as_deref(), Some(""));
        assert_eq!(read(&dir, "depth.rd.txt.gz.tbi"), None);

        let args = [
            "PrintReadCounts",
            "--input-counts",
            &input,
            "--output-prefix",
            "./print.",
        ];
        assert_eq!(run(&dir, &args), (status, reason.to_string()));
        assert_eq!(
            read(&dir, "print.alpha.counts.tsv"),
            printed_header("alpha")
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_depth_record_that_is_no_number_is_not_a_count_of_zero() {
    let dir = scratch("depth");
    for (name, line) in [("bad", "chr1\t200\t300\tx\t9"), ("blank", "")] {
        let text =
            format!("#Chr\tStart\tEnd\ta\tb\nchr1\t0\t100\t5\t6\nchr1\t100\t200\t7\t8\n{line}\n");
        write(&dir, &format!("{name}.rd.txt"), &text);
        let input = format!("./{name}.rd.txt");
        let args = [
            "PrintReadCounts",
            "--input-counts",
            &input,
            "--sequence-dictionary",
            "./two.dict",
            "--output-prefix",
            "./print.",
        ];
        assert_eq!(run(&dir, &args).0, 3, "{name}");
        assert_eq!(read(&dir, "print.a.counts.tsv"), printed_header("a"));
        assert_eq!(read(&dir, "print.b.counts.tsv"), printed_header("b"));
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn what_no_index_and_no_file_are_refused_with() {
    let dir = scratch("index");
    let good = counts("chr1\t1\t100\t5\n");
    write(&dir, "good.counts.tsv", &good);
    write(&dir, "late.counts.tsv", COLUMNS);
    let level = gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL;
    let depth = "#Chr\tStart\tEnd\ta\nchr1\t0\t100\t5\n";
    for (name, text) in [
        ("good.counts.tsv.gz", good.as_str()),
        ("good.rd.txt.gz", depth),
    ] {
        let compressed = gatk_engine::bgzf::compress(text.as_bytes(), level).expect("compressed");
        std::fs::write(dir.join(name), compressed).expect("an input");
    }
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    let user = |message: String| (2, format!("A USER ERROR has occurred: {message}"));
    let unindexed = |name: &str| {
        user(format!(
            "An index is required but was not found for file {}. Support for unindexed \
             block-compressed files has been temporarily disabled. Try running IndexFeatureFile \
             on the input.",
            path(name)
        ))
    };
    let random_access = user(format!(
        "Input {} must support random access to enable traversal by intervals. If it's a file, \
         please index it using the bundled tool IndexFeatureFile",
        path("good.counts.tsv")
    ));
    let reader = (
        3,
        format!(
            "org.broadinstitute.hellbender.exceptions.GATKException: Error initializing feature \
             reader for path {}",
            path("late.counts.tsv")
        ),
    );
    let missing = |name: &str| format!("file://{}", path(name));
    let dictionary = ["--sequence-dictionary", "./two.dict"];
    let intervals = ["-L", "chr1:1-150"];
    let convert = [
        "ConvertCountsToDepthFile",
        "-O",
        "./out.rd.txt",
        "--counts-filename",
    ];
    let print = [
        "PrintReadCounts",
        "--output-prefix",
        "./out.",
        "--input-counts",
    ];
    let condense = [
        "CondenseDepthEvidence",
        "-O",
        "./out.rd.txt",
        "--depth-evidence",
    ];
    let evidence = ["PrintSVEvidence", "-O", "./out.rd.txt", "-F"];
    for (tool, input, intervals, expected) in [
        (
            &convert,
            "good.counts.tsv.gz",
            &[][..],
            unindexed("good.counts.tsv.gz"),
        ),
        (
            &print,
            "good.counts.tsv.gz",
            &[],
            unindexed("good.counts.tsv.gz"),
        ),
        (&print, "good.rd.txt.gz", &[], unindexed("good.rd.txt.gz")),
        (
            &condense,
            "good.rd.txt.gz",
            &[],
            unindexed("good.rd.txt.gz"),
        ),
        (
            &evidence,
            "good.rd.txt.gz",
            &[],
            unindexed("good.rd.txt.gz"),
        ),
        (
            &convert,
            "good.counts.tsv",
            &intervals,
            random_access.clone(),
        ),
        (&print, "good.counts.tsv", &intervals, random_access),
        (&convert, "late.counts.tsv", &[], reader.clone()),
        (&print, "late.counts.tsv", &[], reader),
        // A driving file is named by its URI alone, a `FeatureInput` in a sentence.
        (&print, "no.counts.tsv", &[], user(missing("no.counts.tsv"))),
        (&condense, "no.rd.txt", &[], user(missing("no.rd.txt"))),
        (
            &evidence,
            "no.rd.txt",
            &[],
            user(format!(
                "Couldn't read file {}. Error was: It doesn't exist.",
                missing("no.rd.txt")
            )),
        ),
    ] {
        let input = format!("./{input}");
        let args = [&tool[..], &[input.as_str()], &dictionary, intervals].concat();
        assert_eq!(run(&dir, &args), expected, "{args:?}");
    }
    assert_eq!(read(&dir, "out.alpha.counts.tsv"), None);
    let _ = std::fs::remove_dir_all(&dir);
}
