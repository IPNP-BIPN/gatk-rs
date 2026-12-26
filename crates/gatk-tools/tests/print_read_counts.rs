//! Conformance for `PrintReadCounts` against GATK 4.6.2.0, compared as the whole of every file the
//! run left behind.
//!
//! Golden from `tools/readfilter-conformance/PrintReadCountsDump.java`.
//!
//! # What this suite is for
//!
//!  * **the built header**, which is the dictionary plus one read group always called
//!    `GATKCopyNumber`, so a counts file fed back in loses everything else its header carried;
//!  * **the change of base**, a bin written `0 100` coming back `1 100`;
//!  * **the raw concatenation of the output names**, and the same names in the output file list;
//!  * **the two writers one duplicated column name opens over one path**;
//!  * **the half header a crash leaves behind**, the SAM header flushed and the column line lost;
//!  * **and the refusals**, including the three the feature reader wraps twice.

use gatk_corpus as corpus;
use gatk_tools::condense_depth_evidence::DepthEvidence;
use gatk_tools::convert_counts_to_depth_file::{
    header_error_chain, read_counts, Counts, HeaderError,
};
use gatk_tools::print_read_counts::{output_name, read_sample_name, Outputs, PrintError};
use gatk_tools::sv_evidence_text::{decode, Kind, Record};
use htsjdk_bam::header::{ProgramRecord, ReadGroup, SamHeader, SequenceRecord};

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/print_read_counts.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn field(text: &str, prefix: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(prefix))
            .unwrap_or_else(|| panic!("the golden carries {prefix}")),
    )
}

fn input(text: &str, label: &str, name: &str) -> String {
    field(text, &format!("input\t{label}\t{name}="))
}

fn out(text: &str, label: &str, name: &str) -> String {
    field(text, &format!("out\t{label}\t{name}="))
}

fn list(text: &str, label: &str) -> String {
    field(text, &format!("list\t{label}="))
}

/// Every `out` line of one run, in the order the dump printed them, which is by name.
fn outputs(text: &str, label: &str) -> Vec<(String, String)> {
    let prefix = format!("out\t{label}\t");
    text.lines()
        .filter_map(|line| line.strip_prefix(prefix.as_str()))
        .map(|rest| {
            let (name, content) = rest.split_once('=').expect("an out line names its file");
            (name.to_string(), unescape(content))
        })
        .collect()
}

/// The `error` line, as `<class>:<message>`.
fn refusal(text: &str, label: &str) -> String {
    field(text, &format!("error\t{label}\t"))
}

/// The `error` line and every `cause` line under it, outermost first.
fn chain(text: &str, label: &str) -> Vec<String> {
    let mut chain = vec![refusal(text, label)];
    let prefix = format!("cause\t{label}\t");
    chain.extend(
        text.lines()
            .filter_map(|line| line.strip_prefix(prefix.as_str()))
            .map(unescape),
    );
    chain
}

/// A SAM text header read back into the record classes, which is what the counts codec hands the
/// tool and what the dictionary file gives the `.rd.txt` runs.
fn parse_header(text: &str) -> SamHeader {
    let mut header = SamHeader::new();
    header.attributes = Default::default();
    for line in text.lines().filter(|line| line.starts_with('@')) {
        let mut fields = line.split('\t');
        let tag = fields.next().expect("a line tag");
        let rest: Vec<&str> = fields.collect();
        let attribute = |field: &str| {
            let (key, value) = field.split_once(':').expect("a tagged field");
            (key.to_string(), value.to_string())
        };
        match tag {
            "@HD" => {
                for pair in &rest {
                    let (key, value) = attribute(pair);
                    header.attributes.set(&key, &value);
                }
            }
            "@SQ" => {
                let mut record = SequenceRecord::new("", 0);
                for pair in &rest {
                    let (key, value) = attribute(pair);
                    match key.as_str() {
                        "SN" => record.name = value,
                        "LN" => record.length = value.parse().expect("a length"),
                        _ => record.attributes.set(&key, &value),
                    }
                }
                header.sequences.push(record);
            }
            "@RG" | "@PG" => {
                let mut id = String::new();
                let mut attributes = Vec::new();
                for pair in &rest {
                    let (key, value) = attribute(pair);
                    if key == "ID" {
                        id = value;
                    } else {
                        attributes.push((key, value));
                    }
                }
                if tag == "@RG" {
                    let mut group = ReadGroup::new(&id);
                    for (key, value) in attributes {
                        group.attributes.set(&key, &value);
                    }
                    header.read_groups.push(group);
                } else {
                    let mut program = ProgramRecord::new(&id);
                    for (key, value) in attributes {
                        program.attributes.set(&key, &value);
                    }
                    header.programs.push(program);
                }
            }
            "@CO" => header.add_comment(line),
            _ => panic!("the golden's headers hold no {tag}"),
        }
    }
    header
}

/// The dictionary every `.rd.txt` run is handed, read from the `.dict` the dump printed.
fn dictionary(text: &str) -> Vec<SequenceRecord> {
    parse_header(&field(text, "dict\tcounts=")).sequences
}

/// An `.rd.txt` as its codec reads it: the samples its header names, and its records.
fn depth_file(text: &str) -> (Vec<String>, Vec<DepthEvidence>) {
    let mut lines = text.lines();
    let header = lines.next().expect("a header line");
    let samples = header.split('\t').skip(3).map(str::to_string).collect();
    let records = lines
        .filter_map(|line| decode(Kind::Depth, line).expect("a record"))
        .filter_map(Record::into_depth)
        .collect();
    (samples, records)
}

/// A `.counts.tsv` as its codec reads it, or what refuses its header.
fn counts_file(
    text: &str,
) -> Result<Counts<impl FnMut(&mut String) -> std::io::Result<bool>>, HeaderError> {
    let lines: Vec<String> = text.lines().map(str::to_string).collect();
    let mut lines = lines.into_iter();
    read_counts(move |line: &mut String| {
        let next = lines.next();
        Ok(next.map(|next| *line = next).is_some())
    })
}

/// What one run left behind: every file by its last component, which is what the dump printed, with
/// `<dir>` for the directory above the run's own; and the refusal, if it did not finish.
struct Run {
    files: Vec<(String, String)>,
    error: Option<PrintError>,
}

impl Run {
    fn read(&self, name: &str) -> Option<String> {
        let file = self.files.iter().find(|(file, _)| file == name);
        file.map(|(_, text)| text.clone())
    }
}

/// Every `.counts.tsv` the run left.
fn written(run: &Run) -> Vec<(String, String)> {
    let counts = |(name, _): &&(String, String)| name.ends_with(".counts.tsv");
    run.files.iter().filter(counts).cloned().collect()
}

/// The tool over real files, in a directory of the run's own: `--output-prefix` is that directory
/// and `glued`, and the output file list is `outputs.list` in it.
fn run(
    label: &str,
    glued: &str,
    listed: bool,
    samples: Vec<String>,
    sequences: &[SequenceRecord],
    records: impl IntoIterator<Item = DepthEvidence>,
) -> Run {
    let root = std::env::temp_dir().join(format!("print-read-counts-{}", std::process::id()));
    let directory = root.join(label);
    std::fs::create_dir_all(&directory).expect("a scratch directory");
    let path = |name: &str| directory.join(name).to_string_lossy().into_owned();
    let list = path("outputs.list");
    let error = Outputs::create(
        samples,
        sequences,
        &path(glued),
        listed.then_some(list.as_str()),
        |path| std::fs::File::create(path),
    )
    .and_then(|mut outputs| {
        let mut records = records.into_iter();
        records.try_for_each(|record| outputs.write(&record))?;
        outputs.close()
    })
    .err();
    let mut files: Vec<(String, String)> = std::fs::read_dir(&directory)
        .expect("the run's directory")
        .map(|entry| {
            let entry = entry.expect("an entry");
            let text = std::fs::read_to_string(entry.path()).expect("text");
            (
                entry.file_name().to_string_lossy().into_owned(),
                text.replace(&*root.to_string_lossy(), "<dir>"),
            )
        })
        .collect();
    files.sort();
    let _ = std::fs::remove_dir_all(&directory);
    Run { files, error }
}

fn depth_run(text: &str, label: &str, glued: &str, listed: bool) -> Run {
    let (samples, records) = depth_file(&input(text, label, "input.rd.txt"));
    run(label, glued, listed, samples, &dictionary(text), records)
}

#[test]
fn two_samples_become_two_files_one_based() {
    let text = golden();
    let run = depth_run(&text, "rd-two-samples", "", true);
    assert_eq!(written(&run), outputs(&text, "rd-two-samples"));
    // The bins were written 0 100 and 100 200; both files carry 1 100 and 101 200.
    assert!(out(&text, "rd-two-samples", "alpha.counts.tsv").contains("chr1\t1\t100\t11\n"));
    assert_eq!(
        run.read("outputs.list"),
        Some(list(&text, "rd-two-samples"))
    );
}

#[test]
fn an_rd_header_carries_no_dictionary() {
    let text = golden();
    // Which is asked for before anything is opened, by the runner.
    let error = PrintError::NoDictionary;
    assert_eq!(
        format!("{}:{}", error.java_class(), error.message()),
        refusal(&text, "rd-no-dictionary")
    );
    assert!(outputs(&text, "rd-no-dictionary").is_empty());
}

#[test]
fn the_prefix_is_concatenated_raw() {
    let text = golden();
    let run = depth_run(&text, "rd-glued-prefix", "sample-", false);
    assert_eq!(written(&run), outputs(&text, "rd-glued-prefix"));
    assert_eq!(
        output_name("<dir>/rd-glued-prefix/sample-", "alpha"),
        "<dir>/rd-glued-prefix/sample-alpha.counts.tsv"
    );
}

#[test]
fn one_sample_is_one_whole_file() {
    let text = golden();
    let run = depth_run(&text, "rd-one-sample", "", false);
    assert_eq!(written(&run), outputs(&text, "rd-one-sample"));
}

#[test]
fn a_duplicated_column_name_opens_two_writers_over_one_path() {
    let text = golden();
    let run = depth_run(&text, "rd-duplicate-sample", "", true);
    assert_eq!(written(&run), outputs(&text, "rd-duplicate-sample"));
    // One file, carrying the second writer's count, and a list that names it twice.
    assert_eq!(written(&run).len(), 1);
    assert_eq!(
        run.read("outputs.list"),
        Some(list(&text, "rd-duplicate-sample"))
    );
}

#[test]
fn a_short_record_crashes_and_leaves_half_a_header() {
    let text = golden();
    let run = depth_run(&text, "rd-short-record", "", false);
    let error = run.error.as_ref().expect("a refusal");
    assert_eq!(
        *error,
        PrintError::IndexOutOfBounds {
            index: 1,
            length: 1
        }
    );
    assert_eq!(
        format!("{}:{}", error.java_class(), error.message()),
        refusal(&text, "rd-short-record")
    );
    let written = written(&run);
    assert_eq!(written, outputs(&text, "rd-short-record"));
    // The column line never reached the disk, though the SAM header did.
    assert!(written.iter().all(|(_, text)| !text.contains("CONTIG")));
}

#[test]
fn a_long_record_drops_the_extra_count() {
    let text = golden();
    let run = depth_run(&text, "rd-long-record", "", false);
    assert_eq!(written(&run), outputs(&text, "rd-long-record"));
}

#[test]
fn intervals_subset_the_records_not_the_files() {
    let text = golden();
    let label = "rd-intervals";
    let (samples, mut records) = depth_file(&input(&text, label, "input.rd.txt"));
    // -L chr2:1-1040, which the walk applies before the tool sees a record.
    records.retain(|record| record.contig == "chr2");
    let run = run(label, "", false, samples, &dictionary(&text), records);
    assert_eq!(written(&run), outputs(&text, label));
    assert_eq!(written(&run).len(), 2);
}

#[test]
fn a_counts_file_keeps_its_records_and_loses_its_header() {
    let text = golden();
    let label = "counts-round-trip";
    let mut file = counts_file(&input(&text, label, "input.counts.tsv")).unwrap_or_else(|error| {
        panic!("{error:?}");
    });
    // What the input carried and the output will not.
    assert_eq!(file.header.read_groups[0].id, "not-the-cnv-id");
    assert_eq!(file.header.programs.len(), 1);
    assert_eq!(file.header.comments.len(), 1);
    let (samples, sequences) = (vec![file.sample.clone()], file.header.sequences.clone());
    let records = file.by_ref().map(|count| count.expect("a count"));
    let run = run(label, "", true, samples, &sequences, records);
    assert!(run.error.is_none());
    assert_eq!(written(&run), outputs(&text, label));
    assert_eq!(run.read("outputs.list"), Some(list(&text, label)));
}

/// The refusal of a counts file's header, checked against the chain the run printed.
fn refused_by_the_reader(label: &str) -> HeaderError {
    let text = golden();
    let refused = counts_file(&input(&text, label, "input.counts.tsv")).err();
    let inner = refused.expect("a refusal");
    let path = format!("<dir>/{label}/input.counts.tsv");
    assert_eq!(
        header_error_chain(&path, &inner)
            .into_iter()
            .map(|(class, message)| format!("{class}:{message}"))
            .collect::<Vec<_>>(),
        chain(&text, label)
    );
    inner
}

#[test]
fn two_read_groups_naming_two_samples_are_refused_through_the_reader() {
    assert_eq!(
        refused_by_the_reader("counts-two-samples"),
        HeaderError::Sample(PrintError::ManySampleNames(vec![
            "gamma".to_string(),
            "delta".to_string()
        ]))
    );
}

#[test]
fn a_header_after_the_column_line_is_refused_through_the_reader() {
    let refused = refused_by_the_reader("counts-header-late");
    assert!(matches!(refused, HeaderError::Malformed(_)));
}

#[test]
fn a_read_group_with_no_sample_is_refused_by_the_emptiness_test() {
    let header = parse_header(&input(&golden(), "counts-no-sample", "input.counts.tsv"));
    // readSampleName itself is content with the lone null it found.
    assert_eq!(read_sample_name(&header), Ok(None));
    assert_eq!(
        refused_by_the_reader("counts-no-sample"),
        HeaderError::Sample(PrintError::NullSampleName)
    );
}

#[test]
fn any_other_feature_type_never_reaches_the_tool() {
    let text = golden();
    let path = "<dir>/wrong-feature-type/input.baf.txt";
    let error = PrintError::WrongFeatureType {
        path: path.to_string(),
    };
    assert_eq!(
        format!("{}:{}", error.java_class(), error.message()),
        refusal(&text, "wrong-feature-type")
    );
}
