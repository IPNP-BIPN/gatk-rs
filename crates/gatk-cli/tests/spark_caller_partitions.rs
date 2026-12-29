//! HaplotypeCallerSpark and ReadsPipelineSpark over reads that Spark reads in several partitions,
//! against `SparkCallerPartitionsDump`: `VariantsSparkSink` folds the reference blocks of each
//! partition apart, and `--shuffle` orders the shards of each.

use rayon::prelude::*;
use std::collections::BTreeMap;
use std::path::Path;

const DIR: &str = "spark-caller-partitions-dump";

fn unescaped(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

/// The VCF's lines past its header, and how many its header has but for the command line's.
fn vcf(path: &Path) -> (usize, Vec<String>) {
    let data = std::fs::read(path).expect("a VCF");
    let text = match data.starts_with(&[0x1f, 0x8b]) {
        true => String::from_utf8(gatk_corpus::inflate_bgzf(&data)).expect("a text"),
        false => String::from_utf8(data).expect("a text"),
    };
    let (header, lines): (Vec<_>, Vec<_>) = text.lines().partition(|line| line.starts_with('#'));
    let header = header
        .iter()
        .filter(|line| !line.starts_with("##GATKCommandLine"));
    (
        header.count(),
        lines.into_iter().map(str::to_string).collect(),
    )
}

/// A graph's text without the identity hashes that name its vertices, as the dump's expressions
/// leave it: `_id_<n>_` as `_id_`, and `(<n>) "` as `() "`.
fn unnamed(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = [
        rest.find("_id_").map(|at| at + 4),
        rest.find('(').map(|at| at + 1),
    ]
    .into_iter()
    .flatten()
    .min()
    {
        let (before, after) = rest.split_at(at);
        out.push_str(before);
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        let close = if before.ends_with('(') { ") \"" } else { "_" };
        let named = digits > 0 && after[digits..].starts_with(close);
        let gone = digits + usize::from(close == "_");
        rest = if named { &after[gone..] } else { after };
    }
    out + rest
}

/// A debug file as the dump digests it: the graph's vertex numbers and the objects' hashes are the
/// JVM's identities, and the command line's own header line names the folder.
fn masked(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for line in text.split_inclusive('\n') {
        if line.starts_with("##GATKCommandLine") {
            continue;
        }
        let bytes = line.as_bytes();
        let word =
            |at: usize| (bytes.get(at)).is_some_and(|b| b.is_ascii_alphanumeric() || *b == b'_');
        let (mut from, mut at) = (0, 0);
        while at < bytes.len() {
            let run =
                |kept: fn(&u8) -> bool| bytes[at + 1..].iter().take_while(|b| kept(b)).count();
            let digits = match bytes[at] {
                b'n' if at == 0 || !word(at - 1) => run(u8::is_ascii_digit),
                b'@' => Some(run(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(b)))
                    .filter(|count| (5..=8).contains(count))
                    .unwrap_or(0),
                _ => 0,
            };
            at += 1;
            if digits > 0 && !word(at + digits) {
                out.push_str(&line[from..at]);
                at += digits;
                from = at;
            }
        }
        out.push_str(&line[from..]);
    }
    out
}

/// What a run left beside its calls, as the dump prints it.
fn left_beside(folder: &Path) -> Vec<String> {
    use sha2::{Digest, Sha256};
    let mut files: Vec<_> = std::fs::read_dir(folder)
        .expect("a folder")
        .map(|entry| entry.expect("a file").path())
        .collect();
    files.sort();
    let named = files.iter().filter_map(|file| {
        let name = file.file_name()?.to_str()?;
        let own = !name.starts_with("out.") && !name.starts_with('.');
        own.then(|| {
            let data = std::fs::read(file).expect("a file");
            let data = unnamed(&String::from_utf8_lossy(&data));
            let digest = Sha256::digest(masked(&data));
            let digest: String = digest.iter().map(|byte| format!("{byte:02x}")).collect();
            format!("{name}\t{}\t{digest}", data.len())
        })
    });
    named.collect()
}

/// The status and the standard error of a run. A run that prints its genotyper has a process of
/// its own, as the file belongs to the process.
fn ended(label: &str, arguments: &[String]) -> (i32, String) {
    if !label.starts_with("debug-") {
        let ended = gatk_cli::run(arguments);
        return (ended.status, ended.stderr);
    }
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments)
        .output()
        .expect("the binary runs");
    let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
    (run.status.code().unwrap_or(-1), stderr)
}

/// What the port says of a run GATK ends another way: the pipeline's cut hangs on the sample Spark
/// draws for its sort.
fn own_refusal(label: &str) -> bool {
    label.starts_with("debug-d-") && label.ends_with("-chr1-variants-gz")
}

fn expected<'a>(label: &str, message: &'a str) -> &'a str {
    match label {
        "pipeline-reducers-3" => {
            "ReadsPipelineSpark -ERC GVCF or --shuffle over reads that Spark sorts"
        }
        // The dump has the message of the cause, and GATK prints the one around it: `edges` has it.
        "debug-bad-interval" => "Problem parsing start/end value in interval string. Value was: x",
        // GATK refuses these too, in the index it writes along with a file it never closes.
        _ if own_refusal(label) => "GATK never closes it, and",
        _ => message,
    }
}

#[test]
fn the_blocks_end_where_the_partitions_do() {
    let data =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/spark_caller_partitions.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().join(DIR);
    std::fs::create_dir_all(root.join("in")).expect("a folder");
    let mut runs = Vec::new();
    let mut lines: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    let mut headers = BTreeMap::new();
    let mut errors = BTreeMap::new();
    let mut beside = BTreeMap::new();
    for row in golden.lines().filter(|row| !row.starts_with('#')) {
        let (kind, row) = row.split_once(' ').expect("a row");
        if kind == "file" {
            let (name, bytes) = row.split_once('=').expect("a file");
            std::fs::write(
                root.join("in").join(name),
                gatk_corpus::decode_base64(bytes),
            )
            .expect("a file");
            continue;
        }
        let (label, rest) = row.split_once('\t').expect("a label");
        match kind {
            "run" => runs.push((label, unescaped(rest))),
            "line" => lines.entry(label).or_default().push(unescaped(rest)),
            "header" => drop(headers.insert(label, rest.parse::<usize>().expect("a count"))),
            "beside" => beside
                .entry(label)
                .or_insert_with(Vec::new)
                .push(rest.to_string()),
            "error" => drop(errors.insert(label, rest.split_once(':').expect("a class").1)),
            _ => panic!("{kind}"),
        }
    }
    assert!(runs.len() >= 130, "{} runs", runs.len());

    // A pool apart: a run waits for its writer's thread, which deflates on the shared one.
    let pool = rayon::ThreadPoolBuilder::new().build().expect("a pool");
    let compared = (runs.par_iter()).filter_map(|(label, argv)| {
        let argv = argv.replace(DIR, root.to_str().expect("a path"));
        let arguments: Vec<String> = argv.split('\t').map(str::to_string).collect();
        let at = arguments
            .iter()
            .position(|word| word == "-O")
            .expect("an output");
        let output = Path::new(&arguments[at + 1]);
        std::fs::create_dir_all(output.parent().expect("a folder")).expect("a folder");
        let (status, stderr) = ended(label, &arguments);
        let left = left_beside(output.parent().expect("a folder"));
        let theirs = beside.get(label).map_or(&[][..], Vec::as_slice);
        if left != theirs && !own_refusal(label) {
            return Some(format!(
                "{label}: beside\n  port {left:?}\n  GATK {theirs:?}"
            ));
        }
        if let Some(message) =
            (errors.get(label).copied()).or_else(|| (*label == "pipeline-reducers-3").then_some(""))
        {
            let user = *label == "debug-bad-interval";
            return (status != if user { 2 } else { 3 }
                || !stderr.contains(expected(label, message)))
            .then(|| format!("{label}: {} {}", status, stderr));
        }
        if status != 0 {
            return Some(format!("{label}: {} {}", status, stderr));
        }
        let (header, ours) = vcf(output);
        let theirs = lines.get(label).map_or(&[][..], Vec::as_slice);
        if header == headers[label] && ours == theirs {
            return None;
        }
        let first = ours
            .iter()
            .zip(theirs)
            .position(|(ours, theirs)| ours != theirs);
        let at = first.unwrap_or(ours.len().min(theirs.len()));
        Some(format!(
            "{label}: header {header} for {}, {} lines for {}, line {at}\n  port {:?}\n  GATK {:?}",
            headers[label],
            ours.len(),
            theirs.len(),
            ours.get(at),
            theirs.get(at)
        ))
    });
    let wrong: Vec<String> = pool.install(|| compared.collect());
    // Reads grouped by name are marked, and sorted, in as many partitions as they are read in.
    let run =
        |argv: String| gatk_cli::run(&argv.split(' ').map(str::to_string).collect::<Vec<_>>());
    let root = root.display();
    let sorted = run(format!(
        "SortSamSpark -I {root}/in/reads.bam -O {root}/by_name.bam --sort-order queryname"
    ));
    assert_eq!(sorted.status, 0, "{}", sorted.stderr);
    let piped = |size: usize| {
        run(format!(
            "ReadsPipelineSpark -I {root}/by_name.bam -R {root}/in/ref.fasta -O {root}/{size}.g.vcf \
             -ERC GVCF --known-sites {root}/in/known.vcf --bam-partition-size {size}"
        ))
    };
    // What the port refuses of several partitions, by the message each refusal has, and what those
    // cost nothing.
    let text = run(format!(
        "PrintReads -I {root}/in/reads.bam -O {root}/in/reads.sam"
    ));
    assert_eq!(text.status, 0, "{}", text.stderr);
    for (reads, rest, refused) in [
        (
            "bam",
            "--graph-output {root}/g",
            Some("--graph-output on a"),
        ),
        (
            "sam",
            "--graph-output {root}/g",
            Some("a SAM or CRAM, in several partitions"),
        ),
        (
            "sam",
            "-ERC GVCF",
            Some("a SAM or CRAM, in several partitions"),
        ),
        (
            "sam",
            "--shuffle",
            Some("a SAM or CRAM, in several partitions"),
        ),
        ("sam", "", None),
    ] {
        let rest = rest.replace("{root}", &root.to_string());
        let line = format!(
            "HaplotypeCallerSpark -I {root}/in/reads.{reads} -R {root}/in/ref.fasta \
             -O {root}/refused.g.vcf --bam-partition-size 35000 {rest}"
        );
        let ended = run(line.trim_end().to_string());
        let said = refused.is_none_or(|text| ended.stderr.contains(text));
        assert!(
            said && ended.status == if refused.is_some() { 3 } else { 0 },
            "{line}: {}",
            ended.stderr
        );
    }
    let (cut, whole) = (piped(35000), piped(0));
    assert!(
        cut.status == 3 && cut.stderr.contains("PortLimitation"),
        "{}",
        cut.stderr
    );
    assert_eq!(whole.status, 0, "{}", whole.stderr);

    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
