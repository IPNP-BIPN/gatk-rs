//! MarkDuplicatesSpark over a BAM that Spark reads in several partitions, against
//! `MarkDuplicatesPartitionsDump`: where a cut falls in a name, GATK marks its two parts apart.

use rayon::prelude::*;
use std::collections::BTreeMap;
use std::path::Path;

const DIR: &str = "mark-duplicates-partitions-dump";

fn unescaped(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

/// The reads of the output, as the dump prints them.
fn reads(bam: &str) -> Vec<String> {
    let bytes = std::fs::read(bam).expect("a BAM");
    let bytes = gatk_engine::bgzf::decompress_all(&bytes).expect("a compressed file");
    let reader = htsjdk_bam::reader::BamReader::new(&bytes[..]).expect("a header");
    let names: Vec<String> = (reader.header.text.sequences.iter())
        .map(|sequence| sequence.name.clone())
        .collect();
    let mut rows = Vec::new();
    for read in reader {
        let read = read.expect("a read");
        let contig = usize::try_from(read.reference_index).map_or("*", |at| &names[at]);
        let kind = match read.tags.get(htsjdk_bam::tag::Tag::new(b"DT")) {
            Some(htsjdk_bam::tag::TagValue::Str(kind)) => kind.to_string(),
            _ => "null".to_string(),
        };
        let (name, flags, start) = (&read.read_name, read.flags, read.alignment_start);
        rows.push(format!("{name} {flags} {contig}:{start} {kind}"));
    }
    rows
}

#[test]
fn a_name_is_marked_in_the_partitions_it_is_read_in() {
    let data =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/mark_duplicates_partitions.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let dir = tempfile::tempdir().expect("a folder");
    let root = dir.path().join(DIR);
    std::fs::create_dir_all(root.join("in")).expect("a folder");
    let mut runs = Vec::new();
    let mut rows: BTreeMap<(&str, &str), Vec<String>> = BTreeMap::new();
    for row in golden.lines().filter(|row| !row.starts_with('#')) {
        let (kind, row) = row.split_once(' ').expect("a row");
        if kind == "file" {
            let (name, bytes) = row.split_once('=').expect("a file");
            let bytes = gatk_corpus::decode_base64(bytes);
            std::fs::write(root.join("in").join(name), bytes).expect("a file");
            continue;
        }
        let (label, rest) = row.split_once('\t').expect("a label");
        match kind {
            "run" => runs.push((label, unescaped(rest))),
            _ => rows.entry((label, kind)).or_default().push(unescaped(rest)),
        }
    }
    assert!(runs.len() >= 50, "{} runs", runs.len());

    // A pool apart: a run waits for its writer's thread, which deflates on the shared one.
    let pool = rayon::ThreadPoolBuilder::new().build().expect("a pool");
    let compared = (runs.par_iter()).filter_map(|(label, argv)| {
        let argv = argv.replace(DIR, root.to_str().expect("a path"));
        let arguments: Vec<String> = argv.split('\t').map(str::to_string).collect();
        let after = |word: &str| {
            let at = arguments.iter().position(|known| known == word);
            arguments[at.expect("an argument") + 1].clone()
        };
        let folder = Path::new(&after("-O")).parent().map(Path::to_path_buf);
        std::fs::create_dir_all(folder.expect("a folder")).expect("a folder");
        let ended = gatk_cli::run(&arguments);
        if let Some(error) = rows.get(&(*label, "error")) {
            let (_, message) = error[0].split_once(':').expect("a class");
            return (ended.status == 0 || !ended.stderr.contains(message)).then(|| {
                format!(
                    "{label}: {} {}\n  GATK {message}",
                    ended.status, ended.stderr
                )
            });
        }
        if ended.status != 0 {
            return Some(format!("{label}: {} {}", ended.status, ended.stderr));
        }
        let metrics = std::fs::read_to_string(after("-M")).expect("the metrics");
        let metrics = metrics.lines().filter(|line| !line.starts_with('#'));
        let ours = [
            ("read", reads(&after("-O"))),
            ("metrics", metrics.map(str::to_string).collect()),
        ];
        ours.into_iter().find_map(|(kind, ours)| {
            let theirs = rows.get(&(*label, kind)).map_or(&[][..], Vec::as_slice);
            let differ = ours
                .iter()
                .zip(theirs)
                .filter(|(ours, theirs)| ours != theirs);
            let first = differ.clone().next();
            (ours != theirs).then(|| {
                let count = differ.count();
                let (ours, theirs) = (ours.len(), theirs.len());
                format!("{label} {kind}: {ours} for {theirs}, {count} differ, first {first:?}")
            })
        })
    });
    let wrong: Vec<String> = pool.install(|| compared.collect());
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
