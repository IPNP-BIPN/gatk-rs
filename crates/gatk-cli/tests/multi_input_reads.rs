//! More than one `--input` on a read walker, against GATK 4.7.0.0.
//!
//! Golden from `tools/readfilter-conformance/MultiInputReadsDump.java`: two coordinate-sorted inputs
//! whose read groups and programs collide, through `ClipReads` (every read written back) and
//! `CountReads`. What it pins:
//!
//!  * **the merged header** `SamFileHeaderMerger` makes: a fresh `@HD` with `GO:none`, read groups
//!    and programs sorted by id, a colliding id renamed `.1`, an identical one collapsed, a `PP`
//!    following its program's new id, and every input's comments;
//!  * **the merged records** `MergingSamRecordIterator` hands out: coordinate order across the
//!    inputs, each input's unplaced unmapped reads at the end, and a tie between two records that
//!    compare equal broken as its priority queue breaks it;
//!  * **the translation**: with a collision, every record's `RG` and `PG` set again, which writes
//!    its tags in tag order, a renamed id followed, and an id its input's header lacks dropped (so
//!    the wellformed filter drops the read);
//!  * **the order of the inputs**, which decides who keeps an id;
//!  * **the refusal** of a program whose `PP` names no program;
//!  * **inputs whose dictionaries differ**: the merged dictionary, the order by its places, a tie
//!    decided by the mate's index in each input's own dictionary, a read placed on its mate's contig,
//!    an interval asked of the inputs whose contig it ends within, and the refusal of contigs in two
//!    orders;
//!  * **and inputs in no common order**, which are counted all the same, `SO:unknown` excepted.

use gatk_corpus as corpus;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/multi_input_reads.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn section(text: &str, kind: &str, name: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {kind}/{name}")),
    )
}

/// The BAM and its index, written from the golden's SAM text.
fn write_bam(dir: &std::path::Path, sam: &str, name: &str) -> String {
    let (header, records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("a writer")
        .with_index();
    for record in &records {
        writer.write(record).expect("a record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join(format!("{name}.bam")), bam).expect("the BAM file");
    std::fs::write(dir.join(format!("{name}.bai")), bai).expect("the index file");
    dir.join(format!("{name}.bam"))
        .to_string_lossy()
        .to_string()
}

#[test]
fn several_inputs_merge_as_the_reference_merges_them() {
    let text = golden();
    let dir = std::env::temp_dir().join("gatk-cli-multi-input-reads");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let bam = |name| write_bam(&dir, &section(&text, "sam", name), name);
    let (a, b, orphan) = (bam("a"), bam("b"), bam("orphan"));
    let (c12, d23, c123, d31) = (bam("c12"), bam("d23"), bam("c123"), bam("d31"));
    let (short, stray) = (bam("short"), bam("stray"));
    let (unsorted, unknown) = (bam("unsorted"), bam("unknown"));
    // As SAM text: the writer of the BAMs would put a known order in place of the word.
    let word = dir.join("word.sam").to_string_lossy().to_string();
    std::fs::write(&word, section(&text, "sam", "word")).expect("the SAM file");
    let shown = dir.to_string_lossy().to_string();
    let interval = ["-L", "chr1:150-420"];
    let cases: Vec<(&str, Vec<&str>, &[&str])> = vec![
        ("ab", vec![&a, &b], &[]),
        ("ba", vec![&b, &a], &[]),
        ("ab-interval", vec![&a, &b], &interval),
        ("orphan", vec![&a, &orphan], &[]),
        ("contigs", vec![&c12, &d23], &[]),
        ("contigs-swapped", vec![&d23, &c12], &[]),
        ("contigs-three", vec![&d23, &c123, &c12], &[]),
        (
            "contigs-interval",
            vec![&c12, &d23],
            &["-L", "chr2:190-260", "-L", "chr3:1-45"],
        ),
        (
            "contigs-unmapped",
            vec![&c12, &d23],
            &["-L", "chr3", "-L", "unmapped"],
        ),
        ("contigs-order", vec![&c123, &d31], &[]),
        ("lengths", vec![&c12, &short], &[]),
        (
            "lengths-interval",
            vec![&c12, &short],
            &["-L", "chr1:290-460"],
        ),
        ("stray", vec![&c12, &stray], &[]),
    ];
    for (case, inputs, extra) in &cases {
        let output = dir.join(format!("out-{case}.bam"));
        let mut args = vec![
            "ClipReads".to_string(),
            "--output".to_string(),
            output.to_string_lossy().to_string(),
        ];
        for input in inputs {
            args.extend(["--input".to_string(), input.to_string()]);
        }
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        let refusal = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("error\t{case}\t")));
        if let Some(refusal) = refusal {
            let (class, message) = refusal.split_once(':').expect("a class and a message");
            assert_ne!(outcome.status, 0, "{case} should be refused");
            assert!(
                outcome.stderr.contains(class) && outcome.stderr.contains(&unescape(message)),
                "{case}: {}",
                outcome.stderr
            );
            continue;
        }
        assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
        let bytes = std::fs::read(&output).expect("the output");
        let raw = htsjdk_bgzf::read::decompress_all(&bytes).expect("a BGZF file");
        let mut reader = htsjdk_bam::reader::BamReader::new(&raw).expect("a BAM");
        let header = reader.header.text.clone();
        let records: Vec<_> = reader.by_ref().map(|r| r.expect("a record")).collect();
        let sam = htsjdk_bam::sam_file::write_sam(&header, &records)
            .expect("SAM text")
            .replace(&shown, "<dir>");
        assert_eq!(sam, section(&text, "out", case), "{case}");
    }
    let counts = [
        ("ab", [&a, &b], &[][..]),
        ("ab-interval", [&a, &b], &interval[..]),
        ("stray", [&c12, &stray], &[]),
        ("unsorted", [&c123, &unsorted], &[]),
        ("unsorted-unknown", [&unsorted, &unknown], &[]),
        ("unknown", [&unknown, &unknown], &[]),
        ("unknown-word", [&unknown, &word], &[]),
    ];
    for (case, inputs, extra) in counts {
        let mut args = vec!["CountReads".to_string()];
        for input in inputs {
            args.extend(["--input".to_string(), input.to_string()]);
        }
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        if case.starts_with("unknown") {
            let refusal = (text.lines())
                .find_map(|line| line.strip_prefix(&format!("error\t{case}\t")))
                .and_then(|refusal| refusal.split_once(':'));
            let (class, message) = refusal.expect("a class and a message");
            assert_eq!(outcome.status, 3, "count {case}");
            let answered = outcome.stderr.contains(class) && outcome.stderr.contains(message);
            assert!(answered, "{}", outcome.stderr);
            continue;
        }
        assert_eq!(outcome.status, 0, "count {case}: {}", outcome.stderr);
        let expected = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("count\t{case}\t")))
            .expect("a count");
        assert!(
            outcome.stdout.lines().any(|line| line.trim() == expected),
            "count {case}: {}",
            outcome.stdout
        );
    }
}
