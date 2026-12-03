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
//!  * **PrintReads and ApplyBQSR** over the same merge, each through its own writer;
//!  * **a `--read-index` that belongs to another BAM**, through HaplotypeCaller: the chr2 shard
//!    seeks into the first record's qualities, and htsjdk's `BinaryCodec` refuses the length it
//!    reads there as `RuntimeEOFException`, not as a user error;
//!  * **CollectAllelicCounts' one sample**: the merged read groups name two, which
//!    `MetadataUtils.readSampleName` refuses;
//!  * **a `.cram` among the inputs with no reference**, refused by its name before any input is
//!    opened;
//!  * **VariantAnnotator's reads context** over the merge, the renamed read group's sample
//!    included;
//!  * **and the refusals `onTraversalStart` makes before a record is read**: PostProcessReadsForRSEM
//!    and TransferReadTags over an `unsorted` merge, SplitReads over any second input.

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

/// The files the dump ran its foreign-index case on, byte for byte, into `dir`.
fn write_dump_files(text: &str, dir: &std::path::Path) {
    for name in [
        "own.bam",
        "other.bai",
        "reference.fasta",
        "reference.fasta.fai",
        "reference.dict",
    ] {
        let encoded = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("file\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {name}"));
        std::fs::write(dir.join(name), corpus::decode_base64(encoded)).expect("a file");
    }
}

/// The reference's refusal of a case, its class and its message with the directory put back.
fn refusal(text: &str, case: &str, dir: &std::path::Path) -> String {
    let refusal = text
        .lines()
        .find_map(|line| line.strip_prefix(&format!("error\t{case}\t")))
        .unwrap_or_else(|| panic!("the reference's refusal of {case}"));
    let (class, message) = refusal.split_once(':').expect("a class and a message");
    format!(
        "{class}: {}",
        message.replace("<dir>", &dir.to_string_lossy())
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
    let a = write_bam(&dir, &section(&text, "sam", "a"), "a");
    let b = write_bam(&dir, &section(&text, "sam", "b"), "b");
    let orphan = write_bam(&dir, &section(&text, "sam", "orphan"), "orphan");
    let shown = dir.to_string_lossy().to_string();
    let interval = ["-L", "chr1:150-420"];
    let cases: Vec<(&str, Vec<&str>, &[&str])> = vec![
        ("ab", vec![&a, &b], &[]),
        ("ba", vec![&b, &a], &[]),
        ("ab-interval", vec![&a, &b], &interval),
        ("orphan", vec![&a, &orphan], &[]),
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
    // The tools that write reads of their own, over the same merge.
    let recal = dir.join("recal.table");
    std::fs::write(&recal, section(&text, "recal", "recal.table")).expect("the table");
    let recal = recal.to_string_lossy().to_string();
    let bqsr = ["--bqsr-recal-file", recal.as_str()];
    for (case, tool, extra) in [
        ("print-ab", "PrintReads", &[][..]),
        ("print-ab-interval", "PrintReads", &interval[..]),
        ("bqsr-ab", "ApplyBQSR", &bqsr[..]),
    ] {
        let output = dir.join(format!("out-{case}.bam"));
        let mut args = vec![tool.to_string()];
        for input in [&a, &b] {
            args.extend(["--input".to_string(), input.to_string()]);
        }
        args.extend(["--output".to_string(), output.to_string_lossy().to_string()]);
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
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
    // CollectAllelicCounts' `onTraversalStart` wants one sample; the merged read groups name two.
    write_dump_files(&text, &dir);
    let outcome = gatk_cli::run(&[
        "CollectAllelicCounts".to_string(),
        "--input".to_string(),
        a.clone(),
        "--input".to_string(),
        b.clone(),
        "-R".to_string(),
        dir.join("reference.fasta").to_string_lossy().to_string(),
        "-L".to_string(),
        "chr1:100-200".to_string(),
        "-O".to_string(),
        dir.join("out-allelic-ab.tsv").to_string_lossy().to_string(),
    ]);
    assert_eq!(outcome.status, 3, "allelic-ab: {}", outcome.stderr);
    let expected = refusal(&text, "allelic-ab", &dir);
    assert!(outcome.stderr.contains(&expected), "{}", outcome.stderr);
    // A `.cram` among the inputs and no reference: refused by the names, before any is opened.
    let absent = dir.join("absent.cram").to_string_lossy().to_string();
    let output = dir.join("out-print-cram-no-reference.bam");
    let outcome = gatk_cli::run(&[
        "PrintReads".to_string(),
        "--input".to_string(),
        a.clone(),
        "--input".to_string(),
        absent,
        "--output".to_string(),
        output.to_string_lossy().to_string(),
    ]);
    let expected = refusal(&text, "print-cram-no-reference", &dir);
    let (_, message) = expected.split_once(": ").expect("a class and a message");
    assert_eq!(outcome.status, 2, "{}", outcome.stderr);
    assert!(
        outcome
            .stderr
            .contains(&format!("A USER ERROR has occurred: {message}")),
        "{}",
        outcome.stderr
    );
    for (case, extra) in [("ab", &[][..]), ("ab-interval", &interval[..])] {
        let mut args = vec!["CountReads".to_string()];
        for input in [&a, &b] {
            args.extend(["--input".to_string(), input.to_string()]);
        }
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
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

/// VariantAnnotator's reads context over the merge, and the tools whose `onTraversalStart` refuses a
/// merge before reading it: an `unsorted` header (a coordinate and a queryname input), or any
/// second input at all.
#[test]
fn the_merge_reaches_variant_annotator_and_the_start_refusals() {
    let text = golden();
    let dir = std::env::temp_dir().join("gatk-cli-multi-input-start");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let a = write_bam(&dir, &section(&text, "sam", "a"), "a");
    let b = write_bam(&dir, &section(&text, "sam", "b"), "b");
    let q = write_bam(&dir, &section(&text, "sam", "q"), "q");
    // htsjdk writes no index for a BAM that is not coordinate-sorted.
    std::fs::remove_file(dir.join("q.bai")).expect("the index");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let run = |tool: &str, inputs: [&String; 2], extra: &[String]| {
        let mut args = vec![tool.to_string()];
        for input in inputs {
            args.extend(["--input".to_string(), input.clone()]);
        }
        args.extend(extra.iter().cloned());
        gatk_cli::run(&args)
    };

    // A first-input-only read would give DP=1, and no normal read at 105.
    std::fs::write(dir.join("va-ab.vcf"), section(&text, "vcf", "va-ab")).expect("the VCF");
    let annotations = ["-A", "Coverage", "-A", "DepthPerAlleleBySample"].map(String::from);
    let mut extra = vec![
        "-V".to_string(),
        path("va-ab.vcf"),
        "-O".to_string(),
        path("out-va-ab.vcf"),
    ];
    extra.extend(annotations);
    let outcome = run("VariantAnnotator", [&a, &b], &extra);
    assert_eq!(outcome.status, 0, "va-ab: {}", outcome.stderr);
    let written = std::fs::read_to_string(dir.join("out-va-ab.vcf")).expect("the output");
    assert_eq!(
        written.replace(&dir.to_string_lossy().to_string(), "<dir>"),
        section(&text, "out", "va-ab")
    );

    let output = |case: &str| vec!["-O".to_string(), path(&format!("out-{case}.bam"))];
    let mut transfer = output("transfer-aq");
    transfer.extend(["--unmapped-sam".to_string(), a.clone()]);
    transfer.extend(["--read-tags", "RG"].map(String::from));
    let directory = vec!["-O".to_string(), dir.to_string_lossy().to_string()];
    for (case, tool, inputs, extra) in [
        (
            "rsem-aq",
            "PostProcessReadsForRSEM",
            [&a, &q],
            output("rsem-aq"),
        ),
        ("transfer-aq", "TransferReadTags", [&a, &q], transfer),
        ("split-ab", "SplitReads", [&a, &b], directory.clone()),
        ("split-aq", "SplitReads", [&a, &q], directory),
    ] {
        let outcome = run(tool, inputs, &extra);
        let expected = refusal(&text, case, &dir);
        let (class, message) = expected.split_once(": ").expect("a class and a message");
        if class == "org.broadinstitute.hellbender.exceptions.UserException" {
            assert_eq!(outcome.status, 2, "{case}: {}", outcome.stderr);
            assert!(
                outcome
                    .stderr
                    .contains(&format!("A USER ERROR has occurred: {message}")),
                "{case}: {}",
                outcome.stderr
            );
        } else {
            assert_eq!(outcome.status, 3, "{case}: {}", outcome.stderr);
            assert!(
                outcome.stderr.contains(&expected),
                "{case}: {}",
                outcome.stderr
            );
        }
    }
}

/// The reference reads a BAM through the index it is given, even another BAM's, and the record
/// length it finds where that index points is refused by `BinaryCodec`, class and counts kept.
#[test]
fn another_bams_index_is_read_through_as_htsjdk_reads_it() {
    let text = golden();
    let dir = std::env::temp_dir().join("gatk-cli-foreign-read-index");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    // The dump's own bytes: where the other BAM's chunks land depends on them.
    write_dump_files(&text, &dir);
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let outcome = gatk_cli::run(&[
        "HaplotypeCaller".to_string(),
        "-I".to_string(),
        path("own.bam"),
        "--read-index".to_string(),
        path("other.bai"),
        "-R".to_string(),
        path("reference.fasta"),
        "-O".to_string(),
        path("foreign.vcf"),
    ]);
    // A non-user exception: its class printed, and status 3 rather than a user error's 2.
    assert_eq!(outcome.status, 3, "{}", outcome.stderr);
    let expected = refusal(&text, "hc-foreign-index", &dir);
    assert!(outcome.stderr.contains(&expected), "{}", outcome.stderr);
}
