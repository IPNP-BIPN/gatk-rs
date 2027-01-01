//! Conformance for Mutect2's Permutect datasets against GATK 4.6.2.0, every run of the dump
//! replayed through the command line.
//!
//! Golden from `tools/readfilter-conformance/Mutect2PermutectDump.java`: test and training
//! datasets with and without a truth, a non-artifact ratio, both engines at once, a normal, two
//! tumours, ULTIMA mode over paired and unpaired reads, and the unpaired reads ILLUMINA mode
//! refuses. Each output is compared from
//! its header lines (the command line aside) on, and each dataset and table as written.

use gatk_corpus as corpus;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/mutect2_permutect.txt.gz"),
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

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-mutect2-permutect-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// `writeReference`: each contig in lines of sixty, with the index and dictionary.
fn write_reference(dir: &std::path::Path, contigs: &[(&str, String)]) -> String {
    let mut fasta = String::new();
    let mut fai = String::new();
    let mut dict = String::from("@HD\tVN:1.6\n");
    for (name, bases) in contigs {
        fasta.push_str(&format!(">{name}\n"));
        let offset = fasta.len();
        for line in bases.as_bytes().chunks(60) {
            fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
            fasta.push('\n');
        }
        fai.push_str(&format!("{name}\t{}\t{offset}\t60\t61\n", bases.len()));
        dict.push_str(&format!("@SQ\tSN:{name}\tLN:{}\n", bases.len()));
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(dir.join("reference.fasta.fai"), fai).expect("the index");
    std::fs::write(dir.join("reference.dict"), dict).expect("the dictionary");
    dir.join("reference.fasta").to_string_lossy().to_string()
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

/// Each datum of a dataset: its reference reads, its alternate reads, and its other lines.
fn data(text: &str) -> Vec<[Vec<&str>; 3]> {
    let mut lines = text.lines();
    let mut data = Vec::new();
    while let Some(label) = lines.next() {
        let mut said = vec![label];
        said.extend(lines.by_ref().take(3));
        let counts: Vec<usize> = (lines.next().expect("the counts").split(' '))
            .map(|count| count.parse().expect("a count"))
            .collect();
        let refs = lines.by_ref().take(counts[0]).collect();
        let alts = lines.by_ref().take(counts[1]).collect();
        said.extend(lines.by_ref().take(3));
        data.push([refs, alts, said]);
    }
    data
}

#[test]
fn every_run_matches_the_golden_in_the_dumps_order() {
    let text = golden();
    let dir = scratch("golden");
    let contigs = vec![("chr1", section(&text, "fasta", "chr1"))];
    let reference = write_reference(&dir, &contigs);
    let paired = write_bam(&dir, &section(&text, "sam", "paired"), "paired");
    let paired_both = write_bam(&dir, &section(&text, "sam", "paired-both"), "paired-both");
    let ultima = write_bam(&dir, &section(&text, "sam", "ultima"), "ultima");
    let ultima_unpaired = write_bam(
        &dir,
        &section(&text, "sam", "ultima-unpaired"),
        "ultima-unpaired",
    );
    let unpaired = write_bam(&dir, &section(&text, "sam", "unpaired"), "unpaired");
    let truth_path = dir.join("truth.vcf");
    std::fs::write(&truth_path, section(&text, "vcf", "truth")).expect("the truth");
    let truth = truth_path.to_string_lossy().to_string();
    let outcome = gatk_cli::run(&["IndexFeatureFile", "-I", &truth].map(str::to_string));
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    let runs: Vec<(&str, &str, Vec<&str>, Vec<&str>)> = vec![
        ("test", &paired, vec!["test"], vec![]),
        (
            "test-truth",
            &paired,
            vec!["test"],
            vec!["--permutect-test-truth", &truth],
        ),
        ("training", &paired, vec!["training"], vec![]),
        (
            "training-truth",
            &paired,
            vec!["training"],
            vec!["--permutect-training-truth", &truth],
        ),
        (
            "training-ratio",
            &paired,
            vec!["training"],
            vec![
                "--permutect-training-truth",
                &truth,
                "--permutect-non-artifact-ratio",
                "3",
            ],
        ),
        (
            "both-engines",
            &paired,
            vec!["training", "test"],
            vec!["--permutect-test-truth", &truth],
        ),
        (
            "tumor-normal",
            &paired_both,
            vec!["training", "test"],
            vec![
                "--normal-sample",
                "s2",
                "--permutect-training-truth",
                &truth,
            ],
        ),
        ("two-tumors", &paired_both, vec!["test"], vec![]),
        (
            "ultima",
            &ultima,
            vec!["test"],
            vec!["--permutect-dataset-mode", "ULTIMA"],
        ),
        (
            "ultima-unpaired",
            &ultima_unpaired,
            vec!["test"],
            vec!["--permutect-dataset-mode", "ULTIMA"],
        ),
        ("unpaired", &unpaired, vec!["test"], vec![]),
    ];
    let shown = dir.to_string_lossy().to_string();
    for (case, bam, engines, extra) in runs {
        let case_dir = dir.join(case);
        std::fs::create_dir_all(&case_dir).expect("a case directory");
        let output = dir.join(format!("out-{case}.vcf"));
        let mut args: Vec<String> = [
            "Mutect2",
            "-I",
            bam,
            "-O",
            &output.to_string_lossy(),
            "-R",
            &reference,
        ]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
        for engine in &engines {
            args.push(format!("--permutect-{engine}-dataset"));
            args.push(
                case_dir
                    .join(format!("{engine}.dataset"))
                    .to_string_lossy()
                    .to_string(),
            );
        }
        for arg in [
            "--permutect-ref-downsample",
            "1000",
            "--permutect-alt-downsample",
            "1000",
        ] {
            args.push(arg.to_string());
        }
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        let refusal = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("error\t{case}\t")));
        if let Some(refusal) = refusal {
            let message = unescape(refusal.split_once(':').expect("a class and a message").1)
                .replace("<dir>", &shown);
            assert_ne!(outcome.status, 0, "{case} should be refused");
            assert!(
                outcome.stderr.contains(&message),
                "{case}: {}",
                outcome.stderr
            );
        } else {
            assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
            let written = std::fs::read_to_string(&output).expect("the output");
            let mut in_body = false;
            let body: String = written
                .lines()
                .filter(|line| {
                    in_body |= line.starts_with("#CHROM");
                    (in_body || (line.starts_with("##") && !line.starts_with("##GATKCommandLine")))
                        && !line.is_empty()
                })
                .map(|line| format!("{line}\n"))
                .collect();
            assert_eq!(body, section(&text, "out", case), "{case}");
        }
        for line in text.lines() {
            let Some(rest) = line.strip_prefix(&format!("file\t{case}\t")) else {
                continue;
            };
            let (name, content) = rest.split_once('=').expect("a file");
            let written = std::fs::read_to_string(case_dir.join(name))
                .unwrap_or_else(|_| panic!("{case}: {name} was written"));
            assert_eq!(written, unescape(content), "{case}: {name}");
        }
    }

    // Above a downsampling count GATK draws the reads it keeps without a seed, so no golden can hold
    // them: the port keeps as many, the same ones at every run, and its calls do not move.
    let cut = |name: &str| {
        let (output, dataset) = (dir.join(format!("{name}.vcf")), dir.join(name));
        let (called, reads) = (output.display().to_string(), dataset.display().to_string());
        let args = [
            &["Mutect2", "-I", &paired, "-R", &reference, "-O", &called][..],
            &["--permutect-test-dataset", &reads],
            &[
                "--permutect-ref-downsample",
                "3",
                "--permutect-alt-downsample",
                "2",
            ],
        ];
        let outcome = gatk_cli::run(
            &args
                .concat()
                .iter()
                .map(|arg| arg.to_string())
                .collect::<Vec<_>>(),
        );
        assert_eq!(outcome.status, 0, "{}", outcome.stderr);
        let calls = std::fs::read_to_string(output).expect("the calls");
        let golden = section(&text, "out", "test");
        assert_eq!(
            calls
                .lines()
                .filter(|line| !line.starts_with('#'))
                .collect::<Vec<_>>(),
            golden
                .lines()
                .filter(|line| !line.starts_with('#'))
                .collect::<Vec<_>>()
        );
        std::fs::read_to_string(dataset).expect("the dataset")
    };
    let whole = std::fs::read_to_string(dir.join("test").join("test.dataset")).expect("the reads");
    let (first, second) = (cut("cut-1"), cut("cut-2"));
    assert_eq!(first, second);
    assert_ne!(data(&whole), data(&first));
    assert_eq!(data(&whole).len(), data(&first).len());
    for (all, kept) in data(&whole).iter().zip(&data(&first)) {
        assert_eq!(all[2], kept[2]);
        for (set, count) in [(0, 3), (1, 2)] {
            assert_eq!(kept[set].len(), all[set].len().min(count));
            assert!(kept[set].iter().all(|read| all[set].contains(read)));
        }
    }
}

/// A contig is written by its number in the reference, whose reads may name fewer contigs, and a
/// label's thresholds are natural logarithms where `TLOD` is a decimal one: GATK 4.7.0.0's labels
/// of `Mutect2IntegrationTest.testPermutectDataset` need both.
#[test]
fn a_datum_counts_contigs_in_the_reference_and_labels_by_natural_log_odds() {
    let text = golden();
    let dir = scratch("labels");
    let contigs = [
        ("chr0", "ACGTTGCA".repeat(100)),
        ("chr1", section(&text, "fasta", "chr1")),
    ];
    let reference = write_reference(&dir, &contigs);
    // Without two of the reads that carry it the call at 1180 has a TLOD between 6 / ln 10 and 6.
    let sam: String = section(&text, "sam", "paired")
        .lines()
        .filter(|line| !line.starts_with("r294\t") && !line.starts_with("r290\t115\t"))
        .map(|line| format!("{line}\n"))
        .collect();
    let bam = write_bam(&dir, &sam, "fewer");
    let (output, dataset) = (dir.join("out.vcf"), dir.join("training"));
    let (calls, data) = (output.display().to_string(), dataset.display().to_string());
    let args = [
        "Mutect2",
        "-I",
        &bam,
        "-R",
        &reference,
        "-O",
        &calls,
        "--permutect-training-dataset",
        &data,
    ];
    let outcome = gatk_cli::run(&args.map(str::to_string));
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    let written = std::fs::read_to_string(&dataset).expect("the dataset");
    let calls = std::fs::read_to_string(&output).expect("the calls");
    let call = calls.lines().find(|line| line.starts_with("chr1\t1180\t"));
    let odds = call
        .and_then(|line| line.split_once("TLOD="))
        .expect("a call")
        .1;
    let odds: f64 = (odds.split(['\t', ';']).next().unwrap().parse()).expect("a number");
    assert!((3.0..6.0).contains(&odds), "{odds}");
    assert!(written.starts_with("ARTIFACT\n1:1180,T->A\n"), "{written}");
}

/// `SomaticGenotypingEngine` draws a site for `--genotype-germline-sites-fraction` without a seed,
/// but only a call with a normal looks at the draw.
#[test]
fn a_fraction_of_germline_sites_is_refused_only_with_a_normal() {
    let text = golden();
    let dir = scratch("fraction");
    let reference = write_reference(&dir, &[("chr1", section(&text, "fasta", "chr1"))]);
    let bam = write_bam(&dir, &section(&text, "sam", "paired-both"), "both");
    let run = |fraction: &str, normal: &[&str]| {
        let output = dir.join("out.vcf").display().to_string();
        let args = [
            &["Mutect2", "-I", &bam, "-R", &reference, "-O", &output][..],
            &["--genotype-germline-sites"],
            &["--genotype-germline-sites-fraction", fraction],
            normal,
        ];
        let args: Vec<String> = args.concat().iter().map(|arg| arg.to_string()).collect();
        let outcome = gatk_cli::run(&args);
        let written = std::fs::read_to_string(&output).unwrap_or_default();
        let _ = std::fs::remove_file(&output);
        let calls = written.lines().filter(|line| !line.starts_with('#'));
        (
            outcome.status,
            calls.map(str::to_string).collect::<Vec<_>>(),
        )
    };
    let whole = run("1.0", &[]);
    assert!(whole.0 == 0 && !whole.1.is_empty());
    assert_eq!(run("0.5", &[]), whole);
    assert_eq!(run("0.5", &["--normal-sample", "s2"]), (3, Vec::new()));
}
