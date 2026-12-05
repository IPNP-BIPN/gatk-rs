//! The callers' argument values GATK 4.7.0.0 accepts at parse time and refuses later, each with the
//! status and the first line of the exception the reference throws, and the PairHMM choices the
//! port once refused.
//!
//! Inputs are `HcDragenEndToEndDump`'s contig and reads (`hc_dragen_end_to_end.txt.gz`); every
//! expected line and status below came from `gatk-rs-oracle-arm64:4.7.0.0` over the same files,
//! and GKL's PDHMM's records from x86 GATK, `broadinstitute/gatk:4.7.0.0` under Rosetta.
//!
//! # What this suite is for
//!
//!  * **a refusal thrown as the engine is built leaves no VCF, and one thrown while calling does;**
//!  * **the class and message are GATK's own, not the port's;**
//!  * **a failure while calling leaves RampedHaplotypeCaller's off ramp and HaplotypeCallerSpark's
//!    parts directory, as the reference does;**
//!  * **and EXACT, ORIGINAL and `--dragen-pd-pair-hmm-implementation AVX_LOGLESS_CACHING` run.**

use gatk_corpus as corpus;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/hc_dragen_end_to_end.txt.gz"),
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

fn scratch(test: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-hc-argument-refusals-{test}"));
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
fn write_bam(dir: &std::path::Path, sam: &str) -> String {
    let (header, records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("a writer")
        .with_index();
    for record in &records {
        writer.write(record).expect("a record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join("input.bam"), bam).expect("the BAM file");
    std::fs::write(dir.join("input.bai"), bai).expect("the index file");
    dir.join("input.bam").to_string_lossy().to_string()
}

/// A run's VCF records, its header lines but the command line dropped.
fn records(path: &std::path::Path) -> String {
    std::fs::read_to_string(path)
        .expect("the output")
        .lines()
        .filter(|line| !line.starts_with("##GATKCommandLine") && !line.starts_with("##source"))
        .map(|line| format!("{line}\n"))
        .collect()
}

/// One run of `tool` over the fixture, into `out-<case>.vcf`.
fn run(
    dir: &std::path::Path,
    files: &(String, String),
    tool: &str,
    case: &str,
    extra: &[&str],
) -> (gatk_cli::Outcome, std::path::PathBuf) {
    let output = dir.join(format!("out-{case}.vcf"));
    let mut args: Vec<String> = [
        tool,
        "-I",
        &files.1,
        "-O",
        &output.to_string_lossy(),
        "-R",
        &files.0,
    ]
    .iter()
    .map(|arg| arg.to_string())
    .collect();
    args.extend(extra.iter().map(|arg| arg.to_string()));
    (gatk_cli::run(&args), output)
}

#[test]
fn each_late_refusal_is_the_references_exception() {
    let text = golden();
    let dir = scratch("refusals");
    let files = (
        write_reference(&dir, &[("chr1", section(&text, "fasta", "chr1"))]),
        write_bam(&dir, &section(&text, "sam", "input")),
    );
    // (tool, case, arguments, first line, whether the VCF was opened before the throw)
    let refusals: [(&str, &str, &[&str], &str, bool); 7] = [
        (
            "HaplotypeCaller",
            "heterozygosity",
            &["--heterozygosity", "-0.099"],
            "java.lang.IllegalArgumentException: snp-het in log10 scale must be 0 or a negative",
            true,
        ),
        (
            "HaplotypeCaller",
            "indel-heterozygosity",
            &["--indel-heterozygosity", "-0.099875"],
            "java.lang.IllegalArgumentException: Dirichlet parameters may not be negative",
            true,
        ),
        (
            "HaplotypeCaller",
            "num-pruning-samples",
            &["--num-pruning-samples", "0"],
            "java.lang.IllegalArgumentException: singleSampleCapacity must be > 0 but found: 0",
            true,
        ),
        (
            "HaplotypeCaller",
            "adaptive-pruning-initial-error-rate",
            &[
                "--adaptive-pruning",
                "--adaptive-pruning-initial-error-rate",
                "-0.099",
            ],
            "java.lang.IllegalArgumentException: Must have positive error probability",
            false,
        ),
        (
            "HaplotypeCaller",
            "max-mnp-distance",
            &["--max-mnp-distance", "-1"],
            "java.lang.IllegalArgumentException: maxMnpDistance may not be negative.",
            true,
        ),
        (
            "HaplotypeCaller",
            // `getPDPairHMMArgs`, whatever the PDPairHMM; without --use-pdhmm it is never read.
            "pd-memory-limit",
            &["--use-pdhmm", "--native-dragen-pd-pair-memory-limit", "0"],
            "java.lang.IllegalArgumentException: maxMemoryInMB must be a positive integer.",
            false,
        ),
        (
            "Mutect2",
            // Mutect2 prunes adaptively unless told not to.
            "mutect2-adaptive-pruning-initial-error-rate",
            &["--adaptive-pruning-initial-error-rate", "-0.099"],
            "java.lang.IllegalArgumentException: Must have positive error probability",
            false,
        ),
    ];
    for (tool, case, extra, first_line, writes_vcf) in refusals {
        let (outcome, output) = run(&dir, &files, tool, case, extra);
        assert_eq!(outcome.status, 3, "{case}: {}", outcome.stderr);
        assert!(
            outcome.stderr.lines().any(|line| line == first_line),
            "{case}: {}",
            outcome.stderr
        );
        assert_eq!(output.exists(), writes_vcf, "{case}");
    }
}

#[test]
fn the_pair_hmm_choices_once_refused_run() {
    let text = golden();
    let dir = scratch("pair-hmm");
    let files = (
        write_reference(&dir, &[("chr1", section(&text, "fasta", "chr1"))]),
        write_bam(&dir, &section(&text, "sam", "input")),
    );
    let (outcome, plain) = run(&dir, &files, "HaplotypeCaller", "default", &[]);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    // On these reads the reference's Log10PairHMM calls what its LoglessPairHMM calls.
    for implementation in ["EXACT", "ORIGINAL"] {
        let (outcome, output) = run(
            &dir,
            &files,
            "HaplotypeCaller",
            implementation,
            &["--pair-hmm-implementation", implementation],
        );
        assert_eq!(outcome.status, 0, "{implementation}: {}", outcome.stderr);
        assert_eq!(records(&output), records(&plain), "{implementation}");
    }
    // Without --use-pdhmm the PD engine is never built: the choice changes nothing.
    let (outcome, unused) = run(
        &dir,
        &files,
        "HaplotypeCaller",
        "unused-pd-implementation",
        &["--dragen-pd-pair-hmm-implementation", "AVX_LOGLESS_CACHING"],
    );
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert_eq!(records(&unused), records(&plain));
    // With it, AVX_LOGLESS_CACHING runs GKL's PDHMM. On these reads x86 GATK (the Broad image
    // under Rosetta) calls with its AVX2 and SCALAR kernels what its Java LoglessPDPairHMM calls.
    let pd = |case: &str, extra: &[&str]| {
        let base = [
            "--pair-hmm-implementation",
            "LOGLESS_CACHING",
            "--use-pdhmm",
        ];
        let (outcome, output) = run(
            &dir,
            &files,
            "HaplotypeCaller",
            case,
            &[&base, extra].concat(),
        );
        assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
        records(&output)
    };
    let java = pd(
        "pd-java",
        &["--dragen-pd-pair-hmm-implementation", "LOGLESS_CACHING"],
    );
    for level in ["AVX2", "SCALAR"] {
        let native = pd(
            &format!("pd-{level}"),
            &[
                "--dragen-pd-pair-hmm-implementation",
                "AVX_LOGLESS_CACHING",
                "--native-dragen-pd-pair-avx-level",
                level,
            ],
        );
        assert_eq!(native, java, "{level}");
    }
}

/// GKL's `initNative` on an AVX2 host (`GATK_RS_GKL_PAIRHMM=avx2`, set before the variant is read,
/// so in a process of its own) refuses the AVX512 level, as x86 GATK under Rosetta did on these
/// files; DRAGEN 3.7.8 mode turns the PDHMM on as `--use-pdhmm` does. The Java PDPairHMM, which
/// this would reach if the native one were not wired, reads no AVX level.
#[test]
fn an_avx_level_the_host_lacks_is_gkls_refusal() {
    let text = golden();
    let dir = scratch("pd-avx-level");
    let files = (
        write_reference(&dir, &[("chr1", section(&text, "fasta", "chr1"))]),
        write_bam(&dir, &section(&text, "sam", "input")),
    );
    for (case, mode) in [
        ("pd", "--use-pdhmm"),
        ("dragen-378", "--dragen-378-concordance-mode"),
    ] {
        let output = dir.join(format!("out-{case}.vcf"));
        let ran = std::process::Command::new(env!("CARGO_BIN_EXE_gatk"))
            .env("GATK_RS_GKL_PAIRHMM", "avx2")
            .args(["HaplotypeCaller", "-I", &files.1, "-R", &files.0, mode])
            .args(["--dragen-pd-pair-hmm-implementation", "AVX_LOGLESS_CACHING"])
            .args(["--native-dragen-pd-pair-avx-level", "AVX512", "-O"])
            .arg(&output)
            .output()
            .expect("the gatk binary");
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(3), "{case}: {stderr}");
        assert!(
            stderr.lines().any(|line| line
                == "java.lang.IllegalStateException: Requested AVX level is not available on this system."),
            "{case}: {stderr}"
        );
        assert!(!output.exists(), "{case}");
    }
}

/// What a run that fails while calling leaves, as the reference leaves it: RampedHaplotypeCaller's
/// `closeTool` tears the ramps down, so the off ramp is written with what was added before the
/// throw (here nothing, `{"regions": []}`), and HaplotypeCallerSpark's aborted Hadoop job leaves
/// Disq's parts directory, emptied. A refusal thrown as the engine is built leaves neither.
#[test]
fn a_failure_while_calling_leaves_the_ramp_and_the_parts_directory() {
    use std::io::Read;
    let text = golden();
    let dir = scratch("leftovers");
    let files = (
        write_reference(&dir, &[("chr1", section(&text, "fasta", "chr1"))]),
        write_bam(&dir, &section(&text, "sam", "input")),
    );
    let early: &[&str] = &[
        "--adaptive-pruning",
        "--adaptive-pruning-initial-error-rate",
        "-0.099",
    ];
    // (case, arguments, off ramp type, first line, whether the zip is left)
    let ramped: [(&str, &[&str], &str, &str, bool); 3] = [
        (
            "ramp-num-pruning-samples",
            &["--num-pruning-samples", "0"],
            "PRE_FILTER_OFF",
            "java.lang.IllegalArgumentException: singleSampleCapacity must be > 0 but found: 0",
            true,
        ),
        (
            "ramp-max-mnp-distance",
            &["--max-mnp-distance", "-1"],
            "POST_ASSEMBLER_OFF",
            "java.lang.IllegalArgumentException: maxMnpDistance may not be negative.",
            true,
        ),
        (
            "ramp-adaptive-pruning-initial-error-rate",
            early,
            "PRE_FILTER_OFF",
            "java.lang.IllegalArgumentException: Must have positive error probability",
            false,
        ),
    ];
    for (case, extra, kind, first_line, leaves_zip) in ramped {
        let zip = dir.join(format!("{case}.zip"));
        let zip_name = zip.to_string_lossy().to_string();
        let mut args = extra.to_vec();
        args.extend(["--off-ramp-type", kind, "--off-ramp-file", &zip_name]);
        let (outcome, _) = run(&dir, &files, "RampedHaplotypeCaller", case, &args);
        assert_eq!(outcome.status, 3, "{case}: {}", outcome.stderr);
        assert!(
            outcome.stderr.lines().any(|line| line == first_line),
            "{case}: {}",
            outcome.stderr
        );
        assert_eq!(zip.exists(), leaves_zip, "{case}");
        if leaves_zip {
            let mut archive =
                zip::ZipArchive::new(std::fs::File::open(&zip).expect("the zip")).expect("a zip");
            assert_eq!(archive.len(), 1, "{case}");
            let mut info = String::new();
            archive
                .by_name("info.json")
                .expect("info.json")
                .read_to_string(&mut info)
                .expect("text");
            assert_eq!(info, r#"{"regions": []}"#, "{case}");
        }
    }
    let spark: [(&str, &[&str], &str, bool); 2] = [
        (
            "spark-num-pruning-samples",
            &["--num-pruning-samples", "0"],
            "java.lang.IllegalArgumentException: singleSampleCapacity must be > 0 but found: 0",
            true,
        ),
        (
            "spark-adaptive-pruning-initial-error-rate",
            early,
            "java.lang.IllegalArgumentException: Must have positive error probability",
            false,
        ),
    ];
    for (case, extra, first_line, leaves_parts) in spark {
        let (outcome, output) = run(&dir, &files, "HaplotypeCallerSpark", case, extra);
        assert_eq!(outcome.status, 3, "{case}: {}", outcome.stderr);
        assert!(
            outcome.stderr.lines().any(|line| line == first_line),
            "{case}: {}",
            outcome.stderr
        );
        assert!(!output.exists(), "{case}");
        let parts = std::path::PathBuf::from(format!("{}.parts", output.display()));
        assert_eq!(parts.is_dir(), leaves_parts, "{case}");
        if leaves_parts {
            assert_eq!(
                std::fs::read_dir(&parts).expect("the parts").count(),
                0,
                "{case}"
            );
        }
    }
}
