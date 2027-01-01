//! `FlowPairHMMAlignReadsToHaplotypes` through the command line, every run of the dump against GATK
//! 4.7.0.0: both engines, both formats, and what it refuses.
//!
//! Golden from `tools/readfilter-conformance/FlowPairHMMAlignReadsToHaplotypesDump.java`. The tests
//! of gatk-tools rebuild the formats from the golden's own scores; here the port scores the reads.

use gatk_corpus as corpus;

#[test]
fn every_run_of_the_dump_is_the_references() {
    let text = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/flow_pairhmm_align_reads_to_haplotypes.txt.gz"),
    );
    let section = |prefix: &str| -> String {
        (text.lines())
            .find_map(|line| line.strip_prefix(prefix))
            .unwrap_or_else(|| panic!("the golden carries {prefix}"))
            .replace("\\t", "\t")
            .replace("\\n", "\n")
    };
    let dir = std::env::temp_dir().join(format!("gatk-cli-flow-align-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).display().to_string();
    for name in ["haplotypes", "reordered", "tied", "refused"] {
        std::fs::write(path(name), section(&format!("fasta\t{name}="))).expect("the haplotypes");
    }
    let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:9960\n\
                  @RG\tID:rg1\tPL:ULTIMA\tFO:TGCA\tSM:sm1\n";
    std::fs::write(path("empty.sam"), header).expect("no reads");
    std::fs::write(
        path("reads.sam"),
        header.to_string() + &section("sam\treads="),
    )
    .expect("the reads");

    let concise = "--concise-output-format true --ref-haplotype hap_ref";
    let runs = [
        ("expanded", "haplotypes", ""),
        ("expanded-ref", "haplotypes", "--ref-haplotype hap_ref"),
        ("concise-ref", "haplotypes", concise),
        (
            "concise-no-ref",
            "haplotypes",
            "--concise-output-format true",
        ),
        (
            "concise-unknown-ref",
            "haplotypes",
            "--concise-output-format true --ref-haplotype nothere",
        ),
        ("hmm-expanded", "haplotypes", "-E FlowBasedHMM"),
        (
            "hmm-concise",
            "haplotypes",
            &format!("-E FlowBasedHMM {concise}"),
        ),
        ("concise-ref-last", "reordered", concise),
        ("expanded-ref-last", "reordered", ""),
        ("concise-tied", "tied", concise),
        ("expanded-tied", "tied", ""),
        (
            "hmm-no-pcr-model",
            "haplotypes",
            "-E FlowBasedHMM --pcr-indel-model NONE --pair-hmm-gap-continuation-penalty 5 \
             --flow-hmm-engine-flat-insertion-penatly 30 --flow-hmm-engine-flat-deletion-penatly 35",
        ),
        (
            "hmm-hostile",
            "haplotypes",
            "-E FlowBasedHMM --pcr-indel-model HOSTILE --flow-hmm-engine-min-indel-adjust 20",
        ),
        ("hmm-no-reads", "haplotypes", "-E FlowBasedHMM"),
    ];
    let run = |label: &str, fasta: &str, extra: &str| {
        let reads = if label == "hmm-no-reads" {
            "empty.sam"
        } else {
            "reads.sam"
        };
        let line = format!(
            "FlowPairHMMAlignReadsToHaplotypes -I {} -H {} -O {} {extra}",
            path(reads),
            path(fasta),
            path("out.tsv")
        );
        gatk_cli::run(&(line.split_whitespace().map(str::to_string)).collect::<Vec<_>>())
    };
    for (label, fasta, extra) in runs {
        let ran = run(label, fasta, extra);
        assert_eq!(ran.status, 0, "{label}: {}", ran.stderr);
        let written = std::fs::read_to_string(path("out.tsv")).expect("the matrix");
        assert_eq!(written, section(&format!("out\t{label}=")), "{label}");
    }
    for (label, fasta, extra) in [
        ("unknown-engine", "haplotypes", "-E PairHMM"),
        (
            "hmm-cycle",
            "haplotypes",
            "-E FlowBasedHMM --flow-order-cycle-length 8",
        ),
        ("refused-haplotype", "refused", "-E PairHMM"),
    ] {
        let error = section(&format!("error\t{label}\t"));
        let (class, message) = error.split_once(':').expect("a class and a message");
        let ran = run(label, fasta, extra);
        assert_eq!(ran.status, 3, "{label}: {}", ran.stderr);
        assert!(
            ran.stderr.contains(class) && ran.stderr.contains(message),
            "{label}: {}",
            ran.stderr
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
