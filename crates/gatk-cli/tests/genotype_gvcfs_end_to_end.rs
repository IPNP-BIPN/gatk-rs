//! Conformance for `GenotypeGVCFs` against GATK 4.6.2.0, every run of the dump replayed through the
//! command line and compared as the records the reference wrote.
//!
//! Golden from `tools/readfilter-conformance/GenotypeGVCFsDump.java`, which writes one GVCF (a
//! reference block, a het, a hom-var, a reference-best site, a marginal one and a triallelic one)
//! and runs the tool six times in ONE JVM. The golden keeps each output from its `#CHROM` line on.
//!
//! # Why the runs are replayed in order, in one process
//!
//! Every `QD` in the golden is above 35 before the reference replaces it with a Gaussian draw from
//! `Utils.getRandomGenerator()`, which is seeded once per JVM and never reset between the six runs.
//! The port's generator is likewise one per process, so the runs here go in the dump's order and
//! this file holds the only test that drives the tool: a second test in the same binary could run
//! first and move the stream.
//!
//! # What this suite is for
//!
//!  * **a reference block never written, and `<NON_REF>` removed from every site that is**;
//!  * **a site whose best genotype is the reference dropped, and written by `-all-sites`**;
//!  * **the calling threshold deciding `LowQual`, not emission**;
//!  * **an alternate no sample carries dropped, with the likelihoods re-indexed around it**;
//!  * **`AC`, `AN`, `AF`, `ExcessHet` and `QD` computed from the called genotypes**;
//!  * **and `--sample-ploidy` changing nothing when the likelihoods are diploid.**

use gatk_corpus as corpus;

/// `GenotypeGVCFsDump.CONTIG_LENGTH`.
const CONTIG_LENGTH: usize = 199_980;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/genotype_gvcfs.txt.gz"),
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

fn scratch() -> std::path::PathBuf {
    let dir = std::env::temp_dir().join("gatk-cli-genotype-gvcfs");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// `writeReference`: `ACGT` repeated in lines of sixty, with its index and dictionary.
fn write_reference(dir: &std::path::Path) -> String {
    let mut fasta = String::from(">chr1\n");
    for _ in 0..CONTIG_LENGTH / 60 {
        fasta.push_str(&"ACGT".repeat(15));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(
        dir.join("reference.fasta.fai"),
        format!("chr1\t{CONTIG_LENGTH}\t6\t60\t61\n"),
    )
    .expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{CONTIG_LENGTH}\n"),
    )
    .expect("the dictionary");
    dir.join("reference.fasta").to_string_lossy().to_string()
}

#[test]
fn every_run_matches_the_golden_in_the_dumps_order() {
    let text = golden();
    let dir = scratch();
    let reference = write_reference(&dir);
    let input = dir.join("input.g.vcf");
    std::fs::write(&input, section(&text, "vcf", "input")).expect("the input");
    // The dump indexes it: `--include-non-variant-sites` reads its input by interval.
    let index = [
        "IndexFeatureFile".to_string(),
        "-I".to_string(),
        input.to_string_lossy().to_string(),
    ];
    assert_eq!(gatk_cli::run(&index).status, 0, "the input's index");
    let runs: [(&str, &[&str]); 6] = [
        ("default", &[]),
        ("all-sites", &["--include-non-variant-sites", "true"]),
        (
            "call-threshold-2",
            &["--standard-min-confidence-threshold-for-calling", "2"],
        ),
        (
            "call-threshold-50",
            &["--standard-min-confidence-threshold-for-calling", "50"],
        ),
        (
            "keep-combined",
            &["--keep-combined-raw-annotations", "true"],
        ),
        ("ploidy-one", &["--sample-ploidy", "1"]),
    ];
    for (case, extra) in runs {
        let outcome = genotype(&dir, &input, &reference, case, extra);
        assert_eq!(outcome, Ok(section(&text, "out", case)), "{case}");
    }

    // `-A` with no reads, over a trio.
    let trio = dir.join("trio.g.vcf");
    std::fs::write(&trio, section(&text, "vcf", "trio")).expect("the trio");
    std::fs::write(dir.join("trio.ped"), section(&text, "ped", "trio")).expect("the pedigree");
    let index = ["IndexFeatureFile", "-I", &trio.to_string_lossy()].map(String::from);
    assert_eq!(gatk_cli::run(&index).status, 0, "the trio's index");
    let mut annotated = 0;
    for line in text.lines() {
        let Some((case, extra)) = line
            .strip_prefix("args\t")
            .and_then(|run| run.split_once('='))
        else {
            continue;
        };
        let extra = extra.replace("<dir>", &dir.to_string_lossy());
        let extra: Vec<&str> = extra.split(' ').collect();
        let outcome = genotype(&dir, &trio, &reference, case, &extra);
        let refused = (text.lines()).find_map(|l| l.strip_prefix(&format!("error\t{case}\t")));
        match (outcome, refused) {
            (Err(said), Some(refused)) => {
                let (class, message) = refused.split_once(':').expect("a class and a message");
                let expected = format!("{class}: {message}");
                assert!(said.contains(&expected), "{case}: {said}, not {expected}");
            }
            (outcome, _) => assert_eq!(outcome, Ok(section(&text, "out", case)), "{case}"),
        }
        annotated += 1;
    }
    assert_eq!(annotated, 9);

    // After the golden's runs, so that the generator's stream has moved for none of them: the
    // positions alone are compared, since `QD` is drawn again by each run.
    let bed = dir.join("forced.bed").to_string_lossy().to_string();
    std::fs::write(&bed, "chr1\t999\t1003\nchr1\t1299\t1301\n").expect("the intervals");
    let positions = |forced: &[&str]| -> Vec<String> {
        let forced = forced.iter().flat_map(|i| ["--force-output-intervals", i]);
        genotype(
            &dir,
            &input,
            &reference,
            "forced",
            &forced.collect::<Vec<_>>(),
        )
        .expect("the calls")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').take(5).collect::<Vec<_>>().join(" "))
        .collect()
    };
    let from_file = positions(&[&bed]);
    assert_eq!(from_file, positions(&["chr1:1000-1003", "chr1:1300-1301"]));
    assert!(from_file.len() > positions(&[]).len(), "{from_file:?}");
}

/// One run's records and column line, or what it said when it failed.
fn genotype(
    dir: &std::path::Path,
    input: &std::path::Path,
    reference: &str,
    case: &str,
    extra: &[&str],
) -> Result<String, String> {
    let output = dir.join(format!("out-{case}.vcf"));
    let (input, out) = (input.to_string_lossy(), output.to_string_lossy());
    let args = ["GenotypeGVCFs", "-V", &input, "-O", &out, "-R", reference];
    let args: Vec<String> = (args.iter().chain(extra))
        .map(|arg| arg.to_string())
        .collect();
    let outcome = gatk_cli::run(&args);
    if outcome.status != 0 {
        return Err(outcome.stderr);
    }
    let written = std::fs::read_to_string(&output).expect("the output");
    Ok(written
        .lines()
        .filter(|line| !line.starts_with("##") && !line.is_empty())
        .map(|line| format!("{line}\n"))
        .collect())
}
