//! An unindexed block-compressed feature input is refused, as GATK 4.7.0.0's `FeatureDataSource`
//! refuses it (gatk#4224), with the input's `FeatureInput.toString()` in the message.
//!
//! The GIAB trio run found the port accepting a bgzipped `--resource` and `-V` with no `.tbi`
//! where GATK stopped with exit 2. Covered here: a tagged `FeatureInput` argument (built by the
//! `FeatureManager`), a `MultiVariantWalker`'s untagged `-V`, a `VariantWalker`'s `-V` (always
//! named `drivingVariantFile`), and the inputs GATK still accepts: a plain `.vcf` with no index,
//! and a `.vcf.gz` with its `.tbi`.

use gatk_tools::main_entry::{self, Failure};
use std::path::{Path, PathBuf};

/// One directory per test, since the tests run at once.
fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir()
        .join("gatk-cli-unindexed-block-compressed-feature-input")
        .join(test);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

fn vcf() -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n\
         ##INFO=<ID=QD,Number=1,Type=Float,Description=\"QD\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for position in (100..2000).step_by(50) {
        text.push_str(&format!("chr1\t{position}\t.\tA\tG\t100\tPASS\tQD=10.0\n"));
    }
    text
}

/// `name` written plain, and bgzipped as `name.gz` with no index.
fn write(dir: &Path, name: &str) -> (String, String) {
    let plain = dir.join(name);
    std::fs::write(&plain, vcf()).expect("the plain VCF");
    let gz = dir.join(format!("{name}.gz"));
    let compressed = gatk_engine::bgzf::compress(
        vcf().as_bytes(),
        gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL,
    )
    .expect("compressed");
    std::fs::write(&gz, compressed).expect("the bgzipped VCF");
    let text = |path: PathBuf| path.to_string_lossy().to_string();
    (text(plain), text(gz))
}

fn run(args: &[&str]) -> gatk_cli::Outcome {
    gatk_cli::run(&args.iter().map(|arg| arg.to_string()).collect::<Vec<_>>())
}

fn refusal(display: &str) -> String {
    format!(
        "An index is required but was not found for file {display}. Support for unindexed \
         block-compressed files has been temporarily disabled. Try running IndexFeatureFile on \
         the input."
    )
}

fn assert_refused(outcome: &gatk_cli::Outcome, display: &str) {
    assert_eq!(
        outcome.status,
        main_entry::exit_status(Failure::User),
        "{}",
        outcome.stderr
    );
    assert!(
        outcome.stderr.contains("A USER ERROR has occurred: ")
            && outcome.stderr.contains(&refusal(display)),
        "{}",
        outcome.stderr
    );
}

fn variant_recalibrator(dir: &Path, variant: &str, resource: &str) -> gatk_cli::Outcome {
    let out = |name: &str| dir.join(name).to_string_lossy().to_string();
    run(&[
        "VariantRecalibrator",
        "-V",
        variant,
        "--resource:hapmap,known=false,training=true,truth=true,prior=15",
        resource,
        "-an",
        "QD",
        "-mode",
        "SNP",
        "-O",
        &out("out.recal"),
        "--tranches-file",
        &out("out.tranches"),
    ])
}

#[test]
fn a_tagged_feature_input_with_no_index_is_refused_with_its_tag() {
    let dir = scratch("tagged");
    let (calls, _) = write(&dir, "calls.vcf");
    let (_, resource) = write(&dir, "hapmap.vcf");
    let outcome = variant_recalibrator(&dir, &calls, &resource);
    assert_refused(&outcome, &format!("hapmap:{resource}"));
}

#[test]
fn a_multi_variant_walkers_untagged_variant_with_no_index_is_refused_by_its_path() {
    let dir = scratch("multi");
    let (_, calls) = write(&dir, "calls.vcf");
    let (resource, _) = write(&dir, "hapmap.vcf");
    let outcome = variant_recalibrator(&dir, &calls, &resource);
    assert_refused(&outcome, &calls);
}

#[test]
fn a_variant_walkers_variant_is_named_driving_variant_file() {
    let dir = scratch("single");
    let (plain, gz) = write(&dir, "calls.vcf");
    let output = dir.join("out.vcf").to_string_lossy().to_string();

    let refused = run(&["SelectVariants", "-V", &gz, "-O", &output]);
    assert_refused(&refused, &format!("drivingVariantFile:{gz}"));

    // A plain VCF needs no index, and a bgzipped one with its `.tbi` is read.
    let accepted = run(&["SelectVariants", "-V", &plain, "-O", &output]);
    assert_eq!(accepted.status, 0, "{}", accepted.stderr);
    let index = run(&["IndexFeatureFile", "-I", &gz]);
    assert_eq!(index.status, 0, "{}", index.stderr);
    let accepted = run(&["SelectVariants", "-V", &gz, "-O", &output]);
    assert_eq!(accepted.status, 0, "{}", accepted.stderr);
}

/// The two files of an `AbstractConcordanceWalker`, each a `FeatureInput` of its own name, and a
/// truth that is not there.
#[test]
fn a_concordance_walkers_files_are_named_truth_and_eval() {
    let dir = scratch("concordance");
    let (plain, gz) = write(&dir, "calls.vcf");
    let summary = dir.join("summary.tsv").to_string_lossy().to_string();
    let compared = |truth: &str, eval: &str| {
        let files = ["--truth", truth, "--evaluation", eval];
        run(&[&["Concordance"], &files[..], &["--summary", &summary]].concat())
    };
    assert_eq!(compared(&plain, &plain).status, 0);
    assert_refused(&compared(&gz, &plain), &format!("truth:{gz}"));
    assert_refused(&compared(&plain, &gz), &format!("eval:{gz}"));
    let absent = compared(&format!("{plain}.none"), &plain);
    assert_eq!(absent.status, 3, "{}", absent.stderr);
    let refusal = format!(
        "java.lang.IllegalArgumentException: Truth variants file {plain}.none does not exist or \
         is not readable."
    );
    assert!(absent.stderr.contains(&refusal), "{}", absent.stderr);
}
