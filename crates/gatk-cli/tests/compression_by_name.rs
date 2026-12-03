//! A compressed input is opened as GATK 4.7.0.0 opens it: by its NAME where GATK and htsjdk decide
//! by the name, and by its bytes only where they sniff.
//!
//! Tribble's reader inflates a file whose name ends in one of `IOUtil.BLOCK_COMPRESSED_EXTENSIONS`
//! and reads any other as it is, whatever its bytes; a `.tbi` beside the name makes it the tabix
//! reader, which reads BGZF only. `FeatureDataSource` then refuses a block compressed name with no
//! index. `BucketUtils.openFile`, which reads a recalibration table, gunzips by the name too.
//!
//! Every expected line and status below is the oracle's (`gatk-rs-oracle-arm64:4.7.0.0`, run on
//! the same bytes under the same names), with the paths as this suite writes them.

use gatk_tools::main_entry::{exit_status, Failure};
use std::path::{Path, PathBuf};

const VCF: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n\
                   #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                   chr1\t10\t.\tA\tC\t.\t.\t.\nchr1\t20\t.\tG\tT\t.\t.\t.\n";

const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
const MALFORMED: &str = "htsjdk.tribble.TribbleException$MalformedFeatureFile";
const NO_CHROM: &str = "Your input file has a malformed header: We never saw the required CHROM \
                        header line (starting with one #) for the input VCF file";

/// `#:GATKReport.v1.1:0\n` gzipped, and BGZF in a stored block: the oracle's own two files.
const TINY_GZIP: [u8; 40] = [
    0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x53, 0xb6, 0x72, 0x77, 0x0c, 0xf1,
    0x0e, 0x4a, 0x2d, 0xc8, 0x2f, 0x2a, 0xd1, 0x2b, 0x33, 0xd4, 0x33, 0xb4, 0x32, 0xe0, 0x02, 0x00,
    0x89, 0xef, 0x30, 0x9a, 0x14, 0x00, 0x00, 0x00,
];
const TINY_BGZF: [u8; 79] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x32, 0x00, 0x01, 0x14, 0x00, 0xeb, 0xff, 0x23, 0x3a, 0x47, 0x41, 0x54, 0x4b, 0x52, 0x65, 0x70,
    0x6f, 0x72, 0x74, 0x2e, 0x76, 0x31, 0x2e, 0x31, 0x3a, 0x30, 0x0a, 0x89, 0xef, 0x30, 0x9a, 0x14,
    0x00, 0x00, 0x00, 0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42,
    0x43, 0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];
/// The oracle's refusals of the two, each a report version line read from the raw bytes.
const TINY_GZIP_REFUSED: &str = "A USER ERROR has occurred: Bad input: The GATK report has an \
    unknown/unsupported version in the header: \x1f\u{fffd}\x08\x00\x00\x00\x00\x00\x00\u{fffd}S\
    \u{fffd}rw\x0c\u{fffd}\x0eJ-\u{fffd}/*\u{fffd}+3\u{fffd}3\u{fffd}2\u{fffd}\x02\x00\u{fffd}\
    \u{fffd}0\u{fffd}\x14\x00\x00\x00";
const TINY_BGZF_REFUSED: &str = "A USER ERROR has occurred: Bad input: The GATK report has an \
    unknown/unsupported version in the header: \x1f\u{fffd}\x08\x04\x00\x00\x00\x00\x00\u{fffd}\
    \x06\x00BC\x02\x002\x00\x01\x14\x00\u{fffd}\u{fffd}#:GATKReport.v1.1:0";

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir()
        .join("gatk-cli-compression-by-name")
        .join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

fn bgzf(text: &[u8]) -> Vec<u8> {
    let mut writer = htsjdk_bgzf::BgzfWriter::new(Vec::new());
    std::io::Write::write_all(&mut writer, text).expect("the text");
    writer.into_inner().expect("the BGZF stream")
}

fn gzip(text: &[u8]) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut encoder, text).expect("the text");
    encoder.finish().expect("the gzip stream")
}

/// `bytes` written as `name` in `dir`, by its path as a string.
fn put(dir: &Path, name: &str, bytes: &[u8]) -> String {
    std::fs::write(dir.join(name), bytes).expect("the file");
    dir.join(name).to_string_lossy().to_string()
}

fn run(args: &[&str]) -> gatk_cli::Outcome {
    let argv: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
    gatk_cli::run(&argv)
}

/// The run ended with `status` and printed `line` as one of its lines.
fn refused(outcome: &gatk_cli::Outcome, failure: Failure, line: &str) {
    assert_eq!(outcome.status, exit_status(failure), "{}", outcome.stderr);
    assert!(
        outcome.stderr.lines().any(|printed| printed == line),
        "expected {line:?} in\n{}",
        outcome.stderr
    );
}

fn user(message: &str) -> String {
    format!("A USER ERROR has occurred: {message}")
}

fn not_initialized(path: &str) -> String {
    format!("{GATK_EXCEPTION}: Error initializing feature reader for path {path}")
}

fn missing_index(feature_input: &str) -> String {
    user(&format!(
        "An index is required but was not found for file {feature_input}. Support for unindexed \
         block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the \
         input."
    ))
}

fn malformed(path: &str, cause: &str) -> String {
    format!(
        "{MALFORMED}: Unable to parse header with error: {cause}, for input source: file://{path}"
    )
}

/// The `.tbi` `IndexFeatureFile` writes for `bytes` as a BGZF `.vcf.gz`, copied beside `path`.
fn tabix_beside(dir: &Path, path: &str, text: &[u8]) {
    let source = put(dir, "for-index.vcf.gz", &bgzf(text));
    let index = run(&["IndexFeatureFile", "-I", &source]);
    assert_eq!(index.status, 0, "{}", index.stderr);
    std::fs::copy(format!("{source}.tbi"), format!("{path}.tbi")).expect("the index");
}

fn last_line(text: &str) -> &str {
    text.lines().rfind(|line| !line.is_empty()).unwrap_or("")
}

#[test]
fn a_driving_variant_file_is_read_by_its_name() {
    let dir = scratch("driving");
    let count = |path: &str| run(&["CountVariants", "-V", path]);
    // Compressed bytes under a plain name are read as they are, and are no VCF header (cv_bgzf_abs,
    // cv_gzip_abs); plain text under a compressed name is no gzip stream (cv_plaingz_abs).
    for (name, bytes) in [
        ("bgzf.vcf", bgzf(VCF.as_bytes())),
        ("gzip.vcf", gzip(VCF.as_bytes())),
        ("plain.vcf.gz", VCF.as_bytes().to_vec()),
    ] {
        let path = put(&dir, name, &bytes);
        refused(&count(&path), Failure::Other, &not_initialized(&path));
    }
    // A `.tbi` makes it the tabix reader, which reads BGZF and no other gzip (cv_gz_tbi).
    let path = put(&dir, "gzip_tbi.vcf.gz", &gzip(VCF.as_bytes()));
    tabix_beside(&dir, &path, VCF.as_bytes());
    refused(&count(&path), Failure::Other, &not_initialized(&path));
    // A `.idx` beside a BGZF `.vcf` is no reason to inflate it (cv_bgzf_idx).
    let plain = put(&dir, "plain.vcf", VCF.as_bytes());
    let index = run(&["IndexFeatureFile", "-I", &plain]);
    assert_eq!(index.status, 0, "{}", index.stderr);
    let path = put(&dir, "bgzf_idx.vcf", &bgzf(VCF.as_bytes()));
    std::fs::copy(format!("{plain}.idx"), format!("{path}.idx")).expect("the index");
    refused(&count(&path), Failure::Other, &not_initialized(&path));
    // An unindexed block compressed name, in any case, is refused once its header is read
    // (cv_sites, cv_upper).
    for name in ["sites.vcf.gz", "UP.VCF.GZ"] {
        let path = put(&dir, name, &bgzf(VCF.as_bytes()));
        refused(
            &count(&path),
            Failure::User,
            &missing_index(&format!("drivingVariantFile:{path}")),
        );
    }
    // Indexed, it is read: by tabix (cv_ok), or plain gzip by the Tribble reader its `.idx` keeps
    // (cv_idx_gz).
    let path = put(&dir, "ok.vcf.gz", &bgzf(VCF.as_bytes()));
    tabix_beside(&dir, &path, VCF.as_bytes());
    let counted = count(&path);
    assert_eq!(counted.status, 0, "{}", counted.stderr);
    assert_eq!(last_line(&counted.stdout), "2");
    let path = put(&dir, "idx.vcf.gz", &gzip(VCF.as_bytes()));
    std::fs::copy(format!("{plain}.idx"), format!("{path}.idx")).expect("the index");
    let counted = count(&path);
    assert_eq!(counted.status, 0, "{}", counted.stderr);
    assert_eq!(last_line(&counted.stdout), "2");
}

/// The recalibration report the gather golden's first shard is.
fn shard() -> String {
    let golden = gatk_corpus::read_golden(
        &Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/gather_bqsr_reports.txt.gz"),
    );
    golden
        .lines()
        .find_map(|line| line.strip_prefix("shard\tfirst="))
        .expect("the golden carries its first shard")
        .replace("\\t", "\t")
        .replace("\\n", "\n")
}

#[test]
fn a_recalibration_table_is_opened_by_its_name() {
    let dir = scratch("recal");
    let out = dir.join("gathered.table").to_string_lossy().to_string();
    let csv = dir.join("covariates.csv").to_string_lossy().to_string();
    let gather = |path: &str| run(&["GatherBQSRReports", "-I", path, "-O", &out]);
    let analyze = |path: &str| run(&["AnalyzeCovariates", "-bqsr", path, "-csv", &csv]);
    // Compressed bytes under a plain name are the report's first line (gb_tiny_gzip, gb_tiny_bgzf).
    for (name, bytes, line) in [
        ("tiny_gzip.table", &TINY_GZIP[..], TINY_GZIP_REFUSED),
        ("tiny_bgzf.table", &TINY_BGZF[..], TINY_BGZF_REFUSED),
    ] {
        let path = put(&dir, name, bytes);
        refused(&gather(&path), Failure::User, line);
        refused(&analyze(&path), Failure::User, line);
    }
    // Plain text, or nothing, under a compressed name is `openFile`'s refusal (gb_plain_gz,
    // ac_plain_gz, gb_empty_gz).
    let table = shard();
    for (name, bytes, why) in [
        ("plain.table.gz", table.as_bytes(), "Not in GZIP format"),
        ("empty.table.gz", &b""[..], "java.io.EOFException"),
    ] {
        let path = put(&dir, name, bytes);
        let line = user(&format!(
            "Couldn't read file. Error was: {path} with exception: {why}"
        ));
        refused(&gather(&path), Failure::User, &line);
        refused(&analyze(&path), Failure::User, &line);
    }
    // Gzip or BGZF under a compressed name is the plain table (gb_gzip_gz, gb_bgzf_gz).
    let plain = put(&dir, "plain.table", table.as_bytes());
    let gathered = |path: &str| {
        let outcome = gather(path);
        assert_eq!(outcome.status, 0, "{}", outcome.stderr);
        std::fs::read_to_string(&out).expect("the gathered table")
    };
    let expected = gathered(&plain);
    for (name, bytes) in [
        ("gzip.table.gz", gzip(table.as_bytes())),
        ("bgzf.table.gz", bgzf(table.as_bytes())),
    ] {
        assert_eq!(gathered(&put(&dir, name, &bytes)), expected, "{name}");
    }
}

#[test]
fn picard_reads_a_vcf_by_its_name() {
    let dir = scratch("picard");
    let other = put(&dir, "b.vcf", VCF.as_bytes());
    let out = dir.join("merged.vcf").to_string_lossy().to_string();
    let merge = |path: &str| run(&["MergeVcfs", "-I", path, "-I", &other, "-O", &out]);
    // mv_bgzf, mv_plain_gz, mv_gziptbi_gz.
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    refused(&merge(&path), Failure::Other, &malformed(&path, NO_CHROM));
    let path = put(&dir, "plain.vcf.gz", VCF.as_bytes());
    refused(
        &merge(&path),
        Failure::Other,
        &malformed(&path, "Not in GZIP format"),
    );
    let path = put(&dir, "gzip_tbi.vcf.gz", &gzip(VCF.as_bytes()));
    tabix_beside(&dir, &path, VCF.as_bytes());
    refused(
        &merge(&path),
        Failure::Other,
        &malformed(&path, &format!("Premature end of file: {path}")),
    );
    // Plain gzip under a compressed name with no index is read (mv_gzip_gz).
    let path = put(&dir, "gzip.vcf.gz", &gzip(VCF.as_bytes()));
    let merged = merge(&path);
    assert_eq!(merged.status, 0, "{}", merged.stderr);
}

#[test]
fn an_interval_file_is_read_by_its_name() {
    let dir = scratch("intervals");
    let variants = put(&dir, "variants.vcf", VCF.as_bytes());
    let count = |intervals: &str| run(&["CountVariants", "-V", &variants, "-L", intervals]);
    let bed = b"chr1\t0\t1000\n";
    // L_plain_bedgz, L_bgzf_vcf: the reader the name picks cannot read the header.
    let path = put(&dir, "plain.bed.gz", bed);
    refused(&count(&path), Failure::Other, &not_initialized(&path));
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    refused(&count(&path), Failure::Other, &not_initialized(&path));
    // L_gzip_bedgz: read, then refused for its missing index.
    let path = put(&dir, "gzip.bed.gz", &gzip(bed));
    refused(
        &count(&path),
        Failure::User,
        &missing_index(&format!("{path}:{path}")),
    );
}

#[test]
fn gather_vcfs_cloud_reads_each_shard_by_its_name() {
    let dir = scratch("gather-vcfs-cloud");
    let out = dir.join("gathered.vcf").to_string_lossy().to_string();
    let gather = |path: &str| run(&["GatherVcfsCloud", "-I", path, "-O", &out]);
    // gvc_bgzf_named, gvc_plain_gz.
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    refused(&gather(&path), Failure::Other, &malformed(&path, NO_CHROM));
    let path = put(&dir, "plain.vcf.gz", VCF.as_bytes());
    refused(
        &gather(&path),
        Failure::Other,
        &malformed(&path, "Not in GZIP format"),
    );
    // gvc_gzip_gz.
    let path = put(&dir, "gzip.vcf.gz", &gzip(VCF.as_bytes()));
    let gathered = gather(&path);
    assert_eq!(gathered.status, 0, "{}", gathered.stderr);
}

#[test]
fn concordance_opens_its_truth_by_its_name() {
    let dir = scratch("concordance");
    let eval = put(&dir, "eval.vcf", VCF.as_bytes());
    let summary = dir.join("summary.tsv").to_string_lossy().to_string();
    let concordance = |truth: &str| {
        run(&[
            "Concordance",
            "--truth",
            truth,
            "--evaluation",
            &eval,
            "--summary",
            &summary,
        ])
    };
    // conc_bgzf_named.
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    refused(&concordance(&path), Failure::Other, &not_initialized(&path));
    // conc_plain_gz: `BucketUtils.fileExists` opens a compressed name as gzip and fails to.
    let path = put(&dir, "plain.vcf.gz", VCF.as_bytes());
    refused(
        &concordance(&path),
        Failure::Other,
        &format!(
            "java.lang.IllegalArgumentException: Truth variants file {path} does not exist or is \
             not readable."
        ),
    );
    // conc_gzip_gz.
    let path = put(&dir, "gzip.vcf.gz", &gzip(VCF.as_bytes()));
    refused(
        &concordance(&path),
        Failure::User,
        &missing_index(&format!("truth:{path}")),
    );
}

#[test]
fn evaluate_info_field_concordance_opens_its_truth_as_concordance_does() {
    let dir = scratch("evaluate-info-field-concordance");
    let eval = put(&dir, "eval.vcf", VCF.as_bytes());
    let summary = dir.join("summary.txt").to_string_lossy().to_string();
    let concordance = |truth: &str| {
        run(&[
            "EvaluateInfoFieldConcordance",
            "--truth",
            truth,
            "--evaluation",
            &eval,
            "--summary",
            &summary,
            "--eval-info-key",
            "DP",
            "--truth-info-key",
            "DP",
        ])
    };
    // mi_eifc, mi_eifc_plain, mi_eifc_bgzf.
    let path = put(&dir, "gzip.vcf.gz", &gzip(VCF.as_bytes()));
    refused(
        &concordance(&path),
        Failure::User,
        &missing_index(&format!("truth:{path}")),
    );
    let path = put(&dir, "plain.vcf.gz", VCF.as_bytes());
    refused(
        &concordance(&path),
        Failure::Other,
        &format!(
            "java.lang.IllegalArgumentException: Truth variants file {path} does not exist or is \
             not readable."
        ),
    );
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    refused(&concordance(&path), Failure::Other, &not_initialized(&path));
}

/// `FeatureManager` opens every `FeatureInput` argument at startup, whatever the tool does with
/// it, so an unindexed block compressed one is refused by its `FeatureInput` name: the tag and the
/// path, or the path alone.
#[test]
fn every_feature_input_is_opened_at_startup() {
    let dir = scratch("feature-inputs");
    let variants = put(&dir, "variants.vcf", VCF.as_bytes());
    let resource = put(&dir, "resource.vcf.gz", &gzip(VCF.as_bytes()));
    let out = |name: &str| dir.join(name).to_string_lossy().to_string();
    // mi_cgp.
    let posteriors = run(&[
        "CalculateGenotypePosteriors",
        "-V",
        &variants,
        "--supporting-callsets",
        &resource,
        "-O",
        &out("posteriors.vcf"),
    ]);
    refused(&posteriors, Failure::User, &missing_index(&resource));
    // mi_fvt.
    let tranches = run(&[
        "FilterVariantTranches",
        "-V",
        &variants,
        "--resource",
        &resource,
        "--info-key",
        "CNN_1D",
        "-O",
        &out("filtered.vcf"),
    ]);
    refused(&tranches, Failure::User, &missing_index(&resource));
    // mi_vr_res.
    let recalibrated = run(&[
        "VariantRecalibrator",
        "-V",
        &variants,
        "--resource:truth,known=false,training=true,truth=true,prior=12",
        &resource,
        "-an",
        "DP",
        "-mode",
        "SNP",
        "-O",
        &out("x.recal"),
        "--tranches-file",
        &out("x.tranches"),
    ]);
    refused(
        &recalibrated,
        Failure::User,
        &missing_index(&format!("truth:{resource}")),
    );
}

/// A `.tbi` beside a block compressed name in upper case makes it queryable by `-L`, as it makes
/// it tabix (cv_up_tbi_L).
#[test]
fn an_upper_case_block_compressed_name_with_its_tabix_index_is_queried() {
    let dir = scratch("upper-case-tabix");
    let path = put(&dir, "IFF.VCF.GZ", &bgzf(VCF.as_bytes()));
    tabix_beside(&dir, &path, VCF.as_bytes());
    let counted = run(&["CountVariants", "-V", &path, "-L", "chr1:1-1000"]);
    assert_eq!(counted.status, 0, "{}", counted.stderr);
    assert_eq!(last_line(&counted.stdout), "2");
}

#[test]
fn index_feature_file_chooses_tabix_by_the_name() {
    let dir = scratch("index-feature-file");
    // iff_bgz, iff_upper: any block compressed extension, in any case, is a tabix index.
    for name in ["sites.vcf.bgz", "SITES.VCF.GZ"] {
        let path = put(&dir, name, &bgzf(VCF.as_bytes()));
        let indexed = run(&["IndexFeatureFile", "-I", &path]);
        assert_eq!(indexed.status, 0, "{}", indexed.stderr);
        assert_eq!(last_line(&indexed.stdout), format!("{path}.tbi"));
        assert!(Path::new(&format!("{path}.tbi")).exists(), "{name}");
    }
    // iff_bgzf: BGZF under a plain name is read as it is.
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    refused(
        &run(&["IndexFeatureFile", "-I", &path]),
        Failure::User,
        &user(&format!(
            "Error while trying to create index for {path}. Error was: \
             htsjdk.tribble.TribbleException.InvalidHeader: {NO_CHROM}"
        )),
    );
}

#[test]
fn genomicsdb_import_reads_a_vcf_by_its_name() {
    let dir = scratch("genomicsdb-import");
    let workspace = dir.join("workspace").to_string_lossy().to_string();
    // gdb_bgzf.
    let path = put(&dir, "bgzf.vcf", &bgzf(VCF.as_bytes()));
    let outcome = run(&[
        "GenomicsDBImport",
        "-V",
        &path,
        "--genomicsdb-workspace-path",
        &workspace,
        "-L",
        "chr1",
    ]);
    refused(&outcome, Failure::Other, &malformed(&path, NO_CHROM));
}

#[test]
fn count_variants_spark_fails_in_its_task_where_hadoop_and_htsjdk_disagree() {
    let dir = scratch("count-variants-spark");
    let count = |path: &str| run(&["CountVariantsSpark", "-V", path]);
    // cvs_bgzf, cvs_plain_gz: the header is read by its bytes on the driver and the records by
    // Hadoop's codec for the name in the task, which fails. The executor's message names a host.
    for name in ["bgzf.vcf", "plain.vcf.gz"] {
        let bytes = match name {
            "bgzf.vcf" => bgzf(VCF.as_bytes()),
            _ => VCF.as_bytes().to_vec(),
        };
        let outcome = count(&put(&dir, name, &bytes));
        assert_eq!(outcome.status, exit_status(Failure::Other), "{name}");
        assert!(
            outcome.stderr.lines().any(|line| line.starts_with(
                "org.apache.spark.SparkException: Job aborted due to stage failure: Task 0 in \
                 stage 0.0 failed 1 times"
            )),
            "{}",
            outcome.stderr
        );
    }
    // cvs_noidx_gz, cvs_gzip_gz: Disq wants no index, and gzip under `.gz` is Hadoop's to read.
    for (name, bytes) in [
        ("bgzf.vcf.gz", bgzf(VCF.as_bytes())),
        ("gzip.vcf.gz", gzip(VCF.as_bytes())),
    ] {
        let outcome = count(&put(&dir, name, &bytes));
        assert_eq!(outcome.status, 0, "{}", outcome.stderr);
        assert_eq!(last_line(&outcome.stdout), "2", "{name}");
    }
}
