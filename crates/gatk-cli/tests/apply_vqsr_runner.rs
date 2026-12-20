//! `gatk ApplyVQSR` through the runner, against what GATK 4.7.0.0 wrote for the same inputs.
//!
//! The per-record rules have their goldens in `gatk-tools`; this is the layer around them that
//! they never reach: the recal records each variant is matched with, and the two traversals.
//!
//!  * **the recal records are found by contig AND start, in file order**: chr1:100 and chr2:100
//!    carry opposite scores, and the two records at chr2:300 are taken first-in-file by a site
//!    run and allele by allele by an `-AS` run;
//!  * **a run with no `-L` streams its input and output, a run with `-L` reads them whole**, and
//!    both write the same records;
//!  * **a recal file whose contigs are not in the dictionary's order is still read right**, by the
//!    whole read the streamed one falls back to;
//!  * **a run with no `-L` holds neither file**: 200,000 records, which the whole read holds in
//!    about 400 MB, run in a small fraction of that, so a streamed path that quietly falls back
//!    to the whole read fails here rather than only on a genome;
//!  * **a refusal inside `apply` leaves the records before it written**, as the reference's writer
//!    does when the tool closes, and no partial file of the streamed attempt behind.
//!
//! Expected lines were produced by GATK 4.7.0.0's ApplyVQSR on these exact files.

const VARIANTS: &str = "##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts0
chr1\t100\t.\tA\tC\t50\t.\t.\tGT\t0/1
chr2\t100\t.\tA\tC\t50\t.\t.\tGT\t0/1
chr2\t300\t.\tA\tC,G\t50\t.\t.\tGT\t1/2
";

const RECAL: &str = "##fileformat=VCFv4.2
##INFO=<ID=VQSLOD,Number=1,Type=Float,Description=\"the score\">
##INFO=<ID=culprit,Number=1,Type=String,Description=\"the worst annotation\">
##contig=<ID=chr1,length=1000>
##contig=<ID=chr2,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tC\t.\t.\tVQSLOD=5.0000;culprit=QD
chr2\t100\t.\tA\tC\t.\t.\tVQSLOD=-5.0000;culprit=FS
chr2\t300\t.\tA\tC\t.\t.\tVQSLOD=1.0000;culprit=MQ
chr2\t300\t.\tA\tG\t.\t.\tVQSLOD=-1.0000;culprit=SOR
";

const SITE: [&str; 3] = [
    "chr1\t100\t.\tA\tC\t50\tPASS\tVQSLOD=5.00;culprit=QD\tGT\t0/1",
    "chr2\t100\t.\tA\tC\t50\tLOW_VQSLOD\tVQSLOD=-5.000e+00;culprit=FS\tGT\t0/1",
    "chr2\t300\t.\tA\tC,G\t50\tPASS\tVQSLOD=1.00;culprit=MQ\tGT\t1/2",
];

/// A directory of this test's own, named after the case.
fn scratch(case: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-apply-vqsr-{case}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// `text` written into `dir` with the `.idx` `IndexFeatureFile` would put beside it.
fn fixture(dir: &std::path::Path, name: &str, text: &str) -> String {
    let path = dir.join(name).to_string_lossy().to_string();
    std::fs::write(&path, text).expect("the fixture");
    let index = gatk_tools::index_feature_file::build(
        text,
        &gatk_tools::index_feature_file::Source::new(&path),
        &path,
    )
    .expect("the index");
    std::fs::write(gatk_tools::index_feature_file::default_output(&path), index)
        .expect("the index beside it");
    path
}

/// The run's records, its status and stderr.
fn apply(case: &str, variants: &str, recal: &str, extra: &[&str]) -> (Vec<String>, i32, String) {
    let dir = scratch(case);
    let variants = fixture(&dir, "variants.vcf", variants);
    let recal = fixture(&dir, "recal.vcf", recal);
    let output = dir.join("out.vcf").to_string_lossy().to_string();
    let mut argv: Vec<String> = [
        "ApplyVQSR",
        "-V",
        &variants,
        "--recal-file",
        &recal,
        "--lod-score-cutoff",
        "0.0",
        "-mode",
        "SNP",
        "-O",
        &output,
        "--add-output-vcf-command-line",
        "false",
    ]
    .iter()
    .map(|arg| (*arg).to_string())
    .collect();
    argv.extend(extra.iter().map(|arg| (*arg).to_string()));
    let run = gatk_cli::run(&argv);
    let leftovers: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .filter_map(|entry| entry.ok())
        .filter(|entry| entry.file_name().to_string_lossy().contains(".partial-"))
        .collect();
    assert!(
        leftovers.is_empty(),
        "{case}: no partial file is left behind"
    );
    let records = std::fs::read_to_string(&output)
        .unwrap_or_default()
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect();
    let _ = std::fs::remove_dir_all(&dir);
    (records, run.status, run.stderr)
}

#[test]
fn each_variant_meets_the_recal_records_at_its_own_contig_and_start() {
    let (records, status, stderr) = apply("site", VARIANTS, RECAL, &[]);
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(records, SITE);
}

#[test]
fn a_run_with_intervals_reads_whole_and_writes_the_same_records() {
    let (records, status, stderr) =
        apply("intervals", VARIANTS, RECAL, &["-L", "chr1", "-L", "chr2"]);
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(records, SITE);
}

#[test]
fn allele_specific_runs_take_every_recal_record_at_the_start_in_file_order() {
    let (records, status, stderr) = apply("allele-specific", VARIANTS, RECAL, &["-AS"]);
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(
        records,
        [
            "chr1\t100\t.\tA\tC\t50\tPASS\tAS_FilterStatus=PASS;AS_VQSLOD=5.0000;AS_culprit=QD\tGT\t0/1",
            "chr2\t100\t.\tA\tC\t50\tLOW_VQSLOD\tAS_FilterStatus=LOW_VQSLOD;AS_VQSLOD=-5.0000;AS_culprit=FS\tGT\t0/1",
            "chr2\t300\t.\tA\tC,G\t50\tPASS\tAS_FilterStatus=PASS,LOW_VQSLOD;AS_VQSLOD=1.0000,-1.0000;AS_culprit=MQ,SOR\tGT\t1/2",
        ]
    );
}

#[test]
fn a_refusal_inside_apply_keeps_the_records_before_it() {
    let orphan = format!("{VARIANTS}chr2\t400\t.\tA\tT\t50\t.\t.\tGT\t0/1\n");
    let (records, status, stderr) = apply("orphan", &orphan, RECAL, &[]);
    assert_ne!(status, 0);
    assert!(
        stderr.contains("Exception thrown at chr2:400 [VC "),
        "the walker's wrapping names the record: {stderr}"
    );
    assert_eq!(records, SITE);
}

#[test]
fn a_recal_file_in_another_contig_order_falls_back_to_the_whole_read() {
    let (header, records): (Vec<&str>, Vec<&str>) =
        RECAL.lines().partition(|line| line.starts_with('#'));
    let (chr1, chr2): (Vec<&str>, Vec<&str>) = records
        .into_iter()
        .partition(|line| line.starts_with("chr1\t"));
    let swapped: String = [header, chr2, chr1]
        .concat()
        .iter()
        .map(|line| format!("{line}\n"))
        .collect();
    let (records, status, stderr) = apply("swapped", VARIANTS, &swapped, &[]);
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(records, SITE);
}

/// The largest resident set of any child this process waited for, in bytes.
fn children_peak_rss() -> u64 {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::zeroed();
    // SAFETY: `getrusage` fills the struct it is given and reads nothing else.
    let usage = unsafe {
        assert_eq!(
            libc::getrusage(libc::RUSAGE_CHILDREN, usage.as_mut_ptr()),
            0
        );
        usage.assume_init()
    };
    let peak = usage.ru_maxrss as u64;
    // Bytes on macOS, KiB on Linux.
    if cfg!(target_os = "macos") {
        peak
    } else {
        peak * 1024
    }
}

#[test]
fn a_run_with_no_intervals_holds_neither_file() {
    const RECORDS: usize = 200_000;
    let dir = scratch("bounded");
    let header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000000>\n";
    let mut variants = format!("{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    let mut recal = format!(
        "{header}##INFO=<ID=VQSLOD,Number=1,Type=Float,Description=\"s\">\n\
         ##INFO=<ID=culprit,Number=1,Type=String,Description=\"c\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    );
    for index in 0..RECORDS {
        let position = 1_000 + 10 * index;
        variants.push_str(&format!("chr1\t{position}\t.\tA\tC\t50\t.\t.\n"));
        recal.push_str(&format!(
            "chr1\t{position}\t.\tA\tC\t.\t.\tVQSLOD={}.25;culprit=QD\n",
            index % 7
        ));
    }
    let variants_path = dir.join("variants.vcf");
    std::fs::write(&variants_path, &variants).expect("the variants");
    let recal = fixture(&dir, "recal.vcf", &recal);
    let output = dir.join("out.vcf");
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(["ApplyVQSR", "-V"])
        .arg(&variants_path)
        .args(["--recal-file", &recal, "--lod-score-cutoff", "0.0", "-O"])
        .arg(&output)
        .output()
        .expect("the tool runs");
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let written = std::fs::read_to_string(&output).expect("the output");
    assert_eq!(
        written
            .lines()
            .filter(|line| !line.starts_with('#'))
            .count(),
        RECORDS
    );
    let peak = children_peak_rss();
    let _ = std::fs::remove_dir_all(&dir);
    assert!(
        peak < 100 << 20,
        "peak RSS {} MiB: the run held a file whole",
        peak >> 20
    );
}
