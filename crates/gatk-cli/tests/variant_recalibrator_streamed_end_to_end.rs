//! `VariantRecalibrator` with its driving variants streamed, against the same run read whole.
//!
//! A run with no `-L` reads the driving VCF as the traversal needs it, and its resources and
//! aggregate inputs only at the driving sites. The sites of a streamed input are not in memory
//! before the traversal, so they come from a first pass over its lines; when they did not, every
//! resource kept nothing and the run refused ("Values for QD annotation not detected for ANY
//! training variant"), and an aggregate input added nothing. `-L` over the whole contig takes the path that reads every input whole,
//! which must train the same model and write the same files.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const CONTIG_LENGTH: i64 = 100_000;
const VARIANTS: i64 = 3_000;

/// xorshift, so the data are the same on every run with no dependency.
struct Stream(u64);

impl Stream {
    fn uniform(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Roughly normal: the sum of four uniforms, centred and scaled.
    fn normal(&mut self, mean: f64, sd: f64) -> f64 {
        let sum: f64 = (0..4).map(|_| self.uniform()).sum();
        mean + sd * (sum - 2.0) * 1.732
    }
}

fn header(info: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length={CONTIG_LENGTH}>\n{info}\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
}

fn position(index: i64) -> i64 {
    1_001 + 7 * index
}

/// A good variant three times in four, a transition with a high QD and MQ; a bad one otherwise.
fn calls() -> String {
    let info = "##INFO=<ID=QD,Number=1,Type=Float,Description=\"QD\">\n\
                ##INFO=<ID=MQ,Number=1,Type=Float,Description=\"MQ\">\n\
                ##INFO=<ID=FS,Number=1,Type=Float,Description=\"FS\">\n";
    let mut text = header(info);
    let mut stream = Stream(0x9e37_79b9_7f4a_7c15);
    for index in 0..VARIANTS {
        let good = index % 4 != 0;
        let (reference, alternate) = if good || index % 8 == 0 {
            ("A", "G")
        } else {
            ("A", "C")
        };
        let (qd, mq, fs) = if good {
            (
                stream.normal(20.0, 4.0),
                stream.normal(60.0, 1.5),
                stream.normal(2.0, 1.5).abs(),
            )
        } else {
            (
                stream.normal(5.0, 3.0).abs(),
                stream.normal(45.0, 6.0),
                stream.normal(25.0, 8.0).abs(),
            )
        };
        writeln!(
            text,
            "chr1\t{}\t.\t{reference}\t{alternate}\t100\tPASS\tQD={qd:.3};MQ={mq:.3};FS={fs:.3}",
            position(index)
        )
        .expect("a line");
    }
    text
}

/// The sites of every `every`-th good variant, as a resource carries them.
fn resource(every: i64) -> String {
    let mut text = header("");
    for index in (0..VARIANTS).filter(|index| index % 4 != 0 && index % every == 0) {
        writeln!(text, "chr1\t{}\t.\tA\tG\t.\tPASS\t.", position(index)).expect("a line");
    }
    text
}

fn gatk(arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments)
        .output()
        .expect("the tool runs")
}

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "status {:?}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn path(dir: &Path, name: &str) -> String {
    dir.join(name).display().to_string()
}

fn recalibrate(dir: &Path, label: &str, extra: &[&str]) -> (String, String) {
    let (recal, tranches) = (
        path(dir, &format!("{label}.recal")),
        path(dir, &format!("{label}.tranches")),
    );
    let (calls, hapmap, dbsnp, aggregate) = (
        path(dir, "calls.vcf"),
        path(dir, "hapmap.vcf"),
        path(dir, "dbsnp.vcf"),
        path(dir, "aggregate.vcf"),
    );
    let hapmap_tag =
        "--resource:hapmap,known=false,training=true,truth=true,prior=15.0".to_string();
    let dbsnp_tag = "--resource:dbsnp,known=true,training=false,truth=false,prior=2.0".to_string();
    let mut arguments = vec![
        "VariantRecalibrator",
        "-V",
        &calls,
        "-mode",
        "SNP",
        &hapmap_tag,
        &hapmap,
        &dbsnp_tag,
        &dbsnp,
        "-an",
        "QD",
        "-an",
        "MQ",
        "-an",
        "FS",
        "--aggregate",
        &aggregate,
        "--max-gaussians",
        "2",
        "-O",
        &recal,
        "--tranches-file",
        &tranches,
        "--add-output-vcf-command-line",
        "false",
    ];
    arguments.extend_from_slice(extra);
    assert_success(&gatk(&arguments));
    (
        std::fs::read_to_string(&recal).expect("the recal file"),
        std::fs::read_to_string(&tranches).expect("the tranches file"),
    )
}

#[test]
fn a_streamed_run_reads_its_resources_at_the_driving_sites() {
    let dir: PathBuf = std::env::temp_dir().join(format!(
        "gatk-cli-variant-recalibrator-streamed-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    std::fs::write(dir.join("calls.vcf"), calls()).expect("the calls");
    std::fs::write(dir.join("hapmap.vcf"), resource(3)).expect("hapmap");
    std::fs::write(dir.join("dbsnp.vcf"), resource(2)).expect("dbsnp");
    // An aggregate input is read at the driving sites too: every tenth call again.
    let aggregate: String = calls()
        .lines()
        .enumerate()
        .filter(|(at, line)| line.starts_with('#') || at % 10 == 0)
        .map(|(_, line)| format!("{line}\n"))
        .collect();
    std::fs::write(dir.join("aggregate.vcf"), aggregate).expect("the aggregate");
    // The resources are queried where each call is, and the driving input under `-L`.
    for name in ["calls.vcf", "hapmap.vcf", "dbsnp.vcf", "aggregate.vcf"] {
        assert_success(&gatk(&["IndexFeatureFile", "-I", &path(&dir, name)]));
    }

    let streamed = recalibrate(&dir, "streamed", &[]);
    let whole = recalibrate(&dir, "whole", &["-L", "chr1"]);
    let _ = std::fs::remove_dir_all(&dir);

    // Every driving variant is scored, and the truth sites were found.
    let records = streamed
        .0
        .lines()
        .filter(|line| !line.starts_with('#'))
        .count();
    assert_eq!(records as i64, VARIANTS);
    let first_tranche = streamed
        .1
        .lines()
        .find(|line| !line.starts_with('#') && !line.starts_with("targetTruthSensitivity"))
        .expect("a tranche");
    let accessible_truth_sites: i64 = first_tranche
        .split(',')
        .nth(8)
        .and_then(|field| field.parse().ok())
        .expect("accessibleTruthSites");
    assert!(accessible_truth_sites > 0, "{first_tranche}");
    assert_eq!(streamed, whole);
}
