//! The metric charts: `--chart` of MeanQualityByCycleSpark and QualityScoreDistributionSpark,
//! CollectInsertSizeMetricsSpark's `--produce-plot` and AnalyzeCovariates' `--plots-report-file`.
//!
//! No pixel is compared (docs/plots.md). What is held:
//!
//!  * **what the script is fed**: a fake `Rscript` on `PATH` records its command line and copies
//!    the table it is handed, which must be the metrics file or the csv the tool wrote, byte for
//!    byte, with the reference's arguments after it;
//!  * **when it is not run**: CollectBaseDistributionByCycleSpark writes no histogram and draws
//!    nothing, as GATK; `--produce-plot` with no `-H` is GATK's `NullPointerException`;
//!  * **without R**: the metrics and the csv are written and the chart is skipped with a warning,
//!    and AnalyzeCovariates with the plots alone fails;
//!  * **with R**, where there is one: each PDF is a PDF with its number of pages.
//!    `GATK_RS_REQUIRE_R` makes a machine without R a failure, as the `oracle-with-r` job sets it.
//!
//! The inputs are the spark-walkers and analyze-covariates goldens' own. The test changes into a
//! scratch directory and sets `PATH`, so this file holds one test.

use gatk_corpus as corpus;
use std::path::{Path, PathBuf};

fn data(name: &str) -> String {
    corpus::read_golden(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("../gatk-tools/tests/data/{name}")),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t")
        .replace("\\n", "\n")
        .replace("\\\\", "\\")
}

/// The binary, since a skipped chart's warning is a log line that goes to the process's stderr
/// and not into `Outcome::stderr`. It inherits the working directory and the `PATH` set here.
fn run(args: &[&str]) -> gatk_cli::Outcome {
    let ran = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(args)
        .output()
        .expect("gatk-rs");
    gatk_cli::Outcome {
        stdout: String::from_utf8_lossy(&ran.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&ran.stderr).into_owned(),
        status: ran.status.code().unwrap_or(-1),
    }
}

/// `/Type /Page` and not `/Type /Pages`: a page of a PDF.
fn page_count(bytes: &[u8]) -> usize {
    let needle = b"/Type /Page";
    bytes
        .windows(needle.len() + 1)
        .filter(|window| window.starts_with(needle) && window[needle.len()] != b's')
        .count()
}

/// The levels insertSizeHistogram.R draws a page each for.
fn insert_size_levels(metrics: &str) -> usize {
    let header = metrics
        .split("## HISTOGRAM")
        .nth(1)
        .and_then(|rest| rest.lines().nth(1))
        .expect("a histogram");
    let mut levels: Vec<&str> = Vec::new();
    for column in header.split('\t').skip(1) {
        let level = column.rsplit_once('.').map_or(column, |(level, _)| level);
        if !levels.contains(&level) {
            levels.push(level);
        }
    }
    levels.len()
}

/// A fake `Rscript` that keeps, for its n-th call, the arguments after `-e` and a copy of the first.
fn fake_rscript(bin: &Path, calls: &Path) {
    use std::os::unix::fs::PermissionsExt;
    std::fs::create_dir_all(bin).expect("a directory");
    std::fs::create_dir_all(calls).expect("a directory");
    let rscript = bin.join("Rscript");
    std::fs::write(
        &rscript,
        format!(
            "#!/bin/sh\nn=$(( $(ls '{calls}' | wc -l) / 2 ))\nprintf '%s\\n' \"$@\" > '{calls}/'$n.args\n\
             cp \"$3\" '{calls}/'$n.fed\nexit 0\n",
            calls = calls.display()
        ),
    )
    .expect("an Rscript");
    std::fs::set_permissions(&rscript, std::fs::Permissions::from_mode(0o755))
        .expect("an executable");
}

/// The command line and the fed table of the latest call.
fn last_call(calls: &Path) -> (Vec<String>, Vec<u8>) {
    let n = std::fs::read_dir(calls).expect("the calls").count() / 2;
    assert!(n > 0, "Rscript was not run");
    let args = std::fs::read_to_string(calls.join(format!("{}.args", n - 1))).expect("arguments");
    let fed = std::fs::read(calls.join(format!("{}.fed", n - 1))).expect("a copy");
    (args.lines().map(str::to_string).collect(), fed)
}

fn calls_made(calls: &Path) -> usize {
    std::fs::read_dir(calls).expect("the calls").count() / 2
}

#[test]
fn the_charts_are_fed_the_tables_the_tools_wrote() {
    let root = std::env::temp_dir().join(format!("gatk-rs-metric-charts-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(root.join("in")).expect("a scratch directory");
    std::fs::create_dir_all(root.join("out")).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    std::env::set_current_dir(&root).expect("the scratch directory");

    for line in data("spark_walkers.txt.gz").lines() {
        if let ["input", name, encoded] = line.splitn(3, '\t').collect::<Vec<_>>()[..] {
            if name.starts_with("reads.") || name.starts_with("pairs.") {
                std::fs::write(format!("in/{name}"), corpus::decode_base64(encoded))
                    .expect("a fixture");
            }
        }
    }
    for line in data("analyze_covariates.txt.gz").lines() {
        if let ["report", "plain", text] = line.splitn(3, '\t').collect::<Vec<_>>()[..] {
            std::fs::write("in/recal.table", unescape(text)).expect("a fixture");
        }
    }
    let real_path = std::env::var_os("PATH").unwrap_or_default();
    let calls = root.join("calls");
    fake_rscript(&root.join("bin"), &calls);
    // SAFETY: this file holds one test, so nothing else in the process reads the environment.
    unsafe {
        std::env::set_var(
            "PATH",
            format!("{}:/usr/bin:/bin", root.join("bin").display()),
        )
    };
    let absolute = |path: &str| root.join(path).display().to_string();
    let spark = ["--spark-master", "local[1]"];

    // The two `--chart` tools: the metrics, the chart's absolute path, the input, the library.
    for (tool, script) in [
        ("MeanQualityByCycleSpark", "meanQualityByCycle.R"),
        (
            "QualityScoreDistributionSpark",
            "qualityScoreDistribution.R",
        ),
    ] {
        let (metrics, chart) = (format!("out/{tool}.metrics"), format!("out/{tool}.pdf"));
        let mut args = vec![
            tool,
            "-I",
            "in/reads.bam",
            "-O",
            &metrics,
            "--chart",
            &chart,
        ];
        args.extend(spark);
        let ran = run(&args);
        assert_eq!(ran.status, 0, "{tool}: {}", ran.stderr);
        let (arguments, fed) = last_call(&calls);
        assert!(
            arguments[1].contains("RPlotBootstrap.R');source('")
                && arguments[1].contains("MetricsChartLibrary.R');source('")
                && arguments[1].ends_with(&format!("{script}');")),
            "{tool}: {arguments:?}"
        );
        assert_eq!(
            arguments[2..5],
            [
                metrics.clone(),
                absolute(&chart),
                "in/reads.bam".to_string()
            ],
            "{tool}"
        );
        assert_eq!(arguments.len(), 6, "{tool}: the subtitle, {arguments:?}");
        assert_eq!(fed, std::fs::read(&metrics).expect("the metrics"), "{tool}");
    }

    // GATK adds its histogram to the file whether it holds a base or not, so the script runs on a file
    // without a table (MeanQualityByCycleSpark.java:227 and 237).
    let nothing = [
        "--read-filter",
        "ReadLengthReadFilter",
        "--min-read-length",
        "100000",
        "--max-read-length",
        "100001",
    ];
    for tool in ["MeanQualityByCycleSpark", "QualityScoreDistributionSpark"] {
        let (before, metrics) = (calls_made(&calls), format!("out/none-{tool}.metrics"));
        let mut args = vec![
            tool,
            "-I",
            "in/reads.bam",
            "-O",
            &metrics,
            "--chart",
            "out/none.pdf",
        ];
        args.extend(spark);
        args.extend(nothing);
        let ran = run(&args);
        assert_eq!(ran.status, 0, "{tool}: {}", ran.stderr);
        assert_eq!(calls_made(&calls), before + 1, "{tool} did not draw");
        let fed = String::from_utf8(last_call(&calls).1).expect("the metrics");
        assert!(!fed.contains("## HISTOGRAM"), "{tool}: {fed}");
    }

    // No histogram added, no chart, as GATK.
    let before = calls_made(&calls);
    let mut args = vec![
        "CollectBaseDistributionByCycleSpark",
        "-I",
        "in/reads.bam",
        "-O",
        "out/base.metrics",
        "--chart",
        "out/base.pdf",
    ];
    args.extend(spark);
    let ran = run(&args);
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    assert_eq!(calls_made(&calls), before, "base distribution drew a chart");

    // `--produce-plot`: the metrics, the PDF, the input, then the width.
    let mut args = vec![
        "CollectInsertSizeMetricsSpark",
        "-I",
        "in/pairs.bam",
        "-O",
        "out/insert.metrics",
        "-H",
        "out/insert.pdf",
        "--produce-plot",
        "--width",
        "125",
    ];
    args.extend(spark);
    let ran = run(&args);
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    let (arguments, fed) = last_call(&calls);
    assert!(
        arguments[1].ends_with("insertSizeHistogram.R');"),
        "{arguments:?}"
    );
    assert_eq!(
        arguments[2..],
        [
            "out/insert.metrics".to_string(),
            absolute("out/insert.pdf"),
            "in/pairs.bam".to_string(),
            "125".to_string()
        ]
    );
    assert_eq!(
        fed,
        std::fs::read("out/insert.metrics").expect("the metrics")
    );
    let mut args = vec![
        "CollectInsertSizeMetricsSpark",
        "-I",
        "in/pairs.bam",
        "-O",
        "out/insert-no-h.metrics",
        "--produce-plot",
    ];
    args.extend(spark);
    let ran = run(&args);
    // `histogramPlotFile` has no default, so the parser refuses before any chart.
    assert_eq!(ran.status, 1, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("Argument 'histogram-plot-file' is required"),
        "{}",
        ran.stderr
    );

    // AnalyzeCovariates: the csv it wrote, or the same csv in a temporary file, then the report.
    let ran = run(&[
        "AnalyzeCovariates",
        "-bqsr",
        "in/recal.table",
        "-csv",
        "out/ac.csv",
        "-plots",
        "out/ac.pdf",
    ]);
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    let (arguments, fed) = last_call(&calls);
    assert!(arguments[1].ends_with("BQSR.R');"), "{arguments:?}");
    assert_eq!(
        arguments[2..],
        [
            absolute("out/ac.csv"),
            absolute("in/recal.table"),
            absolute("out/ac.pdf")
        ]
    );
    let csv = std::fs::read("out/ac.csv").expect("the csv");
    assert_eq!(fed, csv);
    let ran = run(&[
        "AnalyzeCovariates",
        "-bqsr",
        "in/recal.table",
        "-plots",
        "out/ac-alone.pdf",
    ]);
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    let (arguments, fed) = last_call(&calls);
    assert_eq!(fed, csv, "the temporary csv");
    assert!(
        !Path::new(&arguments[2]).exists(),
        "the temporary csv outlived the run"
    );

    // Without R: the tables are written and the chart skipped, or the plots alone refused.
    // SAFETY: as above.
    unsafe { std::env::set_var("PATH", "") };
    let mut args = vec![
        "MeanQualityByCycleSpark",
        "-I",
        "in/reads.bam",
        "-O",
        "out/no-r.metrics",
        "--chart",
        "out/no-r.pdf",
    ];
    args.extend(spark);
    let ran = run(&args);
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("WARN  RScriptExecutor - Unable to execute Rscript command")
            && ran
                .stderr
                .contains("install.packages(c(\"ggplot2\", \"cowplot\"))"),
        "{}",
        ran.stderr
    );
    assert!(Path::new("out/no-r.metrics").exists() && !Path::new("out/no-r.pdf").exists());
    let ran = run(&[
        "AnalyzeCovariates",
        "-bqsr",
        "in/recal.table",
        "-csv",
        "out/no-r.csv",
        "-plots",
        "out/no-r-ac.pdf",
    ]);
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    assert_eq!(std::fs::read("out/no-r.csv").expect("the csv"), csv);
    let ran = run(&[
        "AnalyzeCovariates",
        "-bqsr",
        "in/recal.table",
        "-plots",
        "out/no-r-alone.pdf",
    ]);
    assert_eq!(ran.status, 2, "{}", ran.stderr);
    assert!(
        ran.stderr.contains("Unable to execute Rscript command")
            && ran.stderr.contains("R is optional"),
        "{}",
        ran.stderr
    );

    // With R: the real scripts, each PDF a PDF with its pages.
    // SAFETY: as above.
    unsafe { std::env::set_var("PATH", &real_path) };
    let has_r = std::process::Command::new("Rscript")
        .args([
            "-e",
            "quit(status=!all(sapply(c('ggplot2','cowplot'), requireNamespace)))",
        ])
        .output()
        .is_ok_and(|ran| ran.status.success());
    if !has_r {
        assert!(
            std::env::var_os("GATK_RS_REQUIRE_R").is_none(),
            "GATK_RS_REQUIRE_R is set and there is no Rscript with ggplot2 and cowplot"
        );
        eprintln!("skipping the real scripts: no Rscript with ggplot2 and cowplot");
    } else {
        // GATK's scripts and these fail alike where there is no table to read.
        for tool in ["MeanQualityByCycleSpark", "QualityScoreDistributionSpark"] {
            let mut args = vec![
                tool,
                "-I",
                "in/reads.bam",
                "-O",
                "out/r-none.metrics",
                "--chart",
                "out/r-none.pdf",
            ];
            args.extend(spark);
            args.extend(nothing);
            let ran = run(&args);
            assert_eq!(ran.status, 3, "{tool}: {}", ran.stderr);
            assert!(
                ran.stderr.contains("RScriptExecutorException"),
                "{tool}: {}",
                ran.stderr
            );
        }
        let mut expected: Vec<(PathBuf, usize)> = Vec::new();
        for tool in ["MeanQualityByCycleSpark", "QualityScoreDistributionSpark"] {
            let (metrics, chart) = (format!("out/r-{tool}.metrics"), format!("out/r-{tool}.pdf"));
            let mut args = vec![
                tool,
                "-I",
                "in/reads.bam",
                "-O",
                &metrics,
                "--chart",
                &chart,
            ];
            args.extend(spark);
            let ran = run(&args);
            assert_eq!(ran.status, 0, "{tool}: {}", ran.stderr);
            expected.push((chart.into(), 1));
        }
        let mut args = vec![
            "CollectInsertSizeMetricsSpark",
            "-I",
            "in/pairs.bam",
            "-O",
            "out/r-insert.metrics",
            "-H",
            "out/r-insert.pdf",
            "--produce-plot",
            "--metric-accumulation-level",
            "ALL_READS",
            "--metric-accumulation-level",
            "SAMPLE",
        ];
        args.extend(spark);
        let ran = run(&args);
        assert_eq!(ran.status, 0, "{}", ran.stderr);
        let metrics = std::fs::read_to_string("out/r-insert.metrics").expect("the metrics");
        expected.push(("out/r-insert.pdf".into(), insert_size_levels(&metrics)));
        let ran = run(&[
            "AnalyzeCovariates",
            "-bqsr",
            "in/recal.table",
            "-plots",
            "out/r-ac.pdf",
        ]);
        assert_eq!(ran.status, 0, "{}", ran.stderr);
        expected.push(("out/r-ac.pdf".into(), 5));
        for (pdf, pages) in expected {
            let bytes = std::fs::read(&pdf).unwrap_or_default();
            assert!(bytes.starts_with(b"%PDF-"), "{}: not a PDF", pdf.display());
            assert_eq!(page_count(&bytes), pages, "{}", pdf.display());
        }
    }

    std::env::set_current_dir(env!("CARGO_MANIFEST_DIR")).expect("the crate");
    let _ = std::fs::remove_dir_all(&root);
}
