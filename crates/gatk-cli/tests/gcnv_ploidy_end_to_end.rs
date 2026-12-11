//! `DetermineGermlineContigPloidy` against the frozen reference: the fixture of
//! `tools/python-tools/make_gcnv_fixture.py` (stdlib only, seeded), the command line of
//! `measure_gcnv.sh`, and every `ploidy/` file of the `gcnv-frozen` golden, byte for byte. Then the
//! paths that golden does not reach, against `gcnv_ploidy_paths.txt` (`ploidy_paths.sh`): a
//! convergence window short enough for the ELBO tracker to stop ADVI, a mean-bias deviation of 0.5,
//! case mode on the first run's model, 24 contigs, and GATK's defaults throughout.
//!
//! The CLI runs the ploidy scripts natively (`gatk_tools::gcnv_ploidy::run_script`), so the run
//! has nothing on `PATH`: no python is there to reach. `PATH` is process-wide, so this file holds
//! one test.

use sha2::{Digest, Sha256};
use std::path::Path;

const GOLDEN: &str = "../gatk-tools/tests/data/gcnv_frozen.txt.gz";
const PATHS: &str = "../gatk-tools/tests/data/gcnv_ploidy_paths.txt";
const FIXTURE: &str = "../../tools/python-tools/make_gcnv_fixture.py";

/// `measure_gcnv.sh`'s command line.
fn ploidy(fixture: &Path) -> Result<(), String> {
    let f = |name: &str| fixture.join(name).display().to_string();
    let mut argv: Vec<String> = vec!["DetermineGermlineContigPloidy".into()];
    for i in 0..6 {
        argv.push("-I".into());
        argv.push(f(&format!("sample{i}.counts.tsv")));
    }
    for arg in [
        "-L",
        &f("intervals.interval_list"),
        "--interval-merging-rule",
        "OVERLAPPING_ONLY",
        "--contig-ploidy-priors",
        &f("priors.tsv"),
        "--output",
        "ploidy",
        "--output-prefix",
        "p",
        "--max-advi-iter-first-epoch",
        "200",
        "--max-advi-iter-subsequent-epochs",
        "50",
        "--num-thermal-advi-iters",
        "100",
        "--max-training-epochs",
        "3",
        "--min-training-epochs",
        "1",
        "--max-calling-iters",
        "3",
    ] {
        argv.push(arg.to_string());
    }
    let ran = gatk_cli::run(&argv);
    if ran.status == 0 {
        Ok(())
    } else {
        Err(ran.stderr)
    }
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// `ploidy_paths.sh`'s five command lines, in its order; `wide` is its 24-contig fixture.
fn paths(fixture: &Path, wide: &Path) -> Result<(), String> {
    let f = |name: &str| fixture.join(name).display().to_string();
    let common = "--max-advi-iter-first-epoch 60 --max-advi-iter-subsequent-epochs 30 \
                  --num-thermal-advi-iters 30 --max-training-epochs 4 --min-training-epochs 1 \
                  --max-calling-iters 3 --convergence-snr-averaging-window 20 \
                  --convergence-snr-countdown-window 5 --convergence-snr-trigger-threshold 0.5";
    let cohort = |fixture: &Path, output: &str, extra: &str| {
        let f = |name: &str| fixture.join(name).display().to_string();
        let mut argv = vec!["DetermineGermlineContigPloidy".to_string()];
        for i in 0..6 {
            argv.extend(["-I".to_string(), f(&format!("sample{i}.counts.tsv"))]);
        }
        let rest = format!(
            "-L {} --interval-merging-rule OVERLAPPING_ONLY --contig-ploidy-priors {} \
             --output {output} --output-prefix p {extra}",
            f("intervals.interval_list"),
            f("priors.tsv")
        );
        argv.extend(rest.split_whitespace().map(String::from));
        argv
    };
    let case: Vec<String> = format!(
        "DetermineGermlineContigPloidy -I {} -I {} --model a/p-model --output b --output-prefix q {common}",
        f("sample0.counts.tsv"),
        f("sample3.counts.tsv")
    )
    .split_whitespace()
    .map(String::from)
    .collect();
    for argv in [
        cohort(
            fixture,
            "a",
            &format!("--mean-bias-standard-deviation 0.5 {common}"),
        ),
        cohort(fixture, "c", common),
        case,
        cohort(wide, "e", common),
        cohort(fixture, "d", ""),
    ] {
        let ran = gatk_cli::run(&argv);
        if ran.status != 0 {
            return Err(format!("{}: {}", argv.join(" "), ran.stderr));
        }
    }
    Ok(())
}

/// Every file under `dir`, by its path relative to `root`.
fn files(root: &Path, dir: &Path, out: &mut Vec<(String, Vec<u8>)>) {
    for entry in std::fs::read_dir(dir).expect("a directory") {
        let path = entry.expect("an entry").path();
        if path.is_dir() {
            files(root, &path, out);
        } else {
            let name = path
                .strip_prefix(root)
                .expect("under root")
                .display()
                .to_string();
            out.push((name, std::fs::read(&path).expect("a file")));
        }
    }
}

#[test]
fn without_python() {
    let previous = std::env::current_dir().expect("a directory");
    let golden = previous.join(GOLDEN);
    if !golden.exists() {
        eprintln!("nothing to replay: the suite gcnv-frozen has no golden yet");
        return;
    }
    let scratch = std::env::temp_dir().join(format!("gcnv-ploidy-{}", std::process::id()));
    let bin = scratch.join("bin");
    let root = scratch.join("work");
    let fixture = scratch.join("fixture");
    let wide = scratch.join("wide");
    for dir in [&bin, &root, &fixture, &wide] {
        std::fs::create_dir_all(dir).expect("a directory");
    }
    for (dir, shape) in [(&fixture, &[][..]), (&wide, &["6", "20", "21"][..])] {
        let made = std::process::Command::new("python3")
            .arg(previous.join(FIXTURE))
            .arg(dir)
            .args(shape)
            .output();
        if !made.as_ref().is_ok_and(|o| o.status.success()) {
            eprintln!("no python3 to make the fixture with: {made:?}");
            return;
        }
    }

    let bytes = std::fs::read(&golden).expect("the golden");
    let mut text = String::new();
    {
        use std::io::Read;
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut text)
            .expect("a gzip");
    }
    let wanted: Vec<(String, String, String)> = text
        .lines()
        .filter(|line| line.starts_with("file\tploidy/"))
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (f[1].to_string(), f[2].to_string(), f[3].to_string())
        })
        .collect();
    assert_eq!(wanted.len(), 38, "the ploidy files of the golden");

    std::env::set_current_dir(&root).expect("the scratch directory");
    // SAFETY: this file holds one test, so nothing else in the process reads the environment.
    unsafe { std::env::set_var("PATH", &bin) };
    let ran = ploidy(&fixture).and_then(|()| paths(&fixture, &wide));
    std::env::set_current_dir(&previous).expect("the directory");
    ran.expect("the runs");

    let paths_golden = std::fs::read_to_string(previous.join(PATHS)).expect("the paths golden");
    let wanted: Vec<(String, String, String)> = wanted
        .into_iter()
        .chain(paths_golden.lines().filter_map(|line| {
            let f: Vec<&str> = line.strip_prefix("file\t")?.split('\t').collect();
            Some((f[0].to_string(), f[1].to_string(), f[2].to_string()))
        }))
        .collect();
    let mut got = Vec::new();
    for run in ["ploidy", "a", "b", "c", "d", "e"] {
        files(&root, &root.join(run), &mut got);
    }
    let _ = std::fs::remove_dir_all(&scratch);
    let mut failures = Vec::new();
    for (path, size, sha) in &wanted {
        let ours = got.iter().find(|(name, _)| name == path).map(|(_, b)| b);
        if ours.is_none_or(|b| b.len().to_string() != *size || sha256(b) != *sha) {
            failures.push(path.clone());
        }
    }
    assert!(failures.is_empty(), "differs: {failures:?}");
    assert_eq!(got.len(), wanted.len(), "files the goldens do not hold");
}
