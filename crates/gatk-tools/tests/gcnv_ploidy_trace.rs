//! The ploidy model against a trace of the reference's compiled graphs, call by call: every ADVI
//! step's loss, `mu` and `rho`, every log-emission draw, every caller update.
//!
//! The trace comes from `tools/python-tools/ploidy_trace.sh` (`trace/` under its output) or
//! `ploidy_paths.sh` (`trace/<run>/`). It is a debugging aid, not a golden: without
//! `GCNV_PLOIDY_TRACE` this test says so and passes; the golden check is
//! `crates/gatk-cli/tests/gcnv_ploidy_end_to_end.rs`.

use gatk_tools::gcnv_ploidy::{run_watched, Cohort, Event, Settings};
use std::path::Path;

fn find(dir: &Path, prefix: &str) -> String {
    let entry = std::fs::read_dir(dir)
        .expect("the trace directory")
        .map(|e| e.expect("an entry").path())
        .find(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with(prefix))
        })
        .unwrap_or_else(|| panic!("no {prefix}* in the trace"));
    std::fs::read_to_string(entry).expect("a file")
}

fn settings(argv: &str) -> Settings {
    let args: Vec<String> = argv.lines().map(String::from).collect();
    Settings::from_arguments(&args).expect("the script's arguments")
}

/// In case mode the model's directory, which the trace does not copy, is `GCNV_PLOIDY_MODEL`.
fn cohort(dir: &Path) -> Cohort {
    let coverage = find(dir, "in.samples-by-coverage");
    let Some(model) = std::env::var_os("GCNV_PLOIDY_MODEL") else {
        return Cohort::from_tables(
            &coverage,
            &find(dir, "in.intervals"),
            find(dir, "in.priors"),
        )
        .expect("the tables");
    };
    let model = Path::new(&model);
    let mut cohort = Cohort::from_tables(
        &coverage,
        &find(model, "interval_list"),
        find(model, "contig_ploidy_prior"),
    )
    .expect("the tables");
    cohort.read_model(model).expect("the model");
    cohort
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn the_graphs_are_replayed_call_by_call() {
    let Some(dir) = std::env::var_os("GCNV_PLOIDY_TRACE") else {
        eprintln!("GCNV_PLOIDY_TRACE is not set: nothing to replay");
        return;
    };
    let dir = Path::new(&dir);
    let trace = std::fs::read_to_string(dir.join("trace.tsv")).expect("trace.tsv");
    let mut wanted: Vec<(String, Vec<u64>)> = Vec::new();
    // Each step's loss, then its updates: `rho` before `mu`; the port reports loss, mu, rho.
    let mut rho: Vec<u64> = Vec::new();
    for line in trace.lines() {
        let fields: Vec<&str> = line.split('\t').collect();
        let values = || -> Vec<u64> {
            fields[2]
                .split(' ')
                .filter(|v| !v.is_empty())
                .map(|v| u64::from_str_radix(v, 16).expect("hex bits"))
                .collect()
        };
        match fields[0] {
            "f2.out0" => wanted.push(("step".into(), values())),
            "f2.upd.2.rho" => rho = values(),
            "f2.upd.4.mu" => {
                let step = &mut wanted.last_mut().expect("a step").1;
                step.extend(values());
                step.append(&mut rho);
            }
            "f3.out0" => wanted.push(("draw".into(), values())),
            "f4.out0" => wanted.push(("call".into(), values())),
            _ => {}
        }
    }
    let argv = std::fs::read_to_string(dir.join("argv.txt")).expect("argv.txt");
    let mut got: Vec<(String, Vec<u64>)> = Vec::new();
    run_watched(&cohort(dir), &settings(&argv), &mut |event| match event {
        Event::Step { loss, mu, rho } => {
            let mut v = vec![loss.to_bits()];
            v.extend(bits(mu));
            v.extend(bits(rho));
            got.push(("step".into(), v));
        }
        Event::Draw(d) => got.push(("draw".into(), bits(d))),
        Event::Call(c) => got.push(("call".into(), bits(c))),
    })
    .expect("the run");
    for (i, (w, g)) in wanted.iter().zip(&got).enumerate() {
        if w != g {
            let first = w.1.iter().zip(&g.1).position(|(a, b)| a != b);
            panic!(
                "event {i} ({}) differs at value {first:?}: want {:?}, got {:?}",
                w.0,
                first.map(|p| f64::from_bits(w.1[p])),
                first.map(|p| f64::from_bits(g.1[p]))
            );
        }
    }
    assert_eq!(wanted.len(), got.len(), "as many events");
}
