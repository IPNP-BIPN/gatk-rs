//! THROWAWAY (bench branch only): PairHMM time, fgkl fallbacks, and a trace of fgkl against the
//! Java kernel, for the fgkl measurement. Never merged.
use crate::pair_hmm::{reads_likelihoods_given_haplotype_log10, HmmRead};
use htsjdk_bam::record::BamRecord;
use std::io::Write;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::Mutex;

pub static NANOS: AtomicU64 = AtomicU64::new(0);
pub static CALLS: AtomicU64 = AtomicU64::new(0);
pub static PAIRS: AtomicU64 = AtomicU64::new(0);
pub static CELLS: AtomicU64 = AtomicU64::new(0);
pub static FGKL_REFUSED_BATCHES: AtomicU64 = AtomicU64::new(0);
static TRACE: Mutex<Option<std::fs::File>> = Mutex::new(None);

pub fn after(
    start: std::time::Instant,
    fgkl: bool,
    haplotypes: &[Vec<u8>],
    reads: &[HmmRead<'_>],
    values: &[Vec<f64>],
    records: &[BamRecord],
) {
    NANOS.fetch_add(start.elapsed().as_nanos() as u64, Relaxed);
    CALLS.fetch_add(1, Relaxed);
    PAIRS.fetch_add((haplotypes.len() * reads.len()) as u64, Relaxed);
    let hap_total: usize = haplotypes.iter().map(Vec::len).sum();
    let read_total: usize = reads.iter().map(|r| r.bases.len()).sum();
    CELLS.fetch_add((hap_total * read_total) as u64, Relaxed);
    let Some(path) = std::env::var_os("GATK_RS_PAIRHMM_TRACE") else {
        return;
    };
    if !fgkl || reads.is_empty() {
        return;
    }
    let mut java = vec![vec![0.0; reads.len()]; haplotypes.len()];
    for (a, h) in haplotypes.iter().enumerate() {
        reads_likelihoods_given_haplotype_log10(h, reads, &mut java[a]);
    }
    let pairs = std::env::var_os("GATK_RS_PAIRHMM_TRACE_PAIRS").is_some();
    let argmax = |m: &[Vec<f64>], r: usize| {
        (0..m.len()).fold(0, |best, a| if m[a][r] > m[best][r] { a } else { best })
    };
    let (mut max, mut differ, mut flips) = (0.0f64, 0usize, 0usize);
    let mut lines = String::new();
    let loc = records.first().map_or("?".into(), |x| {
        format!("{}:{}", x.reference_index, x.alignment_start + 1)
    });
    for r in 0..reads.len() {
        if argmax(values, r) != argmax(&java, r) {
            flips += 1;
        }
        for a in 0..haplotypes.len() {
            let (f, j) = (values[a][r], java[a][r]);
            if f.to_bits() != j.to_bits() {
                differ += 1;
                max = max.max((f - j).abs());
                if pairs {
                    lines.push_str(&format!(
                        "PAIR\t{loc}\t{}\t{a}\t{f:e}\t{j:e}\t{:016x}\t{:016x}\t{:e}\n",
                        records.get(r).map_or("?", |x| x.read_name.as_str()),
                        f.to_bits(),
                        j.to_bits(),
                        f - j
                    ));
                }
            }
        }
    }
    lines.push_str(&format!(
        "BATCH\t{loc}\treads={}\thaps={}\tdiffer={differ}\tmax_abs_dlog10={max:e}\targmax_flips={flips}\n",
        reads.len(),
        haplotypes.len()
    ));
    let mut guard = TRACE.lock().unwrap();
    if guard.is_none() {
        *guard = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .ok();
    }
    if let Some(file) = guard.as_mut() {
        let _ = file.write_all(lines.as_bytes());
    }
}

pub fn report() -> String {
    let fgkl = crate::pairhmm_fgkl::kernel()
        .map(|k| {
            format!(
                "{}-{} fallback_pairs={}",
                k.backend(),
                k.precision(),
                k.fallback_pairs()
            )
        })
        .unwrap_or_else(|| "unset".into());
    format!(
        "PAIRHMM_TIMING seconds={:.3} calls={} pairs={} cells={} fgkl={fgkl} fgkl_refused_batches={}\n",
        NANOS.load(Relaxed) as f64 / 1e9,
        CALLS.load(Relaxed),
        PAIRS.load(Relaxed),
        CELLS.load(Relaxed),
        FGKL_REFUSED_BATCHES.load(Relaxed)
    )
}
