//! Milestone GPU.3: the speedup of each device kernel, measured beside its byte-equality.
//!
//! `GATK_RS_GPU=1 cargo run --release -p gatk-engine --features gpu --example gpu_speed`
//!
//! Prints one line per workload: the CPU path as the engine runs it (one thread), the same work
//! spread over every core, the device, and whether all three gave the same bits.

use std::time::Instant;

use gatk_engine::gpu;
use gatk_engine::pair_hmm::{
    read_likelihood_given_haplotype_log10, reads_likelihoods_given_haplotype_log10_with, HmmRead,
    Kernel,
};

struct Random(u64);
impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[(self.next() % 4) as usize])
            .collect()
    }
    fn quals(&mut self, n: usize, low: u64, span: u64) -> Vec<u8> {
        (0..n).map(|_| (low + self.next() % span) as u8).collect()
    }
}

type Read = (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>);

fn cpu(haplotypes: &[Vec<u8>], reads: &[Read], threads: usize) -> Vec<f64> {
    let row = |r: &Read| -> Vec<f64> {
        haplotypes
            .iter()
            .map(|h| read_likelihood_given_haplotype_log10(h, &r.0, &r.1, &r.2, &r.3, &r.4))
            .collect()
    };
    if threads == 1 {
        return reads.iter().flat_map(row).collect();
    }
    let chunk = reads.len().div_ceil(threads);
    std::thread::scope(|s| {
        let parts: Vec<_> = reads
            .chunks(chunk)
            .map(|part| s.spawn(move || part.iter().flat_map(row).collect::<Vec<_>>()))
            .collect();
        parts.into_iter().flat_map(|p| p.join().unwrap()).collect()
    })
}

/// The port's fastest CPU kernel on this host (AVX-512, AVX2 or NEON), one thread, read-major.
fn vector(kernel: Kernel, haplotypes: &[Vec<u8>], reads: &[Read]) -> Vec<f64> {
    let hmm: Vec<HmmRead<'_>> = reads
        .iter()
        .map(|r| HmmRead {
            bases: &r.0,
            quals: &r.1,
            insertion_quals: &r.2,
            deletion_quals: &r.3,
            gap_continuation: &r.4,
        })
        .collect();
    let mut by_haplotype = vec![vec![0.0; reads.len()]; haplotypes.len()];
    for (haplotype, out) in haplotypes.iter().zip(&mut by_haplotype) {
        reads_likelihoods_given_haplotype_log10_with(kernel, haplotype, &hmm, out);
    }
    (0..reads.len())
        .flat_map(|r| by_haplotype.iter().map(move |h| h[r]))
        .collect()
}

fn seconds(start: Instant) -> f64 {
    start.elapsed().as_secs_f64()
}

fn main() {
    let Some(device) = gpu::device_name() else {
        eprintln!("no device path: build with --features gpu and set GATK_RS_GPU=1");
        std::process::exit(2);
    };
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    let best = *Kernel::available()
        .last()
        .expect("the portable kernel is always there");
    let soft = std::env::var_os("GATK_RS_CUDA_SOFT_F64").is_some_and(|v| !v.is_empty() && v != "0");
    println!(
        "device: {device}; cores: {cores}; cpu vector kernel: {best:?}; device binary64: {}",
        if soft {
            "software (integer)"
        } else {
            "native where the backend has it"
        }
    );
    println!("workload | pairs | cells | cpu 1 thread s | cpu {best:?} 1 thread s | cpu {cores} threads s | device s | x vs 1 thread | x vs {best:?} | x vs {cores} threads | same bits");
    // An active region's shape: a few haplotypes of a few hundred bases, reads of 150.
    for (haplotype_count, haplotype_length, read_count, read_length) in [
        (4, 300, 100, 150),
        (16, 400, 500, 150),
        (32, 500, 2000, 150),
    ] {
        let mut random = Random(haplotype_count as u64);
        let haplotypes: Vec<Vec<u8>> = (0..haplotype_count)
            .map(|_| random.bases(haplotype_length))
            .collect();
        let reads: Vec<Read> = (0..read_count)
            .map(|_| {
                (
                    random.bases(read_length),
                    random.quals(read_length, 10, 30),
                    random.quals(read_length, 40, 5),
                    random.quals(read_length, 40, 5),
                    vec![10; read_length],
                )
            })
            .collect();
        let inputs: Vec<gpu::ReadInputs> = reads
            .iter()
            .map(|r| gpu::ReadInputs {
                bases: &r.0,
                qualities: &r.1,
                insertion: &r.2,
                deletion: &r.3,
                gap_continuation: &r.4,
            })
            .collect();
        // One warm-up so the kernel's compilation is not charged to the first workload.
        gpu::pair_hmm_log10(&haplotypes[..1], &inputs[..1]);

        let t = Instant::now();
        let one = cpu(&haplotypes, &reads, 1);
        let one_s = seconds(t);
        let t = Instant::now();
        let fast = vector(best, &haplotypes, &reads);
        let fast_s = seconds(t);
        let t = Instant::now();
        let many = cpu(&haplotypes, &reads, cores);
        let many_s = seconds(t);
        let t = Instant::now();
        // A command buffer the device does not finish (GitHub's paravirtual GPU times out on the
        // largest workload) falls back to the CPU path and answers `None`: a limit of the device,
        // reported as such, not a difference in bits.
        let Some(dev) = gpu::pair_hmm_log10(&haplotypes, &inputs) else {
            println!(
                "{haplotype_count}x{haplotype_length} hap, {read_count}x{read_length} read | {} | {} | {one_s:.3} | {fast_s:.3} | {many_s:.3} | timed out | - | - | - | -",
                haplotype_count * read_count,
                haplotype_count * read_count * haplotype_length * read_length,
            );
            continue;
        };
        let dev_s = seconds(t);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let same =
            bits(&one) == bits(&many) && bits(&one) == bits(&dev) && bits(&one) == bits(&fast);
        println!(
            "{haplotype_count}x{haplotype_length} hap, {read_count}x{read_length} read | {} | {} | {one_s:.3} | {fast_s:.3} | {many_s:.3} | {dev_s:.3} | {:.2} | {:.2} | {:.2} | {same}",
            haplotype_count * read_count,
            haplotype_count * read_count * haplotype_length * read_length,
            one_s / dev_s,
            fast_s / dev_s,
            many_s / dev_s,
        );
        assert!(same, "the device's bits are not the CPU path's");
        gkl_row("random reads", &haplotypes, &reads, read_count, read_length);
        // HaplotypeCaller's case: the haplotypes are one window with a few SNVs each, and each read
        // a stretch of one of them with 1% substitutions, so few pairs fall under GKL's f32
        // threshold and need the f64 redo.
        let related: Vec<Vec<u8>> = (0..haplotype_count)
            .map(|_| {
                let mut h = haplotypes[0].clone();
                for _ in 0..3 {
                    let at = random.next() as usize % h.len();
                    h[at] = b"ACGT"[(random.next() % 4) as usize];
                }
                h
            })
            .collect();
        let drawn: Vec<Read> = reads
            .iter()
            .enumerate()
            .map(|(k, r)| {
                let h = &related[k % related.len()];
                let start = random.next() as usize % (h.len() - read_length + 1);
                let mut bases = h[start..start + read_length].to_vec();
                for b in &mut bases {
                    if random.next() % 100 == 0 {
                        *b = b"ACGT"[(random.next() % 4) as usize];
                    }
                }
                (bases, r.1.clone(), r.2.clone(), r.3.clone(), r.4.clone())
            })
            .collect();
        gkl_row(
            "one window, reads from it",
            &related,
            &drawn,
            read_count,
            read_length,
        );
    }
}

/// GATK's native PairHMM (GKL 0.9.1's, `pairhmm_gkl`) on the CPU port, one thread in its own
/// vector lanes, against the device's GKL kernels (CUDA only; skipped elsewhere).
fn gkl_row(
    what: &str,
    haplotypes: &[Vec<u8>],
    reads: &[Read],
    read_count: usize,
    read_length: usize,
) {
    use gatk_engine::pairhmm_gkl::{reads_likelihoods_given_haplotypes_log10, variant};
    let hmm: Vec<HmmRead<'_>> = reads
        .iter()
        .map(|r| HmmRead {
            bases: &r.0,
            quals: &r.1,
            insertion_quals: &r.2,
            deletion_quals: &r.3,
            gap_continuation: &r.4,
        })
        .collect();
    let refs: Vec<&[u8]> = haplotypes.iter().map(Vec::as_slice).collect();
    let variant = variant();
    let mut cpu = vec![0.0; refs.len() * hmm.len()];
    let t = Instant::now();
    reads_likelihoods_given_haplotypes_log10(variant, false, &refs, &hmm, &mut cpu);
    let cpu_s = seconds(t);
    // Warm the GKL module, then time.
    gpu::gkl_pair_hmm_log10(variant, false, &refs[..1], &hmm[..1]);
    let t = Instant::now();
    let Some(dev) = gpu::gkl_pair_hmm_log10(variant, false, &refs, &hmm) else {
        return;
    };
    let dev_s = seconds(t);
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let same = bits(&cpu) == bits(&dev);
    // An f32 result under MIN_ACCEPTED (1e-28) is a log10 likelihood under log10(1e-28) - 36.1236.
    let redone = cpu.iter().filter(|&&v| v < -64.1236).count();
    println!(
        "GKL {variant:?}, {what}: {}x{} hap, {read_count}x{read_length} read | f64 redo {redone} of {} pairs | cpu port 1 thread {cpu_s:.3} s | device {dev_s:.3} s | x {:.2} | same bits {same}",
        haplotypes.len(),
        haplotypes[0].len(),
        cpu.len(),
        cpu_s / dev_s
    );
    assert!(same, "the device's GKL bits are not the CPU port's");
    // GKL itself, timed by tools/gkl-pairhmm/harness.c (GKL_TIME=1) on the same CPU: the workload in
    // its input format, and the device's answers as GKL's harness prints them (read-major), to cmp.
    if let Some(dir) = std::env::var_os("GKL_VECTORS_DIR") {
        use std::fmt::Write as _;
        let hex = |b: &[u8]| {
            b.iter().fold(String::new(), |mut s, x| {
                let _ = write!(s, "{x:02x}");
                s
            })
        };
        let mut input = format!("B {} {}\n", reads.len(), haplotypes.len());
        for r in reads {
            let _ = writeln!(
                input,
                "R {} {} {} {} {}",
                String::from_utf8_lossy(&r.0),
                hex(&r.1),
                hex(&r.2),
                hex(&r.3),
                hex(&r.4)
            );
        }
        for h in haplotypes {
            let _ = writeln!(input, "H {}", String::from_utf8_lossy(h));
        }
        let name = format!(
            "{variant:?}-{}-{}x{}",
            what.replace(' ', "_").replace(',', ""),
            haplotypes.len(),
            reads.len()
        );
        let mut answers = String::new();
        for r in 0..reads.len() {
            for a in 0..haplotypes.len() {
                let _ = writeln!(answers, "{:016x}", dev[a * reads.len() + r].to_bits());
            }
        }
        let dir = std::path::Path::new(&dir);
        std::fs::write(dir.join(format!("{name}.in")), input).unwrap();
        std::fs::write(dir.join(format!("{name}.device")), answers).unwrap();
    }
}
