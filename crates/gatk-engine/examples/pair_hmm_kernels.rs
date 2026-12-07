//! The PairHMM's vector kernels timed against each other on this host: SSE2, AVX2 and AVX-512 on
//! x86-64, NEON on arm64 (`Portable` is the baseline vectors of the target).
//!
//! `cargo run --release -p gatk-engine --example pair_hmm_kernels`
//!
//! One thread, the median of seven runs per kernel and workload, and the ratio to the one-pair
//! scalar function on the same host, since a shared runner's absolute times move from run to run.
//! Every kernel's bits are checked against that function, the claim the speed rests on.

use std::time::Instant;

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

fn median(times: impl Iterator<Item = f64>) -> f64 {
    let mut times: Vec<f64> = times.collect();
    times.sort_by(f64::total_cmp);
    times[times.len() / 2]
}

fn main() {
    println!(
        "arch: {}; kernels: {:?}",
        std::env::consts::ARCH,
        Kernel::available()
    );
    println!("workload | kernel | median s | x vs scalar | same bits");
    // An active region's shape: a few haplotypes of a few hundred bases, reads of 150.
    for (haplotype_count, haplotype_length, read_count, read_length) in
        [(4, 300, 100, 150), (16, 400, 500, 150)]
    {
        let mut random = Random(haplotype_count as u64);
        let haplotypes: Vec<Vec<u8>> = (0..haplotype_count)
            .map(|_| random.bases(haplotype_length))
            .collect();
        let owned: Vec<[Vec<u8>; 5]> = (0..read_count)
            .map(|_| {
                [
                    random.bases(read_length),
                    random.quals(read_length, 10, 30),
                    random.quals(read_length, 40, 5),
                    random.quals(read_length, 40, 5),
                    vec![10; read_length],
                ]
            })
            .collect();
        let reads: Vec<HmmRead<'_>> = owned
            .iter()
            .map(|r| HmmRead {
                bases: &r[0],
                quals: &r[1],
                insertion_quals: &r[2],
                deletion_quals: &r[3],
                gap_continuation: &r[4],
            })
            .collect();
        let scalar = || -> Vec<u64> {
            haplotypes
                .iter()
                .flat_map(|h| {
                    owned.iter().map(move |r| {
                        read_likelihood_given_haplotype_log10(h, &r[0], &r[1], &r[2], &r[3], &r[4])
                            .to_bits()
                    })
                })
                .collect()
        };
        let expected = scalar();
        let base = median((0..7).map(|_| {
            let start = Instant::now();
            std::hint::black_box(scalar());
            start.elapsed().as_secs_f64()
        }));
        let workload =
            format!("{haplotype_count}x{haplotype_length} hap, {read_count}x{read_length} reads");
        println!("{workload} | Scalar | {base:.4} | 1.00 | true");
        for &kernel in Kernel::available() {
            let mut out = vec![0.0; read_count];
            let mut got = Vec::with_capacity(expected.len());
            let mut times = Vec::new();
            for run in 0..7 {
                let start = Instant::now();
                for haplotype in &haplotypes {
                    reads_likelihoods_given_haplotype_log10_with(
                        kernel, haplotype, &reads, &mut out,
                    );
                    if run == 0 {
                        got.extend(out.iter().map(|v| v.to_bits()));
                    }
                }
                times.push(start.elapsed().as_secs_f64());
            }
            let median = median(times.into_iter());
            println!(
                "{workload} | {kernel:?} | {median:.4} | {:.2} | {}",
                base / median,
                got == expected
            );
            assert_eq!(got, expected, "{kernel:?} moved a bit");
        }
    }
}
