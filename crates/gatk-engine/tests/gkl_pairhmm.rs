//! `pairhmm_gkl` against Intel GKL 0.9.1's own `libgkl_pairhmm.so`, the one in the GATK 4.7.0.0
//! jar. `tools/gkl-pairhmm/harness.c` is the oracle. It drives GKL's real JNI entry points
//! through a fake JNIEnv. For each pair it prints three hex columns: the likelihood's bits, then
//! the raw f32 kernel's bits, then the raw f64 kernel's bits.
//!
//! The vectors are generated here from a fixed seed, so only their per-batch digests are
//! committed (`tests/data/gkl_pairhmm_*.digests`). They are seeded batches plus the edge cases:
//! the f64 fallback, an f64 that underflows to zero, long reads, N and other bytes, qualities 0
//! and 127, and one-base reads and haplotypes.
//!
//! Every pair is also held to the one-lane scalar body, on whatever vector body the host runs.
//!
//! To regenerate or check against a fresh oracle run (see `tools/gkl-pairhmm/oracle.sh`):
//!
//! * `GKL_VECTORS_OUT=v.txt cargo test --test gkl_pairhmm -- --ignored write_vectors`
//! * `GKL_VECTORS_IN=v.txt GKL_ORACLE_OUT=o.txt GKL_VARIANT=avx2|avx512 [GKL_USE_DOUBLE=1]
//!   cargo test --test gkl_pairhmm -- --ignored against_oracle` compares every pair and reports
//!   the largest ULP difference and the f64 fallback rate. With `GKL_DIGESTS_OUT=d` it also
//!   writes the oracle's digests.

use gatk_engine::pair_hmm::HmmRead;
use gatk_engine::pairhmm_gkl::{
    full_prob_pair, glibc_log10, glibc_log10f, reads_likelihoods_given_haplotype_log10,
    reads_likelihoods_given_haplotypes_log10, Variant,
};
use std::fmt::Write as _;

struct Read {
    bases: Vec<u8>,
    q: Vec<u8>,
    i: Vec<u8>,
    d: Vec<u8>,
    c: Vec<u8>,
}

struct Batch {
    reads: Vec<Read>,
    haps: Vec<Vec<u8>>,
}

/// SplitMix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + self.below(hi - lo)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn pick(&mut self, from: &[u8]) -> u8 {
        from[self.below(from.len())]
    }
}

const ACGT: &[u8] = b"ACGT";

fn random_seq(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| rng.pick(ACGT)).collect()
}

/// Deletes, inserts before, or substitutes each base with probability rate/3 each.
fn mutate(rng: &mut Rng, seq: &[u8], rate: f64) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() + 8);
    for &b in seq {
        let roll = rng.unit();
        if roll < rate / 3.0 {
            continue;
        }
        if roll < 2.0 * rate / 3.0 {
            out.push(rng.pick(ACGT));
        }
        out.push(if (2.0 * rate / 3.0..rate).contains(&roll) {
            rng.pick(ACGT)
        } else {
            b
        });
    }
    if out.is_empty() {
        out.push(b'A');
    }
    out
}

fn constant(bases: Vec<u8>, q: u8, i: u8, d: u8, c: u8) -> Read {
    let n = bases.len();
    Read {
        bases,
        q: vec![q; n],
        i: vec![i; n],
        d: vec![d; n],
        c: vec![c; n],
    }
}

fn generated() -> Vec<Batch> {
    let mut rng = Rng(20_261_130);
    let mut batches = Vec::new();
    // Realistic: a region's haplotypes against reads drawn from them, HaplotypeCaller's qualities.
    for _ in 0..1800 {
        let n = rng.range(60, 420);
        let reference = random_seq(&mut rng, n);
        let mut haps = vec![reference.clone()];
        for _ in 0..rng.range(1, 6) {
            let rate = [0.002, 0.01, 0.03][rng.below(3)];
            haps.push(mutate(&mut rng, &reference, rate));
        }
        let mut reads = Vec::new();
        for _ in 0..rng.range(4, 24) {
            let hap = haps[rng.below(haps.len())].clone();
            let length = rng.range(20, 160);
            let start = rng.below((hap.len() + 1).saturating_sub(length).max(1));
            let rate = [0.0, 0.01, 0.05, 0.15][rng.below(4)];
            let bases = mutate(&mut rng, &hap[start..(start + length).min(hap.len())], rate);
            let n = bases.len();
            let indel = |rng: &mut Rng| [45, 45, 45, 10, 30, 40][rng.below(6)];
            reads.push(Read {
                q: (0..n).map(|_| 2 + rng.below(59) as u8).collect(),
                i: (0..n).map(|_| indel(&mut rng)).collect(),
                d: (0..n).map(|_| indel(&mut rng)).collect(),
                c: vec![10; n],
                bases,
            });
        }
        batches.push(Batch { reads, haps });
    }
    // Every quality anywhere, N and other bytes, unrelated sequences.
    for _ in 0..400 {
        let noisy = |rng: &mut Rng, n: usize, odd: &[u8]| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    if rng.unit() < 0.05 {
                        rng.pick(odd)
                    } else {
                        rng.pick(ACGT)
                    }
                })
                .collect()
        };
        let haps = (0..rng.range(1, 4))
            .map(|_| {
                let n = rng.range(1, 200);
                noisy(&mut rng, n, b"ACGTNacgtX.")
            })
            .collect();
        let reads = (0..rng.range(1, 12))
            .map(|_| {
                let n = rng.range(1, 180);
                let quals = |rng: &mut Rng| (0..n).map(|_| rng.below(128) as u8).collect();
                Read {
                    bases: noisy(&mut rng, n, b"ACGTNnRX-"),
                    q: quals(&mut rng),
                    i: quals(&mut rng),
                    d: quals(&mut rng),
                    c: quals(&mut rng),
                }
            })
            .collect();
        batches.push(Batch { reads, haps });
    }
    // Edge cases: one-base pairs at the quality extremes, an f64 fallback, an f64 underflowing
    // to zero, and long reads.
    let hap = random_seq(&mut rng, 3000);
    let reads = vec![
        constant(b"A".to_vec(), 0, 0, 0, 0),
        constant(b"A".to_vec(), 127, 127, 127, 127),
        constant(b"N".to_vec(), 30, 45, 45, 10),
        constant(vec![b'C'; 150], 40, 45, 45, 10),
        constant(vec![b'T'; 2000], 60, 45, 45, 10),
        constant(hap[100..2600].to_vec(), 30, 45, 45, 10),
        constant(mutate(&mut rng, &hap[500..1500], 0.05), 25, 40, 40, 10),
    ];
    batches.push(Batch {
        reads,
        haps: vec![
            hap.clone(),
            b"A".to_vec(),
            b"N".to_vec(),
            vec![b'A'; 10],
            hap[..200].to_vec(),
        ],
    });
    // Gap qualities near zero, where a cell can outgrow the initial constant: GKL overflows to inf
    // or NaN, or passes 2^127 (2^1023) and stays finite where the doubled matrix would not.
    let random = random_seq(&mut rng, 100);
    for gap in [0, 1, 3] {
        for c in [0, 5, 10] {
            let mut reads = Vec::new();
            for n in (1..=60).step_by(3) {
                reads.push(constant(vec![b'A'; n], 40, gap, gap, c));
                reads.push(constant(vec![b'N'; n], 40, gap, gap, c));
                let mut tail = vec![b'A'; n.saturating_sub(3)];
                tail.extend(&b"CCC"[..n.min(3)]);
                reads.push(constant(tail, 40, gap, gap, c));
            }
            reads.push(constant(vec![b'A'; 250], 40, gap, gap, c));
            let haps = vec![
                vec![b'A'; 100],
                random.clone(),
                vec![b'A'; 300],
                vec![b'A'; 20],
            ];
            batches.push(Batch { reads, haps });
        }
    }
    batches
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

fn unhex(text: &str) -> Vec<u8> {
    (0..text.len() / 2)
        .map(|k| u8::from_str_radix(&text[2 * k..2 * k + 2], 16).unwrap())
        .collect()
}

fn write(batches: &[Batch]) -> String {
    let mut out = String::new();
    for batch in batches {
        let _ = writeln!(out, "B {} {}", batch.reads.len(), batch.haps.len());
        for r in &batch.reads {
            let bases = String::from_utf8_lossy(&r.bases);
            let _ = writeln!(
                out,
                "R {bases} {} {} {} {}",
                hex(&r.q),
                hex(&r.i),
                hex(&r.d),
                hex(&r.c)
            );
        }
        for h in &batch.haps {
            let _ = writeln!(out, "H {}", String::from_utf8_lossy(h));
        }
    }
    out
}

fn parse(text: &str) -> Vec<Batch> {
    let mut lines = text.lines();
    let mut batches = Vec::new();
    while let Some(line) = lines.next() {
        let Some(sizes) = line.strip_prefix("B ") else {
            continue;
        };
        let (nr, nh) = sizes.split_once(' ').unwrap();
        let reads = (0..nr.parse::<usize>().unwrap())
            .map(|_| {
                let f: Vec<&str> = lines.next().unwrap().split(' ').collect();
                Read {
                    bases: f[1].as_bytes().to_vec(),
                    q: unhex(f[2]),
                    i: unhex(f[3]),
                    d: unhex(f[4]),
                    c: unhex(f[5]),
                }
            })
            .collect();
        let haps = (0..nh.parse::<usize>().unwrap())
            .map(|_| lines.next().unwrap().as_bytes()[2..].to_vec())
            .collect();
        batches.push(Batch { reads, haps });
    }
    batches
}

/// The port's answer for each pair of a batch, read-major, as the harness prints it; and whether
/// each pair took the f64 fallback.
fn port_lines(variant: Variant, use_double: bool, batch: &Batch) -> Vec<(String, bool)> {
    let reads: Vec<HmmRead<'_>> = batch
        .reads
        .iter()
        .map(|r| HmmRead {
            bases: &r.bases,
            quals: &r.q,
            insertion_quals: &r.i,
            deletion_quals: &r.d,
            gap_continuation: &r.c,
        })
        .collect();
    // Every haplotype at once, resuming from shared prefixes, held to one haplotype at a time.
    let haps: Vec<&[u8]> = batch.haps.iter().map(Vec::as_slice).collect();
    let mut all = vec![0.0; haps.len() * reads.len()];
    reads_likelihoods_given_haplotypes_log10(variant, use_double, &haps, &reads, &mut all);
    let per_hap: Vec<&[f64]> = all.chunks(reads.len().max(1)).collect();
    for (h, shared) in haps.iter().zip(&per_hap) {
        let mut out = vec![0.0; reads.len()];
        reads_likelihoods_given_haplotype_log10(variant, use_double, h, &reads, &mut out);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(shared), bits(&out), "prefix sharing moved a bit");
    }
    let mut lines = Vec::new();
    for (r, read) in reads.iter().enumerate() {
        for (a, hap) in batch.haps.iter().enumerate() {
            let (f, d) = full_prob_pair(variant, false, hap, read);
            let scalar = full_prob_pair(variant, true, hap, read);
            assert_eq!(
                (f.to_bits(), d.to_bits()),
                (scalar.0.to_bits(), scalar.1.to_bits()),
                "vector body differs from the scalar one"
            );
            let line = format!(
                "{:016x} {:08x} {:016x}",
                per_hap[a][r].to_bits(),
                f.to_bits(),
                d.to_bits()
            );
            lines.push((line, use_double || f < f32::from_bits(0x10fd_87b6)));
        }
    }
    lines
}

fn fnv(lines: &[String]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for byte in lines
        .iter()
        .flat_map(|l| l.bytes().chain(std::iter::once(b'\n')))
    {
        h = (h ^ byte as u64).wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

fn digests_path(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("tests/data/gkl_pairhmm_{name}.digests"))
}

fn digests(name: &str) -> Vec<u64> {
    let path = digests_path(name);
    std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .map(|l| u64::from_str_radix(l, 16).unwrap())
        .collect()
}

fn check_digests(variant: Variant, use_double: bool, name: &str) {
    let batches = generated();
    // shortcut: GKL_BLESS writes the port's own digests; only the avx512 file is made this way,
    // until an AVX-512 host's oracle run (GKL_DIGESTS_OUT) replaces it.
    if std::env::var("GKL_BLESS").as_deref() == Ok(name) {
        let text: String = batches
            .iter()
            .map(|b| {
                format!(
                    "{:016x}\n",
                    fnv(&port_lines(variant, use_double, b)
                        .into_iter()
                        .map(|(l, _)| l)
                        .collect::<Vec<_>>())
                )
            })
            .collect();
        std::fs::write(digests_path(name), text).unwrap();
        return;
    }
    let expected = digests(name);
    assert_eq!(
        expected.len(),
        batches.len(),
        "{name}: one digest per batch"
    );
    let (mut pairs, mut fallback) = (0, 0);
    for (k, batch) in batches.iter().enumerate() {
        let lines = port_lines(variant, use_double, batch);
        pairs += lines.len();
        fallback += lines.iter().filter(|(_, f)| *f).count();
        let text: Vec<String> = lines.into_iter().map(|(l, _)| l).collect();
        assert_eq!(
            fnv(&text),
            expected[k],
            "{name}: batch {k} differs from GKL; rerun against_oracle for the pair"
        );
    }
    eprintln!("{name}: {pairs} pairs match the digests, {fallback} through the f64 fallback");
}

#[test]
fn avx2_matches_gkl() {
    check_digests(Variant::Avx2, false, "avx2");
}

#[test]
fn avx2_double_precision_matches_gkl() {
    check_digests(Variant::Avx2, true, "avx2_double");
}

/// Rosetta has no AVX-512, so until an AVX-512 host's oracle run replaces them these digests are
/// the port's own (`GKL_BLESS=avx512`): a regression guard, not yet a GKL check. The FMA order
/// they encode was read from GKL's disassembly; `x86-validation.yml` runs `against_oracle` with
/// `GKL_VARIANT=avx512` on AVX-512 runners and uploads the oracle's digests.
#[test]
fn avx512_matches_gkl() {
    check_digests(Variant::Avx512, false, "avx512");
}

#[test]
#[ignore = "writes the oracle's input; needs GKL_VECTORS_OUT"]
fn write_vectors() {
    let path = std::env::var("GKL_VECTORS_OUT").expect("GKL_VECTORS_OUT");
    std::fs::write(path, write(&generated())).unwrap();
}

#[test]
#[ignore = "needs an oracle run: GKL_ORACLE_OUT, GKL_VARIANT, optional GKL_VECTORS_IN, GKL_USE_DOUBLE"]
fn against_oracle() {
    let variant = match std::env::var("GKL_VARIANT").as_deref() {
        Ok("avx512") => Variant::Avx512,
        _ => Variant::Avx2,
    };
    let use_double = std::env::var("GKL_USE_DOUBLE").is_ok();
    let batches = match std::env::var("GKL_VECTORS_IN") {
        Ok(path) => parse(&std::fs::read_to_string(path).unwrap()),
        Err(_) => generated(),
    };
    let oracle =
        std::fs::read_to_string(std::env::var("GKL_ORACLE_OUT").expect("GKL_ORACLE_OUT")).unwrap();
    let mut oracle = oracle.lines();
    let (mut pairs, mut fallback, mut worst, mut differing) = (0usize, 0usize, 0u64, 0usize);
    let mut oracle_digests = String::new();
    for (k, batch) in batches.iter().enumerate() {
        let mut expected = Vec::new();
        for (line, took_fallback) in port_lines(variant, use_double, batch) {
            let want = oracle.next().expect("oracle output ends early").to_string();
            let ulp = |s: &str| u64::from_str_radix(&s[..16], 16).unwrap() as i64;
            let distance = ulp(&line).abs_diff(ulp(&want));
            if line != want {
                if differing < 10 {
                    eprintln!("batch {k} pair {}: port {line} gkl {want}", expected.len());
                }
                differing += 1;
            }
            worst = worst.max(distance);
            pairs += 1;
            fallback += took_fallback as usize;
            expected.push(want);
        }
        let _ = writeln!(oracle_digests, "{:016x}", fnv(&expected));
    }
    assert!(
        oracle.next().is_none(),
        "oracle output has more pairs than the vectors"
    );
    eprintln!(
        "{pairs} pairs: {differing} differ, max likelihood ULP {worst}, {fallback} ({:.3}%) took the f64 fallback",
        100.0 * fallback as f64 / pairs as f64
    );
    if let Ok(path) = std::env::var("GKL_DIGESTS_OUT") {
        std::fs::write(path, oracle_digests).unwrap();
    }
    assert_eq!(differing, 0);
}

/// glibc 2.35's `log10f` over every positive normal float and its `log10` over 2^26 sampled
/// doubles (a third with mantissas near 1, where `log` takes its other path), as per-chunk FNV
/// hashes from `tools/gkl-pairhmm/logchk.c` run against that libm.
#[test]
#[ignore = "needs GLIBC_LOG10_HASHES from tools/gkl-pairhmm/logchk.c"]
fn glibc_log10_matches_libm() {
    let path = std::env::var("GLIBC_LOG10_HASHES").expect("GLIBC_LOG10_HASHES");
    let mut differ = Vec::new();
    let mut checked = 0;
    let mut doubles = Rng(20_261_130);
    for line in std::fs::read_to_string(path).unwrap().lines() {
        let mut fields = line.split(' ');
        let (kind, chunk, want) = (
            fields.next().unwrap(),
            fields.next().unwrap(),
            fields.next().unwrap(),
        );
        let chunk = u32::from_str_radix(chunk, 16).unwrap();
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        if kind == "f" {
            for bits in chunk << 20..(chunk + 1) << 20 {
                h = (h ^ glibc_log10f(f32::from_bits(bits)).to_bits() as u64)
                    .wrapping_mul(0x0000_0100_0000_01b3);
            }
        } else {
            for _ in 0..1 << 20 {
                let r = doubles.next();
                let exponent = 1 + (r >> 2) % 2046;
                let mantissa = match r & 3 {
                    0 => (r >> 13) & 0xffff_ffff_ffff,
                    1 => 0xf_ffff_ffff_ffff - ((r >> 13) & 0xffff_ffff_ffff),
                    _ => doubles.next() & 0xf_ffff_ffff_ffff,
                };
                let x = f64::from_bits(exponent << 52 | mantissa);
                h = (h ^ glibc_log10(x).to_bits()).wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
        checked += 1;
        if format!("{h:016x}") != want {
            differ.push(format!("{kind} {chunk:03x}"));
        }
    }
    eprintln!(
        "{checked} chunks, {} differ: {:?}",
        differ.len(),
        &differ[..differ.len().min(20)]
    );
    assert!(differ.is_empty());
}

type Kernel = dyn Fn(&[u8], &[HmmRead<'_>], &mut [f64]);

/// Kernel time over `GKL_VECTORS_IN`: the Java kernel, then both GKL variants, best of three.
#[test]
#[ignore = "a timing; needs GKL_VECTORS_IN"]
fn bench_kernels() {
    let batches = parse(
        &std::fs::read_to_string(std::env::var("GKL_VECTORS_IN").expect("GKL_VECTORS_IN")).unwrap(),
    );
    let reads: Vec<Vec<HmmRead<'_>>> = batches
        .iter()
        .map(|b| {
            b.reads
                .iter()
                .map(|r| HmmRead {
                    bases: &r.bases,
                    quals: &r.q,
                    insertion_quals: &r.i,
                    deletion_quals: &r.d,
                    gap_continuation: &r.c,
                })
                .collect()
        })
        .collect();
    let cells: usize = batches
        .iter()
        .map(|b| {
            b.reads.iter().map(|r| r.bases.len()).sum::<usize>()
                * b.haps.iter().map(Vec::len).sum::<usize>()
        })
        .sum();
    let time = |name: &str, run: &Kernel| {
        let best = (0..3)
            .map(|_| {
                let start = std::time::Instant::now();
                for (batch, reads) in batches.iter().zip(&reads) {
                    let mut out = vec![0.0; reads.len()];
                    for hap in &batch.haps {
                        run(hap, reads, &mut out);
                        std::hint::black_box(&out);
                    }
                }
                start.elapsed()
            })
            .min()
            .unwrap();
        eprintln!(
            "{name}: {:.3} s, {:.3} ns/cell",
            best.as_secs_f64(),
            best.as_nanos() as f64 / cells as f64
        );
    };
    // GKL_BENCH picks one kernel, so `/usr/bin/time -l` counts its instructions alone.
    let only = std::env::var("GKL_BENCH").unwrap_or_default();
    let wanted = |name: &str| only.is_empty() || only == name;
    if wanted("java") {
        time("java", &|h, r, o| {
            gatk_engine::pair_hmm::reads_likelihoods_given_haplotype_log10(h, r, o)
        });
    }
    if wanted("avx2") {
        time("avx2", &|h, r, o| {
            reads_likelihoods_given_haplotype_log10(Variant::Avx2, false, h, r, o)
        });
    }
    if wanted("avx512") {
        time("avx512", &|h, r, o| {
            reads_likelihoods_given_haplotype_log10(Variant::Avx512, false, h, r, o)
        });
    }
}
