//! `pairhmm_gkl::pdhmm` against Intel GKL 0.9.1's own `libgkl_pdhmm.so`, the one in the GATK
//! 4.7.0.0 jar. `tools/gkl-pdhmm/harness.c` is the oracle: it calls GKL's real JNI entry points
//! (`initNative`, `computeLikelihoodsNative`) through a fake JNIEnv, so GKL's own batching picks
//! the vector and the scalar pairs. Each batch here is one `computeLikelihoodsNative` call; the
//! harness prints each pair's likelihood bits, read-major, or the one exception GKL throws.
//!
//! The vectors are generated here from a fixed seed, so only per-batch digests are committed
//! (`tests/data/gkl_pdhmm_*.digests`), one file per kernel, with and without MXCSR.FTZ. They hold
//! seeded batches with SNP and deletion flags (one-base deletions, a deletion still open at the
//! haplotype's end, a deletion's end on the last base, stray flags), pair counts that leave
//! remainders for both vector widths, reads around multiples of the four unrolled rows, N,
//! lower-case and other bytes, base qualities of 128 and up, low gap qualities that overflow,
//! long unrelated pairs that underflow, a call cut into two batches by a 1 MB limit, and every
//! status: a negative gap quality in a vector pair and in a remainder pair, a base GKL's scalar
//! kernel cannot match at a SNP, empty inputs. Every NaN compares as one value: Java cannot tell
//! NaNs apart, and x86's default NaN is not arm64's.
//!
//! To regenerate or check against a fresh oracle run (`tools/gkl-pdhmm/oracle.sh`):
//!
//! * `GKL_VECTORS_OUT=v.txt cargo test --test gkl_pdhmm -- --ignored write_vectors`
//! * `GKL_ORACLE_OUT=o.txt GKL_KERNEL=scalar|avx2|avx512 [GKL_FTZ=1] [GKL_DIGESTS_OUT=d]
//!   cargo test --test gkl_pdhmm -- --ignored against_oracle` compares every pair.

use gatk_engine::pair_hmm::HmmRead;
use gatk_engine::pairhmm_gkl::pdhmm::{Kernel, NativePd};
use std::fmt::Write as _;

/// The limit every run uses (`GKL_MEM_MB=1`): it cuts the largest batch in two.
const MEMORY_LIMIT_MB: i32 = 1;

struct Read {
    bases: Vec<u8>,
    q: Vec<u8>,
    i: Vec<u8>,
    d: Vec<u8>,
    c: Vec<u8>,
}

struct Hap {
    bases: Vec<u8>,
    pd: Vec<u8>,
}

struct Batch {
    reads: Vec<Read>,
    haps: Vec<Hap>,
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
    fn chance(&mut self, percent: usize) -> bool {
        self.below(100) < percent
    }
    fn pick(&mut self, from: &[u8]) -> u8 {
        from[self.below(from.len())]
    }
}

const ACGT: &[u8] = b"ACGT";
/// SNP, DEL_START, DEL_END, A, C, G, T, N.
const SNP: u8 = 1;
const DEL_START: u8 = 2;
const DEL_END: u8 = 4;

fn random_seq(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| rng.pick(ACGT)).collect()
}

/// A haplotype with SNP and deletion flags; `odd` adds N, lower-case bases and stray flags.
fn haplotype(rng: &mut Rng, n: usize, odd: bool) -> Hap {
    let mut bases = random_seq(rng, n);
    let mut pd = vec![0u8; n];
    for flags in pd.iter_mut() {
        if rng.chance(8) {
            // SNP with one to four alternate bases.
            *flags |= SNP | (((rng.below(15) + 1) as u8) << 3);
        }
    }
    for _ in 0..rng.below(4) {
        let start = rng.below(n);
        let end = (start + rng.below(6)).min(n - 1);
        pd[start] |= DEL_START;
        pd[end] |= DEL_END;
    }
    match rng.below(10) {
        // A deletion still open at the haplotype's end: Java and GKL's scalar kernel carry it
        // into the next row, GKL's lanes do not.
        0 => pd[n - 1] = DEL_START,
        1 => pd[n - 1] |= DEL_END,
        _ => {}
    }
    if odd {
        for k in 0..n {
            match rng.below(40) {
                0 => bases[k] = b'N',
                1 => bases[k] = bases[k].to_ascii_lowercase(),
                2 => pd[k] = rng.next() as u8,
                3 => pd[k] |= 128,
                _ => {}
            }
        }
    }
    Hap { bases, pd }
}

/// A read drawn from `source` with substitutions and indels, or unrelated when `source` is empty.
fn read_from(rng: &mut Rng, source: &[u8], n: usize) -> Vec<u8> {
    if source.is_empty() {
        return random_seq(rng, n);
    }
    let start = rng.below(source.len());
    let mut bases = Vec::with_capacity(n);
    let mut k = start;
    while bases.len() < n {
        let base = source[k % source.len()];
        match rng.below(50) {
            0 => bases.push(rng.pick(ACGT)),
            1 => k += 1,
            2 => {
                bases.push(base);
                bases.push(rng.pick(ACGT));
            }
            _ => bases.push(base),
        }
        k += 1;
    }
    bases.truncate(n);
    bases
}

fn qualities(rng: &mut Rng, n: usize, lo: usize, hi: usize) -> Vec<u8> {
    (0..n).map(|_| rng.range(lo, hi) as u8).collect()
}

/// A read with GATK-like qualities, or, when `odd`, any of the bytes GKL takes.
fn read(rng: &mut Rng, source: &[u8], n: usize, odd: bool) -> Read {
    let mut bases = read_from(rng, source, n);
    let mut q = qualities(rng, n, 6, 61);
    let (mut i, mut d) = if rng.chance(50) {
        (vec![45; n], vec![45; n])
    } else {
        (qualities(rng, n, 6, 61), qualities(rng, n, 6, 61))
    };
    let mut c = if rng.chance(70) {
        vec![10; n]
    } else {
        qualities(rng, n, 6, 41)
    };
    if odd {
        for k in 0..n {
            match rng.below(30) {
                0 => bases[k] = b'N',
                1 => bases[k] = bases[k].to_ascii_lowercase(),
                2 => q[k] = rng.range(61, 128) as u8,
                3 => q[k] = rng.range(128, 255) as u8,
                4 => i[k] = rng.below(128) as u8,
                5 => d[k] = rng.below(128) as u8,
                6 => c[k] = rng.below(6) as u8,
                _ => {}
            }
        }
    }
    Read { bases, q, i, d, c }
}

/// `n` reads of `lengths` against `haps`, drawn from a random haplotype or unrelated.
fn reads(rng: &mut Rng, haps: &[Hap], n: usize, lengths: (usize, usize), odd: bool) -> Vec<Read> {
    (0..n)
        .map(|_| {
            let length = rng.range(lengths.0, lengths.1);
            let source = if rng.chance(85) {
                haps[rng.below(haps.len())].bases.clone()
            } else {
                Vec::new()
            };
            read(rng, &source, length, odd)
        })
        .collect()
}

fn generated() -> Vec<Batch> {
    let mut rng = Rng(0x5044_484d_4743_4b4c);
    let mut batches = Vec::new();
    // Seeded batches: pair counts of every remainder, reads around multiples of four.
    for k in 0..160 {
        let odd = k % 4 == 3;
        let haps: Vec<Hap> = (0..rng.range(1, 8))
            .map(|_| {
                let n = rng.range(1, 90);
                haplotype(&mut rng, n, odd)
            })
            .collect();
        let n = rng.range(1, 10);
        let reads = reads(&mut rng, &haps, n, (1, 50), odd);
        batches.push(Batch { reads, haps });
    }
    // Long pairs, related and not: the unrelated ones underflow.
    for _ in 0..12 {
        let haps: Vec<Hap> = (0..rng.range(1, 5))
            .map(|_| {
                let n = rng.range(150, 400);
                haplotype(&mut rng, n, false)
            })
            .collect();
        let n = rng.range(2, 7);
        let reads = reads(&mut rng, &haps, n, (100, 180), false);
        batches.push(Batch { reads, haps });
    }
    // One-base reads and haplotypes.
    let one_hap = vec![
        Hap {
            bases: b"A".to_vec(),
            pd: vec![0],
        },
        Hap {
            bases: b"C".to_vec(),
            pd: vec![SNP | 8 | 16],
        },
        Hap {
            bases: b"G".to_vec(),
            pd: vec![DEL_START | DEL_END],
        },
    ];
    let one_reads = (0..5).map(|_| read(&mut rng, b"ACGT", 1, false)).collect();
    batches.push(Batch {
        reads: one_reads,
        haps: one_hap,
    });
    // Gap qualities of 0 to 2: paths die, and answers are `-inf`.
    for _ in 0..3 {
        let haps: Vec<Hap> = (0..rng.range(1, 4))
            .map(|_| haplotype(&mut rng, 60, false))
            .collect();
        let mut low = reads(&mut rng, &haps, 5, (30, 60), false);
        for r in &mut low {
            for q in [&mut r.i, &mut r.d, &mut r.c] {
                q.iter_mut().for_each(|v| *v = rng.below(3) as u8);
            }
        }
        batches.push(Batch { reads: low, haps });
    }
    // A homopolymer with insertion and deletion qualities of 0: every match passes all its mass
    // on to both an insertion and a deletion, so each row about doubles. Short reads give answers
    // above zero, which the scalar kernel fails; longer ones infinite cells, and NaN where one
    // meets the match-to-match of zero.
    for (lengths, hap_len) in [((1, 5), 10), ((10, 30), 40), ((40, 80), 80)] {
        let mut hap = Hap {
            bases: vec![b'A'; hap_len],
            pd: vec![0; hap_len],
        };
        hap.pd[hap_len / 2] = DEL_START;
        hap.pd[hap_len / 2 + 2] = DEL_END;
        let homopolymer = (0..6)
            .map(|_| {
                let n = rng.range(lengths.0, lengths.1);
                Read {
                    bases: vec![b'A'; n],
                    q: vec![40; n],
                    i: vec![0; n],
                    d: vec![0; n],
                    c: vec![40; n],
                }
            })
            .collect();
        let plain = Hap {
            bases: vec![b'A'; hap_len],
            pd: vec![0; hap_len],
        };
        batches.push(Batch {
            reads: homopolymer,
            haps: vec![plain, hap],
        });
    }
    // Every base a Q40 mismatch, gaps at Q60: 134 to 143 bases take the answer across the
    // subnormals, where FTZ flushes what gradual underflow keeps.
    batches.push(Batch {
        reads: (134..144)
            .map(|n| Read {
                bases: vec![b'A'; n],
                q: vec![40; n],
                i: vec![60; n],
                d: vec![60; n],
                c: vec![60; n],
            })
            .collect(),
        haps: vec![Hap {
            bases: vec![b'C'; 200],
            pd: vec![0; 200],
        }],
    });
    // Two batches inside one call at a 1 MB limit: 40 × 30 pairs at 1374 bytes a pair.
    {
        let haps: Vec<Hap> = (0..30)
            .map(|k| haplotype(&mut rng, 290 + k % 11, false))
            .collect();
        let mut reads = reads(&mut rng, &haps, 40, (140, 151), false);
        reads[0] = read(&mut rng, &haps[0].bases, 150, false);
        batches.push(Batch { reads, haps });
    }
    // Statuses. 9 reads × 1 haplotype: pair 8 is a remainder pair for both widths.
    let status_hap = || Hap {
        bases: b"ACGTACGTACGTACGTACGT".to_vec(),
        pd: [SNP | 8 | 32, 0, 0, SNP | 64, 0, DEL_START, 0, DEL_END, 0, 0]
            .repeat(2)
            .to_vec(),
    };
    let nine = |rng: &mut Rng| -> Vec<Read> {
        (0..9)
            .map(|_| read(rng, b"ACGTACGTACGTACGTACGT", 12, false))
            .collect()
    };
    // A negative gap quality in a vector pair: every kernel throws.
    let mut r = nine(&mut rng);
    r[0].c[3] = 0x80;
    batches.push(Batch {
        reads: r,
        haps: vec![status_hap()],
    });
    // In a remainder pair only: the AVX kernels ignore it.
    for field in 0..3 {
        let mut r = nine(&mut rng);
        match field {
            0 => r[8].i[5] = 0xff,
            1 => r[8].d[0] = 0x90,
            _ => r[8].c[11] = 0xc0,
        }
        batches.push(Batch {
            reads: r,
            haps: vec![status_hap()],
        });
    }
    // A read base other than ACGTN at a SNP, in a vector pair and in a remainder pair: the lanes
    // take it as A, the scalar kernel stops filling priors there.
    for pair in [0usize, 8] {
        let mut r = nine(&mut rng);
        r[pair].bases[0] = b'X';
        r[pair].bases[3] = b'x';
        batches.push(Batch {
            reads: r,
            haps: vec![status_hap()],
        });
    }
    // No reads, no haplotypes.
    batches.push(Batch {
        reads: Vec::new(),
        haps: vec![status_hap()],
    });
    batches.push(Batch {
        reads: nine(&mut rng),
        haps: Vec::new(),
    });
    batches
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().fold(String::new(), |mut s, b| {
        let _ = write!(s, "{b:02x}");
        s
    })
}

fn write(batches: &[Batch]) -> String {
    let mut out = String::new();
    for batch in batches {
        let _ = writeln!(out, "B {} {}", batch.reads.len(), batch.haps.len());
        for r in &batch.reads {
            let _ = writeln!(
                out,
                "R {} {} {} {} {}",
                hex(&r.bases),
                hex(&r.q),
                hex(&r.i),
                hex(&r.d),
                hex(&r.c)
            );
        }
        for h in &batch.haps {
            let _ = writeln!(out, "H {} {}", hex(&h.bases), hex(&h.pd));
        }
    }
    out
}

/// A harness line as compared: every NaN as `nan`.
fn canonical(line: &str) -> String {
    match u64::from_str_radix(line, 16) {
        Ok(bits) if f64::from_bits(bits).is_nan() => "nan".to_string(),
        _ => line.to_string(),
    }
}

/// The port's lines for one call, as the harness prints them.
fn port_lines(kernel: Kernel, ftz: bool, batch: &Batch) -> Vec<String> {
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
    let haps: Vec<(&[u8], &[u8])> = batch
        .haps
        .iter()
        .map(|h| (h.bases.as_slice(), h.pd.as_slice()))
        .collect();
    let native = NativePd {
        kernel,
        memory_limit_mb: MEMORY_LIMIT_MB,
        ftz,
    };
    match native.compute(&haps, &reads) {
        Ok(values) => values
            .iter()
            .map(|v| canonical(&format!("{:016x}", v.to_bits())))
            .collect(),
        Err(failure) => {
            let (class, message) = failure.native();
            vec![format!("! {class}: {message}")]
        }
    }
}

/// The harness's output cut into one call's lines each.
fn oracle_calls(text: &str, batches: &[Batch]) -> Vec<Vec<String>> {
    let mut lines = text.lines();
    let calls = batches
        .iter()
        .map(|b| {
            let first = lines.next().expect("oracle output ends early");
            if first.starts_with('!') {
                return vec![first.to_string()];
            }
            let mut call = vec![canonical(first)];
            for _ in 1..b.reads.len() * b.haps.len() {
                call.push(canonical(lines.next().expect("oracle output ends early")));
            }
            call
        })
        .collect();
    assert!(lines.next().is_none(), "oracle output has more lines");
    calls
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
        .join(format!("tests/data/gkl_pdhmm_{name}.digests"))
}

fn check_digests(kernel: Kernel, ftz: bool, name: &str) {
    let batches = generated();
    // shortcut: GKL_BLESS writes the port's own digests; only the avx512 files are made this way,
    // until an AVX-512 host's oracle run (GKL_DIGESTS_OUT) replaces them.
    if std::env::var("GKL_BLESS").as_deref() == Ok(name) {
        let text: String = batches
            .iter()
            .map(|b| format!("{:016x}\n", fnv(&port_lines(kernel, ftz, b))))
            .collect();
        std::fs::write(digests_path(name), text).unwrap();
        return;
    }
    let path = digests_path(name);
    let expected: Vec<u64> = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .map(|l| u64::from_str_radix(l, 16).unwrap())
        .collect();
    assert_eq!(expected.len(), batches.len(), "{name}: one digest per call");
    let (mut pairs, mut thrown) = (0, 0);
    for (k, batch) in batches.iter().enumerate() {
        let lines = port_lines(kernel, ftz, batch);
        if lines[0].starts_with('!') {
            thrown += 1;
        } else {
            pairs += lines.len();
        }
        assert_eq!(
            fnv(&lines),
            expected[k],
            "{name}: call {k} differs from GKL; rerun against_oracle for the pair"
        );
    }
    eprintln!("{name}: {pairs} pairs and {thrown} exceptions match the digests");
}

#[test]
fn scalar_matches_gkl() {
    check_digests(Kernel::Scalar, false, "scalar");
}

#[test]
fn scalar_ftz_matches_gkl() {
    check_digests(Kernel::Scalar, true, "scalar_ftz");
}

#[test]
fn avx2_matches_gkl() {
    check_digests(Kernel::Avx2, false, "avx2");
}

#[test]
fn avx2_ftz_matches_gkl() {
    check_digests(Kernel::Avx2, true, "avx2_ftz");
}

/// Rosetta has no AVX-512, so until an AVX-512 host's oracle run replaces them these digests are
/// the port's own (`GKL_BLESS=avx512`, `avx512_ftz`): a regression guard, not yet a GKL check.
/// The FMA order they encode was read from GKL's disassembly.
#[test]
fn avx512_matches_gkl() {
    check_digests(Kernel::Avx512, false, "avx512");
}

#[test]
fn avx512_ftz_matches_gkl() {
    check_digests(Kernel::Avx512, true, "avx512_ftz");
}

/// The vectors reach what they are for: both statuses, results above zero and non-finite cells,
/// and pairs where FTZ moves a bit.
#[test]
fn vectors_reach_the_edge_cases() {
    let batches = generated();
    let lines = |kernel, ftz| -> Vec<Vec<String>> {
        batches.iter().map(|b| port_lines(kernel, ftz, b)).collect()
    };
    let (scalar, avx2, avx2_ftz) = (
        lines(Kernel::Scalar, false),
        lines(Kernel::Avx2, false),
        lines(Kernel::Avx2, true),
    );
    let thrown = |calls: &[Vec<String>], what: &str| {
        calls
            .iter()
            .filter(|c| c[0].starts_with('!') && c[0].contains(what))
            .count()
    };
    assert!(thrown(&scalar, "Failure while computing") > 0);
    assert!(thrown(&scalar, "Input arrays aren't valid") >= 6);
    assert_eq!(thrown(&avx2, "Input arrays aren't valid"), 1);
    assert_eq!(thrown(&avx2, "Input arrays are empty"), 2);
    let values = avx2.iter().flatten().filter(|l| !l.starts_with('!'));
    assert!(values.clone().any(|l| l == "nan"));
    assert!(values
        .clone()
        .any(|l| { u64::from_str_radix(l, 16).is_ok_and(|b| f64::from_bits(b) > 0.0) }));
    let ftz_moved = avx2
        .iter()
        .flatten()
        .zip(avx2_ftz.iter().flatten())
        .filter(|(a, b)| a != b)
        .count();
    assert!(ftz_moved > 0, "no pair where FTZ moves a bit");
}

#[test]
#[ignore = "writes the oracle's input; needs GKL_VECTORS_OUT"]
fn write_vectors() {
    let path = std::env::var("GKL_VECTORS_OUT").expect("GKL_VECTORS_OUT");
    std::fs::write(path, write(&generated())).unwrap();
}

#[test]
#[ignore = "needs an oracle run: GKL_ORACLE_OUT, GKL_KERNEL, optional GKL_FTZ, GKL_DIGESTS_OUT"]
fn against_oracle() {
    let kernel = match std::env::var("GKL_KERNEL").as_deref() {
        Ok("scalar") => Kernel::Scalar,
        Ok("avx2") => Kernel::Avx2,
        Ok("avx512") => Kernel::Avx512,
        other => panic!("GKL_KERNEL={other:?}: expected scalar, avx2 or avx512"),
    };
    let ftz = std::env::var("GKL_FTZ").is_ok();
    let batches = generated();
    let oracle =
        std::fs::read_to_string(std::env::var("GKL_ORACLE_OUT").expect("GKL_ORACLE_OUT")).unwrap();
    let calls = oracle_calls(&oracle, &batches);
    let (mut pairs, mut differing) = (0usize, 0usize);
    let mut digests = String::new();
    for (k, (batch, want)) in batches.iter().zip(&calls).enumerate() {
        let got = port_lines(kernel, ftz, batch);
        if got.len() != want.len() {
            eprintln!("call {k}: port {:?} gkl {:?}", got.first(), want.first());
            differing += 1;
        } else {
            for (p, (g, w)) in got.iter().zip(want).enumerate() {
                if g != w {
                    if differing < 20 {
                        eprintln!("call {k} pair {p}: port {g} gkl {w}");
                    }
                    differing += 1;
                }
            }
        }
        pairs += want.len();
        let _ = writeln!(digests, "{:016x}", fnv(want));
    }
    eprintln!("{} calls, {pairs} lines: {differing} differ", calls.len());
    if let Ok(path) = std::env::var("GKL_DIGESTS_OUT") {
        std::fs::write(path, digests).unwrap();
    }
    assert_eq!(differing, 0);
}
