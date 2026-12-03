//! Conformance for `LoglessPairHMM` against GATK 4.6.2.0.
//!
//! Golden from `tools/readfilter-conformance/PairHmmDump.java`, which ran three implementations
//! over twelve read and haplotype pairs and printed each likelihood as its RAW BITS as well as its
//! decimal form. The port targets the scalar `LoglessPairHMM`, which is the one the oracle
//! contract pins.
//!
//! # What this suite is for
//!
//!  * **every one of the twelve likelihoods, compared as bits and not as decimals**;
//!  * **the initial condition, which is what keeps the linear recursion from underflowing**;
//!  * **the transition probabilities, whose match-to-match term is a cached expression and not
//!    `1 - 10^x`**;
//!  * **and the tristate correction a mismatch pays.**

use gatk_corpus as corpus;
use gatk_engine::pair_hmm::{
    approximate_log10_sum_log10, initial_condition, initial_condition_log10, match_to_match_prob,
    prior, qual_to_trans_probs, read_likelihood_given_haplotype_log10, DELETION_TO_DELETION,
    INDEL_TO_MATCH, INSERTION_TO_INSERTION, MATCH_TO_DELETION, MATCH_TO_INSERTION, MATCH_TO_MATCH,
    TRISTATE_CORRECTION,
};

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/pair_hmm.txt.gz"),
    )
}

/// One case's LoglessPairHMM answer, as the bits the golden holds.
fn bits(text: &str, label: &str) -> u64 {
    bits_of(text, label, "LoglessPairHMM")
}

/// One case's answer from one implementation, as the bits the golden holds.
fn bits_of(text: &str, label: &str, implementation: &str) -> u64 {
    let prefix = format!("likelihood\t{label}\t{implementation}=");
    let row = text
        .lines()
        .find(|line| line.starts_with(&prefix))
        .map(|line| line[prefix.len()..].to_string())
        .unwrap_or_else(|| panic!("likelihood/{label}"));
    let (hex, _) = row.split_once(',').expect("bits and a decimal");
    u64::from_str_radix(hex, 16).expect("the bits")
}

/// One pair of the fixture: the haplotype, the read, and the four qualities.
struct Pair {
    label: &'static str,
    haplotype: &'static str,
    read: &'static str,
    base: u8,
    insertion: u8,
    deletion: u8,
    gap: u8,
}

const PAIRS: [Pair; 12] = [
    Pair {
        label: "identical",
        haplotype: "ACGTACGTACGT",
        read: "ACGTACGTACGT",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "one-mismatch",
        haplotype: "ACGTACGTACGT",
        read: "ACGTAAGTACGT",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "short-read",
        haplotype: "ACGTACGTACGTACGT",
        read: "ACGTACGT",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "deletion",
        haplotype: "ACGTACGTACGT",
        read: "ACGTACGT",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "insertion",
        haplotype: "ACGTACGT",
        read: "ACGTTTTTACGT",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "low-base-quality",
        haplotype: "ACGTACGTACGT",
        read: "ACGTAAGTACGT",
        base: 2,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "high-base-quality",
        haplotype: "ACGTACGTACGT",
        read: "ACGTAAGTACGT",
        base: 60,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "at-the-quality-threshold",
        haplotype: "ACGTACGTACGT",
        read: "ACGTAAGTACGT",
        base: 18,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "below-the-quality-threshold",
        haplotype: "ACGTACGTACGT",
        read: "ACGTAAGTACGT",
        base: 17,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "cheap-gaps",
        haplotype: "ACGTACGTACGT",
        read: "ACGTACGT",
        base: 30,
        insertion: 10,
        deletion: 10,
        gap: 5,
    },
    Pair {
        label: "long",
        haplotype: "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
        read: "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
    Pair {
        label: "homopolymer",
        haplotype: "AAAAAAAAAAAA",
        read: "AAAAAAAAAA",
        base: 30,
        insertion: 45,
        deletion: 45,
        gap: 10,
    },
];

fn likelihood(pair: &Pair) -> f64 {
    let read = pair.read.as_bytes();
    let quals = vec![pair.base; read.len()];
    let insertions = vec![pair.insertion; read.len()];
    let deletions = vec![pair.deletion; read.len()];
    let gaps = vec![pair.gap; read.len()];
    read_likelihood_given_haplotype_log10(
        pair.haplotype.as_bytes(),
        read,
        &quals,
        &insertions,
        &deletions,
        &gaps,
    )
}

/// Every one of the twelve, compared as bits.
#[test]
fn every_likelihood_matches_the_golden() {
    let text = golden();
    for pair in &PAIRS {
        let ours = likelihood(pair);
        assert_eq!(
            ours.to_bits(),
            bits(&text, pair.label),
            "{}: {ours} against the golden's own",
            pair.label
        );
    }
}

/// `Log10PairHMM(doExactLog10)` over one pair of the fixture.
fn log10_likelihood(pair: &Pair, exact: bool) -> f64 {
    let read = pair.read.as_bytes();
    let quals = vec![pair.base; read.len()];
    let insertions = vec![pair.insertion; read.len()];
    let deletions = vec![pair.deletion; read.len()];
    let gaps = vec![pair.gap; read.len()];
    gatk_engine::pair_hmm::log10_read_likelihood_given_haplotype_log10(
        pair.haplotype.as_bytes(),
        &gatk_engine::pair_hmm::HmmRead {
            bases: read,
            quals: &quals,
            insertion_quals: &insertions,
            deletion_quals: &deletions,
            gap_continuation: &gaps,
        },
        exact,
    )
}

/// `--pair-hmm-implementation EXACT`: the golden's `Log10PairHMM` is `new Log10PairHMM(true)`, every
/// one of the twelve as bits.
#[test]
fn every_exact_log10_likelihood_matches_the_golden() {
    let text = golden();
    for pair in &PAIRS {
        let ours = log10_likelihood(pair, true);
        assert_eq!(
            ours.to_bits(),
            bits_of(&text, pair.label, "Log10PairHMM"),
            "{}: {ours} against the golden's own",
            pair.label
        );
    }
}

/// `--pair-hmm-implementation ORIGINAL`, `new Log10PairHMM(false)`, whose sums are
/// `approximateLog10SumLog10` over arrays. The bits are the reference's: `PairHmmDump` with
/// `new Log10PairHMM(false)` added beside the other two, run in `gatk-rs-oracle-arm64:4.7.0.0`,
/// where its `Log10PairHMM(true)` rows equal this golden's.
#[test]
fn every_original_log10_likelihood_matches_the_reference() {
    const ORIGINAL: [(&str, u64); 12] = [
        ("identical", 0xbff21647c9a45648),
        ("one-mismatch", 0xc0126d643b9571c4),
        ("short-read", 0xbfe8d8590a6a7786),
        ("deletion", 0xbfea7b42bbd048dd),
        ("insertion", 0xc02064b23e60aaac),
        ("low-base-quality", 0xc01a41dd34bf7763),
        ("high-base-quality", 0xc01d807ce10185f1),
        ("at-the-quality-threshold", 0xc00bd444f9bf84d8),
        ("below-the-quality-threshold", 0xc00b305bce25a9b5),
        ("cheap-gaps", 0xbff8693d193262c9),
        ("long", 0xbffe1a75bdb97b3c),
        ("homopolymer", 0xbfe4de808115509b),
    ];
    for (pair, (label, bits)) in PAIRS.iter().zip(ORIGINAL) {
        assert_eq!(pair.label, label);
        let ours = log10_likelihood(pair, false);
        assert_eq!(ours.to_bits(), bits, "{label}: {ours}");
    }
}

/// The initial condition, and what it is for.
#[test]
fn the_initial_condition_is_a_power_of_two() {
    // `Math.pow(2, 1020)`, which is exact, and its log10.
    assert_eq!(initial_condition(), 2f64.powi(1020));
    assert_eq!(
        initial_condition_log10(),
        gatk_engine::natural_log_utils::java_math_log10(initial_condition())
    );
    // It is subtracted back off, so the answer does not depend on it: doubling the haplotype's
    // length does not scale the likelihood, because the seed is spread over that length.
    let text = golden();
    let identical = bits(&text, "identical");
    assert!(f64::from_bits(identical) < 0.0);
}

/// The transition probabilities, whose match-to-match term is not `1 - 10^x`.
#[test]
fn the_match_to_match_term_is_the_cached_expression() {
    let probs = qual_to_trans_probs(45, 45, 10);
    // The two indel openings are the plain error probabilities of their own qualities.
    assert_eq!(
        probs[MATCH_TO_INSERTION],
        jmath::strict_math::pow(10.0, -4.5)
    );
    assert_eq!(
        probs[MATCH_TO_DELETION],
        jmath::strict_math::pow(10.0, -4.5)
    );
    // The gap continuation is one probability read two ways.
    assert_eq!(
        probs[INDEL_TO_MATCH],
        1.0 - jmath::strict_math::pow(10.0, -1.0)
    );
    // The match-to-match term is written as `exp(log1p(-min(1, 10^sum)))` and not as
    // `1 - 10^sum`. The two agree bit for bit at this quality, and the reference writes the first
    // because it does not agree everywhere: `log1p` is what keeps a sum near one from losing its
    // significant digits. The port carries the reference's spelling rather than the shorter one
    // it happens to equal here.
    let sum = approximate_log10_sum_log10(-4.5, -4.5);
    let naive = 1.0 - jmath::strict_math::pow(10.0, sum);
    assert_eq!(probs[MATCH_TO_MATCH].to_bits(), naive.to_bits());
    // Where the difference shows: a quality of one on both sides puts the sum near zero, and
    // there the two spellings are different doubles.
    let small = qual_to_trans_probs(1, 1, 10);
    let small_sum = approximate_log10_sum_log10(-0.1, -0.1);
    assert_ne!(
        small[MATCH_TO_MATCH].to_bits(),
        (1.0 - jmath::strict_math::pow(10.0, small_sum)).to_bits()
    );
    // A quality past the maximum takes the other branch, which IS the naive expression.
    let past = match_to_match_prob(255, 255);
    assert_eq!(
        past,
        1.0 - jmath::strict_math::pow(10.0, approximate_log10_sum_log10(-25.5, -25.5))
    );
}

/// A mismatch pays the tristate correction, and an `N` pays nothing.
#[test]
fn a_mismatch_is_divided_by_three() {
    assert_eq!(TRISTATE_CORRECTION, 3.0);
    let matched = prior(b'A', b'A', 30);
    let mismatched = prior(b'A', b'C', 30);
    assert_eq!(matched, 1.0 - jmath::strict_math::pow(10.0, -3.0));
    assert_eq!(mismatched, jmath::strict_math::pow(10.0, -3.0) / 3.0);
    // An `N` on either side is a match, whichever side it is on.
    assert_eq!(prior(b'N', b'C', 30), matched);
    assert_eq!(prior(b'A', b'N', 30), matched);
    // And the quality moves it: the golden's two extremes differ by orders of magnitude.
    let text = golden();
    let low = f64::from_bits(bits(&text, "low-base-quality"));
    let high = f64::from_bits(bits(&text, "high-base-quality"));
    assert!(high < low, "a higher quality makes a mismatch cost more");
}

/// The straight transcription the kernel replaced: three full matrices and a `pow` per cell.
fn transcription(
    haplotype: &[u8],
    read: &[u8],
    read_quals: &[u8],
    insertion_quals: &[u8],
    deletion_quals: &[u8],
    gap_continuation: &[u8],
) -> f64 {
    let (n, m) = (read.len() + 1, haplotype.len() + 1);
    let mut matches = vec![vec![0.0f64; m]; n];
    let mut insertions = vec![vec![0.0f64; m]; n];
    let mut deletions = vec![vec![0.0f64; m]; n];
    let initial = initial_condition() / haplotype.len() as f64;
    deletions[0].fill(initial);
    for i in 1..n {
        let t = qual_to_trans_probs(
            insertion_quals[i - 1],
            deletion_quals[i - 1],
            gap_continuation[i - 1],
        );
        for j in 1..m {
            let p = prior(read[i - 1], haplotype[j - 1], read_quals[i - 1]);
            matches[i][j] = p
                * (matches[i - 1][j - 1] * t[MATCH_TO_MATCH]
                    + insertions[i - 1][j - 1] * t[INDEL_TO_MATCH]
                    + deletions[i - 1][j - 1] * t[INDEL_TO_MATCH]);
            insertions[i][j] = matches[i - 1][j] * t[MATCH_TO_INSERTION]
                + insertions[i - 1][j] * t[INSERTION_TO_INSERTION];
            deletions[i][j] = matches[i][j - 1] * t[MATCH_TO_DELETION]
                + deletions[i][j - 1] * t[DELETION_TO_DELETION];
        }
    }
    let mut total = 0.0;
    for j in 1..m {
        total += matches[n - 1][j] + insertions[n - 1][j];
    }
    gatk_engine::natural_log_utils::strict_math_log10(total) - initial_condition_log10()
}

/// The kernel gives the transcription's bits on seeded pairs that reach every quality, `N` on
/// both sides, indels, an empty read and a one-base haplotype.
#[test]
fn the_kernel_gives_the_transcriptions_bits() {
    let mut state = 0x1391_u64;
    let mut next = move |bound: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % bound
    };
    let bases = b"ACGTN";
    for _ in 0..3000 {
        let haplotype: Vec<u8> = (0..1 + next(300))
            .map(|_| bases[next(5) as usize])
            .collect();
        let length = next(160) as usize;
        let read: Vec<u8> = (0..length)
            .map(|k| {
                if next(10) < 8 && k < haplotype.len() {
                    haplotype[k]
                } else {
                    bases[next(5) as usize]
                }
            })
            .collect();
        let wide = next(4) == 0;
        let mut quals = |wide: bool| -> Vec<u8> {
            (0..length)
                .map(|_| {
                    if wide {
                        next(256) as u8
                    } else {
                        2 + next(40) as u8
                    }
                })
                .collect()
        };
        let (base, insertion, deletion, gap) = (quals(wide), quals(wide), quals(wide), quals(wide));
        let ours = read_likelihood_given_haplotype_log10(
            &haplotype, &read, &base, &insertion, &deletion, &gap,
        );
        let theirs = transcription(&haplotype, &read, &base, &insertion, &deletion, &gap);
        assert_eq!(ours.to_bits(), theirs.to_bits(), "{haplotype:?} {read:?}");
    }
}

/// Many reads against one haplotype, lane by lane, give each read's own single-pair bits: groups
/// of 0 to 40 reads of mixed lengths, including empty ones, at every quality, on every kernel the
/// host can run (each forced in turn, not only the one dispatch picks). This is the test
/// `tools/audit/simd_kernels.json` names for `pair_hmm.rs`; it prints which kernels it ran, so a
/// CI log says which paths that host held to the single pair.
#[test]
fn reads_side_by_side_give_each_reads_own_bits() {
    use gatk_engine::pair_hmm::{reads_likelihoods_given_haplotype_log10_with, HmmRead, Kernel};
    let kernels = Kernel::available();
    // Time per kernel over the same groups, so the CI log also says what each width costs here.
    let mut spent = vec![std::time::Duration::ZERO; kernels.len()];
    let mut state = 0x2026_u64;
    let mut next = move |bound: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % bound
    };
    let bases = b"ACGTN";
    for _ in 0..300 {
        let haplotype: Vec<u8> = (0..1 + next(250))
            .map(|_| bases[next(5) as usize])
            .collect();
        let count = next(41) as usize;
        let wide = next(4) == 0;
        let reads: Vec<[Vec<u8>; 5]> = (0..count)
            .map(|_| {
                let length = next(150) as usize;
                let start = next(haplotype.len() as u64) as usize;
                let read = (0..length)
                    .map(|k| match haplotype.get(start + k) {
                        Some(&base) if next(10) < 9 => base,
                        _ => bases[next(5) as usize],
                    })
                    .collect();
                let mut quals = || -> Vec<u8> {
                    (0..length)
                        .map(|_| {
                            if wide {
                                next(256) as u8
                            } else {
                                2 + next(40) as u8
                            }
                        })
                        .collect()
                };
                [read, quals(), quals(), quals(), quals()]
            })
            .collect();
        let views: Vec<HmmRead<'_>> = reads
            .iter()
            .map(|[bases, quals, insertion, deletion, gap]| HmmRead {
                bases,
                quals,
                insertion_quals: insertion,
                deletion_quals: deletion,
                gap_continuation: gap,
            })
            .collect();
        for (k, &kernel) in kernels.iter().enumerate() {
            let mut out = vec![0.0; views.len()];
            let start = std::time::Instant::now();
            reads_likelihoods_given_haplotype_log10_with(kernel, &haplotype, &views, &mut out);
            spent[k] += start.elapsed();
            for (read, ours) in views.iter().zip(&out) {
                let alone = read_likelihood_given_haplotype_log10(
                    &haplotype,
                    read.bases,
                    read.quals,
                    read.insertion_quals,
                    read.deletion_quals,
                    read.gap_continuation,
                );
                assert_eq!(
                    ours.to_bits(),
                    alone.to_bits(),
                    "{kernel:?} {haplotype:?} {:?}",
                    read.bases
                );
            }
        }
    }
    for (kernel, time) in kernels.iter().zip(&spent) {
        eprintln!("PairHMM kernel {kernel:?} held to the single pair, {time:?} over the groups");
    }
    eprintln!(
        "PairHMM kernel dispatched on this host: {:?}",
        Kernel::best()
    );
}

/// Many reads against many haplotypes that share prefixes (substitutions, indels, duplicates, as
/// an assembly gives), each haplotype resuming from the columns an earlier one computed: every
/// answer is still the single pair's bits, on every kernel the host can run.
#[test]
fn haplotypes_sharing_prefixes_give_each_pairs_own_bits() {
    use gatk_engine::pair_hmm::{reads_likelihoods_given_haplotypes_log10_with, HmmRead, Kernel};
    let mut state = 0x1638_u64;
    let mut next = move |bound: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % bound
    };
    let bases = b"ACGTN";
    for _ in 0..120 {
        let base: Vec<u8> = (0..1 + next(200))
            .map(|_| bases[next(4) as usize])
            .collect();
        let mut haplotypes = vec![base.clone()];
        for _ in 0..next(12) {
            let mut h = haplotypes[next(haplotypes.len() as u64) as usize].clone();
            match next(4) {
                0 => {
                    let at = next(h.len() as u64) as usize;
                    h[at] = bases[next(5) as usize];
                }
                1 => {
                    let at = next(h.len() as u64 + 1) as usize;
                    h.insert(at, bases[next(4) as usize]);
                }
                2 if h.len() > 1 => {
                    h.remove(next(h.len() as u64) as usize);
                }
                _ => {}
            }
            haplotypes.push(h);
        }
        let reads: Vec<[Vec<u8>; 5]> = (0..next(13))
            .map(|_| {
                let length = next(120) as usize;
                let start = next(base.len() as u64) as usize;
                let read = (0..length)
                    .map(|k| match base.get(start + k) {
                        Some(&b) if next(10) < 9 => b,
                        _ => bases[next(5) as usize],
                    })
                    .collect();
                let mut quals = || -> Vec<u8> { (0..length).map(|_| 2 + next(50) as u8).collect() };
                [read, quals(), quals(), quals(), quals()]
            })
            .collect();
        let views: Vec<HmmRead<'_>> = reads
            .iter()
            .map(|[bases, quals, insertion, deletion, gap]| HmmRead {
                bases,
                quals,
                insertion_quals: insertion,
                deletion_quals: deletion,
                gap_continuation: gap,
            })
            .collect();
        let haplotype_views: Vec<&[u8]> = haplotypes.iter().map(Vec::as_slice).collect();
        for &kernel in Kernel::available() {
            let mut out = vec![0.0; haplotypes.len() * views.len()];
            reads_likelihoods_given_haplotypes_log10_with(
                kernel,
                &haplotype_views,
                &views,
                &mut out,
            );
            for (a, haplotype) in haplotypes.iter().enumerate() {
                for (r, read) in views.iter().enumerate() {
                    let alone = read_likelihood_given_haplotype_log10(
                        haplotype,
                        read.bases,
                        read.quals,
                        read.insertion_quals,
                        read.deletion_quals,
                        read.gap_continuation,
                    );
                    assert_eq!(
                        out[a * views.len() + r].to_bits(),
                        alone.to_bits(),
                        "{kernel:?} {haplotype:?} {:?}",
                        read.bases
                    );
                }
            }
        }
    }
}
