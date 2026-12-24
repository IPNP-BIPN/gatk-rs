//! Fulcrum Genomics' PairHMM (`fgkl-pairhmm`, MIT, pure Rust), ahead of the Java-order kernel:
//! `--pair-hmm-implementation FASTEST_AVAILABLE` (the default) has it answer every pair, and the
//! Java order answer again those that count, so the calls are the Java order's bit for bit
//! ([`reads_likelihoods_to_normalize`]). `LOGLESS_CACHING` (the Java-order kernel alone) and
//! `AVX_LOGLESS_CACHING` (GKL's) stay selectable by name.
//!
//! On its own fgkl's kernel moves calls, in double precision too: 16 Mutect2 records and one GVCF
//! record on HG002 chr20, where it breaks ties of the Java order (docs/fgkl-and-lorikeet.md).
//!
//! It runs on the widest backend the CPU has, chosen at run time: AVX-512, then AVX2, then NEON,
//! then scalar. `GATK_RS_FGKL_PAIRHMM=<backend>-<precision>` picks another: `<backend>` is `widest`,
//! `scalar`, `neon`, `avx2` or `avx512`; `<precision>` is `float` (the default, and the faster) or
//! `double`. None changes a call.

use crate::idle::{part, spread};
use crate::pair_hmm::{
    cells, reads_likelihoods_given_haplotypes_log10, HmmRead, Kernel, JAVA_ORDER_PART,
};
use fgkl_pairhmm::{Backend, Config, PairHmm, Precision, ReadRef};
use std::sync::LazyLock;

/// More than fgkl's error on one answer, in log10, for [`LONGEST`] bases in single precision.
///
/// The two recurrences are the same, and only add and multiply numbers that are not negative (the
/// model's `1 - x` are taken in `f64`), so two things part their answers. Rounding: once per
/// operation on a path, under twelve per base of the read and of the haplotype, 0.0013. Underflow:
/// eight products a cell, each losing less than 2^-126 of a sum fgkl accepts from 10^-28 up
/// (it takes the others in `f64`), under 0.006.
const MARGIN: f64 = 0.01;

/// The bases of a read and a haplotype together up to which [`MARGIN`] holds.
const LONGEST: usize = 4_000;

/// The gap opening quality from which it holds: under it, a match's transitions may add up to more
/// than one, and what underflows would count for more.
const LEAST_GAP_OPEN: u8 = 4;

/// Where the best answer is below this, `f64` may underflow in either kernel.
const UNDERFLOW: f64 = -500.0;

/// What fgkl loses in single precision is below this in log10, within [`MARGIN`]: a sum it accepts
/// is 10^-28 or more, scaled by 2^120.
const LOST: f64 = -28.0 - 120.0 * std::f64::consts::LOG10_2;

/// The fewest haplotypes worth it: with fewer, most answers are computed twice.
pub const FEWEST_HAPLOTYPES: usize = 16;

/// The reads considered for the next lane: as good as all of them, on the regions measured.
const NEAR: usize = 64;

/// The cells fgkl computes in a few milliseconds.
const FGKL_PART: usize = 1 << 24;

/// The kernel `GATK_RS_FGKL_PAIRHMM` names, or `widest-float` when it is unset.
///
/// # Panics
///
/// On a value it cannot parse, or a backend this CPU lacks: a misspelt setting would silently
/// run another kernel.
pub fn kernel() -> &'static PairHmm {
    static KERNEL: LazyLock<PairHmm> = LazyLock::new(|| {
        let value = std::env::var("GATK_RS_FGKL_PAIRHMM")
            .ok()
            .filter(|v| !v.is_empty())
            .unwrap_or_else(|| "widest-float".to_string());
        parse(&value).unwrap_or_else(|e| panic!("GATK_RS_FGKL_PAIRHMM={value}: {e}"))
    });
    &KERNEL
}

fn parse(value: &str) -> Result<PairHmm, String> {
    let (backend, precision) = value
        .split_once('-')
        .ok_or("expected <widest|scalar|neon|avx2|avx512>-<float|double>")?;
    let precision = precision.parse::<Precision>()?;
    let config = Config {
        precision,
        // A lost answer nearly never counts ([`LOST`]), and a thread's second set of matrices, in
        // `f64`, would stay as large as those of its largest region.
        double_fallback: precision == Precision::Double,
        backend: match backend {
            "widest" => None,
            name => Some(name.parse::<Backend>()?),
        },
        ..Config::default()
    };
    PairHmm::new(&config).map_err(|e| e.to_string())
}

/// The reads against the haplotypes into `out[h][r]`: once `normalizeLikelihoods(cap)` and
/// `filterPoorlyModeledEvidence(least)` have run, the bits the Java-order kernel gives.
///
/// fgkl answers every pair. The normalisation raises to `cap` below the read's best answer all
/// that is lower, and the filter drops a read whose best answer is under `least`, so those answers
/// need only be known within [`MARGIN`], or to be under [`LOST`]. Every other one is computed again
/// in the Java order.
/// `barred` is the haplotype the normalisation does not take for the best, the reference where it
/// is not symmetric: the filter counts it all the same.
///
/// `false`, with `out` untouched, where [`MARGIN`] does not hold or fgkl refuses the input (an empty
/// read).
pub fn reads_likelihoods_to_normalize(
    haplotypes: &[&[u8]],
    reads: &[HmmRead<'_>],
    cap: f64,
    barred: Option<usize>,
    least: impl Fn(&HmmRead<'_>) -> f64,
    out: &mut [Vec<f64>],
) -> bool {
    let longest_haplotype = haplotypes.iter().map(|h| h.len()).max().unwrap_or(0);
    let bounded = reads.iter().all(|read| {
        let mut gap_opens = read.insertion_quals.iter().chain(read.deletion_quals);
        read.bases.len() + longest_haplotype <= LONGEST && gap_opens.all(|&q| q >= LEAST_GAP_OPEN)
    });
    let refs: Vec<ReadRef<'_>> = reads
        .iter()
        .map(|r| ReadRef {
            bases: r.bases,
            quals: r.quals,
            ins_gop: r.insertion_quals,
            del_gop: r.deletion_quals,
            gcp: r.gap_continuation,
        })
        .collect();
    if !bounded {
        return false;
    }
    let together = part(reads.len(), cells(reads, haplotypes), FGKL_PART);
    let answered = spread(refs.chunks(together.next_multiple_of(32)), |refs| {
        let mut flat = vec![0.0; refs.len() * haplotypes.len()];
        kernel()
            .compute_log10_likelihoods(refs, haplotypes, &mut flat)
            .map(|_| flat)
    });
    let Ok(answered) = answered.into_iter().collect::<Result<Vec<_>, _>>() else {
        return false;
    };
    // The reads that stay, each with a bit per haplotype to compute again.
    let mut again: Vec<(usize, Vec<u64>)> = Vec::with_capacity(reads.len());
    let rows = answered
        .iter()
        .flat_map(|flat| flat.chunks(haplotypes.len()));
    for (r, row) in rows.enumerate() {
        let (mut best, mut any) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for (a, &value) in row.iter().enumerate() {
            let at_most = if value.is_nan() { LOST } else { value };
            out[a][r] = at_most;
            any = any.max(at_most);
            // The best of answers that are all lost is not known.
            if barred != Some(a) {
                best = best.max(value);
            }
        }
        let floor = if any > UNDERFLOW && any < least(&reads[r]) - MARGIN {
            continue;
        } else if best <= UNDERFLOW {
            f64::NEG_INFINITY
        } else {
            // Both the best answer and the one compared may be off.
            best + cap - 2.0 * MARGIN
        };
        let mut wanted = vec![0; haplotypes.len().div_ceil(64)];
        for (a, values) in out.iter().enumerate() {
            if values[r] >= floor {
                wanted[a / 64] |= 1 << (a % 64);
            }
        }
        again.push((r, wanted));
    }
    // A vector of reads at a time: the longest left, then those of about its length whose
    // haplotypes differ least from the vector's.
    again.sort_by_key(|(r, _)| reads[*r].bases.len());
    let mut groups: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
    while let Some((first, mut wanted)) = again.pop() {
        let mut group = vec![first];
        while group.len() < Kernel::best().lanes() && !again.is_empty() {
            let from = again.len().saturating_sub(NEAR);
            let apart = |(_, other): &(usize, Vec<u64>)| -> u32 {
                (wanted.iter().zip(other))
                    .map(|(a, b)| (a ^ b).count_ones())
                    .sum()
            };
            let nearest = (from..again.len())
                .min_by_key(|&i| apart(&again[i]))
                .expect("a read is left");
            let (r, other) = again.remove(nearest);
            for (a, b) in wanted.iter_mut().zip(&other) {
                *a |= b;
            }
            group.push(r);
        }
        let wanted: Vec<usize> = (0..haplotypes.len())
            .filter(|&a| wanted[a / 64] >> (a % 64) & 1 == 1)
            .collect();
        groups.push((group, wanted));
    }
    // Something like half of the cells are computed again.
    let together = part(groups.len(), cells(reads, haplotypes), 2 * JAVA_ORDER_PART);
    let answered = spread(groups.chunks(together), |groups| {
        let answers = groups.iter().map(|(group, wanted)| {
            let some_haplotypes: Vec<&[u8]> = wanted.iter().map(|&a| haplotypes[a]).collect();
            let some_reads: Vec<HmmRead<'_>> = group.iter().map(|&r| reads[r]).collect();
            let mut answers = vec![0.0; wanted.len() * group.len()];
            reads_likelihoods_given_haplotypes_log10(&some_haplotypes, &some_reads, &mut answers);
            answers
        });
        answers.collect::<Vec<_>>()
    });
    for ((group, wanted), answers) in groups.iter().zip(answered.iter().flatten()) {
        for (&a, answers) in wanted.iter().zip(answers.chunks(group.len())) {
            for (&r, &answer) in group.iter().zip(answers) {
                out[a][r] = answer;
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Haplotypes a few changes apart and reads of them, some of another sequence: normalised and
    /// filtered, the answers are the Java-order kernel's bits, though some are fgkl's.
    #[test]
    fn normalised_answers_are_the_java_order_kernels() {
        let mut state = 7u64;
        let mut draw = |below: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) as usize % below
        };
        let (mut left, mut dropped, mut kept) = (0, 0, 0);
        for round in 0..30 {
            // Every third round a repeat, where reads fit in several places.
            let unit = if round % 3 == 0 { 5 } else { 220 };
            let motif: Vec<u8> = (0..unit).map(|_| b"ACGT"[draw(4)]).collect();
            let reference: Vec<u8> = motif.iter().copied().cycle().take(220).collect();
            let haplotypes: Vec<Vec<u8>> = (0..2 + draw(70))
                .map(|_| {
                    let mut bases = reference.clone();
                    for _ in 0..draw(5) {
                        let at = draw(bases.len());
                        match draw(4) {
                            0 => drop(bases.remove(at)),
                            1 => bases.insert(at, b"ACGT"[draw(4)]),
                            _ => bases[at] = b"ACGTN"[draw(5)],
                        }
                    }
                    bases
                })
                .collect();
            let reads: Vec<(Vec<u8>, Vec<u8>)> = (0..1 + draw(40))
                .map(|_| {
                    let haplotype = &haplotypes[draw(haplotypes.len())];
                    let from = draw(90);
                    let stranger = draw(8) == 0;
                    (haplotype[from..from + 20 + draw(105)].iter())
                        .map(|&base| {
                            let quality =
                                [2, 6, 12, 25, 30, 37, 40][if stranger { 6 } else { draw(7) }];
                            let wrong = stranger || draw(200) == 0;
                            (if wrong { b"ACGTN"[draw(5)] } else { base }, quality)
                        })
                        .unzip()
                })
                .collect();
            let gaps: Vec<(Vec<u8>, Vec<u8>)> = (reads.iter())
                .map(|(bases, _)| {
                    // Every fourth round low, varied penalties, as a DRAGstr model may have.
                    let (mut open, mut extend) = (vec![45; bases.len()], vec![10; bases.len()]);
                    if round % 4 == 0 {
                        open.fill_with(|| LEAST_GAP_OPEN + draw(37) as u8);
                        extend.fill_with(|| 1 + draw(12) as u8);
                    }
                    (open, extend)
                })
                .collect();
            let views: Vec<&[u8]> = haplotypes.iter().map(Vec::as_slice).collect();
            let hmm_reads: Vec<HmmRead<'_>> = (reads.iter().zip(&gaps))
                .map(|((bases, quals), (open, extend))| HmmRead {
                    bases,
                    quals,
                    insertion_quals: open,
                    deletion_quals: open,
                    gap_continuation: extend,
                })
                .collect();
            let mut java = vec![0.0; views.len() * reads.len()];
            reads_likelihoods_given_haplotypes_log10(&views, &hmm_reads, &mut java);
            let mut out = vec![vec![0.0; reads.len()]; views.len()];
            // Under -100, a read whose every answer is lost is not dropped.
            let (cap, least) = ([-4.5, -1.0][draw(2)], [-8.0, -8.0, -100.0][draw(3)]);
            let barred = [None, Some(draw(views.len()))][draw(2)];
            assert!(reads_likelihoods_to_normalize(
                &views,
                &hmm_reads,
                cap,
                barred,
                |_| least,
                &mut out
            ));
            for r in 0..reads.len() {
                let expected: Vec<f64> =
                    java.iter().skip(r).step_by(reads.len()).copied().collect();
                let actual: Vec<f64> = out.iter().map(|values| values[r]).collect();
                left += (expected.iter().zip(&actual))
                    .filter(|(a, b)| a != b)
                    .count();
                let normalised = |values: &[f64]| -> Option<Vec<u64>> {
                    let best = (values.iter().enumerate())
                        .filter(|(a, _)| barred != Some(*a))
                        .fold(f64::NEG_INFINITY, |best, (_, &value)| best.max(value));
                    values
                        .iter()
                        .any(|&value| value >= least)
                        .then(|| (values.iter().map(|v| v.max(best + cap).to_bits())).collect())
                };
                let expected = normalised(&expected);
                assert_eq!(expected, normalised(&actual), "round {round}, read {r}");
                if expected.is_some() {
                    kept += 1;
                } else {
                    dropped += 1;
                }
            }
        }
        assert!(
            left > 1000 && dropped > 20 && kept > 200,
            "{left} {dropped} {kept}"
        );
        let lost = kernel().fallback_pairs();
        assert!(lost > 500, "{lost} answers lost");
    }

    #[test]
    fn parses_the_documented_settings_and_refuses_others() {
        assert!(super::parse("widest-float").is_ok());
        assert!(super::parse("widest-double").is_ok());
        assert!(super::parse("scalar-double").is_ok());
        assert!(super::parse("widest").is_err());
        assert!(super::parse("scalar-half").is_err());
        assert!(super::parse("sse-float").is_err());
    }
}
