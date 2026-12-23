//! `LoglessPDPairHMM`: the PairHMM over a partially determined haplotype.
//!
//! Ported from `org.broadinstitute.hellbender.utils.pairhmm.LoglessPDPairHMM`, `N2MemoryPDPairHMM`
//! and `PDPairHMM` (GATK 4.6.2.0).
//!
//! The recursion is [`crate::pair_hmm`]'s with two additions, both read off the haplotype's
//! alternate bytes. A base flagged `SNP` also matches the read wherever its flags name the read's
//! base. And a deletion that may or may not be there, flagged `DEL_START` before its first base
//! and `DEL_END` on its last, is skipped as well as walked: a second set of matrices carries the
//! state from before the deletion across it, and after its end each cell takes the larger of the
//! two paths.
//!
//! # What the reference's state machine does that a reader would not expect
//!
//! The state (normal, inside a deletion, just after one) is advanced at the end of each column and
//! is **not reset at the start of a row**: a row that ends inside a deletion starts the next one in
//! that state. The port keeps it that way.
//!
//! # Why every call starts fresh
//!
//! The reference keeps its matrices between calls and only writes the cells a call reads: the
//! deletion row seeded with the initial condition over the haplotype's length (re-seeded only when
//! the length changes, to the same values), every cell of the read's rows over the haplotype's
//! columns, and column zero never, so it stays at zero. Starting each call from zeros is the same
//! state.
//!
//! # What is kept of the six matrices
//!
//! One row, the reads of a chunk side by side as in [`crate::pair_hmm`]: each lane does its own
//! pair's operations in the reference's order, never fused, so its bits are the reference's. The
//! state depends on the haplotype's flags alone, so it is the same in every lane, and since the
//! flags also fix the state a row ends in, every row after the first runs through the same states.
//! The three branch matrices are read at the column before and, from the row above, at a deletion's
//! last base and the base after it: a running value and one cell per deletion hold those.

use crate::haplotype::pd_bytes;
use crate::pair_hmm::{initial_condition, initial_condition_log10, Cell, HmmRead, Kernel, TABLES};

/// `HMMState`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum HmmState {
    Normal,
    InsideDel,
    AfterDel,
}

/// `isBasePDMatching`: whether a base flagged `SNP` may be the read's base. A read base other than
/// the four is the reference's `RuntimeException`.
fn is_base_pd_matching(read_base: u8, pd: u8) -> Result<bool, String> {
    if pd & pd_bytes::SNP == 0 {
        return Ok(false);
    }
    let flag = match read_base {
        b'A' | b'a' => pd_bytes::A,
        b'C' | b'c' => pd_bytes::C,
        b'T' | b't' => pd_bytes::T,
        b'G' | b'g' => pd_bytes::G,
        _ => {
            return Err(
                "java.lang.RuntimeException: Found unexpected base in alt alleles".to_string(),
            )
        }
    };
    Ok(pd & flag != 0)
}

/// Consecutive columns (`from..to`, zero-based) in one state. The base after a deletion, and a
/// deletion's last base, are each a run of their own.
struct Run {
    from: usize,
    to: usize,
    state: HmmState,
    del_end: bool,
}

/// The runs of a row that starts in `state`, and the state it ends in.
fn runs(haplotype_pd: &[u8], mut state: HmmState) -> (Vec<Run>, HmmState) {
    let mut runs: Vec<Run> = Vec::new();
    for (column, &pd) in haplotype_pd.iter().enumerate() {
        let del_end = pd & pd_bytes::DEL_END != 0;
        let alone = del_end || state == HmmState::AfterDel;
        match runs.last_mut() {
            Some(run) if !alone && !run.del_end && run.state == state => run.to = column + 1,
            _ => runs.push(Run {
                from: column,
                to: column + 1,
                state,
                del_end,
            }),
        }
        if state == HmmState::AfterDel {
            state = HmmState::Normal;
        }
        if pd & pd_bytes::DEL_START != 0 {
            state = HmmState::InsideDel;
        }
        if del_end {
            state = HmmState::AfterDel;
        }
    }
    (runs, state)
}

/// The larger of the two paths at a deletion's end, value by value.
#[inline(always)]
fn larger<const N: usize>(branch: &Cell<N>, walked: &Cell<N>) -> Cell<N> {
    let max = |a: &[f64; N], b: &[f64; N]| std::array::from_fn(|lane| a[lane].max(b[lane]));
    Cell {
        m: max(&branch.m, &walked.m),
        x: max(&branch.x, &walked.x),
        y: max(&branch.y, &walked.y),
    }
}

/// One read row of a chunk. A lane whose read has ended holds zeros.
struct Row<const N: usize> {
    match_to_match: [f64; N],
    indel_to_match: [f64; N],
    match_to_insertion: [f64; N],
    insertion_to_insertion: [f64; N],
    match_to_deletion: [f64; N],
}

impl<const N: usize> Row<N> {
    /// One cell: its match value from the diagonal, its insertion from above and its deletion from
    /// the left.
    #[inline(always)]
    fn cell(&self, prior: &[f64; N], diagonal: &Cell<N>, up: &Cell<N>, left: &Cell<N>) -> Cell<N> {
        use std::array::from_fn;
        Cell {
            m: from_fn(|lane| {
                prior[lane]
                    * (diagonal.m[lane] * self.match_to_match[lane]
                        + diagonal.x[lane] * self.indel_to_match[lane]
                        + diagonal.y[lane] * self.indel_to_match[lane])
            }),
            x: from_fn(|lane| {
                up.m[lane] * self.match_to_insertion[lane]
                    + up.x[lane] * self.insertion_to_insertion[lane]
            }),
            // The deletion's continuation is the insertion's.
            y: from_fn(|lane| {
                left.m[lane] * self.match_to_deletion[lane]
                    + left.y[lane] * self.insertion_to_insertion[lane]
            }),
        }
    }
}

/// `computeReadLikelihoodGivenHaplotypeLog10` for every read of `reads` against one partially
/// determined haplotype, in their order, with the reference's two checks on each answer.
pub fn pd_reads_likelihoods_given_haplotype_log10(
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    with(Kernel::best(), haplotype, haplotype_pd, reads)
}

/// The same on a kernel the host has.
fn with(
    kernel: Kernel,
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    assert!(Kernel::available().contains(&kernel), "{kernel:?}");
    match kernel {
        Kernel::Portable => lanes::<4>(haplotype, haplotype_pd, reads),
        Kernel::Portable8 => lanes::<8>(haplotype, haplotype_pd, reads),
        #[cfg(target_arch = "x86_64")]
        // SAFETY: `available` detected the feature on this host.
        Kernel::Avx2 => unsafe { avx2(haplotype, haplotype_pd, reads) },
        #[cfg(target_arch = "x86_64")]
        // SAFETY: as above.
        Kernel::Avx512 => unsafe { avx512(haplotype, haplotype_pd, reads) },
        #[cfg(not(target_arch = "x86_64"))]
        Kernel::Avx2 | Kernel::Avx512 => unreachable!("refused by the assertion"),
    }
}

/// [`lanes`] in 256-bit registers.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn avx2(
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    lanes::<4>(haplotype, haplotype_pd, reads)
}

/// [`lanes`] in 512-bit registers.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn avx512(
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    lanes::<8>(haplotype, haplotype_pd, reads)
}

/// The reads by length, `N` side by side.
#[inline(always)]
fn lanes<const N: usize>(
    haplotype: &[u8],
    haplotype_pd: &[u8],
    reads: &[HmmRead<'_>],
) -> Vec<Result<f64, String>> {
    let tables = &*TABLES;
    let (first, end_state) = runs(haplotype_pd, HmmState::Normal);
    let (later, _) = runs(haplotype_pd, end_state);
    // What a prior depends on, once per kind of column.
    let mut distinct: Vec<(u8, u8)> = Vec::new();
    let codes: Vec<usize> = (haplotype.iter().zip(haplotype_pd))
        .map(|(&base, &pd)| {
            let column = (base, pd & !(pd_bytes::DEL_START | pd_bytes::DEL_END));
            (distinct.iter().position(|&seen| seen == column)).unwrap_or_else(|| {
                distinct.push(column);
                distinct.len() - 1
            })
        })
        .collect();
    let initial = initial_condition() / haplotype.len() as f64;

    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&r| reads[r].bases.len());
    let mut answers = vec![Ok(0.0); reads.len()];
    let mut cells = vec![Cell::ZERO; haplotype.len() + 1];
    let mut priors: Vec<[f64; N]> = vec![[0.0; N]; distinct.len()];
    // The branch matrices' row above, at each deletion's last base.
    let mut ends = vec![Cell::ZERO; first.iter().filter(|run| run.del_end).count()];
    for chunk in order.chunks(N) {
        cells.fill(Cell {
            y: [initial; N],
            ..Cell::ZERO
        });
        ends.fill(Cell::ZERO);
        let longest = reads[chunk[chunk.len() - 1]].bases.len();
        for i in 0..=longest {
            // The reads whose last row is done.
            for (lane, &r) in chunk.iter().enumerate() {
                if reads[r].bases.len() == i && answers[r].is_ok() {
                    let mut total = 0.0;
                    for cell in &cells[1..] {
                        total += cell.m[lane] + cell.x[lane];
                    }
                    answers[r] = checked(total, haplotype, reads[r].bases);
                }
            }
            if i == longest {
                break;
            }
            let mut row = Row {
                match_to_match: [0.0; N],
                indel_to_match: [0.0; N],
                match_to_insertion: [0.0; N],
                insertion_to_insertion: [0.0; N],
                match_to_deletion: [0.0; N],
            };
            priors.fill([0.0; N]);
            for (lane, &r) in chunk.iter().enumerate() {
                let read = &reads[r];
                if i >= read.bases.len() {
                    continue;
                }
                let insertion = usize::from(read.insertion_quals[i]);
                let deletion = usize::from(read.deletion_quals[i]);
                let gap = usize::from(read.gap_continuation[i]);
                let quality = usize::from(read.quals[i]);
                row.match_to_match[lane] = tables.match_to_match[insertion * 256 + deletion];
                row.indel_to_match[lane] = tables.prob[gap];
                row.match_to_insertion[lane] = tables.error[insertion];
                row.insertion_to_insertion[lane] = tables.error[gap];
                row.match_to_deletion[lane] = tables.error[deletion];
                // `initializePriors`.
                let x = read.bases[i];
                for (prior, &(y, pd)) in priors.iter_mut().zip(&distinct) {
                    let matching = x == y || x == b'N' || y == b'N' || {
                        match is_base_pd_matching(x, pd) {
                            Ok(matching) => matching,
                            Err(refusal) => {
                                answers[r] = Err(refusal);
                                false
                            }
                        }
                    };
                    prior[lane] = if matching {
                        tables.prob[quality]
                    } else {
                        tables.mismatch[quality]
                    };
                }
            }

            // Column zero of every row past the first is zero, and of the branches' always.
            let mut diagonal = std::mem::replace(&mut cells[0], Cell::ZERO);
            let mut left = Cell::ZERO;
            let (mut branch, mut diagonal_branch) = (Cell::ZERO, Cell::ZERO);
            let mut deletion = ends.iter_mut();
            for run in if i == 0 { &first } else { &later } {
                let (from, to) = (run.from, run.to);
                if run.del_end || run.state == HmmState::AfterDel {
                    let up = cells[to];
                    let mut unread = Cell::ZERO;
                    let above = if run.del_end {
                        deletion.next().expect("one per deletion")
                    } else {
                        &mut unread
                    };
                    let prior = &priors[codes[from]];
                    // An insertion compares the paths at the deletion's last base already.
                    let across = if run.del_end { larger(above, &up) } else { up };
                    let (next, here) = if run.state == HmmState::AfterDel {
                        let joined = larger(&branch, &left);
                        let next = row.cell(
                            prior,
                            &larger(&diagonal_branch, &diagonal),
                            &across,
                            &joined,
                        );
                        (next, joined)
                    } else {
                        let next = row.cell(prior, &diagonal, &across, &left);
                        let inside = run.state == HmmState::InsideDel;
                        (next, if inside { branch } else { left })
                    };
                    branch = here;
                    diagonal_branch = std::mem::replace(above, here);
                    cells[to] = next;
                    diagonal = up;
                    left = next;
                    continue;
                }
                for (cell, &code) in cells[from + 1..=to].iter_mut().zip(&codes[from..to]) {
                    let up = *cell;
                    let next = row.cell(&priors[code], &diagonal, &up, &left);
                    *cell = next;
                    diagonal = up;
                    left = next;
                }
                if run.state == HmmState::Normal {
                    branch = cells[to - 1];
                }
            }
        }
    }
    answers
}

/// The answer of a last row's sum. `Utils.validate(result <= 0.0, ...)`, then
/// `MathUtils.isValidLog10Probability`, which a NaN fails.
fn checked(total: f64, haplotype: &[u8], read: &[u8]) -> Result<f64, String> {
    let result = crate::natural_log_utils::strict_math_log10(total) - initial_condition_log10();
    if result > 0.0 {
        return Err(format!(
            "java.lang.IllegalStateException: PairHMM Log Probability cannot be greater than 0: \
             haplotype: {}, read: {}, result: {}, PairHMM: LoglessPDPairHMM",
            String::from_utf8_lossy(haplotype),
            String::from_utf8_lossy(read),
            crate::java_format::format_decimals(result, 6),
        ));
    }
    if result.is_nan() {
        return Err("java.lang.IllegalStateException: Invalid Log Probability: NaN".to_string());
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::java_random::JavaRandom;
    use crate::math_utils::{qual_to_error_prob, qual_to_prob};
    use crate::pair_hmm::{
        qual_to_trans_probs, DELETION_TO_DELETION, INDEL_TO_MATCH, INSERTION_TO_INSERTION,
        MATCH_TO_DELETION, MATCH_TO_INSERTION, MATCH_TO_MATCH, TRANS_PROB_ARRAY_LENGTH,
        TRISTATE_CORRECTION,
    };

    /// `computeReadLikelihoodGivenHaplotypeLog10` transcribed: the six matrices whole, one pair.
    #[allow(clippy::too_many_arguments)]
    fn transcription(
        haplotype: &[u8],
        haplotype_pd: &[u8],
        read: &[u8],
        read_quals: &[u8],
        insertion_quals: &[u8],
        deletion_quals: &[u8],
        gap_continuation: &[u8],
    ) -> Result<f64, String> {
        let padded_read = read.len() + 1;
        let padded_haplotype = haplotype.len() + 1;
        let zeros = || vec![vec![0.0f64; padded_haplotype]; padded_read];
        let (mut matches, mut insertions, mut deletions) = (zeros(), zeros(), zeros());
        let (mut branch_matches, mut branch_insertions, mut branch_deletions) =
            (zeros(), zeros(), zeros());

        let initial = initial_condition() / haplotype.len() as f64;
        for cell in deletions[0].iter_mut() {
            *cell = initial;
        }

        let mut transitions = vec![[0.0f64; TRANS_PROB_ARRAY_LENGTH]; padded_read];
        for index in 0..read.len() {
            transitions[index + 1] = qual_to_trans_probs(
                insertion_quals[index],
                deletion_quals[index],
                gap_continuation[index],
            );
        }

        // `initializePriors`.
        let mut priors = zeros();
        for i in 0..read.len() {
            let x = read[i];
            let qual = read_quals[i];
            for j in 0..haplotype.len() {
                let y = haplotype[j];
                let matching =
                    x == y || x == b'N' || y == b'N' || is_base_pd_matching(x, haplotype_pd[j])?;
                priors[i + 1][j + 1] = if matching {
                    qual_to_prob(f64::from(qual))
                } else {
                    qual_to_error_prob(f64::from(qual)) / TRISTATE_CORRECTION
                };
            }
        }

        let del_end = |j: usize| haplotype_pd[j - 1] & pd_bytes::DEL_END == pd_bytes::DEL_END;
        let mut state = HmmState::Normal;
        for i in 1..padded_read {
            let t = transitions[i];
            for j in 1..padded_haplotype {
                match state {
                    HmmState::Normal | HmmState::InsideDel => {
                        if state == HmmState::Normal {
                            branch_matches[i][j] = matches[i][j - 1];
                            branch_deletions[i][j] = deletions[i][j - 1];
                            branch_insertions[i][j] = insertions[i][j - 1];
                        } else {
                            branch_matches[i][j] = branch_matches[i][j - 1];
                            branch_deletions[i][j] = branch_deletions[i][j - 1];
                            branch_insertions[i][j] = branch_insertions[i][j - 1];
                        }
                        matches[i][j] = priors[i][j]
                            * (matches[i - 1][j - 1] * t[MATCH_TO_MATCH]
                                + insertions[i - 1][j - 1] * t[INDEL_TO_MATCH]
                                + deletions[i - 1][j - 1] * t[INDEL_TO_MATCH]);
                        deletions[i][j] = matches[i][j - 1] * t[MATCH_TO_DELETION]
                            + deletions[i][j - 1] * t[DELETION_TO_DELETION];
                    }
                    HmmState::AfterDel => {
                        branch_matches[i][j] = branch_matches[i][j - 1].max(matches[i][j - 1]);
                        branch_deletions[i][j] =
                            branch_deletions[i][j - 1].max(deletions[i][j - 1]);
                        branch_insertions[i][j] =
                            branch_insertions[i][j - 1].max(insertions[i][j - 1]);
                        matches[i][j] = priors[i][j]
                            * (branch_matches[i - 1][j - 1].max(matches[i - 1][j - 1])
                                * t[MATCH_TO_MATCH]
                                + branch_insertions[i - 1][j - 1].max(insertions[i - 1][j - 1])
                                    * t[INDEL_TO_MATCH]
                                + branch_deletions[i - 1][j - 1].max(deletions[i - 1][j - 1])
                                    * t[INDEL_TO_MATCH]);
                        deletions[i][j] = branch_matches[i][j - 1].max(matches[i][j - 1])
                            * t[MATCH_TO_DELETION]
                            + branch_deletions[i][j - 1].max(deletions[i][j - 1])
                                * t[DELETION_TO_DELETION];
                    }
                }
                insertions[i][j] = if del_end(j) {
                    branch_matches[i - 1][j].max(matches[i - 1][j]) * t[MATCH_TO_INSERTION]
                        + branch_insertions[i - 1][j].max(insertions[i - 1][j])
                            * t[INSERTION_TO_INSERTION]
                } else {
                    matches[i - 1][j] * t[MATCH_TO_INSERTION]
                        + insertions[i - 1][j] * t[INSERTION_TO_INSERTION]
                };
                if state == HmmState::AfterDel {
                    state = HmmState::Normal;
                }
                if haplotype_pd[j - 1] & pd_bytes::DEL_START == pd_bytes::DEL_START {
                    state = HmmState::InsideDel;
                }
                if del_end(j) {
                    state = HmmState::AfterDel;
                }
            }
        }

        let end = padded_read - 1;
        let mut total = 0.0;
        for j in 1..padded_haplotype {
            total += matches[end][j] + insertions[end][j];
        }
        checked(total, haplotype, read)
    }

    #[test]
    fn every_lane_has_the_bits_of_its_own_pair() {
        let mut random = JavaRandom::new(3);
        let mut refused = 0;
        for round in 0..400 {
            let below = |random: &mut JavaRandom, n: i32| random.next_int_bound(n);
            let base = |random: &mut JavaRandom| b"ACGTACGTACGTACGTN"[below(random, 17) as usize];
            let length = 1 + below(&mut random, 90) as usize;
            let haplotype: Vec<u8> = (0..length).map(|_| base(&mut random)).collect();
            // Deletions that nest, touch, start without an end and end without a start, too.
            let pd: Vec<u8> = (0..length)
                .map(|_| match below(&mut random, 12) {
                    0 => pd_bytes::SNP | (pd_bytes::A << below(&mut random, 4)),
                    1 => pd_bytes::DEL_START,
                    2 => pd_bytes::DEL_END,
                    3 => pd_bytes::DEL_START | pd_bytes::DEL_END,
                    _ => 0,
                })
                .map(|pd| {
                    if round % 5 == 0 {
                        pd & pd_bytes::SNP
                    } else {
                        pd
                    }
                })
                .collect();
            let reads: Vec<[Vec<u8>; 5]> = (0..1 + below(&mut random, 11))
                .map(|_| {
                    let from = below(&mut random, length as i32) as usize;
                    let mut bases = haplotype[from..].to_vec();
                    bases.truncate(below(&mut random, 60) as usize);
                    for read_base in &mut bases {
                        match below(&mut random, 200) {
                            0..=9 => *read_base = base(&mut random),
                            10 => *read_base = b'R',
                            _ => {}
                        }
                    }
                    let mut quals = |low: i32, span: i32| -> Vec<u8> {
                        (bases.iter())
                            .map(|_| (low + below(&mut random, span)) as u8)
                            .collect()
                    };
                    let (q, i, d, g) = (quals(2, 40), quals(10, 40), quals(10, 40), quals(10, 5));
                    [bases, q, i, d, g]
                })
                .collect();
            let lanes: Vec<HmmRead<'_>> = (reads.iter())
                .map(|[bases, quals, insertion, deletion, gap]| HmmRead {
                    bases,
                    quals,
                    insertion_quals: insertion,
                    deletion_quals: deletion,
                    gap_continuation: gap,
                })
                .collect();
            let expected: Vec<_> = (reads.iter())
                .map(|[bases, q, i, d, g]| transcription(&haplotype, &pd, bases, q, i, d, g))
                .map(|answer| answer.map(f64::to_bits))
                .collect();
            refused += expected.iter().filter(|answer| answer.is_err()).count();
            for &kernel in Kernel::available() {
                let answers = with(kernel, &haplotype, &pd, &lanes).into_iter();
                let answers: Vec<_> = answers.map(|answer| answer.map(f64::to_bits)).collect();
                assert_eq!(answers, expected, "{kernel:?}, round {round}");
            }
        }
        assert!(refused > 10, "{refused}");
    }
}
