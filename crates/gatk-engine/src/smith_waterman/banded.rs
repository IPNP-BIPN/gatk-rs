//! The Java aligner's answer from the diagonals of its matrix the best alignment can lie on.
//!
//! An alignment through a cell `d` columns right of the main diagonal leaves at least `d` bases of
//! the alternate without a partner, so it scores at most `match * (alternate - d)`; `d` rows below,
//! at most `match * (reference - d)`. Once one alignment scoring more than that is known, every
//! best alignment stays within the diagonals nearer than `d`. On those diagonals the matrix holds
//! the Java aligner's values wherever a best alignment passes, and lower ones elsewhere, so the
//! traceback takes the same steps, ties included.
//!
//! A haplotype differs from the reference by a few variants, so this is some twenty diagonals of
//! the several hundred. Cells are filled an anti-diagonal at a time, which vectorizes.

use super::{walk_back, SwAlignment, SwOverhangStrategy, SwParameters};

/// Cells of an anti-diagonal computed together.
const LANES: usize = 8;
/// A score no alignment can come back from, `lowInitValue` of the Java aligner.
const LOW: i32 = i32::MIN / 2;

const DELETION: u8 = 1;
const INSERTION: u8 = 2;
/// The best gap ending in a cell extends the one ending in the cell before it.
const DELETION_EXTENDS: u8 = 4;
const INSERTION_EXTENDS: u8 = 8;

/// The diagonals `lo..=hi`, numbered `column - row`.
#[derive(Clone, Copy, PartialEq, Debug)]
struct Band {
    lo: i32,
    hi: i32,
}

impl Band {
    fn width(self) -> usize {
        (self.hi - self.lo + 1) as usize
    }

    /// The diagonals every alignment scoring `score` or more stays on.
    fn holding(score: i32, n: i32, m: i32, match_value: i32) -> Band {
        // The most matches an alignment scoring less than `score` can have.
        let matches = (score - 1).div_euclid(match_value);
        Band {
            lo: (m - n).min(0).min(matches + 1 - n),
            hi: (m - n).max(0).max(m - 1 - matches),
        }
    }

    fn contains(self, other: Band) -> bool {
        self.lo <= other.lo && other.hi <= self.hi
    }
}

/// The matrix over a band. Neighbouring cells of an anti-diagonal are two diagonals apart, so each
/// row of scores is held in two halves, the even and the odd diagonals of the band, with a `LOW`
/// cell at both ends.
#[derive(Default)]
pub(super) struct Workspace {
    score: [Vec<i32>; 2],
    /// The best alignments ending in a deletion and in an insertion.
    deletion: [Vec<i32>; 2],
    insertion: [Vec<i32>; 2],
    /// The reference reversed, and the alternate, each with room for the cells off the matrix.
    reference: Vec<u8>,
    alternate: Vec<u8>,
    /// Anti-diagonal by anti-diagonal, a cell's step and whether its gaps extend.
    trace: Vec<u8>,
    /// The scores of the last column by row and of the last row by column.
    last_column: Vec<(i32, i32)>,
    last_row: Vec<(i32, i32)>,
}

impl Workspace {
    /// The alignment, or `None` where its band is too wide for this to be the faster way.
    pub(super) fn align(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        parameters: &SwParameters,
        strategy: SwOverhangStrategy,
    ) -> Option<SwAlignment> {
        let p = parameters;
        if p.match_value <= 0
            || p.mismatch_penalty > 0
            || p.gap_open_penalty > 0
            || p.gap_extend_penalty > 0
        {
            return None;
        }
        let (n, m) = (reference.len() as i32, alternate.len() as i32);
        // The full matrix goes a whole vector register of 16-bit cells at a time.
        let widest = reference.len().min(alternate.len()) / 4;
        let holding = |score| Band::holding(score, n, m, p.match_value);
        let mut band = holding(one_gap_score(reference, alternate, p));
        // Two gaps that make up for each other look like a run of mismatches, so a wide band is
        // worth a look at the diagonals beside the ends' own.
        let near = Band {
            lo: (m - n).min(0) - LANES as i32,
            hi: (m - n).max(0) + LANES as i32,
        };
        if !near.contains(band) {
            if near.width() > widest {
                return None;
            }
            let near = self.fill(reference, alternate, p, strategy, near);
            band = holding(self.best(strategy, n, m).3);
            if near.contains(band) {
                return Some(self.walk(strategy, n, m, near));
            }
        }
        if band.width() > widest {
            return None;
        }
        let band = self.fill(reference, alternate, p, strategy, band);
        Some(self.walk(strategy, n, m, band))
    }

    /// `calculateMatrix` over the band, widened to whole vectors: the band filled.
    fn fill(
        &mut self,
        reference: &[u8],
        alternate: &[u8],
        p: &SwParameters,
        strategy: SwOverhangStrategy,
        band: Band,
    ) -> Band {
        let (n, m) = (reference.len() as i32, alternate.len() as i32);
        let half = band.width().div_ceil(2).next_multiple_of(LANES);
        let lo = band.lo;
        let band = Band {
            lo,
            hi: lo + 2 * half as i32 - 1,
        };
        for row in [&mut self.score, &mut self.deletion, &mut self.insertion] {
            for half_row in row {
                half_row.clear();
                half_row.resize(half + 2, LOW);
            }
        }
        // Cells off the matrix are computed too, and nothing on it reads them.
        let room = 2 * half + n.abs_diff(m) as usize;
        self.reference.clear();
        self.reference.resize(room, 0);
        self.reference.extend(reference.iter().rev());
        self.reference.resize(reference.len() + 2 * room, 0);
        self.alternate.clear();
        self.alternate.resize(room, 0);
        self.alternate.extend(alternate);
        self.alternate.resize(alternate.len() + 2 * room, 0);
        let cells = (n + m + 1) as usize * half;
        if self.trace.len() < cells {
            self.trace.resize(cells, 0);
        }
        self.last_column.clear();
        self.last_row.clear();

        let edge = |k: i32| match strategy {
            SwOverhangStrategy::Indel | SwOverhangStrategy::LeadingIndel if k > 0 => {
                p.gap_open_penalty + (k - 1) * p.gap_extend_penalty
            }
            _ => 0,
        };
        // Where the diagonal `d` is in the halves.
        let place = |d: i32| (((d - lo) & 1) as usize, ((d - lo) >> 1) as usize + 1);
        for sum in 0..=n + m {
            if sum >= 2 {
                let parity = ((sum - lo) & 1) as usize;
                // The first cell, on diagonal `lo + parity`; each next one is a row up, a column on.
                let row = (sum - lo - parity as i32) / 2;
                let column = sum - row;
                let from = (room as i32 + n - row) as usize;
                let reference = &self.reference[from..from + half];
                let from = (room as i32 + column - 1) as usize;
                let alternate = &self.alternate[from..from + half];
                let trace = &mut self.trace[sum as usize * half..][..half];
                let (score, near_score) = halves(&mut self.score, parity);
                let (deletion, near_deletion) = halves(&mut self.deletion, parity);
                let (insertion, near_insertion) = halves(&mut self.insertion, parity);
                step(
                    p,
                    (reference, alternate),
                    [
                        &near_score[1 + parity..][..half],
                        &near_deletion[1 + parity..][..half],
                        &near_score[parity..][..half],
                        &near_insertion[parity..][..half],
                    ],
                    [
                        &mut score[1..][..half],
                        &mut deletion[1..][..half],
                        &mut insertion[1..][..half],
                    ],
                    trace,
                );
            }
            for d in [sum, -sum] {
                if (band.lo..=band.hi).contains(&d) {
                    let (parity, at) = place(d);
                    self.score[parity][at] = edge(sum);
                    self.deletion[parity][at] = LOW;
                    self.insertion[parity][at] = LOW;
                }
            }
            let column_end = (sum > m).then_some((2 * m - sum, sum - m));
            let row_end = (sum > n).then_some((sum - 2 * n, sum - n));
            for (end, scores) in [
                (column_end, &mut self.last_column),
                (row_end, &mut self.last_row),
            ] {
                if let Some((d, index)) = end {
                    if (band.lo..=band.hi).contains(&d) {
                        let (parity, at) = place(d);
                        scores.push((index, self.score[parity][at]));
                    }
                }
            }
        }
        band
    }

    /// The cell `calculateCigar` starts from: its row and column, the bases of the alternate after
    /// it, and its score.
    fn best(&self, strategy: SwOverhangStrategy, n: i32, m: i32) -> (i32, i32, i32, i32) {
        let mut best = (0, m, 0, i32::MIN);
        for &(row, score) in &self.last_column {
            if strategy == SwOverhangStrategy::Indel && row != n {
                continue;
            }
            if score >= best.3 {
                best = (row, m, 0, score);
            }
        }
        if matches!(
            strategy,
            SwOverhangStrategy::SoftClip | SwOverhangStrategy::Ignore
        ) {
            for &(column, score) in &self.last_row {
                if score > best.3
                    || (score == best.3 && (n - column).abs() < (best.0 - best.1).abs())
                {
                    best = (n, column, m - column, score);
                }
            }
        }
        best
    }

    /// `calculateCigar` from the best cell.
    fn walk(&self, strategy: SwOverhangStrategy, n: i32, m: i32, band: Band) -> SwAlignment {
        let half = band.width() / 2;
        let flags = |row: i32, column: i32| {
            let at = ((column - row - band.lo) >> 1) as usize;
            self.trace[(row + column) as usize * half + at]
        };
        let back = |row: i32, column: i32| {
            let cell = flags(row, column);
            if cell & DELETION != 0 {
                1 + (0..)
                    .take_while(|up| flags(row - up, column) & DELETION_EXTENDS != 0)
                    .count() as i32
            } else if cell & INSERTION != 0 {
                -1 - (0..)
                    .take_while(|left| flags(row, column - left) & INSERTION_EXTENDS != 0)
                    .count() as i32
            } else {
                0
            }
        };
        let (row, column, after, _) = self.best(strategy, n, m);
        walk_back(back, row, column, after, strategy)
    }
}

fn halves(row: &mut [Vec<i32>; 2], parity: usize) -> (&mut [i32], &[i32]) {
    let [even, odd] = row;
    if parity == 0 {
        (even, odd)
    } else {
        (odd, even)
    }
}

/// One anti-diagonal. `near` is the cells above, their deletions, the cells to the left and their
/// insertions; `cells` holds the cells diagonally before, and receives the new ones.
#[inline]
fn step(
    p: &SwParameters,
    (reference, alternate): (&[u8], &[u8]),
    [up, up_deletion, left, left_insertion]: [&[i32]; 4],
    [score, deletion, insertion]: [&mut [i32]; 3],
    trace: &mut [u8],
) {
    fn chunk<T, const N: usize>(row: &[T], at: usize) -> &[T; N] {
        row[at..at + N].try_into().expect("a chunk's length")
    }
    fn chunk_mut<T, const N: usize>(row: &mut [T], at: usize) -> &mut [T; N] {
        (&mut row[at..at + N]).try_into().expect("a chunk's length")
    }
    for at in (0..score.len()).step_by(LANES) {
        let a: &[u8; LANES] = chunk(reference, at);
        let b: &[u8; LANES] = chunk(alternate, at);
        let up: &[i32; LANES] = chunk(up, at);
        let up_deletion: &[i32; LANES] = chunk(up_deletion, at);
        let left: &[i32; LANES] = chunk(left, at);
        let left_insertion: &[i32; LANES] = chunk(left_insertion, at);
        let score: &mut [i32; LANES] = chunk_mut(score, at);
        let deletion: &mut [i32; LANES] = chunk_mut(deletion, at);
        let insertion: &mut [i32; LANES] = chunk_mut(insertion, at);
        let trace: &mut [u8; LANES] = chunk_mut(trace, at);
        for x in 0..LANES {
            let diagonal = score[x]
                + if a[x] == b[x] {
                    p.match_value
                } else {
                    p.mismatch_penalty
                };
            let opened = up[x] + p.gap_open_penalty;
            let extended = up_deletion[x] + p.gap_extend_penalty;
            let down = opened.max(extended);
            let mut cell = if opened > extended {
                0
            } else {
                DELETION_EXTENDS
            };
            let opened = left[x] + p.gap_open_penalty;
            let extended = left_insertion[x] + p.gap_extend_penalty;
            let right = opened.max(extended);
            cell |= if opened > extended {
                0
            } else {
                INSERTION_EXTENDS
            };
            // The diagonal first, then the insertion, then the deletion.
            let gap = right.max(down);
            cell |= match (diagonal >= gap, right >= down) {
                (true, _) => 0,
                (false, true) => INSERTION,
                (false, false) => DELETION,
            };
            score[x] = diagonal.max(gap);
            deletion[x] = down;
            insertion[x] = right;
            trace[x] = cell;
        }
    }
}

/// The best alignment of the two ends to each other with one gap at most, where the lengths
/// differ: a score the best alignment has or beats.
fn one_gap_score(reference: &[u8], alternate: &[u8], p: &SwParameters) -> i32 {
    let common = reference.len().min(alternate.len());
    let ends = (
        &reference[reference.len() - common..],
        &alternate[alternate.len() - common..],
    );
    let starts = (&reference[..common], &alternate[..common]);
    let pair = |a: u8, b: u8| {
        if a == b {
            p.match_value
        } else {
            p.mismatch_penalty
        }
    };
    let gap = reference.len().abs_diff(alternate.len()) as i32;
    let mut score: i32 = ends.0.iter().zip(ends.1).map(|(&a, &b)| pair(a, b)).sum();
    if gap == 0 {
        return score;
    }
    let mut best = score;
    for k in 0..common {
        score += pair(starts.0[k], starts.1[k]) - pair(ends.0[k], ends.1[k]);
        best = best.max(score);
    }
    best + p.gap_open_penalty + (gap - 1) * p.gap_extend_penalty
}
