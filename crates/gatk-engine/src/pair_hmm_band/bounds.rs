//! What the cells of the pair-HMM hold at the most, for one read and all its haplotypes at once.
//!
//! Each haplotype is laid by its main diagonal, the one that shares the most with the read, on the
//! union of all of them: the letters that any of them has at a column. The recurrence is then run
//! once on the union with costs, in half bits rounded down, for shares, and sixteen diagonals at a
//! time ([`Bounds::forward`]): what it gives is no more than what is lost in any of the haplotypes.
//! A pass from the end ([`Bounds::backward`]) chooses the band, which only has to be good.
//!
//! # Why no cell holds more
//!
//! Row `i` holds no more than its costs say times [`Bounds::grown`], and what the paths left out bring:
//!
//! - `m` and `x`, the match and the insertion, are sums of what the row above holds: `less_near`
//!   gives the cost of a sum, or less, but for a 256th of it. There are at most two on the way from
//!   one row to the next.
//! - `y` at a diagonal `e` is the sum over `k > 0` of `m(e - k) d c^(k - 1)`. With `p` a little more
//!   than `c` it is no more than `K = 1 / (1 - c / p)` times the largest `m(e - k) d p^(k - 1)`, which
//!   [`Scan`] finds: `S(m)`. What `S` gives falls to the right by `p` a diagonal at the most, so
//!   `S(S(m)) <= t S(m)` with `t = d K / p`.
//! - The matches that come from the deletions of the row above would make a row wait for the whole of
//!   the one before. For `f` the other matches, `y <= S(f) + S(y above) <= S(f) + t S(f above) + ...`,
//!   which is what `deletions` counts: `S(f)` and `t` times itself in the row above.
//! - The ways on from a cell hold no more than it does: a match goes on with `1 - a - d`, to an
//!   insertion with `a` and to a deletion with `d`, a gap with `c` and `1 - c`. Only the deletions of
//!   a row are opened by its own quality and closed by the next one's, so a row adds what they fall
//!   by. But for that no cell is over 1, though the cost of a sum cannot fall under 0.
//! - A register none of whose cells is under a cost is left out, and its paths with it. For the same
//!   reason all that these ever bring to a row is no more than the cells they were left out at held.

use super::bytes::{Bytes, LANES};
use crate::pair_hmm::{HmmRead, TABLES};
use std::sync::LazyLock;

/// The most registers counted for a read, 4 MiB of them: a read of 250 bases on 4,000 columns.
const REGISTERS: usize = 1 << 16;
/// What a cost is counted in: half bits.
const UNITS: f64 = 2.0;
/// The most a row adds to what the costs say: two sums, and the rounding of the kernel itself.
const GROWN: f64 = (1.0 + 1.0 / 256.0) * (1.0 + 1.0 / 256.0) * (1.0 + 1.0 / (1u64 << 40) as f64);
/// The lowest quality of a gap that is taken, and the least cost of a deletion after a deletion.
const LEAST_OPEN: u8 = 6;
const LEAST_AGAIN: u8 = 8;

fn cost(share: f64) -> f64 {
    -jmath::math::log(share) / std::f64::consts::LN_2 * UNITS
}

/// The share that a cost leaves.
fn left(cost: u32) -> f64 {
    let half = if cost.is_multiple_of(2) {
        1.0
    } else {
        std::f64::consts::FRAC_1_SQRT_2
    };
    f64::from_bits(u64::from(1023 - cost / 2) << 52) * half
}

/// What a cost leaves, and a little more for the rounding.
static LEFT: LazyLock<[f64; 256]> =
    LazyLock::new(|| std::array::from_fn(|c| left(c as u32) * (1.0 + 1.0 / (1 << 20) as f64)));

/// The cost of a mismatch by base quality, or less.
static MISMATCH: LazyLock<[u8; 256]> = LazyLock::new(|| {
    TABLES
        .mismatch
        .map(|p| (cost(p) - 1e-6).floor().clamp(0.0, 200.0) as u8)
});

/// The cost of a gap opened or gone on with, by quality, or a little less.
static ERROR: LazyLock<[f32; 256]> = LazyLock::new(|| {
    TABLES
        .error
        .map(|p| (cost(p) - 1e-4).clamp(0.0, 200.0) as f32)
});

/// By a letter of the read, as one bit or all four: the sets of letters that have none of it.
const OTHERS: [[u8; LANES]; 16] = {
    let mut tables = [[0; LANES]; 16];
    let mut letters = 0;
    while letters < 16 {
        let mut set = 0;
        while set < LANES {
            tables[letters][set] = if letters & set == 0 { u8::MAX } else { 0 };
            set += 1;
        }
        letters += 1;
    }
    tables
};
/// No letter: there is no such column.
const NOWHERE: [u8; LANES] = {
    let mut table = [0; LANES];
    table[0] = u8::MAX;
    table
};

/// The bit of a letter, all four for `N`, `None` for others.
pub(super) fn bits(base: u8) -> Option<u8> {
    match base {
        b'A' => Some(1),
        b'C' => Some(2),
        b'G' => Some(4),
        b'T' => Some(8),
        b'N' => Some(15),
        _ => None,
    }
}

/// What is the same for all reads with one least quality of a gap gone on with.
struct Gaps {
    least: u8,
    /// Down the costs from the start, and from the end.
    scans: [Scan; 2],
    /// The cost of a deletion of any length less that of its first base.
    all_lengths: f32,
}

/// The bases of a read that place it on a haplotype.
pub(super) const WORD: usize = 5;
/// More than any word: fewer bases, or with an `N`.
pub(super) const NO_WORD: u16 = 1 << (2 * WORD);

impl Gaps {
    /// `None` where they are too cheap for any bound.
    fn new(least: u8) -> Option<(Gaps, u8)> {
        let c = TABLES.error[usize::from(least)];
        let longer = (cost(c) - cost(0.85)).floor().min(60.0);
        if longer < 2.0 {
            return None;
        }
        let gaps = Gaps {
            least,
            scans: [longer, cost(c)].map(Scan::new),
            all_lengths: cost(1.0 / (1.0 - c / left(longer as u32))) as f32,
        };
        Some((gaps, longer as u8))
    }
}

/// What a row costs.
#[derive(Clone, Copy)]
struct Costs {
    letter: u8,
    mismatch: u8,
    /// An insertion opened, and gone on with.
    insertion: u8,
    longer: u8,
    /// A deletion opened, with what all its lengths add.
    deletion: u8,
    /// A deletion opened, by its first base alone.
    open: u8,
}

impl Costs {
    /// The cost of a base by the set of letters that a column has.
    #[inline(always)]
    fn lost(&self) -> Bytes {
        let others = Bytes::from(OTHERS[usize::from(self.letter & 15)]);
        others
            .and(Bytes::splat(self.mismatch))
            .or(Bytes::from(NOWHERE))
    }
}

/// The least cost on each diagonal over all before or after it, with `longer` for each step.
#[derive(Clone, Copy)]
struct Scan {
    steps: [Bytes; 4],
    /// From the last lane of the register before, and to the first of the register after.
    up: Bytes,
    down: Bytes,
}

impl Scan {
    fn new(longer: f64) -> Scan {
        let times = |n: usize| (longer * n as f64).round().min(255.0) as u8;
        Scan {
            steps: [1, 2, 4, 8].map(|n| Bytes::splat(times(n))),
            up: std::array::from_fn(|k| times(k + 1)).into(),
            down: std::array::from_fn(|k| times(LANES - k)).into(),
        }
    }

    /// Over the diagonals before: `before` is what the register before had last.
    #[inline(always)]
    fn up(&self, costs: Bytes, before: Bytes) -> Bytes {
        let none = Bytes::splat(u8::MAX);
        let [by1, by2, by4, by8] = self.steps;
        let costs = costs.min(none.on_from::<15, 1>(costs).plus(by1));
        let costs = costs.min(none.on_from::<14, 2>(costs).plus(by2));
        let costs = costs.min(none.on_from::<12, 4>(costs).plus(by4));
        let costs = costs.min(none.on_from::<8, 8>(costs).plus(by8));
        costs.min(before.plus(self.up))
    }

    /// Over the diagonals after: `after` is what the register after had first.
    #[inline(always)]
    fn down(&self, costs: Bytes, after: Bytes) -> Bytes {
        let none = Bytes::splat(u8::MAX);
        let [by1, by2, by4, by8] = self.steps;
        let costs = costs.min(costs.on_from::<1, 15>(none).plus(by1));
        let costs = costs.min(costs.on_from::<2, 14>(none).plus(by2));
        let costs = costs.min(costs.on_from::<4, 12>(none).plus(by4));
        let costs = costs.min(costs.on_from::<8, 8>(none).plus(by8));
        costs.min(after.plus(self.down))
    }
}

/// What sixteen diagonals of a row have lost at the least: its matches, insertions and deletions, and
/// what its mismatches cost.
#[derive(Clone, Copy)]
struct Lost {
    matches: Bytes,
    insertions: Bytes,
    deletions: Bytes,
    letters: Bytes,
}

/// What sixteen diagonals of a row still lose to the end of the read at the least: from a match, from
/// one that no deletion follows, and from an insertion.
#[derive(Clone, Copy)]
struct Left {
    matches: Bytes,
    fresh: Bytes,
    insertions: Bytes,
}

/// The diagonals of each row that are computed, from the first to the last, and what the cells next
/// to them hold at the most, for a haplotype that starts with 1: left of a row its match and
/// deletion, right of the row above its match and insertion.
#[derive(Default)]
pub(super) struct Band {
    pub(super) rows: Vec<(i32, i32)>,
    pub(super) edges: Vec<[f64; 4]>,
}

/// One read laid on the union of its haplotypes. A diagonal is a column less a row. Column 0 of the
/// union is where the main diagonals of all the haplotypes start.
#[derive(Default)]
pub(super) struct Bounds {
    costs: Vec<Costs>,
    /// What the scans add for each further base: no more than it costs, and the nearest.
    longer: u8,
    gaps: Option<Gaps>,
    /// By row, from 0 on, what it may hold more than its costs say: [`GROWN`] and what the deletions fall
    /// by, for each row so far.
    grown: Vec<f64>,
    /// The registers in use, and the first diagonal of the first.
    width: usize,
    first: i32,
    /// The columns of the union, from column 0 of a haplotype to the last.
    columns: (i32, i32),
    /// Its letters: the one of diagonal `d` in row `i` is at `d - first + i`.
    union: Vec<u8>,
    /// The words of the read, one after the other.
    words: Vec<u16>,
    /// By row, from 0 on, `width` registers of what its cells have lost, those of them that are known,
    /// from one up to another, and what all the paths left out so far hold there at the most.
    known: Vec<Lost>,
    spans: Vec<(usize, usize)>,
    left_out: Vec<f64>,
    /// The cost from which on a register is left out.
    most: u8,
    /// By row, from 0 on, the cost of the best path through each cell, and the registers that have one
    /// under `most`.
    through: Vec<Bytes>,
    ways: Vec<(usize, usize)>,
    ends: Vec<Left>,
}

impl Bounds {
    /// Takes a read; `false` where it has other letters, or gaps too cheap for any bound.
    pub(super) fn read(&mut self, read: &HmmRead<'_>) -> bool {
        self.costs.clear();
        self.words.clear();
        let (least, most) =
            (read.gap_continuation.iter()).fold((127, 0), |(a, b), &q| (q.min(a), q.max(b)));
        if self.gaps.as_ref().is_none_or(|gaps| gaps.least != least) {
            let Some((gaps, longer)) = Gaps::new(least) else {
                return false;
            };
            self.gaps = Some(gaps);
            self.longer = longer;
        }
        let all_lengths = self.gaps.as_ref().map_or(0.0, |gaps| gaps.all_lengths);
        let [most, least] = [most, least].map(|quality| 1.0 - TABLES.error[usize::from(quality)]);
        let closed = most / least;
        let (mismatch, error) = (&*MISMATCH, &*ERROR);
        let mut on = 0f32;
        let (mut grown, mut last) = (1.0, 0.0);
        self.grown.clear();
        self.grown.push(grown);
        let rows = read.bases.iter().zip(read.quals).zip(read.insertion_quals);
        let mut rows = rows.zip(read.deletion_quals).zip(read.gap_continuation);
        for start in (0..read.bases.len()).step_by(WORD) {
            let mut word = 0;
            for ((((&base, &quality), &insertion), &deletion), &longer) in rows.by_ref().take(WORD)
            {
                let Some(letter) = bits(base) else {
                    return false;
                };
                if insertion.min(deletion) < LEAST_OPEN {
                    return false;
                }
                // What the insertions that go on have lost is counted in whole numbers, the rest of
                // it kept for the next row.
                let sum = on + error[usize::from(longer)];
                on = sum - sum.floor();
                let d = TABLES.error[usize::from(deletion)];
                // More of a deletion goes on than its row had kept for it.
                grown *= GROWN * (1.0 + f64::max(last * closed - d, 0.0));
                self.grown.push(grown);
                last = d;
                word = if letter == 15 {
                    u32::from(NO_WORD)
                } else {
                    word << 2 | letter.trailing_zeros()
                };
                let [insertion, deletion] = [insertion, deletion].map(|q| error[usize::from(q)]);
                self.costs.push(Costs {
                    letter,
                    mismatch: if letter == 15 {
                        0
                    } else {
                        mismatch[usize::from(quality)]
                    },
                    insertion: (insertion - on) as u8,
                    longer: sum as u8,
                    deletion: (deletion + all_lengths) as u8,
                    open: deletion as u8,
                });
            }
            let known = self.costs.len() == start + WORD && word < u32::from(NO_WORD);
            self.words.push(if known { word as u16 } else { NO_WORD });
        }
        true
    }

    /// The words of the read.
    pub(super) fn words(&self) -> &[u16] {
        &self.words
    }

    pub(super) fn rows(&self) -> usize {
        self.costs.len()
    }

    /// What the read loses to mismatches on a diagonal of a haplotype, given as its letters' bits.
    pub(super) fn lost_along(&self, letters: &[u8], diagonal: i32) -> u32 {
        let rows = self.rows();
        let first = usize::try_from(-diagonal).unwrap_or(0).min(rows);
        let last = usize::try_from(letters.len() as i32 - diagonal)
            .unwrap_or(0)
            .clamp(first, rows);
        let all = |costs: &[Costs]| costs.iter().map(|c| u32::from(c.mismatch)).sum::<u32>();
        let along = letters[(first as i32 + diagonal) as usize..]
            .iter()
            .zip(&self.costs[first..last]);
        all(&self.costs[..first])
            + all(&self.costs[last..])
            + along
                .map(|(&a, c)| {
                    if a & c.letter == 0 {
                        u32::from(c.mismatch)
                    } else {
                        0
                    }
                })
                .sum::<u32>()
    }

    /// Lays haplotypes on their union, the letters of each as bits and its main diagonal; `false` where
    /// there would be too many cells to count.
    pub(super) fn lay<'a>(&mut self, lines: impl Iterator<Item = (&'a [u8], i32)> + Clone) -> bool {
        let rows = self.rows();
        // Column 0 of a haplotype starts a path too.
        let (first, last) = lines
            .clone()
            .fold((i32::MAX, i32::MIN), |(a, b), (letters, d)| {
                (a.min(-d), b.max(letters.len() as i32 - d))
            });
        self.columns = (first, last);
        // One more on either side: a band ends before the outermost ones.
        self.first = first - rows as i32 - 1;
        self.width = ((last + 2 - self.first) as usize).div_ceil(LANES);
        if (rows + 1) * self.width > REGISTERS {
            return false;
        }
        self.union.clear();
        self.union.resize(self.width * LANES + rows, 0);
        for (letters, d) in lines {
            // Letter `k` is on column `k + 1 - d`.
            let from = 1 - d - self.first;
            let skipped = usize::try_from(-from).unwrap_or(0).min(letters.len());
            let from = usize::try_from(from).unwrap_or(0).min(self.union.len());
            for (all, &own) in self.union[from..].iter_mut().zip(&letters[skipped..]) {
                *all |= own;
            }
        }
        true
    }

    /// Row 0 on the diagonals of a register: a deletion in every column, which costs nothing to end.
    #[inline(always)]
    fn start(&self, r: usize) -> Bytes {
        const ENDS: [u8; 3 * LANES] = {
            let mut lanes = [u8::MAX; 3 * LANES];
            let mut k = LANES;
            while k < 2 * LANES {
                lanes[k] = 0;
                k += 1;
            }
            lanes
        };
        let first = (r * LANES) as i32 + self.first;
        let none = |count: i32| count.clamp(0, LANES as i32) as usize;
        let before = Bytes::at(&ENDS, LANES - none(self.columns.0 - first));
        before.or(Bytes::at(
            &ENDS,
            LANES + none(first + LANES as i32 - 1 - self.columns.1),
        ))
    }

    /// Counts what every path through a cell loses at the least, but for the registers whose cells have
    /// all lost `most`.
    pub(super) fn count(&mut self, most: u8) {
        #[cfg(target_arch = "x86_64")]
        // SAFETY: a band is only counted where AVX2 was detected.
        unsafe {
            self.count_avx2(most);
        }
        #[cfg(not(target_arch = "x86_64"))]
        self.both_ways(most);
    }

    /// [`Bounds::both_ways`] compiled with AVX2 enabled.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn count_avx2(&mut self, most: u8) {
        self.both_ways(most);
    }

    #[inline(always)]
    fn both_ways(&mut self, most: u8) {
        self.forward(most);
        self.backward();
    }

    /// What every path to a cell has lost at the least.
    #[inline(always)]
    fn forward(&mut self, most: u8) {
        let Some(Gaps {
            scans: [scan, _], ..
        }) = self.gaps
        else {
            return;
        };
        let width = self.width;
        let none = Bytes::splat(u8::MAX);
        let unknown = Lost {
            matches: none,
            insertions: none,
            deletions: none,
            letters: none,
        };
        self.most = most;
        let mut known = std::mem::take(&mut self.known);
        known.resize(((self.rows() + 1) * width).max(known.len()), unknown);
        for (r, lost) in known[..width].iter_mut().enumerate() {
            *lost = Lost {
                deletions: self.start(r),
                ..unknown
            };
        }
        self.spans.clear();
        self.left_out.clear();
        let (mut from, mut to, mut left_out) = (0, width, 0.0);
        self.spans.push((from, to));
        self.left_out.push(left_out);
        // The three numbers of each cell, and the deletions that go on after the last.
        let cells = (4 * LANES) as f64;
        for (i, costs) in self.costs.iter().enumerate() {
            let (above, here) = known.split_at_mut((i + 1) * width);
            let above = &above[i * width..];
            let here = &mut here[..width];
            let letters = &self.union[i + 1..][..width * LANES];
            let lost = costs.lost();
            let [open, on, delete] =
                [costs.insertion, costs.longer, costs.deletion].map(Bytes::splat);
            let apart = costs.deletion >= LEAST_AGAIN + self.longer;
            let again = Bytes::splat(costs.deletion.saturating_sub(self.longer));
            let known = |r: usize| {
                if (from..to).contains(&r) {
                    above[r]
                } else {
                    unknown
                }
            };
            // An insertion comes from the diagonal after, a deletion from the ones before.
            let inserted = |of: &Lost| of.matches.plus(open).less_near(of.insertions.plus(on));
            let first = from.saturating_sub(1);
            let mut own = known(first);
            let mut comes = inserted(&own);
            let (mut before, mut reach) = (none, none);
            let mut span = (width, 0);
            for (r, place) in here.iter_mut().enumerate().skip(first) {
                let next = known(r + 1);
                let after = inserted(&next);
                let insertions = comes.on_from::<1, 15>(after);
                let letters = lost.pick(Bytes::at(letters, r * LANES));
                let both = own.matches.less_near(own.insertions);
                let matches = both.less_near(own.deletions).plus(letters);
                let opens = if apart { both.plus(letters) } else { matches }.plus(delete);
                let found = scan.up(before.on_from::<15, 1>(opens), reach);
                (before, reach) = (opens, found.last());
                let deletions = if apart {
                    found.less_near(own.deletions.plus(again))
                } else {
                    found
                };
                *place = Lost {
                    matches,
                    insertions,
                    deletions,
                    letters,
                };
                let least = matches.min(insertions).min(deletions);
                if least.below(most).is_some() {
                    span = (span.0.min(r), r + 1);
                } else {
                    left_out += LEFT[usize::from(least.least())];
                    if r >= to {
                        break;
                    }
                }
                (own, comes) = (next, after);
            }
            (from, to) = if span.1 == 0 { (0, 0) } else { span };
            self.spans.push((from, to));
            self.left_out.push(cells * self.grown[i + 1] * left_out);
        }
        self.known = known;
    }

    /// The cost of the best path through each cell, to the nearest: it tells which of them count, not
    /// what they hold.
    #[inline(always)]
    fn backward(&mut self) {
        let Some(Gaps {
            scans: [_, scan], ..
        }) = self.gaps
        else {
            return;
        };
        let (width, last) = (self.width, self.rows());
        let none = Bytes::splat(u8::MAX);
        let nothing = Left {
            matches: none,
            fresh: none,
            insertions: none,
        };
        self.through
            .resize(((last + 1) * width).max(self.through.len()), none);
        self.ways.clear();
        self.ways.resize(last + 1, (0, 0));
        let zero = Bytes::splat(0);
        self.ends.clear();
        self.ends.resize(
            width,
            Left {
                matches: zero,
                fresh: zero,
                insertions: zero,
            },
        );
        let ends = &mut self.ends[..];
        let (mut from, mut to) = self.spans[last];
        self.ways[last] = (from, to);
        for r in from..to {
            let own = &self.known[last * width + r];
            self.through[last * width + r] = own.matches.min(own.insertions);
        }
        for i in (1..last).rev() {
            let (first, end) = self.spans[i];
            let own = &self.known[i * width..][..width];
            let after = &self.known[(i + 1) * width..][..width];
            let through = &mut self.through[i * width..][..width];
            let [open, on] = [self.costs[i].insertion, self.costs[i].longer].map(Bytes::splat);
            let delete = Bytes::splat(self.costs[i - 1].open);
            let (mut deletion, mut reach) = (none, none);
            let mut way = (width, 0);
            for r in (first..end.min(to + 1)).rev() {
                let ended = |r: usize| {
                    if (from..to).contains(&r) {
                        ends[r]
                    } else {
                        nothing
                    }
                };
                let end = ended(r);
                let before = if r > 0 { ended(r - 1).insertions } else { none };
                let further = before.on_from::<15, 1>(end.insertions);
                let lost = if (from..to).contains(&r) {
                    after[r].letters
                } else {
                    none
                };
                let along = end.matches.plus(lost);
                let found = scan.down(end.fresh.plus(lost), reach);
                reach = found.first();
                let deletions = found.min(along);
                let fresh = along.min(further.plus(open));
                let matches = fresh.min(deletions.on_from::<1, 15>(deletion).plus(delete));
                deletion = deletions;
                let insertions = along.min(further.plus(on));
                ends[r] = Left {
                    matches,
                    fresh,
                    insertions,
                };
                let [m, x, y] = [
                    own[r].matches.plus(matches),
                    own[r].insertions.plus(insertions),
                    own[r].deletions.plus(deletions),
                ];
                through[r] = m.min(x).min(y);
                if through[r].below(self.most).is_some() {
                    way = (r, way.1.max(r + 1));
                } else if r < from {
                    break;
                }
            }
            (from, to) = if way.1 == 0 { (0, 0) } else { way };
            self.ways[i] = (from, to);
        }
    }

    /// The diagonals from the first to the last that a path of a cost under `limit` goes through, by
    /// row; `false` where one has none.
    pub(super) fn band(&self, limit: u8, band: &mut Band) -> bool {
        band.rows.clear();
        let rows = self
            .ways
            .iter()
            .zip(self.through.chunks_exact(self.width))
            .skip(1);
        for (&(from, to), costs) in rows {
            let mut costs = costs[from..to].iter().enumerate();
            let first = costs
                .clone()
                .find_map(|(r, costs)| Some((from + r, costs.below(limit)?.0)));
            let last = costs.rfind(|(_, costs)| costs.below(limit).is_some());
            let last = last.and_then(|(r, costs)| Some((from + r, costs.below(limit)?.1)));
            let (Some(first), Some(last)) = (first, last) else {
                return false;
            };
            let diagonal = |(r, lane): (usize, usize)| (r * LANES + lane) as i32 + self.first;
            band.rows.push((diagonal(first), diagonal(last)));
        }
        self.edges(band);
        true
    }

    /// What the cells next to a band hold at the most.
    pub(super) fn edges(&self, band: &mut Band) {
        let left = &*LEFT;
        band.edges.clear();
        band.edges
            .extend(
                band.rows
                    .iter()
                    .take(self.rows())
                    .enumerate()
                    .map(|(i, &(first, last))| {
                        let ([matches, _, deletions], here) =
                            (self.lost(i + 1, first - 1), self.grown[i + 1]);
                        let ([before, inserted, _], above) =
                            (self.lost(i, last + 1), self.grown[i]);
                        let held = |cost: u8| left[usize::from(cost)];
                        let others = [self.left_out[i + 1], self.left_out[i]];
                        [
                            others[0] + here * held(matches),
                            others[0] + here * held(deletions),
                            others[1] + above * held(before),
                            others[1] + above * held(inserted),
                        ]
                    }),
            );
    }

    /// What the matches, the insertions and the deletions of a cell have lost, but for the paths left
    /// out: 255, which is as good as nothing, where only these get.
    #[inline(always)]
    fn lost(&self, i: usize, diagonal: i32) -> [u8; 3] {
        let place = (diagonal - self.first) as usize;
        let (r, lane) = (place / LANES, place % LANES);
        let (from, to) = self.spans[i];
        if !(from..to).contains(&r) {
            return [u8::MAX; 3];
        }
        let lost = &self.known[i * self.width + r];
        [
            lost.matches.lane(lane),
            lost.insertions.lane(lane),
            lost.deletions.lane(lane),
        ]
    }

    /// What a match, an insertion and a deletion hold at the most.
    pub(super) fn cell(&self, i: usize, diagonal: i32) -> [f64; 3] {
        let held = |cost: u8| self.left_out[i] + self.grown[i] * LEFT[usize::from(cost)];
        self.lost(i, diagonal).map(held)
    }

    /// What the last row holds at the most left of a band and right of it.
    pub(super) fn beyond(&self, first: i32, last: i32) -> [f64; 2] {
        let i = self.rows();
        let (from, to) = self.spans[i];
        let place = |r: usize| (r * LANES) as i32 + self.first;
        let held = |diagonals: std::ops::Range<i32>| {
            let costs = diagonals.map(|diagonal| self.lost(i, diagonal));
            let sum = costs.map(|[m, x, _]| LEFT[usize::from(m)] + LEFT[usize::from(x)]);
            self.left_out[i] + self.grown[i] * sum.sum::<f64>()
        };
        [held(place(from)..first), held(last + 1..place(to))]
    }
}
