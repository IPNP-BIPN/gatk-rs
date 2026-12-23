//! The Java-order pair-HMM ([`crate::pair_hmm`]) on the cells that count, with the bits that the
//! whole matrix gives.
//!
//! Every operation of the recurrence adds or multiplies numbers that are not negative, and rounding
//! keeps their order: a cell whose inputs are no greater is no greater. So the cells of a band, in
//! the operations and the order of the whole matrix, give no more than it does when nothing comes in
//! from the cells left out, and no less when each of those holds as much as it can ([`bounds`]).
//! Where the two have one logarithm, it is the answer; where they have not, on a wider band either,
//! the whole matrix is computed.

mod bounds;
mod bytes;

use crate::idle::{part, spread};
use crate::natural_log_utils::strict_math_log10;
use crate::pair_hmm::{
    cells, initial_condition, initial_condition_log10, reads_likelihoods_given_haplotypes_log10,
    HmmRead, Kernel, JAVA_ORDER_PART, TABLES,
};
use bounds::{bits, Band, Bounds, NO_WORD, WORD};

/// The numbers of haplotypes worth it: the bounds are counted once for all the haplotypes of a read,
/// and among many fgkl ([`crate::pairhmm_fgkl`]) finds those that count for less.
pub const HAPLOTYPES: std::ops::RangeInclusive<usize> = 3..=31;
/// The reads computed at once.
const LANES: usize = 4;

/// How far under a pair's own likelihood the paths left out of its band are, in half bits.
const KEPT: u32 = 116;
/// The same for a pair whose likelihood the normalisation raises: it need only be shown to be low.
const KEPT_OF_LOW: u32 = 16;
/// What the second band has more.
const MORE: u32 = 12;
/// How far beyond the widest band registers are left out: what they held adds up.
const BEYOND: u32 = 28;
/// The highest cost a register is left out from: a sum of more is not told from one that is too high.
const MOST: u8 = 250;
/// The shortest read worth it.
const SHORTEST: usize = 30;

/// No column of the haplotype, and `N`, which matches every base.
const NONE: u8 = 4;
const ANY: u8 = 5;

fn code(base: u8) -> Option<u8> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        b'N' => Some(ANY),
        _ => None,
    }
}

/// A haplotype: its letters as codes with columns that are none of it on either side, the same as
/// one bit each, and where its words are.
struct Haplotype {
    codes: Vec<u8>,
    bits: Vec<u8>,
    /// For each word the last place it starts at, and for each place the one before with the same: the
    /// places plus one.
    last: Vec<u16>,
    before: Vec<u16>,
}

impl Haplotype {
    /// `None` for one with other letters, or too short or long to be worth it.
    fn new(bases: &[u8], around: usize) -> Option<Haplotype> {
        if bases.len() < 32 || bases.len() > 4000 {
            return None;
        }
        let mut codes = vec![NONE; bases.len() + 2 * around];
        let own = &mut codes[around..around + bases.len()];
        for (place, &base) in own.iter_mut().zip(bases) {
            *place = code(base)?;
        }
        let mut last = vec![0; usize::from(NO_WORD) + 1];
        let mut before = vec![0; bases.len()];
        for (start, letters) in own.windows(WORD).enumerate() {
            if letters.contains(&ANY) {
                continue;
            }
            let word = letters
                .iter()
                .fold(0, |word, &code| word << 2 | usize::from(code));
            before[start] = std::mem::replace(&mut last[word], start as u16 + 1);
        }
        Some(Haplotype {
            bits: bases.iter().map(|&b| bits(b).unwrap_or(0)).collect(),
            codes,
            last,
            before,
        })
    }
}

/// How often the words of a read are on each diagonal of a haplotype.
#[derive(Default)]
struct Votes {
    counts: Vec<u8>,
    seen: Vec<u32>,
}

impl Votes {
    /// The diagonal, column less row, with the most words of the read; the first of several.
    fn main_diagonal(&mut self, words: &[u16], rows: usize, haplotype: &Haplotype) -> Option<i32> {
        let diagonals = rows + haplotype.bits.len();
        if self.counts.len() < diagonals {
            self.counts.resize(diagonals, 0);
        }
        self.seen.clear();
        for (k, &word) in words.iter().enumerate() {
            let mut place = haplotype.last[usize::from(word)];
            while place != 0 {
                let start = usize::from(place) - 1;
                let diagonal = start + rows - k * WORD;
                if self.counts[diagonal] == 0 {
                    self.seen.push(diagonal as u32);
                }
                self.counts[diagonal] = self.counts[diagonal].saturating_add(1);
                place = haplotype.before[start];
            }
        }
        let mut best = (0, 0);
        for &diagonal in &self.seen {
            let count = std::mem::take(&mut self.counts[diagonal as usize]);
            if count > best.0 || count == best.0 && diagonal < best.1 {
                best = (count, diagonal);
            }
        }
        (best.0 > 0).then(|| best.1 as i32 - rows as i32)
    }
}

/// A haplotype of a read: the diagonal it is laid on the union by, what the read loses to mismatches
/// on it, and the window that answers for it.
#[derive(Clone, Copy)]
struct Line {
    haplotype: usize,
    diagonal: i32,
    cost: u32,
    window: usize,
}

/// What is computed at once: a band of a haplotype, and of the others that are the same there.
#[derive(Clone, Copy)]
struct Window {
    line: usize,
    band: usize,
    /// The sum of the last row, or no more and no less.
    sums: [f64; 2],
}

/// The transitions of a row (from match to match, from a gap to match, to an insertion, on in a gap,
/// to a deletion) and its priors by the code of the haplotype's letter.
#[derive(Clone, Copy)]
struct Row {
    transitions: [f64; 5],
    priors: [f64; 8],
}

const ENDED: Row = Row {
    transitions: [0.0; 5],
    priors: [0.0; 8],
};

/// A read whose windows are being computed.
#[derive(Default)]
struct Side {
    read: usize,
    rows: Vec<Row>,
    bounds: Bounds,
    bands: [Band; 3],
    lines: Vec<Line>,
    windows: Vec<Window>,
    /// The windows left.
    left: usize,
    /// The haplotypes that the band does not answer.
    whole: Vec<usize>,
    /// The best answer that the normalisation goes by, or no more.
    best: f64,
    /// The windows are the second of their haplotypes.
    again: bool,
}

/// Match, insertion and deletion, each no more and no less for each of two windows.
type Cell = [[f64; 4]; 3];
const ZERO: Cell = [[0.0; 4]; 3];

/// One of the two windows of a run.
struct Track<'a> {
    side: &'a Side,
    /// The haplotype's codes, from the one of row 1 on diagonal 0 of the union less `shift`.
    codes: &'a [u8],
    shift: i32,
    /// The columns of the union that it has, from its column 0 on.
    columns: (i32, i32),
    /// What it starts with.
    start: f64,
}

#[derive(Default)]
struct Space {
    votes: Votes,
    sides: [Side; 2],
    /// The rows that two bands have together, with what comes in to each.
    both: [Band; 2],
    cells: [Vec<Cell>; 2],
}

/// What a caller asks, and what is the same for all its reads.
struct Ask<'a, F> {
    haplotypes: &'a [&'a [u8]],
    index: Vec<Option<Haplotype>>,
    around: usize,
    reads: &'a [HmmRead<'a>],
    cap: f64,
    barred: Option<usize>,
    least: F,
}

impl<'a, F: Fn(&HmmRead<'_>) -> f64> Ask<'a, F> {
    fn new(
        haplotypes: &'a [&'a [u8]],
        reads: &'a [HmmRead<'a>],
        cap: f64,
        barred: Option<usize>,
        least: F,
    ) -> Self {
        let around = reads.iter().map(|r| r.bases.len()).max().unwrap_or(0) + 64;
        Ask {
            haplotypes,
            index: haplotypes
                .iter()
                .map(|h| Haplotype::new(h, around))
                .collect(),
            around,
            reads,
            cap,
            barred,
            least,
        }
    }

    /// How much more than the best a haplotype may cost before the normalisation raises it.
    fn rise(&self) -> u32 {
        let rise = (0.1 - self.cap) * std::f64::consts::LOG2_10 * 2.0;
        rise.ceil().min(f64::from(MOST)) as u32
    }
}

impl Side {
    /// Takes a read and chooses its windows; `false` where the band does not answer it.
    fn open(
        &mut self,
        ask: &Ask<'_, impl Fn(&HmmRead<'_>) -> f64>,
        r: usize,
        votes: &mut Votes,
    ) -> bool {
        let read = &ask.reads[r];
        let rows = read.bases.len();
        self.read = r;
        self.again = false;
        self.best = f64::NEG_INFINITY;
        self.left = 0;
        self.lines.clear();
        self.windows.clear();
        self.whole.clear();
        if rows < SHORTEST {
            return false;
        }
        if !self.bounds.read(read) {
            return false;
        }
        for (h, haplotype) in ask.index.iter().enumerate() {
            let placed = haplotype.as_ref().and_then(|haplotype| {
                let diagonal = votes.main_diagonal(self.bounds.words(), rows, haplotype)?;
                Some(Line {
                    haplotype: h,
                    diagonal,
                    cost: self.bounds.lost_along(&haplotype.bits, diagonal),
                    window: usize::MAX,
                })
            });
            match placed {
                Some(line) => self.lines.push(line),
                None => self.whole.push(h),
            }
        }
        let Some(best) = self.lines.iter().map(|line| line.cost).min() else {
            return false;
        };
        let letters = |line: &Line| {
            let haplotype = ask.index[line.haplotype].as_ref().expect("it was placed");
            (&haplotype.bits[..], line.diagonal)
        };
        let low = best + ask.rise();
        let kept = self
            .lines
            .iter()
            .map(|line| line.cost)
            .filter(|&cost| cost <= low)
            .max();
        let kept = kept.unwrap_or(best) + KEPT;
        let byte = |cost: u32| u8::try_from(cost).unwrap_or(u8::MAX);
        if !self.bounds.lay(self.lines.iter().map(letters)) {
            return false;
        }
        self.bounds
            .count(byte(kept.max(low) + MORE + BEYOND).min(MOST));
        for (band, limit) in [(0, kept), (1, low + KEPT_OF_LOW)] {
            let mut of =
                (0..self.lines.len()).filter(|&k| usize::from(self.lines[k].cost > low) == band);
            let Some(first) = of.next() else { continue };
            let of: Vec<usize> = std::iter::once(first).chain(of).collect();
            if !self.bounds.band(byte(limit), &mut self.bands[band]) {
                self.windows.clear();
                return false;
            }
            if !self.group(ask, band, &of) {
                self.windows.clear();
                return false;
            }
        }
        self.left = self.windows.len();
        self.rows.clear();
        let rows = read.bases.iter().zip(read.quals).zip(read.insertion_quals);
        let rows = rows.zip(read.deletion_quals).zip(read.gap_continuation);
        self.rows.extend(
            rows.map(|((((&base, &quality), &insertion), &deletion), &gap)| {
                let [quality, insertion, deletion, gap] =
                    [quality, insertion, deletion, gap].map(usize::from);
                let (matched, mismatched) = (TABLES.prob[quality], TABLES.mismatch[quality]);
                let mut priors = [
                    mismatched, mismatched, mismatched, mismatched, 0.0, matched, 0.0, 0.0,
                ];
                match code(base) {
                    Some(code) if code < NONE => priors[usize::from(code)] = matched,
                    _ => priors[..4].fill(matched),
                }
                Row {
                    transitions: [
                        TABLES.match_to_match[insertion * 256 + deletion],
                        TABLES.prob[gap],
                        TABLES.error[insertion],
                        TABLES.error[gap],
                        TABLES.error[deletion],
                    ],
                    priors,
                }
            }),
        );
        true
    }

    /// Gives each of the lines `of` a window on a band: one for those that are the same there.
    /// `false` where the band goes too far past a haplotype.
    fn group(
        &mut self,
        ask: &Ask<'_, impl Fn(&HmmRead<'_>) -> f64>,
        band: usize,
        of: &[usize],
    ) -> bool {
        let columns = columns(&self.bands[band].rows);
        let began = self.windows.len();
        for &k in of {
            let line = self.lines[k];
            let Some(own) = letters(ask, &line, columns) else {
                return false;
            };
            let length = |line: &Line| ask.haplotypes[line.haplotype].len();
            let same = |window: &Window| {
                let other = self.lines[window.line];
                other.diagonal == line.diagonal
                    && length(&other) == length(&line)
                    && letters(ask, &other, columns) == Some(own)
            };
            let window = match self.windows[began..].iter().position(same) {
                Some(window) => began + window,
                None => {
                    self.windows.push(Window {
                        line: k,
                        band,
                        sums: [0.0; 2],
                    });
                    self.windows.len() - 1
                }
            };
            self.lines[k].window = window;
        }
        true
    }

    /// Whether all the haplotypes of a window are the same on more columns too.
    fn alike(
        &self,
        ask: &Ask<'_, impl Fn(&HmmRead<'_>) -> f64>,
        window: usize,
        columns: (i32, i32),
    ) -> bool {
        let of = |line: &Line| letters(ask, line, columns);
        let first = of(&self.lines[self.windows[window].line]);
        first.is_some()
            && self
                .lines
                .iter()
                .filter(|line| line.window == window)
                .all(|line| of(line) == first)
    }

    /// The window as one of a run.
    fn track<'a>(
        &'a self,
        ask: &'a Ask<'_, impl Fn(&HmmRead<'_>) -> f64>,
        window: usize,
    ) -> Track<'a> {
        let line = self.lines[self.windows[window].line];
        let haplotype = ask.index[line.haplotype].as_ref().expect("it was placed");
        let length = haplotype.bits.len();
        Track {
            side: self,
            codes: &haplotype.codes,
            shift: ask.around as i32 + line.diagonal,
            columns: (-line.diagonal, length as i32 - line.diagonal),
            start: initial_condition() / length as f64,
        }
    }
}

/// The columns of the union that a band has.
fn columns(rows: &[(i32, i32)]) -> (i32, i32) {
    (1..)
        .zip(rows)
        .fold((i32::MAX, i32::MIN), |(from, to), (row, &(first, last))| {
            (from.min(row + first), to.max(row + last))
        })
}

/// The codes of a haplotype on columns of the union, if it has or has not one for certain in each.
fn letters<'a>(
    ask: &'a Ask<'_, impl Fn(&HmmRead<'_>) -> f64>,
    line: &Line,
    columns: (i32, i32),
) -> Option<&'a [u8]> {
    let codes = &ask.index[line.haplotype].as_ref()?.codes;
    let shift = ask.around as i32 + line.diagonal - 1;
    let from = usize::try_from(columns.0 + shift).ok()?;
    let to = usize::try_from(columns.1 + shift).ok()?;
    codes.get(from..=to)
}

/// The rows of two bands with the diagonals of both, and what comes in to each of the two there.
fn together(sides: [&Side; 2], bands: [usize; 2], both: &mut [Band; 2]) {
    let own = [0, 1].map(|x| &sides[x].bands[bands[x]].rows);
    let count = own[0].len().max(own[1].len());
    for (x, band) in both.iter_mut().enumerate() {
        band.rows.clear();
        band.rows
            .extend((0..count).map(|k| match (own[0].get(k), own[1].get(k)) {
                (Some(a), Some(b)) => (a.0.min(b.0), a.1.max(b.1)),
                (Some(&a), None) | (None, Some(&a)) => a,
                (None, None) => unreachable!("one of the two has as many"),
            }));
        sides[x].bounds.edges(band);
    }
}

/// The last row's sum, no more and no less, for two windows on the same rows and diagonals.
fn run(tracks: [Track<'_>; 2], bands: [&Band; 2], space: &mut [Vec<Cell>; 2]) -> [[f64; 2]; 2] {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: there are only windows where AVX2 was detected.
    unsafe {
        run_avx2(tracks, bands, space)
    }
    #[cfg(not(target_arch = "x86_64"))]
    run_lanes(tracks, bands, space)
}

/// [`run_lanes`] compiled with AVX2 enabled: the same operations, which are not contracted.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn run_avx2(
    tracks: [Track<'_>; 2],
    bands: [&Band; 2],
    space: &mut [Vec<Cell>; 2],
) -> [[f64; 2]; 2] {
    run_lanes(tracks, bands, space)
}

#[inline(always)]
fn run_lanes(
    tracks: [Track<'_>; 2],
    bands: [&Band; 2],
    space: &mut [Vec<Cell>; 2],
) -> [[f64; 2]; 2] {
    const NONE: [f64; 4] = [0.0; 4];
    let rows = &bands[0].rows[..];
    let low = rows.iter().map(|r| r.0).min().unwrap_or(0);
    let high = rows.iter().map(|r| r.1).max().unwrap_or(0) + 1;
    let size = (high - low) as usize + 1;
    let [above, here] = space;
    for row in [&mut *above, &mut *here] {
        if row.len() < size {
            row.resize(size, ZERO);
        }
    }
    let (mut above, mut here) = (&mut above[..size], &mut here[..size]);
    let at = |diagonal: i32| (diagonal - low) as usize;
    let starts = [tracks[0].start, tracks[1].start];
    // What comes from outside is in the lanes that hold no less.
    let from_outside = |a: f64, b: f64| [0.0, a * starts[0], 0.0, b * starts[1]];
    let alone = std::ptr::eq(tracks[0].side, tracks[1].side);
    let counts = [0, 1].map(|x| tracks[x].side.rows.len());
    let mut sums = [[0.0; 2]; 2];
    let Some(&first) = rows.first() else {
        return sums;
    };
    // Row 0: a deletion in every column.
    let mut known = (first.0, first.1 + 1);
    for diagonal in known.0..=known.1 {
        let [a, b] = [0, 1].map(|x| {
            let (from, to) = tracks[x].columns;
            if (from..=to).contains(&diagonal) {
                starts[x]
            } else {
                0.0
            }
        });
        above[at(diagonal)] = [[0.0; 4], [0.0; 4], [a, a, b, b]];
    }
    for (i, &(first, last)) in rows.iter().enumerate() {
        for diagonal in (first..known.0).chain(known.1 + 1..=last) {
            let [a, b] = [0, 1].map(|x| {
                if i < counts[x] {
                    tracks[x].side.bounds.cell(i, diagonal)
                } else {
                    [0.0; 3]
                }
            });
            above[at(diagonal)] = std::array::from_fn(|k| from_outside(a[k], b[k]));
        }
        let [a, b] = [0, 1].map(|x| bands[x].edges.get(i).unwrap_or(&NONE));
        let left = [from_outside(a[0], b[0]), [0.0; 4], from_outside(a[1], b[1])];
        if last + 1 > known.1 {
            above[at(last + 1)] = [from_outside(a[2], b[2]), from_outside(a[3], b[3]), [0.0; 4]];
        }
        let (from, count) = (at(first), (last - first + 1) as usize);
        let of = [0, 1].map(|x| tracks[x].side.rows.get(i).unwrap_or(&ENDED));
        let codes = [0, 1].map(|x| {
            // Past the end of a read any codes do.
            let from = (first + tracks[x].shift + i.min(counts[x] - 1) as i32) as usize;
            &tracks[x].codes[from..from + count]
        });
        sweep(
            &mut here[from..from + count],
            &above[from..],
            codes,
            of,
            &left,
            alone,
        );
        std::mem::swap(&mut above, &mut here);
        known = (first, last);
        for x in 0..2 {
            if counts[x] != i + 1 {
                continue;
            }
            // What the haplotype has outside the band, in its place in the reference's order.
            let mut beyond = tracks[x]
                .side
                .bounds
                .beyond(first, last)
                .map(|held| held * starts[x]);
            let row = i as i32 + 1;
            if tracks[x].columns.0 + 1 >= first + row {
                beyond[0] = 0.0;
            }
            if tracks[x].columns.1 <= last + row {
                beyond[1] = 0.0;
            }
            let (mut least, mut most) = (0.0, beyond[0]);
            for cell in &above[from..from + count] {
                least += cell[0][2 * x] + cell[1][2 * x];
                most += cell[0][2 * x + 1] + cell[1][2 * x + 1];
            }
            // Each term right of the band changes the sum only where it is over half a unit of it.
            if beyond[1] > least / (1u64 << 55) as f64 {
                most = (most + 3.0 * beyond[1]) * (1.0 + 1.0 / (1u64 << 51) as f64);
            }
            // A bound too high for a number, times a prior of 0.
            sums[x] = [least, if most.is_nan() { f64::INFINITY } else { most }];
        }
    }
    sums
}

/// One row of a band for two windows: the recurrence of [`crate::pair_hmm`], operation for operation.
#[inline(always)]
fn sweep(
    here: &mut [Cell],
    above: &[Cell],
    codes: [&[u8]; 2],
    rows: [&Row; 2],
    left: &Cell,
    alone: bool,
) {
    let [a, b] = rows;
    let b = if alone { a } else { b };
    let [to_match, close, insert, stay, delete]: [[f64; 4]; 5] = std::array::from_fn(|k| {
        let (a, b) = (a.transitions[k], b.transitions[k]);
        [a, a, b, b]
    });
    // The same number, but in a register of its own the deletions need not wait for the insertions'.
    let on = std::hint::black_box(stay);
    let mut left = *left;
    let columns = here
        .iter_mut()
        .zip(above.windows(2))
        .zip(codes[0])
        .zip(codes[1]);
    for (((cell, above), &x), &y) in columns {
        let (diagonal, up) = (&above[0], &above[1]);
        let (x, y) = (a.priors[usize::from(x & 7)], b.priors[usize::from(y & 7)]);
        let prior = [x, x, y, y];
        let mut next = ZERO;
        for l in 0..4 {
            next[0][l] = prior[l]
                * (diagonal[0][l] * to_match[l]
                    + diagonal[1][l] * close[l]
                    + diagonal[2][l] * close[l]);
            next[1][l] = up[0][l] * insert[l] + up[1][l] * stay[l];
            next[2][l] = left[0][l] * delete[l] + left[2][l] * on[l];
        }
        *cell = next;
        left = next;
    }
}

/// The reads against the haplotypes into `out[h][r]`: once `normalizeLikelihoods(cap)` and
/// `filterPoorlyModeledEvidence(least)` have run, the bits the whole matrices give. `barred` is the
/// haplotype that the normalisation does not take for the best.
///
/// `false`, with `out` untouched, where it is not worth it.
pub fn reads_likelihoods_to_normalize(
    haplotypes: &[&[u8]],
    reads: &[HmmRead<'_>],
    cap: f64,
    barred: Option<usize>,
    least: impl Fn(&HmmRead<'_>) -> f64 + Sync,
    out: &mut [Vec<f64>],
) -> bool {
    // shortcut: four lanes only. AVX-512 computes whole matrices eight reads at a time, against which
    // a band is not measured; and x86-64 needs AVX2 for the bytes. Upgrade: a run of four windows.
    let four = Kernel::best().lanes() == LANES;
    let bytes = !cfg!(target_arch = "x86_64") || Kernel::best() == Kernel::Avx2;
    if !(HAPLOTYPES.contains(&haplotypes.len()) && four && bytes) {
        return false;
    }
    let ask = Ask::new(haplotypes, reads, cap, barred, least);
    let together = part(reads.len(), cells(reads, haplotypes), 2 * JAVA_ORDER_PART);
    let answered = spread((0..reads.len()).step_by(together), |from| {
        let part = from..reads.len().min(from + together);
        let mut answers = Answers::new(&ask, part.clone());
        in_bands(&ask, part, &mut answers);
        in_whole(&ask, &mut answers);
        answers.log10
    });
    let answered = answered
        .iter()
        .flat_map(|part| part.chunks(haplotypes.len()));
    for (r, answers) in answered.enumerate() {
        for (values, &answer) in out.iter_mut().zip(answers) {
            values[r] = answer;
        }
    }
    true
}

/// What is known of some reads.
struct Answers {
    first: usize,
    haplotypes: usize,
    /// Read by read.
    log10: Vec<f64>,
    /// The reads left to compute whole, each with its haplotypes.
    whole: Vec<(usize, Vec<usize>)>,
}

impl Answers {
    fn new<F>(ask: &Ask<'_, F>, reads: std::ops::Range<usize>) -> Self {
        Answers {
            first: reads.start,
            haplotypes: ask.haplotypes.len(),
            log10: vec![0.0; reads.len() * ask.haplotypes.len()],
            whole: Vec::new(),
        }
    }

    fn set(&mut self, r: usize, haplotype: usize, log10: f64) {
        self.log10[(r - self.first) * self.haplotypes + haplotype] = log10;
    }
}

/// The answers that bands give.
fn in_bands<F: Fn(&HmmRead<'_>) -> f64>(
    ask: &Ask<'_, F>,
    reads: std::ops::Range<usize>,
    out: &mut Answers,
) {
    thread_local! {
        static SPACE: std::cell::Cell<Option<Box<Space>>> = const { std::cell::Cell::new(None) };
    }
    let mut space = SPACE.take().unwrap_or_default();
    // A window that is left alone waits for one of the next read: the side it is on, and which.
    let mut waits: Option<(usize, usize)> = None;
    for r in reads {
        let x = waits.map_or(0, |(x, _)| 1 - x);
        if !space.sides[x].open(ask, r, &mut space.votes) {
            out.whole.push((r, (0..ask.haplotypes.len()).collect()));
            continue;
        }
        let mut windows = (0..space.sides[x].windows.len()).map(|window| (x, window));
        while let Some(one) = windows.next() {
            match waits.take().or_else(|| windows.next()) {
                Some(other) => space.answer(ask, [one, other], out),
                None => waits = Some(one),
            }
        }
    }
    if let Some(one) = waits {
        space.answer(ask, [one, one], out);
    }
    SPACE.set(Some(space));
}

/// The answers left, of whole matrices: reads of about one length for the same haplotypes together.
fn in_whole<F>(ask: &Ask<'_, F>, out: &mut Answers) {
    let mut left = std::mem::take(&mut out.whole);
    left.sort_by(|(a, of_a), (b, of_b)| {
        let length = |r: usize| ask.reads[r].bases.len();
        (of_a, length(*a)).cmp(&(of_b, length(*b)))
    });
    let mut left = &left[..];
    while let Some((_, first)) = left.first() {
        let alike = left
            .iter()
            .take(16 * LANES)
            .take_while(|(_, of)| of == first);
        let count = alike.count().next_multiple_of(LANES).min(left.len());
        let (group, after) = left.split_at(count);
        left = after;
        let mut wanted: Vec<usize> = group.iter().flat_map(|(_, of)| of).copied().collect();
        wanted.sort_unstable();
        wanted.dedup();
        let haplotypes: Vec<&[u8]> = wanted.iter().map(|&h| ask.haplotypes[h]).collect();
        let reads: Vec<HmmRead<'_>> = group.iter().map(|&(r, _)| ask.reads[r]).collect();
        let mut answers = vec![0.0; wanted.len() * reads.len()];
        reads_likelihoods_given_haplotypes_log10(&haplotypes, &reads, &mut answers);
        for (&h, answers) in wanted.iter().zip(answers.chunks(reads.len())) {
            for (&(r, _), &answer) in group.iter().zip(answers) {
                out.set(r, h, answer);
            }
        }
    }
}

impl Space {
    /// Computes two windows, or one twice, and settles the reads that have none left.
    fn answer(
        &mut self,
        ask: &Ask<'_, impl Fn(&HmmRead<'_>) -> f64>,
        two: [(usize, usize); 2],
        out: &mut Answers,
    ) {
        let sides = two.map(|(x, _)| &self.sides[x]);
        let bands = [0, 1].map(|k| sides[k].windows[two[k].1].band);
        let one = std::ptr::eq(&sides[0].bands[bands[0]], &sides[1].bands[bands[1]]);
        if !one {
            together(sides, bands, &mut self.both);
        }
        // Haplotypes that are the same on their own band may not be on the wider one of two.
        let alike = one
            || [0, 1].into_iter().all(|k| {
                // Past the end of a shorter read its last row's codes are read.
                let (own, past) = self.both[k].rows.split_at(sides[k].rows.len());
                let last = own.len() as i32;
                let past = past.iter().fold(columns(own), |c, &(a, b)| {
                    (c.0.min(last + a), c.1.max(last + b))
                });
                sides[k].alike(ask, two[k].1, past)
            });
        if !alike {
            self.answer(ask, [two[0]; 2], out);
            return self.answer(ask, [two[1]; 2], out);
        }
        let tracks = [0, 1].map(|k| sides[k].track(ask, two[k].1));
        let of = if one {
            [&sides[0].bands[bands[0]]; 2]
        } else {
            [&self.both[0], &self.both[1]]
        };
        let sums = run(tracks, of, &mut self.cells);
        for (k, &(x, window)) in two.iter().enumerate() {
            if k == 1 && two[0] == two[1] {
                break;
            }
            let side = &mut self.sides[x];
            side.windows[window].sums = sums[k];
            side.left -= 1;
            if side.left == 0 {
                self.settle(ask, x, out);
            }
        }
    }

    /// The answers of a read whose windows are all computed.
    fn settle(&mut self, ask: &Ask<'_, impl Fn(&HmmRead<'_>) -> f64>, x: usize, out: &mut Answers) {
        let side = &mut self.sides[x];
        let r = side.read;
        // No answer is under the first or over the second, whatever the logarithm's own error.
        const MARGIN: f64 = 1.0 / (1u64 << 50) as f64;
        let log = |sum: f64| strict_math_log10(sum) - initial_condition_log10();
        let logs = |[least, most]: [f64; 2]| {
            if least == most {
                [log(least); 2]
            } else {
                [log(least * (1.0 - MARGIN)), log(most * (1.0 + MARGIN))]
            }
        };
        let answers: Vec<[f64; 2]> = side.windows.iter().map(|w| logs(w.sums)).collect();
        let mut any = f64::NEG_INFINITY;
        for line in side.lines.iter().filter(|line| line.window != usize::MAX) {
            let [least, most] = answers[line.window];
            any = any.max(most);
            if ask.barred != Some(line.haplotype) {
                side.best = side.best.max(least);
            }
            out.set(r, line.haplotype, most);
        }
        // The filter drops the read whatever its answers are.
        let dropped = !side.again && side.whole.is_empty() && any < (ask.least)(&ask.reads[r]);
        let floor = side.best + ask.cap - 1e-6;
        let settled =
            |[least, most]: [f64; 2]| dropped || most < floor || least == most && least.is_finite();
        let mut open = Vec::new();
        for (k, line) in side.lines.iter_mut().enumerate() {
            let window = std::mem::replace(&mut line.window, usize::MAX);
            if window != usize::MAX && !settled(answers[window]) {
                open.push((k, window));
            }
        }
        if !open.is_empty() && !side.again {
            // Once more, on the diagonals that a path as good as what is known of them goes through.
            side.again = true;
            let half_bits = |log10: f64| -log10 * std::f64::consts::LOG2_10 * 2.0;
            let most = half_bits(floor);
            let cost = |&(_, window): &(usize, usize)| {
                let window = &side.windows[window];
                let length = ask.haplotypes[side.lines[window.line].haplotype].len() as f64;
                half_bits(log(window.sums[0]) + strict_math_log10(length)).min(most)
            };
            let cost = open
                .iter()
                .map(cost)
                .fold(0.0, f64::max)
                .min(f64::from(MOST));
            let limit = (cost as u32 + KEPT + MORE).min(u32::from(MOST)) as u8;
            let of: Vec<usize> = open.iter().map(|o| o.0).collect();
            side.windows.clear();
            if side.bounds.band(limit, &mut side.bands[2]) && side.group(ask, 2, &of) {
                side.left = side.windows.len();
                let count = side.left;
                for k in (0..count).step_by(2) {
                    self.answer(ask, [(x, k), (x, (k + 1).min(count - 1))], out);
                }
                return;
            }
        }
        side.whole
            .extend(open.iter().map(|&(k, _)| side.lines[k].haplotype));
        if !side.whole.is_empty() {
            side.whole.sort_unstable();
            out.whole.push((r, std::mem::take(&mut side.whole)));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A linear congruential generator.
    struct Draw(u64);

    impl Draw {
        fn below(&mut self, below: usize) -> usize {
            self.0 = (self.0)
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as usize % below
        }

        fn bases(&mut self, count: usize) -> Vec<u8> {
            (0..count).map(|_| b"ACGT"[self.below(4)]).collect()
        }

        /// The sequence with some bases changed, added and taken out.
        fn changed(&mut self, bases: &[u8], changes: usize) -> Vec<u8> {
            let mut bases = bases.to_vec();
            for _ in 0..changes {
                let at = self.below(bases.len());
                match self.below(5) {
                    0 => drop(bases.drain(at..(at + 1 + self.below(12)).min(bases.len()))),
                    1 => {
                        let count = 1 + self.below(12);
                        let more = self.bases(count);
                        drop(bases.splice(at..at, more));
                    }
                    2 => bases[at] = b"ACGTN"[self.below(5)],
                    _ => bases[at] = b"ACGT"[self.below(4)],
                }
            }
            bases
        }

        /// Haplotypes a few changes apart and reads of them: bases and qualities, then those of
        /// insertions, deletions and gaps gone on with. Some of the reads are of another sequence,
        /// some go past the haplotypes, and in every third region they fit in several places.
        fn region(&mut self, round: usize) -> (Vec<Vec<u8>>, Vec<[Vec<u8>; 5]>) {
            let length = 60 + self.below(240);
            let unit = if round.is_multiple_of(3) {
                1 + self.below(40)
            } else {
                length
            };
            let motif = self.bases(unit);
            let reference: Vec<u8> = motif.into_iter().cycle().take(length).collect();
            let haplotypes: Vec<Vec<u8>> = (0..3 + self.below(29))
                .map(|_| {
                    let changes = self.below(5);
                    self.changed(&reference, changes)
                })
                .collect();
            let reads = (0..1 + self.below(12)).map(|_| {
                let haplotype = &haplotypes[self.below(haplotypes.len())];
                let from = self.below(haplotype.len() / 2);
                let to = haplotype.len().min(from + 15 + self.below(140));
                let changes = self.below(3);
                let mut bases = self.changed(&haplotype[from..to], changes);
                match self.below(10) {
                    0 => bases = self.bases(bases.len()),
                    1 => bases.splice(0..0, self.bases(30)).for_each(drop),
                    2 => bases.extend(self.bases(30)),
                    _ => {}
                }
                let mut each = |of: &[u8]| -> Vec<u8> {
                    (bases.iter()).map(|_| of[self.below(of.len())]).collect()
                };
                let quals = each(&[2, 6, 12, 25, 30, 37, 37, 37, 40, 60]);
                // Every fourth region has low, varied penalties, as a DRAGstr model may have.
                let gaps = if round.is_multiple_of(4) {
                    [
                        each(&[6, 9, 15, 30, 45]),
                        each(&[6, 7, 20, 40]),
                        each(&[4, 5, 10, 12]),
                    ]
                } else {
                    [each(&[45]), each(&[45]), each(&[10])]
                };
                let [insertions, deletions, on] = gaps;
                [bases, quals, insertions, deletions, on]
            });
            let reads = reads.collect();
            (haplotypes, reads)
        }
    }

    fn hmm_reads<'a>(reads: &'a [[Vec<u8>; 5]]) -> Vec<HmmRead<'a>> {
        let read = |read: &'a [Vec<u8>; 5]| HmmRead {
            bases: &read[0],
            quals: &read[1],
            insertion_quals: &read[2],
            deletion_quals: &read[3],
            gap_continuation: &read[4],
        };
        reads.iter().map(read).collect()
    }

    /// Every cell of the whole matrices is under what a band takes for it, and so is what the last
    /// row holds left and right of any diagonal.
    #[test]
    fn no_cell_holds_more_than_its_bound() {
        let mut draw = Draw(11);
        let (mut side, mut votes) = (Side::default(), Votes::default());
        let (mut close, mut left_out) = (0, 0);
        for round in 0..60 {
            let (haplotypes, reads) = draw.region(round);
            let haplotypes: Vec<&[u8]> = haplotypes.iter().map(Vec::as_slice).collect();
            let reads = hmm_reads(&reads);
            let ask = Ask::new(&haplotypes, &reads, -4.5, None, |_: &HmmRead<'_>| -8.0);
            for (r, read) in reads.iter().enumerate() {
                if !side.open(&ask, r, &mut votes) {
                    continue;
                }
                for line in side.lines.iter().take(4) {
                    let rows = whole_matrix(haplotypes[line.haplotype], read);
                    for (i, row) in rows.iter().enumerate() {
                        for (j, cell) in row.iter().enumerate() {
                            let diagonal = j as i32 - line.diagonal - i as i32;
                            let bounds = side.bounds.cell(i, diagonal);
                            for (held, bound) in cell.iter().zip(bounds) {
                                assert!(*held <= bound, "{round} {r} {i} {j}: {cell:?} {bounds:?}");
                                close += usize::from(*held > bound / 64.0);
                                left_out += usize::from(*held > 0.0 && bound < 1e-30);
                            }
                        }
                    }
                    let last = rows.last().expect("row 0");
                    let sum = |cells: &[[f64; 3]]| cells.iter().map(|c| c[0] + c[1]).sum::<f64>();
                    for (j, _) in last.iter().enumerate() {
                        let diagonal = j as i32 - line.diagonal - read.bases.len() as i32;
                        let beyond = side.bounds.beyond(diagonal, diagonal);
                        assert!(sum(&last[..j]) <= beyond[0] && sum(&last[j + 1..]) <= beyond[1]);
                    }
                }
            }
        }
        assert!(close > 100_000 && left_out > 100_000, "{close} {left_out}");
    }

    /// The match, insertion and deletion of every cell, for a haplotype that starts with 1.
    fn whole_matrix(haplotype: &[u8], read: &HmmRead<'_>) -> Vec<Vec<[f64; 3]>> {
        let width = haplotype.len() + 1;
        let mut rows = vec![vec![[0.0, 0.0, 1.0]; width]];
        for i in 0..read.bases.len() {
            let [stay, close, insert, on, delete, _] = crate::pair_hmm::qual_to_trans_probs(
                read.insertion_quals[i],
                read.deletion_quals[i],
                read.gap_continuation[i],
            );
            let above = &rows[i];
            let mut row = vec![[0.0; 3]; width];
            for j in 1..width {
                let ([m, x, y], up, left) = (above[j - 1], above[j], row[j - 1]);
                let prior = crate::pair_hmm::prior(read.bases[i], haplotype[j - 1], read.quals[i]);
                row[j] = [
                    prior * (m * stay + x * close + y * close),
                    up[0] * insert + up[1] * on,
                    left[0] * delete + left[2] * on,
                ];
            }
            rows.push(row);
        }
        rows
    }

    /// On bands far too narrow, which wander, the whole matrix's sum is still between the two given.
    #[test]
    fn a_band_too_narrow_gives_bounds_of_the_sum() {
        let mut draw = Draw(5);
        let (mut side, mut votes) = (Side::default(), Votes::default());
        let mut cells = Default::default();
        let (mut apart, mut near) = (0, 0);
        for round in 0..150 {
            let (haplotypes, reads) = draw.region(round);
            let haplotypes: Vec<&[u8]> = haplotypes.iter().map(Vec::as_slice).collect();
            let reads = hmm_reads(&reads);
            let ask = Ask::new(&haplotypes, &reads, -4.5, None, |_: &HmmRead<'_>| -8.0);
            for (r, read) in reads.iter().enumerate() {
                if !side.open(&ask, r, &mut votes) {
                    continue;
                }
                let (mut first, mut last) = (-(draw.below(9) as i32), draw.below(9) as i32);
                let mut band = Band::default();
                for _ in read.bases {
                    first = (first + draw.below(3) as i32 - 1).clamp(-20, 0);
                    last = (last + draw.below(3) as i32 - 1).clamp(0, 20);
                    band.rows.push((first, last));
                }
                side.bounds.edges(&mut band);
                let two = [0, draw.below(side.windows.len())];
                let sums = run(two.map(|k| side.track(&ask, k)), [&band; 2], &mut cells);
                for (window, [least, most]) in two.into_iter().zip(sums) {
                    let haplotype = haplotypes[side.lines[side.windows[window].line].haplotype];
                    let rows = whole_matrix(haplotype, read);
                    let last = rows.last().expect("row 0").iter();
                    let start = initial_condition() / haplotype.len() as f64;
                    let sum = last.map(|cell| cell[0] + cell[1]).sum::<f64>() * start;
                    let rounding = 1.0 + 1e-12;
                    assert!(least <= sum * rounding, "{round} {r}: {least} {sum}");
                    assert!(sum <= most * rounding, "{round} {r}: {sum} {most}");
                    apart += usize::from(least < sum * 0.9);
                    near += usize::from(least < sum * 0.9 && most < sum * (1 << 20) as f64);
                }
            }
        }
        assert!(apart > 100 && near > 20, "{apart} {near}");
    }

    /// Normalised and filtered, the answers are the whole matrices' bits, though some are bounds.
    #[test]
    fn normalised_answers_are_the_whole_matrices() {
        let mut draw = Draw(7);
        let (mut pairs, mut whole, mut bounded, mut dropped, mut kept) = (0, 0, 0, 0, 0);
        for round in 0..400 {
            let (haplotypes, reads) = draw.region(round);
            let haplotypes: Vec<&[u8]> = haplotypes.iter().map(Vec::as_slice).collect();
            let reads = hmm_reads(&reads);
            let mut java = vec![0.0; haplotypes.len() * reads.len()];
            reads_likelihoods_given_haplotypes_log10(&haplotypes, &reads, &mut java);
            let (cap, least) = ([-4.5, -1.0, -9.0][draw.below(3)], -8.0);
            let barred = [None, Some(draw.below(haplotypes.len()))][draw.below(2)];
            let ask = Ask::new(&haplotypes, &reads, cap, barred, |_: &HmmRead<'_>| least);
            let mut answers = Answers::new(&ask, 0..reads.len());
            in_bands(&ask, 0..reads.len(), &mut answers);
            pairs += java.len();
            whole += answers.whole.iter().map(|(_, of)| of.len()).sum::<usize>();
            in_whole(&ask, &mut answers);
            for (r, actual) in answers.log10.chunks(haplotypes.len()).enumerate() {
                let expected: Vec<f64> =
                    java.iter().skip(r).step_by(reads.len()).copied().collect();
                bounded += expected.iter().zip(actual).filter(|(a, b)| a != b).count();
                let normalised = |values: &[f64]| -> Option<Vec<u64>> {
                    let best = (values.iter().enumerate())
                        .filter(|(a, _)| barred != Some(*a))
                        .fold(f64::NEG_INFINITY, |best, (_, &value)| best.max(value));
                    (values.iter().any(|&value| value >= least))
                        .then(|| values.iter().map(|v| v.max(best + cap).to_bits()).collect())
                };
                let expected = normalised(&expected);
                assert_eq!(expected, normalised(actual), "round {round}, read {r}");
                *(if expected.is_some() {
                    &mut kept
                } else {
                    &mut dropped
                }) += 1;
            }
        }
        assert!(
            whole * 3 < pairs && bounded > 1000 && dropped > 100 && kept > 500,
            "{pairs} {whole} {bounded} {dropped} {kept}"
        );
    }

    #[test]
    fn reads_and_haplotypes_no_band_answers_are_left_to_others() {
        let mut out = vec![vec![1.0]; 2];
        let two: [&[u8]; 2] = [&[b'A'; 40]; 2];
        let least = |_: &HmmRead<'_>| 0.0;
        assert!(!reads_likelihoods_to_normalize(
            &two,
            &[],
            -4.5,
            None,
            least,
            &mut out
        ));
        // No reads, letters that are not bases, and a haplotype and a read too short.
        let three: [&[u8]; 3] = [&[b'A'; 40], &[b'R'; 40], b"ACGT"];
        let quals = [30; 40];
        for bases in [&b"ACGT"[..], &[b'A'; 40], &[b'R'; 40]] {
            let quals = &quals[..bases.len()];
            let read = HmmRead {
                bases,
                quals,
                insertion_quals: quals,
                deletion_quals: quals,
                gap_continuation: quals,
            };
            let mut java = vec![0.0; 3];
            reads_likelihoods_given_haplotypes_log10(&three, &[read], &mut java);
            let ask = Ask::new(&three, std::slice::from_ref(&read), -1e9, None, least);
            let mut answers = Answers::new(&ask, 0..1);
            in_bands(&ask, 0..1, &mut answers);
            in_whole(&ask, &mut answers);
            assert_eq!(answers.log10, java);
        }
    }
}
