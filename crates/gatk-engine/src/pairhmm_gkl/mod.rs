//! Intel GKL 0.9.1's native PairHMM, the kernel GATK 4.7.0.0 loads for
//! `--pair-hmm-implementation AVX_LOGLESS_CACHING` (and `_OMP`, the same kernel spread over
//! threads), ported from the disassembly of the `libgkl_pairhmm.so` in the GATK jar (MIT, Intel).
//!
//! Each read × haplotype runs in f32 first, scaled by 2^120. A result under 1e-28 is recomputed
//! in f64, scaled by 2^1020. The answer is `log10(f64) - 307.05…`, or, for an f32 result,
//! `(double)(log10f(f32) - 36.1236f)`. Both logs are glibc's ([`glibc`]).
//!
//! GKL vectorises across anti-diagonals, which gives every cell the scalar recurrence:
//!
//! * `M = ((M[i-1][j-1]·MM + X[i-1][j-1]·GAPM) + Y[i-1][j-1]·GAPM) · distm`
//! * `X = M[i-1][j]·MX + X[i-1][j]·XX`
//! * `Y = M[i][j-1]·MY + Y[i][j-1]·YY`
//! * row 0 is M = X = 0 and Y = 2^120/haplen; column 0 is zero; the result is
//!   `Σj M[R][j] + Σj X[R][j]`, each sum taken in column order.
//!
//! Exactly two things change the bits:
//!
//! * **The x86 build.** On a CPU with AVX-512F/DQ/BW/VL, GKL runs its AVX-512 kernel, and gcc
//!   fused four of the multiply-adds there, writing `a⊗b⊕c` for one rounding:
//!   `M = (Y2⊗GAPM ⊕ (X2⊗GAPM ⊕ M2·MM))·distm`, `X = X1⊗XX ⊕ M1·MX` and `Y = Y1⊗YY ⊕ M1y·MY`.
//!   The AVX2 kernel fuses nothing.
//!   [`Variant::Avx512`] is the default ([`DEFAULT_VARIANT`]). It reproduces GATK 4.7.0.0 on an
//!   AVX-512 host running glibc 2.35, which is the broadinstitute/gatk image.
//!   `GATK_RS_GKL_PAIRHMM=avx2` selects the AVX2 kernel instead. Either runs in any instruction
//!   set; on x86 `GATK_RS_GKL_PAIRHMM_ISA=avx512f|avx2|baseline` caps the body (default the
//!   widest the host has), so one AVX-512 host can test all three.
//! * **Flush-to-zero.** GKL's `initNative` sets MXCSR.FTZ and leaves DAZ off. So every product
//!   that would be subnormal is zero. A sum of terms that are each zero or normal cannot be
//!   subnormal, so only products and fused multiply-adds are flushed. The flush is exactly
//!   x86's, tininess after rounding: a product within half an ULP under `MIN_POSITIVE` that
//!   rounds up to it is kept, one just below that is flushed. The kernel gets that for free by
//!   running the whole matrix at twice its value ([`flush`]).
//!
//! Tables:
//!
//! * GKL builds `ph2pr` and the match-to-match table at load time with the host's
//!   `pow`/`powf`/`log10`/`log1p`. `data/*.bin` holds them as glibc 2.35 computes them. Only the
//!   8256 match-to-match entries that qualities masked to 7 bits can reach are kept.
//! * Bases map A, C, T, G, N to 0 to 4, and **every other byte to A**. N on either side matches.
//! * Qualities are masked to 7 bits.
//!
//! Caveat, glibc: the tables and both logs are glibc 2.35's (the FMA ifunc variants of
//! `log`/`logf`). A host with another glibc, or one without FMA, can give GATK other bits. On
//! glibc 2.43 `log10` is unchanged but `log10f` differs (2.41 made it correctly rounded), so
//! there GATK's f32-path likelihoods can come out an ULP or so apart; `tools/gkl-pairhmm/logchk.c`
//! tells a host's glibc apart from 2.35's.

mod glibc;
#[doc(hidden)]
pub use glibc::{log10 as glibc_log10, log10f as glibc_log10f};

use crate::pair_hmm::HmmRead;
use std::ops::{Add, Div, Mul, Sub};
use std::sync::LazyLock;

/// Which GKL x86 kernel to reproduce.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Variant {
    /// `compute_full_prob_avx{s,d}`: no fused multiply-add.
    Avx2,
    /// `compute_full_prob_avx512{s,d}`: four fused multiply-adds per cell.
    Avx512,
}

/// GATK's native PairHMM as `--pair-hmm-implementation AVX_LOGLESS_CACHING(_OMP)` loads it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Native {
    pub variant: Variant,
    /// `--native-pair-hmm-use-double-precision`: every pair in f64.
    pub use_double: bool,
}

/// What [`variant`] returns when `GATK_RS_GKL_PAIRHMM` is unset (decided by the user).
pub const DEFAULT_VARIANT: Variant = Variant::Avx512;

/// The variant `GATK_RS_GKL_PAIRHMM` names (`avx2` or `avx512`), else [`DEFAULT_VARIANT`].
///
/// # Panics
///
/// On any other value: a misspelt variant would silently give the other host's bits.
pub fn variant() -> Variant {
    static VARIANT: LazyLock<Variant> =
        LazyLock::new(
            || match std::env::var("GATK_RS_GKL_PAIRHMM").ok().as_deref() {
                None | Some("") => DEFAULT_VARIANT,
                Some("avx2") => Variant::Avx2,
                Some("avx512") => Variant::Avx512,
                Some(other) => panic!("GATK_RS_GKL_PAIRHMM={other}: expected avx2 or avx512"),
            },
        );
    *VARIANT
}

/// The arithmetic the kernel needs, for f32 and f64.
trait Real:
    Copy
    + PartialOrd
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
{
    const ZERO: Self;
    const ONE: Self;
    const THREE: Self;
    const TWO: Self;
    const HALF: Self;
    /// `2 · MIN_POSITIVE`, what [`flush`] compares the doubled matrix with.
    const FLUSH: Self;
    /// What [`ftz`] scales by: a power of two that lifts products near `MIN_POSITIVE` well clear
    /// of the subnormals; `MIN_SCALED` and `TINY_SCALED` are `MIN_POSITIVE · SCALE` and
    /// `MIN_POSITIVE · SCALE · 2^-(p+1)`, `p` the significand's bits.
    const SCALE: Self;
    const MIN_SCALED: Self;
    const TINY_SCALED: Self;
    /// x86's default NaN, the "real indefinite": the sign set, unlike arm64's.
    const INDEFINITE: Self;
    fn finite(self) -> bool;
    fn fused(self, b: Self, c: Self) -> Self;
    fn from_len(n: usize) -> Self;
}

macro_rules! real {
    ($t:ty, $scale:expr, $min_scaled:expr, $tiny_scaled:expr) => {
        impl Real for $t {
            const ZERO: Self = 0.0;
            const ONE: Self = 1.0;
            const THREE: Self = 3.0;
            const TWO: Self = 2.0;
            const HALF: Self = 0.5;
            const FLUSH: Self = <$t>::MIN_POSITIVE * 2.0;
            const SCALE: Self = <$t>::from_bits($scale);
            const MIN_SCALED: Self = <$t>::from_bits($min_scaled);
            const TINY_SCALED: Self = <$t>::from_bits($tiny_scaled);
            const INDEFINITE: Self = -<$t>::NAN;
            #[inline(always)]
            fn finite(self) -> bool {
                self.is_finite()
            }
            #[inline(always)]
            fn fused(self, b: Self, c: Self) -> Self {
                self.mul_add(b, c)
            }
            #[inline(always)]
            fn from_len(n: usize) -> Self {
                n as i32 as $t
            }
        }
    };
}
// 2^100, 2^-26, 2^-51; and 2^600, 2^-422, 2^-476.
real!(f32, 0x7180_0000, 0x3280_0000, 0x2600_0000);
real!(
    f64,
    0x6570_0000_0000_0000,
    0x2590_0000_0000_0000,
    0x2230_0000_0000_0000
);

/// x86 FTZ on `v`, a rounded `a·b + c` of the doubled matrix; every operand is 0 or at least
/// [`Real::FLUSH`].
///
/// x86 flushes a result that, rounded with an unbounded exponent, is under `MIN_POSITIVE`
/// (tininess after rounding). With `c` nonzero the result is not tiny. With `c` zero, `v` is
/// `2·a·b` rounded, and wherever x86's answer is in doubt, near `MIN_POSITIVE`, `2·a·b` is normal:
/// its rounding is the unbounded one, doubled. So `v < 2·MIN_POSITIVE` is x86's test exactly, and
/// a kept `v` is twice x86's value. (At the matrix's own scale, a product that rounds to
/// `MIN_POSITIVE` under gradual underflow may be either side.) Doubling can overflow where GKL
/// does not, when low gap qualities let a cell pass 2^127 (2^1023); every such pair ends
/// non-finite and is redone at GKL's own scale ([`exact_pair`]).
#[inline(always)]
fn flush<T: Real>(v: T) -> T {
    if v < T::FLUSH {
        T::ZERO
    } else {
        v
    }
}

/// x86 FTZ on `v`, the rounded `a·b + c` at GKL's own scale; every operand is 0 or a
/// non-negative normal, and `bs` is `b · SCALE`. Only for [`exact_pair`]: [`flush`] is free.
///
/// With `c` normal the result is not tiny, so it takes `c == 0` and
/// `a·b < MIN_POSITIVE · (1 - 2^-(p+1))`. Scaled, `a·bs - MIN_SCALED` is exact wherever it is
/// near `-TINY_SCALED`, and its rounding keeps its side of that threshold everywhere else, so the
/// fused difference decides it exactly; it is a test of `v`, not GKL's arithmetic.
#[inline(always)]
fn ftz<T: Real>(v: T, a: T, bs: T, c: T) -> T {
    let tiny = (c == T::ZERO) & (a.fused(bs, T::ZERO - T::MIN_SCALED) < T::ZERO - T::TINY_SCALED);
    if tiny {
        T::ZERO
    } else {
        v
    }
}

struct Tables<T> {
    ph2pr: [T; 128],
    m2m: Vec<T>,
    initial: T,
}

fn floats<const W: usize, T>(bytes: &[u8], from: fn([u8; W]) -> T) -> Vec<T> {
    bytes.as_chunks::<W>().0.iter().map(|c| from(*c)).collect()
}

static F32: LazyLock<Tables<f32>> = LazyLock::new(|| Tables {
    ph2pr: floats(include_bytes!("data/ph2pr_f32.bin"), f32::from_le_bytes)
        .try_into()
        .unwrap(),
    m2m: floats(include_bytes!("data/m2m_f32.bin"), f32::from_le_bytes),
    initial: f32::from_bits(0x7b80_0000),
});
static F64: LazyLock<Tables<f64>> = LazyLock::new(|| Tables {
    ph2pr: floats(include_bytes!("data/ph2pr_f64.bin"), f64::from_le_bytes)
        .try_into()
        .unwrap(),
    m2m: floats(include_bytes!("data/m2m_f64.bin"), f64::from_le_bytes),
    initial: f64::from_bits(0x7fb0_0000_0000_0000),
});
/// `ContextBase<float>::LOG10_INITIAL_CONSTANT`: 36.1236f, not 120·log10(2).
const LOG10_INITIAL_F32: f32 = f32::from_bits(0x4210_7e91);
/// `ContextBase<double>::LOG10_INITIAL_CONSTANT`.
const LOG10_INITIAL_F64: f64 = f64::from_bits(0x4073_30cf_3d4e_da85);
/// `MIN_ACCEPTED`: an f32 result under it is recomputed in f64.
const MIN_ACCEPTED: f32 = f32::from_bits(0x10fd_87b6);

/// `ConvertChar`: A C T G N, everything else A.
fn code(base: u8) -> u8 {
    match base {
        b'C' => 1,
        b'T' => 2,
        b'G' => 3,
        b'N' => 4,
        _ => 0,
    }
}

/// One read row's transitions and its distm for each of the five haplotype codes.
#[derive(Clone, Copy)]
struct Row<T, const N: usize> {
    mm: [T; N],
    gapm: [T; N],
    mx: [T; N],
    xx: [T; N],
    my: [T; N],
    yy: [T; N],
    dist: [[T; N]; 5],
}

#[derive(Clone, Copy)]
struct Cell<T, const N: usize> {
    m: [T; N],
    x: [T; N],
    y: [T; N],
}

impl<T: Real, const N: usize> Row<T, N> {
    /// Every factor times [`Real::SCALE`], for [`ftz`].
    fn scaled(&self) -> Self {
        let s = |v: [T; N]| v.map(|x| x * T::SCALE);
        Row {
            mm: s(self.mm),
            gapm: s(self.gapm),
            mx: s(self.mx),
            xx: s(self.xx),
            my: s(self.my),
            yy: s(self.yy),
            dist: self.dist.map(s),
        }
    }
}

fn rows<T: Real, const N: usize>(tables: &Tables<T>, reads: &[&HmmRead<'_>]) -> Vec<Row<T, N>> {
    let height = reads.iter().map(|r| r.bases.len()).max().unwrap_or(0);
    let zero = [T::ZERO; N];
    let mut out = vec![
        Row {
            mm: zero,
            gapm: zero,
            mx: zero,
            xx: zero,
            my: zero,
            yy: zero,
            dist: [zero; 5],
        };
        height
    ];
    for (lane, read) in reads.iter().enumerate() {
        for (k, row) in out.iter_mut().enumerate().take(read.bases.len()) {
            let i = (read.insertion_quals[k] & 127) as usize;
            let d = (read.deletion_quals[k] & 127) as usize;
            let c = (read.gap_continuation[k] & 127) as usize;
            let (hi, lo) = (i.max(d), i.min(d));
            row.mm[lane] = tables.m2m[hi * (hi + 1) / 2 + lo];
            row.gapm[lane] = T::ONE - tables.ph2pr[c];
            row.mx[lane] = tables.ph2pr[i];
            row.xx[lane] = tables.ph2pr[c];
            row.my[lane] = tables.ph2pr[d];
            row.yy[lane] = tables.ph2pr[c];
            let distm = tables.ph2pr[(read.quals[k] & 127) as usize];
            let read_code = code(read.bases[k]);
            for (h, dist) in row.dist.iter_mut().enumerate() {
                let matches = read_code == 4 || h == 4 || read_code as usize == h;
                dist[lane] = if matches {
                    T::ONE - distm
                } else {
                    distm / T::THREE
                };
            }
        }
    }
    out
}

/// The order the haplotypes are swept in, and what each one reuses.
///
/// A cell at column `j` depends on the haplotype's first `j` bytes and, through the initial
/// condition, its length, so two haplotypes of one length that share their first `c` bytes have
/// the same cells in columns `0..=c`, bit for bit. Sorted by length and bytes, each haplotype
/// resumes at column `start` (its common prefix with the one before it, or 0) from the snapshot
/// of that column the closest earlier haplotype computing it took. The Java kernel does the same.
struct Plan {
    order: Vec<usize>,
    /// Per position in `order`.
    start: Vec<usize>,
    /// Per position in `order`, the later positions whose snapshot it takes, by column.
    saves: Vec<Vec<usize>>,
    /// Each haplotype's bases as GKL's codes.
    codes: Vec<Vec<u8>>,
}

impl Plan {
    fn new(haplotypes: &[&[u8]]) -> Plan {
        let mut order: Vec<usize> = (0..haplotypes.len()).collect();
        order.sort_by_key(|&a| (haplotypes[a].len(), haplotypes[a]));
        let mut start = vec![0usize; order.len()];
        for k in 1..order.len() {
            let (before, here) = (haplotypes[order[k - 1]], haplotypes[order[k]]);
            if before.len() == here.len() {
                start[k] = before.iter().zip(here).take_while(|(x, y)| x == y).count();
            }
        }
        // The closest earlier position starting at or before this one's start computed (or was
        // given) that column, and every position in between starts later, so shares it.
        let mut saves = vec![Vec::new(); order.len()];
        for k in 1..order.len() {
            if start[k] > 0 {
                let source = (0..k)
                    .rev()
                    .find(|&l| start[l] <= start[k])
                    .expect("position 0 starts at 0");
                saves[source].push(k);
            }
        }
        for later in &mut saves {
            later.sort_by_key(|&k| start[k]);
        }
        let codes = haplotypes
            .iter()
            .map(|h| h.iter().map(|&b| code(b)).collect())
            .collect();
        Plan {
            order,
            start,
            saves,
            codes,
        }
    }
}

/// A haplotype's cells at one column, every row, and each lane's last-row sums of M and X up to
/// it: what a later haplotype sharing the prefix up to that column resumes from.
struct Snapshot<T, const N: usize> {
    cells: Vec<Cell<T, N>>,
    sum_m: [T; N],
    sum_x: [T; N],
}

/// One row's cells right of `cur[0]`, from the row above. Each lane does its own pair's
/// operations in GKL's order, so lanes never mix and the vector width cannot move a bit. `FUSED`
/// picks the AVX-512 build. Every cell is twice GKL's ([`flush`]); with `EXACT` it is GKL's,
/// flushed by [`ftz`], `scaled` being `row.scaled()` (else unused).
#[inline(always)]
fn row_cells<T: Real, const N: usize, const FUSED: bool, const EXACT: bool>(
    row: &Row<T, N>,
    scaled: &Row<T, N>,
    hap: &[u8],
    prev: &[Cell<T, N>],
    cur: &mut [Cell<T, N>],
) {
    let zero = [T::ZERO; N];
    // The left and diagonal cells are carried in registers, off the store-to-load path.
    let (mut diag, mut left) = (prev[0], cur[0]);
    for ((slot, &up), &code) in cur[1..].iter_mut().zip(&prev[1..]).zip(hap) {
        let (dist, dist_s) = (&row.dist[code as usize], &scaled.dist[code as usize]);
        let mut cell = Cell {
            m: zero,
            x: zero,
            y: zero,
        };
        // One index across every lane array keeps the body a plain lane-wise loop.
        #[allow(clippy::needless_range_loop)]
        for l in 0..N {
            // `a·b + c`, rounded once or twice, then flushed as x86 would.
            let x86 = |v: T, a: T, bs: T, c: T| if EXACT { ftz(v, a, bs, c) } else { flush(v) };
            let fused = |a: T, b: T, bs: T, c: T| x86(a.fused(b, c), a, bs, c);
            let mul = |a: T, b: T, bs: T| x86(a * b, a, bs, T::ZERO);
            let s = scaled;
            if FUSED {
                let t = mul(diag.m[l], row.mm[l], s.mm[l]);
                let t = fused(diag.x[l], row.gapm[l], s.gapm[l], t);
                let t = fused(diag.y[l], row.gapm[l], s.gapm[l], t);
                cell.m[l] = mul(t, dist[l], dist_s[l]);
                let t = mul(up.m[l], row.mx[l], s.mx[l]);
                cell.x[l] = fused(up.x[l], row.xx[l], s.xx[l], t);
                let t = mul(left.m[l], row.my[l], s.my[l]);
                cell.y[l] = fused(left.y[l], row.yy[l], s.yy[l], t);
            } else {
                let t = mul(diag.m[l], row.mm[l], s.mm[l]) + mul(diag.x[l], row.gapm[l], s.gapm[l]);
                let t = t + mul(diag.y[l], row.gapm[l], s.gapm[l]);
                cell.m[l] = mul(t, dist[l], dist_s[l]);
                cell.x[l] = mul(up.m[l], row.mx[l], s.mx[l]) + mul(up.x[l], row.xx[l], s.xx[l]);
                cell.y[l] = mul(left.m[l], row.my[l], s.my[l]) + mul(left.y[l], row.yy[l], s.yy[l]);
            }
        }
        *slot = cell;
        (diag, left) = (up, cell);
    }
}

/// `compute_full_prob` for up to `N` reads (one per lane) against every haplotype of `plan`, into
/// `out[a * reads.len() + lane]`. The rows are built once; each haplotype resumes from its shared
/// prefix ([`Plan`]), and its last-row sums are GKL's left folds, split at the snapshot.
#[inline(always)]
fn full_prob<T: Real, const N: usize, const FUSED: bool>(
    tables: &Tables<T>,
    plan: &Plan,
    reads: &[&HmmRead<'_>],
    out: &mut [T],
) {
    let rows = rows::<T, N>(tables, reads);
    let zero = [T::ZERO; N];
    let empty = Cell {
        m: zero,
        x: zero,
        y: zero,
    };
    let snapshot = |cells: usize| Snapshot {
        cells: vec![empty; cells],
        sum_m: zero,
        sum_x: zero,
    };
    // Only a position that resumes needs one.
    let mut snapshots: Vec<Snapshot<T, N>> = plan
        .start
        .iter()
        .map(|&start| snapshot(if start > 0 { rows.len() + 1 } else { 0 }))
        .collect();
    let widest = plan.codes.iter().map(Vec::len).max().unwrap_or(0) + 1;
    let (mut prev_cells, mut cur_cells) = (vec![empty; widest], vec![empty; widest]);
    for (k, &a) in plan.order.iter().enumerate() {
        let hap = &plan.codes[a][..];
        let width = hap.len();
        let (start, saves) = (plan.start[k], &plan.saves[k]);
        let restore = std::mem::replace(&mut snapshots[k], snapshot(0));
        // A later haplotype resuming at this one's own start takes the snapshot this one was given.
        for &later in saves {
            if plan.start[later] == start {
                let to = &mut snapshots[later];
                to.cells.copy_from_slice(&restore.cells);
                (to.sum_m, to.sum_x) = (restore.sum_m, restore.sum_x);
            }
        }
        let initial_y = tables.initial / T::from_len(width) * T::TWO;
        let (mut prev, mut cur) = (&mut prev_cells[..=width], &mut cur_cells[..=width]);
        prev.fill(Cell {
            y: [initial_y; N],
            ..empty
        });
        for (i, row) in rows.iter().enumerate() {
            cur[start] = if start == 0 {
                empty
            } else {
                restore.cells[i + 1]
            };
            row_cells::<T, N, FUSED, false>(
                row,
                row,
                &hap[start..],
                &prev[start..],
                &mut cur[start..],
            );
            for &later in saves {
                let column = plan.start[later];
                if column > start {
                    snapshots[later].cells[i + 1] = cur[column];
                }
            }
            for (lane, read) in reads.iter().enumerate() {
                if read.bases.len() != i + 1 {
                    continue;
                }
                let (mut sum_m, mut sum_x) = if start == 0 {
                    (T::ZERO, T::ZERO)
                } else {
                    (restore.sum_m[lane], restore.sum_x[lane])
                };
                let mut next = start + 1;
                let mut add = |cells: &[Cell<T, N>]| {
                    for cell in cells {
                        sum_m = sum_m + cell.m[lane];
                        sum_x = sum_x + cell.x[lane];
                    }
                    (sum_m, sum_x)
                };
                for &later in saves {
                    let column = plan.start[later];
                    if column > start {
                        let to = &mut snapshots[later];
                        (to.sum_m[lane], to.sum_x[lane]) = add(&cur[next..=column]);
                        next = column + 1;
                    }
                }
                let (sum_m, sum_x) = add(&cur[next..]);
                // Halving the doubled sum is exact: it is 0 or at least `2·MIN_POSITIVE`.
                let value = (sum_m + sum_x) * T::HALF;
                out[a * reads.len() + lane] = if value.finite() {
                    value
                } else {
                    exact_pair::<T, FUSED>(tables, hap, read)
                };
            }
            std::mem::swap(&mut prev, &mut cur);
        }
        snapshots[k] = restore;
    }
}

/// One pair at GKL's own scale, every product flushed by [`ftz`]: the answer for a pair whose
/// doubled matrix ended non-finite. Its operations are GKL's, so this is GKL's answer, finite or not.
#[cold]
#[inline(never)]
fn exact_pair<T: Real, const FUSED: bool>(tables: &Tables<T>, hap: &[u8], read: &HmmRead<'_>) -> T {
    let rows = rows::<T, 1>(tables, &[read]);
    let zero = Cell {
        m: [T::ZERO],
        x: [T::ZERO],
        y: [T::ZERO],
    };
    let initial_y = tables.initial / T::from_len(hap.len());
    let mut prev = vec![
        Cell {
            y: [initial_y],
            ..zero
        };
        hap.len() + 1
    ];
    let mut cur = vec![zero; hap.len() + 1];
    for row in &rows {
        cur[0] = zero;
        row_cells::<T, 1, FUSED, true>(row, &row.scaled(), hap, &prev, &mut cur);
        std::mem::swap(&mut prev, &mut cur);
    }
    let (mut sum_m, mut sum_x) = (T::ZERO, T::ZERO);
    for cell in &prev[1..] {
        sum_m = sum_m + cell.m[0];
        sum_x = sum_x + cell.x[0];
    }
    let value = sum_m + sum_x;
    // A NaN here was made by `0·inf`, which x86 answers with its indefinite; every later
    // operation passes that one on.
    if value >= T::ZERO {
        value
    } else {
        T::INDEFINITE
    }
}

/// Reads per pass: 16 f32 lanes are four NEON, two AVX2 or one AVX-512 register (f64 twice that).
/// More spill on NEON; fewer leave the Y recurrence's latency exposed.
const LANES: usize = 16;

// Inlined so the x86 wrapper's target features reach the lane loop.
#[inline(always)]
fn pass<T: Real, const FUSED: bool>(
    tables: &Tables<T>,
    plan: &Plan,
    reads: &[&HmmRead<'_>],
    out: &mut [T],
) {
    // Longest first, so a pass's lanes are about as long as each other and few rows are padding.
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&r| std::cmp::Reverse(reads[r].bases.len()));
    let sorted: Vec<&HmmRead<'_>> = order.iter().map(|&r| reads[r]).collect();
    // Full passes, then the rest four lanes at a time: the f64 fallback is often one read.
    let full = reads.len() / LANES * LANES;
    let haplotypes = plan.codes.len();
    let mut values = Vec::new();
    for (first, group) in (0..full)
        .step_by(LANES)
        .map(|r| (r, &sorted[r..r + LANES]))
        .chain(
            (full..reads.len())
                .step_by(4)
                .map(|r| (r, &sorted[r..reads.len().min(r + 4)])),
        )
    {
        values.clear();
        values.resize(haplotypes * group.len(), T::ZERO);
        if group.len() == LANES {
            full_prob::<T, LANES, FUSED>(tables, plan, group, &mut values);
        } else {
            full_prob::<T, 4, FUSED>(tables, plan, group, &mut values);
        }
        for (a, values) in values.chunks(group.len()).enumerate() {
            for (lane, &value) in values.iter().enumerate() {
                out[a * reads.len() + order[first + lane]] = value;
            }
        }
    }
}

/// The widest x86 body `dispatch` may take: 2 AVX-512F, 1 AVX2+FMA, 0 the baseline. Set by
/// `GATK_RS_GKL_PAIRHMM_ISA` (`avx512f`, `avx2`, `baseline`; unset is `avx512f`) so a test can
/// hold each body to GKL on one host. It caps the instruction set, never the [`Variant`].
///
/// # Panics
///
/// On any other value.
#[cfg(target_arch = "x86_64")]
fn widest_isa() -> u8 {
    static WIDEST: LazyLock<u8> =
        LazyLock::new(
            || match std::env::var("GATK_RS_GKL_PAIRHMM_ISA").ok().as_deref() {
                None | Some("") | Some("avx512f") => 2,
                Some("avx2") => 1,
                Some("baseline") => 0,
                Some(other) => {
                    panic!("GATK_RS_GKL_PAIRHMM_ISA={other}: expected avx512f, avx2 or baseline")
                }
            },
        );
    *WIDEST
}

/// [`pass`] in the widest instruction set the host has (AVX-512F, AVX2+FMA, else the baseline),
/// the same source in each. The instruction set is not the [`Variant`]: either runs in any.
fn dispatch<T: Real>(
    variant: Variant,
    tables: &Tables<T>,
    plan: &Plan,
    reads: &[&HmmRead<'_>],
    out: &mut [T],
) {
    #[cfg(target_arch = "x86_64")]
    {
        #[target_feature(enable = "avx2,fma")]
        unsafe fn avx2<T: Real, const FUSED: bool>(
            t: &Tables<T>,
            h: &Plan,
            r: &[&HmmRead<'_>],
            o: &mut [T],
        ) {
            pass::<T, FUSED>(t, h, r, o)
        }
        // avx512f implies avx2 and the fused multiply-add: sixteen f32 lanes in one register.
        #[target_feature(enable = "avx512f")]
        unsafe fn avx512<T: Real, const FUSED: bool>(
            t: &Tables<T>,
            h: &Plan,
            r: &[&HmmRead<'_>],
            o: &mut [T],
        ) {
            pass::<T, FUSED>(t, h, r, o)
        }
        let widest = widest_isa();
        if widest >= 2 && std::arch::is_x86_feature_detected!("avx512f") {
            // SAFETY: the feature was detected on this host.
            return unsafe {
                match variant {
                    Variant::Avx2 => avx512::<T, false>(tables, plan, reads, out),
                    Variant::Avx512 => avx512::<T, true>(tables, plan, reads, out),
                }
            };
        }
        if widest >= 1
            && std::arch::is_x86_feature_detected!("avx2")
            && std::arch::is_x86_feature_detected!("fma")
        {
            // SAFETY: both features were detected on this host.
            return unsafe {
                match variant {
                    Variant::Avx2 => avx2::<T, false>(tables, plan, reads, out),
                    Variant::Avx512 => avx2::<T, true>(tables, plan, reads, out),
                }
            };
        }
    }
    match variant {
        Variant::Avx2 => pass::<T, false>(tables, plan, reads, out),
        Variant::Avx512 => pass::<T, true>(tables, plan, reads, out),
    }
}

/// GKL's `computeLikelihoodsNative` for every read against one haplotype, into `out` in read
/// order. `use_double` is `--native-pair-hmm-use-double-precision`.
pub fn reads_likelihoods_given_haplotype_log10(
    variant: Variant,
    use_double: bool,
    haplotype: &[u8],
    reads: &[HmmRead<'_>],
    out: &mut [f64],
) {
    reads_likelihoods_given_haplotypes_log10(variant, use_double, &[haplotype], reads, out);
}

/// [`reads_likelihoods_given_haplotype_log10`] for every haplotype, into
/// `out[a * reads.len() + r]`, the same bits, haplotypes sharing a prefix sharing its cells.
///
/// # Panics
///
/// Unless `out` holds one answer per read and haplotype.
pub fn reads_likelihoods_given_haplotypes_log10(
    variant: Variant,
    use_double: bool,
    haplotypes: &[&[u8]],
    reads: &[HmmRead<'_>],
    out: &mut [f64],
) {
    assert_eq!(
        out.len(),
        haplotypes.len() * reads.len(),
        "one answer per read and haplotype"
    );
    let all: Vec<&HmmRead<'_>> = reads.iter().collect();
    if use_double {
        let mut double = vec![0.0f64; out.len()];
        dispatch(variant, &F64, &Plan::new(haplotypes), &all, &mut double);
        for (o, value) in out.iter_mut().zip(double) {
            *o = log10_or_minus_infinity(value) - LOG10_INITIAL_F64;
        }
        return;
    }
    let mut single = vec![0.0f32; out.len()];
    dispatch(variant, &F32, &Plan::new(haplotypes), &all, &mut single);
    // The f64 fallback, per haplotype: what GKL does pair by pair.
    for ((haplotype, single), out) in haplotypes
        .iter()
        .zip(single.chunks(reads.len().max(1)))
        .zip(out.chunks_mut(reads.len().max(1)))
    {
        let fallback: Vec<usize> = (0..reads.len())
            .filter(|&r| single[r] < MIN_ACCEPTED)
            .collect();
        let again: Vec<&HmmRead<'_>> = fallback.iter().map(|&r| &reads[r]).collect();
        let mut double = vec![0.0f64; fallback.len()];
        if !again.is_empty() {
            dispatch(variant, &F64, &Plan::new(&[haplotype]), &again, &mut double);
        }
        for (r, value) in single.iter().enumerate() {
            // GKL keeps any result that is not under the threshold, NaN included.
            if value.is_nan() || *value >= MIN_ACCEPTED {
                out[r] = (glibc::log10f(*value) - LOG10_INITIAL_F32) as f64;
            }
        }
        for (&r, value) in fallback.iter().zip(&double) {
            out[r] = log10_or_minus_infinity(*value) - LOG10_INITIAL_F64;
        }
    }
}

/// The raw `compute_full_prob` answers for one pair, f32 then f64, before any log: what the
/// oracle harness prints beside each likelihood. `scalar` runs one lane in the baseline
/// instruction set, the reference every vector body is held to.
#[doc(hidden)]
pub fn full_prob_pair(
    variant: Variant,
    scalar: bool,
    haplotype: &[u8],
    read: &HmmRead<'_>,
) -> (f32, f64) {
    let (mut single, mut double) = ([0.0f32], [0.0f64]);
    let reads = [read];
    let plan = Plan::new(&[haplotype]);
    match (scalar, variant) {
        (true, Variant::Avx2) => {
            full_prob::<f32, 1, false>(&F32, &plan, &reads, &mut single);
            full_prob::<f64, 1, false>(&F64, &plan, &reads, &mut double);
        }
        (true, Variant::Avx512) => {
            full_prob::<f32, 1, true>(&F32, &plan, &reads, &mut single);
            full_prob::<f64, 1, true>(&F64, &plan, &reads, &mut double);
        }
        (false, _) => {
            dispatch(variant, &F32, &plan, &reads, &mut single);
            dispatch(variant, &F64, &plan, &reads, &mut double);
        }
    }
    (single[0], double[0])
}

/// What the CUDA backend's GKL kernels (`gpu/kernels_gkl.cu`) take and give, from this module's
/// own tables and with its own finishing, so the device answers are this kernel's bits.
#[cfg(all(feature = "gpu", target_os = "linux"))]
pub(crate) mod device {
    use super::*;

    /// Per read row, eleven factors in `T`: mm, gapm, mx, xx, my, yy, then distm for the haplotype
    /// codes A C T G N; the rows of every read in turn.
    fn flat<T: Real>(tables: &Tables<T>, reads: &[HmmRead<'_>]) -> Vec<T> {
        let mut out = Vec::new();
        for read in reads {
            for row in rows::<T, 1>(tables, &[read]) {
                out.extend([
                    row.mm[0],
                    row.gapm[0],
                    row.mx[0],
                    row.xx[0],
                    row.my[0],
                    row.yy[0],
                ]);
                out.extend(row.dist.iter().map(|d| d[0]));
            }
        }
        out
    }
    pub(crate) fn rows_f32(reads: &[HmmRead<'_>]) -> Vec<f32> {
        flat(&F32, reads)
    }
    pub(crate) fn rows_f64(reads: &[HmmRead<'_>]) -> Vec<f64> {
        flat(&F64, reads)
    }
    /// Row 0's Y of the doubled matrix, `initial / len · 2`, as [`full_prob`] computes it.
    pub(crate) fn initial_f32(len: usize) -> f32 {
        F32.initial / f32::from_len(len) * 2.0
    }
    pub(crate) fn initial_f64(len: usize) -> f64 {
        F64.initial / f64::from_len(len) * 2.0
    }
    pub(crate) fn codes(haplotype: &[u8]) -> Vec<u8> {
        haplotype.iter().map(|&b| code(b)).collect()
    }

    fn exact<T: Real>(
        variant: Variant,
        tables: &Tables<T>,
        haplotype: &[u8],
        read: &HmmRead<'_>,
    ) -> T {
        let codes = codes(haplotype);
        match variant {
            Variant::Avx2 => exact_pair::<T, false>(tables, &codes, read),
            Variant::Avx512 => exact_pair::<T, true>(tables, &codes, read),
        }
    }

    /// [`reads_likelihoods_given_haplotypes_log10`]'s answers from the device's raw ones:
    /// `first` holds every pair `a * reads.len() + r` in f32 (f64 with `use_double`), and `redo`
    /// computes the listed pairs in f64 on the device. A non-finite doubled matrix is redone here
    /// at GKL's own scale, as [`full_prob`] does; the logs are the same glibc ones.
    pub(crate) fn finish(
        variant: Variant,
        use_double: bool,
        haplotypes: &[&[u8]],
        reads: &[HmmRead<'_>],
        first: Result<Vec<f32>, Vec<f64>>,
        redo: impl FnOnce(&[(usize, usize)]) -> Option<Vec<f64>>,
    ) -> Option<Vec<f64>> {
        let n = reads.len();
        let pair = |k: usize| (k / n.max(1), k % n.max(1));
        let double_or_exact = |k: usize, v: f64| {
            let (a, r) = pair(k);
            let v = if v.finite() {
                v
            } else {
                exact(variant, &F64, haplotypes[a], &reads[r])
            };
            log10_or_minus_infinity(v) - LOG10_INITIAL_F64
        };
        let single = match first {
            Err(double) => {
                debug_assert!(use_double);
                return Some(
                    double
                        .into_iter()
                        .enumerate()
                        .map(|(k, v)| double_or_exact(k, v))
                        .collect(),
                );
            }
            Ok(single) => single,
        };
        let single: Vec<f32> = single
            .into_iter()
            .enumerate()
            .map(|(k, v)| {
                let (a, r) = pair(k);
                if v.finite() {
                    v
                } else {
                    exact(variant, &F32, haplotypes[a], &reads[r])
                }
            })
            .collect();
        let fallback: Vec<usize> = (0..single.len())
            .filter(|&k| single[k] < MIN_ACCEPTED)
            .collect();
        let double = if fallback.is_empty() {
            Vec::new()
        } else {
            redo(&fallback.iter().map(|&k| pair(k)).collect::<Vec<_>>())?
        };
        let mut out: Vec<f64> = single
            .iter()
            .map(|&v| (glibc::log10f(v) - LOG10_INITIAL_F32) as f64)
            .collect();
        for (&k, &v) in fallback.iter().zip(&double) {
            out[k] = double_or_exact(k, v);
        }
        Some(out)
    }
}

/// glibc's `log10`, with its answers for zero (an f64 result flushed away entirely) and NaN.
fn log10_or_minus_infinity(value: f64) -> f64 {
    if value.is_nan() {
        value
    } else if value > 0.0 {
        glibc::log10(value)
    } else {
        f64::NEG_INFINITY
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 2^e, exactly, for a normal exponent.
    fn pow2(e: i32) -> f64 {
        f64::from_bits(((1023 + e) as u64) << 52)
    }

    /// `a·b` with x86 FTZ, as the kernel computes it: doubled, flushed, halved.
    fn product<T: Real>(a: T, b: T) -> T {
        flush(a * (b * T::TWO)) * T::HALF
    }

    /// Products half an ULP either side of `MIN_POSITIVE`'s rounding boundary, the cases
    /// `tools/gkl-pairhmm/ftzchk.c` runs under x86 FTZ: the first is flushed, the second rounds up
    /// to `MIN_POSITIVE` and is kept. A plain `a·b < MIN_POSITIVE` keeps both.
    #[test]
    fn flush_matches_x86_at_the_boundary() {
        let f = |a: f64, b: f64| product((a * pow2(-24)) as f32, (b * pow2(-23 - 126)) as f32);
        assert_eq!(f(13_777_217.0, 10_215_233.0).to_bits(), 0);
        assert_eq!(f(13_777_216.0, 10_215_234.0), f32::MIN_POSITIVE);
        let d = |a: u64, b: u64| product(a as f64 * pow2(-53), b as f64 * pow2(-52) * pow2(-1022));
        assert_eq!(d(9_007_199_254_740_991, 4_503_599_627_370_496).to_bits(), 0);
        assert_eq!(
            d(9_007_199_244_740_992, 4_503_599_632_370_496),
            f64::MIN_POSITIVE
        );
        // Both round to MIN_POSITIVE at the matrix's own scale, under gradual underflow.
        let plain = |a: f64, b: f64| ((a * pow2(-24)) as f32) * ((b * pow2(-23 - 126)) as f32);
        assert_eq!(plain(13_777_217.0, 10_215_233.0), f32::MIN_POSITIVE);
        assert_eq!(plain(13_777_216.0, 10_215_234.0), f32::MIN_POSITIVE);
        // Clear of the boundary, a nonzero addend, and the largest cell doubled.
        assert_eq!(product(0.5f32, f32::MIN_POSITIVE), 0.0);
        assert_eq!(product(1.0f32, f32::MIN_POSITIVE), f32::MIN_POSITIVE);
        assert_eq!(
            flush((pow2(-30) as f32).fused(f32::FLUSH, f32::FLUSH)) * 0.5,
            f32::MIN_POSITIVE
        );
        assert_eq!(
            product(f32::from_bits(0x7b80_0000), 1.0),
            f32::from_bits(0x7b80_0000)
        );
        assert_eq!(
            product(f64::from_bits(0x7fb0_0000_0000_0000), 1.0).to_bits(),
            0x7fb0_0000_0000_0000
        );
    }

    /// A resume from a position that is not the one before, a duplicate, and a shorter haplotype
    /// that shares nothing; the answers are the one-haplotype ones.
    #[test]
    fn haplotypes_resume_from_their_shared_prefix() {
        let haplotypes: [&[u8]; 5] = [b"ACGTTA", b"ACGATA", b"ACTTTA", b"ACGTTA", b"AC"];
        let plan = Plan::new(&haplotypes);
        assert_eq!(plan.order, [4, 1, 0, 3, 2]);
        assert_eq!(plan.start, [0, 0, 3, 6, 2]);
        assert_eq!(plan.saves, [vec![], vec![4, 2], vec![3], vec![], vec![]]);
        let q = [30u8, 20, 40, 35, 25, 30];
        let read = |bases: &'static [u8]| HmmRead {
            bases,
            quals: &q[..bases.len()],
            insertion_quals: &[45; 6][..bases.len()],
            deletion_quals: &[45; 6][..bases.len()],
            gap_continuation: &[10; 6][..bases.len()],
        };
        let reads = [read(b"ACGTT"), read(b"CTTTA"), read(b"GAT")];
        for variant in [Variant::Avx2, Variant::Avx512] {
            let mut all = vec![0.0; haplotypes.len() * reads.len()];
            reads_likelihoods_given_haplotypes_log10(variant, false, &haplotypes, &reads, &mut all);
            for (h, shared) in haplotypes.iter().zip(all.chunks(reads.len())) {
                let mut one = vec![0.0; reads.len()];
                reads_likelihoods_given_haplotype_log10(variant, false, h, &reads, &mut one);
                assert_eq!(shared, one);
            }
        }
    }
}
