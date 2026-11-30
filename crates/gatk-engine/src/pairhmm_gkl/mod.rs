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
//!   rounds up to it is kept, one just below that is flushed ([`ftz`]).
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
    /// What [`ftz`] scales by: a power of two that lifts products near `MIN_POSITIVE` well clear
    /// of the subnormals; `MIN_SCALED` and `TINY_SCALED` are `MIN_POSITIVE · SCALE` and
    /// `MIN_POSITIVE · SCALE · 2^-(p+1)`, `p` the significand's bits.
    const SCALE: Self;
    const MIN_SCALED: Self;
    const TINY_SCALED: Self;
    fn fused(self, b: Self, c: Self) -> Self;
    fn from_len(n: usize) -> Self;
}

macro_rules! real {
    ($t:ty, $scale:expr, $min_scaled:expr, $tiny_scaled:expr) => {
        impl Real for $t {
            const ZERO: Self = 0.0;
            const ONE: Self = 1.0;
            const THREE: Self = 3.0;
            const SCALE: Self = <$t>::from_bits($scale);
            const MIN_SCALED: Self = <$t>::from_bits($min_scaled);
            const TINY_SCALED: Self = <$t>::from_bits($tiny_scaled);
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

/// x86 FTZ on `v`, the rounded `a·b + c`; every operand is 0 or a non-negative normal, and `bs`
/// is `b · SCALE`.
///
/// x86 flushes a result that, rounded with an unbounded exponent, is under `MIN_POSITIVE`
/// (tininess after rounding). With `c` normal the result is not tiny, so it takes `c == 0` and
/// `a·b < MIN_POSITIVE · (1 - 2^-(p+1))`. Scaled, `a·bs - MIN_SCALED` is exact wherever it is
/// near `-TINY_SCALED`, and its rounding keeps its side of that threshold everywhere else, so
/// the fused difference decides it exactly. This is not GKL's arithmetic, only a test of its
/// result: the value is still `v`.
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

/// `compute_full_prob` for up to `N` reads (one per lane) against one haplotype. Each lane does
/// its own pair's operations in GKL's order, so lanes never mix and the vector width cannot
/// move a bit. `FUSED` picks the AVX-512 build.
#[inline(always)]
fn full_prob<T: Real, const N: usize, const FUSED: bool>(
    tables: &Tables<T>,
    haplotype: &[u8],
    reads: &[&HmmRead<'_>],
    out: &mut [T],
) {
    let width = haplotype.len();
    let hap: Vec<u8> = haplotype.iter().map(|&b| code(b)).collect();
    let rows = rows::<T, N>(tables, reads);
    let zero = [T::ZERO; N];
    let initial_y = tables.initial / T::from_len(width);
    let mut prev = vec![
        Cell {
            m: zero,
            x: zero,
            y: [initial_y; N],
        };
        width + 1
    ];
    let mut cur = vec![
        Cell {
            m: zero,
            x: zero,
            y: zero,
        };
        width + 1
    ];
    for (k, row) in rows.iter().enumerate() {
        let scaled = row.scaled();
        cur[0] = Cell {
            m: zero,
            x: zero,
            y: zero,
        };
        // The left and diagonal cells are carried in registers, off the store-to-load path.
        let (mut diag, mut left) = (prev[0], cur[0]);
        for ((slot, &up), &code) in cur[1..].iter_mut().zip(&prev[1..]).zip(&hap) {
            let (dist, dist_s) = (&row.dist[code as usize], &scaled.dist[code as usize]);
            let mut cell = Cell {
                m: zero,
                x: zero,
                y: zero,
            };
            // One index across every lane array keeps the body a plain lane-wise loop.
            #[allow(clippy::needless_range_loop)]
            for l in 0..N {
                let z = T::ZERO;
                // `a·b + c`, rounded once or twice, then flushed as x86 would.
                let fused = |a: T, b: T, bs: T, c: T| ftz(a.fused(b, c), a, bs, c);
                let mul = |a: T, b: T, bs: T| ftz(a * b, a, bs, z);
                if FUSED {
                    let t = mul(diag.m[l], row.mm[l], scaled.mm[l]);
                    let t = fused(diag.x[l], row.gapm[l], scaled.gapm[l], t);
                    let t = fused(diag.y[l], row.gapm[l], scaled.gapm[l], t);
                    cell.m[l] = mul(t, dist[l], dist_s[l]);
                    let t = mul(up.m[l], row.mx[l], scaled.mx[l]);
                    cell.x[l] = fused(up.x[l], row.xx[l], scaled.xx[l], t);
                    let t = mul(left.m[l], row.my[l], scaled.my[l]);
                    cell.y[l] = fused(left.y[l], row.yy[l], scaled.yy[l], t);
                } else {
                    let t = mul(diag.m[l], row.mm[l], scaled.mm[l])
                        + mul(diag.x[l], row.gapm[l], scaled.gapm[l]);
                    let t = t + mul(diag.y[l], row.gapm[l], scaled.gapm[l]);
                    cell.m[l] = mul(t, dist[l], dist_s[l]);
                    cell.x[l] = mul(up.m[l], row.mx[l], scaled.mx[l])
                        + mul(up.x[l], row.xx[l], scaled.xx[l]);
                    cell.y[l] = mul(left.m[l], row.my[l], scaled.my[l])
                        + mul(left.y[l], row.yy[l], scaled.yy[l]);
                }
            }
            *slot = cell;
            (diag, left) = (up, cell);
        }
        for (lane, read) in reads.iter().enumerate() {
            if read.bases.len() == k + 1 {
                let (mut sum_m, mut sum_x) = (T::ZERO, T::ZERO);
                for cell in &cur[1..] {
                    sum_m = sum_m + cell.m[lane];
                    sum_x = sum_x + cell.x[lane];
                }
                out[lane] = sum_m + sum_x;
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
}

/// Reads per pass: 16 f32 lanes are four NEON, two AVX2 or one AVX-512 register (f64 twice that).
/// More spill on NEON; fewer leave the Y recurrence's latency exposed.
const LANES: usize = 16;

// Inlined so the x86 wrapper's target features reach the lane loop.
#[inline(always)]
fn pass<T: Real, const FUSED: bool>(
    tables: &Tables<T>,
    haplotype: &[u8],
    reads: &[&HmmRead<'_>],
    out: &mut [T],
) {
    // Longest first, so a pass's lanes are about as long as each other and few rows are padding.
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&r| std::cmp::Reverse(reads[r].bases.len()));
    let sorted: Vec<&HmmRead<'_>> = order.iter().map(|&r| reads[r]).collect();
    let mut values = vec![T::ZERO; reads.len()];
    // Full passes, then the rest four lanes at a time: the f64 fallback is often one read.
    let full = reads.len() / LANES * LANES;
    let (wide, narrow) = sorted.split_at(full);
    let (wide_out, narrow_out) = values.split_at_mut(full);
    for (group, values) in wide.chunks(LANES).zip(wide_out.chunks_mut(LANES)) {
        full_prob::<T, LANES, FUSED>(tables, haplotype, group, values);
    }
    for (group, values) in narrow.chunks(4).zip(narrow_out.chunks_mut(4)) {
        full_prob::<T, 4, FUSED>(tables, haplotype, group, values);
    }
    for (&r, value) in order.iter().zip(values) {
        out[r] = value;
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
    haplotype: &[u8],
    reads: &[&HmmRead<'_>],
    out: &mut [T],
) {
    #[cfg(target_arch = "x86_64")]
    {
        #[target_feature(enable = "avx2,fma")]
        unsafe fn avx2<T: Real, const FUSED: bool>(
            t: &Tables<T>,
            h: &[u8],
            r: &[&HmmRead<'_>],
            o: &mut [T],
        ) {
            pass::<T, FUSED>(t, h, r, o)
        }
        // avx512f implies avx2 and the fused multiply-add: sixteen f32 lanes in one register.
        #[target_feature(enable = "avx512f")]
        unsafe fn avx512<T: Real, const FUSED: bool>(
            t: &Tables<T>,
            h: &[u8],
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
                    Variant::Avx2 => avx512::<T, false>(tables, haplotype, reads, out),
                    Variant::Avx512 => avx512::<T, true>(tables, haplotype, reads, out),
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
                    Variant::Avx2 => avx2::<T, false>(tables, haplotype, reads, out),
                    Variant::Avx512 => avx2::<T, true>(tables, haplotype, reads, out),
                }
            };
        }
    }
    match variant {
        Variant::Avx2 => pass::<T, false>(tables, haplotype, reads, out),
        Variant::Avx512 => pass::<T, true>(tables, haplotype, reads, out),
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
    let all: Vec<&HmmRead<'_>> = reads.iter().collect();
    let mut single = vec![0.0f32; reads.len()];
    if !use_double {
        dispatch(variant, &F32, haplotype, &all, &mut single);
    }
    let fallback: Vec<usize> = (0..reads.len())
        .filter(|&r| use_double || single[r] < MIN_ACCEPTED)
        .collect();
    let mut double = vec![0.0f64; fallback.len()];
    let again: Vec<&HmmRead<'_>> = fallback.iter().map(|&r| &reads[r]).collect();
    dispatch(variant, &F64, haplotype, &again, &mut double);
    for (r, value) in single.iter().enumerate() {
        if !use_double && *value >= MIN_ACCEPTED {
            out[r] = (glibc::log10f(*value) - LOG10_INITIAL_F32) as f64;
        }
    }
    for (&r, value) in fallback.iter().zip(&double) {
        out[r] = log10_or_minus_infinity(*value) - LOG10_INITIAL_F64;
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
    match (scalar, variant) {
        (true, Variant::Avx2) => {
            full_prob::<f32, 1, false>(&F32, haplotype, &reads, &mut single);
            full_prob::<f64, 1, false>(&F64, haplotype, &reads, &mut double);
        }
        (true, Variant::Avx512) => {
            full_prob::<f32, 1, true>(&F32, haplotype, &reads, &mut single);
            full_prob::<f64, 1, true>(&F64, haplotype, &reads, &mut double);
        }
        (false, _) => {
            dispatch(variant, &F32, haplotype, &reads, &mut single);
            dispatch(variant, &F64, haplotype, &reads, &mut double);
        }
    }
    (single[0], double[0])
}

/// glibc's `log10`, with its answers for zero (an f64 result flushed away entirely) and below.
fn log10_or_minus_infinity(value: f64) -> f64 {
    if value > 0.0 {
        glibc::log10(value)
    } else {
        f64::NEG_INFINITY
    }
}

#[cfg(test)]
mod tests {
    use super::{ftz, Real};

    /// 2^e, exactly, for a normal exponent.
    fn pow2(e: i32) -> f64 {
        f64::from_bits(((1023 + e) as u64) << 52)
    }

    /// `a·b` flushed as [`ftz`] does, with `b` scaled as the kernel scales it.
    fn product<T: Real>(a: T, b: T) -> T {
        ftz(a * b, a, b * T::SCALE, T::ZERO)
    }

    /// Products half an ULP either side of `MIN_POSITIVE`'s rounding boundary, the cases
    /// `tools/gkl-pairhmm/ftzchk.c` runs under x86 FTZ: the first is flushed, the second rounds up
    /// to `MIN_POSITIVE` and is kept. A plain `v < MIN_POSITIVE` keeps both.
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
        // Clear of the boundary, and a normal addend.
        assert_eq!(product(0.5f32, f32::MIN_POSITIVE), 0.0);
        assert_eq!(product(1.0f32, f32::MIN_POSITIVE), f32::MIN_POSITIVE);
        assert_eq!(
            ftz(
                f32::MIN_POSITIVE,
                0.25,
                0.25 * f32::SCALE,
                f32::MIN_POSITIVE
            ),
            f32::MIN_POSITIVE
        );
        assert_eq!(product(f32::MAX, 1.0), f32::MAX);
    }
}
