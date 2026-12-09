//! Ported from `org.broadinstitute.hellbender.utils.NaturalLogUtils` (GATK 4.6.2.0).
//!
//! The natural-log arithmetic every somatic likelihood goes through, and the layer that decides
//! whether `AllelePseudoDepth` (G1.9, #96) can be reproduced at all.
//!
//! # Which `exp` this is
//!
//! The reference calls `Math.exp` and `Math.log`. This port calls [`java_math_exp`] and
//! [`java_math_log`], which reproduce x86-64 HotSpot by correct rounding on every target
//! (`docs/math-is-x86-64-hotspot-by-correct-rounding.md`): `log` exactly, `exp` within an ulp of the
//! `dexp` stub, which is not correctly rounded on about 0.23% of inputs. aarch64 Java, whose
//! `Math.exp` is fdlibm, differs from both by design.
//!
//! # `logSumExp` has a path that is exact whatever `exp` does
//!
//! ```java
//! double sum = 1.0;
//! for (int i = 0; i < logValues.length; i++) {
//!     if (i == maxElementIndex || curVal == Double.NEGATIVE_INFINITY) { continue; }
//!     sum += Math.exp(curVal - maxValue);
//! }
//! return maxValue + (sum != 1.0 ? Math.log(sum) : 0.0);
//! ```
//!
//! The accumulator starts at **1.0**, not at zero, because the maximum's own term — `exp(0)` — is
//! skipped in the loop and folded in as that 1. Two consequences, and the second is the useful one:
//!
//!  * a `-Infinity` entry is skipped rather than contributing `exp(-inf) = 0`, which is the same
//!    value by a different route and is the reason the guard exists at all;
//!  * `sum != 1.0` then skips the `log`. So an array with **one** non-infinite entry, or with a
//!    single maximum and every other entry at `-Infinity`, returns `maxValue` **untouched** — no
//!    `exp`, no `log`, bit-identical to the reference by construction rather than by measurement.
//!
//! # The refusal is on the accumulator, not on the inputs
//!
//! `IllegalArgumentException("logValues must be non-infinite and non-NAN")` is thrown after the
//! loop, on `sum`, so it fires for a `NaN` **input** (which poisons the sum) and for an input large
//! enough to overflow the accumulator — but **not** for `-Infinity`, which the loop skipped, and
//! not for an all-`-Infinity` array, which returned early. The message names the inputs; the test
//! is on their sum.

use crate::math_utils::max_element_index;

/// Java's `Math.exp` as x86-64 HotSpot computes it, reproduced by correct rounding on every target
/// ([`crate::correctly_rounded::exp`]). HotSpot's `dexp` stub is not correctly rounded: on 949 of
/// the oracle's 400,000 inputs (~0.23%) it is an ulp from this, and the stub is GPL-2-only Intel
/// LIBM, not transcribable (htsjdk-rs decision 0014). aarch64 Java's `Math.exp` is fdlibm and
/// differs from this by design.
#[inline]
pub fn java_math_exp(x: f64) -> f64 {
    crate::correctly_rounded::exp(x)
}

/// Java's `Math.log` as x86-64 HotSpot computes it: correctly rounded, which the stub is on every
/// one of the oracle's 400,000 inputs, so this is exact. It is the pinned [`jmath::math::log`],
/// which call sites may also name directly. aarch64 Java's (fdlibm) differs by design.
#[inline]
pub fn java_math_log(x: f64) -> f64 {
    crate::correctly_rounded::log(x)
}

/// Java's `Math.log10` as x86-64 HotSpot computes it: correctly rounded, exact on all 400,000 oracle
/// inputs, for the same reason as [`java_math_log`].
#[inline]
pub fn java_math_log10(x: f64) -> f64 {
    crate::correctly_rounded::log10(x)
}

/// `StrictMath.log10`, ported from `fdlibm/e_log10.c` (FDLIBM 5.3) on
/// [`jmath::strict_math::log`], its `__ieee754_log`. For `StrictMath.log10` call sites only;
/// `Math.log10` is [`java_math_log10`].
///
/// It is also aarch64 Java's `Math.log10` (0 of 2,000,000 inputs differ), which x86-64 Java's stub
/// is not: the two differ by an ulp on 166 of the integers 1..=5000, enough to reorder tied k-best
/// haplotypes.
///
/// ```text
/// Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
///
/// Developed at SunPro, a Sun Microsystems, Inc. business.
/// Permission to use, copy, modify, and distribute this software
/// is freely granted, provided that this notice is preserved.
/// ```
///
/// `log10(10**N) = N` for N = 0..22; `x = 2**k * m` with `m` in [1, 2), so
/// `log10(x) = k*log10_2_lo + ivln10*log(m) + k*log10_2_hi`, the constants as FDLIBM's bits.
pub fn strict_math_log10(x: f64) -> f64 {
    const TWO54: f64 = f64::from_bits(0x4350_0000_0000_0000);
    const IVLN10: f64 = f64::from_bits(0x3FDB_CB7B_1526_E50E);
    const LOG10_2HI: f64 = f64::from_bits(0x3FD3_4413_509F_6000);
    const LOG10_2LO: f64 = f64::from_bits(0x3D59_FEF3_11F1_2B36);
    let mut x = x;
    let mut hx = (x.to_bits() >> 32) as i32;
    let lx = x.to_bits() as u32;
    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        if ((hx & 0x7fff_ffff) as u32 | lx) == 0 {
            return f64::NEG_INFINITY;
        }
        if hx < 0 {
            return f64::NAN;
        }
        // Subnormal: scale up.
        k -= 54;
        x *= TWO54;
        hx = (x.to_bits() >> 32) as i32;
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    let i = ((k as u32) & 0x8000_0000) >> 31;
    hx = (hx & 0x000f_ffff) | ((0x3ff - i as i32) << 20);
    let y = f64::from(k + i as i32);
    let x = f64::from_bits((u64::from(hx as u32) << 32) | (x.to_bits() & 0xffff_ffff));
    let z = y * LOG10_2LO + IVLN10 * jmath::strict_math::log(x);
    z + y * LOG10_2HI
}

/// `LOG_ONE_HALF`, which is `Math.log(0.5)` and not a literal.
pub fn log_one_half() -> f64 {
    java_math_log(0.5)
}

/// `LOG1MEXP_THRESHOLD`, the same value, used for a different purpose.
fn log1mexp_threshold() -> f64 {
    java_math_log(0.5)
}

/// `IllegalArgumentException` from [`log_sum_exp`], kept as a value so a caller can report the
/// class the reference would have thrown.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NonFiniteSum;

impl NonFiniteSum {
    pub fn class(&self) -> &'static str {
        "java.lang.IllegalArgumentException"
    }

    pub fn message(&self) -> &'static str {
        "logValues must be non-infinite and non-NAN"
    }
}

/// `logSumExp(double...)`.
///
/// The operation order is the reference's: the maximum is found first, every other term is scaled
/// by it before being exponentiated, and the accumulator is summed in index order. Floating-point
/// addition is not associative, so reordering the loop would change the result even with an
/// identical `exp`.
pub fn log_sum_exp(log_values: &[f64]) -> Result<f64, NonFiniteSum> {
    // `maxElementIndex` refuses an empty array; the port's own version does the same, so an empty
    // slice would panic there rather than reach this.
    let max_index = max_element_index(log_values, 0, log_values.len());
    let max_value = log_values[max_index];
    if max_value == f64::NEG_INFINITY {
        return Ok(max_value);
    }

    let mut sum = 1.0;
    for (index, &value) in log_values.iter().enumerate() {
        if index == max_index || value == f64::NEG_INFINITY {
            continue;
        }
        sum += java_math_exp(value - max_value);
    }

    if sum.is_nan() || sum == f64::INFINITY {
        return Err(NonFiniteSum);
    }
    // The guard is what makes a single-term array exact: no `log` is called at all.
    Ok(max_value + if sum != 1.0 { java_math_log(sum) } else { 0.0 })
}

/// `normalizeLog(array, takeLogOfOutput, inPlace)`.
///
/// `in_place` is not modelled: it decides whether the reference writes into the caller's array, and
/// this port returns a new vector either way. The distinction is observable only through aliasing,
/// which Rust does not permit here, and the *values* are identical on both paths.
pub fn normalize_log(array: &[f64], take_log_of_output: bool) -> Result<Vec<f64>, NonFiniteSum> {
    let log_sum = log_sum_exp(array)?;
    let result: Vec<f64> = array.iter().map(|value| value - log_sum).collect();
    if take_log_of_output {
        Ok(result)
    } else {
        Ok(result.into_iter().map(java_math_exp).collect())
    }
}

/// `normalizeFromLogToLinearSpace(array)`: `normalizeLog(array, false, true)`.
///
/// Every element goes through `exp` here, so unlike [`log_sum_exp`] there is no exact path: this
/// function is 1-ulp-bounded rather than bit-identical, on every input.
pub fn normalize_from_log_to_linear_space(array: &[f64]) -> Result<Vec<f64>, NonFiniteSum> {
    normalize_log(array, false)
}

/// `posteriors(logPriors, logLikelihoods)`, which is what the Dirichlet fixed point calls per read.
///
/// `MathArrays.ebeAdd` requires equal lengths; the reference reaches a
/// `DimensionMismatchException` otherwise, and this returns `None` rather than modelling an
/// exception nothing in G1.9 can produce.
pub fn posteriors(log_priors: &[f64], log_likelihoods: &[f64]) -> Option<Vec<f64>> {
    if log_priors.len() != log_likelihoods.len() {
        return None;
    }
    let summed: Vec<f64> = log_priors
        .iter()
        .zip(log_likelihoods)
        .map(|(prior, likelihood)| prior + likelihood)
        .collect();
    normalize_from_log_to_linear_space(&summed).ok()
}

/// `log1mexp(a)`: `log(1 - exp(a))` without losing precision.
///
/// ```java
/// if (a > 0) return Double.NaN;
/// if (a == 0) return Double.NEGATIVE_INFINITY;
/// return (a < LOG1MEXP_THRESHOLD) ? Math.log1p(-Math.exp(a)) : Math.log(-Math.expm1(a));
/// ```
///
/// The branch is the whole function, and it is ported with the threshold intact even though nothing
/// in G1.9 reaches it: the two arms are accurate in different halves of the range, and collapsing
/// them to either one alone loses precision exactly where the other was chosen to keep it.
///
/// `log1p` and `expm1` are the host libm's, which are **not** exact against the JVM (their rates
/// are in the jmath table): `Math.log1p` and `Math.expm1` are `StrictMath`'s, fdlibm, which the
/// pinned jmath does not carry. The `exp` and `log` are [`java_math_exp`] and [`java_math_log`].
pub fn log1mexp(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a < log1mexp_threshold() {
        (-java_math_exp(a)).ln_1p()
    } else {
        java_math_log(-(a.exp_m1()))
    }
}
