//! Ported from `org.broadinstitute.hellbender.utils.NaturalLogUtils` (GATK 4.6.2.0).
//!
//! The natural-log arithmetic every somatic likelihood goes through, and the layer that decides
//! whether `AllelePseudoDepth` (G1.9, #96) can be reproduced at all.
//!
//! # Which `exp` this is
//!
//! The reference calls `Math.exp`. This port calls [`jmath::strict_math::exp`], FDLIBM, on every
//! target: that is aarch64 Java's `Math.exp` bit for bit, and at most **1 ulp** from x86-64 Java's
//! intrinsic (htsjdk-rs decisions 0025 and 0052). The project's choice is output that does not
//! depend on the machine and equals arm64 GATK's.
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

use jmath::strict_math::exp;
use jmath::strict_math::log;

use crate::math_utils::max_element_index;

/// Java's `Math.exp`: fdlibm on every target, which is aarch64 Java's `Math.exp` bit for bit (0 of
/// 1,000,000 inputs differ, htsjdk-rs decision 0052) and may be an ulp from x86-64 Java's `dexp`
/// stub. The project's decision: output independent of the machine, equal to arm64 GATK.
#[inline]
pub fn java_math_exp(x: f64) -> f64 {
    exp(x)
}

/// Java's `Math.log`: fdlibm (`jmath::strict_math::log`) on every target, aarch64 Java's
/// `Math.log` bit for bit (htsjdk-rs decision 0052). Not `jmath::math::log` while the htsjdk-rs pin
/// still answers that one correctly rounded, which is x86-64 Java's intrinsic.
#[inline]
pub fn java_math_log(x: f64) -> f64 {
    log(x)
}

/// Java's `Math.log10`: [`strict_math_log10`], aarch64 Java's `Math.log10` bit for bit, for the
/// same reason as [`java_math_log`].
#[inline]
pub fn java_math_log10(x: f64) -> f64 {
    strict_math_log10(x)
}

/// `StrictMath.log10`, ported from `fdlibm/e_log10.c` (FDLIBM 5.3) on
/// [`jmath::strict_math::log`], its `__ieee754_log`; the port's `Math.log10` where a call site
/// must not depend on the machine.
///
/// Java's `Math.log10` is not one function: on aarch64 HotSpot has no intrinsic, so it is fdlibm,
/// bit for bit this (0 of 2,000,000 inputs differ, interpreted, C2 and `-Xcomp`); on x86-64 it is
/// the HotSpot stub, correctly rounded. The two differ by an ulp on 166 of the integers 1..=5000,
/// enough to reorder tied k-best haplotypes. From htsjdk-rs decision 0052 on, `jmath::math::log10`
/// is this same function; this copy stays until the htsjdk-rs pin carries it.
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
    log(0.5)
}

/// `LOG1MEXP_THRESHOLD`, the same value, used for a different purpose.
fn log1mexp_threshold() -> f64 {
    log(0.5)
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
        sum += exp(value - max_value);
    }

    if sum.is_nan() || sum == f64::INFINITY {
        return Err(NonFiniteSum);
    }
    // The guard is what makes a single-term array exact: no `log` is called at all.
    Ok(max_value + if sum != 1.0 { log(sum) } else { 0.0 })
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
        Ok(result.into_iter().map(exp).collect())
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
/// `log1p` and `expm1` are exact: `Math.log1p` and `Math.expm1` delegate to `StrictMath`, which is
/// FDLIBM, and `jmath::math` ports it (htsjdk-rs decision 0051). The `exp` is fdlibm's, which is
/// `StrictMath.exp` and one ulp from `Math.exp` at worst (decision 0025).
pub fn log1mexp(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a < log1mexp_threshold() {
        jmath::math::log1p(-exp(a))
    } else {
        log(-jmath::math::expm1(a))
    }
}
