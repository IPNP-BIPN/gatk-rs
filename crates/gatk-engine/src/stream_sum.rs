//! `DoubleStream.sum()` and `Collectors.summingDouble`, written from the behaviour recorded in
//! `docs/jdk-derived-code-rewritten-from-behaviour.md`.
//!
//! Both are compensated (Kahan) summation, as their Javadoc says, so a plain `iter().sum()` differs
//! from them in the last bits and those bits reach the golden.

use std::borrow::Borrow;

/// `DoubleStream.sum()`: the compensated sum of `values`, in their order.
///
/// The loop is the textbook Kahan loop (Higham, *Accuracy and Stability of Numerical Algorithms*,
/// algorithm 4.2), with a plain sum of the same values kept beside it. Two details were measured on
/// the oracle's JDK 17 rather than read from any documentation, and are why this is not the
/// obvious version:
///
/// - the result is the running sum MINUS the compensation; adding it instead disagrees with the
///   oracle on some inputs;
/// - when that result is NaN but the plain sum is infinite (an overflow, not an `inf - inf`), the
///   answer is the plain sum.
///
/// `Borrow<f64>` lets a caller pass a slice (`&[f64]`, whose items are `&f64`) or an iterator of
/// `f64` alike.
pub fn double_stream_sum<I>(values: I) -> f64
where
    I: IntoIterator,
    I::Item: Borrow<f64>,
{
    let mut sum = 0.0_f64;
    let mut compensation = 0.0_f64;
    let mut plain = 0.0_f64;
    for value in values {
        let x = *value.borrow();
        plain += x;
        let corrected = x - compensation;
        let next = sum + corrected;
        // What the addition lost: the part of `corrected` that did not make it into `next`.
        compensation = (next - sum) - corrected;
        sum = next;
    }
    let result = sum - compensation;
    if result.is_nan() && plain.is_infinite() {
        plain
    } else {
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_compensation_is_subtracted() {
        // 1 + 1e-16 rounds to 1, leaving a compensation of -1e-16. Subtracting it gives back 1;
        // adding it would give the double just below 1.
        assert_eq!(double_stream_sum([1.0, 1e-16]), 1.0);
    }

    #[test]
    fn compensation_recovers_what_a_plain_sum_loses() {
        let values = [1.0, 1e-16, 1e-16, 1e-16, 1e-16];
        assert_eq!(values.iter().sum::<f64>(), 1.0);
        assert!(double_stream_sum(values) > 1.0);
    }

    #[test]
    fn an_overflow_answers_the_plain_sum() {
        assert_eq!(double_stream_sum([1e308, 1e308]), f64::INFINITY);
        assert_eq!(double_stream_sum([-1e308, -1e308]), f64::NEG_INFINITY);
    }

    #[test]
    fn opposite_infinities_and_nan_stay_nan() {
        assert!(double_stream_sum([f64::INFINITY, f64::NEG_INFINITY]).is_nan());
        assert!(double_stream_sum([1.0, f64::NAN]).is_nan());
        assert_eq!(double_stream_sum([f64::INFINITY, 1.0]), f64::INFINITY);
    }

    #[test]
    fn slices_iterators_and_empty_input() {
        let values = vec![0.5, 0.25];
        assert_eq!(double_stream_sum(&values), 0.75);
        assert_eq!(double_stream_sum(values.iter().map(|v| v * 2.0)), 1.5);
        assert_eq!(double_stream_sum(Vec::<f64>::new()), 0.0);
    }
}
