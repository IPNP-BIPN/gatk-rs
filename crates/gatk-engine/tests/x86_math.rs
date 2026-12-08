//! `java_math_{exp,log,log10,pow}` against x86-64 HotSpot's `Math.*`.
//!
//! The port reproduces x86-64 Java by correct rounding (docs/math-is-x86-64-hotspot-by-correct-
//! rounding.md). `log` and `log10` are exact; `exp` and `pow` stand an ulp off the `dexp` and
//! `dpow` stubs where those are not correctly rounded, which bounds the mismatches below.

use gatk_engine::math_utils::java_math_pow;
use gatk_engine::natural_log_utils::{java_math_exp, java_math_log, java_math_log10};

/// Values printed by the x86-64 oracle JVM (`gatk-rs-oracle:4.7.0.0`), as bits. Each is also the
/// correctly rounded value; the fdlibm answer (arm64 Java's) differs on the marked ones.
#[test]
fn hard_coded_x86_values() {
    // Math.pow(10, -50 / 10): the int division makes it 10^-5, and x86 Java answers the double
    // nearest 1e-5, which fdlibm and repeated multiplication both miss.
    assert_eq!(java_math_pow(10.0, f64::from(-50 / 10)), 1e-05);
    assert_ne!(jmath::strict_math::pow(10.0, -5.0), 1e-05);
    // log10(11): correctly rounded on x86, an ulp above fdlibm's 0x3ff0a98b6050c56e.
    assert_eq!(java_math_log10(11.0).to_bits(), 0x3ff0_a98b_6050_c56f);
    for &(function, input, output) in VECTORS {
        let x = f64::from_bits(input.0);
        let y = f64::from_bits(input.1);
        let ours = match function {
            "exp" => java_math_exp(x),
            "log" => java_math_log(x),
            "log10" => java_math_log10(x),
            "pow" => java_math_pow(x, y),
            _ => unreachable!(),
        };
        assert_eq!(ours.to_bits(), output, "{function}({x:e}, {y:e})");
    }
}

include!("data/x86_math_vectors.rs");

/// The oracle's 400,000 vectors, if `GATK_RS_X86_MATH_VECTORS` names the file (`vec.bin`, 12
/// big-endian doubles per record: xe, Math.exp, StrictMath.exp, xl, Math.log, StrictMath.log,
/// Math.log10, StrictMath.log10, px, py, Math.pow, StrictMath.pow; `MathVec.java`).
#[test]
fn the_oracle_vectors() {
    let Ok(path) = std::env::var("GATK_RS_X86_MATH_VECTORS") else {
        eprintln!("skipped: set GATK_RS_X86_MATH_VECTORS to the oracle's vec.bin to run it");
        return;
    };
    let raw = std::fs::read(&path).expect("the vectors file");
    assert_eq!(raw.len() % 96, 0, "whole records");
    let records = raw.len() / 96;
    let mut differ = [0usize; 4];
    for record in raw.as_chunks::<96>().0 {
        let v: Vec<f64> = record
            .as_chunks::<8>()
            .0
            .iter()
            .map(|b| f64::from_bits(u64::from_be_bytes(*b)))
            .collect();
        let pairs = [
            (java_math_exp(v[0]), v[1]),
            (java_math_log(v[3]), v[4]),
            (java_math_log10(v[3]), v[6]),
            (java_math_pow(v[8], v[9]), v[10]),
        ];
        for (count, (ours, x86)) in differ.iter_mut().zip(pairs) {
            if ours.to_bits() != x86.to_bits() {
                *count += 1;
            }
        }
    }
    eprintln!(
        "{records} vectors; differing from x86-64 Java: exp {}, log {}, log10 {}, pow {}",
        differ[0], differ[1], differ[2], differ[3]
    );
    assert_eq!(differ[1], 0, "log");
    assert_eq!(differ[2], 0, "log10");
    // The dexp and dpow stubs' own distance from correct rounding: 0.23% and 0.04% measured.
    assert!(differ[0] * 1000 <= records * 3, "exp: {}", differ[0]);
    assert!(differ[3] * 10000 <= records * 6, "pow: {}", differ[3]);
}
