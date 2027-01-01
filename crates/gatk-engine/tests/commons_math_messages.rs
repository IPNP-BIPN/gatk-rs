//! Conformance for the words of Commons Math's exceptions, which GATK's filters let out as they are.
//!
//! Golden from `tools/readfilter-conformance/CommonsMathMessagesDump.java`.

use gatk_corpus as corpus;
use gatk_engine::caller_errors::AsException;
use jmath::beta::BetaError;
use jmath::binomial::BinomialError;
use jmath::combinatorics::CombinatoricsError;
use jmath::continued_fraction::{ContinuedFractionError, Divergence};
use jmath::gamma::GammaError;
use jmath::poisson::PoissonError;

#[test]
fn every_refusal_has_commons_maths_words() {
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/commons_math_messages.txt.gz"),
    );
    let mut checked = 0;
    for row in golden.lines().filter(|row| !row.is_empty()) {
        let (what, expected) = row.split_once('\t').expect("a refusal");
        let mut words = what.split(' ');
        let kind = words.next().expect("a kind");
        let numbers: Vec<f64> = words
            .map(|word| word.replace("Infinity", "inf").parse().expect("a number"))
            .collect();
        let choose = |n: f64, k: f64| match (n < k, n < 0.0) {
            (true, _) => CombinatoricsError::TooLarge {
                n: n as i64,
                k: k as i64,
            },
            (_, true) => CombinatoricsError::Negative { n: n as i64 },
            _ => CombinatoricsError::Overflow { n: n as i64 },
        };
        let ours = match (kind, &numbers[..]) {
            ("trials", [n]) => BinomialError::NegativeTrials(*n as i32).exception(),
            ("probability", [p]) => BinomialError::ProbabilityOutOfRange(*p).exception(),
            ("poisson-probability", [p]) => PoissonError::ProbabilityOutOfRange(*p).exception(),
            ("mean", [mean]) => PoissonError::MeanNotStrictlyPositive(*mean).exception(),
            ("gamma-small", &[value, bound]) => BetaError::TooSmall { value, bound }.exception(),
            ("gamma-large", &[value, bound]) => GammaError::TooLarge { value, bound }.exception(),
            ("unconverged", &[most, x]) => ContinuedFractionError::NotConvergent {
                max_iterations: most as i32,
                x,
            }
            .exception(),
            ("not-a-number", &[_, x]) => ContinuedFractionError::Diverged {
                x,
                kind: Divergence::NotANumber,
            }
            .exception(),
            ("choose", &[n, k]) => choose(n, k).exception(),
            _ => panic!("an unknown row: {row}"),
        };
        assert_eq!(ours, expected, "{what}");
        checked += 1;
    }
    assert_eq!(checked, 41);
}
