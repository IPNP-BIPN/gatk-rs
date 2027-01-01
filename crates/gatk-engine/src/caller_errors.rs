// SPDX-License-Identifier: Apache-2.0
//
// Portions of this file are translated to Rust from code licensed under the Apache
// License, Version 2.0: Apache Commons Math.
// Copyright 2001-2015 The Apache Software Foundation
// Licensed under the Apache License, Version 2.0 (the "License"); you may not use
// this file except in compliance with the License. You may obtain a copy of the License at
// http://www.apache.org/licenses/LICENSE-2.0 or in THIRD-PARTY-NOTICES. Unless required by
// applicable law or agreed to in writing, software distributed under the License is
// distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND.
// Changed: translated from Java to Rust by Benjamin Demaille, 2026.

//! The class and the message GATK gives each refusal of the engine the callers share, as the
//! `class: message` its tools print.
//!
//! Where GATK's check guards a state the port's own code never leaves it in, or its text holds a
//! JVM identity hash, there are no words to copy: the refusal is then a [`PORT_FAILURE`] that says
//! what was found.

use crate::java_exception::PORT_FAILURE;

const USER: &str = "org.broadinstitute.hellbender.exceptions.UserException";
const ILLEGAL_ARGUMENT: &str = "java.lang.IllegalArgumentException";
const ILLEGAL_STATE: &str = "java.lang.IllegalStateException";
const GATK_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
const BAD_INPUT: &str = "org.broadinstitute.hellbender.exceptions.UserException$BadInput";

/// A refusal as GATK's exception.
pub trait AsException {
    /// `class: message`.
    fn exception(&self) -> String;
}

/// The two halves of a `class: message`, where what comes before the colon is a class.
pub fn class_and_message(text: &str) -> Option<(&str, &str)> {
    let (class, message) = text.split_once(": ")?;
    let packages = [
        "java.",
        "org.broadinstitute.",
        "org.apache.",
        "htsjdk.",
        "gatk_rs::",
    ];
    let qualified = packages.iter().any(|package| class.starts_with(package));
    (qualified && !class.contains(' ')).then_some((class, message))
}

/// The class and the message of a refusal, for an error that keeps its class for the whole run,
/// which ends with it.
pub fn parts(error: &impl AsException) -> (&'static str, String) {
    let text = error.exception();
    let (class, message) = class_and_message(&text).unwrap_or((PORT_FAILURE, &text));
    (class.to_string().leak(), message.to_string())
}

fn thrown(class: &str, message: impl std::fmt::Display) -> String {
    format!("{class}: {message}")
}

fn unmet(found: impl std::fmt::Display) -> String {
    thrown(PORT_FAILURE, found)
}

impl AsException for htsjdk_vcf::allele::AlleleError {
    fn exception(&self) -> String {
        thrown(ILLEGAL_ARGUMENT, self)
    }
}

impl AsException for crate::cigar_builder::CigarError {
    fn exception(&self) -> String {
        thrown(self.java_class(), self.message())
    }
}

impl AsException for crate::clipping::ClipError {
    fn exception(&self) -> String {
        thrown(self.java_class(), self.message())
    }
}

impl AsException for crate::alignment_utils::AlignmentError {
    fn exception(&self) -> String {
        thrown(self.class(), self.message())
    }
}

impl AsException for crate::assembly_region::RegionError {
    fn exception(&self) -> String {
        thrown(self.class(), self.message())
    }
}

impl AsException for crate::allele_frequency_calculator::AfCalcError {
    fn exception(&self) -> String {
        thrown(self.java_class(), self.message())
    }
}

impl AsException for crate::genotype_index::GenotypeIndexError {
    fn exception(&self) -> String {
        thrown(self.java_class(), self.message())
    }
}

impl AsException for crate::variant_context_utils::PileupAlleleError {
    fn exception(&self) -> String {
        thrown(self.java_class(), self.message())
    }
}

impl AsException for crate::variant_context_utils::SplitError {
    fn exception(&self) -> String {
        match self {
            Self::Alignment(error) => error.exception(),
            Self::GenotypeIndex(error) => error.exception(),
            Self::OriginalCounts(message) => thrown("java.lang.IndexOutOfBoundsException", message),
        }
    }
}

impl AsException for crate::haplotype_alignment::HaplotypeCigarError {
    fn exception(&self) -> String {
        match self {
            Self::Builder(error) => error.exception(),
            Self::ReadLength {
                length,
                cigar_read_length,
                cigar,
            } => thrown(
                ILLEGAL_ARGUMENT,
                format!(
                    "Read length {length} not equal to the read length of the cigar \
                     {cigar_read_length} {cigar}"
                ),
            ),
        }
    }
}

impl AsException for crate::haplotype_alignment::HaplotypeTrimError {
    fn exception(&self) -> String {
        match self {
            Self::Missing(what) => unmet(format!("a haplotype to trim has no {what}")),
            Self::NotContained { own, wanted } => thrown(
                ILLEGAL_ARGUMENT,
                format!(
                    "Can only trim a Haplotype to a containing span.  My loc is {own} but wanted \
                     trim to {wanted}"
                ),
            ),
            Self::Alignment(error) => error.exception(),
            Self::Cigar(error) => error.exception(),
            Self::Allele(error) => error.exception(),
        }
    }
}

impl AsException for crate::event_map::EventError {
    fn exception(&self) -> String {
        match self {
            Self::IllegalArgument(message) => thrown(ILLEGAL_ARGUMENT, message),
            Self::UnsupportedOperator(_) => thrown(GATK_EXCEPTION, self.message()),
            Self::NoCigar => unmet("a haplotype has no CIGAR"),
            Self::NoEventMap => unmet("a haplotype has no event map"),
            Self::IndexOutOfBounds => unmet("a CIGAR goes past its haplotype or the reference"),
            Self::Allele(error) => error.exception(),
        }
    }
}

impl AsException for crate::allele_mapping::MappingError {
    fn exception(&self) -> String {
        match self {
            Self::InconsistentReferences(message) | Self::IllegalState(message) => {
                thrown(ILLEGAL_STATE, message)
            }
            Self::NoEventMap => unmet("a haplotype has no event map"),
            Self::Allele(error) => error.exception(),
        }
    }
}

impl AsException for crate::assembly_result_set::ResultSetError {
    fn exception(&self) -> String {
        match self {
            Self::IllegalState(message) => thrown(ILLEGAL_STATE, message),
            Self::Unmet(found) => unmet(found),
            Self::Event(error) => error.exception(),
            Self::Trim(error) => error.exception(),
            Self::NoGenomeLocation => {
                thrown(ILLEGAL_ARGUMENT, "haplotype genomeLocation cannot be null")
            }
            Self::SecondReference => thrown(
                ILLEGAL_STATE,
                "the assembly-result-set already have a reference haplotype that is different",
            ),
        }
    }
}

impl AsException for crate::allele_likelihoods::LikelihoodsError {
    fn exception(&self) -> String {
        match self {
            Self::UnknownSample(_) => unmet("likelihoods for a sample or an allele not held"),
            Self::WrongRowLength { sample, allele } => unmet(format!(
                "the likelihoods of allele {allele} of {sample} are not one per read"
            )),
            Self::AlreadyNaturalLog => thrown(
                ILLEGAL_STATE,
                "Likelihoods have already been switched to natural log",
            ),
            Self::NonNegativeCap => thrown(
                ILLEGAL_ARGUMENT,
                "the minimum reference likelihood fall must be negative",
            ),
            Self::NoAlleles => thrown(
                ILLEGAL_ARGUMENT,
                "unsupported for read-likelihood collections with no alleles",
            ),
        }
    }
}

impl AsException for crate::recalibration_report::RecalibrationReportError {
    fn exception(&self) -> String {
        thrown(self.java_class(), self.message())
    }
}

impl AsException for crate::dragstr::DragstrError {
    fn exception(&self) -> String {
        match self {
            Self::BadInput(message) => thrown(BAD_INPUT, format!("Bad input: {message}")),
            Self::IllegalArgument(message) => thrown(ILLEGAL_ARGUMENT, message),
            Self::IllegalState(message) => thrown(ILLEGAL_STATE, message),
            // Thrown by GATK's own hand, with no message.
            Self::NullPointer => thrown("java.lang.NullPointerException", "null"),
            Self::StringIndexOutOfBounds => thrown(
                "java.lang.StringIndexOutOfBoundsException",
                "String index out of range: -1",
            ),
            Self::IndexOutOfBounds => unmet("a DRAGstr table has a short row, or a read no base"),
        }
    }
}

impl AsException for crate::pair_hmm_likelihood_engine::LikelihoodEngineError {
    fn exception(&self) -> String {
        match self {
            Self::NegativeGapContinuationPenalty => thrown(
                ILLEGAL_ARGUMENT,
                "gap continuation penalty must be non-negative",
            ),
            Self::PositiveMismappingRate => thrown(
                ILLEGAL_ARGUMENT,
                "log10globalReadMismappingRate must be negative",
            ),
            Self::BaseQualityThresholdTooLow => thrown(
                ILLEGAL_ARGUMENT,
                "baseQualityScoreThreshold must be greater than or equal to 6 \
                 (QualityUtils.MIN_USABLE_Q_SCORE)",
            ),
            Self::NoHaplotypeBases => {
                thrown(ILLEGAL_ARGUMENT, "haplotypeMaxLength must be > 0 but got 0")
            }
            Self::InvalidLikelihood(value) => {
                unmet(format!("a PairHMM's log probability is {value}"))
            }
            Self::Clip(error) => error.exception(),
            Self::Likelihoods(error) => error.exception(),
            Self::Dragstr(error) => error.exception(),
            Self::Thrown(message) => message.clone(),
        }
    }
}

impl AsException for crate::read_realignment::RealignmentError {
    fn exception(&self) -> String {
        match self {
            Self::Alignment(error) => error.exception(),
            Self::Cigar(error) => error.exception(),
            Self::Clip(error) => error.exception(),
            Self::Java(class, message) => thrown(class, message),
            Self::Unmet(found) => unmet(found),
        }
    }
}

impl AsException for crate::fragment::FragmentError {
    fn exception(&self) -> String {
        thrown(
            ILLEGAL_ARGUMENT,
            match self {
                Self::NoReads => "Need one or two reads to construct a fragment",
                Self::TooManyReads { .. } => "Cannot construct fragment from more than two reads",
            },
        )
    }
}

impl AsException for crate::assembly_based_caller_utils::FinalizeError {
    fn exception(&self) -> String {
        match self {
            Self::Clip(error) => error.exception(),
            Self::Region(error) => error.exception(),
            Self::UnknownSample(_) => unmet("a read is of no known sample"),
            Self::OutOfOrder {
                read,
                start,
                previous,
            } => thrown(
                ILLEGAL_ARGUMENT,
                format!(
                    "FragmentUtils.create assumes that the incoming objects are ordered by \
                     SAMRecord alignment start, but saw a read {read} with alignment start \
                     {start} before the previous start {previous}"
                ),
            ),
            Self::IndexOutOfBounds => unmet("two mates overlap past the end of one"),
        }
    }
}

impl AsException for crate::assembly_region_trimmer::TrimmerError {
    fn exception(&self) -> String {
        match self {
            Self::BadArgument(message) => thrown(
                "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
                message,
            ),
            Self::IllegalArgument(message) => thrown(ILLEGAL_ARGUMENT, message),
            Self::NotContiguous { left, right } => thrown(
                GATK_EXCEPTION,
                format!("The two intervals need to be contiguous: {left} {right}"),
            ),
            Self::NoVariation => thrown(ILLEGAL_STATE, "There is no variation present."),
            Self::NullPointer => unmet("a region's variation is off its contig, or it has none"),
            Self::IndexOutOfBounds => unmet("an event starts before the reference held"),
            Self::Region(error) => error.exception(),
        }
    }
}

impl AsException for crate::seq_graph::SeqGraphError {
    fn exception(&self) -> String {
        match self {
            Self::NoReferenceSourceOrSink => thrown(
                ILLEGAL_STATE,
                "Graph must have ref source and sink vertices",
            ),
            Self::MoreThanOneSink => unmet("an assembly graph has a sink besides the reference's"),
            Self::MoreThanOneSource => {
                unmet("an assembly graph has a source besides the reference's")
            }
            Self::InfiniteSimplification => unmet("an assembly graph's simplification has no end"),
            Self::NoSuchVertex => unmet("an edge of an assembly graph has no vertex"),
            Self::NoPathAfterRemovingCycles => {
                unmet("an assembly graph without its cycles has no path to its sink")
            }
            Self::CannotRemoveCycles => {
                thrown(ILLEGAL_STATE, "cannot find a way to remove the cycles")
            }
        }
    }
}

impl AsException for crate::read_threading_graph::GraphError {
    fn exception(&self) -> String {
        match self {
            Self::TwoRefSources => unmet("an assembly graph has two reference sources"),
            Self::UniqueVertexOnReference => {
                unmet("the reference of an assembly graph meets a vertex it already has")
            }
            Self::AlreadyBuilt => thrown(
                ILLEGAL_STATE,
                "Attempting to add sequence to a graph that has already been built",
            ),
            Self::InvalidSequence(message) | Self::IllegalArgument(message) => {
                thrown(ILLEGAL_ARGUMENT, message)
            }
            Self::NoReferenceSourceOrSink => thrown(
                ILLEGAL_STATE,
                "Graph must have ref source and sink vertices",
            ),
            Self::MoreThanOneSink => unmet("an assembly graph has a sink besides the reference's"),
            Self::MoreThanOneSource => {
                unmet("an assembly graph has a source besides the reference's")
            }
            Self::IllegalState(message) => thrown(ILLEGAL_STATE, message),
            Self::IndexOutOfBounds => unmet("a dangling end goes past the reference path"),
            Self::NoSuchElement => unmet("a vertex on a dangling end has no edge"),
            Self::Unmet(found) => unmet(found),
            Self::Alignment(error) => error.exception(),
        }
    }
}

impl AsException for crate::read_threading_graph::junction_trees::JunctionTreeError {
    fn exception(&self) -> String {
        match self {
            Self::Incongruity => thrown(
                GATK_EXCEPTION,
                "While constructing graph, there was an incongruity between a JunctionTree edge \
                 and the edge present on graph traversal",
            ),
            Self::NotFromSource => unmet("a finished path does not start on the reference"),
        }
    }
}

impl AsException for crate::read_threading_assembler::AssemblerError {
    fn exception(&self) -> String {
        match self {
            Self::IllegalArgument(message) => thrown(ILLEGAL_ARGUMENT, message),
            Self::IllegalState(message) => thrown(ILLEGAL_STATE, message),
            Self::NullPointer(found) => unmet(found),
            Self::Graph(error) => error.exception(),
            Self::SeqGraph(error) => error.exception(),
            Self::Alignment(error) => error.exception(),
            Self::Clip(error) => error.exception(),
            Self::Cigar(error) => error.exception(),
            Self::Allele(error) => error.exception(),
            Self::ResultSet(error) => error.exception(),
            Self::User(message) => thrown(
                "org.broadinstitute.hellbender.exceptions.UserException",
                message,
            ),
            Self::JunctionTree(error) => error.exception(),
            Self::Thrown(message) => message.clone(),
        }
    }
}

impl AsException for crate::natural_log_utils::NonFiniteSum {
    fn exception(&self) -> String {
        thrown(ILLEGAL_ARGUMENT, self.message())
    }
}

impl AsException for crate::read_states::ReadStateError {
    fn exception(&self) -> String {
        match self {
            Self::UndeclaredSample(_) => unmet("a read is of no declared sample"),
            Self::Malformed(message) => thrown(
                "org.broadinstitute.hellbender.exceptions.UserException$MalformedRead",
                message,
            ),
            Self::NoContig => unmet("a read to pile up is not mapped"),
            Self::DownsamplingUnsupported => thrown(
                crate::java_exception::PORT_LIMITATION,
                "this pileup's downsampling is not reproduced",
            ),
            Self::DownsamplingFailed => unmet("the downsampler asked for no read"),
        }
    }
}

/// The message alone.
impl std::fmt::Display for crate::reads::ReadsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let text = self.exception();
        f.write_str(class_and_message(&text).map_or(&text[..], |(_, message)| message))
    }
}

impl AsException for crate::allele_fraction_cluster::ShapeError {
    fn exception(&self) -> String {
        let (name, value) = match self {
            Self::Alpha { alpha } => ("alpha", alpha),
            Self::Beta { beta } => ("beta", beta),
        };
        let value = crate::tsv_table::java_double_to_string(*value);
        thrown(
            ILLEGAL_ARGUMENT,
            format!("{name} must be greater than 0 but got {value}"),
        )
    }
}

impl AsException for crate::reads::ReadsError {
    fn exception(&self) -> String {
        match self {
            Self::ContigNotInDictionary(contig) => thrown(
                USER,
                format!("Contig {contig} not present in reads sequence dictionary"),
            ),
            Self::Malformed(message) => thrown("htsjdk.samtools.SAMFormatException", message),
            Self::PrematureEof {
                expected,
                received,
                file,
            } => thrown(
                "htsjdk.samtools.util.RuntimeEOFException",
                format!(
                    "Premature EOF. Expected {expected} but only received {received}; BinaryCodec \
                     in readmode; file: {file}"
                ),
            ),
            Self::Thrown { class, message } => thrown(class, message),
            Self::Io(message) => thrown(USER, message),
        }
    }
}

impl AsException for crate::permutation::PermutationError {
    fn exception(&self) -> String {
        unmet(self)
    }
}

impl AsException for crate::dragstr::StrLookupError {
    fn exception(&self) -> String {
        thrown(self.class, &self.message)
    }
}

impl AsException for crate::dragen_genotypes::IndelPriorError {
    fn exception(&self) -> String {
        match self {
            Self::Lookup(error) => error.exception(),
            Self::Params(error) => error.exception(),
        }
    }
}

/// A number as `MessageFormat` puts it in Commons Math's messages: grouped, to three decimals.
fn message_number(value: f64) -> String {
    if value.is_nan() {
        return "NaN".to_string();
    }
    if value.is_infinite() {
        return if value.is_sign_positive() {
            "\u{221e}"
        } else {
            "-\u{221e}"
        }
        .to_string();
    }
    let text = format!("{value:.3}");
    let (sign, text) = match text.strip_prefix('-') {
        Some(rest) => ("-", rest),
        None => ("", &text[..]),
    };
    let (whole, decimals) = text.split_once('.').expect("three decimals");
    let mut grouped = String::new();
    for (at, digit) in whole.chars().enumerate() {
        if at > 0 && (whole.len() - at) % 3 == 0 {
            grouped.push(',');
        }
        grouped.push(digit);
    }
    match decimals.trim_end_matches('0') {
        "" => format!("{sign}{grouped}"),
        decimals => format!("{sign}{grouped}.{decimals}"),
    }
}

const COMMONS: &str = "org.apache.commons.math3.exception";

impl AsException for jmath::continued_fraction::ContinuedFractionError {
    fn exception(&self) -> String {
        use jmath::continued_fraction::Divergence;
        match self {
            Self::Diverged { x, kind } => {
                let how = match kind {
                    Divergence::Infinite => {
                        "Continued fraction convergents diverged to +/- infinity"
                    }
                    Divergence::NotANumber => "Continued fraction diverged to NaN",
                };
                let x = message_number(*x);
                format!("{COMMONS}.ConvergenceException: illegal state: {how} for value {x}")
            }
            Self::NotConvergent { max_iterations, x } => format!(
                "{COMMONS}.MaxCountExceededException: illegal state: Continued fraction \
                 convergents failed to converge (in less than {} iterations) for value {}",
                message_number(f64::from(*max_iterations)),
                message_number(*x)
            ),
        }
    }
}

impl AsException for jmath::gamma::GammaError {
    fn exception(&self) -> String {
        match self {
            Self::TooSmall { value, bound } => format!(
                "{COMMONS}.NumberIsTooSmallException: {} is smaller than the minimum ({})",
                message_number(*value),
                message_number(*bound)
            ),
            Self::TooLarge { value, bound } => format!(
                "{COMMONS}.NumberIsTooLargeException: {} is larger than the maximum ({})",
                message_number(*value),
                message_number(*bound)
            ),
            // GATK sets no bound of its own, so this is two billion terms.
            Self::MaxCountExceeded { max } => {
                unmet(format!("a gamma function took more than {max} terms"))
            }
            Self::ContinuedFractionDiverged { infinite, x } => {
                use jmath::continued_fraction::{ContinuedFractionError, Divergence};
                let kind = match infinite {
                    true => Divergence::Infinite,
                    false => Divergence::NotANumber,
                };
                ContinuedFractionError::Diverged { x: *x, kind }.exception()
            }
            Self::NonTerminating => "java.lang.StackOverflowError: null".to_string(),
        }
    }
}

impl AsException for jmath::beta::BetaError {
    fn exception(&self) -> String {
        match self {
            Self::OutOfRange { value, low, high } => format!(
                "{COMMONS}.OutOfRangeException: {} out of [{}, {}] range",
                message_number(*value),
                message_number(*low),
                message_number(*high)
            ),
            Self::TooSmall { value, bound } => jmath::gamma::GammaError::TooSmall {
                value: *value,
                bound: *bound,
            }
            .exception(),
            Self::Gamma(error) => error.exception(),
            Self::ContinuedFraction(error) => error.exception(),
        }
    }
}

impl AsException for jmath::binomial::BinomialError {
    fn exception(&self) -> String {
        match self {
            Self::NegativeTrials(trials) => format!(
                "{COMMONS}.NotPositiveException: number of trials ({})",
                message_number(f64::from(*trials))
            ),
            Self::ProbabilityOutOfRange(value) => probability_out_of_range(*value),
            Self::Beta(error) => error.exception(),
        }
    }
}

fn probability_out_of_range(value: f64) -> String {
    jmath::beta::BetaError::OutOfRange {
        value,
        low: 0.0,
        high: 1.0,
    }
    .exception()
}

impl AsException for jmath::poisson::PoissonError {
    fn exception(&self) -> String {
        match self {
            Self::MeanNotStrictlyPositive(mean) => format!(
                "{COMMONS}.NotStrictlyPositiveException: mean ({})",
                message_number(*mean)
            ),
            Self::ProbabilityOutOfRange(value) => probability_out_of_range(*value),
            Self::Gamma(error) => error.exception(),
        }
    }
}

impl AsException for jmath::combinatorics::CombinatoricsError {
    fn exception(&self) -> String {
        let choose = "for binomial coefficient (n, k), got";
        match self {
            Self::TooLarge { n, k } => format!(
                "{COMMONS}.NumberIsTooLargeException: must have n >= k {choose} k = {}, n = {}",
                message_number(*k as f64),
                message_number(*n as f64)
            ),
            Self::Negative { n } => format!(
                "{COMMONS}.NotPositiveException: must have n >= 0 {choose} n = {}",
                message_number(*n as f64)
            ),
            Self::Overflow { .. } => {
                format!("{COMMONS}.MathArithmeticException: arithmetic exception")
            }
        }
    }
}

impl AsException for crate::beta_binomial::BetaBinomialError {
    fn exception(&self) -> String {
        match self {
            Self::AlphaNotPositive { .. } => {
                thrown(ILLEGAL_ARGUMENT, "alpha must be greater than zero.")
            }
            Self::BetaNotPositive { .. } => {
                thrown(ILLEGAL_ARGUMENT, "beta must be greater than zero.")
            }
            Self::TrialsNegative { .. } => thrown(
                ILLEGAL_ARGUMENT,
                "number of trials must be greater than (or equal to) zero.",
            ),
            Self::SuccessesNegative { .. } => thrown(
                ILLEGAL_ARGUMENT,
                "Number of successes must be greater than or equal to zero.",
            ),
            Self::Beta(error) => error.exception(),
            Self::Combinatorics(error) => error.exception(),
        }
    }
}

impl AsException for crate::strand_artifact_filter::StrandArtifactError {
    fn exception(&self) -> String {
        match (self, self.class(), self.message()) {
            (_, Some(class), Some(message)) => thrown(class, message),
            (Self::BetaBinomial(error), ..) => error.exception(),
            (Self::Combinatorics(error), ..) => error.exception(),
            _ => unreachable!("an error with a class has a message"),
        }
    }
}

impl AsException for crate::slippage_filter::SlippageError {
    fn exception(&self) -> String {
        match (self, self.class(), self.message()) {
            (_, Some(class), Some(message)) => thrown(class, message),
            (Self::Beta(error), ..) => error.exception(),
            _ => thrown(
                crate::java_exception::PORT_LIMITATION,
                "the binomial distribution GATK turns to where the slippage's beta function does \
                 not converge is not reproduced",
            ),
        }
    }
}

/// The JVM's order of a hash map is reproduced up to the bucket where it turns into a tree.
impl AsException for crate::java_hash::HashOrderError {
    fn exception(&self) -> String {
        thrown(crate::java_exception::PORT_LIMITATION, self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::java_exception::PORT_LIMITATION;

    /// `error` as the class and the message a run prints.
    fn said(error: impl AsException) -> (String, String) {
        let text = error.exception();
        let (class, message) = class_and_message(&text).unwrap_or_else(|| panic!("{text:?}"));
        (class.to_string(), message.to_string())
    }

    #[test]
    fn a_number_is_grouped_to_three_decimals() {
        let numbers = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -1234567.5,
            999.0,
            0.0004,
        ];
        assert_eq!(
            numbers.map(message_number),
            ["NaN", "\u{221e}", "-\u{221e}", "-1,234,567.5", "999", "0"]
        );
    }

    #[test]
    fn a_refused_read_is_shown_by_its_message_alone() {
        let refused = crate::reads::ReadsError::Malformed("found: here".to_string());
        assert_eq!(refused.to_string(), "found: here");
    }

    #[test]
    fn a_class_is_of_a_known_package_and_has_no_space() {
        assert_eq!(
            class_and_message("java.lang.X: a: b"),
            Some(("java.lang.X", "a: b"))
        );
        assert_eq!(class_and_message("java.lang.X said: b"), None);
        assert_eq!(class_and_message("Bad input: b"), None);
        assert_eq!(class_and_message("Bad: b"), None);
        assert_eq!(class_and_message("java.lang.X"), None);
    }

    /// Most of these guard a state the callers never leave the engine in, so no run prints them.
    #[test]
    fn each_refusal_has_a_class_and_a_message() {
        use crate::{
            alignment_utils::AlignmentError, allele_fraction_cluster::ShapeError,
            allele_frequency_calculator::AfCalcError, allele_likelihoods::LikelihoodsError,
            allele_mapping::MappingError, assembly_based_caller_utils::FinalizeError,
            assembly_region::RegionError, assembly_region_trimmer::TrimmerError,
            assembly_result_set::ResultSetError, beta_binomial::BetaBinomialError,
            cigar_builder::CigarError, clipping::ClipError, dragen_genotypes::IndelPriorError,
            dragstr::DragstrError, dragstr::StrLookupError, event_map::EventError,
            fragment::FragmentError, genotype_index::GenotypeIndexError,
            haplotype_alignment::HaplotypeCigarError, haplotype_alignment::HaplotypeTrimError,
            java_hash::HashOrderError, pair_hmm_likelihood_engine::LikelihoodEngineError,
            permutation::PermutationError, read_realignment::RealignmentError,
            read_states::ReadStateError, read_threading_assembler::AssemblerError,
            read_threading_graph::junction_trees::JunctionTreeError,
            read_threading_graph::GraphError, reads::ReadsError,
            recalibration_report::RecalibrationReportError, seq_graph::SeqGraphError,
            slippage_filter::SlippageError, strand_artifact_filter::StrandArtifactError,
            variant_context_utils::PileupAlleleError, variant_context_utils::SplitError,
        };
        use jmath::{
            beta::BetaError, binomial::BinomialError, combinatorics::CombinatoricsError,
            continued_fraction::ContinuedFractionError, gamma::GammaError, poisson::PoissonError,
        };
        let text = || "found".to_string();
        let own = [
            said(EventError::NoCigar),
            said(EventError::NoEventMap),
            said(EventError::IndexOutOfBounds),
            said(MappingError::NoEventMap),
            said(HaplotypeTrimError::Missing("location")),
            said(ResultSetError::Unmet("found")),
            said(LikelihoodsError::UnknownSample(text())),
            said(LikelihoodEngineError::InvalidLikelihood(1.0)),
            said(DragstrError::IndexOutOfBounds),
            said(RealignmentError::Unmet("found")),
            said(GraphError::Unmet("found")),
            said(PermutationError::NotStrictlyPositive { k: 0 }),
            said(SeqGraphError::MoreThanOneSink),
            said(GraphError::MoreThanOneSink),
            said(JunctionTreeError::NotFromSource),
            said(GammaError::MaxCountExceeded { max: 1 }),
        ];
        for (class, message) in own {
            assert_eq!(class, PORT_FAILURE, "{message}");
            assert!(message.contains(' ') || message == "found", "{message}");
        }
        let (class, _) = said(SlippageError::FallbackUnmeasured);
        assert_eq!(class, PORT_LIMITATION);
        let (bucket, length) = (1, 9);
        let (class, message) = said(HashOrderError::BucketTreeified { bucket, length });
        assert_eq!(class, PORT_LIMITATION);
        assert!(message.contains("9 entries in bucket 1"), "{message}");

        let allele = || htsjdk_vcf::allele::AlleleError::NullAllele;
        let (value, bound) = (0.0, 1.0);
        let java = [
            said(allele()),
            said(CigarError::Empty),
            said(ClipError::Cigar(CigarError::Empty)),
            said(AlignmentError::EmptySequence),
            said(RegionError::NegativePadding),
            said(AfCalcError::IllegalState(text())),
            said(GenotypeIndexError::OddLengthCounts),
            said(PileupAlleleError::SymbolicReference),
            said(SplitError::OriginalCounts(text())),
            said(HaplotypeCigarError::Builder(CigarError::Empty)),
            said(HaplotypeTrimError::Allele(allele())),
            said(EventError::Allele(allele())),
            said(EventError::UnsupportedOperator('N')),
            said(MappingError::IllegalState(text())),
            said(ResultSetError::IllegalState("found")),
            said(LikelihoodsError::NoAlleles),
            said(RecalibrationReportError::UnknownEventType(text())),
            said(DragstrError::BadInput(text())),
            said(LikelihoodEngineError::NoHaplotypeBases),
            said(RealignmentError::Cigar(CigarError::Empty)),
            said(FragmentError::NoReads),
            said(FinalizeError::Region(RegionError::NegativePadding)),
            said(TrimmerError::BadArgument(text())),
            said(AssemblerError::User(text())),
            said(crate::natural_log_utils::NonFiniteSum),
            said(ReadStateError::Malformed(text())),
            said(ShapeError::Alpha { alpha: 0.0 }),
            said(ReadsError::Malformed(text())),
            said(IndelPriorError::Lookup(StrLookupError {
                class: ILLEGAL_ARGUMENT,
                message: text(),
            })),
            said(IndelPriorError::Params(DragstrError::BadInput(text()))),
            said(ContinuedFractionError::NotConvergent {
                max_iterations: 1,
                x: 0.5,
            }),
            said(GammaError::TooSmall { value, bound }),
            said(BetaError::TooSmall { value, bound }),
            said(BinomialError::NegativeTrials(-1)),
            said(PoissonError::ProbabilityOutOfRange(2.0)),
            said(CombinatoricsError::Negative { n: -1 }),
            said(BetaBinomialError::TrialsNegative { n: -1 }),
            said(StrandArtifactError::BetaBinomial(
                BetaBinomialError::TrialsNegative { n: -1 },
            )),
            said(StrandArtifactError::NumberFormat { input: text() }),
            said(StrandArtifactError::Combinatorics(
                CombinatoricsError::Negative { n: -1 },
            )),
            said(SlippageError::Beta(BetaError::TooSmall { value, bound })),
            said(SlippageError::NonFiniteSum(
                crate::natural_log_utils::NonFiniteSum,
            )),
        ];
        let odd = |(class, message): &&(String, String)| {
            class.starts_with("gatk_rs::") || message.is_empty()
        };
        let odd: Vec<_> = java.iter().filter(odd).collect();
        assert!(odd.is_empty(), "{odd:?}");
    }
}
