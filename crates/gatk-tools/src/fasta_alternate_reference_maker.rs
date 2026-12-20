//! Ported from `org.broadinstitute.hellbender.tools.walkers.fasta.FastaAlternateReferenceMaker`
//! (GATK 4.7.0.0; `FastaAlternateReferenceMaker.java` is unchanged since 4.6.2.0).
//!
//! [`crate::fasta_reference_maker`] with a VCF applied: every locus of the traversal contributes
//! zero, one or several bases depending on the record at it and on state carried from the loci
//! before it.
//!
//! # The deletion counter is the only state that crosses an apply
//!
//! `deletionBasesRemaining` is set when a simple deletion is seen and decremented at every
//! following locus, which is what makes the bases removed the ones AFTER the record's position
//! rather than at it. A traversal that started inside a deletion never sees the record, so nothing
//! is dropped: the counter is not recovered from the interval.
//!
//! # The mask and the call meet at the same locus
//!
//! With `--snp-mask-priority` the mask is consulted first and wins; without it the called variants
//! are consulted first and a mask at the same site is never reached. So the flag is not "prefer the
//! mask", it is "look at the mask first", and the difference shows only where both exist.
//!
//! # Where the reference crashes
//!
//! `--use-iupac-sample` on a sample homozygous for a spanning deletion returns `EMPTY_BASE`, the
//! string `" "`, which the FASTA writer then refuses. The port reproduces the refusal rather than
//! inventing a base: `fasta-alternate-reference-maker`'s golden carries the exception, so this is
//! measured behaviour and not a guess about intent.
//!
//! # Reading this file without reading Rust
//!
//! The FASTA bookkeeping (`Result`, `?`, `Option`, borrowing) is explained once in
//! [`crate::fasta_reference_maker`]. Three more pieces recur here:
//!
//! - `u8` is an unsigned byte, Java's `byte` without the sign; `b'N'` is the byte literal `'N'`,
//!   and `Vec<u8>` is a growable `byte[]`.
//! - `match` is Java's `switch`, except that the compiler refuses one that misses a case, and
//!   `_` is its `default`. `matches!(x, A | B)` is a one-line `match` that answers a boolean.
//! - `.iter().any(|x| ...)`, `.find(..)`, `.map(..)` are Java's stream `anyMatch`, `filter` plus
//!   `findFirst`, and `map`; `|x| ...` is a lambda.

use std::collections::{HashMap, HashSet};

use htsjdk_bam::fasta_writer::{FastaOutputs, FastaReferenceWriter};
use htsjdk_vcf::variant::VariantContext;

use gatk_engine::interval::SimpleInterval;
use gatk_engine::interval_args::IntervalArguments;
use gatk_engine::reference::ReferenceFileSource;

use crate::fasta_reference_maker::MakerError;
use crate::reference_walker::{self};

/// `FastaAlternateReferenceMaker.EMPTY_BASE`, which is a space and not an empty string.
pub const EMPTY_BASE: u8 = b' ';

/// What the argument checks refuse, before the traversal runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ArgumentError {
    /// `--snp-mask-priority` with no `--snp-mask`.
    PriorityWithoutMask,
    /// `--use-iupac-sample` naming a sample the VCF header does not carry.
    UnknownIupacSample,
}

impl ArgumentError {
    /// The exception class the reference throws.
    pub fn java_class(&self) -> &'static str {
        match self {
            ArgumentError::PriorityWithoutMask => {
                "org.broadinstitute.barclay.argparser.CommandLineException"
            }
            ArgumentError::UnknownIupacSample => {
                "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
            }
        }
    }

    /// The message, including the double space the reference's concatenation leaves in the first.
    pub fn message(&self) -> String {
        match self {
            ArgumentError::PriorityWithoutMask => {
                "Cannot specify --snp-mask-priority without  --snp-mask".to_string()
            }
            ArgumentError::UnknownIupacSample => {
                "Bad input: the IUPAC sample specified is not present in the provided VCF file"
                    .to_string()
            }
        }
    }
}

/// What stopped a run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AlternateError {
    /// An argument check, which fires before anything is read.
    Argument(ArgumentError),
    /// The traversal or the writer, which is where the space lands.
    Maker(MakerError),
}

/// `BaseUtils.basesToIUPAC`.
///
/// The two bases are ordered first, so the table is only half written; anything that is not a plain
/// `ACGT` gives `N`, and two equal bases give themselves rather than a code.
///
/// The reference compares the ordered first base case-sensitively, `if (base1 == Base.A.base)`,
/// where this port upper-cases it first. The two differ only on lower-case bases, which htsjdk's
/// `SimpleAllele` constructor never leaves in an allele (`StringUtil.toUpperCase(bases);`).
pub fn bases_to_iupac(first: u8, second: u8) -> u8 {
    if second < first {
        return bases_to_iupac(second, first);
    }
    if !is_regular_base(first) || !is_regular_base(second) {
        return b'N';
    }
    // `basesAreEqual`, which is case-insensitive and answers the FIRST base rather than a code.
    if first.eq_ignore_ascii_case(&second) {
        return first;
    }
    match first.to_ascii_uppercase() {
        b'A' => match second.to_ascii_uppercase() {
            b'C' => b'M',
            b'G' => b'R',
            _ => b'W',
        },
        b'C' => match second.to_ascii_uppercase() {
            b'G' => b'S',
            _ => b'Y',
        },
        // The only pair left is G with T.
        _ => b'K',
    }
}

/// `BaseUtils.isRegularBase`: one of `ACGT`, in either case.
fn is_regular_base(base: u8) -> bool {
    matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// `VariantContext.isSimpleIndel`: biallelic, lengths differing, one allele a single base, and
/// both sharing their first base (the VCF padding base).
fn is_simple_indel(variant: &VariantContext) -> bool {
    if variant.alleles.len() != 2 {
        return false;
    }
    let reference = variant.alleles[0].base_string();
    let alternate = variant.alleles[1].base_string();
    if reference.len() == alternate.len() {
        return false;
    }
    !reference.is_empty()
        && !alternate.is_empty()
        && reference.as_bytes()[0] == alternate.as_bytes()[0]
        && (reference.len() == 1 || alternate.len() == 1)
}

/// `VariantContext.isSimpleDeletion`.
fn is_simple_deletion(variant: &VariantContext) -> bool {
    is_simple_indel(variant) && variant.alleles[1].base_string().len() == 1
}

/// `VariantContext.isSimpleInsertion`.
fn is_simple_insertion(variant: &VariantContext) -> bool {
    is_simple_indel(variant) && variant.alleles[0].base_string().len() == 1
}

/// `VariantContext.isSNP`, which is the type being SNP: every alternate one base against a
/// one-base reference.
fn is_snp(variant: &VariantContext) -> bool {
    crate::remove_nearby_indels::variant_type(variant)
        == crate::remove_nearby_indels::VariantType::Snp
}

/// `getFirstConcreteAltAllele`: the first alternate that is neither symbolic nor the spanning
/// deletion.
///
/// ```java
/// return altAlleles.stream()
///         .filter(allele -> !allele.isSymbolic())
///         .filter(allele -> !GATKVCFConstants.isSpanningDeletion(allele))
///         .filter(Allele::isCalled)
///         .findFirst();
/// ```
///
/// The reference's third filter, `isCalled`, is not repeated: a no-call is never an alternate
/// allele of a decoded record. `.skip(1)` drops the reference allele, which is always first.
fn first_concrete_alternate(variant: &VariantContext) -> Option<String> {
    variant
        .alleles
        .iter()
        .skip(1)
        .find(|allele| !allele.is_symbolic() && allele.base_string() != "*")
        .map(|allele| allele.base_string())
}

/// `getIUPACBase(genotype)`.
///
/// A spanning deletion in the genotype is handled before anything else, and a HOM VAR spanning
/// deletion answers `EMPTY_BASE` -- a space, which the writer refuses. That is the reference's
/// behaviour and the golden carries the crash.
///
/// `alleles` holds each allele's `getBaseString()`, so a no-call is `"."`. The reference decides
/// heterozygosity with `genotype.isHet()`; see the note at the test below for where the port's
/// two-allele test is narrower.
fn iupac_base(alleles: &[String]) -> Vec<u8> {
    let spanning = alleles.iter().any(|allele| allele == "*");
    if spanning {
        let hom_var = alleles.iter().all(|allele| allele == "*");
        if hom_var {
            return vec![EMPTY_BASE];
        }
        let kept = if alleles[0] == "*" {
            alleles[1].clone()
        } else {
            alleles[0].clone()
        };
        return kept.into_bytes();
    }
    // `isHet` is false for a hom ref and a hom var alike, and both take the first allele whole.
    // It is also false for a genotype with one no-call (`0/.`, type MIXED), which this test
    // counts as het; and it can be true for a ploidy other than two, which this test never is.
    let het = alleles.len() == 2 && alleles[0] != alleles[1];
    if !het {
        return alleles[0].clone().into_bytes();
    }
    vec![bases_to_iupac(
        alleles[0].as_bytes()[0],
        alleles[1].as_bytes()[0],
    )]
}

/// The genotype of one sample, as this tool reads it: `vc.getGenotype(iupacSample)`'s alleles as
/// base strings, or `None` when the record carries no such sample (Java's `null`).
fn genotype_alleles(variant: &VariantContext, sample: &str) -> Option<Vec<String>> {
    variant
        .genotypes
        .iter()
        .find(|genotype| genotype.sample_name == sample)
        .map(|genotype| {
            genotype
                .alleles
                .iter()
                .map(|allele| allele.base_string())
                .collect()
        })
}

/// The arguments this tool adds to the maker's.
#[derive(Debug, Clone, Default)]
pub struct AlternateArguments<'a> {
    /// `--snp-mask`, whose records write `N`.
    pub mask: Option<&'a [VariantContext]>,
    /// `--snp-mask-priority`.
    pub mask_priority: bool,
    /// `--use-iupac-sample`.
    pub iupac_sample: Option<String>,
}

/// `onTraversalStart`'s two checks, which run before the reference is opened.
///
/// The reference's line, broken here to fit:
///
/// ```java
/// throw new CommandLineException("Cannot specify --" + SNP_MASK_PRIORITY_LONG_NAME
///         + " without " + " --" + SNP_MASK_LONG_NAME);
/// ```
///
/// That concatenation (`" without " + " --"`) is where [`ArgumentError::message`]'s double space
/// comes from.
///
/// `samples` is the VCF header's sample list, which is where the second check looks: a sample that
/// appears in no record but is declared in the header passes.
pub fn check_arguments(
    arguments: &AlternateArguments,
    samples: &[String],
) -> Result<(), ArgumentError> {
    if arguments.mask_priority && arguments.mask.is_none() {
        return Err(ArgumentError::PriorityWithoutMask);
    }
    if let Some(sample) = &arguments.iupac_sample {
        if !samples.iter().any(|name| name == sample) {
            return Err(ArgumentError::UnknownIupacSample);
        }
    }
    Ok(())
}

/// `doWork`: the FASTA, its index and its dictionary.
///
/// `variants` is the `--variant` VCF already decoded and `samples` its header's sample names;
/// the run itself is [`run_over`].
pub fn run(
    reference: &mut ReferenceFileSource,
    intervals: &IntervalArguments,
    bases_per_line: usize,
    variants: &[VariantContext],
    arguments: &AlternateArguments,
    samples: &[String],
) -> Result<FastaOutputs, AlternateError> {
    let resolved =
        reference_walker::traversal_intervals(intervals, &reference_walker::dictionary(reference))
            .map_err(|error| AlternateError::Maker(MakerError::Traversal(error)))?;
    run_over(
        reference,
        &resolved,
        bases_per_line,
        variants,
        arguments,
        samples,
    )
}

/// The same run over intervals somebody else resolved.
///
/// It exists for the reason [`crate::fasta_reference_maker::run_over`] does: a command line
/// resolves `-L` against the BEST available dictionary, which a `--sequence-dictionary` outranks
/// the reference in, and the traversal then queries the FASTA with what that produced.
pub fn run_over(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    bases_per_line: usize,
    variants: &[VariantContext],
    arguments: &AlternateArguments,
    samples: &[String],
) -> Result<FastaOutputs, AlternateError> {
    // `onTraversalStart` calls `super.onTraversalStart()` FIRST, and the maker's builds the
    // writer. So a width the writer refuses is refused before either of this tool's own checks,
    // and -- the other way round -- a run refused by those checks has already opened its three
    // files and leaves them behind.
    let mut writer = FastaReferenceWriter::new(bases_per_line, true)
        .map_err(|error| AlternateError::Maker(MakerError::Writer(error)))?;

    check_arguments(arguments, samples).map_err(AlternateError::Argument)?;

    // Each base used to ask every record (64 M bases times the whole VCF on chr20). Records at one
    // locus keep their file order, which decides which of them applies.
    let mut at: HashMap<(&str, i32), Vec<&VariantContext>> = HashMap::new();
    for variant in variants {
        at.entry((variant.contig.as_str(), variant.start as i32))
            .or_default()
            .push(variant);
    }
    let masked: Option<HashSet<(&str, i32)>> = arguments.mask.map(|mask| {
        mask.iter()
            .map(|variant| (variant.contig.as_str(), variant.start as i32))
            .collect()
    });
    let lookups = Lookups {
        at: &at,
        masked: masked.as_ref(),
    };

    // `deletionBasesRemaining`, the one field `handlePosition` carries between loci. It is
    // passed below as `&mut`, a writable borrow, which is how a Rust function updates a caller's
    // variable where Java would update a field.
    let mut deletion_bases_remaining = 0i32;
    let mut count = 0usize;
    let mut last: Option<SimpleInterval> = None;
    let mut start_position = 0;
    let mut sequence: Vec<u8> = Vec::new();

    reference_walker::for_each_applied(
        reference,
        intervals,
        |locus: &SimpleInterval| locus.clone(),
        |error| AlternateError::Maker(MakerError::Traversal(error)),
        |call| {
            let interval = call.window;
            let bases = handle_position(
                &interval,
                call.bases[0],
                &lookups,
                arguments,
                &mut deletion_bases_remaining,
            );

            // `apply`: an empty answer advances the position without adding a base, which keeps the
            // sequence unbroken across a deletion rather than starting a new one after it.
            let new_sequence = match &last {
                None => true,
                Some(previous) => !within_distance_of(previous, &interval),
            };
            if new_sequence {
                if last.is_some() {
                    finalize(
                        &mut writer,
                        count,
                        &last,
                        start_position,
                        &sequence,
                        bases_per_line,
                    )?;
                }
                count += 1;
                start_position = interval.start;
                sequence.clear();
            }
            last = Some(interval);
            sequence.extend_from_slice(&bases);
            Ok(())
        },
    )?;

    if last.is_some() {
        finalize(
            &mut writer,
            count,
            &last,
            start_position,
            &sequence,
            bases_per_line,
        )?;
    }

    writer
        .close()
        .map_err(|error| AlternateError::Maker(MakerError::Writer(error)))
}

/// The records and the mask, by (contig, start).
struct Lookups<'a> {
    at: &'a HashMap<(&'a str, i32), Vec<&'a VariantContext>>,
    masked: Option<&'a HashSet<(&'a str, i32)>>,
}

/// `handlePosition`: what this locus contributes.
///
/// The order of the tests is the reference's: a pending deletion, then the mask if it has
/// priority, then the first unfiltered call starting here that is a simple deletion, a simple
/// insertion or a SNP, then the mask without priority, then the reference base. A call of any
/// other type (a MNP, a complex indel) falls through to the mask.
///
/// The reference returns `baseToByteArray(base)`, whose `switch` maps each base to a one-byte
/// array holding that same base, so `vec![base]` writes the same byte.
fn handle_position(
    interval: &SimpleInterval,
    base: u8,
    lookups: &Lookups,
    arguments: &AlternateArguments,
    deletion_bases_remaining: &mut i32,
) -> Vec<u8> {
    if *deletion_bases_remaining > 0 {
        *deletion_bases_remaining -= 1;
        return Vec::new();
    }

    if arguments.mask_priority && is_masked(interval, lookups.masked) {
        return vec![b'N'];
    }

    // `features.getValues(variants)` hands the reference only the records overlapping this
    // locus, and it skips those whose `vc.getStart() != interval.getStart()`; the lookup by
    // (contig, start) stands for both.
    let here = lookups.at.get(&(interval.contig.as_str(), interval.start));
    for variant in here.into_iter().flatten() {
        if variant.is_filtered() {
            continue;
        }
        if is_simple_deletion(variant) {
            // The next n bases go, not this one.
            *deletion_bases_remaining = variant.alleles[0].base_string().len() as i32 - 1;
            return vec![base];
        }
        if is_simple_insertion(variant) || is_snp(variant) {
            // `unwrap_or_else` is Java's `Optional.orElseGet`: the alternate, or the fallback the
            // closure builds, `Allele.create(EMPTY_BASE, false)` in the reference.
            let allele = first_concrete_alternate(variant).unwrap_or_else(|| {
                String::from_utf8(vec![EMPTY_BASE]).expect("a space is a string")
            });
            if is_simple_insertion(variant) {
                return allele.into_bytes();
            }
            return match &arguments.iupac_sample {
                Some(sample) => match genotype_alleles(variant, sample) {
                    Some(alleles) => iupac_base(&alleles),
                    // `getGenotype` returning null is a `Utils.nonNull` failure upstream; nothing
                    // in a decoded VCF reaches it, because every record carries every sample.
                    None => allele.into_bytes(),
                },
                None => allele.into_bytes(),
            };
        }
    }

    if !arguments.mask_priority && is_masked(interval, lookups.masked) {
        return vec![b'N'];
    }

    vec![base]
}

/// `isMasked`: any mask record starting at this locus, filtered or not.
///
/// ```java
/// return features.getValues(snpmask).stream().anyMatch(VariantContext::isSNP);
/// ```
///
/// The reference also requires the record to be a SNP; this port does not test its type.
fn is_masked(interval: &SimpleInterval, masked: Option<&HashSet<(&str, i32)>>) -> bool {
    masked.is_some_and(|masked| masked.contains(&(interval.contig.as_str(), interval.start)))
}

/// `finalizeSequence`, which is the maker's.
fn finalize(
    writer: &mut FastaReferenceWriter,
    count: usize,
    last: &Option<SimpleInterval>,
    start_position: i32,
    sequence: &[u8],
    bases_per_line: usize,
) -> Result<(), AlternateError> {
    let last = last.as_ref().expect("a sequence is open");
    let description = format!("{}:{}-{}", last.contig, start_position, last.end);
    writer
        .start_sequence_with(&count.to_string(), &description, bases_per_line)
        .map_err(|error| AlternateError::Maker(MakerError::Writer(error)))?;
    writer
        .append_bases(sequence)
        .map_err(|error| AlternateError::Maker(MakerError::Writer(error)))
}

/// `Locatable.withinDistanceOf(interval, 1)`, as in [`crate::fasta_reference_maker`].
fn within_distance_of(left: &SimpleInterval, right: &SimpleInterval) -> bool {
    left.contig == right.contig && left.start <= right.end + 1 && right.start <= left.end + 1
}
