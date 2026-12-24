//! Ported from `org.broadinstitute.hellbender.tools.walkers.fasta.FastaAlternateReferenceMaker`
//! (GATK 4.6.2.0).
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

use std::collections::{BTreeMap, HashMap};
use std::io::Write;

use htsjdk_bam::fasta_writer::FastaOutputs;
use htsjdk_vcf::genotypes_context::GenotypeError;
use htsjdk_vcf::variant::{Genotype, VariantContext};

use gatk_engine::interval::SimpleInterval;
use gatk_engine::interval_args::IntervalArguments;
use gatk_engine::reference::ReferenceFileSource;

use crate::fasta_reference_maker::{self as maker, MakerError};
use crate::fasta_writer::FastaWriter;
use crate::reference_walker;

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

/// `VariantContext.isSimpleIndel`.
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
    let het = alleles.len() == 2 && alleles[0] != alleles[1];
    if !het {
        return alleles[0].clone().into_bytes();
    }
    vec![bases_to_iupac(
        alleles[0].as_bytes()[0],
        alleles[1].as_bytes()[0],
    )]
}

/// The genotype of one sample, as this tool reads it.
fn genotype_alleles(
    variant: &VariantContext,
    sample: &str,
) -> Result<Option<Vec<String>>, GenotypeError> {
    let genotypes = variant.genotypes.try_get()?;
    let named = |genotype: &&Genotype| genotype.sample_name == sample;
    Ok(genotypes.iter().find(named).map(|genotype| {
        (genotype.alleles.iter())
            .map(|allele| allele.base_string())
            .collect()
    }))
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
    check_arguments(arguments, samples).map_err(AlternateError::Argument)?;
    let mut sites = Sites::default();
    for variant in variants {
        (sites.call(variant, arguments.iupac_sample.as_deref()))
            .expect("genotypes parsed with their records");
    }
    for variant in arguments.mask.into_iter().flatten() {
        sites.mask(variant);
    }
    let mut fasta = Vec::new();
    let outputs = run_over(
        reference,
        &resolved,
        bases_per_line,
        &sites,
        arguments.mask_priority,
        &mut fasta,
    )?;
    Ok(FastaOutputs { fasta, ..outputs })
}

/// What the called variants and the mask say of each locus, by contig and position.
#[derive(Default)]
pub struct Sites {
    at: HashMap<String, BTreeMap<i32, Site>>,
}

#[derive(Default)]
struct Site {
    /// The first record there that the tool applies, in the file's order.
    change: Option<Change>,
    /// `isMasked`: any SNP of the mask there, filtered or not.
    masked: bool,
}

enum Change {
    /// The next bases go, not this one.
    Delete(i32),
    Write(Vec<u8>),
    /// The alleles of the `--use-iupac-sample` genotype.
    Genotype(Vec<String>),
}

impl Sites {
    fn site(&mut self, variant: &VariantContext) -> &mut Site {
        if !self.at.contains_key(&variant.contig) {
            self.at.insert(variant.contig.clone(), BTreeMap::new());
        }
        let contig = self.at.get_mut(&variant.contig).expect("just inserted");
        contig.entry(variant.start as i32).or_default()
    }

    /// The next record of `--variant`, refused when the genotype it is read for does not parse.
    pub fn call(
        &mut self,
        variant: &VariantContext,
        iupac_sample: Option<&str>,
    ) -> Result<(), GenotypeError> {
        if variant.is_filtered() {
            return Ok(());
        }
        let change = if is_simple_deletion(variant) {
            Change::Delete(variant.alleles[0].base_string().len() as i32 - 1)
        } else if is_simple_insertion(variant) || is_snp(variant) {
            // `getGenotype` returning null is a `Utils.nonNull` failure upstream; nothing in a
            // decoded VCF reaches it, because every record carries every sample.
            let genotype = match iupac_sample.filter(|_| !is_simple_insertion(variant)) {
                Some(sample) => genotype_alleles(variant, sample)?,
                None => None,
            };
            match genotype {
                Some(alleles) => Change::Genotype(alleles),
                None => Change::Write(
                    first_concrete_alternate(variant)
                        .map_or_else(|| vec![EMPTY_BASE], String::into_bytes),
                ),
            }
        } else {
            return Ok(());
        };
        self.site(variant).change.get_or_insert(change);
        Ok(())
    }

    /// The next record of `--snp-mask`.
    pub fn mask(&mut self, variant: &VariantContext) {
        if is_snp(variant) {
            self.site(variant).masked = true;
        }
    }
}

/// The same run over intervals somebody else resolved, the FASTA going to `out`.
///
/// It exists for the reason [`crate::fasta_reference_maker::run_over`] does: a command line
/// resolves `-L` against the BEST available dictionary, which a `--sequence-dictionary` outranks
/// the reference in, and the traversal then queries the FASTA with what that produced.
pub fn run_over(
    reference: &mut ReferenceFileSource,
    intervals: &[SimpleInterval],
    bases_per_line: usize,
    sites: &Sites,
    mask_priority: bool,
    out: impl Write,
) -> Result<FastaOutputs, AlternateError> {
    let mut writer = FastaWriter::new(out, bases_per_line).map_err(AlternateError::Maker)?;
    let mut deletion_bases_remaining = 0;
    for (index, sequence) in maker::sequences(intervals).enumerate() {
        writer
            .start(&(index + 1).to_string(), &maker::description(sequence))
            .map_err(AlternateError::Maker)?;
        reference_walker::for_each_run(
            reference,
            sequence,
            maker::unread,
            |contig, start, bases| {
                append_run(
                    &mut writer,
                    sites.at.get(contig),
                    mask_priority,
                    &mut deletion_bases_remaining,
                    start,
                    bases,
                )
            },
        )
        .map_err(AlternateError::Maker)?;
    }
    writer.close().map_err(AlternateError::Maker)
}

/// `handlePosition` at each locus of `bases`, the first of which is `start`. One that no record
/// starts at contributes its own base, unless a deletion before it took it.
fn append_run<W: Write>(
    writer: &mut FastaWriter<W>,
    sites: Option<&BTreeMap<i32, Site>>,
    mask_priority: bool,
    deletion_bases_remaining: &mut i32,
    start: i32,
    bases: &[u8],
) -> Result<(), MakerError> {
    let mut rest = bases;
    let mut at = start;
    let end = start + bases.len() as i32;
    for (&position, site) in sites.into_iter().flat_map(|sites| sites.range(start..end)) {
        let (before, from_here) = rest.split_at((position - at) as usize);
        writer.append(undeleted(before, deletion_bases_remaining))?;
        let (here, after) = from_here.split_at(1);
        (rest, at) = (after, position + 1);
        if undeleted(here, deletion_bases_remaining).is_empty() {
            continue;
        }
        match &site.change {
            _ if site.masked && mask_priority => writer.append(b"N"),
            Some(Change::Delete(following)) => {
                *deletion_bases_remaining = *following;
                writer.append(here)
            }
            Some(Change::Write(allele)) => writer.append(allele),
            Some(Change::Genotype(alleles)) => writer.append(&iupac_base(alleles)),
            // The site is the mask's alone.
            None => writer.append(b"N"),
        }?;
    }
    writer.append(undeleted(rest, deletion_bases_remaining))
}

/// `bases` less those the last deletion still takes.
fn undeleted<'a>(bases: &'a [u8], deletion_bases_remaining: &mut i32) -> &'a [u8] {
    let taken = bases.len().min(*deletion_bases_remaining as usize);
    *deletion_bases_remaining -= taken as i32;
    &bases[taken..]
}
