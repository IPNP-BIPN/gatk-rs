//! Ported from `org.broadinstitute.hellbender.utils.read.AlignmentUtils` (`createReadAlignedToRef`,
//! `applyCigarToCigar`, `readStartOnReferenceHaplotype`, `appendClippedElementsFromCigarToCigar`)
//! and `AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype` (GATK 4.6.2.0): every read
//! realigned to the reference through the haplotype that explains it best.
//!
//! A read is aligned to its haplotype by Smith-Waterman (soft-clipping overhangs, its own soft
//! clips hard-clipped first), the haplotype's CIGAR against the reference (padded by 1000 matches
//! on the right) is cut from where the read starts, the read-to-haplotype CIGAR is projected
//! through it, the indels are left-aligned against the reference haplotype, and the read's
//! original clips are put back at both ends. A read the aligner cannot place keeps its alignment.
//!
//! The best haplotype breaks likelihood ties by `HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY`: the
//! reference first, then the haplotype with the fewest CIGAR elements.

use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

use crate::alignment_utils::{left_align_indels, trim_cigar_by_bases, AlignmentError};
use crate::allele_likelihoods::AlleleLikelihoods;
use crate::cigar_builder::{CigarBuilder, CigarError};
use crate::clipping::{hard_clip_soft_clipped_bases_cow, ClipError};
use crate::haplotype::Haplotype;
use crate::smith_waterman::{SmithWatermanAligner, SwOverhangStrategy, SwParameters};

/// `AlignmentUtils.HAPLOTYPE_TAG`.
pub const HAPLOTYPE_TAG: &[u8; 2] = b"HC";

/// What the realignment refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RealignmentError {
    Alignment(AlignmentError),
    Cigar(CigarError),
    Clip(ClipError),
    /// `IllegalArgumentException` / `IllegalStateException` / `GATKException`.
    Illegal(String),
}

impl From<AlignmentError> for RealignmentError {
    fn from(e: AlignmentError) -> Self {
        RealignmentError::Alignment(e)
    }
}

impl From<CigarError> for RealignmentError {
    fn from(e: CigarError) -> Self {
        RealignmentError::Cigar(e)
    }
}

/// `new CigarBuilder(true).addAll(elements).make()`.
fn build(elements: impl IntoIterator<Item = CigarElement>) -> Result<Cigar, CigarError> {
    let mut builder = CigarBuilder::new(true);
    for element in elements {
        builder.add(element)?;
    }
    builder.make(false)
}

/// `HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY`: one for the reference, less one for every CIGAR
/// element past the first.
pub fn haplotype_alignment_tiebreaking_priority(haplotype: &Haplotype) -> f64 {
    let reference_term = if haplotype.is_reference() { 1 } else { 0 };
    let cigar_term = haplotype.cigar().map_or(0, |c| 1 - c.elements.len() as i64);
    (reference_term + cigar_term) as f64
}

/// `realignReadsToTheirBestHaplotype` followed by `changeEvidence`: each sample's reads replaced
/// by their realignment, in place.
pub fn realign_reads_to_their_best_haplotype(
    likelihoods: &mut AlleleLikelihoods<BamRecord, Haplotype>,
    ref_haplotype: &Haplotype,
    padded_reference_start: i32,
    aligner: &dyn SmithWatermanAligner,
    parameters: &SwParameters,
) -> Result<(), RealignmentError> {
    let priorities: Vec<f64> = (0..likelihoods.number_of_alleles())
        .map(|a| {
            haplotype_alignment_tiebreaking_priority(likelihoods.get_allele(a).expect("an allele"))
        })
        .collect();
    let ref_bases = ref_haplotype.bases();
    // The bases and the hash code of the haplotypes some read is best explained by.
    let mut chosen: Vec<Option<(Vec<u8>, i32)>> = vec![None; priorities.len()];
    for sample in 0..likelihoods.number_of_samples() {
        for evidence in 0..likelihoods.sample_evidence_count(sample) {
            let best = likelihoods.search_best(sample, evidence, true, Some(&priorities));
            let index = best.allele.ok_or_else(|| {
                RealignmentError::Illegal("no best haplotype for a read".to_string())
            })?;
            let haplotype = likelihoods.get_allele(index).expect("an allele");
            let (bases, hash_code) = &*chosen[index]
                .get_or_insert_with(|| (haplotype.bases(), haplotype.java_hash_code()));
            let realigned = align_to_ref(
                &likelihoods.sample_evidence(sample).expect("a sample")[evidence],
                haplotype,
                bases,
                &ref_bases,
                padded_reference_start,
                aligner,
                parameters,
            )?;
            let Some((start, cigar)) = realigned else {
                continue;
            };
            let read = likelihoods.evidence_mut(sample, evidence);
            read.alignment_start = start;
            read.cigar = cigar;
            if best.is_informative() {
                let hash_code = TagValue::Int(i64::from(*hash_code));
                read.tags.insert(Tag::new(HAPLOTYPE_TAG), hash_code);
            }
        }
    }
    Ok(())
}

/// `createReadAlignedToRef(originalRead, haplotype, refHaplotype, referenceStart, isInformative,
/// aligner, readToHaplotypeSWParameters)`: the start and the CIGAR the read takes, or `None` for a
/// read that cannot be aligned, which keeps its own.
fn align_to_ref(
    original: &BamRecord,
    haplotype: &Haplotype,
    haplotype_bases: &[u8],
    ref_bases: &[u8],
    reference_start: i32,
    aligner: &dyn SmithWatermanAligner,
    parameters: &SwParameters,
) -> Result<Option<(i32, Cigar)>, RealignmentError> {
    if reference_start < 1 {
        return Err(RealignmentError::Illegal(format!(
            "reference start much be >= 1 but got {reference_start}"
        )));
    }
    let haplotype_cigar = haplotype
        .cigar()
        .ok_or_else(|| RealignmentError::Illegal("haplotype without a cigar".to_string()))?;
    let minus_soft_clips =
        hard_clip_soft_clipped_bases_cow(original, None, 0).map_err(RealignmentError::Clip)?;
    let soft_clipped_bases = original.read_bases.len() - minus_soft_clips.read_bases.len();
    let alignment = aligner.align(
        haplotype_bases,
        &minus_soft_clips.read_bases,
        parameters,
        SwOverhangStrategy::SoftClip,
    )?;
    if alignment.alignment_offset == -1 {
        return Ok(None);
    }
    let sw_cigar = build(alignment.cigar.elements.iter().copied())?;
    // `getConsolidatedPaddedCigar(1000)`.
    let padded_haplotype_cigar = build(haplotype_cigar.elements.iter().copied().chain(
        std::iter::once(CigarElement {
            length: 1000,
            op: Op::M,
        }),
    ))?;
    let read_start_on_ref_haplotype =
        read_start_on_reference_haplotype(&padded_haplotype_cigar, alignment.alignment_offset)?;
    let read_start_on_reference =
        reference_start + haplotype.alignment_start_hap_wrt_ref() + read_start_on_ref_haplotype;
    let haplotype_to_ref = trim_cigar_by_bases(
        &padded_haplotype_cigar,
        alignment.alignment_offset,
        padded_haplotype_cigar.read_length() as i32 - 1,
    )?
    .cigar;
    let read_to_ref = apply_cigar_to_cigar(&sw_cigar, &haplotype_to_ref)?;
    let left_aligned = left_align_indels(
        &read_to_ref,
        ref_bases,
        &minus_soft_clips.read_bases,
        read_start_on_ref_haplotype,
    )?;
    let new_start = read_start_on_reference + left_aligned.leading_deletion_bases_removed as i32;
    let new_cigar =
        append_clipped_elements_from_cigar_to_cigar(&left_aligned.cigar, &original.cigar);
    if left_aligned.cigar.read_length() as usize + soft_clipped_bases != original.read_bases.len() {
        return Err(RealignmentError::Illegal(format!(
            "Cigar {} with read length {} != read length {}",
            left_aligned.cigar.to_text(),
            left_aligned.cigar.read_length(),
            original.read_bases.len()
        )));
    }
    Ok(Some((new_start, new_cigar)))
}

/// `readStartOnReferenceHaplotype(haplotypeVsRefCigar, readStartOnHaplotype)`.
fn read_start_on_reference_haplotype(
    haplotype_vs_ref: &Cigar,
    read_start_on_haplotype: i32,
) -> Result<i32, RealignmentError> {
    if read_start_on_haplotype == 0 {
        return Ok(0);
    }
    let mut ref_consumed = 0i32;
    let mut haplotype_consumed = 0i32;
    for element in &haplotype_vs_ref.elements {
        if element.op.consumes_reference_bases() {
            ref_consumed += element.length as i32;
        }
        if element.op.consumes_read_bases() {
            haplotype_consumed += element.length as i32;
        }
        if haplotype_consumed >= read_start_on_haplotype {
            let excess = if element.op.consumes_reference_bases() {
                haplotype_consumed - read_start_on_haplotype
            } else {
                0
            };
            return Ok(ref_consumed - excess);
        }
    }
    Err(RealignmentError::Illegal(
        "Cigar doesn't reach the read start".to_string(),
    ))
}

/// The `CigarPairTransform` classes: `M` covers `M`, `=` and `X`; `I` covers `I` and `S`.
fn class(op: Op) -> Option<char> {
    match op {
        Op::M | Op::Eq | Op::X => Some('M'),
        Op::I | Op::S => Some('I'),
        Op::D => Some('D'),
        _ => None,
    }
}

/// `applyCigarToCigar(firstToSecond, secondToThird)`: the projection, one element at a time.
pub fn apply_cigar_to_cigar(
    first_to_second: &Cigar,
    second_to_third: &Cigar,
) -> Result<Cigar, RealignmentError> {
    let mut builder = CigarBuilder::new(true);
    let (n12, n23) = (
        first_to_second.elements.len(),
        second_to_third.elements.len(),
    );
    let (mut c12, mut c23, mut e12, mut e23) = (0usize, 0usize, 0u32, 0u32);
    while c12 < n12 && c23 < n23 {
        let elt12 = first_to_second.elements[c12];
        let elt23 = second_to_third.elements[c23];
        let (op13, advance12, advance23) = match (class(elt12.op), class(elt23.op)) {
            (Some('M'), Some('M')) => (Some(Op::M), 1, 1),
            (Some('M'), Some('I')) => (Some(Op::I), 1, 1),
            (Some('M'), Some('D')) => (Some(Op::D), 0, 1),
            (Some('D'), Some('M')) => (Some(Op::D), 1, 1),
            (Some('D'), Some('D')) => (Some(Op::D), 0, 1),
            (Some('D'), Some('I')) => (None, 1, 1),
            (Some('I'), Some('M')) => (Some(Op::I), 1, 0),
            (Some('I'), Some('D')) => (Some(Op::I), 1, 0),
            (Some('I'), Some('I')) => (Some(Op::I), 1, 0),
            _ => {
                return Err(RealignmentError::Illegal(format!(
                    "No transformer for operators {:?} and {:?}",
                    elt12.op, elt23.op
                )))
            }
        };
        if let Some(op) = op13 {
            builder.add(CigarElement { length: 1, op })?;
        }
        e12 += advance12;
        e23 += advance23;
        if e12 == elt12.length {
            c12 += 1;
            e12 = 0;
        }
        if e23 == elt23.length {
            c23 += 1;
            e23 = 0;
        }
    }
    Ok(builder.make(false)?)
}

/// `appendClippedElementsFromCigarToCigar`: the original's leading and trailing clips around the
/// new CIGAR.
fn append_clipped_elements_from_cigar_to_cigar(new: &Cigar, original: &Cigar) -> Cigar {
    let elements = &original.elements;
    let mut first = 0usize;
    let mut last = elements.len() - 1;
    let is_clip = |op: Op| matches!(op, Op::S | Op::H);
    let mut out = Vec::new();
    while is_clip(elements[first].op) && first != last {
        out.push(elements[first]);
        first += 1;
    }
    out.extend(new.elements.iter().copied());
    let mut tail = Vec::new();
    while is_clip(elements[last].op) && first != last {
        tail.push(elements[last]);
        last -= 1;
    }
    tail.reverse();
    out.extend(tail);
    Cigar::new(out)
}
