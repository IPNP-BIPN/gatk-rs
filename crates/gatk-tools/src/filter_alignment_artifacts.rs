//! `FilterAlignmentArtifacts`: whether a variant is an artefact of alignment.
//!
//! For each call, the reads that support it and their mates, finalized as the Mutect2 assembler
//! finalizes a region; the consensus of their pileups, one unitig for each run of contiguous loci;
//! each unitig realigned with BWA-MEM, every alignment of it kept; the joint alignments, in which
//! every unitig lands near the others on one strand; and the filter, when the best of those is on
//! another contig or hardly better than the next.
//!
//! GATK also assembles those reads and runs the PairHMM over the haplotypes, for `--bam-output`
//! alone: the unitigs come from the pileups and not from the graph. Nothing closes that writer, so
//! nothing of the haplotypes reaches the file, and none of it is done here.

use gatk_engine::caller_errors::AsException;
use std::collections::HashSet;

use gatk_engine::assembly_based_caller_utils::{finalize_region, FinalizeArguments};
use gatk_engine::assembly_region::{AssemblyRegion, RegionError};
use gatk_engine::interval::SimpleInterval;
use gatk_engine::java_hash::JavaHashMap;
use gatk_engine::locus_iterator::{Contexts, LocusIteratorOptions};
use gatk_engine::read_states::{DownsamplingInfo, ReadStateError, ReadStateManager};
use gatk_engine::read_utils::{self, READ_INDEX_NOT_FOUND};
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::variant::{Value, VariantContext};

use crate::bwa_aligner::ContigAligner;
use crate::gvcf_blocks::put_attribute;
use crate::main_entry::{Thrown, PORT_LIMITATION};

/// `MIN_UNITIG_LENGTH`: a unitig has to be longer.
const MIN_UNITIG_LENGTH: usize = 30;
/// `ASSEMBLY_PADDING`.
const ASSEMBLY_PADDING: i32 = 50;

/// One variant, reduced to what `supportsVariant` reads off it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Variant {
    pub start: i32,
    pub reference: Vec<u8>,
    /// A symbolic allele has no bases, as its `length()` of 0 says.
    pub alternates: Vec<Vec<u8>>,
}

impl From<&VariantContext> for Variant {
    fn from(record: &VariantContext) -> Self {
        Variant {
            start: record.start as i32,
            reference: record.reference().base_string().into_bytes(),
            alternates: (record.alternate_alleles().iter())
                .map(|allele| allele.base_string().into_bytes())
                .collect(),
        }
    }
}

impl Variant {
    /// `isSNP`: every alternate the same single base length as the reference.
    pub fn is_snp(&self) -> bool {
        self.reference.len() == 1
            && !self.alternates.is_empty()
            && self.alternates.iter().all(|allele| allele.len() == 1)
    }
}

fn might_support_deletion(operator: Op) -> bool {
    operator == Op::D || operator == Op::S
}

fn might_support_insertion(operator: Op) -> bool {
    operator == Op::I || operator == Op::S
}

/// `RealignmentEngine.supportsVariant`.
///
/// A SNP is matched by BASES from the offset the coordinate maps to, and a coordinate that fell in
/// a deletion never supports one. An indel is matched by CIGAR OPERATOR instead, because indel
/// representation is not unique.
///
/// The indel walk keeps a running sum of element lengths and compares it against the variant's
/// offset. The sum is advanced ONLY when the element is outside the tolerance, so as soon as one
/// element is within it the sum freezes and every element after it is treated as being at the
/// variant, however far away it really is.
pub fn supports_variant(read: &BamRecord, variant: &Variant, indel_start_tolerance: i32) -> bool {
    let (position, operator) = read_utils::read_index_for_read(read, variant.start);
    if position == READ_INDEX_NOT_FOUND || variant.is_snp() && operator == Some(Op::D) {
        return false;
    }
    let variant_position = position as usize;

    for allele in &variant.alternates {
        let reference_length = variant.reference.len();
        if allele.len() == reference_length {
            // A SNP or an MNP: the read's bases from the offset, truncated at its end.
            let bases = &read.read_bases;
            let end = (variant_position + allele.len()).min(bases.len());
            if variant_position <= end && bases[variant_position..end] == allele[..] {
                return true;
            }
        } else {
            let is_deletion = allele.len() < reference_length;
            let mut read_position: i32 = 0;
            for element in &read.cigar.elements {
                if (read_position - variant_position as i32).abs() <= indel_start_tolerance {
                    if (is_deletion && might_support_deletion(element.op))
                        || (!is_deletion && might_support_insertion(element.op))
                    {
                        return true;
                    }
                    // The sum is NOT advanced here, which is the whole of the quirk.
                } else {
                    read_position += element.length as i32;
                }
            }
        }
    }
    false
}

/// `makeAssemblyRegionFromVariantReads`: of the reads of the call's group, those named like one
/// that supports it, over the window they cover and 50 bases around.
///
/// `reads` holds the reads over each call of the group in turn, so one over two of them is there
/// twice, and counts twice in the consensus.
fn variant_region(
    reads: &[BamRecord],
    variant: &VariantContext,
    indel_start_tolerance: i32,
    header: &SamHeader,
) -> Result<AssemblyRegion, RegionError> {
    let call = Variant::from(variant);
    let names: HashSet<&str> = (reads.iter())
        .filter(|read| supports_variant(read, &call, indel_start_tolerance))
        .map(|read| read.read_name.as_str())
        .collect();
    let mut chosen: Vec<&BamRecord> = (reads.iter())
        .filter(|read| names.contains(read.read_name.as_str()))
        .collect();
    chosen.sort_by_key(|read| read_utils::start(read));
    let start = chosen.first().map(|read| read_utils::start(read));
    let end = chosen.iter().map(|read| read_utils::end(read)).max();
    // The window is cut at the contig's start and not at its end, where the region then refuses it.
    let window = SimpleInterval {
        contig: variant.contig.clone(),
        start: (start.unwrap_or(variant.start as i32) - ASSEMBLY_PADDING).max(1),
        end: end.unwrap_or(variant.stop as i32) + ASSEMBLY_PADDING,
    };
    let mut region = AssemblyRegion::with_padding(window, true, 0, header)?;
    region.add_all(chosen.into_iter().cloned().collect(), header)?;
    Ok(region)
}

/// `getUnitigs`: the consensus of the reads' pileups, a unitig for each run of contiguous loci.
///
/// A locus gives its commonest base, and after it the commonest insertion when more than half of
/// its reads have one, unless deletions make up half of it. Halves are integer divisions, so a
/// locus only one read covers gives nothing.
pub fn unitigs(
    reads: &[BamRecord],
    header: &SamHeader,
    samples: &[String],
) -> Result<Vec<Vec<u8>>, ReadStateError> {
    let samples: Vec<Option<String>> = samples.iter().cloned().map(Some).collect();
    let states = ReadStateManager::new(samples.clone(), DownsamplingInfo::NONE)?;
    let options = LocusIteratorOptions::default();
    let mut contexts = Contexts::new(reads, samples, header, options, states, &|_| true);
    let mut unitigs: Vec<Vec<u8>> = Vec::new();
    let mut last = None;
    while let Some(context) = contexts.next().transpose()? {
        if last != Some(context.position - 1) {
            unitigs.push(Vec::new());
        }
        last = Some(context.position);
        let unitig = unitigs.last_mut().expect("the locus opened one");
        let pileup = &context.pileup;
        let half = pileup.size() / 2;
        if pileup.number_of_elements(|element| element.is_deletion()) < half {
            // `MathUtils.maxElementIndex`, the first of equals.
            let counts = pileup.base_counts();
            let best = (1..4).fold(0, |best, i| if counts[i] > counts[best] { i } else { best });
            unitig.push(b"ACGT"[best]);
            let inserted: Vec<String> = (pileup.elements.iter())
                .filter_map(|element| element.bases_of_immediately_following_insertion())
                .map(|bases| String::from_utf8_lossy(&bases).into_owned())
                .collect();
            if inserted.len() > half {
                // `HashMultiset`, then `copyHighestCountFirst`: equals keep the map's order.
                let mut counts: JavaHashMap<String, usize> = JavaHashMap::new();
                for bases in inserted {
                    let count = counts.get(&bases).copied().unwrap_or(0);
                    counts.insert(bases, count + 1);
                }
                let commonest = (counts.iter())
                    .reduce(|best, next| if next.1 > best.1 { next } else { best })
                    .expect("one insertion at least");
                unitig.extend_from_slice(commonest.0.as_bytes());
            }
        }
        contexts.recycle(context);
    }
    unitigs.retain(|unitig| unitig.len() > MIN_UNITIG_LENGTH);
    Ok(unitigs)
}

/// The arguments of `RealignmentArgumentCollection`, and `--indel-start-tolerance`.
#[derive(Debug, Clone)]
pub struct Arguments {
    pub indel_start_tolerance: i32,
    pub image: String,
    pub max_reasonable_fragment_length: i32,
    pub min_aligner_score_difference_per_base: f64,
    pub min_mismatch_difference_per_base: f64,
    pub num_regular_contigs: i32,
    pub min_seed_length: i32,
    pub drop_ratio: f64,
    pub split_factor: f64,
}

/// `FilterAlignmentArtifacts.apply`, a call at a time.
pub struct Realigner {
    arguments: Arguments,
    header: SamHeader,
    samples: Vec<String>,
    /// Opened at the first unitig: a call no read supports asks nothing of it.
    aligner: Option<ContigAligner>,
}

impl Realigner {
    /// `header` is the reads'.
    pub fn new(arguments: Arguments, header: SamHeader) -> Self {
        Realigner {
            arguments,
            samples: crate::haplotype_caller::samples_from_header(&header),
            header,
            aligner: None,
        }
    }

    /// The call as it is written. `reads` holds those over each call of its group in turn, and
    /// `contig` is its contig's place in the reference's dictionary.
    pub fn apply(
        &mut self,
        variant: &VariantContext,
        reads: &[BamRecord],
        contig: i32,
    ) -> Result<VariantContext, Thrown> {
        let region = |error: RegionError| Thrown::non_user(error.class(), error.message());
        let internal = |error: String| {
            Thrown::non_user(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                error,
            )
        };
        let tolerance = self.arguments.indel_start_tolerance;
        let mut assembled =
            variant_region(reads, variant, tolerance, &self.header).map_err(region)?;
        // `assembleReads` under `M2ArgumentCollection`'s defaults. The reads clipped a second time
        // for the pileup of the reference model are not asked for: nothing here reads them.
        let finalize = FinalizeArguments {
            error_correct_reads: false,
            dont_use_soft_clipped_bases: false,
            min_tail_quality: 9,
            correct_overlapping_base_qualities: false,
            soft_clip_low_quality_ends: false,
            override_softclip_fragment_check: false,
            track_hardclipped_reads: false,
            headerless_reads: false,
            record_softclip_span: false,
        };
        finalize_region(&mut assembled, &finalize, &self.header, &self.samples)
            .map_err(|error| internal(error.exception()))?;
        let unitigs = unitigs(assembled.reads(), &self.header, &self.samples)
            .map_err(|error| internal(error.exception()))?;

        let alignments = (unitigs.iter())
            .map(|unitig| self.realign(unitig))
            .collect::<Result<Vec<_>, _>>()?;
        let joint =
            find_joint_alignments(&alignments, self.arguments.max_reasonable_fragment_length);
        let decision = decide(
            &joint,
            contig,
            unitigs.iter().map(Vec::len).sum::<usize>() as i32,
            self.arguments.min_aligner_score_difference_per_base,
            self.arguments.min_mismatch_difference_per_base,
        );

        let mut out = variant.clone();
        let int = |value: usize| Value::Int(value as i64);
        let sizes: Vec<Value> = unitigs.iter().map(|unitig| int(unitig.len())).collect();
        let sizes = match sizes.is_empty() {
            true => Value::Missing,
            false => Value::List(sizes),
        };
        put_attribute(&mut out, "UNITIGS", sizes);
        put_attribute(&mut out, "NALIGNS", int(decision.joint_alignment_count));
        if let Some(difference) = decision.score_difference {
            let difference = Value::Int(i64::from(difference));
            put_attribute(&mut out, "ALIGN_DIFF", difference);
        }
        if decision.filtered {
            let filters = out.filters.get_or_insert_default();
            if !filters
                .iter()
                .any(|name| name == ALIGNMENT_ARTIFACT_FILTER_NAME)
            {
                filters.push(ALIGNMENT_ARTIFACT_FILTER_NAME.to_string());
            }
        }
        Ok(out)
    }

    /// `RealignmentEngine.realign`: every alignment of a unitig, on the regular contigs only when
    /// there are several.
    fn realign(&mut self, unitig: &Vec<u8>) -> Result<Vec<Alignment>, Thrown> {
        let limitation = |error: String| Thrown::non_user(PORT_LIMITATION, error);
        if self.aligner.is_none() {
            let image = std::fs::read(&self.arguments.image)
                .map_err(|error| limitation(format!("{}: {error}", self.arguments.image)))?;
            let aligner = ContigAligner::for_unitigs(
                &image,
                self.arguments.min_seed_length,
                self.arguments.drop_ratio as f32,
                self.arguments.split_factor as f32,
            );
            self.aligner = Some(aligner.map_err(limitation)?);
        }
        let aligner = self.aligner.as_ref().expect("opened above");
        let mut alignments: Vec<Alignment> = (aligner.align(std::slice::from_ref(unitig)))
            .into_iter()
            .flatten()
            .filter(|line| line.ref_id >= 0)
            .map(|line| Alignment {
                reference_id: line.ref_id,
                reference_start: line.start as i32,
                reference_end: line.end as i32,
                score: line.score,
                mismatches: line.mismatches,
                reverse_strand: line.reverse,
            })
            .collect();
        if alignments.len() != 1 {
            alignments.retain(|one| one.reference_id < self.arguments.num_regular_contigs);
        }
        Ok(alignments)
    }
}

/// One realignment of one unitig, with only the fields the joint rule reads: a start from 0 and an
/// end past the last base.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    pub reference_id: i32,
    pub reference_start: i32,
    pub reference_end: i32,
    pub score: i32,
    pub mismatches: i32,
    pub reverse_strand: bool,
}

/// `OverlapDetector(-length / 2, -length / 2)`: half the length is added to each side of BOTH
/// intervals, so the two may be the whole of it apart.
fn overlaps(query: &Alignment, other: &Alignment, max_reasonable_fragment_length: i32) -> bool {
    let padding = max_reasonable_fragment_length / 2;
    let padded = |a: &Alignment| (a.reference_start + 1 - padding, a.reference_end + padding);
    let ((query_start, query_end), (start, end)) = (padded(query), padded(other));
    // A negative length narrows them, and one narrowed to nothing overlaps nothing.
    query.reference_id == other.reference_id
        && query_start <= query_end
        && start <= end
        && start <= query_end
        && query_start <= end
}

/// `findJointAlignments`.
///
/// With no unitigs there is nothing; with one, every alignment is its own joint alignment. With
/// more, a joint alignment is one in which EVERY unitig has a same-strand alignment overlapping
/// the first unitig's, and the one kept per unitig is the best-scoring of those.
///
/// The reference collects the result in a `HashSet<List<BwaMemAlignment>>` whose elements define no
/// `equals`, so its order is identity-hash order and is not reproducible, and the best of several
/// alignments of one score comes out of such a set as well. The order here is the first unitig's
/// and the best the leftmost, as in broadinstitute/gatk#9618, and any comparison against the
/// reference has to sort.
pub fn find_joint_alignments(
    unitig_alignments: &[Vec<Alignment>],
    max_reasonable_fragment_length: i32,
) -> Vec<Vec<Alignment>> {
    if unitig_alignments.is_empty() {
        return Vec::new();
    }
    if unitig_alignments.len() == 1 {
        return unitig_alignments[0]
            .iter()
            .map(|alignment| vec![alignment.clone()])
            .collect();
    }

    // It is cheaper to start from the unitig with the fewest alignments, and the reference sorts
    // its argument in place to do so. The sort is stable, so equal sizes keep their order.
    let mut ordered: Vec<Vec<Alignment>> = unitig_alignments.to_vec();
    ordered.sort_by_key(|alignments| alignments.len());

    let mut out: Vec<Vec<Alignment>> = Vec::new();
    for alignment in &ordered[0] {
        let reaches_all = ordered.iter().all(|unitig| {
            unitig.iter().any(|other| {
                other.reverse_strand == alignment.reverse_strand
                    && overlaps(alignment, other, max_reasonable_fragment_length)
            })
        });
        if !reaches_all {
            continue;
        }
        let group: Vec<Alignment> = ordered
            .iter()
            .map(|unitig| {
                unitig
                    .iter()
                    .filter(|other| {
                        other.reverse_strand == alignment.reverse_strand
                            && overlaps(alignment, other, max_reasonable_fragment_length)
                    })
                    .min_by_key(|one| {
                        let place = (one.reference_id, one.reference_start, one.reference_end);
                        (-one.score, place)
                    })
                    .expect("a reachable alignment")
                    .clone()
            })
            .collect();
        // Java's set tells alignments apart by identity. Those of equal values overlap the same
        // others, so the leftmost of them is the one kept every time and values say as much.
        if !out.contains(&group) {
            out.push(group);
        }
    }
    out
}

/// `jointAlignmentScore`: the sum over the group.
pub fn joint_alignment_score(group: &[Alignment]) -> i32 {
    group.iter().map(|alignment| alignment.score).sum()
}

/// `totalMismatches`: the sum over the group.
pub fn total_mismatches(group: &[Alignment]) -> i32 {
    group.iter().map(|alignment| alignment.mismatches).sum()
}

/// What one variant's decision produced.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Decision {
    pub filtered: bool,
    /// Written only when there was a second joint alignment to compare against.
    pub score_difference: Option<i32>,
    pub joint_alignment_count: usize,
}

/// The filter itself.
///
/// The best joint alignment landing on ANOTHER contig filters outright. Otherwise a second joint
/// alignment filters only when BOTH the score difference and the mismatch difference, each per
/// base of unitig, fall below their thresholds: either one on its own leaves the variant alone.
pub fn decide(
    joint_alignments: &[Vec<Alignment>],
    variant_contig_id: i32,
    total_unitig_bases: i32,
    min_aligner_score_difference_per_base: f64,
    min_mismatch_difference_per_base: f64,
) -> Decision {
    let mut sorted: Vec<&Vec<Alignment>> = joint_alignments.iter().collect();
    sorted.sort_by_key(|group| -joint_alignment_score(group));

    let count = joint_alignments.len();
    if let Some(best) = sorted.first() {
        if best[0].reference_id != variant_contig_id {
            return Decision {
                filtered: true,
                score_difference: None,
                joint_alignment_count: count,
            };
        }
    }
    if sorted.len() > 1 {
        let score_difference = joint_alignment_score(sorted[0]) - joint_alignment_score(sorted[1]);
        let mismatch_difference = total_mismatches(sorted[1]) - total_mismatches(sorted[0]);
        let multimapping = (score_difference as f64) / (total_unitig_bases as f64)
            < min_aligner_score_difference_per_base
            && (mismatch_difference as f64) / (total_unitig_bases as f64)
                < min_mismatch_difference_per_base;
        return Decision {
            filtered: multimapping,
            score_difference: Some(score_difference),
            joint_alignment_count: count,
        };
    }
    Decision {
        filtered: false,
        score_difference: None,
        joint_alignment_count: count,
    }
}

/// The filter's own name in the output VCF.
pub const ALIGNMENT_ARTIFACT_FILTER_NAME: &str = "alignment";
