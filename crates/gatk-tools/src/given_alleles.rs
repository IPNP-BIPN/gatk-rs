//! Force-calling, `--alleles`: ported from the given-allele paths of `HaplotypeCallerEngine`,
//! `Mutect2Engine`, `AssemblyResultSet.addGivenAlleles` and
//! `AssemblyBasedCallerUtils.allelesConsistentWithGivenAlleles` (GATK 4.6.2.0).
//!
//! A locus a given record overlaps is active whatever its pileup says. A region's given events are
//! the records over its padded span, filtered ones dropped unless `--force-call-filtered-alleles`,
//! each split into one event per alternate and kept when it starts at or after the region's
//! start: an event in the right padding stays. The trimmer sees them beside the assembled ones;
//! each one the assembly lacks is inserted into the five best haplotypes (the reference first,
//! then the best scores); and an alternate consistent with a given event (the same length change,
//! one allele a prefix of the other) is genotyped and emitted whatever its confidence.

use gatk_engine::assembly_result_set::AssemblyResultSet;
use gatk_engine::caller_errors::AsException;
use gatk_engine::event_map::Event;
use gatk_engine::haplotype::Haplotype;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::smith_waterman::{SmithWatermanAligner, SwParameters};
use gatk_engine::variant_context_utils::{trim_alleles, Allele as TrimAllele, Variant};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::VariantContext;
use std::collections::HashMap;

/// `AssemblyBasedCallerUtils.NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO`.
const NUM_HAPLOTYPES_TO_INJECT_INTO: usize = 5;

/// The `--alleles` records force-calling uses, by position.
#[derive(Debug, Clone)]
pub struct GivenAlleles {
    /// `vc.isNotFiltered()`, or every one with `--force-call-filtered-alleles`; in file order.
    records: Vec<VariantContext>,
    /// Each contig's records by start: start, index, and the largest stop up to there.
    by_start: HashMap<String, Vec<(i64, usize, i64)>>,
}

impl GivenAlleles {
    // shortcut: the file is held whole, without its INFO and genotypes; read it near each locus as
    // Mutect2's resources are if someone force-calls a whole database.
    pub fn new(records: Vec<VariantContext>, force_call_filtered: bool) -> GivenAlleles {
        let records: Vec<VariantContext> = records
            .into_iter()
            .filter(|vc| force_call_filtered || !vc.is_filtered())
            .map(|mut vc| {
                vc.attributes = Vec::new();
                vc.genotypes = Default::default();
                vc
            })
            .collect();
        let mut by_start: HashMap<String, Vec<(i64, usize, i64)>> = HashMap::new();
        for (index, vc) in records.iter().enumerate() {
            let entry = (vc.start, index, vc.stop);
            match by_start.get_mut(&vc.contig) {
                Some(starts) => starts.push(entry),
                None => drop(by_start.insert(vc.contig.clone(), vec![entry])),
            }
        }
        for starts in by_start.values_mut() {
            starts.sort_unstable();
            let mut reach = i64::MIN;
            for (_, _, stop) in starts {
                reach = reach.max(*stop);
                *stop = reach;
            }
        }
        GivenAlleles { records, by_start }
    }

    /// The indices of the records over `start..=end`, by their starts.
    fn over(&self, contig: &str, start: i32, end: i32) -> impl Iterator<Item = usize> + '_ {
        let (start, end) = (i64::from(start), i64::from(end));
        let starts = self.by_start.get(contig).map_or(&[][..], |starts| starts);
        let from = starts.partition_point(|&(_, _, reach)| reach < start);
        starts[from..]
            .iter()
            .take_while(move |&&(first, _, _)| first <= end)
            .map(|&(_, index, _)| index)
            .filter(move |&index| start <= self.records[index].stop)
    }

    /// `isActive`'s test: a given record over the locus.
    pub fn forced_at(&self, contig: &str, position: i32) -> bool {
        self.over(contig, position, position).next().is_some()
    }
}

/// `splitVariantContextToEvents(vc, false, BEST_MATCH_TO_ORIGINAL, false)`: one event per
/// alternate, each right trimmed when the record had to be split.
fn split_to_events(vc: &VariantContext) -> Result<Vec<Event>, String> {
    if vc.alleles.len() <= 1 {
        return Ok(Vec::new());
    }
    let local = |a: &Allele| TrimAllele::new(a.display_string().as_bytes(), a.is_reference());
    let mut out = Vec::new();
    for alt in &vc.alleles[1..] {
        let pair = if vc.alleles.len() == 2 {
            vec![local(&vc.alleles[0]), local(alt)]
        } else {
            let variant = Variant {
                contig: vc.contig.clone(),
                start: vc.start as i32,
                stop: vc.stop as i32,
                alleles: vec![local(&vc.alleles[0]), local(alt)],
                genotypes: Vec::new(),
                attributes: Vec::new(),
            };
            trim_alleles(&variant, false, true)
                .map_err(|e| e.exception())?
                .alleles
        };
        let make =
            |a: &TrimAllele| Allele::create(&a.bases, a.is_reference).map_err(|e| e.exception());
        out.push(
            Event::new(
                &vc.contig,
                vc.start as i32,
                make(&pair[0])?,
                make(&pair[1])?,
            )
            .map_err(|e| e.message())?,
        );
    }
    Ok(out)
}

/// The region's given events: the records over `padded`, split, and those starting at or after
/// `span_start`, in the order the file holds them.
pub fn given_events(
    alleles: &GivenAlleles,
    contig: &str,
    padded: &SimpleInterval,
    span_start: i32,
) -> Result<Vec<Event>, String> {
    let mut over: Vec<usize> = alleles.over(contig, padded.start, padded.end).collect();
    over.sort_unstable();
    let mut out = Vec::new();
    for index in over {
        for event in split_to_events(&alleles.records[index])? {
            if event.start() >= span_start {
                out.push(event);
            }
        }
    }
    Ok(out)
}

/// `allelesAreConsistent(ref1, alt1, ref2, alt2)`.
fn alleles_are_consistent(ref1: &Allele, alt1: &Allele, ref2: &Allele, alt2: &Allele) -> bool {
    if alt1.is_symbolic() || alt2.is_symbolic() {
        return false;
    }
    let diff1 = alt1.len() as i64 - ref1.len() as i64;
    let diff2 = alt2.len() as i64 - ref2.len() as i64;
    let (a1, a2) = (alt1.display_string(), alt2.display_string());
    diff1 == diff2
        && if a1.len() < a2.len() {
            a2.as_bytes()[..a1.len()] == *a1.as_bytes()
        } else {
            a1.as_bytes()[..a2.len()] == *a2.as_bytes()
        }
}

/// `allelesConsistentWithGivenAlleles(givenAlleles, mergedVC)`.
pub fn alleles_consistent_with_given_alleles(
    given: &[Event],
    reference: &Allele,
    alternates: &[Allele],
) -> Vec<Allele> {
    if given.is_empty() {
        return Vec::new();
    }
    alternates
        .iter()
        .filter(|allele| {
            given
                .iter()
                .any(|g| alleles_are_consistent(g.ref_allele(), g.alt_allele(), reference, allele))
        })
        .cloned()
        .collect()
}

/// `addGivenAlleles(givenAlleles, maxMnpDistance, aligner, swParameters)` on a trimmed set.
pub fn add_given_alleles(
    assembly: &mut AssemblyResultSet,
    given: &[Event],
    max_mnp_distance: i32,
    aligner: &dyn SmithWatermanAligner,
    haplotype_to_reference_sw: &SwParameters,
) -> Result<(), String> {
    if given.is_empty() {
        return Ok(());
    }
    let error = |e: gatk_engine::assembly_result_set::ResultSetError| e.exception();
    let reference = assembly
        .reference_haplotype()
        .cloned()
        .ok_or_else(|| "java.lang.NullPointerException".to_string())?;
    let assembled = assembly.variation_events(max_mnp_distance).map_err(error)?;
    // The reference first, then the best scores, five of them, as a list.
    let mut ranked: Vec<Haplotype> = assembly.haplotype_list().to_vec();
    ranked.sort_by(|a, b| {
        b.is_reference()
            .cmp(&a.is_reference())
            .then_with(|| b.score().total_cmp(&a.score()))
    });
    ranked.truncate(NUM_HAPLOTYPES_TO_INJECT_INTO);
    for event in given {
        if assembled.iter().any(|e| e == event)
            || crate::pileup_based_alleles::is_symbolic(event.alt_allele())
        {
            continue;
        }
        for base in &ranked {
            if let Some(inserted) = crate::pileup_based_alleles::make_haplotype_with_inserted_event(
                base,
                &reference,
                event,
                aligner,
                haplotype_to_reference_sw,
            )? {
                assembly.add(inserted).map_err(error)?;
            }
        }
    }
    assembly.variation_events(max_mnp_distance).map_err(error)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gatk_engine::java_random::JavaRandom;

    #[test]
    fn the_index_finds_what_a_scan_of_the_file_finds() {
        let mut random = JavaRandom::new(7);
        let mut text =
            String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        for _ in 0..300 {
            // Unsorted, some long, some filtered.
            let long = random.next_int_bound(8) == 0;
            let reference = "ACGT".repeat(if long { 30 } else { 1 });
            let bases = 1 + random.next_int_bound(reference.len() as i32) as usize;
            text += &format!(
                "chr{}\t{}\t.\t{}\t{}\t.\t{}\tDP=1\n",
                1 + random.next_int_bound(2),
                1 + random.next_int_bound(2000),
                &reference[..bases],
                ["T", "TT,G"][random.next_int_bound(2) as usize],
                ["PASS", ".", "bad"][random.next_int_bound(3) as usize],
            );
        }
        let records = htsjdk_vcf::reader::read_vcf(&text).unwrap().records;
        for force in [false, true] {
            let given = GivenAlleles::new(records.clone(), force);
            for contig in ["chr1", "chr2", "chr3"] {
                for start in 1..2200 {
                    for end in [start, start + 150] {
                        let scan: Vec<(i64, i64)> = (records.iter())
                            .filter(|vc| {
                                vc.contig == contig
                                    && vc.start <= i64::from(end)
                                    && i64::from(start) <= vc.stop
                                    && (force || !vc.is_filtered())
                            })
                            .map(|vc| (vc.start, vc.stop))
                            .collect();
                        let mut over: Vec<usize> = given.over(contig, start, end).collect();
                        over.sort_unstable();
                        let found: Vec<(i64, i64)> = (over.iter())
                            .map(|&index| (given.records[index].start, given.records[index].stop))
                            .collect();
                        assert_eq!(found, scan, "{contig}:{start}-{end}");
                    }
                }
            }
        }
    }
}
