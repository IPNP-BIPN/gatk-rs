//! `BlockCombiner::submit_site` against `submit` of the record the site stands for: the same blocks,
//! the same calls between them and the same refusals.

use gatk_tools::gvcf_blocks::{parse_partitions, BlockCombiner};
use gatk_tools::reference_confidence_model::RefSite;
use htsjdk_vcf::allele::Allele;

/// A run of sites over every case `submit_site` sorts: merges, band changes, a gap, an
/// overlap, a ploidy change, a contig change and a call in between.
#[test]
fn a_site_submitted_from_its_values_gives_the_blocks_its_record_does() {
    let site = |contig: &str, position: i64, ploidy: usize, gq: i32, dp: i32| RefSite {
        contig: contig.into(),
        position,
        sample: "s".into(),
        ref_allele: Allele::from_str("A", true).unwrap(),
        non_ref: Allele::from_str("<NON_REF>", false).unwrap(),
        ploidy,
        ref_depth: dp,
        non_ref_depth: 1,
        gq,
        pl: if ploidy == 1 {
            vec![0, gq]
        } else {
            vec![0, gq, gq + 3]
        },
    };
    let call = {
        let mut vc = site("1", 9, 2, 50, 4).into_variant_context();
        vc.alleles[1] = Allele::from_str("C", false).unwrap();
        vc
    };
    let mut sites = Vec::new();
    for (position, gq) in [
        (1, 30),
        (2, 35),
        (3, 12),
        (4, 13),
        (6, 40),
        (6, 40),
        (7, 99),
    ] {
        sites.push(Some(site("1", position, 2, gq, position as i32)));
    }
    sites.push(Some(site("1", 8, 1, 30, 2)));
    sites.push(None);
    sites.push(Some(site("1", 9, 2, 30, 2)));
    sites.push(Some(site("1", 10, 2, 30, 2)));
    sites.push(Some(site("2", 11, 2, 30, 2)));
    sites.push(Some(site("2", 12, 2, 0, 0)));
    // A long run with drawn GQs and depths, the odd gap, repeat and call among them.
    let mut state = 12345u64;
    let mut position = 20;
    for _ in 0..400 {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let draw = (state >> 33) as i32;
        match draw % 23 {
            0 => position += 3,
            1 => position -= 1,
            2 => {
                sites.push(None);
                continue;
            }
            _ => position += 1,
        }
        let gq = if draw % 5 == 0 {
            draw % 100
        } else {
            25 + draw % 7
        };
        sites.push(Some(site("2", position, 2, gq, draw % 40 - 1)));
    }
    let run = |light: bool, floor_blocks: bool| {
        let partitions = parse_partitions(&[10, 20, 60]).unwrap();
        let mut combiner = BlockCombiner::new(partitions, floor_blocks, None);
        let mut out = Vec::new();
        for entry in &sites {
            let outcome = match entry {
                None => combiner.submit(call.clone()),
                Some(s) if light => combiner.submit_site(s.clone()),
                Some(s) => combiner.submit(s.clone().into_variant_context()),
            };
            out.push(format!("{outcome:?}"));
            out.extend(combiner.drain().iter().map(|vc| format!("{vc:?}")));
        }
        combiner.end_of_input();
        out.extend(combiner.drain().iter().map(|vc| format!("{vc:?}")));
        out
    };
    for floor_blocks in [false, true] {
        let expected = run(false, floor_blocks);
        assert!(expected.len() > sites.len() + 4, "the run makes blocks");
        assert_eq!(
            run(true, floor_blocks),
            expected,
            "floor_blocks {floor_blocks}"
        );
    }
}
