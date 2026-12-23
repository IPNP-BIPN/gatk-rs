//! `BlockCombiner::submit_sites`, and `fold` with `append`, against `submit` of the records the sites
//! stand for: the same blocks, the same calls between them, the same refusals and the same lines.

use gatk_tools::gvcf_blocks::{parse_partitions, BlockCombiner, RecordLines};
use gatk_tools::reference_confidence_model::{RefRecord, RefSite, RefSites};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::encoder::{EncodeError, VcfEncoder};
use htsjdk_vcf::header::{Cardinality, HeaderLine, LineType, VcfHeader};
use htsjdk_vcf::variant::VariantContext;

/// Sites one after the other, each with its GQ and its depth.
fn sites(contig: &str, start: i64, ploidy: usize, values: &[(i32, i32)]) -> RefRecord {
    let site = |&(gq, ref_depth): &(i32, i32)| RefSite {
        ref_base: b"ACGTN"[(start + i64::from(gq)) as usize % 5],
        ref_depth,
        non_ref_depth: 1,
        gq,
    };
    let pls = |&(gq, _): &(i32, i32)| match ploidy {
        1 => vec![0, gq],
        _ => vec![0, gq, gq + 3, 2 * gq + 90][..=ploidy].to_vec(),
    };
    RefRecord::Sites(RefSites {
        contig: contig.into(),
        start,
        sample: "s".into(),
        ploidy,
        sites: values.iter().map(site).collect(),
        pls: values.iter().flat_map(pls).collect(),
    })
}

fn record(contig: &str, start: i64) -> VariantContext {
    let mut built = RefRecord::build(vec![sites(contig, start, 2, &[(50, 4)])]);
    built.pop().unwrap()
}

fn record_without_gq(contig: &str, start: i64) -> RefRecord {
    let mut vc = record(contig, start);
    vc.genotypes[0].gq = None;
    RefRecord::Call(vc)
}

/// A call whose reference allele has `length` bases.
fn call(contig: &str, start: i64, length: usize) -> RefRecord {
    let mut vc = record(contig, start);
    let reference = Allele::from_str(&"ACGT".repeat(4)[..length], true).unwrap();
    vc.genotypes[0].alleles = vec![reference.clone(), Allele::from_str("C", false).unwrap()];
    vc.alleles[0] = reference;
    vc.alleles.insert(1, Allele::from_str("C", false).unwrap());
    vc.genotypes[0].ad = Some(vec![4, 3, 0]);
    vc.genotypes[0].pl = Some(vec![50, 0, 60, 70, 80, 90]);
    vc.stop = start + length as i64 - 1;
    RefRecord::Call(vc)
}

/// Regions over every case the combiner sorts: merges, band changes, a gap, an overlap, a ploidy
/// change, a contig change, calls in between, deletions that reach into the next region, and
/// hom-ref records that are no sites.
fn regions() -> Vec<Vec<RefRecord>> {
    let mut regions = vec![
        vec![sites("1", 1, 2, &[(30, 1), (35, 2), (12, 3), (13, 4)])],
        vec![sites("1", 6, 2, &[(40, 6)])],
        vec![sites("1", 6, 2, &[(40, 6), (99, 7)])],
        vec![sites("1", 8, 1, &[(30, 2)])],
        vec![call("1", 9, 1)],
        vec![sites("1", 9, 2, &[(30, 2), (30, 2)])],
        vec![sites("2", 11, 2, &[(30, 2), (0, 0)])],
        vec![],
        // In the band of the block that is open, but for its record's missing GQ.
        vec![record_without_gq("2", 13), sites("2", 14, 2, &[(5, 3)])],
        // Past a call that no longer covers what comes back to it.
        vec![call("2", 15, 1)],
        vec![sites("2", 16, 2, &[(30, 1)])],
        vec![sites("2", 15, 2, &[(70, 1)])],
    ];
    let mut state = 12345u64;
    let mut draw = |below: i32| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as i32 % below
    };
    let mut position = 20;
    let mut contig = 2;
    for _ in 0..3000 {
        let mut region = Vec::new();
        // A gap, or a region that starts in the last one.
        match draw(12) {
            0 => position += 3,
            1 => position -= i64::from(draw(3)),
            2 if draw(20) == 0 => contig += 1,
            _ => {}
        }
        let ploidy = if draw(15) == 0 { 1 + draw(3) } else { 2 } as usize;
        for _ in 0..draw(5) {
            let name = contig.to_string();
            match draw(8) {
                0 | 1 => {
                    let length = 1 + if draw(2) == 0 { draw(12) } else { 0 };
                    region.push(call(&name, position, length as usize));
                    position += 1;
                }
                2 if draw(6) == 0 => {
                    region.push(match draw(3) {
                        0 => RefRecord::Call(record(&name, position)),
                        1 => record_without_gq(&name, position),
                        _ => {
                            let mut vc = record(&name, position);
                            vc.genotypes[0].pl = None;
                            RefRecord::Call(vc)
                        }
                    });
                    position += 1;
                }
                _ => {
                    let count = 1 + draw(9);
                    let steady = draw(2) == 0;
                    let values: Vec<(i32, i32)> = (0..count)
                        .map(|_| {
                            let gq = if steady { 25 + draw(7) } else { draw(130) };
                            (gq, draw(40) - 1)
                        })
                        .collect();
                    region.push(sites(&name, position, ploidy, &values));
                    position += i64::from(count);
                }
            }
        }
        regions.push(region);
    }
    regions
}

fn combiner(floor_blocks: bool) -> BlockCombiner {
    BlockCombiner::new(parse_partitions(&[10, 20, 60]).unwrap(), floor_blocks, None)
}

/// What `submit` gives for each region's records, one after the other up to one that is refused.
fn submitted(floor_blocks: bool) -> Vec<(String, Vec<VariantContext>)> {
    let mut combiner = combiner(floor_blocks);
    let mut out: Vec<_> = regions()
        .into_iter()
        .map(|region| {
            let mut records = RefRecord::build(region).into_iter();
            let outcome = records.try_for_each(|record| combiner.submit(record));
            (format!("{outcome:?}"), combiner.drain())
        })
        .collect();
    combiner.end_of_input();
    out.push((String::new(), combiner.drain()));
    out
}

#[test]
fn a_site_submitted_from_its_values_gives_the_blocks_its_record_does() {
    for floor_blocks in [false, true] {
        let mut combiner = combiner(floor_blocks);
        let mut out: Vec<_> = regions()
            .iter()
            .map(|region| {
                let mut records = region.iter();
                let outcome = records.try_for_each(|record| combiner.submit_from_model(record));
                (format!("{outcome:?}"), combiner.drain())
            })
            .collect();
        combiner.end_of_input();
        out.push((String::new(), combiner.drain()));
        let expected = submitted(floor_blocks);
        let blocks: usize = expected.iter().map(|(_, records)| records.len()).sum();
        assert!(blocks > 2 * out.len(), "the regions make {blocks} records");
        assert!(expected
            .iter()
            .any(|(outcome, _)| outcome.contains("overlaps")));
        for (at, (sites, records)) in out.iter().zip(&expected).enumerate() {
            assert_eq!(sites, records, "region {at}, floor_blocks {floor_blocks}");
        }
    }
}

fn header(samples: &[&str], fields: &[&str]) -> VcfHeader {
    let integers =
        |id: &&str| HeaderLine::format(id, Cardinality::Unbounded, LineType::Integer, id);
    let mut header = VcfHeader::new();
    header.lines = fields.iter().map(integers).collect();
    let end = HeaderLine::info("END", Cardinality::Fixed(1), LineType::Integer, "END");
    header.lines.push(end);
    header.samples = samples.iter().map(|name| name.to_string()).collect();
    header
}

/// Regions folded on their own and put one after the other give the lines of the records submitted
/// in order, whatever is open, reaches in or is refused.
#[test]
fn a_region_folded_apart_gives_the_lines_its_records_do_in_their_turn() {
    let every = ["GT", "AD", "DP", "GQ", "MIN_DP", "PL"];
    for (floor_blocks, samples, fields) in [
        (false, &["s"][..], &every[..]),
        (true, &["s"], &every),
        (false, &[], &every),
        // Refused by the encoder, at the first block.
        (false, &["s"], &["GT", "AD", "DP", "GQ", "PL"]),
        // Blocks of a sample the file does not have.
        (false, &["t"], &every),
    ] {
        let header = header(samples, fields);
        let encoder = VcfEncoder::new(&header);
        let add = |mut record: VariantContext, out: &mut String| {
            if header.samples.is_empty() {
                record.genotypes = Vec::new().into();
            }
            encoder.encode_into(&record, out)?;
            out.push('\n');
            Ok::<(), EncodeError>(())
        };
        let lines = RecordLines::new(&header, &add);
        let mut combiner = combiner(floor_blocks);
        let mut apart = 0;
        let mut out: Vec<_> = regions()
            .into_iter()
            .map(|region| {
                let outcome = match combiner.fold(region, &lines) {
                    Ok(folded) => {
                        apart += 1;
                        combiner.append(folded)
                    }
                    Err(records) => (records.iter())
                        .try_for_each(|record| combiner.submit_from_model(record))
                        .map(|()| String::new()),
                };
                let mut text = String::new();
                let written = combiner.drain_lines(&lines, &mut text);
                let shown = format!("{:?}", outcome.as_ref().map(|_| ()));
                (shown, written.map(|()| text + &outcome.unwrap_or_default()))
            })
            .collect();
        combiner.end_of_input();
        let mut last = String::new();
        let written = combiner.drain_lines(&lines, &mut last);
        out.push((String::new(), written.map(|()| last)));
        for (at, (folded, (outcome, records))) in
            out.iter().zip(submitted(floor_blocks)).enumerate()
        {
            let mut text = String::new();
            let written = (records.into_iter()).try_for_each(|record| add(record, &mut text));
            let expected = (outcome, written.map(|()| text));
            assert_eq!(folded, &expected, "region {at}, {floor_blocks} {samples:?}");
        }
        assert!(apart > 100, "{apart} regions folded apart");
    }
}
