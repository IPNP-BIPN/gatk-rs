//! Conformance for `HaplotypeCallerEngine.isActive` against the oracle.
//!
//! Golden from `tools/readfilter-conformance/HcIsActiveDump.java`. Each case gives its samples,
//! its arguments and its reads; this test runs them through the locus iterator as the assembly
//! region walker does, evaluates every locus, and renders the `active` rows, which must be the
//! golden's in order. The loci evaluated one read after the other must give the same rows.

use gatk_corpus as corpus;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::java_random::JavaRandom;
use gatk_engine::locus_iterator::{self, LocusIteratorOptions};
use gatk_engine::read_pileup::sample_name;
use gatk_engine::read_states::{DownsamplingInfo, ReadStateManager};
use gatk_tools::haplotype_caller_engine::{
    ActiveRegionEvaluator, ActivityState, IsActiveArguments,
};
use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};

fn bits(value: f64) -> String {
    format!("{:x}", value.to_bits())
}

struct Case<'a> {
    fields: Vec<&'a str>,
    reads: Vec<Vec<&'a str>>,
}

fn run(reference: &[u8], case: &Case) -> Vec<String> {
    let label = case.fields[1];
    let samples: Vec<String> = case.fields[2].split(',').map(str::to_string).collect();
    let mut header = SamHeader::default();
    header
        .sequences
        .push(SequenceRecord::new("chr1", reference.len() as _));
    for s in &samples {
        let mut group = ReadGroup::new(&format!("rg{s}"));
        group.attributes.set("SM", s);
        header.read_groups.push(group);
    }
    let reads: Vec<BamRecord> = case
        .reads
        .iter()
        .map(|f| {
            let mut tags = Tags::new();
            tags.insert(Tag::new(b"RG"), TagValue::Str(format!("rg{}", f[3])));
            BamRecord {
                read_name: f[2].to_string(),
                reference_index: 0,
                alignment_start: f[4].parse().unwrap(),
                mapping_quality: 60,
                cigar: htsjdk_bam::text_parse::parse_cigar(f[5]).unwrap(),
                read_bases: f[6].as_bytes().to_vec(),
                base_qualities: f[7].bytes().map(|b| b - 33).collect(),
                tags,
                ..Default::default()
            }
        })
        .collect();
    let arguments = IsActiveArguments {
        sample_ploidy: case.fields[3].parse().unwrap(),
        snp_heterozygosity: f64::from_bits(u64::from_str_radix(case.fields[4], 16).unwrap()),
        min_base_quality_score: case.fields[5].parse().unwrap(),
        ref_model_deletion_quality: case.fields[6].parse().unwrap(),
        ..IsActiveArguments::default()
    };
    let mut evaluator = ActiveRegionEvaluator::new(arguments, samples.clone());
    let sample_options: Vec<Option<String>> = samples.iter().cloned().map(Some).collect();
    let states = ReadStateManager::new(sample_options.clone(), DownsamplingInfo::NONE).unwrap();
    let contexts = locus_iterator::contexts(
        &reads,
        sample_options,
        &header,
        LocusIteratorOptions {
            include_deletions: true,
            include_ns: false,
        },
        states,
    )
    .unwrap();
    let row = |position: i32, size: usize, state: &ActivityState| {
        format!(
            "active\t{label}\t{position}\t{size}\t{}\t{}\t{}\t{}",
            bits(state.prob),
            state.kind.name(),
            state.result_value.map_or("null".to_string(), bits),
            bits(state.original_active_prob)
        )
    };
    let mut out = Vec::new();
    for context in &contexts {
        let ref_base = reference[context.position as usize - 1];
        let state = evaluator.is_active(context, ref_base, &header).unwrap();
        out.push(row(context.position, context.pileup.size(), &state));
    }
    let interval = SimpleInterval::new("chr1", 1, reference.len() as i32).unwrap();
    let mut by_sample = vec![Vec::new(); samples.len()];
    for read in &reads {
        let of = |sample: &String| sample_name(read, &header).as_ref() == Some(sample);
        by_sample[samples.iter().position(of).unwrap()].push(read);
    }
    let states = (evaluator.are_active(&by_sample, &interval, reference)).unwrap();
    let covered = (1..)
        .zip(&states)
        .filter_map(|(p, state)| Some((p, state.as_ref()?)));
    let rows: Vec<String> = covered
        .zip(&contexts)
        .map(|((position, state), context)| row(position, context.pileup.size(), state))
        .collect();
    assert_eq!(rows, out, "{label}, one read after the other");
    assert_eq!(states.iter().flatten().count(), out.len(), "{label}");
    out
}

#[test]
fn every_locus_matches_the_reference() {
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/hc_is_active.txt.gz"),
    );
    let mut reference = Vec::new();
    let mut cases: Vec<Case> = Vec::new();
    let mut expected: Vec<&str> = Vec::new();
    for line in golden
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
    {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "reference" => reference = f[1].as_bytes().to_vec(),
            "case" => cases.push(Case {
                fields: f,
                reads: Vec::new(),
            }),
            "read" => cases.last_mut().unwrap().reads.push(f),
            _ => expected.push(line),
        }
    }
    let got: Vec<String> = cases.iter().flat_map(|c| run(&reference, c)).collect();
    assert_eq!(got.len(), expected.len());
    for (g, e) in got.iter().zip(&expected) {
        assert_eq!(g, e);
    }
}

/// `run` holds the two ways against each other: three samples, loci that one, two or all of them
/// have reads at, soft clips, gaps and alternates.
#[test]
fn several_samples_one_read_after_the_other() {
    let mut random = JavaRandom::new(7);
    let mut pick = |n: i32| random.next_int_bound(n) as usize;
    let mut kinds = [0; 2];
    for round in 0..40 {
        let reference: Vec<u8> = (0..400).map(|_| b"ACGT"[pick(4)]).collect();
        let mut starts: Vec<usize> = (0..10 + 2 * round).map(|_| 1 + pick(300)).collect();
        starts.sort_unstable();
        let texts: Vec<[String; 5]> = (starts.iter().enumerate())
            .map(|(name, &start)| {
                let cigar = ["50M", "9S41M", "30M20S", "20M3D30M", "20M4I26M"][pick(5)];
                let bases = (0..50).map(|at| match pick(12) {
                    0 => char::from(b"ACGTN"[pick(5)]),
                    _ => char::from(reference[start + at - 1]),
                });
                let bases = bases.collect();
                let quals = (0..50).map(|_| char::from(33 + [2, 10, 37, 37, 37][pick(5)]));
                let quals = quals.collect();
                let sample = ["s1", "s2", "s3"][pick(3)].to_string();
                [
                    format!("{name} {sample}"),
                    start.to_string(),
                    cigar.to_string(),
                    bases,
                    quals,
                ]
            })
            .collect();
        let reads = texts.iter().map(|[name, start, cigar, bases, quals]| {
            let sample = &name[name.len() - 2..];
            vec!["read", "", name, sample, start, cigar, bases, quals]
        });
        let heterozygosity = format!("{:x}", 0.001f64.to_bits());
        let ploidy = ["2", "1", "4"][round % 3];
        let fields = vec![
            "case",
            "random",
            "s3,s1,s2",
            ploidy,
            &heterozygosity,
            "10",
            "30",
        ];
        let reads = reads.collect();
        for row in run(&reference, &Case { fields, reads }) {
            kinds[usize::from(row.contains("HIGH_QUALITY_SOFT_CLIPS"))] += 1;
        }
    }
    assert!(kinds[0] > 1000 && kinds[1] > 100, "{kinds:?}");
}
