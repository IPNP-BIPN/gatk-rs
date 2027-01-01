//! `pd_pair_hmm::gkl_likelihoods` against Intel GKL 0.9.1's own `gkl_pdhmm`, bit by bit.
//!
//! Golden from `tools/readfilter-conformance/GklPdhmmDump.java`: every read against every
//! haplotype at each level the host has, over one batch and several, with every 7-bit quality,
//! reads of one to 250 bases, deletions that end a haplotype, lower-case and unknown bases.
//! `GKL_PDHMM_DUMP` names another dump, as `x86-validation.yml` does on an AVX-512 host.

use gatk_corpus as corpus;
use gatk_engine::pair_hmm::HmmRead;
use gatk_engine::pairhmm_gkl::Variant;
use gatk_engine::pd_pair_hmm::{gkl_likelihoods, GklPdPairHmm};

fn bytes(hex: &str) -> Vec<u8> {
    let digit = |b: u8| (b as char).to_digit(16).expect("a hex digit") as u8;
    let pairs = hex.as_bytes().chunks(2);
    pairs.map(|p| digit(p[0]) << 4 | digit(p[1])).collect()
}

/// The dump `GKL_PDHMM_DUMP` names, or the golden and what a CPU with AVX-512 answered.
fn dumps() -> Vec<String> {
    if let Ok(path) = std::env::var("GKL_PDHMM_DUMP") {
        return vec![std::fs::read_to_string(path).expect("the dump")];
    }
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../gatk-tools/tests/data");
    ["gkl_pdhmm.txt.gz", "gkl_pdhmm_avx512.txt.gz"]
        .map(|name| corpus::read_golden(&data.join(name)))
        .to_vec()
}

#[test]
fn every_likelihood_has_gkls_bits() {
    dumps().iter().for_each(|text| replay(text));
}

fn replay(text: &str) {
    let rows = |kind: &str, case: &str| -> Vec<Vec<Vec<u8>>> {
        let start = format!("{kind}\t{case}\t");
        text.lines()
            .filter_map(|line| line.strip_prefix(&start))
            .map(|line| {
                let mut fields = line.split('\t');
                let bases = fields.next().expect("the bases").as_bytes().to_vec();
                std::iter::once(bases).chain(fields.map(bytes)).collect()
            })
            .collect()
    };
    let (mut compared, mut refused) = (0, 0);
    for line in text.lines().filter(|line| line.starts_with("lk")) {
        let (key, expected) = line.split_once('=').expect("a key and its answers");
        let [kind, case, level, megabytes, _] = key.split('\t').collect::<Vec<_>>()[..] else {
            panic!("{key}");
        };
        let (reads, haplotypes) = (rows("read", case), rows("hap", case));
        let reads: Vec<HmmRead<'_>> = reads
            .iter()
            .map(|r| HmmRead {
                bases: &r[0],
                quals: &r[1],
                insertion_quals: &r[2],
                deletion_quals: &r[3],
                gap_continuation: &r[4],
            })
            .collect();
        let pairs: Vec<(&[u8], &[u8])> =
            haplotypes.iter().map(|h| (&h[0][..], &h[1][..])).collect();
        let kernel = GklPdPairHmm {
            vector: match level {
                "SCALAR" => None,
                "AVX2" => Some(Variant::Avx2),
                "AVX512" => Some(Variant::Avx512),
                other => panic!("{other}"),
            },
            memory_limit_mb: megabytes.parse().expect("a number"),
        };
        let answers = gkl_likelihoods(kernel, &pairs, &reads);
        if kind == "lkerror" {
            let (class, message) = expected.split_once(':').expect("a class and a message");
            assert_eq!(answers, Err(format!("{class}: {message}")), "{key}");
            refused += 1;
            continue;
        }
        let answers = answers.unwrap_or_else(|refusal| panic!("{key}: {refusal}"));
        let mut expected = expected.split(',');
        for r in 0..reads.len() {
            for (a, answers) in answers.iter().enumerate() {
                let bits = format!("{:016x}", answers[r].to_bits());
                assert_eq!(
                    Some(&bits[..]),
                    expected.next(),
                    "{key}: read {r}, haplotype {a}"
                );
                compared += 1;
            }
        }
        assert_eq!(expected.next(), None, "{key}");
    }
    println!("{compared} likelihoods compared, {refused} refusals");
    assert!(compared > 1000, "{compared}");
}
