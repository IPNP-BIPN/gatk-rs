//! Conformance for `FilterAlignmentArtifacts` against GATK 4.6.2.0, compared as the answer of
//! every `supportsVariant` case and every `findJointAlignments` case.
//!
//! Golden from `tools/readfilter-conformance/FilterAlignmentArtifactsDump.java`.
//!
//! What is compared here is the rules the tool owns: the reads that support a call, the joint
//! alignments, the filter decision they feed, and the unitigs, whose expected values are what the
//! same methods of GATK 4.7.0.0 answered. The alignments are BWA's, and the whole tool is measured
//! by its covering array.
//!
//! # What this suite is for
//!
//!  * **a SNP being matched by bases and an indel by cigar operator**;
//!  * **a variant position inside a deletion never supporting a SNP**;
//!  * **the running sum having to land on the offset exactly at a tolerance of zero**;
//!  * **an insertion never being supported by an `I` at that tolerance**, only by a clip;
//!  * **the tolerance loop freezing the sum once one element qualifies**;
//!  * **two unitigs joining only on the same strand and within the padding**;
//!  * **the best-scoring alignment of each unitig being the one kept**;
//!  * **the filter needing BOTH differences to fall below their thresholds**;
//!  * **and a unitig ending where one read alone, or half of them deleted, covers a locus.**

use gatk_corpus as corpus;
use gatk_tools::filter_alignment_artifacts::{
    decide, find_joint_alignments, supports_variant, unitigs, Alignment, Variant,
    ALIGNMENT_ARTIFACT_FILTER_NAME,
};
use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue, Tags};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::VariantContext;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/filter_alignment_artifacts.txt.gz"),
    )
}

/// One `support` line of the golden.
fn support(text: &str, label: &str) -> bool {
    text.lines()
        .find_map(|line| line.strip_prefix(&format!("support\t{label}=")))
        .unwrap_or_else(|| panic!("the golden carries support/{label}"))
        == "true"
}

/// One `joint` line of the golden, as the sorted groups the dump wrote.
fn joint(text: &str, label: &str) -> Vec<Vec<String>> {
    let body = text
        .lines()
        .find_map(|line| line.strip_prefix(&format!("joint\t{label}=")))
        .unwrap_or_else(|| panic!("the golden carries joint/{label}"));
    if body.is_empty() {
        return Vec::new();
    }
    body.split(';')
        .map(|group| group.split(',').map(str::to_string).collect())
        .collect()
}

fn read(start: i32, cigar: &str, bases: &str) -> BamRecord {
    let mut tags = Tags::new();
    tags.insert(Tag::new(b"RG"), TagValue::Str("g".to_string()));
    BamRecord {
        read_name: "r".to_string(),
        reference_index: 0,
        alignment_start: start,
        mapping_quality: 60,
        cigar: htsjdk_bam::text_parse::parse_cigar(cigar).expect("a cigar"),
        read_bases: bases.as_bytes().to_vec(),
        base_qualities: vec![30; bases.len()],
        tags,
        ..Default::default()
    }
}

fn variant(start: i32, reference: &str, alternate: &str) -> Variant {
    let alleles = vec![
        Allele::from_str(reference, true).expect("a reference allele"),
        Allele::from_str(alternate, false).expect("an alternate allele"),
    ];
    Variant::from(&VariantContext::new("chr1", i64::from(start), alleles))
}

/// The dump's fifteen cases, restated here exactly as it built them.
fn cases() -> Vec<(&'static str, BamRecord, Variant, i32)> {
    let twenty = "ACGTACGTACGTACGTACGT";
    let twenty_four = "ACGTACGTACGTACGTACGTACGT";
    vec![
        (
            "snp-matching",
            read(1000, "20M", twenty),
            variant(1005, "A", "C"),
            0,
        ),
        (
            "snp-not-matching",
            read(1000, "20M", twenty),
            variant(1005, "A", "G"),
            0,
        ),
        (
            "snp-not-covered",
            read(1000, "3M", "ACG"),
            variant(1005, "A", "C"),
            0,
        ),
        (
            "snp-in-deletion",
            read(1000, "3M5D12M", "ACGTACGTACGTACG"),
            variant(1005, "A", "C"),
            0,
        ),
        (
            "del-exact-deletion",
            read(1000, "5M4D15M", twenty),
            variant(1005, "ACGTA", "A"),
            0,
        ),
        (
            "del-exact-clip",
            read(1000, "5M15S", twenty),
            variant(1005, "ACGTA", "A"),
            0,
        ),
        (
            "ins-exact-clip",
            read(1000, "5M15S", twenty),
            variant(1005, "A", "ACGTA"),
            0,
        ),
        (
            "ins-exact-insertion",
            read(1000, "5M4I15M", twenty_four),
            variant(1005, "A", "ACGTA"),
            0,
        ),
        (
            "ins-tolerant-insertion",
            read(1000, "5M4I15M", twenty_four),
            variant(1005, "A", "ACGTA"),
            100,
        ),
        (
            "ins-exact-deletion",
            read(1000, "5M4D15M", twenty),
            variant(1005, "A", "ACGTA"),
            0,
        ),
        (
            "del-exact-insertion",
            read(1000, "5M4I15M", twenty_four),
            variant(1005, "ACGTA", "A"),
            0,
        ),
        (
            "del-stepped-over",
            read(1000, "6M4D14M", twenty),
            variant(1005, "ACGTA", "A"),
            0,
        ),
        (
            "tolerance-0",
            read(1000, "12M4D8M", twenty),
            variant(1005, "ACGTA", "A"),
            0,
        ),
        (
            "tolerance-5",
            read(1000, "12M4D8M", twenty),
            variant(1005, "ACGTA", "A"),
            5,
        ),
        (
            "tolerance-100",
            read(1000, "12M4D8M", twenty),
            variant(1005, "ACGTA", "A"),
            100,
        ),
        (
            "tolerance-100-insertion",
            read(1000, "12M4D8M", twenty),
            variant(1005, "A", "ACGTA"),
            100,
        ),
    ]
}

fn alignment(
    reference_id: i32,
    reference_start: i32,
    reference_end: i32,
    score: i32,
    mismatches: i32,
    reverse_strand: bool,
) -> Alignment {
    Alignment {
        reference_id,
        reference_start,
        reference_end,
        score,
        mismatches,
        reverse_strand,
    }
}

fn describe(alignment: &Alignment) -> String {
    format!(
        "{}:{}-{}/{}/{}/{}",
        alignment.reference_id,
        alignment.reference_start,
        alignment.reference_end,
        alignment.score,
        alignment.mismatches,
        if alignment.reverse_strand { "-" } else { "+" }
    )
}

/// The dump's thirteen joint cases, restated as it built them.
fn joint_cases() -> Vec<(&'static str, Vec<Vec<Alignment>>, i32)> {
    vec![
        ("no-unitigs", vec![], 1000),
        (
            "one-unitig",
            vec![vec![
                alignment(0, 1000, 1100, 100, 0, false),
                alignment(0, 5000, 5100, 90, 2, false),
                alignment(1, 1000, 1100, 80, 4, false),
            ]],
            1000,
        ),
        (
            "two-same-strand",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(0, 1050, 1150, 95, 1, false)],
            ],
            1000,
        ),
        (
            "two-opposite-strands",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(0, 1050, 1150, 95, 1, true)],
            ],
            1000,
        ),
        (
            "far-apart-narrow",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(0, 3000, 3100, 95, 1, false)],
            ],
            1000,
        ),
        (
            "far-apart-wide",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(0, 3000, 3100, 95, 1, false)],
            ],
            100_000,
        ),
        (
            "best-score-kept",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![
                    alignment(0, 1050, 1150, 95, 1, false),
                    alignment(0, 1060, 1160, 120, 3, false),
                ],
            ],
            1000,
        ),
        (
            "two-loci",
            vec![
                vec![
                    alignment(0, 1000, 1100, 100, 0, false),
                    alignment(0, 50000, 50100, 98, 1, false),
                ],
                vec![
                    alignment(0, 1050, 1150, 95, 1, false),
                    alignment(0, 50050, 50150, 93, 2, false),
                ],
            ],
            1000,
        ),
        (
            "one-sided",
            vec![
                vec![
                    alignment(0, 1000, 1100, 100, 0, false),
                    alignment(0, 90000, 90100, 99, 0, false),
                ],
                vec![alignment(0, 1050, 1150, 95, 1, false)],
            ],
            1000,
        ),
        (
            "different-contigs",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(1, 1000, 1100, 95, 1, false)],
            ],
            1000,
        ),
        (
            "three-unitigs",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(0, 1050, 1150, 95, 1, false)],
                vec![alignment(0, 1080, 1180, 90, 2, false)],
            ],
            1000,
        ),
        (
            "three-unitigs-one-missing",
            vec![
                vec![alignment(0, 1000, 1100, 100, 0, false)],
                vec![alignment(0, 1050, 1150, 95, 1, false)],
                vec![alignment(0, 90000, 90100, 90, 2, false)],
            ],
            1000,
        ),
    ]
}

/// The dump sorts both the groups and the alignments inside them, because the reference's own
/// order comes out of a HashSet over identity hashes.
fn sorted(groups: Vec<Vec<Alignment>>) -> Vec<Vec<String>> {
    let mut out: Vec<Vec<String>> = groups
        .into_iter()
        .map(|group| {
            let mut parts: Vec<String> = group.iter().map(describe).collect();
            parts.sort();
            parts
        })
        .collect();
    out.sort();
    out
}

#[test]
fn every_case_matches_the_golden() {
    let text = golden();
    let mut compared = 0;
    for (label, read, variant, tolerance) in cases() {
        assert_eq!(
            supports_variant(&read, &variant, tolerance),
            support(&text, label),
            "{label}"
        );
        compared += 1;
    }
    for (label, unitigs, max_fragment) in joint_cases() {
        assert_eq!(
            sorted(find_joint_alignments(&unitigs, max_fragment)),
            joint(&text, label),
            "{label}"
        );
        compared += 1;
    }
    assert_eq!(compared, 16 + 12, "the cases the golden carries");
}

/// The bases are compared from the offset the coordinate maps to, and a coordinate that fell in a
/// deletion is refused before the bases are looked at.
#[test]
fn a_snp_is_matched_by_bases_unless_the_position_was_deleted() {
    let text = golden();
    assert!(support(&text, "snp-matching"));
    assert!(!support(&text, "snp-not-matching"));
    assert!(!support(&text, "snp-not-covered"));
    assert!(!support(&text, "snp-in-deletion"));

    // The coordinate does have a place in the read, the last base before the deletion. A SNP whose
    // alternate IS that base is still refused, so it is the operator and nothing else that decides.
    let deleted = read(1000, "3M5D12M", "ACGTACGTACGTACG");
    assert!(!supports_variant(&deleted, &variant(1005, "A", "T"), 0));
    // A read with no deletion at the same offset does support a SNP.
    assert!(supports_variant(
        &read(1000, "20M", "ACGTACGTACGTACGTACGT"),
        &variant(1005, "A", "C"),
        0
    ));
}

/// The sum has to land on the offset exactly, and an insertion's own bases push the offset past
/// where the sum can reach.
#[test]
fn an_insertion_is_never_supported_by_an_insertion_at_tolerance_zero() {
    let text = golden();
    assert!(support(&text, "del-exact-deletion"), "a deletion is");
    assert!(support(&text, "ins-exact-clip"), "and a clip supports one");
    assert!(
        !support(&text, "ins-exact-insertion"),
        "but an I cannot be reached"
    );

    // The coordinate maps PAST the inserted bases, so the offset is 9 while the sum reaches 5 and
    // then 9 only after adding the insertion's own length. The deletion's coordinate maps to 5.
    // Widening the tolerance is what reaches the I, and it does so by freezing the sum at 0.
    assert!(support(&text, "ins-tolerant-insertion"));
}

/// A soft clip after a hard one is counted from the read's first base, a symbolic allele is a
/// deletion for having no bases, and `*` is a base no read has.
#[test]
fn clips_and_alleles_the_golden_has_none_of() {
    let bases = "ACGTACGTACGTACGTACGT";
    let clipped = read(1010, "5H10S10M", bases);
    assert!(supports_variant(&clipped, &variant(1005, "A", "C"), 0));
    assert!(!supports_variant(&clipped, &variant(1005, "A", "G"), 0));

    let symbolic = variant(1005, "A", "<DEL>");
    assert!(supports_variant(
        &read(1000, "5M4D15M", bases),
        &symbolic,
        0
    ));
    let inserted = read(1000, "5M4I11M", bases);
    assert!(!supports_variant(&inserted, &symbolic, 100));
    // It is no SNP, so its place inside a deletion does not refuse it.
    let deleted = read(1000, "3M5D12M", &bases[..15]);
    assert!(supports_variant(&deleted, &symbolic, 100));

    assert!(!supports_variant(
        &read(1000, "20M", bases),
        &variant(1005, "A", "*"),
        0
    ));
}

/// A sum that steps over the offset never lands on it, and the loop stops advancing once one
/// element is within tolerance.
#[test]
fn the_tolerance_loop_freezes_the_sum() {
    let text = golden();
    assert!(
        !support(&text, "del-stepped-over"),
        "6M steps 0 to 6 over 5"
    );
    assert!(!support(&text, "tolerance-0"));
    assert!(support(&text, "tolerance-5"));
    assert!(support(&text, "tolerance-100"));
    // The freeze is not a licence to match anything: a D still cannot support an insertion at any
    // tolerance.
    assert!(!support(&text, "tolerance-100-insertion"));

    // The read at tolerance 5 has its indel at a sum of 12, seven away from the offset of 5. It
    // matches because the first element already qualifies and the sum never moves.
    let far = read(1000, "12M4D8M", "ACGTACGTACGTACGTACGT");
    assert!(!supports_variant(&far, &variant(1005, "ACGTA", "A"), 4));
    assert!(supports_variant(&far, &variant(1005, "ACGTA", "A"), 5));
}

/// Same strand, within the padding, and the best score of each unitig.
#[test]
fn two_unitigs_join_only_on_the_same_strand() {
    let text = golden();
    assert_eq!(joint(&text, "two-same-strand").len(), 1);
    assert!(joint(&text, "two-opposite-strands").is_empty());
    assert!(joint(&text, "different-contigs").is_empty());
    assert!(joint(&text, "far-apart-narrow").is_empty());
    assert_eq!(joint(&text, "far-apart-wide").len(), 1);
    // Three unitigs must ALL reach the locus.
    assert_eq!(joint(&text, "three-unitigs").len(), 1);
    assert!(joint(&text, "three-unitigs-one-missing").is_empty());
    // The higher-scoring of two candidates is the one kept, even though it is further away.
    assert_eq!(
        joint(&text, "best-score-kept"),
        vec![vec![
            "0:1000-1100/100/0/+".to_string(),
            "0:1060-1160/120/3/+".to_string()
        ]]
    );
    // One unitig makes each alignment its own group; none makes none.
    assert_eq!(joint(&text, "one-unitig").len(), 3);
    assert!(joint(&text, "no-unitigs").is_empty());
    // A locus only one unitig reaches is dropped, so two candidates give one group.
    assert_eq!(joint(&text, "one-sided").len(), 1);
    assert_eq!(joint(&text, "two-loci").len(), 2);
}

/// Both intervals are padded by half the length, rounded down, and must then share a base.
#[test]
fn two_unitigs_join_when_the_length_spans_the_gap() {
    let joined = |gap: i32, length: i32| {
        let unitigs = [1000, 1100 + gap].map(|at| vec![alignment(0, at, at + 100, 90, 0, false)]);
        !find_joint_alignments(&unitigs, length).is_empty()
    };
    assert!(joined(900, 1000));
    assert!(joined(999, 1000));
    assert!(!joined(1000, 1000));
    assert!(joined(997, 999));
    assert!(!joined(998, 999));
    // A negative length narrows them, here to nothing.
    assert!(!joined(-100, -200));
}

/// Of several alignments of one score the leftmost is kept, as in broadinstitute/gatk#9618.
#[test]
fn the_leftmost_of_equal_alignments_is_kept() {
    let near = alignment(0, 1050, 1150, 95, 1, false);
    let far = alignment(0, 1200, 1300, 95, 4, false);
    let first = vec![alignment(0, 1000, 1100, 100, 0, false)];
    let groups = find_joint_alignments(&[first, vec![far, near.clone()]], 1000);
    assert_eq!(groups[0][1], near);
}

/// Another contig filters outright; otherwise BOTH differences must fall below their thresholds.
#[test]
fn the_filter_needs_both_differences() {
    let on_chr1 = vec![alignment(0, 1000, 1100, 100, 0, false)];
    let on_chr2 = vec![alignment(1, 1000, 1100, 100, 0, false)];

    // The best joint alignment on another contig, which is decided before any threshold.
    let elsewhere = decide(std::slice::from_ref(&on_chr2), 0, 100, 0.02, 0.02);
    assert!(elsewhere.filtered);
    assert_eq!(elsewhere.score_difference, None);
    assert_eq!(elsewhere.joint_alignment_count, 1);

    // One joint alignment on the right contig: nothing to compare, nothing filtered.
    let single = decide(std::slice::from_ref(&on_chr1), 0, 100, 0.02, 0.02);
    assert!(!single.filtered);
    assert_eq!(single.score_difference, None);

    // Two of them, close in score and in mismatches: a multimapping, so filtered.
    let close = vec![
        on_chr1.clone(),
        vec![alignment(0, 50000, 50100, 99, 0, false)],
    ];
    let decision = decide(&close, 0, 100, 0.02, 0.02);
    assert!(decision.filtered);
    assert_eq!(decision.score_difference, Some(1));
    assert_eq!(decision.joint_alignment_count, 2);

    // A clear score difference alone lifts the filter, even with the mismatches equal.
    let clear_score = vec![
        on_chr1.clone(),
        vec![alignment(0, 50000, 50100, 50, 0, false)],
    ];
    assert!(!decide(&clear_score, 0, 100, 0.02, 0.02).filtered);
    // And a clear MISMATCH difference alone lifts it too, with the scores one apart.
    let clear_mismatches = vec![
        on_chr1.clone(),
        vec![alignment(0, 50000, 50100, 99, 40, false)],
    ];
    let by_mismatches = decide(&clear_mismatches, 0, 100, 0.02, 0.02);
    assert!(!by_mismatches.filtered);
    assert_eq!(by_mismatches.score_difference, Some(1), "still reported");

    assert_eq!(ALIGNMENT_ARTIFACT_FILTER_NAME, "alignment");
}

/// The consensus of pileups: a base for each locus, but where deletions make up half of it; the
/// commonest insertion where more than half of the reads have one; and nothing of a locus only one
/// read covers, or of a unitig of 30 bases. Each expectation is what `getUnitigs` answered.
#[test]
fn unitigs_are_the_consensus_of_contiguous_pileups() {
    let mut header = SamHeader::new();
    header.sequences.push(SequenceRecord::new("chr1", 100_000));
    let mut group = ReadGroup::new("g");
    group.attributes.set("SM", "s");
    header.read_groups.push(group);
    let samples = ["s".to_string()];
    let of = |reads: &[(i32, &str, &str)]| -> Vec<String> {
        let reads: Vec<BamRecord> = (reads.iter())
            .map(|(start, cigar, bases)| read(*start, cigar, bases))
            .collect();
        (unitigs(&reads, &header, &samples)
            .expect("the unitigs")
            .iter())
        .map(|unitig| String::from_utf8_lossy(unitig).into_owned())
        .collect()
    };
    let bases = "ACGGTCATTGCAGGCTTAACCGTTAGGCATCCGATTACAGGCTTTAGACCATGCAAGTCC";
    let whole = (100, "60M", bases);
    let with = |at: usize, removed: usize, added: &str| {
        format!("{}{added}{}", &bases[..at], &bases[at + removed..])
    };

    // The first locus has one read, and the one other base is outvoted.
    let other = with(20, 1, "T");
    let staggered = [whole, (101, "59M", &other[1..]), (102, "58M", &bases[2..])];
    assert_eq!(of(&staggered), [&bases[1..]]);
    assert!(of(&[whole]).is_empty());

    // Two reads side by side are one unitig; past a locus without reads is another; 30 are too few.
    let short = &bases[..30];
    let gap = [whole, whole, (160, "30M", short), (160, "30M", short)];
    let after = [(191, "60M", bases), (191, "60M", bases)];
    let few = [(300, "30M", short), (300, "30M", short)];
    let joined = format!("{bases}{short}");
    assert_eq!(
        of(&[&gap[..], &after, &few].concat()),
        [joined.as_str(), bases]
    );

    // Two of five reads are half of them, an integer division.
    let less = with(25, 2, "");
    let deleted = (100, "25M2D33M", less.as_str());
    assert_eq!(
        of(&[deleted, deleted, whole, whole, whole]),
        [less.as_str()]
    );
    assert_eq!(of(&[deleted, whole, whole, whole, whole]), [bases]);

    // Of two insertions as common the one a `HashMap` gives first, whichever read comes first.
    let (ca, gt) = (with(25, 0, "CA"), with(25, 0, "GT"));
    let [ca_read, gt_read] = [&ca, &gt].map(|bases| (100, "25M2I35M", bases.as_str()));
    assert_eq!(
        of(&[ca_read, ca_read, gt_read, gt_read, whole]),
        [gt.as_str()]
    );
    assert_eq!(
        of(&[gt_read, ca_read, ca_read, whole, whole]),
        [ca.as_str()]
    );
    assert_eq!(of(&[ca_read, ca_read, whole, whole]), [bases]);

    // A base no read calls, and one two reads call differently.
    let (uncalled, called) = (with(30, 1, "N"), with(30, 1, "A"));
    let uncalled = (100, "60M", uncalled.as_str());
    assert_eq!(of(&[uncalled, uncalled]), [called.as_str()]);
    assert_eq!(of(&[whole, (100, "60M", &called)]), [called.as_str()]);
}
