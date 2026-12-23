//! Conformance for `GetNormalArtifactData` against GATK 4.6.2.0.
//!
//! Golden from `tools/readfilter-conformance/GetNormalArtifactDataDump.java`.
//!
//! # What this suite is for
//!
//!  * **the seeded draw**, which is only observable when the keep probability is at its floor: of
//!    thirty eligible loci the reference keeps ONE, and the port keeps the same one;
//!  * **the two rejection rules**, one before the draw and one after, so a locus rejected by the
//!    second still consumed a number;
//!  * **the allele being chosen in the normal and counted in the tumour**;
//!  * **and the error probability moving the keep probability and nothing else.**
//!
//! The pileups are built here: the locus walker has its own suites, and what this tool decides is
//! which loci become rows.

use gatk_corpus as corpus;
use gatk_engine::interval::{parse_interval, SimpleInterval};
use gatk_engine::java_random::JavaRandom;
use gatk_engine::pileup::PileupElement;
use gatk_engine::read_group;
use gatk_engine::read_pileup::ReadPileup;
use gatk_tools::get_normal_artifact_data::{
    self, Counted, NormalArtifactRecord, Outcome, Window, DEFAULT_ERROR_PROBABILITY,
    MIN_READ_LENGTH, STANDARD_MUTECT2_READ_FILTERS,
};
use gatk_tools::locus_walker;
use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::read_sam;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_bam::text_parse::parse_cigar;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/normal_artifact_data.txt.gz"),
    )
}

fn file(text: &str, label: &str) -> String {
    let prefix = format!("table\t{label}\t");
    text.lines()
        .find_map(|line| line.strip_prefix(prefix.as_str()))
        .unwrap_or_else(|| panic!("the golden carries {label}"))
        .replace("\\t", "\t")
        .replace("\\n", "\n")
}

/// A forty-base read at chr1:10.
fn read(name: &str, bases: &[u8]) -> BamRecord {
    BamRecord {
        read_name: name.to_string(),
        reference_index: 0,
        alignment_start: 10,
        mapping_quality: 60,
        cigar: Cigar {
            elements: vec![CigarElement {
                op: Op::M,
                length: bases.len() as u32,
            }],
        },
        read_bases: bases.to_vec(),
        base_qualities: vec![30; bases.len()],
        mate_reference_index: -1,
        ..Default::default()
    }
}

/// The fixture's two sequences: one matching the reference from position 10, one all `A`.
fn matching() -> Vec<u8> {
    "CGTA".repeat(10).into_bytes()
}

fn alternate() -> Vec<u8> {
    vec![b'A'; 40]
}

/// The reference bases of chr1, which repeat `ACGT`.
fn reference_base(position: i32) -> u8 {
    b"ACGT"[((position - 1) % 4) as usize]
}

/// The normal: nine matching reads and one carrying the alternate.
fn normal_reads() -> Vec<BamRecord> {
    let mut reads: Vec<BamRecord> = (0..9)
        .map(|index| read(&format!("n{index}"), &matching()))
        .collect();
    reads.push(read("n9", &alternate()));
    reads
}

/// The tumour of the first fixture: seven matching, three carrying the alternate.
fn tumor_reads() -> Vec<BamRecord> {
    let mut reads: Vec<BamRecord> = (0..7)
        .map(|index| read(&format!("t{index}"), &matching()))
        .collect();
    reads.extend((7..10).map(|index| read(&format!("t{index}"), &alternate())));
    reads
}

/// The tumour of the second fixture: ten matching reads and no alternate at all.
fn matching_tumor() -> Vec<BamRecord> {
    (0..10)
        .map(|index| read(&format!("t{index}"), &matching()))
        .collect()
}

fn pileup_at(records: &[BamRecord], position: i32) -> ReadPileup<'_> {
    let offset = position - 10;
    ReadPileup::new(
        "chr1",
        position,
        records
            .iter()
            .filter_map(|record| PileupElement::for_read_and_offset(record, offset))
            .collect(),
    )
}

/// Run the traversal the tool's way: one generator for the whole window, drawn on per candidate.
fn traverse(
    normal: &[BamRecord],
    tumor: &[BamRecord],
    window: std::ops::RangeInclusive<i32>,
    error_probability: f64,
) -> Vec<NormalArtifactRecord> {
    let mut generator = JavaRandom::gatk();
    let mut records = Vec::new();
    for position in window {
        let outcome = get_normal_artifact_data::apply(
            &pileup_at(normal, position),
            &pileup_at(tumor, position),
            reference_base(position),
            error_probability,
            || generator.next_double(),
        );
        if let Outcome::Kept(record) = outcome {
            records.push(*record);
        }
    }
    records
}

#[test]
fn every_table_matches_the_golden() {
    let text = golden();
    let normal = normal_reads();
    let tumor = tumor_reads();

    for (label, window, error) in [
        ("default", 10..=19, DEFAULT_ERROR_PROBABILITY),
        ("high-error", 10..=19, 0.1),
        ("wide", 10..=49, DEFAULT_ERROR_PROBABILITY),
        ("one-locus", 12..=12, DEFAULT_ERROR_PROBABILITY),
        // Position 13's reference is `A`, which the alternate read carries, so nothing is a
        // candidate and the generator is never drawn on.
        ("no-alternate", 13..=13, DEFAULT_ERROR_PROBABILITY),
    ] {
        let records = traverse(&normal, &tumor, window, error);
        assert_eq!(
            get_normal_artifact_data::write(&records),
            file(&text, label),
            "{label}"
        );
    }
}

/// The floor case: thirty eligible loci, a keep probability of 0.05, and three survivors.
///
/// Three is what the seed gives: draws 4, 8 and 11 of `Random(47382911)` are at or below 0.05. The
/// dump resets the generator before each case for exactly this reason -- without the reset the
/// answer would depend on how many candidates the earlier cases had, which is a property of the
/// harness rather than of the tool.
#[test]
fn the_seeded_draw_keeps_three_loci_of_thirty() {
    let text = golden();
    let records = traverse(
        &normal_reads(),
        &matching_tumor(),
        10..=49,
        DEFAULT_ERROR_PROBABILITY,
    );
    assert_eq!(records.len(), 3, "the generator keeps three of the thirty");
    assert_eq!(records[0].downsampling, 0.05, "the floor");
    assert_eq!(records[0].tumor_alt_count, 0);
    assert_eq!(
        get_normal_artifact_data::write(&records),
        file(&text, "floor")
    );
}

/// A normal the BAM does not name leaves an empty normal pileup and therefore no rows.
#[test]
fn an_unknown_normal_sample_produces_a_header_and_nothing_else() {
    let text = golden();
    let records = traverse(&[], &tumor_reads(), 10..=19, DEFAULT_ERROR_PROBABILITY);
    assert!(records.is_empty());
    assert_eq!(
        get_normal_artifact_data::write(&records),
        file(&text, "unknown-normal")
    );
}

/// The first rule draws nothing and the second draws before deciding.
#[test]
fn the_draw_happens_between_the_two_rejection_rules() {
    let normal = normal_reads();
    let tumor = tumor_reads();
    // Position 13's reference is `A`: no normal alternate, so no draw.
    let mut drawn = false;
    let outcome = get_normal_artifact_data::apply(
        &pileup_at(&normal, 13),
        &pileup_at(&tumor, 13),
        reference_base(13),
        DEFAULT_ERROR_PROBABILITY,
        || {
            drawn = true;
            0.5
        },
    );
    assert_eq!(outcome, Outcome::SkippedBeforeDraw);
    assert!(
        !drawn,
        "the first rule rejects before the generator is touched"
    );

    // A locus that passes the first rule always draws, even when the second rejects it.
    let mut drawn = false;
    let outcome = get_normal_artifact_data::apply(
        &pileup_at(&normal, 10),
        &pileup_at(&tumor, 10),
        reference_base(10),
        DEFAULT_ERROR_PROBABILITY,
        || {
            drawn = true;
            // A draw above the keep probability, so this locus is dropped by the draw itself.
            1.0
        },
    );
    assert_eq!(outcome, Outcome::SkippedAfterDraw);
    assert!(drawn);
}

/// Mutect2's filter list, and the read length that keeps a short read out of `apply` entirely.
#[test]
fn the_filter_list_is_twelve_and_holds_a_read_length() {
    assert_eq!(STANDARD_MUTECT2_READ_FILTERS.len(), 12);
    assert!(STANDARD_MUTECT2_READ_FILTERS.contains(&"ReadLengthReadFilter"));
    assert_eq!(MIN_READ_LENGTH, 30);
}

/// The counts taken a read at a time are those of the pileups, at each locus whose normal has an
/// alternate: through every cigar operator, short fragments whose adaptor is left out, and a base
/// or two that differ from the reference, on all loci and on requested ones.
#[test]
fn the_counts_by_read_are_those_of_the_pileups() {
    let mut random = JavaRandom::gatk();
    let mut below = |bound: i32| random.next_int_bound(bound);
    let base_at = |position: i32| b"ACGTNacgtTGCA"[(position * position % 13) as usize];
    let mut sam = String::from(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:4000\n@SQ\tSN:chr2\tLN:4000\n\
         @RG\tID:a\tSM:tumor\n@RG\tID:b\tSM:normal\n@RG\tID:c\n",
    );
    let cigars = [
        "40M",
        "4M2D36M",
        "3S37M",
        "18M3I22M",
        "20M20N20M2S",
        "17M1I2D20M",
        "2H3S14M1P16=2X",
        "3I35M",
        "5N16M3N4D20M",
        "2S3N33M2I",
        "6S",
        "20M0D3M",
        "1M1I1M1D1M",
    ];
    for index in 0..1_200 {
        let contig = if index < 800 { "chr1" } else { "chr2" };
        let start = 100 + index % 800 * 3 / 2 + below(2);
        let cigar = cigars[below(cigars.len() as i32) as usize];
        let (mut position, mut bases) = (start, Vec::new());
        for element in &parse_cigar(cigar).unwrap().elements {
            let length = element.length as i32;
            let of_reference = element.op.consumes_reference_bases();
            if element.op.consumes_read_bases() {
                bases.extend((position..).take(length as usize).map(base_at));
            }
            position += if of_reference { length } else { 0 };
        }
        for _ in 0..below(3) {
            let at = below(bases.len() as i32) as usize;
            bases[at] = b"ACGTNacgt"[below(9) as usize];
        }
        let (flags, next, mate, insert) = match below(5) {
            0 => (1 | 32, "=", start - 3, 12),
            1 => (1 | 16, "=", start + 2, -18),
            2 => (1 | 32, "=", start + 200, 210),
            _ => (0, "*", 0, 0),
        };
        let group = if below(3) == 0 { "b" } else { "a" };
        let length = bases.len();
        let (bases, qualities) = (String::from_utf8(bases).unwrap(), "I".repeat(length));
        sam.push_str(&format!(
            "r{index}\t{flags}\t{contig}\t{start}\t60\t{cigar}\t{next}\t{mate}\t{insert}\t\
             {bases}\t{qualities}\tRG:Z:{group}\n",
        ));
    }
    let (header, mut reads) = read_sam(&sam).expect("the SAM parses");
    reads.sort_by_key(|read| (read.reference_index, read.alignment_start));
    let normal_samples = ["normal".to_string()];
    let is_normal = |element: &&PileupElement| {
        read_group::attribute(element.read, &header, "SM") == Some("normal")
    };
    let intervals = |texts: &[&str]| -> Vec<SimpleInterval> {
        let parsed = texts.iter().map(|text| parse_interval(text, &header));
        parsed.collect::<Result<_, _>>().unwrap()
    };
    let requested = intervals(&[
        "chr1:90-425",
        "chr1:440-460",
        "chr1:461-461",
        "chr2:166-300",
    ]);
    let mut alternates = 0;
    for intervals in [None, Some(&requested[..])] {
        let mut expected = Vec::new();
        locus_walker::for_each_streamed(
            reads.iter().cloned().map(Ok::<_, ()>),
            &header,
            intervals,
            Default::default(),
            &|_| true,
            |one| {
                let elements = &one.context.pileup.elements;
                let base = base_at(one.context.position);
                let counted = |normal: bool| {
                    let own = || elements.iter().filter(|one| is_normal(one) == normal);
                    Counted {
                        counts: get_normal_artifact_data::counts_of(own(), base),
                        size: own().count() as i32,
                    }
                };
                if counted(true).counts != [0.0; 6] {
                    expected.push((counted(true), counted(false)));
                }
                true
            },
        )
        .unwrap();
        let mut counted = Vec::new();
        let mut visit = |normal: &Counted, tumor: &Counted| counted.push((*normal, *tumor));
        let mut window = Window::new(&header, intervals, &normal_samples).unwrap();
        for read in &reads {
            let span = read.alignment_start..read.alignment_end() + 1;
            let bases: Vec<u8> = span.map(base_at).collect();
            window.add(read, &bases, &mut visit).unwrap();
        }
        window.finish(&mut visit);
        assert_eq!(counted, expected, "{intervals:?}");
        alternates += counted.len();
    }
    assert!(alternates > 400, "{alternates}");

    // What the traversal refuses, or a pileup alone can answer.
    let adds = |line: &str| {
        let sam = format!("{}\n{line}\tACGT\tIIII\tRG:Z:b\n", sam.trim_end());
        let read = read_sam(&sam).unwrap().1.pop().unwrap();
        let mut window = Window::new(&header, None, &normal_samples).unwrap();
        let mut visit = |_: &Counted, _: &Counted| ();
        window.add(&reads[200], &[b'N'; 60], &mut visit).unwrap();
        window.add(&read, &[b'N'; 60], &mut visit).is_some()
    };
    assert!(adds("r\t0\tchr1\t900\t60\t4M\t*\t0\t0"));
    assert!(!adds("r\t0\tchr1\t9\t60\t4M\t*\t0\t0"));
    assert!(!adds("r\t0\tchr1\t900\t60\t2D4M\t*\t0\t0"));
    assert!(!adds("r\t0\tchr1\t900\t60\t4M2D\t*\t0\t0"));
    let no_sample = |read: &BamRecord| {
        let mut read = read.clone();
        read.tags.insert(Tag::new(b"RG"), TagValue::Str("c".into()));
        let mut window = Window::new(&header, None, &normal_samples).unwrap();
        window.add(&read, &[b'N'; 60], &mut |_, _| ()).is_none()
    };
    assert!(no_sample(&reads[0]));
    let backwards = intervals(&["chr2:1-5", "chr1:1-5"]);
    assert!(Window::new(&header, Some(&backwards), &normal_samples).is_none());
}
