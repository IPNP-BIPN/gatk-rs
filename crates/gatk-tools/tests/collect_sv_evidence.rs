//! Conformance for `CollectSVEvidence` against GATK 4.6.2.0, compared as all four evidence files
//! of every run and every refusal.
//!
//! Golden from `tools/readfilter-conformance/CollectSVEvidenceDump.java`.
//!
//! # What this suite is for
//!
//!  * **a discordant pair being written once, by one of its two reads**, and at an equal start by
//!    the first of the two SEEN, tracked by name;
//!  * **a read being split only if exactly one end is soft-clipped**, and which end deciding both
//!    the direction and the position;
//!  * **the match length summing every reference-consuming operator**;
//!  * **split positions being counted, and the two directions staying apart**;
//!  * **the site depth reading only biallelic SNPs at new loci**;
//!  * **three quality floors with three different defaults**;
//!  * **an interval no read reaches still being written**;
//!  * **an unpaired read crashing the discordant writer**;
//!  * **and each writer refusing a file name it could not read back.**

use gatk_corpus as corpus;
use gatk_tools::collect_sv_evidence::{
    bad_name_message, empty_intervals_message, split_position, BafSites, Contigs, Depths, Pairs,
    Sites, Splits, DEFAULT_DEPTH_EVIDENCE_MIN_MAPQ, DEFAULT_SITE_DEPTH_MIN_BASEQ,
    DEFAULT_SITE_DEPTH_MIN_MAPQ, NO_OUTPUT_MESSAGE, UNPAIRED_MATE_MESSAGE,
};
use gatk_tools::main_entry::Thrown;
use gatk_tools::sv_evidence_text::{Detail, Kind, Record};
use gatk_tools::sv_feature_codecs::{self, Encoding};
use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
use htsjdk_bam::header::SequenceRecord;
use htsjdk_bam::record::BamRecord;
use htsjdk_vcf::variant::VariantContext;

/// One line of each file, at the zero-based position it is written at.
#[derive(Debug, PartialEq)]
struct DiscordantPair {
    contig: String,
    position: i32,
    strand: bool,
    mate_contig: String,
    mate_position: i32,
    mate_strand: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    Left,
    Right,
}

#[derive(Debug, PartialEq)]
struct SiteDepth {
    contig: String,
    position: i32,
    counts: [i32; 4],
}

#[derive(Debug, PartialEq)]
struct DepthEvidence {
    contig: String,
    start: i32,
    end: i32,
    count: i32,
}

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/collect_sv_evidence.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn section(text: &str, kind: &str, name: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {kind}/{name}")),
    )
}

fn refusal(text: &str, label: &str) -> (String, String) {
    let line = text
        .lines()
        .find_map(|line| line.strip_prefix(&format!("error\t{label}\t")))
        .unwrap_or_else(|| panic!("the golden carries error/{label}"));
    let (class, message) = line.split_once(':').expect("a class and a message");
    (class.to_string(), unescape(message))
}

fn parse_cigar(text: &str) -> Cigar {
    let mut out = Vec::new();
    let mut length = 0;
    for character in text.bytes() {
        if character.is_ascii_digit() {
            length = 10 * length + u32::from(character - b'0');
        } else {
            let op = (0..9)
                .filter_map(Op::from_binary)
                .find(|op| op.to_char() == character)
                .expect("an operator");
            out.push(CigarElement { op, length });
            length = 0;
        }
    }
    Cigar::new(out)
}

const CONTIGS: &[&str] = &["chr1", "chr2"];

fn contigs() -> Contigs {
    let sequences: Vec<SequenceRecord> = (CONTIGS.iter())
        .map(|name| SequenceRecord::new(name, 1_000_000))
        .collect();
    Contigs::new(&sequences, &sequences)
}

/// The reads the golden reports.
fn reads(text: &str) -> Vec<BamRecord> {
    let index = |contig: &str| {
        let index = CONTIGS.iter().position(|name| *name == contig);
        index.expect("a known contig") as i32
    };
    section(text, "bam", "reads")
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            let mut read = BamRecord {
                read_name: columns[0].to_string(),
                flags: columns[1].parse().expect("flags"),
                reference_index: index(columns[2]),
                alignment_start: columns[3].parse().expect("a start"),
                mapping_quality: columns[4].parse().expect("a mapping quality"),
                cigar: parse_cigar(columns[5]),
                read_bases: columns[8].as_bytes().to_vec(),
                base_qualities: columns[9]
                    .split(',')
                    .map(|value| value.parse().expect("a base quality"))
                    .collect(),
                ..BamRecord::default()
            };
            if columns[6] != "." {
                read.mate_reference_index = index(columns[6]);
                read.mate_alignment_start = columns[7].parse().expect("a mate start");
            }
            read
        })
        .collect()
}

/// The reads the tool's own two filters let through: `MappedReadFilter`, `NotDuplicateReadFilter`.
fn walked(reads: &[BamRecord]) -> impl Iterator<Item = &BamRecord> {
    reads.iter().filter(|read| read.flags & 0x404 == 0)
}

fn sites(text: &str) -> Vec<VariantContext> {
    let file = htsjdk_vcf::reader::read_vcf(&section(text, "vcf", "sites"));
    file.expect("a VCF").records
}

fn baf_sites(sites: &[VariantContext]) -> Vec<VariantContext> {
    BafSites::new(sites.iter().cloned().map(Ok))
        .collect::<Result<_, Thrown>>()
        .expect("sites")
}

/// One-based, as the BED codec gives them.
fn intervals(text: &str) -> Vec<(String, i32, i32)> {
    section(text, "bed", "intervals")
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            (
                columns[0].to_string(),
                columns[1].parse::<i32>().expect("a start") + 1,
                columns[2].parse().expect("an end"),
            )
        })
        .collect()
}

fn discordant_pairs(reads: &[BamRecord]) -> Result<Vec<DiscordantPair>, Thrown> {
    let (contigs, mut pairs, mut written) = (contigs(), Pairs::new("s"), Vec::new());
    let mut out = |record: Record| {
        let Detail::Pair {
            strand,
            mate_contig,
            mate_start,
            mate_strand,
        } = record.detail
        else {
            panic!("a pair");
        };
        written.push(DiscordantPair {
            contig: record.contig,
            position: record.start - 1,
            strand,
            mate_contig,
            mate_position: mate_start - 1,
            mate_strand,
        });
        Ok(())
    };
    for read in walked(reads) {
        pairs.apply(read, &contigs, &mut out)?;
    }
    pairs.finish(&contigs, &mut out)?;
    Ok(written)
}

fn split_reads(reads: &[BamRecord]) -> Vec<(String, i32, Side, i32)> {
    let (contigs, mut splits, mut written) = (contigs(), Splits::new("s"), Vec::new());
    let mut out = |record: Record| {
        let Detail::Split { right, count } = record.detail else {
            panic!("a split read");
        };
        let side = if right { Side::Right } else { Side::Left };
        written.push((record.contig, record.start - 1, side, count));
        Ok(())
    };
    for read in walked(reads) {
        splits.apply(read, &contigs, &mut out).expect("a cigar");
    }
    splits.finish(&mut out).expect("a contig");
    written
}

fn site_depths(
    reads: &[BamRecord],
    sites: &[VariantContext],
    min_mapq: i32,
    min_baseq: i32,
) -> Vec<SiteDepth> {
    let (contigs, mut written) = (contigs(), Vec::new());
    let sites = sites.iter().cloned().map(Ok);
    let mut sites = Sites::new("s", sites, &contigs, min_mapq, min_baseq).expect("sites");
    let mut out = |record: Record| {
        let Detail::Site(counts) = record.detail else {
            panic!("a site");
        };
        written.push(SiteDepth {
            contig: record.contig,
            position: record.start - 1,
            counts,
        });
        Ok(())
    };
    for read in walked(reads) {
        sites
            .apply(read, &contigs, &mut out)
            .expect("a mapped read");
    }
    sites.finish(&contigs, &mut out).expect("sites");
    written
}

fn depth_evidence(
    reads: &[BamRecord],
    intervals: &[(String, i32, i32)],
    min_mapq: i32,
) -> Vec<DepthEvidence> {
    let (contigs, mut written) = (contigs(), Vec::new());
    let intervals = intervals.iter().cloned().map(Ok);
    let depths = Depths::new(intervals, &contigs, min_mapq).expect("intervals");
    let mut depths = depths.expect("one at least");
    let mut out = |record: Record| {
        let Detail::Depth(counts) = record.detail else {
            panic!("a depth");
        };
        written.push(DepthEvidence {
            contig: record.contig,
            start: record.start - 1,
            end: record.end,
            count: counts[0],
        });
        Ok(())
    };
    for read in walked(reads) {
        depths.apply(read, &contigs, &mut out).expect("a count");
    }
    depths.finish(&mut out).expect("intervals");
    written
}

fn crashes_on_an_unpaired_read(read: &BamRecord) -> bool {
    match discordant_pairs(std::slice::from_ref(read)) {
        Ok(_) => false,
        Err(thrown) => {
            assert_eq!(thrown.exception, "java.lang.IllegalStateException");
            assert_eq!(thrown.message.as_deref(), Some(UNPAIRED_MATE_MESSAGE));
            true
        }
    }
}

fn measured_pe(text: &str, label: &str) -> Vec<DiscordantPair> {
    section(text, "out", &format!("{label}.pe"))
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            DiscordantPair {
                contig: columns[0].to_string(),
                position: columns[1].parse().expect("a position"),
                strand: columns[2] == "+",
                mate_contig: columns[3].to_string(),
                mate_position: columns[4].parse().expect("a mate position"),
                mate_strand: columns[5] == "+",
            }
        })
        .collect()
}

fn measured_sr(text: &str, label: &str) -> Vec<(String, i32, Side, i32)> {
    section(text, "out", &format!("{label}.sr"))
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            (
                columns[0].to_string(),
                columns[1].parse().expect("a position"),
                if columns[2] == "right" {
                    Side::Right
                } else {
                    Side::Left
                },
                columns[3].parse().expect("a count"),
            )
        })
        .collect()
}

fn measured_sd(text: &str, label: &str) -> Vec<SiteDepth> {
    section(text, "out", &format!("{label}.sd"))
        .lines()
        .filter(|line| !line.is_empty())
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            SiteDepth {
                contig: columns[0].to_string(),
                position: columns[1].parse().expect("a position"),
                counts: [
                    columns[3].parse().expect("A"),
                    columns[4].parse().expect("C"),
                    columns[5].parse().expect("G"),
                    columns[6].parse().expect("T"),
                ],
            }
        })
        .collect()
}

fn measured_rd(text: &str, label: &str) -> Vec<DepthEvidence> {
    section(text, "out", &format!("{label}.rd"))
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            DepthEvidence {
                contig: columns[0].to_string(),
                start: columns[1].parse().expect("a start"),
                end: columns[2].parse().expect("an end"),
                count: columns[3].parse().expect("a count"),
            }
        })
        .collect()
}

#[test]
fn every_evidence_file_matches_the_golden() {
    let text = golden();
    let reads = reads(&text);
    let sites = sites(&text);
    let intervals = intervals(&text);
    let mut compared = 0;

    // The discordant pairs, from the two runs that wrote them.
    for label in ["default", "pe-only"] {
        assert_eq!(
            discordant_pairs(&reads).expect("paired reads"),
            measured_pe(&text, label),
            "{label}"
        );
        compared += 1;
    }
    // The split reads, from the two runs that wrote them.
    for label in ["default", "sr-only"] {
        assert_eq!(split_reads(&reads), measured_sr(&text, label), "{label}");
        compared += 1;
    }
    // The site depths, at the three quality settings that were run.
    for (label, min_mapq, min_baseq) in [
        (
            "default",
            DEFAULT_SITE_DEPTH_MIN_MAPQ,
            DEFAULT_SITE_DEPTH_MIN_BASEQ,
        ),
        ("high-mapq", 30, DEFAULT_SITE_DEPTH_MIN_BASEQ),
        ("low-baseq", DEFAULT_SITE_DEPTH_MIN_MAPQ, 0),
    ] {
        assert_eq!(
            site_depths(&reads, &sites, min_mapq, min_baseq),
            measured_sd(&text, label),
            "{label}"
        );
        compared += 1;
    }
    // The interval depths, at the two mapping-quality floors that were run.
    for (label, min_mapq) in [
        ("default", DEFAULT_DEPTH_EVIDENCE_MIN_MAPQ),
        ("high-mapq", 30),
    ] {
        assert_eq!(
            depth_evidence(&reads, &intervals, min_mapq),
            measured_rd(&text, label),
            "{label}"
        );
        compared += 1;
    }
    assert_eq!(compared, 9, "the evidence files that were written");
}

/// One of the two reads writes it, and at an equal start the FIRST one seen. Two different pairs
/// at one position are still two records, which is what makes the rule about names.
#[test]
fn a_discordant_pair_is_written_once() {
    let text = golden();
    let produced = discordant_pairs(&reads(&text)).expect("paired reads");
    // The pair whose two reads are 500 apart: one record, at the smaller start.
    assert_eq!(
        produced
            .iter()
            .filter(|record| record.position == 1999)
            .count(),
        1
    );
    assert!(!produced.iter().any(|record| record.position == 2499));
    // The pair at one position: one record, and its strands are its own read's.
    let same: Vec<&DiscordantPair> = produced
        .iter()
        .filter(|record| record.position == 2999)
        .collect();
    assert_eq!(same.len(), 1);
    assert!(same[0].strand, "the forward read wrote it");
    assert!(!same[0].mate_strand, "and its mate is reverse");
    // Two DIFFERENT pairs at one position: two records.
    assert_eq!(
        produced
            .iter()
            .filter(|record| record.position == 3999)
            .count(),
        2
    );
    // Across contigs, written by the read on the smaller index only.
    assert_eq!(
        produced
            .iter()
            .filter(|record| record.mate_contig == "chr2")
            .count(),
        1
    );
}

/// Exactly one end, and which end decides both the direction and the position. The match length
/// counts deletions.
#[test]
fn a_read_is_split_only_if_exactly_one_end_is_clipped() {
    let text = golden();
    let reads = reads(&text);
    let of = |name: &str| {
        reads
            .iter()
            .find(|read| read.read_name == name)
            .unwrap_or_else(|| panic!("{name}"))
    };
    let split_position = |read| {
        let split = split_position(read).expect("a cigar");
        split.map(|(position, right)| (position, if right { Side::Right } else { Side::Left }))
    };
    let is_soft_clipped = |read| split_position(read).is_some();
    assert!(is_soft_clipped(of("clipRight")));
    assert!(is_soft_clipped(of("clipLeft")));
    assert!(!is_soft_clipped(of("clipBoth")), "both ends is not a split");
    assert_eq!(split_position(of("clipRight")), Some((10020, Side::Right)));
    assert_eq!(split_position(of("clipLeft")), Some((11000, Side::Left)));
    // 10M5D10M5S: the deletion is counted, so the position is 25 out rather than 20.
    assert_eq!(
        split_position(of("withDeletion")),
        Some((15025, Side::Right))
    );

    // And the golden shows the read clipped at both ends contributing nothing.
    let produced = measured_sr(&text, "default");
    assert!(!produced
        .iter()
        .any(|(_, position, _, _)| (13999..14030).contains(position)));
    // Two reads clipped at one place are a count of two.
    assert!(produced.contains(&("chr1".to_string(), 12019, Side::Right, 1 + 1)));
    // The same position from the two directions stays two records.
    assert!(produced.contains(&("chr1".to_string(), 13019, Side::Left, 1)));
    assert!(produced.contains(&("chr1".to_string(), 13019, Side::Right, 1)));
}

/// A repeated position, a triallelic site and an indel are all walked past.
#[test]
fn the_site_depth_reads_only_biallelic_snps_at_new_loci() {
    let text = golden();
    let all = sites(&text);
    assert_eq!(all.len(), 6);
    let taken = baf_sites(&all);
    assert_eq!(
        taken.iter().map(|site| site.start).collect::<Vec<i64>>(),
        vec![20005, 20012, 50000]
    );
    // Which is exactly what the golden wrote, one record each, zero-based.
    assert_eq!(
        measured_sd(&text, "default")
            .iter()
            .map(|record| record.position)
            .collect::<Vec<i32>>(),
        vec![20004, 20011, 49999]
    );
    // The locus no read covers is still written, with four zeros.
    assert_eq!(measured_sd(&text, "default")[2].counts, [0, 0, 0, 0]);
}

/// Three floors, three defaults, and one filters a read where another filters a base.
#[test]
fn the_three_quality_floors_have_three_defaults() {
    let text = golden();
    assert_eq!(DEFAULT_SITE_DEPTH_MIN_MAPQ, 30);
    assert_eq!(DEFAULT_SITE_DEPTH_MIN_BASEQ, 20);
    assert_eq!(DEFAULT_DEPTH_EVIDENCE_MIN_MAPQ, 0);

    // The low-mapping-quality read is outside the site depth by default and inside the read depth,
    // so raising the depth floor to 30 is what removes it.
    assert_eq!(measured_rd(&text, "default")[0].count, 4);
    assert_eq!(measured_rd(&text, "high-mapq")[0].count, 3);
    // Raising the SITE depth floor to the same 30 changes nothing, because 30 is already the
    // default there.
    assert_eq!(
        measured_sd(&text, "default"),
        measured_sd(&text, "high-mapq")
    );
    // The low-base-quality read needs the floor LOWERED before its base appears at all.
    assert_eq!(measured_sd(&text, "default")[0].counts, [0, 2, 0, 0]);
    assert_eq!(measured_sd(&text, "low-baseq")[0].counts, [0, 3, 0, 0]);
}

/// An interval nothing reaches is written with a count of zero.
#[test]
fn an_interval_no_read_reaches_is_still_written() {
    let text = golden();
    let produced = measured_rd(&text, "default");
    assert_eq!(produced.len(), 3);
    assert_eq!(produced[2].count, 0);
    assert_eq!(produced[2].start, 99999);
}

/// It reports isProperlyPaired as false, so the writer asks it for a mate it does not have.
#[test]
fn an_unpaired_read_crashes_the_discordant_writer() {
    let text = golden();
    let (class, message) = refusal(&text, "unpaired");
    assert_eq!(class, "java.lang.IllegalStateException");
    assert_eq!(message, UNPAIRED_MATE_MESSAGE);
    let lone = BamRecord {
        read_name: "lone".to_string(),
        reference_index: 0,
        alignment_start: 1000,
        mapping_quality: 60,
        cigar: parse_cigar("20M"),
        read_bases: b"ACGTACGTACGTACGTACGT".to_vec(),
        base_qualities: vec![30; 20],
        ..BamRecord::default()
    };
    assert!(crashes_on_an_unpaired_read(&lone));
    // Every read in the main fixture is properly paired, which is why the other runs survive.
    assert!(!reads(&text).iter().any(crashes_on_an_unpaired_read));
}

/// No output at all, four wrong file names each with its own wording, and an empty interval file.
#[test]
fn the_seven_refusals() {
    let text = golden();
    assert_eq!(refusal(&text, "no-output").1, NO_OUTPUT_MESSAGE);
    for (label, kind) in [
        ("bad-pe-name", Kind::Pair),
        ("bad-sr-name", Kind::Split),
        ("bad-sd-name", Kind::Site),
        ("bad-rd-name", Kind::Depth),
    ] {
        let (class, message) = refusal(&text, label);
        assert_eq!(
            class, "org.broadinstitute.hellbender.exceptions.UserException",
            "{label}"
        );
        assert_eq!(
            message,
            bad_name_message(kind, "<dir>/wrong.txt"),
            "{label}"
        );
    }
    // The four messages are four different messages, not one wording repeated.
    let wordings: Vec<String> = [Kind::Pair, Kind::Split, Kind::Site, Kind::Depth]
        .into_iter()
        .map(|kind| bad_name_message(kind, "x"))
        .collect();
    let mut unique = wordings.clone();
    unique.sort();
    unique.dedup();
    assert_eq!(unique.len(), 4);

    assert_eq!(
        refusal(&text, "empty-intervals").1,
        empty_intervals_message("<dir>/empty.bed")
    );
}

/// Which codec a name selects is the codecs' `canDecode`, not a list of three endings.
#[test]
fn a_name_selects_its_codec() {
    let encoding = |kind: Kind, name: &str| {
        sv_feature_codecs::find(name)
            .filter(|codec| codec.feature_type == kind.class())
            .map(|codec| codec.encoding)
    };
    let text = Encoding::Text {
        block_compressed: false,
    };
    let compressed = Encoding::Text {
        block_compressed: true,
    };
    for (kind, name, expected) in [
        (Kind::Pair, "out/x.pe.txt", Some(text)),
        (Kind::Pair, "out/x.PE.TXT", Some(text)),
        (Kind::Split, "x.sr.txt.gz", Some(compressed)),
        (Kind::Site, "x.SD.TXT.BGZ", Some(compressed)),
        (Kind::Depth, "x.rd.txt.gzip", Some(compressed)),
        (Kind::Depth, "x.rd.txt.bgzf", Some(compressed)),
        (Kind::Pair, "x.pe.bci", Some(Encoding::Bci)),
        (Kind::Split, "x.SR.BCI", Some(Encoding::Bci)),
        // One block-compressed extension is stripped, and only by the text codec.
        (Kind::Pair, "x.pe.txt.gz.gz", None),
        (Kind::Pair, "x.pe.bci.gz", None),
        // Each writer answers for its own kind and no other.
        (Kind::Pair, "x.sr.txt", None),
        (Kind::Site, "x.rd.bci", None),
        (Kind::Depth, "wrong.txt", None),
    ] {
        assert_eq!(encoding(kind, name), expected, "{kind:?} {name}");
    }
}
