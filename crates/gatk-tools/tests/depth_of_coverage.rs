//! Conformance for `DepthOfCoverage` against GATK 4.6.2.0, compared as the per-locus table of every
//! run that wrote one, the set of files every run wrote, and every refusal.
//!
//! Golden from `tools/readfilter-conformance/DepthOfCoverageDump.java`.
//!
//! The cumulative tables and the per-sample summaries are recomputed from the run's own per-locus
//! table. The interval and gene tables are too, in one case from the oracle's lines.
//!
//! # What this suite is for
//!
//!  * **every base of the interval being a row**, covered or not;
//!  * **the partition being the sample**, not the read group;
//!  * **`--min-base-quality` filtering a base rather than a read**, and a ceiling doing the same;
//!  * **the base-count breakdown's `A: C: G: T: N:` order**;
//!  * **each omission removing its own files**;
//!  * **and a base quality outside the byte range failing two different ways.**

use gatk_corpus as corpus;
use gatk_tools::depth_of_coverage::{
    base_counts, check_base_quality, per_locus, per_locus_header, per_locus_row, written_suffixes,
    CoverageError, Omissions, Read, BASE_COUNT_ORDER,
};

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/depth_of_coverage.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn line(text: &str, kind: &str, name: &str) -> String {
    text.lines()
        .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
        .unwrap_or_else(|| panic!("the golden carries {kind}/{name}"))
        .to_string()
}

fn refusal(text: &str, label: &str) -> (String, String) {
    let row = text
        .lines()
        .find_map(|line| line.strip_prefix(&format!("error\t{label}\t")))
        .unwrap_or_else(|| panic!("the golden carries error/{label}"));
    let (class, message) = row.split_once(':').expect("a class and a message");
    (class.to_string(), message.to_string())
}

fn samples() -> Vec<String> {
    vec!["sampleA".to_string(), "sampleB".to_string()]
}

/// The five reads the dump wrote, with the bases it generated for them.
fn reads() -> Vec<Read> {
    let of = |name: &str, sample: &str, start: i32, length: usize, quality: i32| {
        let mut bases = String::new();
        while bases.len() < length {
            bases.push_str("ACGT");
        }
        Read {
            name: name.to_string(),
            sample: sample.to_string(),
            contig: "chr1".to_string(),
            start,
            bases: bases.as_bytes()[..length].to_vec(),
            base_qualities: vec![quality; length],
        }
    };
    vec![
        of("a1", "sampleA", 1000, 10, 30),
        of("a2", "sampleA", 1000, 10, 30),
        of("b1", "sampleB", 1000, 5, 30),
        of("lowq", "sampleB", 1000, 10, 5),
        of("highq", "sampleB", 1000, 10, 60),
    ]
}

/// The per-locus table one run wrote, rendered by the port.
fn rendered(minimum: i32, maximum: i32, print_base_counts: bool) -> String {
    let samples = samples();
    let mut out = per_locus_header(&samples, print_base_counts);
    out.push('\n');
    for locus in per_locus(&reads(), &samples, "chr1", 995, 1015, minimum, maximum) {
        out.push_str(&per_locus_row(&locus, print_base_counts));
        out.push('\n');
    }
    out
}

#[test]
fn every_per_locus_table_matches_the_golden() {
    let text = golden();
    let mut compared = 0;
    for (label, minimum, maximum, print_base_counts) in [
        ("default", 0, 127, false),
        ("base-counts", 0, 127, true),
        ("min-baseq", 10, 127, false),
        ("max-baseq", 0, 40, false),
        ("omit-locus-table", 0, 127, false),
        ("omit-per-sample", 0, 127, false),
        ("omit-intervals", 0, 127, false),
    ] {
        assert_eq!(
            rendered(minimum, maximum, print_base_counts),
            unescape(&line(&text, "out", &format!("{label}.base"))),
            "{label}"
        );
        compared += 1;
    }
    assert_eq!(compared, 7, "the runs that wrote a per-locus table");
}

#[test]
fn every_run_wrote_the_files_its_arguments_ask_for() {
    let text = golden();
    let mut compared = 0;
    for (label, omissions) in [
        ("default", Omissions::default()),
        (
            "omit-locus-table",
            Omissions {
                locus_table: true,
                ..Omissions::default()
            },
        ),
        (
            "omit-per-base",
            Omissions {
                depth_output_at_each_base: true,
                ..Omissions::default()
            },
        ),
        (
            "omit-per-sample",
            Omissions {
                per_sample_statistics: true,
                ..Omissions::default()
            },
        ),
        (
            "omit-intervals",
            Omissions {
                interval_statistics: true,
                ..Omissions::default()
            },
        ),
    ] {
        assert_eq!(
            written_suffixes(&omissions).join(","),
            line(&text, "files", label),
            "{label}"
        );
        compared += 1;
    }
    assert_eq!(compared, 5, "the omissions the golden carries");
}

/// Every base of the interval, including the five before the reads and the five after.
#[test]
fn every_base_of_the_interval_is_a_row() {
    let table = per_locus(&reads(), &samples(), "chr1", 995, 1015, 0, 127);
    assert_eq!(table.len(), 21, "the interval's length, not the reads'");
    assert_eq!(table[0].position, 995);
    assert_eq!(table[0].total_depth(), 0, "before any read");
    assert_eq!(table.last().expect("a row").position, 1015);
    assert_eq!(table.last().expect("a row").total_depth(), 0, "after them");
    // The reads themselves cover 1000 to 1009.
    assert!(table.iter().any(|locus| locus.total_depth() > 0));
    assert_eq!(
        table.iter().filter(|locus| locus.total_depth() > 0).count(),
        10
    );
}

/// The two read groups of sampleA are ONE column of depth two.
#[test]
fn the_partition_is_the_sample() {
    let table = per_locus(&reads(), &samples(), "chr1", 1000, 1000, 0, 127);
    assert_eq!(
        table[0].depths.len(),
        2,
        "two samples, not three read groups"
    );
    assert_eq!(table[0].depths[0], 2, "sampleA's two read groups");
    assert_eq!(table[0].depths[1], 3, "sampleB's three reads");
    assert_eq!(table[0].total_depth(), 5);
    // The average divides by the SAMPLES, so it is 2.5 rather than 5 over three groups.
    assert!((table[0].average_depth() - 2.5).abs() < 1e-12);
}

/// A base, not a read, and from both directions.
#[test]
fn the_quality_bounds_filter_a_base() {
    // The floor removes the quality-5 read's bases and nothing else.
    let raised = per_locus(&reads(), &samples(), "chr1", 1000, 1000, 10, 127);
    assert_eq!(raised[0].depths[0], 2, "sampleA is untouched");
    assert_eq!(raised[0].depths[1], 2, "sampleB loses one");
    // The ceiling removes the quality-60 read's, which is a filter from above.
    let lowered = per_locus(&reads(), &samples(), "chr1", 1000, 1000, 0, 40);
    assert_eq!(lowered[0].depths[1], 2);
    assert!(base_counts(30, 0, 127));
    assert!(!base_counts(60, 0, 40), "the ceiling is inclusive");
    assert!(base_counts(40, 0, 40));
    assert!(!base_counts(5, 10, 127));
    assert!(base_counts(10, 10, 127), "and so is the floor");
}

/// A fixed order, each pair followed by a space.
#[test]
fn the_base_counts_are_a_fixed_order() {
    assert_eq!(BASE_COUNT_ORDER, b"ACGTND");
    let table = per_locus(&reads(), &samples(), "chr1", 1000, 1000, 0, 127);
    let row = per_locus_row(&table[0], true);
    assert!(row.contains("A:2 C:0 G:0 T:0 N:0 "), "{row}");
    assert!(row.ends_with(' '), "every row ends with the trailing space");
    // The header names a base-counts column per sample only when it was asked for.
    assert!(per_locus_header(&samples(), true).contains("sampleA_base_counts"));
    assert!(!per_locus_header(&samples(), false).contains("base_counts"));
}

/// Two arguments that cannot be used together, and two ways for a quality to be out of range.
#[test]
fn the_three_refusals() {
    let text = golden();

    let (class, message) = refusal(&text, "both-interval-arguments");
    assert_eq!(
        class,
        "org.broadinstitute.barclay.argparser.CommandLineException"
    );
    let produced = CoverageError::MutuallyExclusive {
        argument: "omit-interval-statistics".to_string(),
        other: "calculate-coverage-over-genes".to_string(),
    };
    assert!(
        message.starts_with(&produced.message()),
        "{message} against {}",
        produced.message()
    );

    let (class, message) = refusal(&text, "quality-too-high");
    assert_eq!(
        class,
        "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue"
    );
    let produced = check_base_quality("min-base-quality", 200).expect_err("out of the byte range");
    assert_eq!(
        produced,
        CoverageError::BadByte {
            argument: "min-base-quality".to_string(),
            value: "200".to_string()
        }
    );
    assert!(message.starts_with(&produced.message()), "{message}");

    let (class, message) = refusal(&text, "quality-negative");
    assert_eq!(
        class,
        "org.broadinstitute.barclay.argparser.CommandLineException$OutOfRangeArgumentValue"
    );
    let produced = check_base_quality("min-base-quality", -1).expect_err("below the range");
    assert_eq!(
        produced,
        CoverageError::OutOfRange {
            argument: "min-base-quality".to_string(),
            value: "-1".to_string(),
            minimum: 0.0,
            maximum: 127.0
        }
    );
    assert!(message.starts_with(&produced.message()), "{message}");

    // The two failures are different exceptions, which is what makes -1 and 200 different cases.
    assert_ne!(
        refusal(&text, "quality-too-high").0,
        refusal(&text, "quality-negative").0
    );
    // A quality inside the range is accepted.
    assert!(check_base_quality("min-base-quality", 10).is_ok());
    assert!(check_base_quality("min-base-quality", 127).is_ok());
}

/// The `intervals-partitions` case of the dump, sample partition, recomputed from its per-base
/// depths: the two `-L` intervals and the genes over chr1:995-1015 less chr1:1001-1002, binned at
/// 1..10 in four, thresholds 2 and 4. Expected lines from the oracle's run of that case.
#[test]
fn gene_and_interval_tables_match_the_reference() {
    use gatk_tools::depth_of_coverage::{
        bin_endpoints, read_refseq, summary_line, target_table, track, update_target_table, Locus,
        Span,
    };
    let genes = read_refseq(concat!(
        "0\tNM_1\tchr1\t+\t995\t1012\t995\t1012\t2\t995,1004,\t1000,1012,\t0\tGENEA\tcmpl\tcmpl\t0,0,\n",
        "0\tNM_2\tchr1\t-\t979\t997\t979\t997\t1\t979,\t997,\t0\tGENEB\tcmpl\tcmpl\t0,\n",
        "0\tNM_3\tchr1\t+\t4999\t5010\t4999\t5010\t1\t4999,\t5010,\t0\tGENEC\tcmpl\tcmpl\t0,\n",
        "0\tNM_4\tchr1\t+\t1009\t1030\t1009\t1030\t2\t1009,1025,\t1015,1030,\t0\tGENED\tcmpl\tcmpl\t0,0,\n",
        "0\tNM_5\tchr1\t+\t1000\t1003\t1000\t1003\t1\t1100,\t1110,\t0\tGENEE\tcmpl\tcmpl\t0,\n",
        "0\tNM_6\tchr1\t+\t1000\t1008\t1000\t1000\t1\t1000,\t1008,\t0\tGENEZ\tcmpl\tcmpl\t0,\n",
    ))
    .unwrap();
    assert_eq!(genes.len(), 5, "GENEZ has no coding length");
    let loci: Vec<Locus> = (995..=1000)
        .chain(1003..=1015)
        .map(|position| {
            let (a, b) = match position {
                1000..=1004 => (2, 3),
                1005..=1009 => (2, 2),
                _ => (0, 0),
            };
            Locus {
                contig: "chr1".to_string(),
                position,
                depths: vec![a, b],
                base_counts: vec![[0; 6]; 2],
            }
        })
        .collect();
    let endpoints = bin_endpoints(1, 10, 4);
    assert_eq!(endpoints, [1, 2, 3, 4, 10]);
    let thresholds = [2, 4];

    let closed = track(
        loci.iter().cloned().map(|locus| (locus, true)),
        &genes,
        2,
        &endpoints,
    );
    let lines: Vec<String> = closed
        .iter()
        .map(|(at, stats)| {
            summary_line(&genes[*at].name, stats, 0..2, &endpoints, &thresholds, ',')
        })
        .collect();
    assert_eq!(
        lines,
        [
            "GENEB,0,0.00,0,0.00,1,1,1,0.0,0.0,0,0.00,1,1,1,0.0,0.0",
            "GENEE,0,NaN,0,NaN,1,1,1,NaN,NaN,0,NaN,1,1,1,NaN,NaN",
            "GENEA,25,1.92,12,0.92,1,1,3,46.2,0.0,13,1.00,1,1,3,46.2,0.0",
            "GENED,0,0.00,0,0.00,1,1,1,0.0,0.0,0,0.00,1,1,1,0.0,0.0",
        ]
    );

    let spans: Vec<Span> = [(995, 1015), (1003, 1007)]
        .into_iter()
        .map(|(start, end)| Span {
            name: format!("chr1:{start}-{end}"),
            contig: "chr1".to_string(),
            start,
            end,
            exons: Vec::new(),
        })
        .collect();
    let mut table = vec![vec![0i64; endpoints.len() + 1]; 2];
    for (_, stats) in track(
        loci.into_iter().map(|locus| (locus, true)),
        &spans,
        2,
        &endpoints,
    ) {
        update_target_table(&mut table, &stats, 0..2);
    }
    assert_eq!(
        target_table(&table, &endpoints, ','),
        "Number_of_sources,depth>=0,depth>=1,depth>=2,depth>=3,depth>=4,depth>=10\n\
         At_least_1_samples,2,1,1,0,0,0\n\
         At_least_2_samples,2,1,1,0,0,0\n"
    );
}

/// The whole run's tables: the per-sample histograms and summaries and, with the locus table, the
/// cumulative counts and proportions, over the default binning (1..500 in 499) and threshold (15).
#[test]
fn the_cumulative_tables_and_per_sample_summaries_match_the_golden() {
    use gatk_tools::depth_of_coverage::{
        bin_endpoints, cumulative_tables, sample_statistics, sample_summary, update_locus_counts,
        Stats,
    };
    let text = golden();
    let samples = samples();
    let endpoints = bin_endpoints(1, 500, 499);
    let mut stats = Stats::new(2, &endpoints);
    let mut counts = vec![vec![0i64; endpoints.len() + 1]; 2];
    for locus in per_locus(&reads(), &samples, "chr1", 995, 1015, 0, 127) {
        stats.update(&locus.depths, &endpoints);
        update_locus_counts(&mut counts, &locus.depths, &endpoints);
    }
    let (table, proportions) =
        cumulative_tables("sample", &counts, &samples, &stats, 0..2, &endpoints, ',');
    let mut compared = 0;
    for label in [
        "default",
        "omit-per-base",
        "omit-locus-table",
        "omit-per-sample",
        "omit-intervals",
    ] {
        let mut expect = |suffix: &str, ours: &str| {
            let name = format!("{label}.sample_{suffix}");
            if text
                .lines()
                .any(|line| line.starts_with(&format!("out\t{name}=")))
            {
                assert_eq!(ours, unescape(&line(&text, "out", &name)), "{name}");
                compared += 1;
            }
        };
        expect("cumulative_coverage_counts", &table);
        expect("cumulative_coverage_proportions", &proportions);
        expect(
            "statistics",
            &sample_statistics(&samples, &stats, 0..2, &endpoints, ','),
        );
        expect(
            "summary",
            &sample_summary(&samples, &stats, 0..2, &endpoints, &[15], ','),
        );
    }
    assert!(compared >= 12, "{compared} tables compared");
}

/// The window counts a read at a time what the pileups count a locus at a time: every cigar
/// operator, a short fragment on either strand, the quality bounds and lower-case bases.
#[test]
fn the_window_counts_what_the_pileups_count() {
    use gatk_tools::depth_of_coverage::{count_pileup, Element, Locus, Window};
    use gatk_tools::locus_walker;
    use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
    use htsjdk_bam::record::BamRecord;
    use htsjdk_bam::tag::{Tag, TagValue, Tags};

    let mut header = SamHeader::default();
    header.sequences.push(SequenceRecord::new("chr1", 20_000));
    for (id, sample) in [("rg0", "sampleA"), ("rg1", "sampleB")] {
        let mut group = ReadGroup::new(id);
        group.attributes.set("SM", sample);
        header.read_groups.push(group);
    }
    // Start, cigar, flags, insert size, mate start.
    let cases = [
        (100, "3S10M", 0, 0, 0),
        (100, "10M", 1 | 32, 8, 98),
        (101, "10M", 1 | 16, -8, 104),
        (102, "4M3D4M2S", 0, 0, 0),
        (103, "4M2I4M", 1 | 32, 300, 390),
        (104, "2H4M20N4M", 0, 0, 0),
        (104, "5N4M3N2D1M", 0, 0, 0),
        (104, "2S5N4M1P2=2X", 0, 0, 0),
        (9_000, "6M", 0, 0, 0),
    ];
    let reads: Vec<BamRecord> = cases
        .iter()
        .enumerate()
        .map(|(at, (start, cigar, flags, insert, mate))| {
            let cigar = htsjdk_bam::text_parse::parse_cigar(cigar).expect("a cigar");
            let length = cigar.read_length() as usize;
            let mut tags = Tags::new();
            tags.insert(Tag::new(b"RG"), TagValue::Str(format!("rg{}", at % 2)));
            BamRecord {
                read_name: format!("r{at}"),
                flags: *flags,
                reference_index: 0,
                alignment_start: *start,
                mapping_quality: 60,
                cigar,
                mate_reference_index: 0,
                mate_alignment_start: *mate,
                inferred_insert_size: *insert,
                read_bases: (0..length).map(|i| b"ACGTNacgt"[(i + at) % 9]).collect(),
                base_qualities: (0..length).map(|i| [30, 5, 60, 10][(i + at) % 4]).collect(),
                tags,
            }
        })
        .collect();
    let columns = [[0usize], [1]];
    let mut counted = 0;
    for deletions in [false, true] {
        let options = locus_walker::Options {
            include_deletions: deletions,
            include_ns: true,
            ..Default::default()
        };
        let mut piled = std::collections::HashMap::new();
        for context in
            locus_walker::stream(&reads, &header, options, &|_| true).expect("a traversal")
        {
            let context = context.expect("a pileup");
            let elements = context.pileup.elements.iter().map(|element| Element {
                columns: &columns[element.read.read_name[1..].parse::<usize>().unwrap() % 2],
                base: element.base(),
                quality: i32::from(element.qual()),
                deletion: element.is_deletion(),
            });
            let locus = count_pileup("chr1", context.position, 2, elements, 10, 40);
            piled.insert(context.position, locus);
        }
        let mut window = Window::new(2, true, 10..=40, deletions);
        let mut next = 1;
        for (at, read) in reads.iter().enumerate() {
            assert!(Window::takes(read), "{}", cases[at].1);
            let mut check = |window: &Window, before: i32| {
                for position in next..before {
                    let empty = count_pileup("chr1", position, 2, [], 0, 0);
                    let mut locus = Locus {
                        depths: vec![9; 2],
                        base_counts: vec![[9; 6]; 2],
                        ..empty.clone()
                    };
                    window.read(position, &mut locus);
                    let expected = piled.get(&position).unwrap_or(&empty);
                    assert_eq!(locus, *expected, "deletions {deletions}");
                    counted += locus.total_depth();
                }
                next = before;
            };
            check(&window, read.alignment_start);
            window.forget_before(read.alignment_start);
            window.add(read, &columns[at % 2]);
            if at + 1 == reads.len() {
                check(&window, 10_000);
            }
        }
    }
    assert!(counted > 100, "{counted}");

    // What the locus iterator refuses, and a read whose lengths disagree, are left to it.
    for (cigar, length) in [("2D6M", 6), ("6M2D", 6), ("6M", 5), ("3N2D6M", 6)] {
        let read = BamRecord {
            alignment_start: 100,
            cigar: htsjdk_bam::text_parse::parse_cigar(cigar).expect("a cigar"),
            read_bases: vec![b'A'; length],
            base_qualities: vec![30; length],
            ..Default::default()
        };
        assert!(!Window::takes(&read), "{cigar}");
    }
}
