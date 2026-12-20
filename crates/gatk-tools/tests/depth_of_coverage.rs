//! Conformance for `DepthOfCoverage` against GATK 4.6.2.0, compared as the per-locus table of every
//! run that wrote one, the set of files every run wrote, and every refusal.
//!
//! Golden from `tools/readfilter-conformance/DepthOfCoverageDump.java`.
//!
//! The summary and interval tables are reported by the golden but not recomputed here; they are
//! measured against GATK 4.7.0.0's own integration tests, and the arithmetic under them has the
//! small tests at the end of this file.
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
    base_counts, bin_endpoints, check_base_quality, decimal, for_each_locus, java_hash_set_order,
    parse_refseq, partition_id, pct_above, per_locus_header, per_locus_row, quantile,
    simple_interval_hash, update_target_table, written_suffixes, Coverage, CoverageError, Element,
    Omissions, Options, Partitioning, Read, ReadGroup, Stats, BASE_COUNT_ORDER,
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

/// Two read groups of sampleA and one of sampleB.
fn groups() -> Vec<ReadGroup> {
    let group = |id: &str, sample: &str| ReadGroup {
        id: id.to_string(),
        sample: Some(sample.to_string()),
        library: Some(format!("lib{id}")),
        platform: Some("ILLUMINA".to_string()),
        center: None,
    };
    vec![
        group("rgA1", "sampleA"),
        group("rgA2", "sampleA"),
        group("rgB", "sampleB"),
    ]
}

fn by_sample() -> Partitioning {
    Partitioning::new(&groups(), &["sample".to_string()])
}

/// The per-sample counts of every locus of `[start, end]`.
fn table(start: i32, end: i32, minimum: i32, maximum: i32) -> Vec<(i32, Vec<[i32; 6]>)> {
    let mut out = Vec::new();
    for_each_locus(
        &reads(),
        &groups(),
        "chr1",
        start,
        end,
        false,
        minimum,
        maximum,
        |position, counts| out.push((position, by_sample().aggregate(counts).remove(0))),
    );
    out
}

fn depth(counts: &[i32; 6]) -> i32 {
    counts.iter().sum()
}

/// The five reads the dump wrote, with the bases it generated for them.
fn reads() -> Vec<Read> {
    let of = |name: &str, read_group: &str, start: i32, length: usize, quality: i32| {
        let mut bases = String::new();
        while bases.len() < length {
            bases.push_str("ACGT");
        }
        Read {
            name: name.to_string(),
            read_group: read_group.to_string(),
            contig: "chr1".to_string(),
            start,
            bases: bases.as_bytes()[..length].to_vec(),
            base_qualities: vec![quality; length],
            cigar: Vec::new(),
            adaptor: None,
        }
    };
    vec![
        of("a1", "rgA1", 1000, 10, 30),
        of("a2", "rgA2", 1000, 10, 30),
        of("b1", "rgB", 1000, 5, 30),
        of("lowq", "rgB", 1000, 10, 5),
        of("highq", "rgB", 1000, 10, 60),
    ]
}

/// The per-locus table one run wrote, rendered by the port.
fn rendered(minimum: i32, maximum: i32, print_base_counts: bool) -> String {
    let partitioning = by_sample();
    let mut out = per_locus_header(&partitioning, print_base_counts);
    for (position, counts) in table(995, 1015, minimum, maximum) {
        out.push_str(&per_locus_row(
            "chr1",
            position,
            &[counts],
            &partitioning,
            print_base_counts,
            false,
        ));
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
    let total = |counts: &[[i32; 6]]| counts.iter().map(depth).sum::<i32>();
    let table = table(995, 1015, 0, 127);
    assert_eq!(table.len(), 21, "the interval's length, not the reads'");
    assert_eq!(table[0].0, 995);
    assert_eq!(total(&table[0].1), 0, "before any read");
    assert_eq!(table.last().expect("a row").0, 1015);
    assert_eq!(total(&table.last().expect("a row").1), 0, "after them");
    // The reads themselves cover 1000 to 1009.
    assert_eq!(
        table.iter().filter(|(_, counts)| total(counts) > 0).count(),
        10
    );
}

/// The two read groups of sampleA are ONE column of depth two.
#[test]
fn the_partition_is_the_sample() {
    let counts = &table(1000, 1000, 0, 127)[0].1;
    assert_eq!(counts.len(), 2, "two samples, not three read groups");
    assert_eq!(depth(&counts[0]), 2, "sampleA's two read groups");
    assert_eq!(depth(&counts[1]), 3, "sampleB's three reads");
    // The average divides by the SAMPLES, so it is 2.5 rather than 5 over three groups.
    let row = per_locus_row(
        "chr1",
        1000,
        std::slice::from_ref(counts),
        &by_sample(),
        false,
        false,
    );
    assert_eq!(row, "chr1:1000,5,2.50,2,3\n");
}

/// A base, not a read, and from both directions.
#[test]
fn the_quality_bounds_filter_a_base() {
    // The floor removes the quality-5 read's bases and nothing else.
    let raised = &table(1000, 1000, 10, 127)[0].1;
    assert_eq!(depth(&raised[0]), 2, "sampleA is untouched");
    assert_eq!(depth(&raised[1]), 2, "sampleB loses one");
    // The ceiling removes the quality-60 read's, which is a filter from above.
    let lowered = &table(1000, 1000, 0, 40)[0].1;
    assert_eq!(depth(&lowered[1]), 2);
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
    let counts = table(1000, 1000, 0, 127).remove(0).1;
    let row = per_locus_row(
        "chr1",
        1000,
        std::slice::from_ref(&counts),
        &by_sample(),
        true,
        false,
    );
    assert!(row.contains("A:2 C:0 G:0 T:0 N:0 ,"), "{row}");
    assert!(
        row.ends_with(" \n"),
        "every row ends with the trailing space"
    );
    // With deletions the sixth pair is written, and it is the one without a space.
    let row = per_locus_row("chr1", 1000, &[counts], &by_sample(), true, true);
    assert!(row.ends_with("N:0 D:0\n"), "{row}");
    // The header names a base-counts column per sample only when it was asked for.
    assert!(per_locus_header(&by_sample(), true).contains("sampleA_base_counts"));
    assert!(!per_locus_header(&by_sample(), false).contains("base_counts"));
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

/// A read is placed by its cigar: a soft clip takes no position, a deletion covers one without a
/// base, and what follows it is shifted by the deletion's length.
#[test]
fn a_read_is_placed_by_its_cigar() {
    let read = Read {
        name: "r".to_string(),
        read_group: "s".to_string(),
        contig: "chr1".to_string(),
        start: 100,
        bases: b"NNACGT".to_vec(),
        base_qualities: vec![10, 11, 12, 13, 14, 15],
        cigar: vec![(b'S', 2), (b'M', 2), (b'D', 1), (b'I', 1), (b'M', 1)],
        adaptor: None,
    };
    assert_eq!(read.at(100), Some((b'A', 12)));
    assert_eq!(read.at(101), Some((b'C', 13)));
    assert_eq!(read.at(102), None);
    assert_eq!(read.element(102), Some(Element::Deletion));
    assert_eq!(read.at(103), Some((b'T', 15)));
    assert_eq!(read.end(), 103);
}

/// A reverse read whose mate starts one base after it has its first base inside the adaptor.
#[test]
fn a_base_inside_the_adaptor_is_left_out() {
    let read = |adaptor| Read {
        name: "r".to_string(),
        read_group: "s".to_string(),
        contig: "chr1".to_string(),
        start: 100,
        bases: b"ACGT".to_vec(),
        base_qualities: vec![30; 4],
        cigar: Vec::new(),
        adaptor,
    };
    assert_eq!(read(Some((true, 100))).at(100), None);
    assert_eq!(read(Some((true, 100))).at(101), Some((b'C', 30)));
    assert_eq!(read(Some((false, 102))).at(101), Some((b'C', 30)));
    assert_eq!(read(Some((false, 102))).at(102), None);
}

/// `DecimalFormat` HALF_UP rounds the double's exact value: a true tie goes up, and a value whose
/// shortest digits end in five but whose exact value is below the tie goes down. Each case is
/// GATK 4.7.0.0's JDK.
#[test]
fn the_rounding_is_half_up_on_the_exact_value() {
    for (value, two) in [
        (0.125, "0.13"),
        (1.625, "1.63"),
        (2.675, "2.67"),
        (1.005, "1.00"),
        (0.115, "0.12"),
        (1234567.125, "1234567.13"),
        (f64::NAN, "NaN"),
    ] {
        assert_eq!(decimal(value, 2), two, "{value}");
    }
    for (value, one) in [(0.25, "0.3"), (0.35, "0.3"), (0.05, "0.1"), (0.15, "0.1")] {
        assert_eq!(decimal(value, 1), one, "{value}");
    }
}

/// The defaults are one bin per depth up to 500; a refusal is `None`.
#[test]
fn the_bins_and_their_quantiles() {
    let ends = bin_endpoints(1, 500, 499).expect("the defaults");
    assert_eq!(ends.len(), 500);
    assert_eq!((ends[0], ends[1], ends[498], ends[499]), (1, 2, 499, 500));
    assert!(bin_endpoints(0, 500, 499).is_none());
    assert!(bin_endpoints(1, 10, 10).is_none());
    // Three loci at depth 0, one at depth 2: the median is the depth-0 bin.
    let histogram = [3, 0, 1, 0];
    assert_eq!(quantile(&histogram, 0.5), 0);
    assert_eq!(quantile(&histogram, 0.75), 0);
    assert_eq!(quantile(&histogram, 1.0), 2);
    assert_eq!(quantile(&[0, 0, 0], 0.5), 0, "an empty histogram");
    assert!((pct_above(&histogram, 1) - 25.0).abs() < 1e-12);
    assert!(pct_above(&[0, 0], 1).is_nan());
}

/// One update per locus: the histogram, the totals and the `>= X samples at >= Y` table.
#[test]
fn the_statistics_of_two_loci() {
    let mut stats = Stats::new(&[1, 2, 3], 2, true);
    stats.update(&[0, 2]);
    stats.update(&[3, 2]);
    assert_eq!(stats.histograms, vec![vec![1, 0, 0, 1], vec![0, 0, 2, 0]]);
    assert_eq!(
        (stats.totals.clone(), stats.total, stats.loci),
        (vec![3, 4], 7, 2)
    );
    // Row n is "at least n+1 samples", column b "depth at least endpoint b-1".
    assert_eq!(
        stats.locus_counts,
        Some(vec![vec![2, 2, 2, 1], vec![2, 1, 1, 0]])
    );
    assert_eq!(stats.proportions(0), vec![1.0, 0.5, 0.5, 0.5]);
    assert_eq!(stats.value_to_bin(2), 2);
    assert_eq!(
        stats.value_to_bin(9),
        2,
        "past the last endpoint is its index"
    );
    let mut table = vec![vec![0; 4]; 2];
    update_target_table(&mut table, &stats);
    // Medians: sample 0 in bin 0, sample 1 in bin 2.
    assert_eq!(table, vec![vec![1, 1, 1, 0], vec![1, 0, 0, 0]]);
}

/// The identifiers each partition gives a read group, and their order.
#[test]
fn the_partitions() {
    let group = &groups()[0];
    assert_eq!(partition_id(group, "readgroup"), "sampleA_rg_rgA1");
    assert_eq!(
        partition_id(group, "sample_by_platform"),
        "sampleA_pl_ILLUMINA"
    );
    assert_eq!(partition_id(group, "center"), "null");
    // The partitions come out in the enum's order, not the command line's.
    let partitioning =
        Partitioning::new(&groups(), &["library".to_string(), "readgroup".to_string()]);
    assert_eq!(partitioning.partitions, vec!["readgroup", "library"]);
    assert_eq!(partitioning.ids[1], vec!["librgA1", "librgA2", "librgB"]);
    let counts =
        partitioning.aggregate(&[[1, 0, 0, 0, 0, 0], [0, 2, 0, 0, 0, 0], [0, 0, 0, 0, 0, 3]]);
    assert_eq!(counts[0][1], [0, 2, 0, 0, 0, 0]);
    assert_eq!(
        by_sample().aggregate(&[[1, 0, 0, 0, 0, 0], [0, 2, 0, 0, 0, 0], [0; 6]])[0][0],
        [1, 2, 0, 0, 0, 0]
    );
}

/// A deletion is counted whatever the quality bounds, and only when deletions are asked for.
#[test]
fn a_deletion_passes_the_quality_bounds() {
    let read = Read {
        name: "d".to_string(),
        read_group: "rgB".to_string(),
        contig: "chr1".to_string(),
        start: 100,
        bases: b"AC".to_vec(),
        base_qualities: vec![30, 30],
        cigar: vec![(b'M', 1), (b'D', 1), (b'M', 1)],
        adaptor: None,
    };
    let counts = |deletions| {
        let mut out = Vec::new();
        for_each_locus(
            std::slice::from_ref(&read),
            &groups(),
            "chr1",
            100,
            102,
            deletions,
            50,
            40,
            |_, c| out.push(c[2]),
        );
        out
    };
    assert_eq!(counts(true), vec![[0; 6], [0, 0, 0, 0, 0, 1], [0; 6]]);
    assert_eq!(counts(false), vec![[0; 6]; 3]);
}

/// The walker's `HashSet` iteration: by bucket of a table sized for the set, ties by insertion.
#[test]
fn the_hash_set_order() {
    assert_eq!(
        simple_interval_hash("chr1", 1, 2),
        (31 + 2) * 31 + 3_052_836
    );
    assert_eq!(java_hash_set_order(&[17, 2, 33], 3), vec![0, 2, 1]);
    // Twelve entries still fit sixteen buckets, thirteen need thirty-two.
    assert_eq!(java_hash_set_order(&[16, 0], 12), vec![0, 1]);
    assert_eq!(java_hash_set_order(&[16, 0], 13), vec![1, 0]);
}

/// Intervals close as the walker closes them: once passed, equal ones as one, and a locus whose
/// reference base is not regular still moves the traversal but is not counted.
#[test]
fn the_interval_summary_follows_the_walker() {
    let options = Options {
        omissions: Omissions {
            depth_output_at_each_base: true,
            per_sample_statistics: true,
            locus_table: true,
            interval_statistics: false,
        },
        thresholds: vec![1],
        endpoints: vec![1, 2, 3],
        ..Options::default()
    };
    let intervals = [
        ("chr1".to_string(), 1, 3),
        ("chr1".to_string(), 1, 3),
        ("chr1".to_string(), 2, 2),
    ];
    let mut walker = Coverage::new(options, by_sample(), &intervals, None);
    let one = [[1, 0, 0, 0, 0, 0], [0; 6], [0; 6]];
    walker.locus("chr1", 1, Some(&one));
    walker.locus("chr1", 2, None);
    walker.locus("chr1", 3, Some(&one));
    let files = walker.finish();
    let summary = &files
        .iter()
        .find(|(s, _)| s == ".sample_interval_summary")
        .unwrap()
        .1;
    let rows: Vec<&str> = summary.lines().skip(1).collect();
    assert_eq!(
        rows,
        vec![
            "chr1:2-2,0,NaN,0,NaN,1,1,1,NaN,0,NaN,1,1,1,NaN",
            "chr1:1-3,2,1.00,2,1.00,2,2,2,100.0,0,0.00,1,1,1,0.0"
        ]
    );
}

/// `RefSeqCodec.decode`: 0-based starts made 1-based, comments and non-coding transcripts skipped.
#[test]
fn a_refseq_file_is_read_as_the_codec_reads_it() {
    let text = "#bin\tname\n\
        1\tNM_1\tchr1\t-\t9\t30\t11\t25\t2\t9,19,\t12,30,\t0\tG1\tcmpl\tcmpl\t0,1,\n\
        1\tNR_2\tchr1\t+\t9\t30\t30\t30\t1\t9,\t30,\t0\tG2\tunk\tunk\t-1,\n";
    let genes = parse_refseq(text).expect("a well-formed file");
    assert_eq!(genes.len(), 1, "the non-coding transcript is dropped");
    let gene = &genes[0];
    assert_eq!((gene.name.as_str(), gene.start, gene.end), ("G1", 10, 30));
    assert_eq!(gene.exons, vec![(10, 12), (20, 30)]);
    assert_eq!(gene.total_exon_length(), 14);
    assert!(gene.contains(12) && !gene.contains(13) && gene.contains(20));
    assert!(
        parse_refseq("1\tNM_1\tchr1\n").is_err(),
        "fewer than sixteen columns"
    );
}

/// A gene is opened over its whole transcript but counts its exon loci only, and
/// `--omit-genes-not-entirely-covered-by-traversal` drops one with fewer loci than exon bases.
#[test]
fn a_gene_counts_its_exons() {
    let gene = |name: &str, exons: Vec<(i32, i32)>| gatk_tools::depth_of_coverage::Gene {
        name: name.to_string(),
        contig: "chr1".to_string(),
        start: 1,
        end: 10,
        exons,
    };
    let run = |omit| {
        let options = Options {
            omissions: Omissions {
                depth_output_at_each_base: true,
                per_sample_statistics: true,
                locus_table: true,
                interval_statistics: true,
            },
            thresholds: vec![1],
            endpoints: vec![1, 2, 3],
            ..Options::default()
        };
        let genes = vec![
            gene("inside", vec![(2, 3)]),
            gene("past", vec![(2, 3), (9, 12)]),
        ];
        let mut walker = Coverage::new(options, by_sample(), &[], Some((genes, omit)));
        let one = [[1, 0, 0, 0, 0, 0], [0; 6], [0; 6]];
        for position in 1..=10 {
            walker.locus("chr1", position, Some(&one));
        }
        let files = walker.finish();
        files
            .iter()
            .find(|(s, _)| s == ".sample_gene_summary")
            .unwrap()
            .1
            .clone()
    };
    let all = run(false);
    let rows: Vec<&str> = all.lines().skip(1).collect();
    assert_eq!(rows[0], "inside,2,1.00,2,1.00,2,2,2,100.0,0,0.00,1,1,1,0.0");
    assert!(rows[1].starts_with("past,4,1.00,"), "{}", rows[1]);
    assert_eq!(
        run(true).lines().count(),
        2,
        "the gene whose exon runs past the traversal"
    );
}

/// `getIntervalsWithoutMerging`: each `-L` padded, then sorted, and two overlapping ones kept apart.
#[test]
fn the_tracked_intervals_are_not_merged() {
    let mut header = htsjdk_bam::header::SamHeader::default();
    header
        .sequences
        .push(htsjdk_bam::header::SequenceRecord::new("chr1", 100));
    let queries = [
        "chr1:50-60".to_string(),
        "chr1:10-55".to_string(),
        "chr1:98-100".to_string(),
    ];
    let intervals =
        gatk_engine::interval_arguments::intervals_without_merging(&queries, &header, 3)
            .expect("the intervals");
    let found: Vec<(i32, i32)> = intervals.iter().map(|i| (i.start, i.end)).collect();
    assert_eq!(found, vec![(7, 58), (47, 63), (95, 100)]);
}
