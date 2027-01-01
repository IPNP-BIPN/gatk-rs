//! What GATK 4.7.0.0 refuses, or sees otherwise than the file spells it, in the reads of the tools
//! that decode no more of a read than they look at. The expected answers were measured there, but
//! for those a test says are from the source: read in GATK's or htsjdk's, and not run.

use htsjdk_bam::record::BamRecord;

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
                      @SQ\tSN:chr2\tLN:50000\n@RG\tID:g1\tSM:s\tLB:l1\n";
const READ: &str = "chr1\t1000\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1";

/// What eight bases of the reference repeat over, 600 bases long, and a header with that contig.
const BASES: &str = "ACGTTGCA";
const SHORT: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:600\n\
                     @RG\tID:g1\tSM:s\tLB:l1\tPL:ILLUMINA\tPU:u1\n";

/// A path that no other call was given: the tests run side by side, and two can name a case alike.
fn scratch(case: &str) -> std::path::PathBuf {
    static CALLS: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    std::env::temp_dir().join(format!(
        "gatk-cli-reads-{case}-{}-{call}",
        std::process::id()
    ))
}

/// Runs `args` over `sam`, where `{in}` and `{out}` stand for it and for an output, `{bam}`, `{sam}`,
/// `{cram}` and `{vcf}` for one of that name, `{ref}`, `{wide}` and `{turned}` for a reference of
/// chr1, of chr1 and chr2, and of chr2 and chr1, `{sites}` and `{unindexed}` for no known site, with
/// an index and without, and `{spoilt}` for one at chr2:5000 whose line the codec refuses: the exit
/// status, the standard error and the output, empty where there is none.
fn run(case: &str, sam: &str, args: &[&str]) -> (i32, String, String) {
    let dir = scratch(case);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let sites = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let spoilt = format!("{sites}chr2\t5000\t.\tA\tC\t50\t.\t.\n");
    for (name, text) in [
        ("in.sam", sam),
        ("sites.vcf", sites),
        ("spoilt.vcf", &spoilt),
    ] {
        std::fs::write(path(name), text).expect("an input");
    }
    for (name, contigs) in [
        ("ref", &["chr1"][..]),
        ("wide", &["chr1", "chr2"]),
        ("turned", &["chr2", "chr1"]),
    ] {
        let (mut fasta, mut fai, mut dict) = <(String, String, String)>::default();
        dict += "@HD\tVN:1.6\n";
        for contig in contigs {
            fasta += &format!(">{contig}\n");
            fai += &format!("{contig}\t600\t{}\t600\t601\n", fasta.len());
            fasta += &format!("{}\n", BASES.repeat(75));
            dict += &format!("@SQ\tSN:{contig}\tLN:600\n");
        }
        for (extension, text) in [("fasta", fasta), ("fasta.fai", fai), ("dict", dict)] {
            std::fs::write(path(&format!("{name}.{extension}")), text).expect("a reference");
        }
    }
    for (sites, name) in [("{sites}", "sites.vcf"), ("{spoilt}", "spoilt.vcf")] {
        if args.contains(&sites) {
            let index = ["IndexFeatureFile", "-I", &path(name)].map(String::from);
            assert_eq!(gatk_cli::run(&index).status, 0, "{case}: the known sites");
        }
    }
    std::fs::write(path("spoilt.vcf"), spoilt.replace("\t50\t", "\t5x\t")).expect("an input");
    let args: Vec<String> = args
        .iter()
        .map(|arg| match *arg {
            "{in}" => path("in.sam"),
            "{out}" => path("out"),
            "{bam}" => path("out.bam"),
            "{sam}" => path("out.sam"),
            "{cram}" => path("out.cram"),
            "{vcf}" => path("out.vcf"),
            "{ref}" => path("ref.fasta"),
            "{wide}" => path("wide.fasta"),
            "{turned}" => path("turned.fasta"),
            "{sites}" | "{unindexed}" => path("sites.vcf"),
            "{spoilt}" => path("spoilt.vcf"),
            arg => arg.to_string(),
        })
        .collect();
    let outcome = gatk_cli::run(&args);
    let bam = || -> std::io::Result<String> {
        let bytes = std::fs::read(path("out.bam"))?;
        let bytes = htsjdk_bgzf::read::decompress_all(&bytes).expect("a BGZF file");
        Ok(String::from_utf8_lossy(&bytes).into_owned())
    };
    let output = std::fs::read_to_string(path("out"))
        .or_else(|_| std::fs::read_to_string(path("out.qualityYieldMetrics.txt")))
        .or_else(|_| std::fs::read_to_string(path("out.insertSizeMetrics.txt")))
        .or_else(|_| std::fs::read_to_string(path("out.sam")))
        .or_else(|_| std::fs::read_to_string(path("out.vcf")))
        .or_else(|_| std::fs::read_to_string(path("out/g1.sam")))
        .or_else(|_| std::fs::read_to_string(path("out/part-00000")))
        .or_else(|_| bam())
        .unwrap_or_default();
    let mut left = std::fs::read_dir(&dir).expect("the scratch directory");
    let partial = left.find(|entry| {
        let name = entry.as_ref().expect("an entry").file_name();
        name.to_string_lossy().contains(".partial-")
    });
    assert!(partial.is_none(), "{case}: {partial:?}");
    let part = dir.join("out").join("part-r-00000.bam");
    assert!(outcome.status == 0 || !part.exists(), "{case}: a part");
    let _ = std::fs::remove_dir_all(&dir);
    (outcome.status, outcome.stderr, output)
}

/// [`run`] where `{in}` is an indexed BAM of `sam`, each read changed into what no SAM text spells.
fn run_bam(
    case: &str,
    sam: &str,
    change: impl Fn(&mut BamRecord),
    args: &[&str],
) -> (i32, String, String) {
    let (header, mut records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("a writer")
        .with_index();
    for record in &mut records {
        change(record);
        writer.write(record).expect("a record");
    }
    let (bytes, index) = writer.finish_with_index().expect("the BAM");
    let bam = scratch(case).with_extension("bam");
    let bam = bam.to_string_lossy().to_string();
    let bai = format!("{bam}.bai");
    std::fs::write(&bam, bytes).expect("the BAM file");
    std::fs::write(&bai, index).expect("the index file");
    let args: Vec<&str> = args
        .iter()
        .map(|arg| if *arg == "{in}" { &bam } else { *arg })
        .collect();
    let outcome = run(case, sam, &args);
    let _ = std::fs::remove_file(&bam);
    let _ = std::fs::remove_file(&bai);
    outcome
}

#[test]
fn quality_yield_wants_a_coordinate_order() {
    let sam = format!("{HEADER}a\t0\t{READ}\n").replace("SO:coordinate", "SO:queryname");
    let args = [
        "CollectQualityYieldMetricsSpark",
        "-I",
        "{in}",
        "-O",
        "{out}",
    ];
    let (status, stderr, _) = run("order", &sam, &args);
    assert_eq!(status, 2, "{stderr}");
    let refusal = "has sort order \"queryname\" but \"coordinate\" is required.If you believe the \
                   file to be sorted correctly, use assume-sorted=true";
    assert!(stderr.contains(refusal), "{stderr}");
}

/// Measured from 254 libraries on; 128 and 129, and `CompareDuplicatesSpark`, are from the source.
#[test]
fn more_libraries_than_a_key_holds_are_refused() {
    let mark = &["MarkDuplicatesSpark", "-I", "{in}", "-O", "{bam}"][..];
    let compare = &["CompareDuplicatesSpark", "-I", "{in}", "-I2", "{in}"][..];
    let signed = "Index -128 out of bounds for length 129";
    let refusal = "Detected too many read libraries among read groups header, currently \
                   MarkDuplicatesSpark only supports up to 256 unique readgroup libraries but 257 \
                   were found";
    for (args, more, expected, refusal) in [
        (mark, 127, 0, ""),
        (mark, 128, 3, signed),
        (compare, 128, 3, signed),
        (mark, 256, 3, refusal),
    ] {
        let groups: String = (0..more)
            .map(|at| format!("@RG\tID:x{at}\tSM:s\tLB:x{at}\n"))
            .collect();
        let sam = format!("{HEADER}{groups}a\t0\t{READ}\n");
        let (status, stderr, _) = run("libraries", &sam, args);
        assert_eq!(status, expected, "{more}: {stderr}");
        assert!(stderr.contains(refusal), "{more}: {stderr}");
    }
}

/// What a job that writes reads ends with. The task's own failure is in the log, which goes to the
/// error stream as it comes and not through [`run`].
const WRITING: &str = "org.apache.spark.SparkException: Job aborted.\n";

#[test]
fn original_qualities_that_are_none_are_refused() {
    let space = format!("{HEADER}a\t0\t{READ}\tOQ:Z:IIII IIIII\n");
    let short = format!("{HEADER}a\t0\t{READ}\tOQ:Z:IIIIIII\n");
    let distribution = "QualityScoreDistributionSpark";
    let index = "java.lang.ArrayIndexOutOfBoundsException: Index 7 out of bounds for length 7";
    for (case, sam, tool, output, refusal) in [
        ("revert", &space, "RevertSamSpark", "{bam}", WRITING),
        (
            "cycle",
            &space,
            "MeanQualityByCycleSpark",
            "{out}",
            "Invalid fastq character:  ",
        ),
        (
            "score",
            &space,
            distribution,
            "{out}",
            "Invalid fastq character:  ",
        ),
        ("short", &short, distribution, "{out}", index),
    ] {
        let (status, stderr, _) = run(case, sam, &[tool, "-I", "{in}", "-O", output]);
        assert_eq!(status, 3, "{case}: {stderr}");
        assert!(stderr.contains(refusal), "{case}: {stderr}");
    }
}

#[test]
fn collect_multiple_metrics_yields_the_original_qualities() {
    let end = |flags, start, mate, length, original| {
        format!(
            "a\t{flags}\tchr1\t{start}\t60\t10M\t=\t{mate}\t{length}\tACGTACGTAC\t??????????\t\
             RG:Z:g1\tOQ:Z:{original}\n"
        )
    };
    let pair = |original| {
        let (first, second) = (
            end(99, 1000, 1200, 210, "IIIIIIIIII"),
            end(147, 1200, 1000, -210, original),
        );
        format!("{HEADER}{first}{second}")
    };
    let args = ["CollectMultipleMetricsSpark", "-I", "{in}", "-O", "{out}"];
    let (status, stderr, output) = run("yield", &pair("IIIIIIIIII"), &args);
    assert_eq!(status, 0, "{stderr}");
    // Twenty bases, all of them Q30 and more, and 20 * 40 / 20 of equivalent yield.
    let row = output.lines().find(|line| line.starts_with("2\t"));
    assert_eq!(
        row,
        Some("2\t2\t10\t20\t20\t20\t20\t20\t20\t40\t40"),
        "{output}"
    );

    let (status, stderr, _) = run("no-yield", &pair("IIII IIIII"), &args);
    assert_eq!(status, 3, "{stderr}");
    assert!(stderr.contains("Invalid fastq character:  "), "{stderr}");
}

/// A read of `length` bases that are the reference's from `start` on.
fn matching(start: usize, cigar: &str, length: usize, tags: &str) -> String {
    let bases: String = (BASES.chars().cycle().skip(start - 1).take(length)).collect();
    let qualities = "?".repeat(length);
    format!("{SHORT}a\t0\tchr1\t{start}\t60\t{cigar}\t*\t0\t0\t{bases}\t{qualities}\t{tags}\n")
}

/// `BaseRecalibratorSpark` with the original qualities where there are any.
const RECALIBRATE: [&str; 11] = [
    "BaseRecalibratorSpark",
    "-I",
    "{in}",
    "-R",
    "{ref}",
    "--known-sites",
    "{sites}",
    "-O",
    "{out}",
    "--use-original-qualities",
    "true",
];

/// The one row of the quality score table.
fn quality_row(table: &str) -> Vec<&str> {
    let rows = table
        .lines()
        .skip_while(|line| !line.contains(":RecalTable1:"));
    rows.skip(2)
        .take(1)
        .flat_map(str::split_whitespace)
        .collect()
}

#[test]
fn a_read_is_recalibrated_as_it_was_prepared() {
    for (case, sam, quality) in [
        ("plain", matching(9, "10M", 10, "RG:Z:g1"), "30"),
        (
            "original",
            matching(9, "10M", 10, "RG:Z:g1\tOQ:Z:IIIIIIIIII"),
            "40",
        ),
        // Deletions at the ends are dropped, and the start stays.
        ("leading", matching(9, "2D10M", 10, "RG:Z:g1"), "30"),
        ("trailing", matching(9, "10M2D", 10, "RG:Z:g1"), "30"),
    ] {
        let (status, stderr, table) = run(case, &sam, &RECALIBRATE);
        assert_eq!(status, 0, "{case}: {stderr}");
        let empirical = format!("{quality}.0000");
        let row = ["u1", quality, "M", &empirical, "10", "0.00"];
        assert_eq!(quality_row(&table), row, "{case}");
    }
}

#[test]
fn what_a_recalibration_task_refuses_is_the_jobs_failure() {
    let long = matching(9, "501M", 501, "RG:Z:g1");
    let cycle =
        "The maximum allowed value for the cycle is 500, but a larger cycle (501) was detected.";
    for (case, sam, refusal) in [
        (
            "past-the-end",
            &matching(596, "10M", 10, "RG:Z:g1"),
            "Query asks for data past end of contig. Query contig chr1 start:596 stop:605 \
             contigLength:600",
        ),
        (
            "clipped",
            &matching(9, "10S", 10, "RG:Z:g1"),
            "cigar is completely soft-clipped",
        ),
        ("cycle", &long, cycle),
        (
            "no-group",
            &matching(9, "10M", 10, "RG:Z:none"),
            "java.lang.NullPointerException",
        ),
        (
            "no-quality",
            &matching(9, "10M", 10, "RG:Z:g1\tOQ:Z:IIII IIIII"),
            "Invalid fastq character:  ",
        ),
        (
            "past-the-read",
            &matching(9, "10M", 10, "RG:Z:g1\tOQ:Z:IIIIIIIIIII"),
            "Index 10 out of bounds for length 10",
        ),
    ] {
        let (status, stderr, _) = run(case, sam, &RECALIBRATE);
        assert_eq!(status, 3, "{case}: {stderr}");
        assert!(stderr.contains(refusal), "{case}: {stderr}");
    }

    let (_, _, table) = run("table", &matching(9, "10M", 10, "RG:Z:g1"), &RECALIBRATE);
    let path = std::env::temp_dir().join(format!("gatk-cli-reads-table-{}", std::process::id()));
    std::fs::write(&path, table).expect("the table");
    let table = path.to_string_lossy().to_string();
    let args = [
        "ApplyBQSRSpark",
        "-I",
        "{in}",
        "-O",
        "{bam}",
        "-bqsr",
        &table,
    ];
    let (status, stderr, _) = run("apply", &long, &args);
    let _ = std::fs::remove_file(&path);
    assert_eq!(status, 3, "{stderr}");
    assert!(stderr.contains(WRITING), "{stderr}");
}

/// `JoinReadsWithVariants` looks 100,000 bases ahead. The golden of the read inputs cannot hold what
/// it says: the message ends with the copy Spark made of the sites, in a folder of a random name.
#[test]
fn a_malformed_site_ahead_of_the_reads_stops_the_task() {
    let inputs = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tools/argument-conformance/read_inputs"
    );
    let [reads, reference, sites] =
        ["bqsr.sam", "r.fasta", "sites_ahead.vcf.gz"].map(|name| format!("{inputs}/{name}"));
    let args = [
        "BaseRecalibratorSpark",
        "-I",
        &reads,
        "-R",
        &reference,
        "--known-sites",
        &sites,
        "-O",
        "{out}",
    ];
    let (status, stderr, _) = run("ahead", "", &args);
    let refusal = "org.apache.spark.SparkException: Job aborted due to stage failure: Task 0 in \
                   stage 0.0 failed 1 times: htsjdk.tribble.TribbleException: The provided VCF \
                   file is malformed at approximately line number 6: unparsable vcf record with \
                   allele ?, for input source: ";
    assert_eq!(status, 3, "{stderr}");
    assert!(stderr.starts_with(refusal), "{stderr}");
}

/// The driver reads the block the header ends in, and names the file as the command line has it. The
/// tasks read the others, and name it as Hadoop does.
#[test]
fn a_bam_cut_short_is_named_as_it_was_given() {
    let sam = HEADER.to_string() + &format!("a\t0\t{READ}\n").repeat(3000);
    let (header, records) = htsjdk_bam::sam_file::read_sam(&sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header).expect("a writer");
    for record in &records {
        writer.write(record).expect("a record");
    }
    let bytes = writer.finish().expect("the BAM");
    let first = usize::from(u16::from_le_bytes([bytes[16], bytes[17]])) + 1;
    assert!(first + 28 < bytes.len(), "more than one block");
    let bam = scratch("cut").with_extension("bam");
    std::fs::write(&bam, &bytes[..bytes.len() - 100]).expect("the BAM file");
    let here = std::env::current_dir().expect("a working directory");
    let mut relative: std::path::PathBuf = here.components().skip(1).map(|_| "..").collect();
    relative.push(bam.strip_prefix("/").expect("an absolute path"));
    let relative = relative.to_string_lossy();
    let refused = |name: &str| {
        let (status, stderr, _) = run("cut-short", "", &["CountReadsSpark", "-I", &relative]);
        assert_eq!(status, 3, "{stderr}");
        let why = format!("htsjdk.samtools.FileTruncatedException: Premature end of file: {name}");
        assert!(stderr.contains(&why), "{stderr}");
        stderr.contains("org.apache.spark.SparkException")
    };
    let of_a_task = refused(&format!("file:{}", bam.display()));
    std::fs::write(&bam, &bytes[..first - 100]).expect("the BAM file");
    let of_the_driver = refused(&relative);
    let _ = std::fs::remove_file(&bam);
    assert!(of_a_task && !of_the_driver);
}

#[test]
fn a_pileup_refuses_reads_it_cannot_place_as_a_task() {
    for (case, sam) in [
        ("undeclared", matching(9, "10M", 10, "RG:Z:none")),
        ("deletion", matching(9, "2D10M", 10, "RG:Z:g1")),
    ] {
        let args = ["PileupSpark", "-I", "{in}", "-R", "{ref}", "-O", "{out}"];
        let (status, stderr, _) = run(case, &sam, &args);
        assert_eq!(status, 3, "{case}: {stderr}");
    }
}

#[test]
fn a_value_no_task_looks_at_is_refused_on_the_command_line() {
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    let pileup = ["PileupSpark", "-I", "{in}", "-R", "{ref}", "-O", "{out}"];
    for (case, args, extra, refusal) in [
        (
            "context",
            &RECALIBRATE[..],
            ["--mismatches-context-size", "14"],
            "Argument mismatches_context_size has a bad value: context size cannot be bigger than \
             13, but was 14",
        ),
        (
            "no-context",
            &RECALIBRATE[..],
            ["--indels-context-size", "0"],
            "Context size must be positive. Mismatches: 2 Indels: 0",
        ),
        (
            "depth",
            &pileup[..],
            ["--max-depth-per-sample", "-1"],
            "Argument max-depth-per-sample has a bad value: -1. should be a positive number",
        ),
    ] {
        let (status, stderr, _) = run(case, &sam, &[args, &extra].concat());
        assert_eq!(status, 1, "{case}: {stderr}");
        assert!(stderr.contains(refusal), "{case}: {stderr}");
    }
}

/// What GATK throws after the last read, on the driver, and the bytes its table spells. The
/// insertions' default is from the source.
#[test]
fn the_table_is_made_of_the_arguments_as_given() {
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    for (levels, refusal) in [
        (
            "0",
            "Cannot read field \"subIntervals\" because \"minMerge\" is null",
        ),
        ("-1", "nLevels must be >= 0"),
    ] {
        let args = [&RECALIBRATE[..], &["--quantizing-levels", levels]].concat();
        let (status, stderr, table) = run("levels", &sam, &args);
        assert_eq!((status, table.as_str()), (3, ""), "{levels}: {stderr}");
        assert!(stderr.contains(refusal), "{levels}: {stderr}");
    }
    for (name, value) in [
        ("low-quality-tail", "-1"),
        ("mismatches-default-quality", "10"),
        ("deletions-default-quality", "-5"),
        ("insertions-default-quality", "30"),
    ] {
        let option = format!("--{name}");
        let args = [&RECALIBRATE[..], &[&option[..], value]].concat();
        let (status, stderr, table) = run("byte", &sam, &args);
        assert_eq!(status, 0, "{stderr}");
        let name = name.replace('-', "_");
        let row = table.lines().find(|line| line.starts_with(&name));
        let spelled = row.and_then(|line| line.split_whitespace().nth(1));
        assert_eq!(spelled, Some(value), "{name}");
    }
}

/// `-L unmapped` alone leaves no shard for a read to be missing from.
#[test]
fn a_pileup_of_no_interval_is_empty() {
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    let pileup = [
        "PileupSpark",
        "-I",
        "{in}",
        "-R",
        "{ref}",
        "-O",
        "{out}",
        "-L",
    ];
    // An interval without a read is a shard, and refused.
    for (interval, expected) in [("unmapped", 0), ("chr1:500-510", 3)] {
        let args = [&pileup[..], &[interval]].concat();
        let (status, stderr, _) = run_bam("interval", &sam, |_| {}, &args);
        assert_eq!(status, expected, "{interval}: {stderr}");
    }
}

/// The shards of the Spark walkers are compared with the contig of each read, which an unmapped one
/// does not have, and `--shuffle` finds none for it. SAM text loses it to the intervals, which a
/// caller always has.
#[test]
fn an_unmapped_read_stops_the_sharding() {
    let read = "b\t4\tchr1\t120\t0\t*\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n";
    let sam = matching(100, "10M", 10, "RG:Z:g1") + read;
    let inserted = read.replace("b\t4\tchr1\t120\t0\t*", "c\t0\tchr1\t120\t60\t10I");
    let args = "-I {in} -R {ref} -O {vcf} --disable-tool-default-read-filters true";
    let refusal =
        "Can't do comparison because Locatables' contigs not found in sequence dictionary";
    for (tool, text) in [
        ("PileupSpark", 3),
        ("CollectAllelicCountsSpark -L chr1:1-600", 0),
        ("HaplotypeCallerSpark", 0),
    ] {
        let args: Vec<_> = tool.split(' ').chain(args.split(' ')).collect();
        let (status, stderr, _) = run_bam("sharded", &sam, |_| {}, &args);
        assert_eq!(status, 3, "{tool}: {stderr}");
        assert!(stderr.contains(refusal), "{tool}: {stderr}");
        let shuffled = [&args[..], &["--shuffle", "true"]].concat();
        let (status, stderr, _) = run_bam("sharded", &(sam.clone() + &inserted), |_| {}, &shuffled);
        assert_eq!(status, 0, "{tool}: {stderr}");
        let (status, stderr, _) = run("sharded", &sam, &args);
        assert_eq!(status, text, "{tool}: {stderr}");
    }
}

/// `--strict` cuts the reads into shards for the activity and into regions for the calls, and
/// `--shuffle` is for the first alone: the second stops at the reads that a shuffle passes over.
#[test]
fn the_regions_of_a_strict_caller_are_not_shuffled() {
    let mapped = matching(100, "10M", 10, "RG:Z:g1");
    let read = &mapped[SHORT.len()..];
    let unmapped = |at| {
        read.replace(
            "a\t0\tchr1\t100\t60\t10M",
            &format!("b\t4\tchr1\t{at}\t0\t*"),
        )
    };
    let args = "HaplotypeCallerSpark -I {in} -R {ref} -O {vcf} --shuffle true \
                --disable-tool-default-read-filters true";
    let args: Vec<_> = args.split_whitespace().collect();
    let no_contig = "Contig not found in sequence dictionary: null";
    let too_long = "Max size of locatable exceeded. Max size is 5, but locatable size is 10.";
    let not_compared =
        "Can't do comparison because Locatables' contigs not found in sequence dictionary";
    for (reads, shard_size, refusal) in [
        (read.to_string(), "5000", ""),
        (read.to_string() + &unmapped(120), "5000", not_compared),
        (unmapped(90) + read, "5000", no_contig),
        (read.to_string(), "5", too_long),
    ] {
        let sam = SHORT.to_string() + &reads;
        let args = [&args[..], &["--read-shard-size", shard_size]].concat();
        let (status, stderr, _) = run_bam("regions", &sam, |_| {}, &args);
        assert_eq!(status, 0, "{reads}: {stderr}");
        let strict = [&args[..], &["--strict", "true"]].concat();
        let (status, stderr, _) = run_bam("regions", &sam, |_| {}, &strict);
        let expected = if refusal.is_empty() { 0 } else { 3 };
        assert_eq!(status, expected, "{reads}: {stderr}");
        assert!(stderr.contains(refusal), "{reads}: {stderr}");
        // Without a shuffle the first job meets the long read, and its user error is thrown again.
        if refusal == too_long {
            let args = args.iter().map(|arg| arg.replace("--shuffle", "--strict"));
            let args: Vec<_> = args.collect();
            let args: Vec<_> = args.iter().map(String::as_str).collect();
            let (status, stderr, _) = run_bam("regions", &sam, |_| {}, &args);
            assert_eq!(status, 2, "{stderr}");
            assert!(stderr.contains(refusal), "{stderr}");
        }
    }
}

/// The regions of `--strict --shuffle` end where the shuffle has no shard: only those that a read
/// falls in have an activity.
#[test]
fn a_shuffled_strict_caller_has_the_shards_with_reads_alone() {
    let sam = matching(120, "10M", 10, "RG:Z:g1");
    let args = "HaplotypeCallerSpark -I {in} -R {ref} -O {vcf} -ERC GVCF --strict true \
                --read-shard-size 100 --read-shard-padding 0";
    let args: Vec<_> = args.split_whitespace().collect();
    let shuffled = [&args[..], &["--shuffle", "true"]].concat();
    for (args, first, last) in [(&args, 1, 600), (&shuffled, 101, 200)] {
        let (status, stderr, output) = run_bam("runs", &sam, |_| {}, args);
        assert_eq!(status, 0, "{stderr}");
        let records: Vec<_> = output
            .lines()
            .filter(|line| !line.starts_with('#'))
            .collect();
        let start = format!("chr1\t{first}\t");
        assert!(
            records.first().is_some_and(|one| one.starts_with(&start)),
            "{records:?}"
        );
        let end = format!("END={last}\t");
        assert!(
            records.last().is_some_and(|one| one.contains(&end)),
            "{records:?}"
        );
    }
}

/// `saveAsTextFile` writes a file for each partition, which has the loci of the shards that begin
/// in it.
#[test]
fn a_pileup_is_written_in_the_parts_of_its_partitions() {
    let mut random = gatk_engine::java_random::JavaRandom::new(7);
    let sam = (0..4000).fold(HEADER.to_string(), |sam, at| {
        let mut any = |of: &[u8]| of[random.next_int_bound(of.len() as i32) as usize] as char;
        let bases: String = (0..100).map(|_| any(b"ACGT")).collect();
        let qualities: String = (0..100).map(|_| any(b"5:?DI")).collect();
        let start = 1 + at * 20;
        sam + &format!(
            "r{at}\t0\tchr1\t{start}\t60\t100M\t*\t0\t0\t{bases}\t{qualities}\tRG:Z:g1\n"
        )
    });
    let pile = |more: &[&str]| -> Vec<String> {
        let out = scratch("parts");
        let output = out.to_string_lossy();
        let args = [&["PileupSpark", "-I", "{in}", "-O", &output], more].concat();
        let (status, stderr, _) = run_bam("parts", &sam, |_| {}, &args);
        assert_eq!(status, 0, "{more:?}: {stderr}");
        let texts = (0..)
            .map(|part| out.join(format!("part-{part:05}")))
            .take_while(|path| path.exists())
            .map(|path| std::fs::read_to_string(path).expect("a part"))
            .collect();
        let _ = std::fs::remove_dir_all(&out);
        texts
    };
    let whole = pile(&[]);
    assert_eq!(whole.len(), 1);
    let cut = ["--read-shard-size", "1000", "--bam-partition-size", "70000"];
    let parts = pile(&cut);
    assert!(parts.len() > 2, "{}", parts.len());
    assert!(parts.iter().filter(|part| !part.is_empty()).count() > 2);
    assert_eq!(parts.concat(), whole[0]);
    let two = pile(&[&cut[..], &["--num-reducers", "2"]].concat());
    assert_eq!(two.len(), 2);
    // Which partitions go to which file is Spark's to deal out: the `edges` suite has GATK's.
    assert!(two[0].starts_with(&parts[0]));
    // A shuffle gives the shards out by their hash.
    let shuffled = pile(&[&cut[..], &["--shuffle", "true"]].concat());
    assert_eq!(shuffled.len(), parts.len());
    let sorted = |parts: &[String]| {
        let mut lines: Vec<_> = parts
            .iter()
            .flat_map(|part| part.lines())
            .map(String::from)
            .collect();
        lines.sort();
        lines
    };
    assert_eq!(sorted(&shuffled), sorted(&whole));
    assert_eq!(sorted(&two), sorted(&whole));
    // The port knows the partitions of a BAM alone, and says so of another format.
    let out = scratch("text-parts");
    let output = out.to_string_lossy();
    let args = [&["PileupSpark", "-I", "{in}", "-O", &output], &cut[..]].concat();
    let (status, stderr, _) = run("text-parts", &sam, &args);
    assert_eq!(status, 3, "{stderr}");
    assert!(stderr.contains("a SAM or CRAM, in several"), "{stderr}");
    assert!(!out.exists());
}

/// A read whose CIGAR starts with a deletion, once no filter is there to drop it, is GATK's
/// `MalformedRead`: a user error, but for a failed Spark job. Only HaplotypeCallerSpark throws the
/// task's own exception again, and only outside the job that writes the calls. Recorded, but for
/// Mutect2 and the locus walkers, which are from the source.
#[test]
fn a_read_that_starts_with_a_deletion_is_malformed() {
    let good = matching(400, "10M", 10, "RG:Z:g1");
    let good = &good[SHORT.len()..];
    let bad = matching(120, "2D10M", 10, "RG:Z:g1");
    let unmapped = "u\t4\tchr1\t500\t0\t*\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n";
    let said = "Read a chr1:120-131 is malformed: read starts with deletion. Cigar: 2D10M. \
                Although the SAM spec technically permits such reads, this is often indicative of \
                malformed files.";
    let unlike = "Can't do comparison because Locatables' contigs not found in sequence dictionary";
    let belied = "b\t0\tchr1\t500\t60\t10S10N\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\t\
                  CG:B:I,80,80\n";
    let strict = "HaplotypeCallerSpark -O {vcf} --strict true --read-shard-size 100";
    let coverage = "DepthOfCoverage -O {out} -L chr1";
    for (tool, after, expected, words) in [
        ("HaplotypeCaller -O {vcf}", "", 2, said),
        ("Mutect2 -O {vcf}", "", 2, said),
        ("Pileup -O {out}", "", 2, said),
        (coverage, "", 2, said),
        ("PileupSpark -O {out}", "", 3, said),
        ("HaplotypeCallerSpark -O {vcf}", "", 3, said),
        (strict, "", 2, said),
        // The shard of the malformed read is over once a read past it comes, and only then is it
        // piled up: a refusal met before that is the job's.
        (strict, &(good.to_string() + unmapped), 2, said),
        // Disq's reader is two reads ahead under a query.
        (
            strict,
            &(good.repeat(2) + belied),
            3,
            "Only Cigar with > 65535",
        ),
        (strict, &(good.repeat(3) + belied), 2, said),
        (strict, unmapped, 3, unlike),
    ] {
        let sam = bad.clone() + after;
        let args = format!("{tool} -I {{in}} -R {{ref}} --disable-tool-default-read-filters true");
        let args: Vec<_> = args.split_whitespace().collect();
        let (status, stderr, _) = run_bam("leading", &sam, |_| {}, &args);
        assert_eq!(status, expected, "{tool} {after}: {stderr}");
        assert!(stderr.contains(words), "{tool} {after}: {stderr}");
    }
}

/// A walk by region takes its reads in as its loci come: one that cannot be read is met after the
/// loci before it, and ends nothing that an earlier read ended. GATK reads ahead, so it takes
/// seven reads between the two: `edges` holds the distances, both-beyond-mate7-50 and -mate8-50.
#[test]
fn the_first_of_two_damaged_reads_ends_a_walk_by_region() {
    let read = |start, cigar| matching(start, cigar, 10, "RG:Z:g1")[SHORT.len()..].to_string();
    let good: String = (200..500).step_by(40).map(|at| read(at, "10M")).collect();
    let sam = SHORT.to_string() + &read(120, "2D10M") + &good + &read(550, "10M");
    // A mate beyond the dictionary: the index still leads to the read.
    let beyond = |read: &mut BamRecord| {
        if read.alignment_start == 550 {
            read.mate_reference_index = 7;
        }
    };
    for tool in ["HaplotypeCaller", "Mutect2"] {
        let args = format!(
            "{tool} -I {{in}} -R {{ref}} -O {{vcf}} --disable-tool-default-read-filters true"
        );
        let args: Vec<_> = args.split_whitespace().collect();
        let (status, stderr, _) = run_bam("far", &sam, beyond, &args);
        assert_eq!(status, 2, "{tool}: {stderr}");
        let said = "Read a chr1:120-131 is malformed: read starts with deletion.";
        assert!(stderr.contains(said), "{tool}: {stderr}");
    }
}

/// A record of a contig that the header's dictionary lacks is no user error, whoever reads it.
#[test]
fn a_record_beyond_the_dictionary_is_an_illegal_argument() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    for tool in ["HaplotypeCaller", "Mutect2"] {
        let args = [tool, "-I", "{in}", "-R", "{ref}", "-O", "{vcf}"];
        // Its mate's contig: the index still leads to the read.
        let beyond = |read: &mut BamRecord| read.mate_reference_index = 7;
        let (status, stderr, _) = run_bam("beyond", &sam, beyond, &args);
        assert_eq!(status, 3, "{tool}: {stderr}");
        let said = "java.lang.IllegalArgumentException: Reference name for '7' not found in \
                    sequence dictionary.";
        assert!(stderr.contains(said), "{tool}: {stderr}");
    }
}

/// Nor an unmapped read that has a place, which no filter dropped: a walk by locus ends there, once
/// the reads before it have been walked. A walker by locus can be over by then; one by region goes
/// on to the last read.
#[test]
fn an_unmapped_read_ends_a_walk_by_locus() {
    let unmapped = |place: i32| {
        let read = format!("u\t4\tchr1\t{place}\t0\t*\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n");
        matching(100, "10M", 10, "RG:Z:g1") + &read
    };
    let said = "java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\"";
    for tool in [
        "HaplotypeCaller -O {vcf}",
        "Mutect2 -O {vcf}",
        "Pileup -O {out}",
        "CollectAllelicCounts -O {out} -L chr1",
        "DepthOfCoverage -O {out} -L chr1",
    ] {
        let args = format!("{tool} -I {{in}} -R {{ref}}");
        let args: Vec<_> = args.split_whitespace().collect();
        let (status, stderr, _) = run_bam("unmapped", &unmapped(300), |_| {}, &args);
        assert_eq!(status, 0, "{tool}: {stderr}");
        let args = [&args[..], &["--disable-tool-default-read-filters", "true"]].concat();
        let (status, stderr, _) = run_bam("unmapped", &unmapped(300), |_| {}, &args);
        assert_eq!(status, 3, "{tool}: {stderr}");
        assert!(stderr.contains(said), "{tool}: {stderr}");
    }
    for (tool, expected) in [
        ("Pileup -L chr1:100-105 -O {out}", 0),
        ("Pileup -L chr1:100-109 -O {out}", 3),
        ("HaplotypeCaller -L chr1:100-105 -O {vcf}", 3),
        ("Mutect2 -L chr1:100-105 -O {vcf}", 3),
    ] {
        let args = format!("{tool} -I {{in}} -R {{ref}} --disable-tool-default-read-filters true");
        let args: Vec<_> = args.split(' ').collect();
        let (status, stderr, _) = run_bam("unmapped", &unmapped(104), |_| {}, &args);
        assert_eq!(status, expected, "{tool}: {stderr}");
    }
}

/// A walker by region pulls the reads of the padding past its last locus, and those over it to their
/// end, and is refused there.
#[test]
fn a_malformed_read_past_the_last_locus_ends_the_regions() {
    let after = matching(120, "2D10M", 10, "RG:Z:g1");
    let over = matching(95, "10M2D", 10, "RG:Z:g1");
    for (tool, expected) in [
        ("HaplotypeCaller -O {vcf}", [2, 2]),
        ("Mutect2 -O {vcf}", [2, 2]),
        ("HaplotypeCallerSpark -O {vcf}", [3, 3]),
        ("HaplotypeCallerSpark --strict true -O {vcf}", [2, 0]),
        (
            "HaplotypeCallerSpark --strict true --shuffle true -O {vcf}",
            [2, 0],
        ),
        ("Pileup -O {out}", [0, 0]),
    ] {
        let args = format!(
            "{tool} -I {{in}} -R {{ref}} -L chr1:50-100 --disable-tool-default-read-filters true"
        );
        let args: Vec<_> = args.split(' ').collect();
        for (sam, expected) in [&after, &over].into_iter().zip(expected) {
            let (status, stderr, _) = run_bam("past", sam, |_| {}, &args);
            assert_eq!(status, expected, "{tool}: {stderr}");
        }
    }
}

/// One engine calls the shards of a partition, and knows in each the deletions of those before it:
/// the allele a deletion from 4996 to 5005 spans is kept past the shard's end, at 5000. Recorded
/// for a file like this one, with the same alleles from HaplotypeCaller.
#[test]
fn a_deletion_reaches_into_the_next_shard() {
    let dir = scratch("span");
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let mut seed = 1u64;
    let mut bases = String::new();
    for _ in 0..10_000 {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        bases.push(char::from(b"ACGT"[(seed >> 60) as usize & 3]));
    }
    let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:10000\n@RG\tID:g1\tSM:s\n";
    let snp = if &bases[5002..5003] == "A" { "C" } else { "A" };
    let mut sam = header.to_string();
    for i in 0..60 {
        let start = 4900 + i;
        let (from, before) = (start - 1, 4996 - start);
        let (cigar, read) = match i % 2 {
            0 => (
                format!("{before}M10D{}M", 150 - before),
                bases[from..4995].to_string() + &bases[5005..from + 160],
            ),
            _ => (
                "150M".to_string(),
                bases[from..5002].to_string() + snp + &bases[5003..from + 150],
            ),
        };
        let qualities = "I".repeat(150);
        sam += &format!(
            "r{i}\t0\tchr1\t{start}\t60\t{cigar}\t*\t0\t0\t{read}\t{qualities}\tRG:Z:g1\n"
        );
    }
    for (name, text) in [
        ("in.sam", sam),
        ("ref.fasta", format!(">chr1\n{bases}\n")),
        (
            "ref.fasta.fai",
            "chr1\t10000\t6\t10000\t10001\n".to_string(),
        ),
        (
            "ref.dict",
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10000\n".to_string(),
        ),
    ] {
        std::fs::write(path(name), text).expect("an input");
    }
    for extra in [
        &[][..],
        &["--shuffle", "true"],
        &["--pileup-detection", "true"],
    ] {
        let [reads, reference, calls] = ["in.sam", "ref.fasta", "out.vcf"].map(path);
        let mut args = vec!["HaplotypeCallerSpark", "-I", &reads, "-R", &reference];
        args.extend(["-O", &calls]);
        args.extend(extra);
        let (status, stderr, _) = run("span-run", "", &args);
        assert_eq!(status, 0, "{extra:?}: {stderr}");
        let text = std::fs::read_to_string(&calls).expect("the calls");
        let site = text.lines().find(|line| line.starts_with("chr1\t5003\t"));
        let alternates = site.and_then(|site| site.split('\t').nth(4));
        assert_eq!(alternates, Some(&*format!("*,{snp}")), "{extra:?}: {text}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Disq reads every line of SAM text, and keeps the mapped reads that an interval overlaps and,
/// under `unmapped`, the ones without a place. An index also gives the reads that its bins hold with
/// no base on the reference.
#[test]
fn sam_text_is_read_whole_under_an_interval() {
    let mapped = matching(100, "10M", 10, "RG:Z:g1");
    let (header, read) = mapped.split_at(SHORT.len());
    let as_read = |fields: &str| read.replace("a\t0\tchr1\t100\t60\t10M", fields);
    let [placed, inserted, after] = [
        "p\t4\tchr1\t100\t0\t*",
        "i\t0\tchr1\t100\t60\t10I",
        "o\t0\tchr1\t300\t60\t10M",
    ]
    .map(as_read);
    let [early, late] = ["u\t4\t*\t0\t0\t*", "v\t4\t*\t0\t0\t*"].map(as_read);
    let bam = format!("{header}{read}{placed}{inserted}{after}");
    let text = format!("{header}{early}{read}{placed}{inserted}{after}{late}");
    for (sam, intervals, expected) in [
        (&text, &["-L", "chr1:95-105"][..], &["a"][..]),
        (&text, &["-L", "unmapped"], &["u", "v"]),
        (
            &text,
            &["-L", "chr1:95-105", "-L", "unmapped"],
            &["u", "a", "v"],
        ),
        (&bam, &["-L", "chr1:95-105"], &["a", "p", "i"]),
    ] {
        let print = ["PrintReadsSpark", "-I", "{in}", "-O", "{sam}"];
        let unfiltered = ["--disable-tool-default-read-filters", "true"];
        let args = [&print[..], &unfiltered, intervals].concat();
        let (status, stderr, printed) = if sam == &bam {
            run_bam("scanned", sam, |_| {}, &args)
        } else {
            run("scanned", sam, &args)
        };
        assert_eq!(status, 0, "{intervals:?}: {stderr}");
        let reads = printed.lines().filter(|line| !line.starts_with('@'));
        let names: Vec<_> = reads.map(|line| &line[..1]).collect();
        assert_eq!(names, expected, "{intervals:?}");
    }
}

/// A header of chr1 and chr2 with a read of this length on each, or on chr1 alone.
fn on_two_contigs(length: usize, chr2: bool) -> String {
    let sam = matching(100, &format!("{length}M"), length, "RG:Z:g1");
    let sam = sam.replace("@RG", "@SQ\tSN:chr2\tLN:600\n@RG");
    let read = sam
        .lines()
        .last()
        .expect("a read")
        .replace("a\t0\tchr1", "b\t0\tchr2");
    if chr2 {
        sam + &read + "\n"
    } else {
        sam
    }
}

/// Intervals and shards are the reference's, and a contig that the reads' header lacks, or that
/// only it has, is met by a refusal of Disq's, of the sharder or of a task, or by none. SAM text is
/// asked for no contig: it has no index.
#[test]
fn a_contig_one_side_lacks_is_refused_where_it_is_looked_up() {
    let narrow = matching(100, "10M", 10, "RG:Z:g1");
    let (one, both) = (on_two_contigs(10, false), on_two_contigs(10, true));
    let unread = "Contig chr2 not present in reads sequence dictionary";
    let unsharded = "Can't do comparison because Locatables' contigs not found in sequence \
                     dictionary";
    let unknown = "UserException$MissingContigInSequenceDictionary: Contig chr2 not present in \
                   the sequence dictionary [chr1]";
    let call = "HaplotypeCallerSpark -O {vcf}";
    let pipeline = "ReadsPipelineSpark -O {vcf} --known-sites {sites}";
    let recalibrate = "BaseRecalibratorSpark -O {out} --known-sites {sites}";
    for (tool, more, sam, bam, expected, refusal) in [
        (call, "-R {ref}", &both, true, 0, ""),
        (call, "-R {wide}", &narrow, true, 3, unread),
        (call, "-R {wide}", &narrow, false, 3, unsharded),
        (call, "-R {wide} -XL chr2", &narrow, true, 0, ""),
        (pipeline, "-R {ref}", &one, true, 0, ""),
        (pipeline, "-R {ref}", &both, true, 3, unknown),
        (pipeline, "-R {wide}", &narrow, true, 3, unsharded),
        (pipeline, "-R {wide} -L chr2", &narrow, true, 3, unread),
        (pipeline, "-R {wide} -XL chr2", &narrow, true, 0, ""),
        (recalibrate, "-R {ref}", &both, true, 3, unknown),
        (recalibrate, "-R {wide} -L chr2", &narrow, true, 3, unread),
        (
            "PrintReadsSpark -O {bam}",
            "-R {wide} -L chr2",
            &narrow,
            true,
            3,
            WRITING.trim_end(),
        ),
        (
            "PrintReadsSpark -O {bam}",
            "-R {wide} -L chr2",
            &narrow,
            false,
            0,
            "",
        ),
        (
            "PileupSpark -O {out}",
            "-R {ref}",
            &both,
            true,
            3,
            unsharded,
        ),
        ("PileupSpark -O {out}", "-R {wide}", &narrow, true, 0, ""),
        (
            "CollectAllelicCountsSpark -O {out}",
            "-R {wide} -L chr1:99-101 -L chr2:1-2",
            &narrow,
            false,
            3,
            unsharded,
        ),
    ] {
        let args: Vec<_> = tool
            .split(' ')
            .chain(["-I", "{in}"])
            .chain(more.split(' '))
            .collect();
        let (status, stderr, _) = if bam {
            run_bam("contigs", sam, |_| {}, &args)
        } else {
            run("contigs", sam, &args)
        };
        assert_eq!(status, expected, "{args:?}: {stderr}");
        assert!(stderr.contains(refusal), "{args:?}: {stderr}");
    }
}

/// The sharder lets go of the shards before a read, in the reference's order, so where the reads
/// come in another the contig that comes back to is lost. `--shuffle` loses none, and leaves the
/// shards in the order of their hashes. The table of counts is sorted by the reads' own dictionary.
#[test]
fn reads_that_come_after_their_shards_are_lost() {
    let pileup = "PileupSpark -I {in} -O {out} -R";
    let counts = "CollectAllelicCountsSpark -I {in} -O {out} -L chr1:100-109 -L chr2:100-109 -R";
    for (command, reference, covered) in [
        (pileup, "{wide}", &["chr1", "chr2"][..]),
        (pileup, "{turned}", &["chr1"]),
        (pileup, "{turned} --shuffle", &["chr1", "chr2"]),
        (counts, "{wide}", &["chr1", "chr2"]),
        (counts, "{turned}", &["chr1"]),
        (counts, "{turned} --shuffle", &["chr1", "chr2"]),
    ] {
        let args: Vec<_> = command.split(' ').chain(reference.split(' ')).collect();
        let (status, stderr, output) = run_bam("turned", &on_two_contigs(10, true), |_| {}, &args);
        assert_eq!(status, 0, "{args:?}: {stderr}");
        let rows: Vec<Vec<_>> = (output.lines())
            .filter(|line| line.starts_with("chr"))
            .map(|line| line.split_whitespace().collect())
            .collect();
        let mut contigs: Vec<_> = rows.iter().map(|row| row[0]).collect();
        contigs.dedup();
        if command == counts {
            assert_eq!(contigs, ["chr1", "chr2"], "{args:?}");
        }
        let mut seen: Vec<_> = (rows.iter())
            .filter(|row| command == pileup || row[2..4] != ["0", "0"])
            .map(|row| row[0])
            .collect();
        seen.sort_unstable();
        let expected: Vec<_> = covered.iter().flat_map(|contig| [*contig; 10]).collect();
        assert_eq!(seen, expected, "{args:?}: {output}");
    }
}

/// The caller loses the same reads, and still writes the blocks of their contig, but for `--strict`,
/// which goes over the reads' own contigs. The depth of a block is the median of its places', and
/// here a contig is one block, so its read has to cover most of it.
#[test]
fn a_caller_goes_over_the_references_contigs() {
    let args = "HaplotypeCallerSpark -I {in} -R {turned} -O {vcf} -ERC GVCF --strict";
    for (strict, expected) in [
        ("false", [("chr2", 0), ("chr1", 1)]),
        ("true", [("chr1", 1), ("chr2", 1)]),
    ] {
        let args: Vec<_> = args.split(' ').chain([strict]).collect();
        let (status, stderr, output) = run_bam("called", &on_two_contigs(400, true), |_| {}, &args);
        assert_eq!(status, 0, "{strict}: {stderr}");
        let mut depths: Vec<(&str, i32)> = Vec::new();
        for line in output.lines().filter(|line| line.starts_with("chr")) {
            let contig = line.split('\t').next().expect("a contig");
            let depth = line.rsplit(':').nth(3).expect("GT:DP:GQ:MIN_DP:PL");
            let depth = depth.parse().expect("a depth");
            match depths.last_mut() {
                Some((last, deepest)) if *last == contig => *deepest = (*deepest).max(depth),
                _ => depths.push((contig, depth)),
            }
        }
        assert_eq!(depths, expected, "{strict}: {output}");
    }
}

/// A forward read's mate ends where the read's `MC` says, and where its insert size does without
/// it: the pair at 4200 is FR and the one at 5200 RF, as two of `SparkWalkersDump`'s seven are.
#[test]
fn the_metrics_read_where_a_mate_ends_from_its_cigar() {
    let mut sam = HEADER.to_string();
    for (at, mate_cigar) in [(4200, "\tMC:Z:10M"), (5200, "")] {
        let mate = at - 5;
        let read = format!("ACGTACGTAC\tIIIIIIIIII\tRG:Z:g1{mate_cigar}");
        sam += &format!("p{at}\t147\tchr1\t{mate}\t60\t10M\t=\t{at}\t15\t{read}\n");
        sam += &format!("p{at}\t99\tchr1\t{at}\t60\t10M\t=\t{mate}\t-15\t{read}\n");
    }
    for tool in [
        "CollectInsertSizeMetricsSpark -I {in} -O {out} -H unused.pdf",
        "CollectMultipleMetricsSpark -I {in} -O {out} --collectors CollectInsertSizeMetrics",
    ] {
        let args: Vec<_> = tool.split(' ').collect();
        let (status, stderr, output) = run("mate_end", &sam, &args);
        assert_eq!(status, 0, "{tool}: {stderr}");
        let each = output.contains("\t1\tFR\t") && output.contains("\t1\tRF\t");
        assert!(each, "{tool}: {output}");
    }
}

/// A record decoded for one of the `Fields` holds the tags they name, and nothing says of another
/// that it was in the file: each tag that these modules read is named by one of them. That it is
/// the one of the tool at hand is for that tool's own test.
#[test]
fn the_tags_the_spark_tools_read_are_named_by_their_fields() {
    let runners = include_str!("../src/runners_spark.rs");
    for module in [
        include_str!("../../gatk-tools/src/mark_duplicates_spark.rs"),
        include_str!("../../gatk-tools/src/read_metadata.rs"),
        include_str!("../../gatk-tools/src/spark_metrics.rs"),
    ] {
        let code = module.split("#[cfg(test)]").next().expect("the code");
        for read in code.split("Tag::new(b\"").skip(1) {
            let tag = &read[..2];
            let named = runners.contains(&format!("*b\"{tag}\""));
            assert!(
                named,
                "{tag} is read, and no `Fields` of runners_spark.rs names it"
            );
        }
    }
}

/// A known site whose line the codec refuses is met by the first read of its contig that is no
/// further from it than a query reads: a thousand bases in the walker, a hundred thousand on Spark.
/// Each file is asked in the order given, so one without an index is refused first or never.
#[test]
fn a_spoilt_known_site_is_met_by_a_read_that_asks_for_it() {
    let spoilt = "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing";
    let unindexed = "must support random access to enable queries by interval";
    let walker = "BaseRecalibrator -O {out} --known-sites";
    for (args, elsewhere, further) in [
        (format!("{walker} {{spoilt}}"), None, None),
        (
            format!("{walker} {{spoilt}} --known-sites {{unindexed}}"),
            Some((2, unindexed)),
            Some((2, unindexed)),
        ),
        (
            "BaseRecalibratorSpark -O {out} --known-sites {spoilt}".to_string(),
            None,
            Some((3, spoilt)),
        ),
        (
            "ReadsPipelineSpark -O {vcf} --known-sites {spoilt}".to_string(),
            None,
            Some((3, spoilt)),
        ),
    ] {
        for (chr2, refusal) in [(false, elsewhere), (true, further)] {
            let args: Vec<_> = (args.split(' '))
                .chain(["-I", "{in}", "-R", "{wide}"])
                .collect();
            let (status, stderr, output) = run("spoilt", &on_two_contigs(10, chr2), &args);
            let (expected, message) = refusal.unwrap_or((0, ""));
            assert_eq!(status, expected, "{args:?} {chr2}: {stderr}");
            assert!(stderr.contains(message), "{args:?} {chr2}: {stderr}");
            assert_eq!(output.is_empty(), status != 0, "{args:?} {chr2}: {output}");
        }
    }
}

/// The size of the shards is looked at as they are cut, the GQ bands and the name of the VCF as it
/// is about to be written, once the pipeline has written its reads.
#[test]
fn what_no_shard_and_no_vcf_can_be_made_of_is_refused() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let name = "Path does not end in VCF extension, and format not specified.";
    let size = "shardSize must be >= 1";
    for (args, refusal, written) in [
        ("HaplotypeCallerSpark -O {out}", name, false),
        (
            "HaplotypeCallerSpark -O {out} -ERC GVCF -GQB 20 -GQB 10",
            "The list of GQ partitions is out of order. Previous value is 20 but the next is 10.",
            false,
        ),
        (
            "ReadsPipelineSpark -O {out} --known-sites {sites} --output-bam {bam}",
            name,
            true,
        ),
        (
            "HaplotypeCallerSpark -O {vcf} --read-shard-size 0",
            size,
            false,
        ),
        (
            "HaplotypeCallerSpark -O {vcf} --read-shard-padding -1",
            "shardPadding must be >= 0",
            false,
        ),
        ("PileupSpark -O {vcf} --read-shard-size 0", size, false),
        (
            "CollectAllelicCountsSpark -O {vcf} -L chr1 --read-shard-size 0",
            size,
            false,
        ),
    ] {
        let args: Vec<_> = (args.split(' '))
            .chain(["-I", "{in}", "-R", "{ref}"])
            .collect();
        let (status, stderr, output) = run("refused", &sam, &args);
        assert_eq!(status, 3, "{args:?}: {stderr}");
        let refusal = format!("java.lang.IllegalArgumentException: {refusal}");
        assert!(stderr.contains(&refusal), "{args:?}: {stderr}");
        assert_eq!(!output.is_empty(), written, "{args:?}: {output}");
    }
}

/// CRAM 3.0 is refused by its number, before a read is asked for: the last of these is cut short.
#[test]
fn cram_3_0_is_refused_before_the_reads() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let (header, records) = htsjdk_bam::sam_file::read_sam(&sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header).expect("a writer");
    for _ in 0..5000 {
        writer.write(&records[0]).expect("a record");
    }
    let bytes = writer.finish().expect("the BAM");
    let bam = std::env::temp_dir().join(format!("gatk-cli-reads-cut-{}.bam", std::process::id()));
    let bam = bam.to_string_lossy().to_string();
    std::fs::write(&bam, &bytes[..bytes.len() * 6 / 10]).expect("the BAM file");
    let refusal = "CRAM 3.0 output is not supported by GATK Spark tools.";
    for tool in ["PrintReadsSpark", "SortSamSpark"] {
        let args = [tool, "-I", &bam, "-R", "{ref}", "-O", "{cram}"];
        let (status, stderr, _) = run("cut", &sam, &args);
        assert_eq!(status, 3, "{tool}: {stderr}");
        let version = ["--output-cram-version", "3.0"];
        let (status, stderr, _) = run("cut", &sam, &[&args[..], &version].concat());
        assert_eq!(status, 2, "{tool}: {stderr}");
        assert!(stderr.contains(refusal), "{tool}: {stderr}");
    }
    let _ = std::fs::remove_file(&bam);
}

/// A write that sorts its reads to the header knows two orders, and refuses htsjdk's third before
/// it asks for a read. The tools that write the reads as they come take any.
#[test]
fn a_sorted_write_refuses_the_duplicate_order() {
    let coordinate = matching(100, "10M", 10, "RG:Z:g1");
    let duplicate = coordinate.replace("SO:coordinate", "SO:duplicate");
    let unsorted =
        "USER ERROR has occurred: The sort order \"duplicate\" is not supported in Spark.";
    let unwritten = "CRAM 3.0 output is not supported by GATK Spark tools.";
    let recalibrate = "BQSRPipelineSpark -I {in} -R {ref} --known-sites {sites}";
    let pipeline = "ReadsPipelineSpark -I {in} -R {ref} --known-sites {sites} -O {vcf}";
    let compare = "CompareDuplicatesSpark -I {in} -I2 {in} -R {ref}";
    let cram = "-O {cram} -O2 {bam} --output-cram-version 3.0";
    for (command, more, sam, expected, refusal) in [
        ("PrintReadsSpark -I {in}", "-O {bam}", &duplicate, 0, ""),
        ("MarkDuplicatesSpark -I {in}", "-O {bam}", &duplicate, 0, ""),
        ("SortSamSpark -I {in}", "-O {bam}", &duplicate, 0, ""),
        (
            "SortSamSpark -I {in}",
            "-O {bam} -SO duplicate",
            &duplicate,
            1,
            "Argument sort-order has a bad value: duplicate.",
        ),
        (
            "RevertSamSpark -I {in}",
            "-O {bam} -SO duplicate",
            &duplicate,
            0,
            "",
        ),
        (recalibrate, "-O {bam}", &duplicate, 2, unsorted),
        (
            recalibrate,
            "-O {out} --sharded-output true",
            &duplicate,
            2,
            unsorted,
        ),
        (pipeline, "--read-shard-size 600", &duplicate, 0, ""),
        (pipeline, "--output-bam {bam}", &duplicate, 2, unsorted),
        (compare, "--verbosity INFO", &duplicate, 0, ""),
        (compare, "-O {bam} -O2 {sam}", &duplicate, 2, unsorted),
        (compare, cram, &duplicate, 2, unwritten),
        (compare, cram, &coordinate, 2, unwritten),
    ] {
        let args: Vec<_> = command.split(' ').chain(more.split(' ')).collect();
        let (status, stderr, _) = run_bam("duplicate", sam, |_| {}, &args);
        assert_eq!(status, expected, "{args:?}: {stderr}");
        assert!(stderr.contains(refusal), "{args:?}: {stderr}");
    }
}

/// Each part of a sharded output is written by a writer that holds its reads to the header's order,
/// as the writer of the parts of a single file does not.
#[test]
fn a_sharded_output_is_held_to_its_order() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let after = sam
        .lines()
        .last()
        .expect("a read")
        .replace("\t100\t", "\t200\t");
    let revert = &["RevertSamSpark", "-I", "{in}", "-O"][..];
    let sharded = &["{out}", "--sharded-output", "true"][..];
    for (first, output, expected) in [
        ("b", sharded, 3),
        ("b", &["{bam}"][..], 0),
        ("a", sharded, 0),
    ] {
        let sam = sam.replace("\na\t", &format!("\n{first}\t")) + &after + "\n";
        let args = [revert, output].concat();
        let (status, stderr, _) = run_bam("shards", &sam, |_| {}, &args);
        assert_eq!(status, expected, "{first} {output:?}: {stderr}");
        assert_eq!(stderr.contains(WRITING), expected == 3, "{stderr}");
    }
}

/// The order of duplicates too, by what `SAMRecordDuplicateComparator` compares of a file: a reverse
/// read stands at its end. Recorded for PrintReads and PrintReadsSpark.
#[test]
fn a_sharded_output_is_held_to_the_duplicate_order() {
    let read = |name: &str, flag: i32, start: usize| {
        matching(start, "10M", 10, "RG:Z:g1")[SHORT.len()..].replacen(
            "a\t0\t",
            &format!("{name}\t{flag}\t"),
            1,
        )
    };
    let header = SHORT.replace("SO:coordinate", "SO:duplicate");
    // A job's failure leaves its cause in the log.
    for (args, said) in [
        (
            "PrintReadsSpark -I {in} -O {out} --sharded-output true",
            WRITING,
        ),
        ("PrintReads -I {in} -O {bam}", "Sort order is duplicate."),
    ] {
        let args: Vec<_> = args.split(' ').collect();
        for (reads, expected) in [
            ([read("a", 0, 100), read("b", 0, 200)], 0),
            ([read("a", 0, 200), read("b", 0, 100)], 3),
            // Its end, 109, is after 105.
            ([read("a", 16, 100), read("b", 0, 105)], 3),
            ([read("a", 0, 105), read("b", 16, 100)], 0),
        ] {
            let sam = header.clone() + &reads.concat();
            let (status, stderr, _) = run_bam("duplicates", &sam, |_| {}, &args);
            assert_eq!(status, expected, "{reads:?}: {stderr}");
            assert_eq!(stderr.contains(said), expected == 3, "{stderr}");
        }
    }
}

/// The writer of a single BAM asks for the references in order, for its index, and no more.
#[test]
fn a_bam_whose_references_go_back_is_not_indexed() {
    let read = |contig: &str, start: u32| {
        format!("a\t0\t{contig}\t{start}\t60\t10M\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n")
    };
    let args = ["PrintReadsSpark", "-I", "{in}", "-O", "{bam}"];
    let back = format!("{HEADER}{}{}", read("chr2", 500), read("chr1", 1000));
    let (status, stderr, _) = run("references", &back, &args);
    assert_eq!(status, 3, "{stderr}");
    assert!(stderr.contains(WRITING), "{stderr}");
    let refusal = "Exception creating BAM index for record a";
    let cause = "\nCaused by: htsjdk.samtools.SAMException: Unexpected reference 0 when \
                 constructing index for 1 for record a";
    let positions = format!("{HEADER}{}{}", read("chr1", 1200), read("chr1", 1000));
    let (status, stderr, _) = run("positions", &positions, &args);
    assert_eq!(status, 0, "{stderr}");

    let bam = std::env::temp_dir().join(format!("gatk-cli-reads-back-{}.bam", std::process::id()));
    let bam = bam.to_string_lossy().to_string();
    for (sam, expected) in [(&back, 3), (&positions, 0)] {
        let (header, records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
        let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header).expect("a writer");
        for record in &records {
            writer.write(record).expect("a record");
        }
        std::fs::write(&bam, writer.finish().expect("the BAM")).expect("the BAM file");
        let index = scratch("index").with_extension("sbi");
        let output = index.to_string_lossy();
        for args in [
            &["BuildBamIndex", "-I", &bam, "-O", &output][..],
            &[
                "CreateHadoopBamSplittingIndex",
                "-I",
                &bam,
                "-O",
                &output,
                "--create-bai",
            ],
        ] {
            let (status, stderr, _) = run("index", sam, args);
            assert_eq!(index.exists(), expected == 0, "{}", args[0]);
            let _ = std::fs::remove_file(&index);
            let _ = std::fs::remove_file(index.with_extension("bai"));
            assert_eq!(status, expected, "{}: {stderr}", args[0]);
            for words in [refusal, cause] {
                assert_eq!(stderr.contains(words), expected == 3, "{args:?}: {stderr}");
            }
        }
    }
    let _ = std::fs::remove_file(&bam);
}

/// A no-call is passed over before its quality is looked at, and a quality is a signed byte.
#[test]
fn a_quality_no_count_holds_is_refused_under_a_called_base_alone() {
    let args = ["QualityScoreDistributionSpark", "-I", "{in}", "-O", "{out}"];
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    let high_at = |at: usize| {
        let change = move |read: &mut htsjdk_bam::record::BamRecord| {
            read.read_bases[4] = b'N';
            read.base_qualities[at] = 200;
        };
        run_bam("high", &sam, change, &args)
    };
    let (status, stderr, output) = high_at(4);
    assert_eq!(status, 0, "{stderr}");
    assert!(
        output.ends_with("QUALITY\tCOUNT_OF_Q\n30\t9\n\n"),
        "{output}"
    );
    let (status, stderr, _) = high_at(5);
    assert_eq!(status, 3, "{stderr}");
    let refusal = "Index -56 out of bounds for length 128";
    assert!(stderr.contains(refusal), "{stderr}");
}

/// A first quality of 0xFF is no quality at all, and Java's own index into none is what refuses
/// the read: where a quality is asked for, and no earlier. Measured in `PileupSpark`; the others are
/// from the source.
#[test]
fn a_read_without_qualities_is_refused_where_one_is_asked_for() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let first = "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0";
    let last = "java.lang.ArrayIndexOutOfBoundsException: Index 9 out of bounds for length 0";
    let run = |args: &[&str], sam: &str, qualities: &[u8]| {
        let lax = &["-I", "{in}", "--disable-tool-default-read-filters", "true"];
        let change = |read: &mut htsjdk_bam::record::BamRecord| {
            read.base_qualities = qualities[..qualities.len().min(read.read_bases.len())].to_vec();
        };
        let (status, stderr, _) = run_bam("none", sam, change, &[args, lax].concat());
        (status, stderr)
    };
    let written = &["-R", "{ref}", "-O", "{out}"][..];
    let called = &["-R", "{ref}", "-O", "{vcf}"][..];
    let loci = &["-L", "chr1:1-600"][..];
    for (tool, more, refusal) in [
        ("PileupSpark", &[][..], first),
        ("Pileup", &[], first),
        (
            "CallableLoci",
            &["-L", "chr1:1-600", "--summary", "{bam}"],
            first,
        ),
        ("CollectAllelicCounts", loci, first),
        ("CollectAllelicCountsSpark", loci, first),
        ("CollectF1R2Counts", &[], first),
        ("DepthOfCoverage", loci, first),
        ("HaplotypeCaller", &[], first),
        ("HaplotypeCallerSpark", &[], first),
        ("Mutect2", &[], first),
        ("ReadAnonymizer", &[], first),
        ("ClipReads", &["-QT", "10"], last),
    ] {
        for qualities in [&[][..], &[0xff, 30, 30, 30, 30, 30, 30, 30, 30, 30]] {
            let output = if tool.starts_with("HaplotypeCaller") {
                called
            } else {
                written
            };
            let (status, stderr) = run(&[&[tool][..], output, more].concat(), &sam, qualities);
            assert_eq!(status, 3, "{tool} {qualities:?}: {stderr}");
            assert!(stderr.contains(refusal), "{tool} {qualities:?}: {stderr}");
        }
    }
    // Mapped too low to count, and over a locus with no base before it.
    let low = sam.replace("\t60\t", "\t5\t");
    let edge = matching(1, "1M", 1, "RG:Z:g1");
    let callable = ["CallableLoci", "-L", "chr1:1-600", "--summary", "{bam}"];
    for (tool, sam) in [(&callable[..], &low), (&["CollectF1R2Counts"], &edge)] {
        let (status, stderr) = run(&[tool, written].concat(), sam, &[]);
        assert_eq!(status, 0, "{tool:?}: {stderr}");
    }
}

/// `ReadAnonymizer` makes an interval of every read before anything else, its default filters off.
/// From the source.
#[test]
fn a_read_with_no_interval_is_not_anonymized() {
    let args = [
        "ReadAnonymizer",
        "-I",
        "{in}",
        "-R",
        "{ref}",
        "-O",
        "{bam}",
        "--disable-tool-default-read-filters",
        "true",
    ];
    let unmapped = matching(100, "10M", 10, "RG:Z:g1").replace("a\t0\t", "a\t4\t");
    let inserted = matching(100, "10I", 10, "RG:Z:g1");
    for (sam, refusal) in [
        (unmapped, "Invalid interval. Contig:null start:0 end:0"),
        (inserted, "Invalid interval. Contig:chr1 start:100 end:99"),
    ] {
        let (status, stderr, _) = run_bam("anonymized", &sam, |_| {}, &args);
        assert_eq!(status, 3, "{stderr}");
        let refusal = format!("java.lang.IllegalArgumentException: {refusal}");
        assert!(stderr.contains(&refusal), "{stderr}");
    }
}

/// htsjdk refuses a CIGAR that its `CG` tag belies once it is asked for, and looks for one in the
/// tags of a BAM alone. The refusals of the Spark tools were measured; what is taken, and
/// `CountReads`, are from the source.
#[test]
fn a_cigar_its_tag_belies_is_refused_where_one_is_asked_for() {
    let sam = matching(100, "10S10N", 10, "RG:Z:g1\tCG:B:I,80,80");
    let refusal = "java.lang.IllegalStateException: Only Cigar with > 65535 operators should be \
                   placed in CG tag. Found 2 operators. \n Here's the Cigar:\n5M5M";
    let lax = &["--disable-tool-default-read-filters", "true"][..];
    let print = &["PrintReadsSpark", "-I", "{in}", "-O", "{bam}"][..];
    let mark = &["MarkDuplicatesSpark", "-I", "{in}", "-O", "{bam}"][..];
    let bases = &["CountBasesSpark", "-I", "{in}"][..];
    for (args, more, expected) in [
        (print, &[][..], 3),
        (mark, &[], 3),
        (bases, &[], 3),
        (bases, lax, 0),
        (&["CountReadsSpark", "-I", "{in}"], &[], 0),
        (&["CountReads", "-I", "{in}"], lax, 3),
    ] {
        let (status, stderr, _) = run_bam("belied", &sam, |_| {}, &[args, more].concat());
        assert_eq!(status, expected, "{args:?}: {stderr}");
        assert!(
            status == 0 || stderr.contains(refusal),
            "{args:?}: {stderr}"
        );
    }
    let (status, stderr, _) = run("spelled", &sam, print);
    assert_eq!(status, 0, "{stderr}");
}

/// A read with no base on the reference has no interval to ask the known sites for, and is refused
/// for itself before their index is missed.
#[test]
fn a_read_without_an_interval_asks_for_no_known_site() {
    let args = "BaseRecalibrator -I {in} -R {ref} --known-sites {unindexed} -O {out}";
    let args: Vec<_> = args.split(' ').collect();
    for (cigar, expected, refusal) in [
        (
            "10M",
            2,
            "must support random access to enable queries by interval",
        ),
        ("10S", 3, "cigar is completely soft-clipped"),
    ] {
        let (status, stderr, _) = run("no-site", &matching(9, cigar, 10, "RG:Z:g1"), &args);
        assert_eq!(status, expected, "{cigar}: {stderr}");
        assert!(stderr.contains(refusal), "{cigar}: {stderr}");
    }
}

/// Known sites are queried, which takes their index. The Spark tools ask for it in a task, so its
/// lack is no error of the user's, and with no read to query for it is not missed.
#[test]
fn known_sites_without_an_index_are_refused_by_a_task() {
    let read = matching(9, "10M", 10, "RG:Z:g1");
    let missing = "java.io.FileNotFoundException: File file:/none.vcf does not exist";
    for (tool, sam, sites, expected, refusal) in [
        (
            "BaseRecalibratorSpark -O {out}",
            &read[..],
            "{unindexed}",
            3,
            RANDOM_ACCESS,
        ),
        (
            "BQSRPipelineSpark -O {bam}",
            &read,
            "{unindexed}",
            3,
            RANDOM_ACCESS,
        ),
        (
            "ReadsPipelineSpark -O {vcf}",
            &read,
            "{unindexed}",
            3,
            RANDOM_ACCESS,
        ),
        (
            "BaseRecalibratorSpark -O {out}",
            SHORT,
            "{unindexed}",
            0,
            "",
        ),
        (
            "BaseRecalibratorSpark -O {out}",
            SHORT,
            "/none.vcf",
            3,
            missing,
        ),
    ] {
        let command = format!("{tool} -I {{in}} -R {{ref}} --known-sites {sites}");
        let command: Vec<_> = command.split(' ').collect();
        let (status, stderr, _) = run("unindexed", sam, &command);
        assert_eq!(status, expected, "{command:?}: {stderr}");
        assert!(stderr.contains(refusal), "{command:?}: {stderr}");
    }
}

const RANDOM_ACCESS: &str = "must support random access to enable queries by interval";

/// To Java a quality of 128 or more is negative: too low to be recalibrated or counted, and refused
/// where a read is given its qualities. Measured in the recalibration tools and
/// `PathSeqFilterSpark`; the others are from the source.
#[test]
fn a_negative_quality_is_not_counted_and_not_given_to_a_read() {
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    let run = |args: &[&str]| run_bam("negative", &sam, |read| read.base_qualities[5] = 200, args);
    let (status, stderr, table) = run(&RECALIBRATE);
    assert_eq!(status, 0, "{stderr}");
    let row = quality_row(&table);
    assert_eq!((row[1], row[4]), ("30", "9"), "{row:?}");

    // The base alignment quality looks every quality up, once a read has a mismatch.
    let baq = "BaseRecalibrator -I {in} -R {ref} --known-sites {sites} -O {out} --enable-baq true";
    let baq: Vec<_> = baq.split(' ').collect();
    assert_eq!(run(&baq).0, 0);
    let mismatched = sam.replace("\tACGTTGCAAC\t", "\tACTTTGNAAC\t");
    assert_ne!(mismatched, sam);
    let high = |read: &mut htsjdk_bam::record::BamRecord| read.base_qualities[6] = 200;
    let (status, stderr, _) = run_bam("negative", &mismatched, high, &baq);
    assert_eq!(status, 3, "{stderr}");
    let refusal = "ArrayIndexOutOfBoundsException: Index -56 out of bounds for length 94";
    assert!(stderr.contains(refusal), "{stderr}");

    for tool in ["CollectAllelicCounts", "CollectAllelicCountsSpark"] {
        let args = "-I {in} -R {ref} -O {out} -L chr1:13-14";
        let args: Vec<_> = [tool].into_iter().chain(args.split(' ')).collect();
        let (status, stderr, counts) = run(&args);
        assert_eq!(status, 0, "{tool}: {stderr}");
        let expected = "\nchr1\t13\t1\t0\tT\tN\nchr1\t14\t0\t0\tG\tN\n";
        assert!(counts.ends_with(expected), "{tool}: {counts}");
    }

    let recalibrate = "BQSRPipelineSpark -I {in} -R {ref} --known-sites {sites} -O {bam}";
    let filter = "PathSeqFilterSpark -I {in} --unpaired-output {bam} --min-clipped-read-length 5";
    let refusal = "java.lang.IllegalArgumentException: Base quality score -56 is invalid";
    for command in [
        recalibrate,
        filter,
        "ReadAnonymizer -I {in} -R {ref} -O {bam}",
        "ClipReads -I {in} -O {bam} -CT 1-3 -CR WRITE_Q0S",
        "ClipReads -I {in} -O {bam} -CT 1-3 -CR HARDCLIP_BASES",
        // The read starts before the padded region, and is cut there.
        "HaplotypeCaller -I {in} -R {ref} -O {out} -L chr1:112-120 --force-active true",
    ] {
        let (status, stderr, _) = run(&command.split(' ').collect::<Vec<_>>());
        assert_eq!(status, 3, "{command}: {stderr}");
        assert!(stderr.contains(refusal), "{command}: {stderr}");
    }
}

/// The metrics add a quality of 128 or more as the negative number it is to Java, and the line of
/// a pileup has no character for it.
#[test]
fn a_negative_quality_is_added_as_one() {
    let read = |start: u32, quality: &str| {
        let qualities = quality.repeat(20);
        format!(
            "a\t0\tchr1\t{start}\t60\t20M\t*\t0\t0\tACGTTGCAACGTTGCAACGT\t{qualities}\tRG:Z:g1\n"
        )
    };
    let sam = format!("{HEADER}{}{}", read(1000, "?"), read(2000, ":").repeat(5));
    let high = |read: &mut htsjdk_bam::record::BamRecord| {
        if read.alignment_start == 1000 {
            read.base_qualities[19] = 200;
        }
    };
    for (tool, expected) in [
        ("MeanQualityByCycleSpark", "\n19\t25.833333\n20\t11.5\n"),
        (
            "CollectQualityYieldMetricsSpark",
            "\n6\t6\t20\t120\t120\t119\t119\t19\t19\t150\t150\n",
        ),
        ("PileupSpark", "\nchr1 1019 N T \u{fffd} \n"),
    ] {
        let args = [tool, "-I", "{in}", "-O", "{out}"];
        let (status, stderr, output) = run_bam("added", &sam, high, &args);
        assert_eq!(status, 0, "{tool}: {stderr}");
        assert!(output.contains(expected), "{tool}: {output}");
    }
}

/// SAM text has no character for a quality above 93. `PrintReads` is from the source.
#[test]
fn a_quality_no_character_stands_for_is_not_written_as_text() {
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    let refusal = "java.lang.IllegalArgumentException: Cannot encode phred score: 200";
    for tool in [
        "PrintReadsSpark",
        "RevertSamSpark",
        "SortSamSpark",
        "MarkDuplicatesSpark",
        "PrintReads",
    ] {
        let args = [tool, "-I", "{in}", "-O", "{sam}"];
        let high = |read: &mut htsjdk_bam::record::BamRecord| read.base_qualities[5] = 200;
        let (status, stderr, _) = run_bam("text", &sam, high, &args);
        assert_eq!(status, 3, "{tool}: {stderr}");
        assert!(stderr.contains(refusal), "{tool}: {stderr}");
    }
}

/// A name of 255 characters, one more than a BAM record holds, is written as SAM text; a tool that
/// has to shuffle its reads to sort them refuses it.
#[test]
fn a_name_too_long_for_a_record_is_not_shuffled() {
    let refusal = "Value (256) to large to be written as ubyte.";
    for (tool, length, expected) in [
        ("PrintReadsSpark", 255, 0),
        ("RevertSamSpark", 255, 0),
        ("SortSamSpark", 254, 0),
        ("SortSamSpark", 255, 3),
        ("MarkDuplicatesSpark", 254, 0),
        ("MarkDuplicatesSpark", 255, 3),
    ] {
        let sam = format!("{HEADER}{}\t0\t{READ}\n", "n".repeat(length));
        let (status, stderr, _) = run("long", &sam, &[tool, "-I", "{in}", "-O", "{sam}"]);
        assert_eq!(status, expected, "{tool} {length}: {stderr}");
        let refused = stderr.contains(refusal) || stderr.contains(WRITING);
        assert_eq!(refused, expected == 3, "{tool}: {stderr}");
    }
}

/// Nor is a read whose qualities are not one a base, which `PrintReadsSpark` writes as SAM text.
#[test]
fn a_read_short_of_a_quality_is_not_shuffled() {
    let sam = matching(100, "10M", 10, "RG:Z:g1").replace("??????????", "?????????");
    let refusal = "java.lang.RuntimeException: Mismatch between read length and quals length \
                   writing read a; read length: 10; quals length: 9";
    for (tool, expected, words) in [
        ("PrintReadsSpark", 0, ""),
        ("SortSamSpark", 3, WRITING),
        ("MarkDuplicatesSpark", 3, refusal),
    ] {
        let args = [
            tool,
            "-I",
            "{in}",
            "-O",
            "{sam}",
            "--read-validation-stringency",
            "SILENT",
        ];
        let (status, stderr, _) = run("short", &sam, &args);
        assert_eq!(status, expected, "{tool}: {stderr}");
        assert!(stderr.contains(words), "{tool}: {stderr}");
    }
}

/// Nor a base that BAM has no code for, which a write without a shuffle turns into `N`.
#[test]
fn a_read_with_a_base_of_no_code_is_not_shuffled() {
    let sam = format!("{HEADER}a\t0\t{READ}\n").replace("ACGTACGTAC", "AEGTACGTAC");
    let refusal =
        "java.lang.IllegalArgumentException: Bad base passed to charToCompressedBaseLow: \
                   E(69)";
    for (command, expected, words) in [
        ("PrintReadsSpark", 0, ""),
        ("RevertSamSpark", 0, ""),
        ("RevertSamSpark --sanitize true", 3, refusal),
        ("SortSamSpark -SO queryname", 3, WRITING),
        ("MarkDuplicatesSpark", 3, refusal),
    ] {
        let args = format!("{command} -I {{in}} -O {{sam}}");
        let args: Vec<_> = args.split_whitespace().collect();
        let (status, stderr, _) = run("base", &sam, &args);
        assert_eq!(status, expected, "{command}: {stderr}");
        assert!(stderr.contains(words), "{command}: {stderr}");
    }
}

/// GATK deletes a folder that has the output's name, with what is in it. This port does not.
#[test]
fn a_folder_with_the_name_of_the_output_is_left_alone() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let folder = scratch("folder").with_extension("bam");
    let kept = folder.join("kept");
    std::fs::create_dir_all(&folder).expect("a folder");
    std::fs::write(&kept, "kept").expect("a file");
    let output = folder.to_string_lossy();
    let (status, stderr, _) = run(
        "exists",
        &sam,
        &["PrintReadsSpark", "-I", "{in}", "-O", &output],
    );
    let left = std::fs::read_to_string(&kept);
    let _ = std::fs::remove_dir_all(&folder);
    assert_eq!(status, 3, "{stderr}");
    let said = format!("The output {output} is an existing folder.");
    assert!(stderr.contains(&said), "{stderr}");
    assert_eq!(left.ok().as_deref(), Some("kept"));
}

/// Hadoop makes the folders a joined output lacks.
#[test]
fn a_spark_tool_makes_the_folder_of_its_reads() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let dir = scratch("folder");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    for (name, more) in [
        ("no/such/o.bam", &[][..]),
        ("nor/such/o.sam", &[]),
        ("neither/such/o.cram", &["-R", "{ref}"]),
    ] {
        let output = path(name);
        let args = [&["PrintReadsSpark", "-I", "{in}", "-O", &output], more].concat();
        let (status, stderr, _) = run("folder", &sam, &args);
        assert_eq!(status, 0, "{name}: {stderr}");
        assert!(std::path::Path::new(&output).exists(), "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A write that fails takes away the folders it made, and no other, were it empty.
#[test]
fn a_failed_write_leaves_the_folders_that_were_there() {
    let sam = matching(100, "10M", 10, "RG:Z:g1") + "not a read\n";
    let dir = scratch("failed");
    let empty = dir.join("empty");
    std::fs::create_dir_all(&empty).expect("a folder");
    let output = empty.join("no/such/o.bam").to_string_lossy().to_string();
    let args = ["PrintReadsSpark", "-I", "{in}", "-O", &output];
    let (status, stderr, _) = run("failed", &sam, &args);
    let left = std::fs::read_dir(&empty).map(Iterator::count);
    let _ = std::fs::remove_dir_all(&dir);
    assert_ne!(status, 0, "{stderr}");
    assert_eq!(left.ok(), Some(0), "{stderr}");
}

/// Nor one that was there, were the way to it through a folder that the write made.
#[test]
fn a_failed_write_leaves_a_folder_reached_through_one_it_made() {
    let sam = matching(100, "10M", 10, "RG:Z:g1") + "not a read\n";
    let dir = scratch("failed-through");
    std::fs::create_dir_all(dir.join("old")).expect("a folder");
    let output = dir.join("new/../old/o.bam").to_string_lossy().to_string();
    let args = ["PrintReadsSpark", "-I", "{in}", "-O", &output];
    let (status, stderr, _) = run("failed-through", &sam, &args);
    let left = ["old", "new"].map(|name| dir.join(name).exists());
    let _ = std::fs::remove_dir_all(&dir);
    assert_ne!(status, 0, "{stderr}");
    assert_eq!(left, [true, false], "{stderr}");
}

/// `BucketUtils.createFile` makes no folder: a file that cannot be created is a user's error.
#[test]
fn a_metrics_file_in_no_folder_is_a_users_error() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let metrics = scratch("nowhere").join("m.txt");
    let metrics = metrics.to_string_lossy();
    let args = "MarkDuplicatesSpark -I {in} -O {bam} -M";
    let args: Vec<_> = args.split(' ').chain([&*metrics]).collect();
    let (status, stderr, _) = run("metrics", &sam, &args);
    assert_eq!(status, 2, "{stderr}");
    let said = format!("Could not create file at path:{metrics}");
    assert!(stderr.contains(&said), "{stderr}");
}

/// The second BAM is traversed under the first's intervals, `unmapped` among them.
#[test]
fn both_bams_are_compared_over_the_unmapped_interval() {
    let sam = matching(100, "10M", 10, "RG:Z:g1");
    let args = [
        "CompareDuplicatesSpark",
        "-I",
        "{in}",
        "-I2",
        "{in}",
        "-L",
        "unmapped",
    ];
    let (status, stderr, _) = run("unmapped-only", &sam, &args);
    assert_eq!(status, 0, "{stderr}");
}

/// `-L unmapped` is the reads without a place, alone or after those of the other intervals.
#[test]
fn duplicates_are_marked_among_the_reads_the_unmapped_interval_names() {
    let unplaced = "b\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\t??????????\tRG:Z:g1\n";
    let sam = format!("{HEADER}a\t0\t{READ}\n{unplaced}");
    let args = &[
        "MarkDuplicatesSpark",
        "-I",
        "{in}",
        "-O",
        "{bam}",
        "-M",
        "{out}",
    ][..];
    let unmapped = &["-L", "unmapped"][..];
    for (intervals, counted) in [
        (&["-L", "chr1"][..], "\nl1\t1\t0\t0\t0\t"),
        (unmapped, "\nl1\t0\t0\t0\t1\t"),
        (&["-L", "chr1", "-L", "unmapped"], "\nl1\t1\t0\t0\t1\t"),
    ] {
        let args = [args, intervals].concat();
        let (status, stderr, metrics) = run_bam("unmapped", &sam, |_| {}, &args);
        assert_eq!(status, 0, "{stderr}");
        assert!(metrics.contains(counted), "{intervals:?}: {metrics}");
    }
}

/// `RevertSamSpark --sanitize` brings the first reads of each group to the driver, and a read whose
/// original qualities are not as many as its bases does not come through.
#[test]
fn original_qualities_of_another_length_are_not_sanitized() {
    let args = [
        "RevertSamSpark",
        "-I",
        "{in}",
        "-O",
        "{bam}",
        "--sanitize",
        "true",
    ];
    for (original, length) in [("IIIII", 5), ("IIIIIIIIIIII", 12)] {
        let sam = format!("{HEADER}a\t0\t{READ}\nx\t0\t{READ}\tOQ:Z:{original}\n");
        let (status, stderr, _) = run("sanitize", &sam, &args);
        assert_eq!(status, 3, "{stderr}");
        let refusal = format!(
            "java.lang.RuntimeException: Mismatch between read length and quals length writing \
             read x; read length: 10; quals length: {length}"
        );
        assert!(stderr.contains(&refusal), "{stderr}");
    }
}

/// The files `--output-by-readgroup` names itself are of the input's format.
#[test]
fn reads_are_reverted_by_read_group_into_the_format_they_came_in() {
    let read = |flags: u16, bases: &str| {
        format!("u0\t{flags}\t*\t0\t0\t*\t*\t0\t0\t{bases}\t????????\tRG:Z:g1\n")
    };
    let pair = read(77, "TTTTTTTT") + &read(141, "CCCCCCCC");
    let args = [
        "RevertSamSpark",
        "-I",
        "{in}",
        "-O",
        "{out}",
        "--output-by-readgroup",
        "true",
    ];
    let (status, stderr, reverted) = run("by-group", &format!("{SHORT}{pair}"), &args);
    assert_eq!(status, 0, "{stderr}");
    let header = "@HD\tVN:1.6\tSO:queryname\n@RG\tID:g1\tSM:s\tLB:l1\tPL:ILLUMINA\tPU:u1\n";
    assert_eq!(reverted, format!("{header}{pair}"));
}

/// The tags of a read whose alignment goes are written from their list, in its order and each
/// integer in its smallest type, though it had no cigar and loses no tag.
#[test]
fn a_reverted_read_is_not_written_with_the_tags_as_they_were_read() {
    let sam = format!("{HEADER}a\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t????\n");
    let (read, listed) = ("NMC\x02RGZg1\0", "RGZg1\0NMc\x02");
    let tagged = |record: &mut BamRecord| {
        let mut bytes = record.encode().expect("a record");
        bytes.extend_from_slice(read.as_bytes());
        let length = bytes.len() as u32 - 4;
        bytes[..4].copy_from_slice(&length.to_le_bytes());
        *record = (BamRecord::decode(&bytes).expect("a record").expect("one")).0;
    };
    let args = ["RevertSamSpark", "-I", "{in}", "-O", "{bam}"];
    let kept = ["--keep-alignment-information", "true"];
    for (more, tags) in [(&[][..], listed), (&kept, read)] {
        let (status, stderr, output) = run_bam("tags", &sam, tagged, &[&args[..], more].concat());
        assert_eq!(status, 0, "{stderr}");
        assert!(output.ends_with(tags), "{more:?}: {output:?}");
    }
}

/// An output that is a link is replaced by what a Spark tool writes, and the file it leads to is
/// left alone, where a walker writes through the link, over whatever the file held.
#[test]
fn a_link_is_replaced_by_a_spark_tools_output() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-links-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let sam = matching(9, "10M", 10, "RG:Z:g1");
    for (tool, kind) in [
        ("PrintReadsSpark", "sam"),
        ("PrintReadsSpark", "bam"),
        ("PrintReadsSpark", "cram"),
        ("HaplotypeCallerSpark", "vcf"),
        ("HaplotypeCallerSpark", "vcf.gz"),
        ("HaplotypeCaller", "vcf"),
        ("HaplotypeCaller", "vcf.gz"),
    ] {
        let (file, link) = (dir.join(kind), dir.join(format!("link.{kind}")));
        std::fs::write(&file, "before").expect("a file");
        let _ = std::fs::remove_file(&link);
        std::os::unix::fs::symlink(&file, &link).expect("a link");
        let output = link.to_string_lossy();
        let args = [tool, "-I", "{in}", "-R", "{ref}", "-O", &output];
        let (status, stderr, _) = run_bam("link", &sam, |_| {}, &args);
        assert_eq!(status, 0, "{tool} {kind}: {stderr}");
        let spark = tool.ends_with("Spark");
        assert_eq!(link.is_symlink(), !spark, "{tool} {kind}");
        assert_ne!(std::fs::read(&link).expect("the output"), b"before");
        let kept = std::fs::read(&file).expect("the file") == b"before";
        assert_eq!(kept, spark, "{tool} {kind}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `CollectAllelicCounts` names its sample before the traversal looks at its depth, and the Spark
/// tools look at the depth before anything of their own. `-L unmapped` is from the source.
#[test]
fn a_bad_depth_and_two_samples_are_refused_in_the_order_the_tool_meets_them() {
    let one = matching(9, "10M", 10, "RG:Z:g1");
    let two = one.replacen("a\t0", "@RG\tID:g2\tSM:t\tLB:l1\na\t0", 1);
    let depth = "Argument max-depth-per-sample has a bad value: -1. should be a positive number";
    let samples = "The input header contains more than one unique sample name: s, t";
    for (tool, sam, interval, value, expected, refusal) in [
        ("CollectAllelicCounts", &two, "chr1:1-50", "-1", 3, samples),
        ("CollectAllelicCounts", &two, "chr1:1-50", "0", 3, samples),
        ("CollectAllelicCounts", &one, "chr1:1-50", "-1", 1, depth),
        (
            "CollectAllelicCountsSpark",
            &two,
            "chr1:1-50",
            "-1",
            1,
            depth,
        ),
        (
            "CollectAllelicCountsSpark",
            &two,
            "chr1:1-50",
            "0",
            3,
            samples,
        ),
        (
            "CollectAllelicCountsSpark",
            &one,
            "unmapped",
            "-1",
            1,
            depth,
        ),
        ("PileupSpark", &one, "unmapped", "-1", 1, depth),
    ] {
        let args = [
            tool,
            "-I",
            "{in}",
            "-R",
            "{ref}",
            "-O",
            "{out}",
            "-L",
            interval,
            "--max-depth-per-sample",
            value,
        ];
        let (status, stderr, _) = run_bam("depths", sam, |_| {}, &args);
        assert_eq!(status, expected, "{tool} {interval} {value}: {stderr}");
        assert!(
            stderr.contains(refusal),
            "{tool} {interval} {value}: {stderr}"
        );
    }
}
