//! Every read filter `--read-filter` accepts in GATK 4.7.0.0, with its arguments, through the
//! port's command line.
//!
//! Golden from `tools/readfilter-conformance/ReadFilterArgumentsDump.java`: every filter the
//! descriptor discovers, run through `CountReads` over `ReadFilterDump`'s corpus, once with only
//! the arguments it requires and once more for each optional argument given alone. A filter the
//! port refuses, an argument it does not read or a default it starts elsewhere is a count that
//! differs. HaplotypeCaller refused `OverclippedReadFilter` that way: the shared filter builder
//! carried six parameterised filters out of the twenty that take arguments.
//!
//! The golden also lists every `GATKTool` that takes `--read-filter`, and each one the port runs
//! must parse every case's filter arguments: the descriptor is the same on all of them.

use gatk_corpus as corpus;

/// The filters still refused, with the reason. Not one is a filter GATK refuses.
const NOT_PORTED: &[&str] = &[
    // The filter is ported over a context, but building that context from a read
    // (`getAttributeAsString` of every tag) is not, and an absent tag throws while the traversal
    // runs, which the port's infallible read filter cannot report (#1392).
    "JexlExpressionReadTagValueFilter",
];

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/read_filter_arguments.txt.gz"),
    )
}

/// Each case: the filter, its arguments, and GATK's answer.
fn cases(text: &str) -> Vec<(String, Vec<String>, String)> {
    text.lines()
        .filter_map(|line| line.strip_prefix("case\t"))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let (answer, args) = fields[1..].split_last().expect("arguments and an answer");
            (
                fields[0].to_string(),
                args.iter().map(|arg| arg.to_string()).collect(),
                answer.to_string(),
            )
        })
        .collect()
}

/// The golden's corpus BAM, written to a scratch directory of the test's own.
fn corpus_bam(text: &str, scratch: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(scratch);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let bam = dir.join("corpus.bam");
    let encoded = text
        .lines()
        .find_map(|line| line.strip_prefix("bam\t"))
        .expect("the corpus");
    std::fs::write(&bam, corpus::decode_base64(encoded)).expect("the corpus BAM");
    bam
}

/// `Tool returned:` and then the count, or the failure.
fn count_reads(argv: &[String]) -> String {
    let outcome = gatk_cli::run(argv);
    if outcome.status == 0 {
        outcome
            .stdout
            .trim()
            .lines()
            .last()
            .unwrap_or("")
            .trim()
            .to_string()
    } else {
        format!("ERROR exit {}: {}", outcome.status, outcome.stderr.trim())
    }
}

#[test]
fn every_filter_and_argument_counts_what_gatk_counts() {
    let text = golden();
    let bam = corpus_bam(&text, "gatk-cli-read-filter-arguments");

    let cases = cases(&text);
    let filters: std::collections::BTreeSet<&str> =
        cases.iter().map(|(filter, ..)| filter.as_str()).collect();
    assert_eq!(
        filters.len(),
        gatk_tools::plugin_ownership::CATALOGUE.len(),
        "the golden's filters are the catalogue's"
    );
    let mut wrong = Vec::new();
    for (filter, args, answer) in &cases {
        let mut argv = vec![
            "CountReads".to_string(),
            "--input".to_string(),
            bam.to_string_lossy().to_string(),
        ];
        argv.extend(args.iter().cloned());
        let outcome = gatk_cli::run(&argv);
        let port = if outcome.status == 0 {
            // `Tool returned:` and then the count.
            outcome
                .stdout
                .trim()
                .lines()
                .last()
                .unwrap_or("")
                .trim()
                .to_string()
        } else {
            format!("ERROR exit {}: {}", outcome.status, outcome.stderr.trim())
        };
        let matches = if NOT_PORTED.contains(&filter.as_str()) {
            outcome.status == 3
        } else if let Some(error) = answer.strip_prefix("ERROR ") {
            let (class, message) = error.split_once(": ").expect("a class and a message");
            // A user exception prints as `A USER ERROR has occurred`, not by its class.
            let user = class == "org.broadinstitute.hellbender.exceptions.UserException";
            outcome.status != 0
                && (outcome.stderr.contains(class)
                    || user && outcome.stderr.contains("A USER ERROR"))
                && outcome.stderr.contains(message)
        } else {
            port == *answer
        };
        if !matches {
            wrong.push(format!("{}: GATK {answer}, port {port}", args.join(" ")));
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {} cases:\n{}",
        wrong.len(),
        cases.len(),
        wrong.join("\n")
    );
}

#[test]
fn every_tool_that_takes_read_filters_parses_every_filters_arguments() {
    let text = golden();
    let cases = cases(&text);
    let mut checked = 0;
    let mut wrong = Vec::new();
    for tool in text.lines().filter_map(|line| line.strip_prefix("tool\t")) {
        if gatk_cli::runner(tool).is_none() || !gatk_cli::parseable(tool) {
            continue;
        }
        checked += 1;
        for (filter, args, _) in &cases {
            // Only the filter's own arguments are asked about: the tool's required ones are
            // missing, and that refusal names them, not these.
            let Some(failure) = gatk_cli::parse_failure(tool, args) else {
                continue;
            };
            // As the parser names an argument, quoted or as the option given, so `'sample'` and
            // `--sample is not a recognized option` but not `'sample-name'`.
            let named = std::iter::once(filter.to_string())
                .chain(
                    args.iter()
                        .filter_map(|arg| arg.strip_prefix("--"))
                        .flat_map(|name| [format!("'{name}'"), format!("--{name} ")]),
                )
                .find(|name| failure.contains(name.as_str()));
            if let Some(name) = named {
                wrong.push(format!("{tool} {}: {failure} ({name})", args.join(" ")));
            }
        }
    }
    assert!(checked > 50, "only {checked} tools checked");
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

/// The inverted cases GATK does not count: a filter that reads the header, inverted, never gets
/// one. `ReadFilterNegate` does not override `setHeader`, so `fromList`'s `f.setHeader(samHeader)`
/// reaches the wrapper and not the filter, and the oracle exits 3 with a `NullPointerException`
/// at the first read that consults it ("Cannot invoke ... because \"header\" is null"). The port
/// hands every filter the header and counts, and its filters cannot throw mid-traversal: an open
/// divergence, measured and left to a decision, not asserted here.
const INVERTED_WITHOUT_A_HEADER: &[&str] = &[
    "AlignmentAgreesWithHeaderReadFilter",
    "IntervalOverlapReadFilter --keep-intervals chr1:1-1000",
    "LibraryReadFilter --library lib1",
    "PlatformReadFilter --platform-filter-name ILLUMINA",
    "PlatformUnitReadFilter --black-listed-lanes unit-rg1",
    "ReadGroupBlackListReadFilter --read-group-black-list RG:rg1",
    "ReadGroupHasFlowOrderReadFilter",
    "SampleReadFilter --sample sample1",
    "WellformedFlowBasedReadFilter",
];

/// `--inverted-read-filter` takes the filter's own arguments as `--read-filter` does.
///
/// `GATKReadFilterPluginDescriptor.isDependentArgumentAllowed` asks
/// `getAllUserEnabledReadFilterNames()`, which is `--read-filter`'s names and then
/// `--inverted-read-filter`'s. The port asked `--read-filter` alone and refused
/// `--inverted-read-filter ReadStrandFilter --keep-reverse-strand-only true` with "only valid
/// when the argument ReadStrandFilter is specified", where 4.7.0.0 runs it.
///
/// The answer comes from the golden itself: `ReadFilterNegate` is `!test`, and no record of the
/// corpus throws, so with a filter inverted CountReads counts what the tool's own default filter
/// keeps (the golden's `AllowAllReadsReadFilter` case) less what the same case kept. All sixty
/// cases were also run inverted on the 4.7.0.0 oracle (`gatk-rs-oracle-arm64:4.7.0.0`) and count
/// exactly that.
///
/// Except the cases of [`INVERTED_WITHOUT_A_HEADER`], where the oracle exits 3 instead.
#[test]
fn every_inverted_filter_counts_what_its_case_drops() {
    let text = golden();
    let bam = corpus_bam(&text, "gatk-cli-read-filter-arguments-inverted");
    let cases = cases(&text);
    let total: u64 = cases
        .iter()
        .find(|(filter, ..)| filter == "AllowAllReadsReadFilter")
        .and_then(|(.., answer)| answer.parse().ok())
        .expect("the count every read the tool's defaults keep");
    // Inverting one of the tool's defaults is refused ("exist as tool default filters and were
    // inverted"), which `filter-resolution` measures.
    let defaults = gatk_tools::plugin_ownership::default_filters("CountReads").unwrap_or(&[]);
    let mut checked = 0;
    let mut wrong = Vec::new();
    for (filter, args, answer) in &cases {
        let Ok(kept) = answer.parse::<u64>() else {
            continue;
        };
        if NOT_PORTED.contains(&filter.as_str())
            || defaults.contains(&filter.as_str())
            || INVERTED_WITHOUT_A_HEADER.contains(&args[1..].join(" ").as_str())
        {
            continue;
        }
        assert_eq!(args[0], "--read-filter", "{filter}");
        let mut argv = vec![
            "CountReads".to_string(),
            "--input".to_string(),
            bam.to_string_lossy().to_string(),
            "--inverted-read-filter".to_string(),
        ];
        argv.extend(args[1..].iter().cloned());
        let port = count_reads(&argv);
        let gatk = (total - kept).to_string();
        if port != gatk {
            wrong.push(format!("{}: GATK {gatk}, port {port}", argv[3..].join(" ")));
        }
        checked += 1;
    }
    assert!(checked >= 60, "only {checked} cases checked");
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

/// A filter named only by `--inverted-read-filter` is selected, so its arguments' defaults reach
/// `getCommandLine()` and the `@PG` `CL` of every BAM written. Measured on the 4.7.0.0 oracle
/// (`gatk-rs-oracle-arm64:4.7.0.0`, the `@PG` of PrintReads' output): the line ends with
/// `--ambig-filter-frac 0.05`, which the port left off.
#[test]
fn an_inverted_filters_defaults_reach_the_command_line() {
    let args: Vec<String> = [
        "--input",
        "/work/fixtures/reads.bam",
        "--output",
        "/work/out/out.bam",
        "--inverted-read-filter",
        "AmbiguousBaseReadFilter",
    ]
    .iter()
    .map(|arg| arg.to_string())
    .collect();
    let parser = gatk_cli::parse_for("PrintReads", &args).expect("GATK parses it");
    assert_eq!(
        gatk_cli::command_line::expanded("PrintReads", &parser),
        "PrintReads --output /work/out/out.bam --input /work/fixtures/reads.bam \
         --inverted-read-filter AmbiguousBaseReadFilter --interval-set-rule UNION \
         --interval-padding 0 --interval-exclusion-padding 0 --interval-merging-rule ALL \
         --read-validation-stringency SILENT --seconds-between-progress-updates 10.0 \
         --disable-sequence-dictionary-validation false --create-output-bam-index true \
         --create-output-bam-md5 false --output-cram-version 3.1 \
         --create-output-variant-index true --create-output-variant-md5 false \
         --max-variants-per-shard 0 --lenient false --add-output-sam-program-record true \
         --add-output-vcf-command-line true --cloud-prefetch-buffer 40 \
         --cloud-index-prefetch-buffer -1 --disable-bam-index-caching false \
         --sites-only-vcf-output false --help false --version false --showHidden false \
         --verbosity INFO --QUIET false --use-jdk-deflater false --use-jdk-inflater false \
         --gcs-max-retries 20 --gcs-project-for-requester-pays  \
         --disable-tool-default-read-filters false --ambig-filter-frac 0.05"
    );
}
