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

#[test]
fn every_filter_and_argument_counts_what_gatk_counts() {
    let text = golden();
    let dir = std::env::temp_dir().join("gatk-cli-read-filter-arguments");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let bam = dir.join("corpus.bam");
    let encoded = text
        .lines()
        .find_map(|line| line.strip_prefix("bam\t"))
        .expect("the corpus");
    std::fs::write(&bam, corpus::decode_base64(encoded)).expect("the corpus BAM");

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
