//! Conformance for `getCommandLine()` against GATK 4.6.2.0, over command lines the dump parsed.
//!
//! Golden from `tools/argument-conformance/ExpandedCommandLineDump.java`. A BAM's `@PG` carries
//! this string in `CL` and a VCF's `##GATKCommandLine` carries it in `CommandLine`, so it is a
//! byte of the output for every tool that writes either.
//!
//! # What this suite is for
//!
//!  * **the two groups**: the arguments the user set, in the parser's declaration order, then
//!    those that were not set but have a non-null default, in that same order;
//!  * **the long form always**, so a short alias is expanded;
//!  * **`--name=value` not being a form the parser accepts at all**;
//!  * **a collection being one pair per element**;
//!  * **an argument set to its own default moving to the FIRST group**, which changes where it
//!    appears;
//!  * **a flag given with no value printing one**;
//!  * **a tag and its `key=value` attributes joining the name in the order typed**, with a
//!    `FeatureInput` printing `tag:absolutePath` and a plain `GATKPath` its path then `:tag,…`;
//!  * **a `FeatureInput` without a tag printing its absolute path alone**;
//!  * **a list file printed as typed**, not as the values it stands for;
//!  * **and a default of `null` being omitted where an EMPTY default is printed with a trailing
//!    space.**
//!
//! The golden is committed and re-derived by the `expanded-command-line` suite on every run;
//! the dump can still be overridden with an environment variable while a harness change is being
//! checked.

use gatk_cli::command_line::expanded;

/// The command lines the harness ran, in its own order.
const CASES: &[(&str, &str, &[&str])] = &[
    (
        "PrintReads",
        "input-and-output",
        &["-I", "/dev/null", "-O", "/dev/null"],
    ),
    (
        "PrintReads",
        "long-names",
        &["--input", "/dev/null", "--output", "/dev/null"],
    ),
    (
        "PrintReads",
        "equals-form",
        &["--input=/dev/null", "--output=/dev/null"],
    ),
    (
        "PrintReads",
        "two-inputs",
        &["-I", "/dev/null", "-I", "/dev/null", "-O", "/dev/null"],
    ),
    (
        "PrintReads",
        "default-set-explicitly",
        &[
            "-I",
            "/dev/null",
            "-O",
            "/dev/null",
            "--create-output-bam-index",
            "true",
        ],
    ),
    (
        "PrintReads",
        "flag-without-a-value",
        &[
            "-I",
            "/dev/null",
            "-O",
            "/dev/null",
            "--add-output-sam-program-record",
        ],
    ),
    (
        "PrintReads",
        "with-an-interval",
        &["-I", "/dev/null", "-O", "/dev/null", "-L", "chr1:1-100"],
    ),
    ("CountReads", "one-input", &["-I", "/dev/null"]),
    ("CountVariants", "one-variant", &["-V", "/dev/null"]),
    ("IndexFeatureFile", "one-input", &["-I", "/dev/null"]),
    (
        "CreateHadoopBamSplittingIndex",
        "one-input",
        &["-I", "/dev/null"],
    ),
    // A tag's attributes join the name in the order typed; two orders tell that from a hash.
    (
        "PrintReads",
        "tagged-input",
        &["-I:reads", "/dev/null", "-O", "/dev/null"],
    ),
    (
        "PrintReads",
        "tagged-input-with-attributes",
        &["-I:reads,zeta=1,alpha=2", "/dev/null", "-O", "/dev/null"],
    ),
    (
        "CountVariants",
        "tagged-variant-with-attributes",
        &["-V:calls,zeta=1,alpha=2", "/dev/null"],
    ),
    (
        "VariantRecalibrator",
        "tagged-resources",
        &[
            "-V",
            "/dev/null",
            "-O",
            "/dev/null",
            "--tranches-file",
            "/dev/null",
            "-an",
            "QD",
            "-mode",
            "SNP",
            "--resource:hapmap,known=false,training=true,truth=true,prior=15",
            "/dev/null",
            "--resource:omni,prior=12,truth=true,training=true,known=false",
            "/dev/null",
            "--resource:dbsnp",
            "/dev/null",
        ],
    ),
    (
        "VariantRecalibrator",
        "untagged-resource",
        &[
            "-V",
            "/dev/null",
            "-O",
            "/dev/null",
            "--tranches-file",
            "/dev/null",
            "-an",
            "QD",
            "-mode",
            "SNP",
            "--resource",
            "file:///dev/null",
        ],
    ),
    (
        "PrintReads",
        "a-list-file",
        &["-I", "tests/data/inputs.list", "-O", "/dev/null"],
    ),
];

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t")
        .replace("\\n", "\n")
        .replace("\\\\", "\\")
}

fn field(dump: &str, kind: &str, tool: &str, label: &str) -> Option<String> {
    let prefix = format!("{kind}\t{tool}\t{label}\t");
    dump.lines()
        .find(|line| line.starts_with(&prefix))
        .map(|line| unescape(&line[prefix.len()..]))
}

#[test]
fn every_command_line_expands_as_the_reference_expands_it() {
    // The golden was produced by the pinned container on real x86-64 and is re-derived on every
    // run; `EXPANDED_COMMAND_LINE_DUMP` still overrides it, which is how a harness change is
    // checked before CI sees it.
    let dump = match std::env::var("EXPANDED_COMMAND_LINE_DUMP") {
        Ok(path) => {
            std::fs::read_to_string(path).expect("the dump named by EXPANDED_COMMAND_LINE_DUMP")
        }
        Err(_) => gatk_corpus::read_golden(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/data/expanded_command_line.txt.gz"),
        ),
    };

    for (tool, label, argv) in CASES {
        let args: Vec<String> = argv.iter().map(|arg| (*arg).to_string()).collect();
        let parsed = gatk_cli::parse_for(tool, &args);
        match parsed {
            Ok(parser) => {
                let ours = expanded(tool, &parser);
                assert_eq!(
                    ours,
                    field(&dump, "line", tool, label)
                        .unwrap_or_else(|| panic!("{tool}/{label}: the golden refused")),
                    "{tool}/{label}"
                );
            }
            Err(message) => {
                let theirs = field(&dump, "error", tool, label).unwrap_or_else(|| {
                    panic!("{tool}/{label}: the port refused, the golden did not")
                });
                // The golden carries the exception class and this carries the message, so what is
                // compared is that the reference refused with THIS wording.
                assert!(
                    theirs.contains(&message),
                    "{tool}/{label}: {theirs} vs {message}"
                );
            }
        }
    }
}

/// GATK 4.7.0.0's own `CL` over a file of inputs: the file is named and not what it holds, a tagged
/// one by the key Barclay parsed it under.
#[test]
fn a_file_of_values_is_named_on_the_line() {
    let dir = std::env::temp_dir().join(format!("gatk-rs-values-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let list = dir.join("x.list").display().to_string();
    std::fs::write(&list, "/dev/null\n/dev/zero\n").unwrap();
    for (input, line) in [
        (vec!["-I", &list], format!("--input {list}")),
        (vec!["-I:reads", &list], format!("--input I:reads:{list}")),
        (
            vec!["-I", "/dev/null", "-I", &list],
            format!("--input /dev/null --input {list}"),
        ),
    ] {
        let arguments: Vec<String> = [&["-O", "o.bam"], &*input]
            .concat()
            .iter()
            .map(|argument| argument.to_string())
            .collect();
        let parser = gatk_cli::parse_for("PrintReads", &arguments).ok().unwrap();
        let start = format!("PrintReads --output o.bam {line} --interval-set-rule UNION ");
        let ours = expanded("PrintReads", &parser);
        assert!(ours.starts_with(&start), "{ours}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// GATK 4.7.0.0's own lines over arguments whose fields are sets.
#[test]
fn a_set_prints_its_values_once_and_in_its_own_order() {
    let line = |tool: &str, arguments: &str| {
        let arguments: Vec<String> = arguments.split(' ').map(str::to_string).collect();
        expanded(tool, &gatk_cli::parse_for(tool, &arguments).ok().unwrap())
    };
    let reads = line(
        "PrintReads",
        "-I i.bam -O o.bam -RF SampleReadFilter --sample s2 --sample s1 --sample gamma \
         --sample s2 --sample alpha",
    );
    let sets = " --sample alpha --sample s1 --sample gamma --sample s2 --interval-set-rule";
    assert!(reads.contains(sets), "{reads}");
    let variants = line(
        "SelectVariants",
        "-V i.vcf -O s.vcf --keep-ids rs2 --keep-ids rs1 --keep-ids rs10 --keep-ids zz \
         --keep-ids aa --exclude-ids x9 --exclude-ids x1 --sample-name NA --sample-name NA",
    );
    let sets = "--sample-name NA --keep-ids rs2 --keep-ids zz --keep-ids aa --keep-ids rs1 \
                --keep-ids rs10 --exclude-ids x9 --exclude-ids x1 ";
    assert!(variants.contains(sets), "{variants}");
}
