//! JEXL expressions over records and genotypes, through SelectVariants and VariantFiltration, held
//! against what GATK 4.7.0.0 answers: which records are kept, which filters are given, and how the
//! run ends where an expression stops it. `tools/readfilter-conformance/JexlVariantsDump.java` says
//! what each kind of row is.

use rayon::prelude::*;
use std::path::Path;

/// The reference's answers that this port does not give, by the start of what it says instead.
const NOT_PORTED: [&str; 2] = [
    "member read .",
    // An address.
    "the text of a org.apache.commons.jexl2.introspection.UberspectImpl$IndexedContainer",
];

fn unescaped(text: &str) -> String {
    text.replace("\\n", "\n").replace("\\t", "\t")
}

fn records(text: &str) -> Vec<Vec<&str>> {
    (text.lines().filter(|line| !line.starts_with('#')))
        .map(|line| line.split('\t').collect())
        .collect()
}

fn filters(output: &str, genotypes: bool) -> String {
    let mut all = Vec::new();
    for fields in records(output) {
        if !genotypes {
            all.push(fields[6]);
            continue;
        }
        let place = fields[8].split(':').position(|key| key == "FT");
        for sample in &fields[9..] {
            all.push(
                place
                    .and_then(|at| sample.split(':').nth(at))
                    .unwrap_or("."),
            );
        }
    }
    all.join(" ")
}

/// A run in the words of the golden, or none where the port says that it lacks something.
/// What VariantEval's runs of the dump are stratified by.
const OF_AN_EVAL: [&str; 8] = [
    "vc.getSource() == 'Unknown'",
    "vc.getSource() == 'eval'",
    "vc.getSource() == 'foo'",
    "vc.getSource() == 'bar'",
    "vc.getSource() == null",
    "vc.getSource().endsWith('/in.vcf')",
    "vc.getSource().startsWith('/')",
    "vc.genotype.A.isHet()",
];

/// VariantEval's whole report, over the inputs `line` names.
fn report(output: &Path, line: &str) -> Result<String, String> {
    let beside = |name: &str| output.with_file_name(name).to_string_lossy().into_owned();
    let contents = [
        ("ref.fasta", format!(">chr20\n{}\n", "A".repeat(3000))),
        ("ref.fasta.fai", "chr20\t3000\t7\t3000\t3001\n".to_string()),
        (
            "ref.dict",
            "@HD\tVN:1.6\n@SQ\tSN:chr20\tLN:3000\n".to_string(),
        ),
    ];
    for (name, text) in contents {
        std::fs::write(beside(name), text).expect("an input");
    }
    std::fs::copy(beside("in.vcf"), beside("in2.vcf")).expect("a copy");
    let fixed = "--disable-sequence-dictionary-validation -no-ev -no-st -EV CountVariants \
                 -EV CompOverlap -ST JexlExpression -ST EvalFeatureInput";
    let mut arguments: Vec<String> = ["VariantEval", "-R", &beside("ref.fasta"), "-O"]
        .map(str::to_string)
        .into();
    arguments.push(output.to_string_lossy().into_owned());
    arguments.extend(fixed.split_whitespace().map(str::to_string));
    for word in line.split(' ') {
        arguments.push(match word.starts_with("in") {
            true => beside(word),
            false => word.to_string(),
        });
    }
    for (at, expression) in OF_AN_EVAL.iter().enumerate() {
        let name = format!("s{at}");
        arguments.extend(["--selectNames", &name, "--selectExps", expression].map(str::to_string));
    }
    let ended = gatk_cli::run(&arguments);
    match ended.status {
        0 => Ok(std::fs::read_to_string(output).expect("a report")),
        status if !ended.stderr.contains("PortLimitation") => {
            let first = ended.stderr.lines().next().unwrap_or_default();
            Ok(format!("E{status}:{first}"))
        }
        _ => Err(ended.stderr),
    }
}

fn answer(input: &str, output: &Path, kind: &str, label: &str) -> Result<String, String> {
    let (vcf, kind) = match kind.strip_prefix('b') {
        Some(kind) => ("in.bcf", kind),
        None => ("in.vcf", kind),
    };
    if kind == "v" {
        return report(output, label);
    }
    let line: Vec<&str> = match kind {
        "s" => vec!["SelectVariants", "--select", label],
        "t" => vec!["SelectVariants", "--select-genotype", label],
        "u" => vec!["SelectVariants", "--sample-name", "A", "--select", label],
        "f" => vec![
            "VariantFiltration",
            "--filter-name",
            "F",
            "--filter-expression",
            label,
        ],
        "g" => {
            let [name, expression] = ["--genotype-filter-name", "--genotype-filter-expression"];
            vec!["VariantFiltration", name, "F", expression, label]
        }
        _ => label.split(" | ").collect(),
    };
    let vcf = output.with_file_name(vcf);
    let (vcf, out) = (vcf.to_string_lossy(), output.to_string_lossy());
    let mut arguments: Vec<String> = line.iter().map(|word| word.to_string()).collect();
    arguments.extend(["-V", &vcf, "-O", &out].map(str::to_string));
    let ended = gatk_cli::run(&arguments);
    if ended.stderr.contains("PortLimitation") {
        return Err(ended.stderr);
    }
    if ended.status == 0 {
        let written = std::fs::read_to_string(output).expect("an output");
        if line[0] == "VariantFiltration" {
            return Ok(filters(&written, kind == "g"));
        }
        let kept = records(&written);
        let digit = |fields: Vec<&str>| match kept.iter().any(|one| one[1] == fields[1]) {
            true => '1',
            false => '0',
        };
        return Ok(records(input).into_iter().map(digit).collect());
    }
    let exception = |line: &&str| line.starts_with("java.") || line.contains(" USER ERROR has");
    let said = ended.stderr.lines().rfind(exception).unwrap_or_default();
    let said = said.replace(
        "A USER ERROR has occurred: ",
        "org.broadinstitute.hellbender.exceptions.UserException: ",
    );
    Ok(format!("E{}:{said}", ended.status))
}

#[test]
fn expressions_over_records_answer_as_the_reference_s_do() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/jexl_variants.txt.gz");
    let golden = gatk_corpus::read_golden(&data);
    let input = unescaped((golden.lines().find_map(|line| line.strip_prefix("input\t"))).unwrap());
    let bcf = (golden.lines().find_map(|line| line.strip_prefix("bcf\t")))
        .map(gatk_corpus::decode_base64)
        .unwrap_or_default();
    let rows: Vec<Vec<&str>> = (golden.lines())
        .filter(|line| {
            !["#", "input\t", "bcf\t"]
                .iter()
                .any(|one| line.starts_with(one))
        })
        .map(|line| line.splitn(3, '\t').collect())
        .collect();
    assert!(rows.len() > 1400, "{} rows", rows.len());

    let wrong: Vec<String> = (rows.par_iter())
        .filter_map(|row| {
            let [kind, label, expected] = row[..] else {
                panic!("{row:?}")
            };
            let dir = tempfile::tempdir().expect("a folder");
            std::fs::write(dir.path().join("in.vcf"), &input).expect("an input");
            std::fs::write(dir.path().join("in.bcf"), &bcf).expect("an input");
            // An exception's first line, with the exit code its class has.
            let expected = match expected.strip_prefix("E:") {
                Some(thrown) => {
                    let (class, message) = thrown.split_once(':').expect("a class");
                    let status = if class.ends_with("UserException") {
                        2
                    } else {
                        3
                    };
                    let message = unescaped(message.split("\\n").next().unwrap_or_default());
                    format!("E{status}:{class}: {message}")
                }
                None if kind == "v" => unescaped(expected),
                None => expected.to_string(),
            };
            match answer(&input, &dir.path().join("out.vcf"), kind, label) {
                Ok(ours) if ours == expected => None,
                Err(what) if NOT_PORTED.iter().any(|known| what.contains(known)) => None,
                ours => Some(format!(
                    "{kind} {label}\n  port {ours:?}\n  GATK {expected}"
                )),
            }
        })
        .collect();
    assert!(
        wrong.is_empty(),
        "{} differ:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
