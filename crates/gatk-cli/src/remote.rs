//! `gs://`, `s3://` and `http(s)://` paths on a `gatk` command line, which GATK reads and writes
//! through NIO (`BucketUtils`, `IOUtils.getPath`).
//!
//! The cloud arguments every `CommandLineProgram` and `GATKTool` carries are applied first, as
//! `BucketUtils.setGlobalNIODefaultOptions` applies them. Then:
//!
//! - a read walker's `--input` BAM stays a URL: the engine reads it by ranges through its `.bai`
//!   ([`gatk_engine::reads::open_path`]), so `-L` fetches only the blocks it covers;
//! - every other remote path is staged by [`htsjdk_nio::stage`]: an input is copied into
//!   `--tmp-dir` with its index files, an output is written there and uploaded with whatever
//!   the tool wrote beside it once the tool has succeeded.

use crate::Outcome;
use htsjdk_nio::stage::Role;

/// Tools whose `--input` BAM is read by ranges. Each one opens its input only through
/// `read_walker_startup` or `print_reads`, which read through [`gatk_engine::reads::open_path`];
/// any other tool has a remote input copied in first.
const RANGE_READ_TOOLS: &[&str] = &[
    "PrintReads",
    "CountReads",
    "CountBases",
    "FlagStat",
    "GetSampleName",
    "PrintReadsHeader",
    "CollectReadCounts",
    "CollectAllelicCounts",
    "GetPileupSummaries",
    "BaseRecalibrator",
    "Pileup",
];

/// The value after `--name` or `-short`, the last one given.
fn value<'a>(args: &'a [String], names: &[&str]) -> Option<&'a str> {
    args.windows(2)
        .rev()
        .find(|pair| names.contains(&pair[0].as_str()))
        .map(|pair| pair[1].as_str())
}

/// `--gcs-max-retries`, `--gcs-project-for-requester-pays`, `--cloud-prefetch-buffer` in MB.
fn settings(args: &[String]) -> htsjdk_nio::Settings {
    let defaults = htsjdk_nio::Settings::default();
    let number = |names: &[&str]| value(args, names).and_then(|text| text.parse::<i64>().ok());
    htsjdk_nio::Settings {
        max_retries: number(&["--gcs-max-retries", "-gcs-retries"])
            .map_or(defaults.max_retries, |retries| retries.max(0) as usize),
        requester_pays_project: value(args, &["--gcs-project-for-requester-pays"])
            .filter(|project| !project.is_empty())
            .map(str::to_string),
        prefetch_bytes: number(&["--cloud-prefetch-buffer", "-CPB"])
            .map_or(defaults.prefetch_bytes, |megabytes| {
                (megabytes.max(0) as usize) << 20
            }),
    }
}

/// Whether an argument names a file the tool writes.
fn is_output(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    name == "o" || name.contains("output") || name == "bamout" || name.ends_with("-out")
}

fn role(tool: &str, name: Option<&str>, url: &str) -> Role {
    match name {
        Some("I" | "input") if RANGE_READ_TOOLS.contains(&tool) && url.ends_with(".bam") => {
            Role::Remote
        }
        // A directory of data sources is not staged: Funcotator reads local ones only.
        Some("data-sources-path") => Role::Remote,
        // CreateSequenceDictionary's `--URI` is text written into `UR:`, never opened.
        Some("URI" | "UR") => Role::Remote,
        // The tool's own server, which it asks once its arguments are checked.
        Some("url") if tool == "HtsgetReader" => Role::Remote,
        // Checked for its scheme and never opened by the port.
        Some("input-gcs-path") if tool == "ParallelCopyGCSDirectoryIntoHDFSSpark" => Role::Remote,
        Some(name) if is_output(name) => Role::Output,
        _ => Role::Unknown,
    }
}

/// Local path, remote path, for each word staging changed: `NAME=gs://x` became `NAME=/tmp/.../x`,
/// so the part after what the two words share.
fn staged_paths(given: &[String], staged: &[String]) -> Vec<(String, String)> {
    given
        .iter()
        .zip(staged)
        .filter(|(given, staged)| given != staged)
        .map(|(given, staged)| {
            let shared = given
                .char_indices()
                .zip(staged.chars())
                .find(|((_, a), b)| a != b)
                .map_or(given.len(), |((index, _), _)| index);
            (staged[shared..].to_string(), given[shared..].to_string())
        })
        .collect()
}

/// `run`, with the command line's remote paths read, staged and written back.
pub fn run_staged(args: &[String], run: impl Fn(&[String]) -> Outcome) -> Outcome {
    if !args.iter().any(|arg| arg.contains("://")) {
        return run(args);
    }
    htsjdk_nio::configure(settings(args));
    let tool = args.first().map(String::as_str).unwrap_or("");
    let tmp = value(args, &["--tmp-dir"])
        .map(std::path::PathBuf::from)
        .unwrap_or_else(std::env::temp_dir);
    let staged = match htsjdk_nio::stage::stage(args, &tmp, |name, url| role(tool, name, url)) {
        Ok(staged) => staged,
        Err(error) => {
            return Outcome {
                stdout: String::new(),
                stderr: gatk_tools::main_entry::user_exception_report(&format!(
                    "Couldn't read file. Error was: {error}"
                )),
                status: gatk_tools::main_entry::exit_status(gatk_tools::main_entry::Failure::User),
            }
        }
    };
    crate::command_line::set_staged_paths(staged_paths(args, &staged.args));
    let outcome = run(&staged.args);
    let mut outcome = Outcome {
        stdout: staged.rewrite(&outcome.stdout),
        stderr: staged.rewrite(&outcome.stderr),
        status: outcome.status,
    };
    if let Err(error) = staged.finish(outcome.status == 0) {
        outcome.stderr.push_str(&format!(
            "gatk_rs::PortLimitation: the output could not be uploaded: {error}. This message is the port's own and not GATK's.\n"
        ));
        outcome.status = 3;
    }
    outcome
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(args: &[&str]) -> Vec<String> {
        args.iter().map(|arg| arg.to_string()).collect()
    }

    #[test]
    fn the_cloud_arguments_are_gatks() {
        let args = strings(&[
            "PrintReads",
            "--gcs-max-retries",
            "3",
            "--gcs-project-for-requester-pays",
            "billed",
            "-CPB",
            "0",
        ]);
        assert_eq!(
            settings(&args),
            htsjdk_nio::Settings {
                max_retries: 3,
                requester_pays_project: Some("billed".into()),
                prefetch_bytes: 0,
            }
        );
        assert_eq!(
            settings(&strings(&["PrintReads"])),
            htsjdk_nio::Settings::default()
        );
    }

    #[test]
    fn roles() {
        assert_eq!(role("PrintReads", Some("I"), "gs://b/x.bam"), Role::Remote);
        assert_eq!(
            role("PrintReads", Some("I"), "gs://b/x.cram"),
            Role::Unknown
        );
        assert_eq!(
            role("HaplotypeCaller", Some("I"), "gs://b/x.bam"),
            Role::Unknown
        );
        assert_eq!(role("PrintReads", Some("O"), "gs://b/y.bam"), Role::Output);
        assert_eq!(
            role("HtsgetReader", Some("url"), "https://host/"),
            Role::Remote
        );
        assert_eq!(
            role("HaplotypeCaller", Some("bam-output"), "gs://b/y.bam"),
            Role::Output
        );
        assert_eq!(
            role("CreateSequenceDictionary", Some("URI"), "http://h/x.fa"),
            Role::Remote
        );
        assert_eq!(
            role("SelectVariants", Some("V"), "gs://b/x.vcf.gz"),
            Role::Unknown
        );
    }

    /// A URL the tool itself asks for reaches it as given, with no request sent first: GATK's own
    /// checks of the command line answer before any server does. Port 9 answers nothing.
    #[test]
    fn a_url_the_tool_asks_for_is_not_staged() {
        for args in [
            ["HtsgetReader", "--url", "https://localhost:9/reads"],
            [
                "ParallelCopyGCSDirectoryIntoHDFSSpark",
                "--input-gcs-path",
                "gs://nowhere/in",
            ],
        ] {
            let args = strings(&args);
            let outcome = run_staged(&args, |seen| Outcome {
                stdout: seen.join(" "),
                stderr: String::new(),
                status: 0,
            });
            assert_eq!(outcome.stdout, args.join(" "), "{}", outcome.stderr);
        }
    }

    #[test]
    fn the_staged_paths_are_the_changed_words() {
        let given = strings(&["SelectVariants", "-V", "gs://b/x.vcf", "--y=s3://b/o.vcf"]);
        let staged = strings(&["SelectVariants", "-V", "/t/0/x.vcf", "--y=/t/1/o.vcf"]);
        assert_eq!(
            staged_paths(&given, &staged),
            vec![
                ("/t/0/x.vcf".to_string(), "gs://b/x.vcf".to_string()),
                ("/t/1/o.vcf".to_string(), "s3://b/o.vcf".to_string()),
            ]
        );
    }

    #[test]
    fn a_local_command_line_is_untouched() {
        let args = strings(&["PrintReads", "-I", "in.bam"]);
        let outcome = run_staged(&args, |seen| Outcome {
            stdout: seen.join(" "),
            stderr: String::new(),
            status: 0,
        });
        assert_eq!(outcome.stdout, "PrintReads -I in.bam");
    }
}
