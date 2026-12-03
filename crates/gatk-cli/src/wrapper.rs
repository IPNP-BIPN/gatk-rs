//! What the `gatk` launcher script does to the command line before `Main` sees it.
//!
//! GATK's `gatk` is a Python script that takes its own options out of the arguments and builds a
//! `java` command from them; `Main` never sees them. Pipelines pass them as a matter of course
//! (every Broad WDL says `gatk --java-options "-Xmx..."`), so this binary, which stands where the
//! script stands, takes the same options out the same way. None of them means anything without a
//! JVM or a Spark cluster, so each is dropped with one line on stderr saying so.
//!
//! Ported from `gatk/gatk`, the launcher script at the root of GATK 4.7.0.0 (`main`,
//! `getSplitArgs`, `getValueForArgument`).

/// The launcher's options that take a value, in the order the script removes them.
const WITH_VALUE: [&str; 4] = [
    "--debug-port",
    "--java-options",
    "--spark-runner",
    "--spark-submit-command",
];

/// What is left for `Main` once the launcher has taken its options out.
#[derive(Debug, PartialEq)]
pub struct Launch {
    /// The arguments `Main` gets.
    pub args: Vec<String>,
    /// One line per option taken out, for stderr.
    pub notes: Vec<String>,
    /// `--dry-run`: print the command and run nothing.
    pub dry_run: bool,
}

/// The script's `GATKLaunchException`, which it prints and exits 3 on.
pub const LAUNCH_EXCEPTION_EXIT_VALUE: i32 = 3;

/// `main(args)` up to `runGATK`, for the LOCAL runner, which is the only one a single process can be.
pub fn launch(mut args: Vec<String>) -> Result<Launch, String> {
    let mut notes = Vec::new();
    let note = |option: &str, why: &str| {
        format!("gatk-rs: {option} is an option of GATK's launcher script, ignored: {why}")
    };
    if args.len() == 1 && args[0] == "--list" {
        args[0] = "--help".to_string();
    }
    let dry_run = remove_flag(&mut args, "--dry-run");
    if dry_run {
        notes.push(note("--dry-run", "the command is printed and not run"));
    }
    let mut runner = None;
    for option in WITH_VALUE {
        if let Some(i) = args.iter().position(|arg| arg == option) {
            let value = args
                .get(i + 1)
                .cloned()
                .ok_or_else(|| format!("Argument: {option} requires a parameter"))?;
            args.drain(i..i + 2);
            notes.push(note(
                option,
                match option {
                    "--java-options" => "there is no JVM; memory is not capped",
                    "--debug-port" => "there is no JVM to attach a debugger to",
                    "--spark-runner" if value != "LOCAL" => {
                        "the tool runs in this process, as with LOCAL"
                    }
                    "--spark-runner" => "LOCAL is how every tool runs here",
                    _ => "there is no spark-submit here",
                },
            ));
            if option == "--spark-runner" {
                runner = Some(value);
            }
        }
    }
    if remove_flag(&mut args, "--debug-suspend") {
        notes.push(note("--debug-suspend", "there is no JVM to suspend"));
    }
    // getSplitArgs: what follows `--` is for Spark. With the LOCAL runner the script hands it to
    // the tool after everything else; with a cluster runner it went to spark-submit or dataproc,
    // apart from --spark-master, which the script moves onto the tool's command line.
    let Some(split) = args.iter().position(|arg| arg == "--") else {
        return Ok(Launch {
            args,
            notes,
            dry_run,
        });
    };
    let mut spark: Vec<String> = args.split_off(split).into_iter().skip(1).collect();
    if spark.iter().any(|arg| arg == "--") {
        return Err("Argument '--' must only be specified once".to_string());
    }
    if let Some(i) = spark.iter().position(|arg| arg == "--spark-master") {
        let value = spark
            .get(i + 1)
            .cloned()
            .ok_or("Argument: --spark-master requires a parameter")?;
        spark.drain(i..i + 2);
        args.extend(["--spark-master".to_string(), value]);
    }
    match runner.as_deref() {
        None | Some("LOCAL") => args.extend(spark),
        Some(_) if !spark.is_empty() => notes.push(format!(
            "gatk-rs: the arguments after -- are for the Spark cluster, ignored: {}",
            spark.join(" ")
        )),
        Some(_) => {}
    }
    Ok(Launch {
        args,
        notes,
        dry_run,
    })
}

fn remove_flag(args: &mut Vec<String>, flag: &str) -> bool {
    match args.iter().position(|arg| arg == flag) {
        Some(i) => {
            args.remove(i);
            true
        }
        None => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn strings(args: &[&str]) -> Vec<String> {
        args.iter().map(|arg| (*arg).to_string()).collect()
    }

    #[test]
    fn the_broad_wdl_command_line_reaches_main_without_the_java_options() {
        let launch = launch(strings(&[
            "--java-options",
            "-Xmx4g -XX:GCTimeLimit=50",
            "HaplotypeCaller",
            "-I",
            "in.bam",
        ]))
        .unwrap();
        assert_eq!(launch.args, strings(&["HaplotypeCaller", "-I", "in.bam"]));
        assert_eq!(launch.notes.len(), 1);
        assert!(launch.notes[0].contains("--java-options"));
        assert!(!launch.dry_run);
    }

    #[test]
    fn options_are_taken_from_anywhere_as_the_script_does() {
        let launch = launch(strings(&[
            "CountReads",
            "-I",
            "x.bam",
            "--debug-suspend",
            "--dry-run",
            "--java-options",
            "-Xmx1g",
        ]))
        .unwrap();
        assert_eq!(launch.args, strings(&["CountReads", "-I", "x.bam"]));
        assert_eq!(launch.notes.len(), 3);
        assert!(launch.dry_run);
    }

    #[test]
    fn local_spark_arguments_go_to_the_tool_and_cluster_ones_do_not() {
        let local = launch(strings(&[
            "CountReadsSpark",
            "-I",
            "x.bam",
            "--",
            "--spark-runner",
            "LOCAL",
            "--spark-master",
            "local[2]",
        ]))
        .unwrap();
        assert_eq!(
            local.args,
            strings(&[
                "CountReadsSpark",
                "-I",
                "x.bam",
                "--spark-master",
                "local[2]"
            ])
        );
        let cluster = launch(strings(&[
            "CountReadsSpark",
            "--spark-runner",
            "SPARK",
            "--",
            "--spark-master",
            "spark://h:7077",
            "--num-executors",
            "5",
        ]))
        .unwrap();
        assert_eq!(
            cluster.args,
            strings(&["CountReadsSpark", "--spark-master", "spark://h:7077"])
        );
        assert_eq!(cluster.notes.len(), 2);
    }

    #[test]
    fn the_script_s_own_errors() {
        assert_eq!(
            launch(strings(&["CountReads", "--java-options"])).unwrap_err(),
            "Argument: --java-options requires a parameter"
        );
        assert!(launch(strings(&["A", "--", "b", "--", "c"])).is_err());
        assert_eq!(
            launch(strings(&["--list"])).unwrap().args,
            strings(&["--help"])
        );
    }

    #[test]
    fn a_plain_command_line_is_untouched() {
        let args = strings(&["CountReads", "-I", "x.bam"]);
        let launch = launch(args.clone()).unwrap();
        assert_eq!((launch.args, launch.notes.len()), (args, 0));
    }
}
