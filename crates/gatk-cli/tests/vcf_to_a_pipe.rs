//! A VCF written to a named pipe or to standard output arrives whole and once, whichever writer the
//! tool uses. Measured in GATK 4.7.0.0: every record reaches a pipe, then the index is refused (exit
//! 3), unless `--create-output-variant-index false`. Of any output GATK opens and empties what is
//! there, so a link stays a link and a file keeps its mode and its other names. A Spark tool's is
//! joined from its parts, and takes the name from what had it; a pipe too, whose reader gets nothing,
//! where the port writes into the pipe.
#![cfg(unix)]

use std::os::unix::fs::{symlink, FileTypeExt, MetadataExt, PermissionsExt};
use std::process::{Command, Output, Stdio};

const VCF: &str = "##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tC\t50\tPASS\t.
chr1\t200\t.\tA\tG\t50\tPASS\t.
";

const GVCF: &str = "##fileformat=VCFv4.2
##ALT=<ID=NON_REF,Description=\"any other allele\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"depths\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"likelihoods\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"depth\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1
chr1\t100\t.\tA\tC,<NON_REF>\t500\t.\tDP=30\tGT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:500,0,500,550,550,1000
chr1\t200\t.\tA\tG,<NON_REF>\t500\t.\tDP=30\tGT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:500,0,500,550,550,1000
";

#[test]
fn a_pipe_receives_the_file_once() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-vcf-pipe-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).display().to_string();
    let sequence = "A".repeat(1000);
    std::fs::write(path("ref.fasta"), format!(">chr1\n{sequence}\n")).expect("the reference");
    std::fs::write(path("ref.fasta.fai"), "chr1\t1000\t6\t1000\t1001\n").expect("its index");
    std::fs::write(path("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("its dict");
    std::fs::write(path("in.vcf"), VCF).expect("the input");
    let made = Command::new("mkfifo").arg(path("pipe.vcf")).status();
    assert!(made.expect("mkfifo").success());

    let records = |bytes: &[u8]| -> Vec<String> {
        let lines = String::from_utf8_lossy(bytes).into_owned();
        // `handleResult` prints what the tool returned after the file.
        let written = lines.lines().take_while(|line| *line != "Tool returned:");
        let records = written.filter(|line| !line.starts_with("##"));
        records.map(str::to_string).collect()
    };
    let expected = records(VCF.as_bytes());
    for tool in [
        "SelectVariants",
        "VariantFiltration",
        "LeftAlignAndTrimVariants",
    ] {
        let run = |output: &str, index: &str| {
            let mut command = Command::new(env!("CARGO_BIN_EXE_gatk-rs"));
            command.args([tool, "-V", &path("in.vcf"), "-R", &path("ref.fasta")]);
            command.args(["-O", output, "--create-output-variant-index", index]);
            command
        };
        for (index, status) in [("false", 0), ("true", 3)] {
            let (ran, read) = piped(run(&path("pipe.vcf"), index), &path("pipe.vcf"));
            let stderr = String::from_utf8_lossy(&ran.stderr);
            assert_eq!(ran.status.code(), Some(status), "{tool} {index}: {stderr}");
            assert_eq!(records(&read), expected, "{tool} {index}");
        }
        let ran = run("/dev/stdout", "false").output().expect("a run");
        assert_eq!(ran.status.code(), Some(0), "{tool}");
        assert_eq!(records(&ran.stdout), expected, "{tool} to stdout");
        let file = std::fs::File::create(path("redirected")).expect("a file");
        let ran = run("/dev/stdout", "false").stdout(file).status();
        assert_eq!(ran.expect("a run").code(), Some(0), "{tool} redirected");
        let redirected = std::fs::read(path("redirected")).expect("the output");
        assert_eq!(records(&redirected), expected, "{tool} redirected");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The tools that call or merge: the pipe holds what a file does, and a refused index does not start
/// the run again.
#[test]
fn a_gvcf_tool_writes_a_pipe_once() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-gvcf-pipe-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).display().to_string();
    let sequence = "A".repeat(1000);
    std::fs::write(path("ref.fasta"), format!(">chr1\n{sequence}\n")).expect("the reference");
    std::fs::write(path("ref.fasta.fai"), "chr1\t1000\t6\t1000\t1001\n").expect("its index");
    std::fs::write(path("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("its dict");
    std::fs::write(path("in.g.vcf"), GVCF).expect("the input");
    let made = Command::new("mkfifo").arg(path("pipe.vcf")).status();
    assert!(made.expect("mkfifo").success());
    let records = |bytes: &[u8]| -> Vec<String> {
        let lines = String::from_utf8_lossy(bytes).into_owned();
        let records = lines.lines().filter(|line| !line.starts_with("##"));
        records.map(str::to_string).collect()
    };
    let run = |tool: &str, output: &str, index: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_gatk-rs"));
        command.args([tool, "-V", &path("in.g.vcf"), "-R", &path("ref.fasta")]);
        command.args(["-O", output, "--create-output-variant-index", index]);
        command
    };
    for tool in ["GenotypeGVCFs", "CombineGVCFs", "ReblockGVCF"] {
        let ran = run(tool, &path("file.vcf"), "false").output();
        let ran = ran.expect("a run");
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(0), "{tool}: {stderr}");
        let expected = records(&std::fs::read(path("file.vcf")).expect("the output"));
        assert!(expected.len() > 1, "{tool} wrote no record");
        for (index, status) in [("false", 0), ("true", 3)] {
            let (ran, read) = piped(run(tool, &path("pipe.vcf"), index), &path("pipe.vcf"));
            let stderr = String::from_utf8_lossy(&ran.stderr);
            assert_eq!(ran.status.code(), Some(status), "{tool} {index}: {stderr}");
            assert_eq!(records(&read), expected, "{tool} {index}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A fresh directory with the reference, [`VCF`] and [`GVCF`], and the path of a name in it.
fn scratch(name: &str) -> impl Fn(&str) -> String {
    let dir = std::env::temp_dir().join(format!("gatk-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let sequence = "A".repeat(1000);
    for (name, text) in [
        ("ref.fasta", &format!(">chr1\n{sequence}\n")[..]),
        ("ref.fasta.fai", "chr1\t1000\t6\t1000\t1001\n"),
        ("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"),
        ("in.vcf", VCF),
        ("in.g.vcf", GVCF),
    ] {
        std::fs::write(dir.join(name), text).expect("an input");
    }
    move |name| dir.join(name).display().to_string()
}

/// A run that is stopped after a minute: one that waits on a pipe would never end.
fn gatk(args: &[&str]) -> Command {
    let mut command = Command::new("perl");
    command.args(["-e", "alarm shift; exec @ARGV", "60"]);
    command.arg(env!("CARGO_BIN_EXE_gatk-rs")).args(args);
    command
}

fn mkfifo(pipe: &str) {
    let made = Command::new("mkfifo").arg(pipe).status();
    assert!(made.expect("mkfifo").success());
}

/// The run of `command` and what a reader of the pipe it writes got, nothing if it never wrote.
fn piped(mut command: Command, pipe: &str) -> (Output, Vec<u8>) {
    let reader = Command::new("cat").arg(pipe).stdout(Stdio::piped()).spawn();
    let mut reader = reader.expect("a reader");
    let ran = command.output().expect("a run");
    for _ in 0..50 {
        if reader.try_wait().expect("a reader").is_some() {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    let _ = reader.kill();
    (ran, reader.wait_with_output().expect("read").stdout)
}

/// The lines that do not name the output they are in.
fn lines(bytes: &[u8]) -> Vec<String> {
    let text = String::from_utf8_lossy(bytes).into_owned();
    let kept = text
        .lines()
        .filter(|line| !line.starts_with("##") && !line.starts_with("@PG"));
    kept.map(str::to_string).collect()
}

/// One tool for each of the port's writers.
#[test]
fn an_output_stays_what_it_was() {
    let path = scratch("output-kinds");
    let sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:g\tSM:s\n\
               r\t0\tchr1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\tRG:Z:g\n";
    std::fs::write(path("in.sam"), sam).expect("the reads");
    let (vcf, reference, reads) = (path("in.vcf"), path("ref.fasta"), path("in.sam"));
    let index = "--create-output-variant-index";
    for (tool, input, more, extension) in [
        ("SelectVariants", ["-V", &vcf], vec![index, "false"], "vcf"),
        (
            "VariantFiltration",
            ["-V", &vcf],
            vec![index, "false"],
            "vcf",
        ),
        ("VariantsToTable", ["-V", &vcf], vec!["-F", "POS"], "txt"),
        ("PrintVariantsSpark", ["-V", &vcf], vec![], "vcf"),
        ("PrintReads", ["-I", &reads], vec![], "sam"),
        ("FastaReferenceMaker", ["-R", &reference], vec![], "fasta"),
        (
            "MakeSitesOnlyVcf",
            ["-I", &vcf],
            vec!["--CREATE_INDEX", "false"],
            "vcf",
        ),
        (
            "FilterVcf",
            ["-I", &vcf],
            vec!["--CREATE_INDEX", "false"],
            "vcf",
        ),
        ("VcfToIntervalList", ["-I", &vcf], vec![], "interval_list"),
    ] {
        let output = |name: &str| path(&format!("{tool}-{name}.{extension}"));
        let command = |output: &str| {
            let mut command = gatk(&[tool]);
            command.args(input).args(&more).args(["-O", output]);
            command
        };
        let run = |output: &str| {
            let ran = command(output).output().expect("a run");
            let stderr = String::from_utf8_lossy(&ran.stderr);
            assert_eq!(ran.status.code(), Some(0), "{tool} {output}: {stderr}");
        };
        let read = |name: &str| lines(&std::fs::read(output(name)).expect("an output"));
        run(&output("new"));
        let expected = read("new");
        assert!(!expected.is_empty(), "{tool} wrote nothing");
        let opened = !tool.ends_with("Spark");

        let old = "old\n".repeat(10_000);
        std::fs::write(output("target"), &old).expect("a target");
        symlink(output("target"), output("link")).expect("a link");
        run(&output("link"));
        let kind = std::fs::symlink_metadata(output("link")).expect("the link");
        assert_eq!(kind.is_symlink(), opened, "{tool} replaced the link");
        assert_eq!(read("link"), expected, "{tool} in a link's place");
        assert_eq!(read("target") == expected, opened, "{tool} through a link");

        std::fs::write(output("one"), &old).expect("a file");
        std::fs::hard_link(output("one"), output("other")).expect("its other name");
        run(&output("one"));
        assert_eq!(read("one"), expected, "{tool} over a name");
        assert_eq!(
            read("other") == expected,
            opened,
            "{tool} under the other name"
        );

        std::fs::write(output("shared"), &old).expect("a file");
        let shared = std::fs::Permissions::from_mode(0o660);
        std::fs::set_permissions(output("shared"), shared).expect("its mode");
        run(&output("shared"));
        let kept = std::fs::metadata(output("shared")).expect("the output");
        let new = std::fs::metadata(output("new")).expect("a new file");
        let mode = if opened { 0o660 } else { new.mode() & 0o777 };
        assert_eq!(kept.mode() & 0o777, mode, "{tool} over a file's mode");
        assert_eq!(read("shared"), expected, "{tool} over a file");

        let made = Command::new("mkfifo").arg(output("pipe")).status();
        assert!(made.expect("mkfifo").success());
        let (ran, got) = piped(command(&output("pipe")), &output("pipe"));
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(0), "{tool} to a pipe: {stderr}");
        let kind = std::fs::symlink_metadata(output("pipe")).expect("the pipe");
        assert!(kind.file_type().is_fifo(), "{tool} replaced the pipe");
        assert_eq!(lines(&got), expected, "{tool} through a pipe");
    }
    let _ = std::fs::remove_dir_all(path(""));
}

/// What GATK refuses once the output is written: the bytes that went to a pipe went once.
#[test]
fn a_run_that_fails_past_its_output_writes_it_once() {
    let path = scratch("output-once");
    let quality = "##INFO=<ID=QD,Number=1,Type=Float,Description=\"q\">\n##contig";
    let scored = VCF.replace("##contig", quality);
    let scored = scored.replace("PASS\t.", "PASS\tQD=5.0");
    let far = scored.replace("chr1\t100\t", "chr1\t700\t");
    let far = far.replace("chr1\t200\t", "chr1\t800\t");
    for (name, text) in [("in.vcf", scored), ("far.vcf", far)] {
        std::fs::write(path(name), text).expect("an input");
        let indexed = gatk(&["IndexFeatureFile", "-I", &path(name)]).output();
        assert_eq!(indexed.expect("an index").status.code(), Some(0));
    }
    let (vcf, far, summary) = (path("in.vcf"), path("far.vcf"), path("summary.tsv"));
    let tranches = [
        "FilterVariantTranches",
        "-V",
        &vcf,
        "--resource",
        &far,
        "--info-key",
        "QD",
        "--snp-tranche",
        "50",
        "--create-output-variant-index",
        "false",
        "-O",
        "/dev/stdout",
    ];
    // The index of what went to a pipe is refused after the records.
    let concordance = [
        "Concordance",
        "--truth",
        &vcf,
        "--evaluation",
        &vcf,
        "--summary",
        &summary,
        "-tpfp",
        "/dev/stdout",
    ];
    for (args, status, records) in [(&tranches[..], 2, 0), (&concordance[..], 3, 2)] {
        let ran = gatk(args).output().expect("a run");
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(status), "{}: {stderr}", args[0]);
        let written = lines(&ran.stdout);
        let headers = written.iter().filter(|line| line.starts_with("#CHROM"));
        assert_eq!(headers.count(), 1, "{}: {written:?}", args[0]);
        let found = written.iter().filter(|line| line.starts_with("chr1\t"));
        assert_eq!(found.count(), records, "{}: {written:?}", args[0]);
    }

    // The same standard output by a link, sent to a file: opened again, it goes on where it was on
    // macOS.
    symlink("/dev/stdout", path("link")).expect("a link");
    let sent = std::fs::File::create(path("sent")).expect("a file");
    let mut command = gatk(&tranches[..tranches.len() - 1]);
    let ran = command.arg(path("link")).stdout(sent).status();
    assert_eq!(ran.expect("a run").code(), Some(2));
    let written = lines(&std::fs::read(path("sent")).expect("the output"));
    assert_eq!(written.len(), 1, "{written:?}");
    let _ = std::fs::remove_dir_all(path(""));
}

/// An output whose name tells its writer nothing is refused before a byte is written; Picard takes
/// a pipe for a VCF whatever its name, and not a file.
#[test]
fn an_output_of_no_known_format_receives_nothing() {
    let path = scratch("output-format");
    let (reference, vcf, one) = (path("ref.fasta"), path("in.vcf"), path("in.g.vcf"));
    let indexed = gatk(&["IndexFeatureFile", "-I", &vcf]).output();
    assert_eq!(indexed.expect("an index").status.code(), Some(0));
    let fasta = [
        "FastaAlternateReferenceMaker",
        "-R",
        &reference,
        "-V",
        &vcf,
        "-O",
        "/dev/stdout",
    ];
    let ran = gatk(&fasta).output().expect("a run");
    let stderr = String::from_utf8_lossy(&ran.stderr);
    assert_eq!(ran.status.code(), Some(3), "{stderr}");
    assert!(ran.stdout.is_empty(), "a FASTA nobody named");

    let rename = |output: &str| {
        let mut command = gatk(&["RenameSampleInVcf", "-I", &one, "-O", output]);
        command.args(["--NEW_SAMPLE_NAME", "zz"]);
        command
    };
    std::fs::write(path("named"), "old").expect("a file");
    let ran = rename(&path("named")).output().expect("a run");
    let stderr = String::from_utf8_lossy(&ran.stderr);
    assert_eq!(ran.status.code(), Some(3), "{stderr}");
    let kept = std::fs::read(path("named")).expect("the file");
    assert_eq!(kept, b"old");
    let made = Command::new("mkfifo").arg(path("pipe")).status();
    assert!(made.expect("mkfifo").success());
    let (ran, got) = piped(rename(&path("pipe")), &path("pipe"));
    let stderr = String::from_utf8_lossy(&ran.stderr);
    assert_eq!(ran.status.code(), Some(0), "{stderr}");
    let got = lines(&got);
    assert_eq!(got.len(), 3, "{got:?}");
    assert!(got[0].ends_with("\tzz"), "{got:?}");
    let _ = std::fs::remove_dir_all(path(""));
}

/// The name alone says that a VCF is block compressed and which index goes beside it, as htsjdk has
/// it: what the file held before is not read, and a pipe has nothing to read.
#[test]
fn the_name_alone_says_which_index_an_output_takes() {
    let path = scratch("output-index");
    let (vcf, gvcf) = (path("in.vcf"), path("in.g.vcf"));
    let (reference, summary) = (path("ref.fasta"), path("summary.tsv"));
    let pipe = path("pipe.vcf.gz");
    mkfifo(&pipe);
    let text = |bytes: &[u8]| lines(&gatk_engine::bgzf::decompress_all(bytes).expect("blocks"));
    for (tool, args) in [
        ("SelectVariants", vec!["-V", &vcf, "-O"]),
        ("VariantFiltration", vec!["-V", &vcf, "-O"]),
        (
            "LeftAlignAndTrimVariants",
            vec!["-R", &reference, "-V", &vcf, "-O"],
        ),
        ("CombineGVCFs", vec!["-R", &reference, "-V", &gvcf, "-O"]),
        ("ReblockGVCF", vec!["-R", &reference, "-V", &gvcf, "-O"]),
        (
            "Concordance",
            vec![
                "--truth",
                &vcf,
                "--evaluation",
                &vcf,
                "--summary",
                &summary,
                "-tpfp",
            ],
        ),
    ] {
        let command = |output: &str| {
            let mut command = gatk(&[tool]);
            command.args(&args).arg(output);
            command
        };
        let mut expected = Vec::new();
        for (name, old) in [
            ("new", None),
            ("empty", Some("")),
            ("foreign", Some("old\n")),
        ] {
            let output = path(&format!("{tool}-{name}.vcf.gz"));
            if let Some(old) = old {
                std::fs::write(&output, old).expect("an old file");
            }
            let ran = command(&output).output().expect("a run");
            let stderr = String::from_utf8_lossy(&ran.stderr);
            assert_eq!(ran.status.code(), Some(0), "{tool} {name}: {stderr}");
            let written = text(&std::fs::read(&output).expect("the output"));
            if old.is_none() {
                expected = written;
                assert!(expected.len() > 1, "{tool} wrote no record");
            } else {
                assert_eq!(written, expected, "{tool} over the {name} file");
            }
            let index = std::fs::metadata(format!("{output}.tbi"));
            assert!(index.is_ok(), "{tool} {name}: no index");
        }
        let (ran, got) = piped(command(&pipe), &pipe);
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(3), "{tool} to a pipe: {stderr}");
        assert!(
            stderr.contains("Unable to close index for file://"),
            "{tool}: {stderr}"
        );
        assert_eq!(text(&got), expected, "{tool} to a pipe");
        let mut command = command(&pipe);
        command.args(["--create-output-variant-index", "false"]);
        let (ran, got) = piped(command, &pipe);
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(0), "{tool} without index: {stderr}");
        assert_eq!(text(&got), expected, "{tool} without index");
    }
    let _ = std::fs::remove_dir_all(path(""));
}

/// The run ends when the pipe's reader leaves, in Picard's words, and does not open the pipe again.
#[test]
fn a_reader_that_leaves_ends_the_run() {
    let path = scratch("reader-gone");
    let (vcf, pipe) = (path("in.vcf"), path("pipe.interval_list"));
    // More intervals than a pipe holds.
    let (head, _) = VCF.split_once("chr1\t100").expect("a record");
    let records = (1..20_000).map(|at| format!("chr1\t{}\t.\tA\tC\t50\tPASS\t.\n", at * 4));
    let head = head.replace("length=1000", "length=1000000");
    std::fs::write(&vcf, head + &records.collect::<String>()).expect("the input");
    mkfifo(&pipe);
    let reader = Command::new("head")
        .args(["-1", &pipe])
        .stdout(Stdio::piped())
        .spawn();
    let reader = reader.expect("a reader");
    let ran = gatk(&["VcfToIntervalList", "-I", &vcf, "-O", &pipe]).output();
    let ran = ran.expect("a run");
    let stderr = String::from_utf8_lossy(&ran.stderr);
    assert_eq!(ran.status.code(), Some(3), "{stderr}");
    let refusal = "picard.PicardException: Trouble writing IntervalList. Renamed <OUTPUT> to \
                   <OUTPUT>.incomplete to avoid misuse.";
    assert!(stderr.contains(refusal), "{stderr}");
    assert!(std::fs::symlink_metadata(format!("{pipe}.incomplete")).is_ok());
    let read = reader.wait_with_output().expect("its output").stdout;
    assert!(
        read.starts_with(b"@HD\t"),
        "{}",
        String::from_utf8_lossy(&read)
    );
    let _ = std::fs::remove_dir_all(path(""));
}

/// `IOUtils.assertFileIsReadable`: a feature input that is a pipe is refused and not read.
#[test]
fn a_pipe_is_no_feature_input() {
    let path = scratch("input-pipe");
    let (vcf, pipe, out) = (path("in.vcf"), path("pipe.vcf"), path("out"));
    let reference = path("ref.fasta");
    mkfifo(&pipe);
    // It waits for a reader, and none comes.
    let fed = pipe.clone();
    std::thread::spawn(move || std::fs::write(fed, VCF));
    let refusal = format!("Couldn't read file file://{pipe}. Error was: It isn't a regular file");
    for args in [
        &["VariantsToTable", "-V", &pipe, "-F", "POS", "-O", &out][..],
        &["CalculateGenotypePosteriors", "-V", &pipe, "-O", &out],
        &["VariantAnnotator", "-V", &pipe, "-O", &out],
        &["CountVariants", "-V", &pipe],
        &["ValidateVariants", "-V", &pipe],
        &[
            "LeftAlignAndTrimVariants",
            "-R",
            &reference,
            "-V",
            &pipe,
            "-O",
            &out,
        ],
        &["GenotypeGVCFs", "-R", &reference, "-V", &pipe, "-O", &out],
        &["VariantEval", "-R", &reference, "--eval", &pipe, "-O", &out],
        &[
            "Concordance",
            "--truth",
            &pipe,
            "--evaluation",
            &vcf,
            "--summary",
            &out,
        ],
        &[
            "EvaluateInfoFieldConcordance",
            "--truth",
            &vcf,
            "--evaluation",
            &pipe,
            "--truth-info-key",
            "DP",
            "--eval-info-key",
            "DP",
            "--summary",
            &out,
        ],
        &[
            "FastaAlternateReferenceMaker",
            "-R",
            &reference,
            "-V",
            &pipe,
            "-O",
            &out,
        ],
        &[
            "CalculateGenotypePosteriors",
            "-V",
            &vcf,
            "--supporting-callsets",
            &pipe,
            "-O",
            &out,
        ],
        &["VariantFiltration", "-V", &vcf, "--mask", &pipe, "-O", &out],
        &["VariantAnnotator", "-V", &vcf, "--dbsnp", &pipe, "-O", &out],
        &[
            "SelectVariants",
            "-V",
            &vcf,
            "--concordance",
            &pipe,
            "-O",
            &out,
        ],
    ] {
        let ran = gatk(args).output().expect("a run");
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(2), "{args:?}: {stderr}");
        assert!(stderr.contains(&refusal), "{args:?}: {stderr}");
    }
    let _ = std::fs::remove_dir_all(path(""));
}
