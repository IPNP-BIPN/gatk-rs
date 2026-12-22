//! A VCF written to a named pipe or to standard output arrives whole and once, whichever writer the
//! tool uses. Measured in GATK 4.7.0.0: every record reaches a pipe, then the index is refused (exit
//! 3), unless `--create-output-variant-index false`.
#![cfg(unix)]

use std::process::{Command, Stdio};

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
            let mut reader = Command::new("cat");
            let reader = reader.arg(path("pipe.vcf")).stdout(Stdio::piped()).spawn();
            let ran = run(&path("pipe.vcf"), index).output().expect("a run");
            let read = reader.expect("a reader").wait_with_output().expect("read");
            let stderr = String::from_utf8_lossy(&ran.stderr);
            assert_eq!(ran.status.code(), Some(status), "{tool} {index}: {stderr}");
            assert_eq!(records(&read.stdout), expected, "{tool} {index}");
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
        command.output().expect("a run")
    };
    for tool in ["GenotypeGVCFs", "CombineGVCFs", "ReblockGVCF"] {
        let ran = run(tool, &path("file.vcf"), "false");
        let stderr = String::from_utf8_lossy(&ran.stderr);
        assert_eq!(ran.status.code(), Some(0), "{tool}: {stderr}");
        let expected = records(&std::fs::read(path("file.vcf")).expect("the output"));
        assert!(expected.len() > 1, "{tool} wrote no record");
        for (index, status) in [("false", 0), ("true", 3)] {
            let mut reader = Command::new("cat");
            let reader = reader.arg(path("pipe.vcf")).stdout(Stdio::piped()).spawn();
            let ran = run(tool, &path("pipe.vcf"), index);
            let read = reader.expect("a reader").wait_with_output().expect("read");
            let stderr = String::from_utf8_lossy(&ran.stderr);
            assert_eq!(ran.status.code(), Some(status), "{tool} {index}: {stderr}");
            assert_eq!(records(&read.stdout), expected, "{tool} {index}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
