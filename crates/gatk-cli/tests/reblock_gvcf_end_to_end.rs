//! Conformance for `ReblockGVCF` against GATK 4.6.2.0, every run of the dump replayed through the
//! command line and compared as the records the reference wrote.
//!
//! Golden from `tools/readfilter-conformance/ReblockGVCFDump.java`, which writes one GVCF (three
//! adjacent blocks, a confident variant, a weak one between two blocks, and a GQ0 block) and runs
//! the tool eleven times. The golden keeps each output from its `#CHROM` line on, and the one
//! refusal as its root cause.
//!
//! # What this suite is for
//!
//!  * **adjacent blocks in one band merging at the lowest quality**;
//!  * **the band edges deciding which blocks merge**;
//!  * **`--drop-low-quals` and `--rgq-threshold` touching different records**;
//!  * **a demoted variant becoming a GQ0 block that merges with its neighbours' band**;
//!  * **`--floor-blocks` writing the bound and dropping MIN_DP and PL**;
//!  * **and the two annotation arguments not being symmetric.**

use gatk_corpus as corpus;

/// `ReblockGVCFDump.CONTIG_LENGTH`.
const CONTIG_LENGTH: usize = 199_980;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/reblock_gvcf.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn section(text: &str, kind: &str, name: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {kind}/{name}")),
    )
}

fn scratch() -> std::path::PathBuf {
    let dir = std::env::temp_dir().join("gatk-cli-reblock-gvcf");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// `writeReference`: `ACGT` repeated in lines of sixty, with its index and dictionary.
fn write_reference(dir: &std::path::Path) -> String {
    let mut fasta = String::from(">chr1\n");
    for _ in 0..CONTIG_LENGTH / 60 {
        fasta.push_str(&"ACGT".repeat(15));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(
        dir.join("reference.fasta.fai"),
        format!("chr1\t{CONTIG_LENGTH}\t6\t60\t61\n"),
    )
    .expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{CONTIG_LENGTH}\n"),
    )
    .expect("the dictionary");
    dir.join("reference.fasta").to_string_lossy().to_string()
}

#[test]
fn every_run_matches_the_golden() {
    let text = golden();
    let dir = scratch();
    let reference = write_reference(&dir);
    let input = dir.join("input.g.vcf");
    std::fs::write(&input, section(&text, "vcf", "input")).expect("the input");
    let bands: Vec<&str> = ["10", "20", "30", "40", "50", "60"]
        .iter()
        .flat_map(|band| ["--gvcf-gq-bands", band])
        .collect();
    let runs: Vec<(&str, Vec<&str>)> = vec![
        ("default", vec![]),
        ("one-band", vec!["--gvcf-gq-bands", "60"]),
        ("many-bands", bands),
        ("rgq-threshold", vec!["--rgq-threshold", "10"]),
        ("drop-low-quals", vec!["--drop-low-quals", "true"]),
        (
            "drop-and-threshold",
            vec!["--drop-low-quals", "true", "--rgq-threshold", "10"],
        ),
        ("keep-all-alts", vec!["--keep-all-alts", "true"]),
        ("floor-blocks", vec!["--floor-blocks", "true"]),
        ("keep-annotation", vec!["--annotations-to-keep", "EXTRA"]),
        (
            "remove-annotation",
            vec!["--format-annotations-to-remove", "SPARE"],
        ),
        ("keep-format-key", vec!["--annotations-to-keep", "SPARE"]),
    ];
    for (case, extra) in runs {
        let output = dir.join(format!("out-{case}.g.vcf"));
        let mut args: Vec<String> = [
            "ReblockGVCF",
            "-V",
            &input.to_string_lossy(),
            "-O",
            &output.to_string_lossy(),
            "-R",
            &reference,
        ]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        if case == "keep-format-key" {
            let row = text
                .lines()
                .find_map(|line| line.strip_prefix("error\tkeep-format-key\t"))
                .expect("the golden carries the refusal");
            let (_, message) = row.split_once(':').expect("a class and a message");
            assert_ne!(outcome.status, 0, "{case}");
            assert!(
                outcome.stderr.contains(message),
                "{case}: {}",
                outcome.stderr
            );
            continue;
        }
        assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
        let written = std::fs::read_to_string(&output).expect("the output");
        let body: String = written
            .lines()
            .filter(|line| !line.starts_with("##") && !line.is_empty())
            .map(|line| format!("{line}\n"))
            .collect();
        assert_eq!(body, section(&text, "out", case), "{case}");
    }
}

/// A GVCF long enough to be reblocked in pieces gives what one walker makes of all of it, which is
/// what the run that splits its output still does. Deletions run into the records after them, some
/// blocks run past a variant, and a contig starts with blocks `--drop-low-quals` drops. A record
/// that is refused late, pieces before it written, leaves the output and the error of one walker.
#[test]
fn a_long_gvcf_is_reblocked_in_pieces_as_in_one() {
    let dir = std::env::temp_dir().join("gatk-cli-reblock-gvcf-pieces");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let bases = format!("{}\n", "ACGT".repeat(15)).repeat(CONTIG_LENGTH / 60);
    let second = 6 + bases.len() + 6;
    let name = |name: &str| dir.join(name).to_string_lossy().to_string();
    let write = |file: &str, text: String| std::fs::write(name(file), text).expect("a fixture");
    write("r.fasta", format!(">chr1\n{bases}>chr2\n{bases}"));
    write(
        "r.fasta.fai",
        format!("chr1\t{CONTIG_LENGTH}\t6\t60\t61\nchr2\t{CONTIG_LENGTH}\t{second}\t60\t61\n"),
    );
    write(
        "r.dict",
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{CONTIG_LENGTH}\n@SQ\tSN:chr2\tLN:{CONTIG_LENGTH}\n"
        ),
    );
    let mut text = format!(
        "##fileformat=VCFv4.2\n\
         ##ALT=<ID=NON_REF,Description=\"Any\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"d\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"d\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"d\">\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"d\">\n\
         ##contig=<ID=chr1,length={CONTIG_LENGTH}>\n\
         ##contig=<ID=chr2,length={CONTIG_LENGTH}>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"
    );
    let reference = "ACGT".repeat(CONTIG_LENGTH / 4);
    let mut records = 0;
    for contig in ["chr1", "chr2"] {
        let mut start = 1;
        while start + 100 < CONTIG_LENGTH {
            records += 1;
            let at = &reference[start - 1..];
            let variant = |length: usize, alternate: &str, quality: usize| {
                format!(
                    "{contig}\t{start}\t.\t{}\t{alternate},<NON_REF>\t{quality}.60\t.\tDP=30\t\
                     GT:AD:DP:GQ:PL\t0/1:14,16,0:30:{}:{quality},0,400,550,450,900\n",
                    &at[..length],
                    quality.min(99)
                )
            };
            let other = if at.starts_with('A') { "C" } else { "A" };
            if records % 31 == 0 {
                text += &match records % 5 {
                    // A deletion the next records are in, and one that is not worth keeping.
                    0 => variant(12, &at[..1], 700),
                    1 => variant(8, &at[..1], 3),
                    2 => variant(1, other, 5),
                    _ => variant(1, other, 300 + records % 400),
                };
                start += 1;
            } else {
                let quality = match (contig, start) {
                    ("chr2", 0..20_000) => 0,
                    _ => (records * 7) % 100,
                };
                let end = start + records % 13;
                text += &format!(
                    "{contig}\t{start}\t.\t{}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t\
                     0/0:{}:{quality}:{}:0,{quality},{}\n",
                    &at[..1],
                    20 + records % 17,
                    18 + records % 17,
                    quality * 12
                );
                // Some of them overlap what follows.
                start = if records % 17 == 0 { end } else { end + 1 };
            }
        }
    }
    assert!(records > 20_000);
    let refused = {
        let at = text.len() - text.len() / 10;
        let line = at + text[at..].find('\n').expect("a line's end") + 1;
        let kept = text[line..].replacen("<NON_REF>", "<DEL>", 1);
        format!("{}{kept}", &text[..line])
    };
    write("in.g.vcf", text);
    write("refused.g.vcf", refused);
    let body = |text: String| -> Vec<String> {
        let lines = text.lines().filter(|line| !line.starts_with("##"));
        lines.map(str::to_string).collect()
    };
    for (case, extra) in [
        ("plain", &[][..]),
        (
            "bands",
            &["-GQB", "20", "-GQB", "30", "-GQB", "40", "--floor-blocks"],
        ),
        (
            "drop",
            &["--drop-low-quals", "--rgq-threshold-to-no-call", "10"],
        ),
        ("refused", &[][..]),
    ] {
        let input = if case == "refused" {
            "refused.g.vcf"
        } else {
            "in.g.vcf"
        };
        let run = |output: &str, more: &[&str]| {
            let (input, reference, output) = (name(input), name("r.fasta"), name(output));
            let mut args = vec!["ReblockGVCF", "-V", &input, "-R", &reference, "-O", &output];
            args.extend(extra.iter().chain(more));
            let args: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
            let outcome = gatk_cli::run(&args);
            let failed = outcome.status != 0;
            assert_eq!(failed, case == "refused", "{case}: {}", outcome.stderr);
            let error = outcome
                .stderr
                .lines()
                .find(|line| line.contains("Exception thrown at"));
            error.map(str::to_string)
        };
        let error = run(&format!("{case}.vcf"), &[]);
        let one = run(
            &format!("{case}.one"),
            &["--max-variants-per-shard", "1000000"],
        );
        assert_eq!(error, one, "{case}");
        assert_eq!(error.is_some(), case == "refused", "{case}");
        let pieces = std::fs::read_to_string(name(&format!("{case}.vcf"))).expect("the output");
        let whole = (std::fs::read_dir(&dir).expect("the directory").flatten())
            .map(|entry| entry.path())
            .find(|path| {
                let file = path.file_name().unwrap_or_default().to_string_lossy();
                file.starts_with(case) && file.ends_with("shard_00000.vcf.gz")
            })
            .expect("the only shard");
        let mut one = String::new();
        let mut inflated =
            flate2::read::MultiGzDecoder::new(std::fs::File::open(whole).expect("the shard"));
        std::io::Read::read_to_string(&mut inflated, &mut one).expect("the shard");
        let (pieces, one) = (body(pieces), body(one));
        assert!(pieces.len() > 1_000, "{case}: {} lines", pieces.len());
        let differs = pieces.iter().zip(&one).position(|(a, b)| a != b);
        assert_eq!(differs.map(|at| (&pieces[at], &one[at])), None, "{case}");
        assert_eq!(pieces.len(), one.len(), "{case}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
