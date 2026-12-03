//! The reference's two refusals of a FASTA, against `gatk-rs-oracle-arm64:4.7.0.0` on the same
//! files: a byte that is neither a base nor an IUPAC code, and a `.dict` that disagrees with the
//! `.fai`.
//!
//! # What this suite is for
//!
//!  * **a bad byte refuses the run exactly when GATK's window cache converts it**, a thousand
//!    bases behind the query that missed and a million ahead, for three tools of two query shapes
//!    (a reference walker's locus at a time, ValidateVariants' REF span, ShiftFasta's whole
//!    contig) and three read walkers (Pileup, LeftAlignIndels, ReadAnonymizer), with
//!    `Bad input: ...'<signed byte>'` at status two;
//!  * **the files the walker's `closeTool` leaves** are the oracle's;
//!  * **htsjdk's three dictionary refusals**, wrapped in `CouldNotReadInputFile` with the FASTA's
//!    absolute path, from the engine's reader and from the dictionary a tool reads on its own, and
//!    unwrapped for a Spark tool, whose reader is htsjdk's own.
//!
//! The FASTAs are built here with the generator the oracle's were (`mkref.py`: the LCG of
//! `gatk-engine`'s reference tests, one seed per contig), so the bases the passing runs write are
//! the oracle's bytes.

use std::path::{Path, PathBuf};

fn contig(length: usize, seed: u64, bad: &[(usize, u8)]) -> Vec<u8> {
    let mut state = seed;
    let mut bases: Vec<u8> = (0..length)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGTacgt"[(state >> 33) as usize % 8]
        })
        .collect();
    for &(position, byte) in bad {
        bases[position - 1] = byte;
    }
    bases
}

fn write_reference(
    dir: &Path,
    name: &str,
    contigs: &[(&str, Vec<u8>)],
    dictionary: &[(&str, usize)],
) -> PathBuf {
    let (mut text, mut fai) = (Vec::new(), String::new());
    for (contig, bases) in contigs {
        text.extend_from_slice(format!(">{contig}\n").as_bytes());
        fai += &format!("{contig}\t{}\t{}\t60\t61\n", bases.len(), text.len());
        for line in bases.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    let fasta = dir.join(format!("{name}.fasta"));
    std::fs::write(&fasta, text).expect("the FASTA");
    std::fs::write(dir.join(format!("{name}.fasta.fai")), fai).expect("the index");
    let sequences: String = dictionary
        .iter()
        .map(|(contig, length)| format!("@SQ\tSN:{contig}\tLN:{length}\n"))
        .collect();
    std::fs::write(
        dir.join(format!("{name}.dict")),
        format!("@HD\tVN:1.6\n{sequences}"),
    )
    .expect("the dictionary");
    fasta
}

fn run(args: &[&str]) -> gatk_cli::Outcome {
    gatk_cli::run(&args.iter().map(|arg| arg.to_string()).collect::<Vec<_>>())
}

fn user_error(outcome: &gatk_cli::Outcome) -> Option<&str> {
    outcome
        .stderr
        .lines()
        .find_map(|line| line.strip_prefix("A USER ERROR has occurred: "))
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|_| panic!("{} was left", path.display()))
}

const BAD: &str =
    "Bad input: We encountered a non-standard non-IUPAC base in the provided input sequence: ";

#[test]
fn a_bad_byte_refuses_the_run_whose_window_holds_it() {
    let dir = std::env::temp_dir().join("gatk-cli-reference-window-bases");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let contigs = [
        ("c1", contig(1_200_000, 1, &[(1_100_000, b'x')])),
        ("c2", contig(5_000, 2, &[(100, b'.')])),
        ("c3", contig(2_000, 3, &[(1_500, 0xE9)])),
    ];
    let lengths: Vec<(&str, usize)> = contigs.iter().map(|(c, b)| (*c, b.len())).collect();
    let fasta = write_reference(&dir, "bad", &contigs, &lengths);
    let fasta = fasta.to_str().expect("a UTF-8 path");

    // (row, `-L`s, the oracle's refusal): `None` ran to the end at status zero.
    let rows: [(&str, &[&str], Option<&str>); 9] = [
        ("cb_c1a", &["c1:1-1000"], None),
        ("cb_c1b", &["c1:98999-99010"], None),
        ("cb_c1c", &["c1:99000-99010"], Some("'88'")),
        ("cb_c1d", &["c1:1050000-1050010"], Some("'88'")),
        ("cb_hit", &["c1:1-10", "c1:1001001-1001001"], None),
        ("cb_miss", &["c1:1-10", "c1:1001002-1001002"], Some("'88'")),
        ("cb_c2a", &["c2:1100-1110"], Some("'46'")),
        ("cb_c2b", &["c2:1101-1110"], None),
        ("cb_c3", &["c3:1-10"], Some("'-23'")),
    ];
    for (row, intervals, refusal) in rows {
        let mut args = vec!["CountBasesInReference", "-R", fasta];
        for interval in intervals {
            args.extend(["-L", interval]);
        }
        let outcome = run(&args);
        let expected = refusal.map(|byte| format!("{BAD}{byte}"));
        assert_eq!(user_error(&outcome).map(str::to_string), expected, "{row}");
        assert_eq!(
            outcome.status,
            if refusal.is_some() { 2 } else { 0 },
            "{row}"
        );
    }

    // The walker's writer is opened before the traversal and closed after the refusal.
    for (row, interval, fasta_text, fai, dict) in [
        ("fm_bad", "c1:99000-99010", "", "", "@HD\tVN:1.6\n"),
        (
            "fm_ok",
            "c1:98999-99010",
            ">1 c1:98999-99010\nGCTTCGTTGTTC\n",
            "1\t12\t18\t60\t61\n",
            "@HD\tVN:1.6\n@SQ\tSN:1\tLN:12\tM5:88aa52e50997e1bd4dee47c02adbea87\n",
        ),
    ] {
        let output = dir.join(format!("{row}.fasta"));
        let outcome = run(&[
            "FastaReferenceMaker",
            "-R",
            fasta,
            "-L",
            interval,
            "-O",
            output.to_str().expect("a UTF-8 path"),
        ]);
        let refused = row == "fm_bad";
        assert_eq!(
            outcome.status,
            if refused { 2 } else { 0 },
            "{row}: {}",
            outcome.stderr
        );
        assert_eq!(
            user_error(&outcome).map(str::to_string),
            refused.then(|| format!("{BAD}'88'")),
            "{row}"
        );
        assert_eq!(read(&output), fasta_text, "{row}");
        assert_eq!(read(&dir.join(format!("{row}.fasta.fai"))), fai, "{row}");
        assert_eq!(read(&dir.join(format!("{row}.dict"))), dict, "{row}");
    }

    // ShiftFasta reads each contig whole, which is a query longer than the cache: c1 holds 'x'.
    let shifted = dir.join("shifted.fasta");
    let chain = dir.join("back.chain");
    let outcome = run(&[
        "ShiftFasta",
        "-R",
        fasta,
        "-O",
        shifted.to_str().expect("a UTF-8 path"),
        "--shift-back-output",
        chain.to_str().expect("a UTF-8 path"),
    ]);
    assert_eq!(outcome.status, 2, "{}", outcome.stderr);
    assert_eq!(user_error(&outcome), Some(format!("{BAD}'88'").as_str()));
    assert_eq!(read(&shifted), "");
    assert_eq!(read(&dir.join("shifted.fasta.fai")), "");
    assert_eq!(read(&dir.join("shifted.dict")), "@HD\tVN:1.6\n");
    assert_eq!(read(&chain), "");

    // ValidateVariants reads the REF span of each record: c1:98999 does not reach 'x'.
    let header: String = lengths
        .iter()
        .map(|(contig, length)| format!("##contig=<ID={contig},length={length}>\n"))
        .collect();
    for (row, position, refused) in [("vv_ok", 98_999, false), ("vv_bad", 99_000, true)] {
        let reference = contigs[0].1[position - 1].to_ascii_uppercase();
        let alternate = if reference == b'A' { 'C' } else { 'A' };
        let vcf = dir.join(format!("{row}.vcf"));
        std::fs::write(
            &vcf,
            format!(
                "##fileformat=VCFv4.2\n{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 c1\t{position}\t.\t{}\t{alternate}\t.\t.\t.\n",
                reference as char
            ),
        )
        .expect("the VCF");
        let outcome = run(&[
            "ValidateVariants",
            "-R",
            fasta,
            "-V",
            vcf.to_str().expect("a UTF-8 path"),
        ]);
        assert_eq!(
            outcome.status,
            if refused { 2 } else { 0 },
            "{row}: {}",
            outcome.stderr
        );
        assert_eq!(
            user_error(&outcome).map(str::to_string),
            refused.then(|| format!("{BAD}'88'")),
            "{row}"
        );
    }

    // Read walkers ask for the window of each read; one read at c1:99000 with a deletion.
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for (contig, length) in &lengths {
        sam += &format!("@SQ\tSN:{contig}\tLN:{length}\n");
    }
    let window = &contigs[0].1[98_999..99_019].to_ascii_uppercase();
    let deleted = [&window[..10], &window[11..]].concat();
    sam += &format!(
        "@RG\tID:rg\tSM:s\nr1\t0\tc1\t99000\t60\t10M1D9M\t*\t0\t0\t{}\t{}\tRG:Z:rg\n",
        String::from_utf8(deleted).expect("bases"),
        "I".repeat(19)
    );
    let reads = dir.join("reads_bad.sam");
    std::fs::write(&reads, sam).expect("the reads");
    let reads = reads.to_str().expect("a UTF-8 path");
    for tool in ["Pileup", "LeftAlignIndels", "ReadAnonymizer"] {
        let output = dir.join(format!("{tool}.out"));
        let output = output.to_str().expect("a UTF-8 path");
        let outcome = run(&[tool, "-R", fasta, "-I", reads, "-O", output]);
        assert_eq!(outcome.status, 2, "{tool}: {}", outcome.stderr);
        assert_eq!(
            user_error(&outcome),
            Some(format!("{BAD}'88'").as_str()),
            "{tool}"
        );
    }
    // `closeTool` closes the pileup's stream: an empty file.
    assert_eq!(read(&dir.join("Pileup.out")), "");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_dictionary_that_disagrees_with_the_index_refuses_the_reference() {
    let dir = std::env::temp_dir().join("gatk-cli-reference-window-dict");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let contigs = [("a", contig(3_000, 4, &[])), ("b", contig(2_000, 5, &[]))];
    for (name, dictionary, message) in [
        (
            "dictx",
            vec![("a", 3000), ("b", 2000), ("z", 10)],
            "Sequence dictionary and index contain different numbers of contigs".to_string(),
        ),
        (
            "dictn",
            vec![("b", 2000), ("a", 3000)],
            format!(
                "Mismatch between sequence dictionary fasta index for {}, sequence 'b' != 'a'.",
                dir.join("dictn.fasta").display()
            ),
        ),
        (
            "dictl",
            vec![("a", 3000), ("b", 2001)],
            "Index length does not match dictionary length for contig: b".to_string(),
        ),
    ] {
        let fasta = write_reference(&dir, name, &contigs, &dictionary);
        let fasta = fasta.to_str().expect("a UTF-8 path");
        let expected = format!("Couldn't read file file://{fasta}. Error was: {message}");
        // The engine's reader, then a tool that only reads the dictionary.
        let shards = dir.join(format!("{name}-shards"));
        for args in [
            vec!["CountBasesInReference", "-R", fasta],
            vec![
                "SplitIntervals",
                "-R",
                fasta,
                "-O",
                shards.to_str().expect("a UTF-8 path"),
                "--scatter-count",
                "2",
            ],
        ] {
            let outcome = run(&args);
            assert_eq!(outcome.status, 2, "{name} {}: {}", args[0], outcome.stderr);
            assert_eq!(
                user_error(&outcome),
                Some(expected.as_str()),
                "{name} {}",
                args[0]
            );
        }
    }

    // A Spark tool opens the FASTA through `ReferenceSequenceFileFactory`, and nothing wraps the
    // `SAMException`: status three, the class printed.
    let fasta = dir.join("dictx.fasta");
    let fasta = fasta.to_str().expect("a UTF-8 path");
    let reads = dir.join("reads_a.sam");
    std::fs::write(
        &reads,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:3000\n@SQ\tSN:b\tLN:2000\n@RG\tID:rg\tSM:s\n\
         r1\t0\ta\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg\n",
    )
    .expect("the reads");
    let reads = reads.to_str().expect("a UTF-8 path");
    let kmers = dir.join("kmers.txt");
    let pileup = dir.join("pileup.txt");
    for args in [
        vec!["CountReadsSpark", "-R", fasta, "-I", reads],
        vec![
            "PileupSpark",
            "-R",
            fasta,
            "-I",
            reads,
            "-O",
            pileup.to_str().expect("UTF-8"),
        ],
        vec![
            "FindBadGenomicKmersSpark",
            "-R",
            fasta,
            "-O",
            kmers.to_str().expect("UTF-8"),
        ],
    ] {
        let outcome = run(&args);
        assert_eq!(outcome.status, 3, "{}: {}", args[0], outcome.stderr);
        assert!(
            outcome.stderr.lines().any(|line| line
                == "htsjdk.samtools.SAMException: Sequence dictionary and index contain \
                    different numbers of contigs"),
            "{}: {}",
            args[0],
            outcome.stderr
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
