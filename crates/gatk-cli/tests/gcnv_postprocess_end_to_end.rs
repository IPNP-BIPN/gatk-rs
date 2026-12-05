//! `PostprocessGermlineCNVCalls` against the frozen reference.
//!
//! The dump comes from `tools/python-tools/gcnv_dump.sh`, which runs the gCNV trio in
//! `broadinstitute/gatk:4.7.0.0` under `gcnv_frozen_env.sh`, then the postprocessing of every
//! sample, and prints the shards' bytes (`input` rows) and every output's sha256 (`file` rows). Its
//! golden is frozen from a CI artefact; `GATK_RS_GCNV_DUMP` replays another dump.
//!
//! The port hands gcnvkernel GATK's own `segment_gcnv_calls.py`, as the reference does. Here a
//! `python` stands in for it and leaves the segments table the native port of that script,
//! `gatk_tools::gcnv_segments`, computes from the same shards, so the check is the CLI's Java (the
//! intervals VCF, the denoised table, the segments read back and composed) and the library
//! together. Then each sample again with a `--reference` the test writes, against the digests of
//! the reference's own run on the same shards and FASTA (`GOLDEN_REFERENCE`), and the two ways that
//! reference refuses. `PATH` is process-wide, so this file holds one test.

use sha2::{Digest, Sha256};
use std::path::Path;

/// Where the golden lands once a CI run has produced it.
const GOLDEN: &str = "../gatk-tools/tests/data/gcnv_frozen.txt.gz";

fn from_hex(text: &str) -> Vec<u8> {
    text.as_bytes()
        .chunks(2)
        .map(|pair| {
            let digit = |c: u8| (c as char).to_digit(16).expect("a hex digit") as u8;
            digit(pair[0]) * 16 + digit(pair[1])
        })
        .collect()
}

fn executable(path: &Path, script: &str) {
    use std::os::unix::fs::PermissionsExt;
    std::fs::write(path, script).expect("a script");
    std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o755)).expect("its mode");
}

/// `measure_postprocess.sh`'s command line for one sample, into `dir`, with `extra` after it.
fn postprocess(sample: usize, dir: &str, extra: &[&str]) -> gatk_cli::Outcome {
    let index = sample.to_string();
    let out = |name: &str| format!("{dir}/post.{name}");
    let argv: Vec<String> = [
        "PostprocessGermlineCNVCalls",
        "--model-shard-path",
        "gcnv/g-model",
        "--calls-shard-path",
        "gcnv/g-calls",
        "--contig-ploidy-calls",
        "ploidy/p-calls",
        "--sample-index",
        &index,
        "--allosomal-contig",
        "chrX",
        "--autosomal-ref-copy-number",
        "2",
        "--output-genotyped-intervals",
        &out("intervals.vcf"),
        "--output-genotyped-segments",
        &out("segments.vcf"),
        "--output-denoised-copy-ratios",
        &out("denoised.tsv"),
        "--create-output-variant-index",
        "false",
        "--add-output-vcf-command-line",
        "false",
    ]
    .iter()
    .chain(extra)
    .map(|s| (*s).to_string())
    .collect();
    std::fs::create_dir_all(dir).expect("a directory");
    gatk_cli::run(&argv)
}

/// A FASTA with its `.fai` and `.dict`, each base a function of its position: soft-masked and
/// IUPAC-coded in places, so the REF base shows both flattenings. The oracle's references were
/// written the same way, by the generator `GOLDEN_REFERENCE`'s header names.
fn write_reference(name: &str, contigs: &[(usize, &str, usize)]) {
    const ALPHABET: &[u8] = b"ACGTacgtRYn";
    let mut fasta = Vec::new();
    let mut fai = String::new();
    let mut dict = String::from("@HD\tVN:1.6\n");
    for &(index, contig, length) in contigs {
        fasta.extend_from_slice(format!(">{contig}\n").as_bytes());
        fai.push_str(&format!("{contig}\t{length}\t{}\t60\t61\n", fasta.len()));
        dict.push_str(&format!("@SQ\tSN:{contig}\tLN:{length}\n"));
        for p in 1..=length {
            fasta.push(ALPHABET[(p + p / 10000 + 3 * index) % ALPHABET.len()]);
            if p % 60 == 0 || p == length {
                fasta.push(b'\n');
            }
        }
    }
    std::fs::write(format!("{name}.fasta"), fasta).expect("a FASTA");
    std::fs::write(format!("{name}.fasta.fai"), fai).expect("its index");
    std::fs::write(format!("{name}.dict"), dict).expect("its dictionary");
}

fn sha256(path: &Path) -> (String, String) {
    let bytes = std::fs::read(path).expect("a written file");
    let digest = Sha256::digest(&bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    (bytes.len().to_string(), digest)
}

/// The segments VCF of each sample with `--reference`, digested from the reference's own run on
/// the frozen dump's shards.
const GOLDEN_REFERENCE: &str = "tests/data/gcnv_postprocess_reference.txt";

/// `--reference`: each segment's REF base read from it (`GermlineCNVSegmentVariantComposer`), and
/// the two refusals of `CachingIndexedFastaSequenceFile.getSubsequenceAt`, each leaving the
/// intervals VCF written and the segments VCF opened and empty.
fn with_reference(golden: &str) {
    const CONTIGS: [(usize, &str, usize); 3] = [
        (0, "chr1", 2000000),
        (1, "chr2", 1500000),
        (2, "chrX", 1200000),
    ];
    write_reference("ref", &CONTIGS);
    write_reference("ref_chr1", &CONTIGS[..1]);
    write_reference("ref_short", &[(0, "chr1", 50000)]);
    let mut wanted = 0;
    for line in golden.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let dir = fields[1].split('/').next().expect("a directory");
        let sample: usize = dir["post-ref-s".len()..].parse().expect("a sample");
        let ran = postprocess(sample, dir, &["--reference", "ref.fasta"]);
        assert_eq!(ran.status, 0, "{}", ran.stderr);
        assert_eq!(
            sha256(Path::new(fields[1])),
            (fields[2].to_string(), fields[3].to_string()),
            "{}",
            fields[1]
        );
        wanted += 1;
    }
    assert_eq!(wanted, 6, "one segments VCF for each of six samples");

    for (dir, fasta, status, message) in [
        (
            "refusal-chr1-s0",
            "ref_chr1.fasta",
            2,
            "A USER ERROR has occurred: Contig chr2 not present in the sequence dictionary [chr1]",
        ),
        (
            "refusal-short-s0",
            "ref_short.fasta",
            3,
            "htsjdk.samtools.SAMException: Query asks for data past end of contig. Query contig \
             chr1 start:81000 stop:81000 contigLength:50000",
        ),
    ] {
        let ran = postprocess(0, dir, &["--reference", fasta]);
        assert_eq!(ran.status, status, "{}", ran.stderr);
        assert!(ran.stderr.contains(message), "{}", ran.stderr);
        assert_eq!(
            sha256(&Path::new(dir).join("post.intervals.vcf")),
            sha256(Path::new("post-s0/post.intervals.vcf")),
        );
        let segments = std::fs::read(Path::new(dir).join("post.segments.vcf")).expect("opened");
        assert!(segments.is_empty(), "never flushed");
        assert!(!Path::new(dir).join("post.denoised.tsv").exists());
    }
}

/// `segment_gcnv_calls.py`'s table for one sample, from the native segmenter.
fn segments_table(sample: usize) -> String {
    use gatk_tools::gcnv_segments::{python_fixed2, read_sample_inputs, segments};
    let inputs = read_sample_inputs(
        &["gcnv/g-model".to_string()],
        &["gcnv/g-calls".to_string()],
        "ploidy/p-calls",
        sample,
    )
    .expect("the shards");
    let name = std::fs::read_to_string(format!("gcnv/g-calls/SAMPLE_{sample}/sample_name.txt"))
        .expect("a sample name");
    let mut text = gatk_tools::model_segments_tool::header(name.trim_end(), None);
    text.push_str(
        "CONTIG\tSTART\tEND\tNUM_POINTS\tCALL_COPY_NUMBER\tBASELINE_COPY_NUMBER\t\
         QUALITY_SOME_CALLED\tQUALITY_ALL_CALLED\tQUALITY_START\tQUALITY_END\n",
    );
    for s in segments(&inputs).expect("the segments") {
        let q: Vec<String> = s.qualities.iter().map(|&q| python_fixed2(q)).collect();
        text.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            s.contig,
            s.start,
            s.end,
            s.num_points,
            s.call,
            s.baseline,
            q.join("\t")
        ));
    }
    text
}

fn replay(dump: &str, golden_reference: &str, root: &Path, bin: &Path) {
    let mut wanted = Vec::new();
    for line in dump.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        match fields[0] {
            "input" => {
                let path = root.join(fields[1]);
                std::fs::create_dir_all(path.parent().expect("a parent")).expect("a directory");
                std::fs::write(path, from_hex(fields[2])).expect("a file");
            }
            "file" if fields[1].starts_with("post-s") => {
                wanted.push((
                    fields[1].to_string(),
                    fields[2].to_string(),
                    fields[3].to_string(),
                ));
            }
            _ => {}
        }
    }
    assert_eq!(wanted.len(), 18, "three files for each of six samples");
    let staged = root.join("staged");
    for sample in 0..6 {
        let dir = staged.join(format!("SAMPLE_{sample}"));
        std::fs::create_dir_all(&dir).expect("a directory");
        std::fs::write(dir.join("copy_number_segments.tsv"), segments_table(sample))
            .expect("a table");
    }
    // The import check passes; the script's run leaves the staged table where it was asked to.
    executable(
        &bin.join("python"),
        &format!(
            "#!/bin/sh\n[ \"$1\" = -c ] && exit 0\n\
             while [ $# -gt 0 ]; do case \"$1\" in --output_path) out=$2;; --sample_index) i=$2;; esac; shift; done\n\
             /bin/cp -R {}/SAMPLE_$i \"$out/\"\n",
            staged.display()
        ),
    );
    let mut failures = Vec::new();
    for sample in 0..6 {
        let ran = postprocess(sample, &format!("post-s{sample}"), &[]);
        assert_eq!(ran.status, 0, "{}", ran.stderr);
    }
    for (path, size, sha) in wanted {
        if sha256(&root.join(&path)) != (size, sha) {
            failures.push(path);
        }
    }
    assert!(failures.is_empty(), "differs: {failures:?}");
    with_reference(golden_reference);

    // The reference's own refusal where the environment lacks the package.
    executable(
        &bin.join("python"),
        "#!/bin/sh\ncase \"$2\" in *gcnvkernel*) exit 1;; esac\nexit 0\n",
    );
    let ran = postprocess(0, "post-s0", &[]);
    assert_ne!(ran.status, 0);
    let message = ran.stderr;
    assert!(
        message.contains("A required Python package (\"gcnvkernel\") could not be imported"),
        "{message}"
    );
}

#[test]
fn past_the_interpreter() {
    let scratch = std::env::temp_dir().join(format!("gcnv-postprocess-{}", std::process::id()));
    let bin = scratch.join("bin");
    let root = scratch.join("work");
    std::fs::create_dir_all(&bin).expect("a directory");
    std::fs::create_dir_all(&root).expect("a directory");
    executable(&bin.join("python"), "#!/bin/sh\nexit 0\n");
    let previous = std::env::current_dir().expect("a directory");
    let golden = previous.join(GOLDEN);
    let dump = std::env::var("GATK_RS_GCNV_DUMP")
        .ok()
        .map(std::path::PathBuf::from)
        .or_else(|| golden.exists().then_some(golden));
    let Some(path) = dump else {
        eprintln!("nothing to replay: the suite gcnv-frozen has no golden yet");
        return;
    };
    let bytes = std::fs::read(&path).expect("the dump");
    let text = if bytes.starts_with(&[0x1f, 0x8b]) {
        use std::io::Read;
        let mut text = String::new();
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut text)
            .expect("a gzip");
        text
    } else {
        String::from_utf8(bytes).expect("text")
    };
    let golden_reference =
        std::fs::read_to_string(GOLDEN_REFERENCE).expect("the reference's digests");
    std::env::set_current_dir(&root).expect("the scratch directory");
    // SAFETY: this file holds one test, so nothing else in the process reads the environment.
    unsafe { std::env::set_var("PATH", &bin) };
    replay(&text, &golden_reference, &root, &bin);
    std::env::set_current_dir(&previous).expect("the directory");
    let _ = std::fs::remove_dir_all(&scratch);
}
