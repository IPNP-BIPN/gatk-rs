//! What GATK 4.7.0.0 does with the reads and arguments no golden of the callers holds, each rule
//! measured against the tool itself.
//!
//! The reads and the reference are those of `HcBamoutDump`'s golden. The runs draw nothing from the
//! process's generator that is compared here, so the tests can share a process.

use gatk_corpus as corpus;

struct Inputs {
    dir: std::path::PathBuf,
    reference: String,
    sam: String,
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

/// The golden's reference on disk, in a directory of the test's own, and its reads as SAM text.
fn inputs(test: &str) -> Inputs {
    let text = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/hc_bamout.txt.gz"),
    );
    let section = |name: &str| {
        unescape(
            text.lines()
                .find_map(|line| line.strip_prefix(name))
                .unwrap_or_else(|| panic!("the golden carries {name}")),
        )
    };
    let dir = std::env::temp_dir().join(format!("gatk-cli-region-callers-{test}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let (mut fasta, mut fai, mut dict) =
        (String::new(), String::new(), "@HD\tVN:1.6\n".to_string());
    for name in ["chr1", "chr2"] {
        let bases = section(&format!("fasta\te2e:{name}="));
        fasta.push_str(&format!(">{name}\n"));
        let (offset, length) = (fasta.len(), bases.len());
        fasta.push_str(&format!("{bases}\n"));
        fai.push_str(&format!(
            "{name}\t{length}\t{offset}\t{length}\t{}\n",
            length + 1
        ));
        dict.push_str(&format!("@SQ\tSN:{name}\tLN:{length}\n"));
    }
    std::fs::write(dir.join("ref.fasta"), fasta).expect("the reference");
    std::fs::write(dir.join("ref.fasta.fai"), fai).expect("the index");
    std::fs::write(dir.join("ref.dict"), dict).expect("the dictionary");
    Inputs {
        reference: dir.join("ref.fasta").to_string_lossy().into_owned(),
        sam: section("sam\te2e="),
        dir,
    }
}

impl Inputs {
    fn path(&self, name: &str) -> String {
        self.dir.join(name).to_string_lossy().into_owned()
    }

    /// `sam` as `{name}.bam`, with its index or without.
    fn bam(&self, name: &str, sam: &str, indexed: bool) -> String {
        let (header, records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
        let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
            .expect("a writer")
            .with_index();
        for record in &records {
            writer.write(record).expect("a record");
        }
        let (bam, bai) = writer.finish_with_index().expect("the BAM");
        std::fs::write(self.path(&format!("{name}.bam")), bam).expect("the BAM file");
        if indexed {
            std::fs::write(self.path(&format!("{name}.bai")), bai).expect("the index file");
        }
        self.path(&format!("{name}.bam"))
    }

    /// `tool` over `bam`, without the downsampling's draws, into `{output}.vcf`.
    fn run(&self, tool: &str, bam: &str, output: &str, extra: &[&str]) -> gatk_cli::Outcome {
        let vcf = self.path(&format!("{output}.vcf"));
        let mut args = vec![tool, "-I", bam, "-R", &self.reference, "-O", &vcf];
        args.extend(["--max-reads-per-alignment-start", "0"]);
        args.extend(extra);
        gatk_cli::run(&args.into_iter().map(String::from).collect::<Vec<_>>())
    }

    /// The records of `{output}.vcf`.
    fn records(&self, output: &str) -> Vec<String> {
        std::fs::read_to_string(self.path(&format!("{output}.vcf")))
            .expect("the output")
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(str::to_string)
            .collect()
    }
}

/// `tagReadsBySupportedAllele` appends to the `XA` a read brings, and tags that very read: two
/// different reads share each name and flag word in HaplotypeCaller's second input. Mutect2 groups
/// its evidence by name, so its reads keep theirs.
#[test]
fn the_supported_alleles_follow_a_reads_own_tag() {
    let inputs = inputs("own-tag");
    let shared = |name: &str| match name.strip_prefix('r').map(str::parse::<usize>) {
        Some(Ok(number)) => format!("q{}", number / 2),
        _ => name.to_string(),
    };
    let own = |name_of: &dyn Fn(&str) -> String| -> String {
        let lines = inputs.sam.lines().map(|line| match line.split_once('\t') {
            Some((name, rest)) if !name.starts_with('@') => {
                format!("{}\t{rest}\tXA:Z:own\n", name_of(name))
            }
            _ => format!("{line}\n"),
        });
        lines.collect()
    };
    let plain = inputs.bam("plain", &inputs.sam, true);
    // Each read's name, place, bases and `XA`, the first input's as the second's must be.
    let tags = |bam: &str, expected: bool| {
        let bytes = std::fs::read(bam).expect("the bamout");
        let raw = gatk_engine::bgzf::decompress_all(&bytes).expect("a BGZF file");
        let mut reader = htsjdk_bam::reader::BamReader::new(&raw).expect("a BAM");
        let records: Vec<_> = reader.by_ref().map(|r| r.expect("a record")).collect();
        let sam = htsjdk_bam::sam_file::write_sam(&reader.header.text, &records).unwrap();
        let mut rows: Vec<[String; 4]> = Vec::new();
        for line in sam.lines().filter(|line| line.starts_with(['q', 'r'])) {
            let fields: Vec<&str> = line.split('\t').collect();
            let tag = fields.iter().find_map(|field| field.strip_prefix("XA:Z:"));
            let tag = match (expected, tag) {
                (true, Some(tag)) => format!("own, {tag}"),
                (true, None) => "own".to_string(),
                (false, tag) => tag.unwrap_or_default().to_string(),
            };
            rows.push([shared(fields[0]), fields[3].into(), fields[9].into(), tag]);
        }
        rows.sort();
        rows
    };
    for (tool, sam) in [
        ("HaplotypeCaller", own(&shared)),
        ("Mutect2", own(&|name| name.to_string())),
    ] {
        let own = inputs.bam(&format!("own-{tool}"), &sam, true);
        let [first, second] = [("plain", &plain), ("own", &own)].map(|(name, bam)| {
            let bamout = inputs.path(&format!("{name}-{tool}-out.bam"));
            let extra = ["--bam-output", &bamout, "--use-jdk-deflater"];
            let outcome = inputs.run(tool, bam, &format!("{name}-{tool}"), &extra);
            assert_eq!(outcome.status, 0, "{tool}: {}", outcome.stderr);
            bamout
        });
        let expected = tags(&first, true);
        assert!(expected.iter().any(|row| row[3].starts_with("own, chr")));
        assert_eq!(tags(&second, false), expected, "{tool}");
    }
}

/// `AssemblyRegionWalker` bounds its reads to each shard with or without `-L`, so an input with no
/// index is refused; the Spark walker's intervals are then the contigs, which Disq queries.
#[test]
fn reads_without_an_index_are_refused_with_no_intervals() {
    let inputs = inputs("no-index");
    let bam = inputs.bam("bare", &inputs.sam, false);
    let indexed = inputs.bam("indexed", &inputs.sam, true);
    let refusal = "Traversal by intervals was requested but some input files are not indexed.";
    let spark = "Intervals set but no index file found for file:";
    for (tool, extra, status, message) in [
        ("HaplotypeCaller", vec![], 2, refusal),
        ("HaplotypeCaller", vec!["-I", &indexed], 2, refusal),
        ("Mutect2", vec![], 2, refusal),
        ("RampedHaplotypeCaller", vec![], 2, refusal),
        ("HaplotypeCallerSpark", vec![], 3, spark),
    ] {
        let outcome = inputs.run(tool, &bam, "refused", &extra);
        assert_eq!(outcome.status, status, "{tool}: {}", outcome.stderr);
        assert!(outcome.stderr.contains(message), "{}", outcome.stderr);
    }
}

/// `AssemblyRegionWalkerSpark` finds its regions without tracking the pileups, so
/// HaplotypeCallerSpark's detection has none to read.
#[test]
fn the_spark_caller_detects_nothing_in_pileups() {
    let inputs = inputs("spark-pileup");
    let bam = inputs.bam("input", &inputs.sam, true);
    // An assembler that finds nothing: only the pileups can make a call.
    let blind = ["--min-pruning", "1000"];
    let calls = |tool: &str, detect: bool| {
        let mut extra = blind.to_vec();
        extra.extend(detect.then_some("--pileup-detection"));
        let outcome = inputs.run(tool, &bam, "calls", &extra);
        assert_eq!(outcome.status, 0, "{tool}: {}", outcome.stderr);
        inputs.records("calls").len()
    };
    assert_eq!(calls("HaplotypeCaller", false), 0);
    assert_ne!(calls("HaplotypeCaller", true), 0);
    assert_eq!(calls("HaplotypeCallerSpark", true), 0);
}

/// A call that fails while the VCF is written: `SparkHadoopWriter` logs the exception itself before
/// the executor names the task. The flow order is asked for of a sample without a read in the region.
#[test]
fn the_spark_writer_names_a_failed_calls_own_exception() {
    let inputs = inputs("spark-writer");
    let sam = (inputs.sam).replacen("@RG", "@RG\tID:none\tSM:a_sample_without_reads\n@RG", 1);
    let bam = inputs.bam("input", &sam, true);
    let extra = ["--likelihood-calculation-engine", "FlowBased"];
    let outcome = inputs.run("HaplotypeCallerSpark", &bam, "refused", &extra);
    assert_eq!(outcome.status, 3, "{}", outcome.stderr);
    let expected =
        "org.broadinstitute.hellbender.exceptions.GATKException: Unable to perform flow \
                    based operations without the flow order";
    assert!(outcome.stderr.contains(expected), "{}", outcome.stderr);
}
