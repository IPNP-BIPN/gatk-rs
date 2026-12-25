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

/// The callers read the reference by pieces of 2^18 bases: the golden's first contig at the start of
/// a contig, and at the end of another across two pieces.
#[test]
fn a_contigs_ends_and_the_pieces_of_the_reference_change_no_call() {
    const PIECE: usize = 1 << 18;
    let inputs = inputs("pieces");
    let fasta = std::fs::read_to_string(inputs.path("ref.fasta")).unwrap();
    let bases = fasta.lines().nth(1).unwrap();
    let mut state = 1u32;
    let filler: String = std::iter::repeat_with(|| {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        char::from(b"ACGT"[(state >> 30) as usize])
    })
    .take(PIECE - bases.len() / 2)
    .collect();
    // Of the golden's contig, the part that each contig holds and how far it moves: a call 50 bases
    // off the start and one 50 bases off the end, and a deletion a few bases after the border.
    let contigs = [
        (
            "first",
            format!("{}{filler}", &bases[250..]),
            250..1500,
            -250,
        ),
        (
            "last",
            format!("{filler}{}", &bases[..1280]),
            0..1280,
            filler.len() as i64,
        ),
    ];
    let (mut fasta, mut fai, mut dict) = (String::new(), String::new(), String::new());
    let mut reads = String::new();
    for (name, bases, held, shift) in &contigs {
        fasta += &format!(">{name}\n");
        let length = bases.len();
        fai += &format!(
            "{name}\t{length}\t{}\t{length}\t{}\n",
            fasta.len(),
            length + 1
        );
        fasta += &format!("{bases}\n");
        dict += &format!("@SQ\tSN:{name}\tLN:{length}\n");
        for line in inputs.sam.lines().filter(|line| !line.starts_with('@')) {
            let mut fields: Vec<String> = line.split('\t').map(str::to_string).collect();
            let start: usize = fields[3].parse().unwrap();
            // No read's reference span is more than three bases longer than the read.
            if fields[2] == "chr1" && held.contains(&(start - 1)) && start + 102 <= held.end {
                assert_eq!((fields[6].as_str(), fields[7].as_str()), ("*", "0"));
                fields[2] = name.to_string();
                fields[3] = (start as i64 + shift).to_string();
                reads += &(fields.join("\t") + "\n");
            }
        }
    }
    let groups = (inputs.sam.lines()).filter(|line| line.starts_with("@RG"));
    let groups: String = groups.map(|line| format!("{line}\n")).collect();
    let sam = format!("@HD\tVN:1.6\tSO:coordinate\n{dict}{groups}{reads}");
    std::fs::write(inputs.path("ref.fasta"), fasta).unwrap();
    std::fs::write(inputs.path("ref.fasta.fai"), fai).unwrap();
    std::fs::write(inputs.path("ref.dict"), format!("@HD\tVN:1.6\n{dict}")).unwrap();
    let bam = inputs.bam("pieces", &sam, true);
    // GATK 4.7.0.0's own records of these files: site, QUAL and each genotype's first fields. The
    // largest size wraps in `ActivityProfile.findEndOfRegion`, so GATK cuts the regions at every
    // locus, and loses and repeats calls.
    let expected = [
        (
            "HaplotypeCaller",
            5,
            [
                "first 50 A C 662.12 0/1:7,6:13:99:172,0,220 1/1:0,14:14:42:504,42,0",
                "first 270 C G 1521.13 1/1:0,29:29:87:1066,87,0 0/1:12,15:27:99:469,0,364",
                "first 508 TTG T 894.46 0/1:15,12:27:99:452,0,584 0/1:15,12:27:99:452,0,584",
                "first 748 A ATGT 448.88 0/1:15,12:27:99:457,0,585 0/0:27,0:27:81:0,81,1214",
                "first 950 T A 792.50 0/1:15,12:27:99:344,0,468 0/1:13,15:28:99:458,0,397",
                "first 980 C G 691.50 0/1:15,11:26:99:314,0,466 0/1:15,13:28:99:387,0,468",
                "last 261694 A C 2190.50 0/1:15,12:27:99:346,0,468 0/1:30,58:88:99:1854,0,838",
                "last 261914 C G 1521.13 1/1:0,29:29:87:1066,87,0 0/1:12,15:27:99:469,0,364",
                "last 262152 TTG T 894.46 0/1:15,12:27:99:452,0,584 0/1:15,12:27:99:452,0,584",
                "last 262392 A ATGT 448.88 0/1:15,12:27:99:457,0,585 0/0:27,0:27:81:0,81,1214",
                "last 262594 T A 618.50 0/1:13,9:22:99:256,0,403 0/1:11,12:23:99:372,0,335",
                "last 262624 C G 362.50 0/1:8,5:13:99:158,0,241 0/1:7,7:14:99:214,0,230",
            ]
            .to_vec(),
            [
                "first 50 A C 662.12 0/1:7,6:13:99:172,0,220 1/1:0,14:14:42:504,42,0",
                "first 270 C G 1069.13 1/1:0,20:20:60:727,60,0 0/1:8,11:19:99:356,0,222",
                "first 950 T A 416.50 0/1:7,6:13:99:178,0,220 0/1:6,8:14:99:248,0,192",
                "first 980 C G 540.50 0/1:12,9:21:99:247,0,380 0/1:13,10:23:99:303,0,400",
                "first 980 C G 540.50 0/1:12,9:21:99:247,0,380 0/1:13,10:23:99:303,0,400",
                "last 261694 A C 2190.50 0/1:15,12:27:99:346,0,468 0/1:30,58:88:99:1854,0,838",
                "last 261914 C G 1069.13 1/1:0,20:20:60:727,60,0 0/1:8,11:19:99:356,0,222",
                "last 262594 T A 242.50 0/1:5,3:8:90:90,0,155 0/1:4,5:9:99:162,0,131",
                "last 262624 C G 211.50 0/1:5,3:8:90:90,0,155 0/1:5,4:9:99:131,0,162",
                "last 262624 C G 211.50 0/1:5,3:8:90:90,0,155 0/1:5,4:9:99:131,0,162",
            ]
            .to_vec(),
        ),
        (
            "Mutect2",
            3,
            [
                "first 50 A C . 0/1:7,6:0.467 0/1:0,14:0.939",
                "first 270 C G . 0/1:0,29:0.968 0/1:12,15:0.552",
                "first 508 TTG T . 0/1:15,12:0.448 0/1:15,12:0.448",
                "first 748 A ATGT . 0/1:15,12:0.448 0/1:27,0:0.034",
                "first 950 T A . 0/1:15,12:0.448 0/1:13,15:0.533",
                "first 980 C G . 0/1:15,11:0.428 0/1:15,13:0.467",
                "last 261694 A C . 0/1:15,12:0.448 0/1:30,58:0.656",
                "last 261914 C G . 0/1:0,29:0.968 0/1:12,15:0.552",
                "last 262152 TTG T . 0/1:15,12:0.448 0/1:15,12:0.448",
                "last 262392 A ATGT . 0/1:15,12:0.448 0/1:27,0:0.034",
                "last 262594 T A . 0/1:13,9:0.416 0/1:11,12:0.520",
                "last 262624 C G . 0/1:8,5:0.400 0/1:7,7:0.500",
            ]
            .to_vec(),
            [
                "first 50 A C . 0/1:7,6:0.467 0/1:0,14:0.939",
                "first 270 C G . 0/1:0,20:0.955 0/1:8,11:0.572",
                "first 950 T A . 0/1:7,6:0.466 0/1:6,8:0.563",
                "first 980 C G . 0/1:12,9:0.435 0/1:13,10:0.440",
                "first 980 C G . 0/1:12,9:0.435 0/1:13,10:0.440",
                "last 261694 A C . 0/1:15,12:0.448 0/1:30,58:0.656",
                "last 261914 C G . 0/1:0,20:0.955 0/1:8,11:0.572",
                "last 262594 T A . 0/1:5,3:0.399 0/1:4,5:0.546",
                "last 262624 C G . 0/1:5,3:0.400 0/1:5,4:0.454",
                "last 262624 C G . 0/1:5,3:0.400 0/1:5,4:0.454",
            ]
            .to_vec(),
        ),
    ];
    for (tool, fields, calls, wrapped) in expected {
        for (size, calls) in [("50", &calls), ("300", &calls), ("2147483647", &wrapped)] {
            let output = format!("{tool}.{size}");
            let run = inputs.run(tool, &bam, &output, &["--max-assembly-region-size", size]);
            assert_eq!(run.status, 0, "{output}: {}", run.stderr);
            let records = inputs.records(&output).into_iter().map(|record| {
                let columns: Vec<&str> = record.split('\t').collect();
                let mut call = [0, 1, 3, 4, 5].map(|at| columns[at]).join(" ");
                for genotype in &columns[9..] {
                    let first: Vec<&str> = genotype.split(':').take(fields).collect();
                    call += &format!(" {}", first.join(":"));
                }
                call
            });
            assert_eq!(&records.collect::<Vec<_>>(), calls, "{output}");
        }
    }
}
