//! `PrintVariantsSpark` gives its variants to the shards of `-L`, or of every contig of the best
//! dictionary: the VCF's own, then the reference's. The expected answers are GATK 4.7.0.0's, over
//! files of this shape.

const TWO: &str = "##contig=<ID=chr1,length=600>\n##contig=<ID=chr2,length=600>\n";
const ONE: &str = "##contig=<ID=chr1,length=600>\n";
const SITES: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                     chr1\t190\t.\tACAGGACCCTGCTCACAAAT\tA\t.\t.\t.\n\
                     chr1\t200\t.\tG\tA\t.\t.\t.\n\
                     chr1\t295\t.\tGTTTAGAGCAC\tG\t.\t.\t.\n\
                     chr1\t301\t.\tA\tC\t.\t.\t.\n\
                     chr2\t120\t.\tT\tA\t.\t.\t.\n";

/// What GATK 4.7.0.0 ends with where the job that writes the variants fails.
const ABORTED: &str = "org.apache.spark.SparkException: Job aborted.\n";

struct Outcome {
    status: i32,
    stderr: String,
}

/// The binary by itself, whose log has what a failed job's "Job aborted." leaves out.
fn spawned(args: &[String]) -> Outcome {
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(args)
        .output()
        .expect("the binary");
    Outcome {
        status: run.status.code().expect("an exit code"),
        stderr: String::from_utf8(run.stderr).expect("text"),
    }
}

#[test]
fn a_variant_is_printed_from_the_shard_it_starts_in() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-shards-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    for (name, contigs) in [("one", &["chr1"][..]), ("two", &["chr1", "chr2"])] {
        let (mut fasta, mut fai, mut dict) = (String::new(), String::new(), "@HD\n".to_string());
        for contig in contigs {
            fasta += &format!(">{contig}\n");
            fai += &format!("{contig}\t600\t{}\t600\t601\n", fasta.len());
            fasta += &format!("{}\n", "A".repeat(600));
            dict += &format!("@SQ\tSN:{contig}\tLN:600\n");
        }
        for (extension, text) in [("fasta", fasta), ("fasta.fai", fai), ("dict", dict)] {
            std::fs::write(path(&format!("{name}.{extension}")), text).expect("a reference");
        }
    }
    let run = |args: &[&str]| {
        let args: Vec<_> = args.iter().map(|arg| arg.to_string()).collect();
        spawned(&args)
    };
    let unsharded = "Can't do comparison because Locatables' contigs not found in sequence \
                     dictionary";
    let (one, two) = (path("one.fasta"), path("two.fasta"));
    let all = &["190", "200", "295", "301", "120"][..];
    for (contigs, more, expected, printed, refusal) in [
        (TWO, &["-L", "chr1:200-300"][..], 0, &["200", "295"][..], ""),
        (
            TWO,
            &["-L", "chr1:200-300", "--shuffle"],
            0,
            &["200", "295"],
            "",
        ),
        (TWO, &["-L", "chr1:191-191"], 0, &[], ""),
        (TWO, &[], 0, all, ""),
        (ONE, &[], 3, &[], unsharded),
        (ONE, &["-R", &two], 3, &[], unsharded),
        ("", &[], 1, &[], "Failed to load reference dictionary"),
        ("", &["-R", &one], 3, &[], unsharded),
        ("", &["-R", &two], 0, all, ""),
    ] {
        let (input, output) = (path("in.vcf.gz"), path("out.vcf"));
        let text = format!("##fileformat=VCFv4.2\n{contigs}{SITES}");
        let bytes = gatk_engine::bgzf::compress(text.as_bytes(), 5).expect("the blocks");
        std::fs::write(&input, bytes).expect("the variants");
        assert_eq!(run(&["IndexFeatureFile", "-I", &input]).status, 0);
        let print = ["PrintVariantsSpark", "-V", &input, "-O", &output];
        let outcome = run(&[&print[..], more].concat());
        assert_eq!(outcome.status, expected, "{more:?}: {}", outcome.stderr);
        assert!(
            outcome.stderr.contains(refusal),
            "{more:?}: {}",
            outcome.stderr
        );
        let written = std::fs::read_to_string(&output).unwrap_or_default();
        let records = written.lines().filter(|line| !line.starts_with('#'));
        let positions: Vec<_> = records.filter_map(|line| line.split('\t').nth(1)).collect();
        assert_eq!(positions, printed, "{more:?}");
        let _ = std::fs::remove_file(&output);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A shard is let go at the first variant after it, so one that comes back to it is lost, but for
/// `--shuffle`, which leaves the shards in the order of their hashes.
#[test]
fn variants_that_come_after_their_shard_are_lost() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-order-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let run = |args: &[&str]| {
        let args: Vec<_> = args.iter().map(|arg| arg.to_string()).collect();
        spawned(&args)
    };
    let (long, short) = (
        "##contig=<ID=chr1,length=20000>\n",
        "##contig=<ID=chr2,length=10000>\n",
    );
    let (straight, turned) = (format!("{long}{short}"), format!("{short}{long}"));
    let jump = "chr1:9000 chr1:12000 chr1:50 chr2:100 chr1:300 chr2:50";
    let back = "chr1:50 chr1:9000 chr1:300 chr2:100 chr2:50";
    let sorted = "chr1:50 chr1:12000 chr2:100 chr2:9000";
    let deleted = "chr1:50 chr1:100-15000 chr1:15001";
    let unknown = "chr9:100 chr1:50";
    let too_long =
        "Max size of locatable exceeded. Max size is 10000, but locatable size is 14901.";
    let nowhere = "IllegalStateException: Contig not found in sequence dictionary: chr9";
    for (contigs, given, more, expected) in [
        (
            &*straight,
            jump,
            "",
            Ok("chr1:9000 chr1:12000 chr2:100 chr2:50"),
        ),
        (
            &straight,
            jump,
            "--shuffle",
            Ok("chr2:100 chr2:50 chr1:12000 chr1:9000 chr1:50 chr1:300"),
        ),
        (&straight, back, "", Ok(back)),
        (
            &straight,
            back,
            "--variantShardSize 100",
            Ok("chr1:50 chr1:300 chr1:9000 chr2:100 chr2:50"),
        ),
        (&turned, sorted, "", Ok("chr1:50 chr1:12000")),
        (
            &turned,
            sorted,
            "-L chr1:1-13000 -L chr2:1-9500",
            Ok("chr1:50 chr1:12000"),
        ),
        (
            &turned,
            sorted,
            "--shuffle",
            Ok("chr2:100 chr2:9000 chr1:12000 chr1:50"),
        ),
        (long, deleted, "", Err(too_long)),
        (long, deleted, "--variantShardSize 14901", Ok(deleted)),
        (
            long,
            deleted,
            "--shuffle",
            Ok("chr1:15001 chr1:50 chr1:100-15000"),
        ),
        (long, unknown, "", Err(nowhere)),
        (long, unknown, "--shuffle", Ok("chr1:50")),
    ] {
        let (input, output) = (path("in.vcf.gz"), path("out.vcf"));
        let end = "##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n";
        let mut text = format!("##fileformat=VCFv4.2\n{end}{contigs}");
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        for site in given.split(' ') {
            let site = site.replace(':', "\t");
            text += &match site.split_once('-') {
                Some((start, end)) => format!("{start}\t.\tA\t<DEL>\t.\t.\tEND={end}\n"),
                None => format!("{site}\t.\tA\tC\t.\t.\t.\n"),
            };
        }
        let bytes = gatk_engine::bgzf::compress(text.as_bytes(), 5).expect("the blocks");
        std::fs::write(&input, bytes).expect("the variants");
        if more.contains("-L") {
            assert_eq!(run(&["IndexFeatureFile", "-I", &input]).status, 0);
        }
        let print = ["PrintVariantsSpark", "-V", &input, "-O", &output];
        let more: Vec<_> = more.split_whitespace().collect();
        let outcome = run(&[&print[..], &more].concat());
        let status = if expected.is_ok() { 0 } else { 3 };
        assert_eq!(
            outcome.status, status,
            "{given} {more:?}: {}",
            outcome.stderr
        );
        if let Err(refusal) = expected {
            assert!(outcome.stderr.contains(refusal), "{}", outcome.stderr);
            let aborted = outcome.stderr.contains(ABORTED);
            assert_eq!(aborted, refusal == too_long, "{}", outcome.stderr);
            continue;
        }
        let written = std::fs::read_to_string(&output).expect("the output");
        let sites: Vec<_> = (written.lines())
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let fields: Vec<_> = line.split('\t').collect();
                let end = fields[7].replace("END=", "-").replace('.', "");
                format!("{}:{}{end}", fields[0], fields[1])
            })
            .collect();
        assert_eq!(Ok(&*sites.join(" ")), expected, "{given} {more:?}");
        let _ = std::fs::remove_file(&output);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The name of the output is looked at once the variants have been cut, and before one is written.
#[test]
fn an_output_that_disq_has_no_format_for_is_refused() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-names-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let input = path("in.vcf");
    let text = format!("##fileformat=VCFv4.2\n{TWO}{SITES}");
    std::fs::write(&input, text).expect("the variants");
    let unnamed = "java.lang.IllegalArgumentException: Path does not end in VCF extension, and \
                   format not specified.";
    for (name, expected, refusal) in [
        ("out", 3, unnamed),
        ("out.gz", 3, unnamed),
        ("out.VCF", 3, unnamed),
        ("out.bcf", 2, "not possible to write a BCF file on spark"),
        ("out.g.vcf", 0, ""),
        ("out.vcf.bgz", 0, ""),
    ] {
        let output = path(name);
        let print = ["PrintVariantsSpark", "-V", &input, "-O", &output];
        let outcome = spawned(&print.map(String::from));
        assert_eq!(outcome.status, expected, "{name}: {}", outcome.stderr);
        assert!(outcome.stderr.contains(refusal), "{}", outcome.stderr);
        let made = std::path::Path::new(&output).exists();
        assert_eq!(made, expected == 0, "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Disq's index lists every contig of the header, with or without a variant. It takes them in their
/// order, so it refuses variants that pass one over, and those that are not sorted.
#[test]
fn the_index_of_the_variants_is_over_every_contig() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-tabix-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let (input, output) = (path("in.vcf"), path("out.vcf.gz"));
    let print = |sites: &str, more: &[&str]| {
        let mut text = "##fileformat=VCFv4.2\n".to_string();
        for (contig, length) in [("chr1", 20000), ("chr2", 10000), ("chr3", 5000)] {
            text += &format!("##contig=<ID={contig},length={length}>\n");
        }
        text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        for site in sites.split(' ') {
            text += &format!("{}\t.\tA\tC\t.\t.\t.\n", site.replace(':', "\t"));
        }
        std::fs::write(&input, text).expect("the variants");
        let args = ["PrintVariantsSpark", "-V", &input, "-O", &output];
        let args = [&args[..], more].concat();
        spawned(&args.iter().map(|arg| arg.to_string()).collect::<Vec<_>>())
    };
    let (jump, back) = (
        "chr1:9000 chr1:12000 chr1:50 chr2:100 chr1:300 chr2:50",
        "chr1:50 chr1:9000 chr1:300 chr2:100 chr2:50",
    );
    let feature = |contig: usize, start: i32, offset: i32| {
        format!(
            "(TabixFeature{{referenceIndex={contig}, start={start}, end={start}, \
             featureStartFilePosition={offset}, featureEndFilePosition=-1}})"
        )
    };
    for (sites, refusal) in [
        (
            "chr1:50 chr3:100",
            " added out of order currentReferenceIndex: 0, referenceIndex:2".to_string(),
        ),
        (
            jump,
            format!(
                "Features added out of order: previous {} > next {}",
                feature(1, 100, 45),
                feature(1, 50, 66)
            ),
        ),
        (
            back,
            format!(
                "Features added out of order: previous {} > next {}",
                feature(0, 9000, 20),
                feature(0, 300, 42)
            ),
        ),
    ] {
        let outcome = print(sites, &[]);
        assert_eq!(outcome.status, 3, "{sites}: {}", outcome.stderr);
        assert!(outcome.stderr.contains(&refusal), "{}", outcome.stderr);
        assert!(outcome.stderr.contains(ABORTED), "{}", outcome.stderr);
        assert!(!std::path::Path::new(&output).exists(), "{sites}");
        let outcome = print(sites, &["--create-output-variant-index", "false"]);
        assert_eq!(outcome.status, 0, "{sites}: {}", outcome.stderr);
        std::fs::remove_file(&output).expect("the output");
    }

    let ints = |ints: &[i32]| -> Vec<u8> { ints.iter().flat_map(|n| n.to_le_bytes()).collect() };
    let at = |at: &[u64]| -> Vec<u8> { at.iter().flat_map(|n| n.to_le_bytes()).collect() };
    // The records start in the second block, and end before the one that closes the file.
    let one = |bin: i32, chunk: [u64; 2], windows: &[u64]| {
        let windows = [ints(&[windows.len() as i32]), at(windows)].concat();
        [ints(&[1, bin, 1]), at(&chunk), windows].concat()
    };
    let none = || ints(&[0, 0]);
    for sites in ["chr2:100 chr3:100", "chr1:17000"] {
        let outcome = print(sites, &[]);
        assert_eq!(outcome.status, 0, "{sites}: {}", outcome.stderr);
        let written = std::fs::read(&output).expect("the output");
        let start = u64::from(u16::from_le_bytes([written[16], written[17]])) + 1;
        let end = (written.len() - gatk_engine::bgzf::EOF_BLOCK.len()) as u64;
        let index = std::fs::read(path("out.vcf.gz.tbi")).expect("the index");
        let index = gatk_engine::bgzf::decompress_all(&index).expect("the blocks");
        let (start, second, end) = (start << 16, (start << 16) + 21, end << 16);
        let contents = match sites {
            // The empty window before it is given where the records start.
            "chr1:17000" => [one(4682, [start, end], &[start, start]), none(), none()],
            _ => [
                none(),
                one(4681, [start, second], &[start]),
                one(4681, [second, end], &[second]),
            ],
        };
        let head = ints(&[3, 2, 1, 2, 0, i32::from(b'#'), 0, 15]);
        let names = b"chr1\0chr2\0chr3\0".to_vec();
        let body = [b"TBI\x01".to_vec(), head, names, contents.concat()].concat();
        assert_eq!(index, body, "{sites}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
