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
        gatk_cli::run(&args)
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
        gatk_cli::run(&args)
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
        let outcome = gatk_cli::run(&print.map(String::from));
        assert_eq!(outcome.status, expected, "{name}: {}", outcome.stderr);
        assert!(outcome.stderr.contains(refusal), "{}", outcome.stderr);
        let made = std::path::Path::new(&output).exists();
        assert_eq!(made, expected == 0, "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
