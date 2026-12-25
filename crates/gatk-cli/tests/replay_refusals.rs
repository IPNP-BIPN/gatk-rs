//! What the replay of GATK 4.7.0.0's own integration tests showed: inputs the reference refuses
//! and this port took, or refused in other words. Each message is GATK's
//! own, from the run CI measured, with the paths of this test in place of its own.

use std::path::Path;

const VCF: &str = "##fileformat=VCFv4.2\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
    ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
    ##FORMAT=<ID=RD,Number=1,Type=Integer,Description=\"Depth\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts1\n\
    chr2\t10\t.\tC\tT\t50\t.\t.\tGT:GQ:RD\t0/1:9:2\t./.:.:.\n";

/// The exit status and the message of the run's one refusal, empty for a run that is not refused.
fn refusal(arguments: &[&str]) -> (i32, String) {
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments)
        .output()
        .unwrap();
    let message = String::from_utf8_lossy(&run.stderr)
        .lines()
        .find_map(|line| line.split_once("USER ERROR has occurred: "))
        .map(|(_, message)| message.to_string())
        .unwrap_or_default();
    (run.status.code().unwrap(), message)
}

#[test]
fn the_reference_refuses_these_inputs() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let bam = data.join("reads.bam").display().to_string();
    let fasta = data.join("reference.fasta").display().to_string();
    let dir = std::env::temp_dir().join(format!("replay-refusals-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let dir = dir.canonicalize().unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let vcf = at("in.vcf");
    std::fs::write(&vcf, VCF).unwrap();
    let on_chr9 = at("chr9.vcf");
    std::fs::write(&on_chr9, VCF.replace("chr2\t10", "chr9\t1")).unwrap();
    // A reference of another genome, and one with an index and no dictionary.
    for (name, contig) in [("other", "chr9"), ("bare", "chr1")] {
        std::fs::write(at(&format!("{name}.fasta")), format!(">{contig}\nACGT\n")).unwrap();
        let index = format!("{contig}\t4\t{}\t4\t5\n", contig.len() + 2);
        std::fs::write(at(&format!("{name}.fasta.fai")), index).unwrap();
    }
    std::fs::write(at("other.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr9\tLN:4\n").unwrap();
    let (out, other, bare) = (at("out"), at("other.fasta"), at("bare.fasta"));
    let alternate = at("out.fasta");
    let folder = dir.display().to_string();
    let workspace = format!("gendb://{}", at("none"));
    let not_there = at("not/there");
    let sites = at("sites.vcf");
    let header = "##fileformat=VCFv4.2\n##INFO=<ID=AF,Number=A,Type=Float,Description=\"f\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    std::fs::write(
        &sites,
        format!("{header}chr1\t10\t.\tC\tT\t50\t.\tAF=0.1\n"),
    )
    .unwrap();
    let index = ["IndexFeatureFile", "-I", &sites].map(str::to_string);
    assert_eq!(gatk_cli::run(&index).status, 0);
    let empty = at("empty.vcf");
    std::fs::write(&empty, "").unwrap();

    for (arguments, message) in [
        // `UnixPath.toUri` ends a directory's with a slash.
        (
            vec!["SelectVariants", "-V", &folder, "-O", &out],
            format!("Couldn't read file file://{folder}/. Error was: It isn't a regular file"),
        ),
        (
            vec!["PrintReads", "-I", &bam, "-R", &other, "-O", &out],
            "Input files reference and reads have incompatible contigs: No overlapping contigs \
             found."
                .to_string(),
        ),
        (
            vec!["PrintReads", "-I", &bam, "-R", &bare, "-O", &out],
            format!(
                "Fasta dict file file://{} for reference file://{bare} does not exist. Please see \
                 https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format \
                 for help creating it.",
                at("bare.dict")
            ),
        ),
        // `ReferenceFileSparkSource` looks for a dictionary only, and asks no index.
        (
            vec!["CountReadsSpark", "-I", &bam, "-R", &bare],
            format!(
                "Fasta dict file for reference {bare} does not exist. Please see \
                 https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format \
                 for help creating it."
            ),
        ),
        // Several inputs, which the port does not merge here: the reference is asked for first.
        (
            vec!["PrintReads", "-I", &bam, "-I", "x.cram", "-O", &out],
            "A reference file is required when using CRAM files.  A reference is specified with \
             the -R command line argument."
                .to_string(),
        ),
        (
            vec!["CreateSomaticPanelOfNormals", "-R", &fasta, "-V", &workspace, "-O", &out],
            format!("GenomicsDB workspace drivingVariantFile:{workspace} does not exist"),
        ),
        // An empty evaluation, which no codec takes, is met before the truth is parsed.
        (
            vec!["Concordance", "--truth", &vcf, "--eval", &empty, "--summary", &out],
            format!("Cannot read file://{empty} because no suitable codecs found"),
        ),
        // The first base walked asks the file for what covers it.
        (
            vec!["FastaAlternateReferenceMaker", "-R", &fasta, "-V", &vcf, "-O", &alternate],
            format!(
                "Input {vcf} must support random access to enable queries by interval. If it's a \
                 file, please index it using the bundled tool IndexFeatureFile"
            ),
        ),
        // Even with no stratification that reads the reference: the walker's window does.
        (
            vec!["VariantEval", "-R", &fasta, "--eval", &vcf, "-O", &out],
            "Given reference file does not have data at the requested contig(chr2)!".to_string(),
        ),
        (
            vec!["GetPileupSummaries", "-I", &bam, "-V", &sites, "-L", &sites, "-O", &not_there],
            format!("Couldn't write file {not_there} because exception {not_there}"),
        ),
        // `MetricsUtils.saveMetrics`, which AlleleFrequencyQC writes its answer with too.
        (
            vec!["MeanQualityByCycleSpark", "-I", &bam, "-O", &not_there],
            format!(
                "Could not create file at path:{not_there} due to {not_there} (No such file or \
                 directory)"
            ),
        ),
        // A field of a genotype decodes them all, which the message then prints by sample name.
        (
            vec![
                "VariantsToTable", "-V", &vcf, "-GF", "RD", "--error-if-missing-data", "-O", &out,
            ],
            "Missing field RD in vc Unknown at [VC Unknown @ chr2:10 Q50.00 of type=SNP \
             alleles=[C*, T] attr={} GT=[[s1 ./.],[s2 C*/T GQ 9 {RD=2}]] filters="
                .to_string(),
        ),
    ] {
        let tool = arguments[0];
        assert_eq!(refusal(&arguments), (2, message), "{tool}");
    }
    // `IOUtil.assertFileIsWritable`, before the first record: not a user error.
    let evaluated = [
        "VariantEval",
        "-R",
        &other,
        "--eval",
        &on_chr9,
        "-O",
        &not_there,
    ];
    let run = gatk_cli::run(&evaluated.map(str::to_string));
    let expected = format!(
        "htsjdk.samtools.SAMException: Cannot write file: {not_there}. Neither file nor parent \
         directory exist."
    );
    assert_eq!(run.status, 3, "{}", run.stderr);
    assert!(run.stderr.contains(&expected), "{}", run.stderr);
    let _ = std::fs::remove_dir_all(&dir);
}

/// What GATK takes: a Spark tool's FASTA with a dictionary and no index, a `.2bit` beside the
/// dictionary of another genome, a column line that ends with a tab, which names no sample, and
/// alleles to force whose genotypes, which nothing asks for, are missing.
#[test]
fn the_reference_takes_these_inputs() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let dir = std::env::temp_dir().join(format!("replay-taken-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let (bam, fasta) = (data.join("reads.bam"), at("bare.fasta"));
    for name in ["fasta", "dict"] {
        std::fs::copy(
            data.join(format!("reference.{name}")),
            at(&format!("bare.{name}")),
        )
        .unwrap();
    }
    std::fs::write(at("in.vcf"), VCF.replace("\ts1\n", "\ts1\t\n")).unwrap();
    let header = VCF.split("chr2").next().unwrap();
    let forced = header.replace("\ts2\ts1\n", "\ts1\n") + "chr1\t9\t.\tA\tC\t.\t.\t.\t\t.\n";
    std::fs::write(at("forced.vcf"), forced).unwrap();
    let (vcf, table) = (at("in.vcf"), at("table"));
    let (forced, called) = (at("forced.vcf"), at("called.vcf"));
    let whole = data.join("reference.fasta").display().to_string();
    // One sequence, the reads' `chr1`: 18,000 `T`s.
    let words = |all: &[u32]| {
        all.iter()
            .flat_map(|n| n.to_le_bytes())
            .collect::<Vec<u8>>()
    };
    let head = [words(&[0x1A41_2743, 0, 1, 0]), b"\x04chr1".to_vec()].concat();
    let sequence = [words(&[25, 18_000, 0, 0, 0]), vec![0; 4500]].concat();
    std::fs::write(at("own.2bit"), [head, sequence].concat()).unwrap();
    std::fs::write(at("own.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr9\tLN:4\n").unwrap();
    let (own, region) = (at("own.2bit"), "chr1:1-99");
    let bam = bam.display().to_string();
    for arguments in [
        vec!["IndexFeatureFile", "-I", &forced],
        vec![
            "HaplotypeCaller",
            "-I",
            &bam,
            "-R",
            &whole,
            "-L",
            "chr1:1-99",
            "--alleles",
            &forced,
            "-O",
            &called,
        ],
        vec!["CountReadsSpark", "-I", &bam, "-R", &fasta],
        vec!["CountReadsSpark", "-I", &bam, "-R", &own, "-L", region],
        vec!["VariantsToTable", "-V", &vcf, "-GF", "RD", "-O", &table],
    ] {
        assert_eq!(refusal(&arguments), (0, String::new()), "{}", arguments[0]);
    }
    let table = std::fs::read_to_string(table).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(table, "s1.RD\ts2.RD\nNA\t2\n");
}

/// GATK's `SelectVariants` over a VCF 3.3, which passes a record with the FILTER `0`.
#[test]
fn a_vcf_3_is_read() {
    let dir = std::env::temp_dir().join(format!("replay-vcf3-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let vcf = "##fileformat=VCFv3.3\n\
        ##FILTER=q10,\"Quality, below 10\"\n\
        ##FORMAT=GT,1,String,\"Genotype\"\n\
        ##INFO=DB,0,Flag,\"In dbSNP\"\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n\
        1\t5\t.\tA\tC\t9\t0\tDB\tGT\t0/1\n\
        1\t9\t.\tA\tC\t9\tq10\t.\tGT\t0/1\n";
    std::fs::write(at("in.vcf"), vcf).unwrap();
    let (vcf, out) = (at("in.vcf"), at("out.vcf"));
    let quiet = ["--add-output-vcf-command-line", "false"];
    let run = refusal(&["SelectVariants", "-V", &vcf, "-O", &out, quiet[0], quiet[1]]);
    let text = std::fs::read_to_string(out).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(run, (0, String::new()));
    let expected = "##FILTER=<ID=q10,Description=\"Quality, below 10\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    assert!(text.contains(expected), "{text}");
    assert!(text.contains("##INFO=<ID=DB,Number=0,Type=Flag,Description=\"In dbSNP\">\n"));
    let records = "s1\n1\t5\t.\tA\tC\t9\tPASS\tDB\tGT\t0/1\n1\t9\t.\tA\tC\t9\tq10\t.\tGT\t0/1\n";
    assert!(text.ends_with(records), "{text}");
}

/// A header with `GL` and no `PL` declares `PL`, which htsjdk turns the likelihoods into: the shape
/// of freebayes's files. The tracks are asked for at the first record, by index.
#[test]
fn a_header_with_gl_declares_pl() {
    let dir = std::env::temp_dir().join(format!("replay-gl-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let gl = "##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"Likelihoods\">\n";
    let text = VCF.replacen("##FORMAT=<ID=GQ", &format!("{gl}##FORMAT=<ID=GQ"), 1);
    let text = text.replace(
        "GT:GQ:RD\t0/1:9:2\t./.:.:.",
        "GT:GL\t0/1:-1,0,-2\t0/0:0,-1,-2",
    );
    let (vcf, out) = (at("in.vcf"), at("out.vcf"));
    std::fs::write(&vcf, text).unwrap();
    let run = ["SelectVariants", "-V", &vcf, "-sn", "s1", "-O", &out];
    assert_eq!(refusal(&run), (0, String::new()));
    let written = std::fs::read_to_string(&out).unwrap();
    let run = [&run[..], &["--discordance", &vcf]].concat();
    let unindexed = refusal(&run);
    std::fs::remove_dir_all(&dir).unwrap();
    let pl = "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled \
        likelihoods for genotypes as defined in the VCF specification\">\n";
    assert!(written.contains(pl), "{written}");
    assert!(written.ends_with("GT:PL\t0/0:0,10,20\n"), "{written}");
    let asked = "must support random access to enable queries by interval. If it's a file, please \
        index it using the bundled tool IndexFeatureFile";
    assert_eq!(unindexed, (2, format!("Input {vcf} {asked}")));
}

/// `MendelianViolation.isViolation` asks a called child for its second allele, so a haploid one
/// stops the run (broadinstitute/gatk#7304). The evaluation of a site runs when the next one
/// starts, whose record the message holds, genotypes decoded.
#[test]
fn a_haploid_child_of_a_trio_stops_the_run() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let dir = std::env::temp_dir().join(format!("replay-trio-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf = "##fileformat=VCFv4.2\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tmom\tdad\n\
        chr1\t10\t.\tC\tT\t50\t.\t.\tGT:GQ\t1:50\t0/1:50\t0/1:50\n\
        chr1\t14\t.\tC\tT\t50\t.\t.\tGT:GQ\t0/1:50\t0/0:50\t0/1:50\n";
    std::fs::write(dir.join("in.vcf"), vcf).unwrap();
    std::fs::write(dir.join("trio.ped"), "f kid dad mom 1 1\n").unwrap();
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args([
            "VariantEval",
            "--eval",
            "in.vcf",
            "-ped",
            "trio.ped",
            "-O",
            "out",
        ])
        .args(["-no-ev", "-EV", "MendelianViolationEvaluator", "-R"])
        .arg(data.join("reference.fasta"))
        .current_dir(&dir)
        .output()
        .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(run.status.code(), Some(3));
    let message = String::from_utf8_lossy(&run.stderr);
    assert!(message.contains(".GATKException: Exception thrown at chr1:14 [VC "));
    assert!(message
        .contains("attr={} GT=[[dad C*/T GQ 50],[kid C*/T GQ 50],[mom C*/C* GQ 50]] filters="));
}

/// `VCFHeader.setSequenceDictionary`: a source VCF, plain, compressed or binary, hands over the
/// assembly of its contigs too.
#[test]
fn an_updated_dictionary_keeps_its_assembly() {
    let dir = std::env::temp_dir().join(format!("replay-assembly-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let (vcf, source, out) = (at("in.vcf"), at("source.vcf"), at("out.vcf"));
    std::fs::write(&vcf, VCF).unwrap();
    let contig = "##contig=<ID=chr2,length=20,assembly=b37>\n";
    let with_contig = VCF.replacen("##FORMAT", &format!("{contig}##FORMAT"), 1);
    std::fs::write(&source, &with_contig).unwrap();
    let (compressed, binary) = (at("source.vcf.gz"), at("source.bcf"));
    let bytes = gatk_engine::bgzf::compress(with_contig.as_bytes(), 5).unwrap();
    std::fs::write(&compressed, bytes).unwrap();
    let update = |source: &str, out: &str| {
        let tool = "UpdateVCFSequenceDictionary";
        let arguments = [tool, "-V", &vcf, "--source-dictionary", source, "-O", out];
        assert_eq!(refusal(&arguments), (0, String::new()), "{source}");
    };
    update(&source, &binary);
    for source in [&source, &compressed, &binary] {
        update(source, &out);
        let written = std::fs::read_to_string(&out).unwrap();
        assert!(written.contains(contig), "{source}: {written}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `SVClusterIntegrationTest#testDefragmentation`: two depth-only calls of one carrier, 300 bases
/// apart, are one call over both; a third past the padding stays alone.
#[test]
fn a_fragmented_deletion_is_one_call() {
    let dir = std::env::temp_dir().join(format!("replay-defragment-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let fasta = format!(">chr1\n{}\n>chr2\nACGT\n", "ACGT".repeat(5000));
    std::fs::write(at("r.fasta"), fasta).unwrap();
    let fai = "chr1\t20000\t6\t20000\t20001\nchr2\t4\t20013\t4\t5\n";
    std::fs::write(at("r.fasta.fai"), fai).unwrap();
    let dict = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:20000\n@SQ\tSN:chr2\tLN:4\n";
    std::fs::write(at("r.dict"), dict).unwrap();
    std::fs::write(at("ploidy.tsv"), "SAMPLE\tchr1\ns1\t2\n").unwrap();
    let call = |start: u32, end: u32| {
        format!(
            "chr1\t{start}\td{start}\tN\t<DEL>\t.\tPASS\tEND={end};SVTYPE=DEL;ALGORITHMS=depth\
             \tGT:ECN\t0/1:2\n"
        )
    };
    let calls = "##fileformat=VCFv4.2\n\
        ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
        ##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description=\"Algorithms\">\n\
        ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
        ##FORMAT=<ID=ECN,Number=1,Type=Integer,Description=\"Expected copy number\">\n\
        ##contig=<ID=chr1,length=20000>\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
        .to_string()
        + &call(1000, 3000)
        + &call(3300, 5300)
        + &call(12000, 13000);
    std::fs::write(at("in.vcf"), calls).unwrap();

    let (code, message) = refusal(&[
        "SVCluster",
        "-V",
        &at("in.vcf"),
        "-R",
        &at("r.fasta"),
        "--ploidy-table",
        &at("ploidy.tsv"),
        "--algorithm",
        "DEFRAGMENT_CNV",
        "-O",
        &at("out.vcf"),
    ]);
    assert_eq!((code, message.as_str()), (0, ""));
    let written = std::fs::read_to_string(at("out.vcf")).unwrap();
    let spans: Vec<_> = written
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let end = fields[7].split(';').find(|field| field.starts_with("END="));
            (fields[1], end.unwrap())
        })
        .collect();
    assert_eq!(spans, [("1000", "END=5300"), ("12000", "END=13000")]);
    // The header lists the reference's contigs, the index the input's.
    assert!(written.contains("##contig=<ID=chr2,"));
    let index = std::fs::read(at("out.vcf.idx")).unwrap();
    let index = String::from_utf8_lossy(&index);
    assert!(index.contains("DICT:chr1") && !index.contains("DICT:chr2"));
    std::fs::remove_dir_all(&dir).ok();
}

/// A genotype is written as its file spells it until something reads it, and an expression that
/// calls `vc.getGenotype` does: the record then comes out with its FORMAT keys in htsjdk's order.
#[test]
fn a_select_expression_on_a_genotype_rewrites_it() {
    let dir = std::env::temp_dir().join(format!("replay-jexl-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    // Sorted samples: the codec decodes every record of a file whose samples are not.
    let vcf = VCF
        .replace("s2\ts1", "s1\ts2")
        .replace("GT:GQ:RD\t0/1:9:2", "GT:RD:GQ\t0/1:2:9");
    std::fs::write(at("in.vcf"), vcf).unwrap();
    for (expression, format) in [
        ("QUAL > 1.0", "GT:RD:GQ\t0/1:2:9"),
        ("vc.getGenotype(\"s1\").isHet()", "GT:GQ:RD\t0/1:9:2"),
    ] {
        let (code, message) = refusal(&[
            "SelectVariants",
            "-V",
            &at("in.vcf"),
            "--select",
            expression,
            "-O",
            &at("out.vcf"),
        ]);
        assert_eq!((code, message.as_str()), (0, ""), "{expression}");
        let written = std::fs::read_to_string(at("out.vcf")).unwrap();
        assert!(written.contains(format), "{expression}: {written}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

/// `PathSeqScoreIntegrationTest#testPathSeqScoreSpark` and `PathSeqBwaSparkIntegrationTest`: these
/// two tools read their inputs past the merger every Spark tool's header goes through, so what they
/// write keeps the input's `VN`.
#[test]
fn a_scored_bam_keeps_the_version_of_its_input() {
    let dir = std::env::temp_dir().join(format!("replay-pathseq-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let golden =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../gatk-tools/tests/data/spark_walkers.txt.gz");
    let golden = gatk_corpus::read_golden(&golden);
    let input = |name: &str| {
        let row = format!("input\t{name}\t");
        let encoded = golden.lines().find_map(|line| line.strip_prefix(&row));
        gatk_corpus::decode_base64(encoded.unwrap())
    };
    let mut reads = gatk_corpus::inflate_bgzf(&input("score-paired.bam"));
    assert_eq!(&reads[8..18], b"@HD\tVN:1.6");
    reads[17] = b'5';
    let bam = gatk_engine::bgzf::compress(&reads, 5).unwrap();
    std::fs::write(at("in.bam"), bam).unwrap();
    std::fs::write(at("taxa.db"), input("taxa.db")).unwrap();

    let (code, message) = refusal(&[
        "PathSeqScoreSpark",
        "--taxonomy-file",
        &at("taxa.db"),
        "--paired-input",
        &at("in.bam"),
        "--scores-output",
        &at("scores.txt"),
        "--output",
        &at("out.bam"),
    ]);
    assert_eq!((code, message.as_str()), (0, ""));
    let written = gatk_corpus::inflate_bgzf(&std::fs::read(at("out.bam")).unwrap());
    assert_eq!(&written[8..18], b"@HD\tVN:1.5");
    std::fs::remove_dir_all(&dir).ok();
}

/// `getBestAvailableSequenceDictionary`: contig lines without a length are not a dictionary, so a
/// variant walker's index lists the reference's.
#[test]
fn a_streamed_vcf_is_indexed_with_the_references_contigs() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let fasta = data.join("reference.fasta").display().to_string();
    let dir = std::env::temp_dir().join(format!("replay-stream-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (vcf, out) = (dir.join("in.vcf"), dir.join("out.vcf"));
    let contig = "##contig=<ID=chr1>\n#CHROM";
    let text = VCF.replace("#CHROM", contig).replace("chr2\t", "chr1\t");
    std::fs::write(&vcf, text).unwrap();
    let (vcf, out) = (vcf.display().to_string(), out.display().to_string());
    let run = refusal(&["VariantFiltration", "-V", &vcf, "-R", &fasta, "-O", &out]);
    assert_eq!(run, (0, String::new()));
    let index = std::fs::read(format!("{out}.idx")).unwrap();
    let index = String::from_utf8_lossy(&index).replace('\0', " ");
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(index.contains("DICT:chr1 18000 "));
}

/// CountVariants decodes what it counts: GATK 4.7.0.0's answers to a malformed second record.
#[test]
fn count_variants_refuses_a_record_the_codec_refuses() {
    let dir = std::env::temp_dir().join(format!("replay-count-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf = dir.join("in.vcf").display().to_string();
    let header = "##fileformat=VCFv4.2\n##contig=<ID=20,length=63025520>\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let good = "20\t100\t.\tA\tC\t9\t.\tDP=3\n";
    for (second, status, said) in [
        ("20\t200\t.\tA\tC,\t9\t.\tDP=3\n", 0, ""),
        (
            "20\tq\t.\tA\tC\t9\t.\tDP=3\n",
            3,
            "q is not a valid start position",
        ),
        (
            "20\t200\t.\tAQ\tC\t9\t.\tDP=3\n",
            3,
            "unparsable vcf record with allele AQ",
        ),
        (
            "20\t0\t.\tA\tC\t9\t.\tDP=3\n",
            3,
            "Invalid interval. Contig:20 start:0 end:0",
        ),
        (
            "20\t200\t.\tA\tC\t9\t.\tEND=20\n",
            3,
            "Contig:20 start:200 end:20",
        ),
    ] {
        std::fs::write(&vcf, format!("{header}{good}{second}")).unwrap();
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(["CountVariants", "-V", &vcf])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(status), "{second}");
        assert!(stderr.contains(said), "{second}: {stderr}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// GATK 4.7.0.0 judges `--tmp-dir` before it opens an input, whatever the tool.
#[test]
fn a_temporary_directory_that_cannot_be_used_is_refused_first() {
    let dir = std::env::temp_dir().join(format!("replay-tmp-dir-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let missing = dir.join("missing").display().to_string();
    for tool in ["CountVariants", "CountVariantsSpark"] {
        let (status, said) = refusal(&[tool, "-V", "absent.vcf", "--tmp-dir", &missing]);
        assert_eq!(status, 2, "{tool}");
        let expected = format!("Failure working with the tmp directory {missing}. Try changing");
        assert!(said.contains(&expected), "{tool}: {said}");
    }
    let vcf = dir.join("in.vcf").display().to_string();
    std::fs::write(&vcf, VCF).unwrap();
    let file = refusal(&["CountVariants", "-V", &vcf, "--tmp-dir", &vcf]).0;
    let usable = dir.display().to_string();
    let taken = refusal(&["CountVariants", "-V", &vcf, "--tmp-dir", &usable]).0;
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!((file, taken), (3, 0));
}

/// `VCFHeader.addMetaDataLine` drops a line whose key the header has: the outputs of Concordance,
/// RemoveNearbyIndels and UpdateVCFSequenceDictionary keep the command line of their input.
#[test]
fn an_inputs_command_line_is_kept_where_htsjdk_keeps_it() {
    let dir = std::env::temp_dir().join(format!("replay-kept-line-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    let (vcf, out, summary) = (path("in.vcf"), path("out.vcf"), path("summary"));
    let kept =
        "##GATKCommandLine=<ID=Old,Version=1>\n##source=me\n##contig=<ID=chr2,length=9000>\n";
    let text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                chr2\t10\t.\tA\tC\t9\t.\t.\n";
    std::fs::write(&vcf, text.replace("#CHROM", &format!("{kept}#CHROM"))).unwrap();
    for (name, tail) in [
        (
            "Concordance",
            [
                "--evaluation",
                &vcf,
                "--truth",
                &vcf,
                "--summary",
                &summary,
                "-tpfn",
                &out,
            ]
            .as_slice(),
        ),
        (
            "RemoveNearbyIndels",
            &["-V", &vcf, "--min-indel-spacing", "1", "-O", &out],
        ),
        (
            "UpdateVCFSequenceDictionary",
            &[
                "-V",
                &vcf,
                "--source-dictionary",
                &vcf,
                "--replace",
                "true",
                "-O",
                &out,
            ],
        ),
    ] {
        assert_eq!(
            refusal(&[&[name], tail].concat()),
            (0, String::new()),
            "{name}"
        );
        let written = std::fs::read_to_string(&out).unwrap();
        let lines: Vec<&str> = (written.lines())
            .filter(|line| line.starts_with("##GATK") || line.starts_with("##source"))
            .collect();
        assert_eq!(
            lines,
            ["##GATKCommandLine=<ID=Old,Version=1>", "##source=me"],
            "{name}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Two inputs whose dictionaries share an index: htsjdk writes one contig line of the two and the
/// `.idx` lists both, as in `CombineGVCFsIntegrationTest.compareToExpectedResults[14]`.
#[test]
fn an_index_lists_the_contigs_the_merged_header_drops() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let fasta = data.join("reference.fasta").display().to_string();
    let dir = std::env::temp_dir().join(format!("replay-merged-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out.g.vcf").display().to_string();
    let mut args = vec![
        "CombineGVCFs".to_string(),
        "-R".into(),
        fasta,
        "-O".into(),
        out.clone(),
    ];
    for (sample, contigs) in [("a", ["chr1"].as_slice()), ("b", &["other", "chr1"])] {
        let lines: String = (contigs.iter())
            .map(|contig| format!("##contig=<ID={contig},length=18000>\n"))
            .collect();
        let text = format!(
            "##fileformat=VCFv4.2\n##ALT=<ID=NON_REF,Description=\"d\">\n{lines}\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
             chr1\t10\t.\tN\t<NON_REF>\t.\t.\tEND=20\tGT\t0/0\n"
        );
        let path = dir.join(format!("{sample}.g.vcf")).display().to_string();
        std::fs::write(&path, text).unwrap();
        args.extend(["-V".to_string(), path]);
    }
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    assert_eq!(refusal(&args), (0, String::new()));
    let written = std::fs::read_to_string(&out).unwrap();
    let index = std::fs::read(format!("{out}.idx")).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(written.matches("##contig=").count(), 1, "{written}");
    let index = String::from_utf8_lossy(&index).replace('\0', " ");
    assert!(
        index.contains("DICT:chr1 18000 DICT:other 18000 "),
        "{index}"
    );
}

/// `SelectVariantsIntegrationTest.testRepeatedLineSelectionAndExludeFiltered`: a depth or a quality
/// written -1 is none, in the sum of the depths and in the genotype written.
#[test]
fn a_depth_of_minus_one_is_no_depth() {
    let dir = std::env::temp_dir().join(format!("replay-depth-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    let text = "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n\
                ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
                ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
                ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n\
                1\t10\t.\tG\tA\t9\t.\tDP=9\tGT:DP:GQ\t0/1:19:7\t./.:-1:-1\t0/1:4:5\n";
    std::fs::write(path("in.vcf"), text).unwrap();
    let (input, output) = (path("in.vcf"), path("out.vcf"));
    let command = [
        "SelectVariants",
        "-V",
        &input,
        "-O",
        &output,
        "-sn",
        "A",
        "-sn",
        "B",
    ];
    assert_eq!(refusal(&command), (0, String::new()));
    let written = std::fs::read_to_string(&output).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    let record: Vec<&str> = written.lines().last().unwrap().split('\t').collect();
    assert!(record[7].ends_with("DP=19"), "{written}");
    assert_eq!(record[8..], ["GT:DP:GQ", "0/1:19:7", "./."], "{written}");
}

/// `SVAnnotateIntegrationTest.testSVAnnotate`, whose BED is block compressed and has its index:
/// `FeatureDataSource` takes no such file without one.
#[test]
fn a_block_compressed_bed_is_read_as_the_plain_one() {
    let dir = std::env::temp_dir().join(format!("replay-bed-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    let text = "##fileformat=VCFv4.2\n##ALT=<ID=DEL,Description=\"d\">\n\
                ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
                ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"t\">\n\
                ##contig=<ID=chr1,length=9000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                chr1\t100\ta\tN\t<DEL>\t.\t.\tEND=900;SVTYPE=DEL\n";
    std::fs::write(path("in.vcf"), text).unwrap();
    let bed = b"chr1\t300\t400\tDNase\n";
    std::fs::write(path("a.bed"), bed).unwrap();
    std::fs::write(
        path("a.bed.gz"),
        gatk_engine::bgzf::compress(bed, 5).unwrap(),
    )
    .unwrap();
    let index = ["IndexFeatureFile", "-I", &path("a.bed.gz")];
    assert_eq!(refusal(&index), (0, String::new()));
    let annotated = ["a.bed", "a.bed.gz"].map(|name| {
        let output = path("out.vcf");
        let (input, bed) = (path("in.vcf"), path(name));
        let command = [
            "SVAnnotate",
            "-V",
            &input,
            "--non-coding-bed",
            &bed,
            "-O",
            &output,
        ];
        assert_eq!(refusal(&command), (0, String::new()), "{name}");
        std::fs::read_to_string(&output).unwrap()
    });
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(
        annotated[0].contains("PREDICTED_NONCODING_SPAN=DNase"),
        "{}",
        annotated[0]
    );
    assert_eq!(annotated[0], annotated[1]);
}

/// `DragstrParamUtils.parse` inflates nothing, unlike the readers of GATK's other tables.
#[test]
fn gzipped_dragstr_parameters_are_refused() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let bam = data.join("reads.bam").display().to_string();
    let fasta = data.join("reference.fasta").display().to_string();
    let dir = std::env::temp_dir().join(format!("dragstr-refusal-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let parameters = at("parameters.txt.gz");
    std::fs::write(&parameters, b"\x1f\x8b\x08\0\0\0\0\0").unwrap();
    let (output, name) = (at("out.vcf"), "--dragstr-params-path");
    assert_eq!(
        refusal(&[
            "HaplotypeCaller",
            "-I",
            &bam,
            "-R",
            &fasta,
            "-O",
            &output,
            name,
            &parameters
        ]),
        (
            2,
            format!("Couldn't read file. Error was: {parameters} with exception: Input length = 1")
        )
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The record in VariantsToTable's message: its genotypes are the file's text until a column reads
/// one, and are written out after. The rows are GATK's, over the input the same dump holds.
#[test]
fn a_missing_field_prints_the_genotypes_as_far_as_they_were_read() {
    let golden = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../gatk-tools/tests/data/variants_to_table.txt.gz");
    let mut text = String::new();
    let packed = flate2::read::GzDecoder::new(std::fs::File::open(golden).unwrap());
    std::io::Read::read_to_string(&mut { packed }, &mut text).unwrap();
    let row = |kind: &str, label: &str| {
        let head = format!("{kind}\t{label}\t");
        let found = text.lines().find_map(|line| line.strip_prefix(&head));
        found.unwrap().replace("\\t", "\t").replace("\\n", "\n")
    };
    let dir = std::env::temp_dir().join(format!("replay-table-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let vcf = dir.join("in.vcf").display().to_string();
    let out = dir.join("out.table").display().to_string();
    std::fs::write(&vcf, row("input", "records")).unwrap();
    for (label, fields) in [
        ("missing-is-an-error", ["-F", "POS", "-F", "ZZ"]),
        ("missing-before-the-genotypes", ["-ASF", "ZZ", "-GF", "GT"]),
        ("missing-after-a-count", ["-F", "HET", "-F", "ZZ"]),
    ] {
        let mut arguments = vec!["VariantsToTable", "-V", &vcf, "-O", &out];
        arguments.extend(fields);
        arguments.extend(["--error-if-missing-data", "true"]);
        let expected = row("error", label);
        let (_, message) = expected.split_once(':').unwrap();
        assert_eq!(refusal(&arguments), (2, message.to_string()), "{label}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
