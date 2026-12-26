//! What the joint callers make of a GVCF no golden holds, each answer the one GATK 4.7.0.0 gave for
//! the same files.

/// A one-sample GVCF over two contigs of 60 bases, a line of its body replaced.
fn gvcf(from: &str, to: &str) -> String {
    let body = "chr1\t10\t.\tA\t<NON_REF>\t.\t.\tEND=19\tGT:DP:GQ:MIN_DP:PL\t0/0:20:60:20:0,60,700\n\
        chr1\t20\t.\tA\tT,<NON_REF>\t500.6\t.\tDP=30;MLEAC=1,0;MLEAF=0.500,0.00;RAW_MQandDP=108000,30\tGT:AD:DP:GQ:PL:SB\t0/1:15,15,0:30:99:508,0,508,553,553,1106:8,7,8,7\n\
        chr2\t5\t.\tA\t<NON_REF>\t.\t.\tEND=30\tGT:DP:GQ:MIN_DP:PL\t0/0:20:60:20:0,60,700\n";
    assert!(body.contains(from), "{from}");
    format!(
        "##fileformat=VCFv4.2\n\
         ##ALT=<ID=NON_REF,Description=\"Any\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"MIN_DP\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n\
         ##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"SB\">\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"END\">\n\
         ##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"MLEAC\">\n\
         ##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"MLEAF\">\n\
         ##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"MQ\">\n\
         ##contig=<ID=chr1,length=60>\n##contig=<ID=chr2,length=60>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n{}",
        body.replacen(from, to, 1)
    )
}

struct Dir(std::path::PathBuf);

impl Dir {
    fn new(test: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("gatk-cli-joint-callers-{test}"));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a scratch directory");
        let dir = Dir(dir);
        let bases = "A".repeat(60);
        dir.write("ref.fasta", &format!(">chr1\n{bases}\n>chr2\n{bases}\n"));
        dir.write(
            "ref.fasta.fai",
            "chr1\t60\t6\t60\t61\nchr2\t60\t73\t60\t61\n",
        );
        dir.write(
            "ref.dict",
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:60\n@SQ\tSN:chr2\tLN:60\n",
        );
        dir
    }

    fn write(&self, name: &str, text: &str) -> String {
        let path = self.0.join(name);
        std::fs::write(&path, text).expect("a file");
        path.to_string_lossy().into_owned()
    }

    /// The tool over `input`: its exit code, its standard error and the records it wrote.
    fn run(&self, tool: &str, input: &str, extra: &[&str]) -> (i32, String, Vec<String>) {
        let output = self.0.join("out.vcf").to_string_lossy().into_owned();
        let _ = std::fs::remove_file(&output);
        let reference = self.0.join("ref.fasta").to_string_lossy().into_owned();
        let mut args = vec![tool, "-V", input, "-R", &reference, "-O", &output];
        args.extend(extra);
        let args: Vec<String> = args.into_iter().map(String::from).collect();
        let outcome = gatk_cli::run(&args);
        let written = std::fs::read_to_string(&output).unwrap_or_default();
        let records = written.lines().filter(|line| !line.starts_with('#'));
        (
            outcome.status,
            outcome.stderr,
            records.map(str::to_string).collect(),
        )
    }
}

/// A site under the floor is written with the genotypes it was read with, a missing last field and
/// all: nothing looked at them.
#[test]
fn a_kept_site_under_the_floor_keeps_its_genotypes_text() {
    let dir = Dir::new("floor");
    let input = under_the_floor(&dir);
    let (status, stderr, records) = dir.run("GnarlyGenotyper", &input, &["--keep-all-sites"]);
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(
        records[1],
        "chr1\t20\t.\tA\tT,<NON_REF>\t.\tLowQual\tAC_adj=0;DP=30;MQ=60.00;QUALapprox=10;VarDP=30\t\
         GT:AD:DP:GQ:PL:SB\t0/1:15,15,0:30:99:508,0,508,553,553,1106:."
    );
}

/// The database keeps such a site's genotypes too, under a header without samples: as the text a
/// workspace streams, or as the FORMAT column alone once `BCF2Codec` has read them.
#[test]
fn the_database_keeps_the_genotypes_of_a_site_under_the_floor() {
    let dir = Dir::new("floor-db");
    let input = under_the_floor(&dir);
    let indexed = gatk_cli::run(&["IndexFeatureFile", "-I", &input].map(String::from));
    assert_eq!(indexed.status, 0, "{}", indexed.stderr);
    let workspace = dir.0.join("ws").to_string_lossy().into_owned();
    let import = [
        "GenomicsDBImport",
        "-V",
        &input,
        "-L",
        "chr1",
        "--genomicsdb-workspace-path",
        &workspace,
    ];
    let imported = gatk_cli::run(&import.map(String::from));
    assert_eq!(imported.status, 0, "{}", imported.stderr);
    let database = dir.0.join("db.vcf").to_string_lossy().into_owned();
    for (codec, genotypes) in [
        (
            "false",
            "GT:AD:GQ:PL:DP\t0/1:15,15,0:99:508,0,508,553,553,1106:30",
        ),
        ("true", "GT:AD:DP:GQ:PL"),
    ] {
        let extra = [
            "--output-db",
            &database,
            "--genomicsdb-use-bcf-codec",
            codec,
        ];
        let gendb = format!("gendb://{workspace}");
        let (status, stderr, _) = dir.run("GnarlyGenotyper", &gendb, &extra);
        assert_eq!(status, 0, "{stderr}");
        let written = std::fs::read_to_string(&database).expect("the database");
        let site = written.lines().find(|line| line.starts_with("chr1\t20"));
        let columns = site.expect("the site").splitn(9, '\t').last();
        assert_eq!(columns, Some(genotypes), "{codec}");
    }
    // The spanning query reaches the site, which starts in neither interval.
    let outside =
        "--merge-input-intervals -L chr1:1-5 -L chr1:30-40 --variant-output-filtering STARTS_IN";
    let mut extra = vec!["--output-db", &database];
    extra.extend(outside.split(' '));
    let (status, stderr, _) = dir.run("GnarlyGenotyper", &format!("gendb://{workspace}"), &extra);
    assert_eq!(status, 0, "{stderr}");
    let written = std::fs::read_to_string(&database).expect("the database");
    assert!(
        written.lines().all(|line| line.starts_with('#')),
        "{written}"
    );
}

/// [`gvcf`] with its variant under GnarlyGenotyper's floor, and the fields the tool asks of one.
fn under_the_floor(dir: &Dir) -> String {
    let called = "500.6\t.\tDP=30;MLEAC=1,0;MLEAF=0.500,0.00;RAW_MQandDP=108000,30\tGT:AD:DP:GQ:PL:SB\t0/1:15,15,0:30:99:508,0,508,553,553,1106:8,7,8,7";
    let under = ".\t.\tDP=30;QUALapprox=10;RAW_MQandDP=108000,30;VarDP=30\tGT:AD:DP:GQ:PL:SB\t0/1:15,15,0:30:99:508,0,508,553,553,1106:.";
    let declared = "##INFO=<ID=QUALapprox,Number=1,Type=Integer,Description=\"QUAL\">\n\
        ##INFO=<ID=RAW_MQandDP,";
    let text = gvcf(called, under).replace("##INFO=<ID=RAW_MQandDP,", declared);
    let vardp = "##INFO=<ID=VarDP,Number=1,Type=Integer,Description=\"DP\">\n##contig=<ID=chr1,";
    dir.write("floor.g.vcf", &text.replace("##contig=<ID=chr1,", vardp))
}

const TOOLS: [&str; 4] = [
    "GenotypeGVCFs",
    "ReblockGVCF",
    "CombineGVCFs",
    "GnarlyGenotyper",
];

/// A line the codec refuses is `TribbleException`'s, exit 3, whatever the tool.
#[test]
fn a_malformed_line_is_the_codecs_exception() {
    let dir = Dir::new("line");
    for (name, from, to, message) in [
        (
            "pos",
            "chr2\t5\t",
            "chr2\tx5\t",
            "x5 is not a valid start position in the VCF format",
        ),
        (
            "end",
            "END=30",
            "END=zz",
            "the END value in the INFO field is not valid",
        ),
        (
            "ref",
            "chr2\t5\t.\tA",
            "chr2\t5\t.\tZ",
            "unparsable vcf record with allele Z",
        ),
    ] {
        let input = dir.write(&format!("{name}.vcf"), &gvcf(from, to));
        let expected = format!(
            "htsjdk.tribble.TribbleException: The provided VCF file is malformed at approximately \
             line number 20: {message}, for input source: {input}"
        );
        for tool in TOOLS {
            let (status, stderr, _) = dir.run(tool, &input, &[]);
            assert_eq!(status, 3, "{tool} {name}: {stderr}");
            assert!(stderr.contains(&expected), "{tool} {name}: {stderr}");
        }
    }
}

/// Genotypes are read at the first look: raw where GenotypeGVCFs looks, wrapped by the
/// `MultiVariantWalker`s, never in a site GnarlyGenotyper does not call.
#[test]
fn malformed_genotypes_are_refused_by_the_tool_that_looks() {
    let dir = Dir::new("genotypes");
    let wrapped = "GATKException: Exception thrown at chr2:5 [VC ";
    for (name, from, to, raw) in [
        ("none", "END=30", "END=30", ""),
        (
            "allele",
            "END=30\tGT:DP:GQ:MIN_DP:PL\t0/0",
            "END=30\tGT:DP:GQ:MIN_DP:PL\t0/5",
            "htsjdk.tribble.TribbleException$InternalCodecException: The allele with index 5 is \
             not defined in the REF/ALT columns in the record",
        ),
        (
            "depth",
            "END=30\tGT:DP:GQ:MIN_DP:PL\t0/0:20",
            "END=30\tGT:DP:GQ:MIN_DP:PL\t0/0:99999999999",
            "java.lang.NumberFormatException: For input string: \"99999999999\"",
        ),
    ] {
        let input = dir.write(&format!("{name}.vcf"), &gvcf(from, to));
        for (tool, message) in [
            ("GenotypeGVCFs", raw),
            ("ReblockGVCF", if raw.is_empty() { "" } else { wrapped }),
            ("GnarlyGenotyper", ""),
        ] {
            let (status, stderr, _) = dir.run(tool, &input, &[]);
            let expected = if message.is_empty() { 0 } else { 3 };
            assert_eq!(status, expected, "{tool} {name}: {stderr}");
            assert!(stderr.contains(message), "{tool} {name}: {stderr}");
        }
    }
}

/// `new SimpleInterval(variant)`, which every walker by variant makes, inert block or not; and
/// the reference's bases, which GenotypeGVCFs and CombineGVCFs ask for.
#[test]
fn a_record_off_the_contigs_is_refused_by_variant() {
    let dir = Dir::new("interval");
    let input = dir.write("low.vcf", &gvcf("END=30", "END=4"));
    for tool in TOOLS {
        let (status, stderr, _) = dir.run(tool, &input, &[]);
        assert_eq!(status, 3, "{tool}: {stderr}");
        let expected = "IllegalArgumentException: Invalid interval. Contig:chr2 start:5 end:4";
        assert!(stderr.contains(expected), "{tool}: {stderr}");
    }
    let input = dir.write("contig.vcf", &gvcf("chr2\t5", "chrZ\t5"));
    for tool in ["GenotypeGVCFs", "CombineGVCFs"] {
        let (status, stderr, _) = dir.run(tool, &input, &[]);
        assert_eq!(status, 2, "{tool}: {stderr}");
        let expected = "Given reference file does not have data at the requested contig(chrZ)!";
        assert!(stderr.contains(expected), "{tool}: {stderr}");
    }
}

/// By locus the traversal is the reference's contigs, queried by the index: a block that runs past
/// its contig stops with it, and a contig the reference lacks is not visited.
#[test]
fn all_sites_stay_on_the_references_contigs() {
    let dir = Dir::new("locus");
    let input = dir.write("bare.vcf", &gvcf("END=30", "END=30"));
    let (status, stderr, _) = dir.run("GenotypeGVCFs", &input, &["-all-sites"]);
    assert_eq!(status, 2, "{stderr}");
    let expected = "must support random access to enable queries by interval";
    assert!(stderr.contains(expected), "{stderr}");
    for (name, from, to, rows, last) in [
        ("past", "END=30", "END=99999999", 11 + 56, "chr2\t60\t"),
        ("contig", "chr2\t5", "chrZ\t5", 11, "chr1\t20\t"),
    ] {
        let input = dir.write(&format!("{name}.vcf"), &gvcf(from, to));
        let index = ["IndexFeatureFile", "-I", &input].map(String::from);
        assert_eq!(gatk_cli::run(&index).status, 0);
        let (status, stderr, records) = dir.run("GenotypeGVCFs", &input, &["-all-sites"]);
        assert_eq!(status, 0, "{stderr}");
        assert_eq!(records.len(), rows, "{name}");
        assert!(records[rows - 1].starts_with(last), "{name}");
    }
}
