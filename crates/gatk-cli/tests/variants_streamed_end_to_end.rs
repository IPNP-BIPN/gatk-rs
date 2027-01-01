//! Variant walkers that read their variants, and the resources they look up, a record at a time
//! where both were held.

fn gatk(arguments: &str) {
    let arguments: Vec<String> = arguments.split_whitespace().map(str::to_string).collect();
    let outcome = gatk_cli::run(&arguments);
    assert_eq!(outcome.status, 0, "{arguments:?}\n{}", outcome.stderr);
}

/// The path of a name in a fresh directory.
fn scratch(name: &str) -> impl Fn(&str) -> String {
    let dir = std::env::temp_dir().join(format!("gatk-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    move |name| dir.join(name).display().to_string()
}

/// An indexed VCF of `lines` and `contigs`, with what `record` gives after the ID of the sites
/// every 50 bases.
fn vcf(
    path: &str,
    lines: &str,
    columns: &str,
    contigs: [&str; 2],
    record: impl Fn(&str, usize) -> Option<String>,
) {
    let mut text = format!("##fileformat=VCFv4.2\n{lines}");
    for contig in contigs {
        text += &format!("##contig=<ID={contig},length=100000>\n");
    }
    text += &format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO{columns}\n");
    for contig in contigs {
        for position in (100..60_000).step_by(50) {
            if let Some(rest) = record(contig, position) {
                text += &format!("{contig}\t{position}\t.\t{rest}\n");
            }
        }
    }
    std::fs::write(path, text).expect("an input");
    gatk(&format!("IndexFeatureFile -I {path}"));
}

/// A resource whose contigs come in another order than the variants' cannot be read beside them
/// and is held, so it says what one that is read beside them has to answer.
#[test]
fn a_resource_read_beside_the_variants_answers_as_one_held() {
    let at = scratch("resource-lookup");
    let calls = at("calls.vcf");
    let lines = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n\
                 ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
                 ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n";
    let samples = "\tFORMAT\ta\tb";
    vcf(&calls, lines, samples, ["chr1", "chr2"], |_, position| {
        let (one, other) = (2 + position % 11, 3 + position % 7);
        Some(format!(
            "A\tG\t50\tPASS\tDP={}\tGT:AD\t0/1:20,{one}\t0/1:20,{other}",
            position % 97
        ))
    });
    for (resource, contigs) in [("beside", ["chr1", "chr2"]), ("held", ["chr2", "chr1"])] {
        let path = at(&format!("{resource}.resource.vcf"));
        let line = "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n";
        vcf(&path, line, "", contigs, |contig, position| {
            let shift = if contig == "chr2" { 50 } else { 0 };
            match (position + shift) % 350 {
                0 => Some("A\tG\t.\tPASS\tAF=0.4".to_string()),
                // Over the two calls after its own.
                100 => Some(format!("A{}\tA\t.\tPASS\tAF=0.3", "C".repeat(120))),
                250 => Some("A\tT\t.\tPASS\tAF=0.0001".to_string()),
                _ => None,
            }
        });
        let shared = format!(
            "-V {calls} --add-output-vcf-command-line false \
             --disable-sequence-dictionary-validation true"
        );
        gatk(&format!(
            "CreateSomaticPanelOfNormals {shared} --germline-resource {path} -O {}",
            at(&format!("{resource}.pon.vcf"))
        ));
        gatk(&format!(
            "ExtractVariantAnnotations {shared} -A DP --resource:known,training=true {path} \
             --resource-matching-strategy START_POSITION_AND_GIVEN_REPRESENTATION \
             --maximum-number-of-unlabeled-variants 40 --do-not-gzip-vcf-output true -O {}",
            at(resource)
        ));
    }
    for name in ["pon.vcf", "vcf", "annot.hdf5", "unlabeled.annot.hdf5"] {
        let [beside, held] = ["beside", "held"]
            .map(|side| std::fs::read(at(&format!("{side}.{name}"))).expect("an output"));
        assert!(beside == held, "{name}");
    }
    let records = |name: &str| {
        let text = std::fs::read_to_string(at(name)).expect("an output");
        text.lines().filter(|line| !line.starts_with('#')).count()
    };
    // Every seventh of the calls is a known one, and the resource takes some out of the panel.
    assert_eq!(records("beside.vcf"), 342);
    assert!((1..2 * 1198).contains(&records("beside.pon.vcf")));
    let _ = std::fs::remove_dir_all(at(""));
}

/// Both passes of `FilterFuncotations` take the variants of `-L` alone: the half of a compound
/// het pair that lies outside it does not count.
#[test]
fn two_passes_under_intervals_see_the_same_variants() {
    let at = scratch("two-passes");
    let lines = "##INFO=<ID=FUNCOTATION,Number=A,Type=String,Description=\"Functional annotation \
                 from the Funcotator tool.  Funcotation fields are: Gencode_19_hugoSymbol|\
                 Gencode_19_annotationTranscript|Gencode_19_variantClassification\">\n\
                 ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n";
    let write = |name: &str, reach: usize| {
        let contigs = ["chr1", "chr2"];
        vcf(
            &at(name),
            lines,
            "\tFORMAT\ta",
            contigs,
            |contig, position| {
                let gene = match position {
                    400 | 30_000 => "MUTYH",
                    500 | 20_000 => "ATP7B",
                    _ => "GENE",
                };
                (contig == "chr1" && position <= reach)
                    .then(|| format!("A\tG\t50\tPASS\tFUNCOTATION=[{gene}|TX|MISSENSE]\tGT\t0/1"))
            },
        );
    };
    write("whole.vcf", 60_000);
    write("cut.vcf", 20_000);
    let filtered = |name: &str, intervals: &str| {
        let output = at("filtered.vcf");
        gatk(&format!(
            "FilterFuncotations -V {} --ref-version b37 --allele-frequency-data-source exac \
             --add-output-vcf-command-line false -O {output} {intervals}",
            at(name)
        ));
        std::fs::read_to_string(output).expect("an output")
    };
    let expected = filtered("cut.vcf", "");
    assert!(filtered("whole.vcf", "-L chr1:1-20000") == expected);
    let flagged = |text: &str| text.matches("CLINSIG=AR").count();
    assert_eq!(flagged(&expected), 2);
    assert_eq!(flagged(&filtered("whole.vcf", "")), 4);
    let _ = std::fs::remove_dir_all(at(""));
}

/// Three tools that never look at a genotype write the samples' columns as they read them, whatever
/// is in them: GATK 4.7.0.0 was seen to do so with this file.
#[test]
fn sample_columns_nothing_reads_are_copied_unparsed() {
    let at = scratch("unparsed");
    let samples = [
        "GT:GQ:AD\t0/1:x:1,2\t1/1:07:3",
        "AD:GT\t1,q:0/1\t.:5/z",
        "GT:GQ\t0/1\t1/1:3:4:5",
    ];
    let mut calls = String::from(
        "##fileformat=VCFv4.2\n\
         ##ALT=<ID=DEL,Description=\"Deletion\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"END\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SVTYPE\">\n\
         ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SVLEN\">\n\
         ##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description=\"counts\">\n\
         ##INFO=<ID=SUM,Number=1,Type=Float,Description=\"a sum\">\n\
         ##INFO=<ID=FUNCOTATION,Number=A,Type=String,Description=\"Functional annotation from the \
         Funcotator tool.  Funcotation fields are: Gencode_19_hugoSymbol|\
         Gencode_19_annotationTranscript|Gencode_19_variantClassification\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##contig=<ID=chr1,length=100000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
    );
    for (start, samples) in [200, 400, 600].into_iter().zip(samples) {
        calls += &format!(
            "chr1\t{start}\t.\tA\t<DEL>\t50\tPASS\tEND={};SVTYPE=DEL;SVLEN=-100;\
             RAW_GT_COUNT=1,1,1;SUM=3;FUNCOTATION=[G|TX|MISSENSE]\t{samples}\n",
            start + 100
        );
    }
    std::fs::write(at("calls.vcf"), calls).expect("an input");
    std::fs::write(at("noncoding.bed"), "chr1\t150\t250\tENH\n").expect("an input");
    for (tool, added) in [
        (
            "CalculateAverageCombinedAnnotations -summed-annotation-to-divide SUM".to_string(),
            "AVERAGE_SUM=1.50",
        ),
        (
            format!("SVAnnotate --non-coding-bed {}", at("noncoding.bed")),
            "PREDICTED_NONCODING_BREAKPOINT=ENH",
        ),
        (
            "FilterFuncotations --ref-version b37 --allele-frequency-data-source exac".to_string(),
            "CLINSIG=NONE",
        ),
    ] {
        gatk(&format!(
            "{tool} -V {} -O {}",
            at("calls.vcf"),
            at("out.vcf")
        ));
        let written = std::fs::read_to_string(at("out.vcf")).expect("an output");
        let records: Vec<Vec<&str>> = (written.lines())
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.splitn(9, '\t').collect())
            .collect();
        assert!(records[0][7].contains(added), "{tool}");
        let copied: Vec<&str> = records.iter().map(|record| record[8]).collect();
        assert_eq!(copied, samples, "{tool}");
    }
    let _ = std::fs::remove_dir_all(at(""));
}

/// FilterFuncotations asks for the genotypes of a variant only when its gene is one of the
/// autosomal recessive ones, so those records alone are written with their FORMAT sorted, and refused when
/// malformed. The columns expected are GATK 4.7.0.0's, which finds no pair of hets under a reference
/// of several bases: it compares those as objects.
#[test]
fn filter_funcotations_reads_the_genotypes_of_recessive_genes_alone() {
    let at = scratch("recessive");
    let header = "##fileformat=VCFv4.2\n\
         ##INFO=<ID=FUNCOTATION,Number=A,Type=String,Description=\"Functional annotation from the \
         Funcotator tool.  Funcotation fields are: Gencode_19_hugoSymbol|\
         Gencode_19_annotationTranscript|Gencode_19_variantClassification\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n\
         ##contig=<ID=chr1,length=100000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";
    let run = |name: &str, records: &[(&str, &str, &str)]| {
        let mut calls = String::from(header);
        for (index, (alleles, gene, samples)) in records.iter().enumerate() {
            calls += &format!(
                "chr1\t{}\t.\t{alleles}\t50\tPASS\tFUNCOTATION=[{gene}|TX|MISSENSE]\t{samples}\n",
                100 * (index + 1)
            );
        }
        std::fs::write(at(name), calls).expect("an input");
        let arguments = format!(
            "FilterFuncotations --ref-version b37 --allele-frequency-data-source exac -V {} -O {}",
            at(name),
            at("out.vcf")
        );
        let arguments: Vec<String> = arguments.split_whitespace().map(str::to_string).collect();
        gatk_cli::run(&arguments)
    };
    let hets = "GT:GQ:AD\t0/1:9:1,2\t0/1:08:3,4";
    let sorted = "GT:AD:GQ\t0/1:1,2:9\t0/1:3,4:8";
    let malformed = "GT:GQ:AD\t0/1:x:1,2\t1/1:07:3";
    let done = run(
        "calls.vcf",
        &[
            ("AC\tA", "MUTYH", hets),
            ("AG\tA", "MUTYH", hets),
            ("A\tAT", "MUTYH", hets),
            ("A\tC", "G", hets),
            ("A\tC", "ATP7B", "GT:GQ:AD\t0/1:9:1,2\t1/1:07:3,4"),
            ("A\tC", "G", malformed),
        ],
    );
    assert_eq!(done.status, 0, "{}", done.stderr);
    let written = std::fs::read_to_string(at("out.vcf")).expect("an output");
    let found: Vec<(bool, &str)> = (written.lines())
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let samples = line.splitn(9, '\t').nth(8).expect("sample columns");
            (line.contains("CLINSIG=AR;"), samples)
        })
        .collect();
    let expected = [
        (false, sorted),
        (false, sorted),
        (true, sorted),
        (false, hets),
        (true, "GT:AD:GQ\t0/1:1,2:9\t1/1:3,4:7"),
        (false, malformed),
    ];
    assert_eq!(found, expected);

    let refused = run("refused.vcf", &[("A\tC", "MUTYH", malformed)]);
    assert_eq!(refused.status, 3);
    let message = "java.lang.NumberFormatException: For input string: \"x\"";
    assert!(refused.stderr.contains(message), "{}", refused.stderr);
    let _ = std::fs::remove_dir_all(at(""));
}

/// A run that starts again with its input read whole, the comparison at a record out of order and
/// the annotation where no data source is found, has its warnings in the log already.
#[test]
fn a_run_that_starts_again_logs_its_warnings_once() {
    let at = scratch("warnings");
    let calls = |name: &str, sites: [(usize, usize); 4]| {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             ##contig=<ID=chr1,length=1000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n",
        );
        for (position, quality) in sites {
            text += &format!("chr1\t{position}\t.\tA\tG\t{quality}\tPASS\t.\tGT\t0/1\t0/1\n");
        }
        std::fs::write(at(name), text).expect("an input");
    };
    calls("expected.vcf", [(100, 50), (200, 50), (300, 50), (400, 50)]);
    calls("actual.vcf", [(100, 50), (200, 90), (400, 50), (300, 50)]);
    let reference = format!(">chr1\n{}\n", "A".repeat(1000));
    for (name, text) in [
        ("ref.fasta", &reference[..]),
        ("ref.fasta.fai", "chr1\t1000\t6\t1000\t1001\n"),
        ("ref.dict", "@SQ\tSN:chr1\tLN:1000\n"),
        ("MANIFEST.txt", "Version: 1.8.hg38.20230908s\n"),
    ] {
        std::fs::write(at(name), text).expect("an input");
    }
    let annotation = format!(
        "Funcotator -V {} --ref-version hg38 --data-sources-path {} -O {} --output-file-format",
        at("expected.vcf"),
        at(""),
        at("annotated")
    );
    for (command, status, warning) in [
        (
            format!(
                "VCFComparator --warn-on-errors -V:expected {} -V:actual {}",
                at("expected.vcf"),
                at("actual.vcf")
            ),
            3,
            "WARN  VCFComparator - ***** At position chr1:200 qual scores differ by 40.0",
        ),
        (
            format!("{annotation} VCF"),
            2,
            "WARN  DataSourceUtils - Could not read MANIFEST.txt",
        ),
        (
            format!("{annotation} MAF"),
            2,
            "WARN  DataSourceUtils - Could not read MANIFEST.txt",
        ),
    ] {
        let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(command.split_whitespace())
            .args(["-R", &at("ref.fasta")])
            .output()
            .expect("the tool runs");
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.code(), Some(status), "{command}\n{log}");
        assert_eq!(log.matches(warning).count(), 1, "{command}\n{log}");
    }
    let _ = std::fs::remove_dir_all(at(""));
}
