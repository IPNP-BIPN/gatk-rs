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
