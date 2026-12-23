//! Records the codec, the writer or a check refuses, and what the tool says of them: the messages
//! are GATK 4.7.0.0's, measured, and so are the exit codes asked for.

const HEADER: &str = "##fileformat=VCFv4.2
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"mine\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##contig=<ID=chr1,length=1000000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA
";
const GOOD: &str = "chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\n";
const LATER: &str = "chr1\t900\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\n";

fn run(args: &[&str]) -> (i32, String) {
    let args: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
    let outcome = gatk_cli::run(&args);
    (outcome.status, outcome.stderr)
}

/// The path of `case.vcf`, which holds `records` and has its index.
fn vcf(case: &str, records: &[&str]) -> String {
    let dir = std::env::temp_dir().join("gatk-cli-odd-vcf-records");
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = dir
        .join(format!("{case}.vcf"))
        .to_string_lossy()
        .to_string();
    std::fs::write(&path, format!("{HEADER}{}", records.concat())).expect("the input");
    run(&["IndexFeatureFile", "-I", &path]);
    path
}

#[test]
fn a_malformed_record_of_a_track_is_refused_between_the_driving_records() {
    let driving = vcf("driving", &[GOOD, LATER]);
    let track = vcf(
        "track",
        &["chr1\t500\t.\tA\tR\t50\t.\tDP=5\tGT:DP\t0/1:3\n", LATER],
    );
    // An index of a file the codec refuses cannot be made; the tool only asks that there is one.
    std::fs::copy(format!("{driving}.idx"), format!("{track}.idx")).expect("an index");
    let output = format!("{track}.out.vcf");
    let (status, stderr) = run(&[
        "SelectVariants",
        "-V",
        &driving,
        "--discordance",
        &track,
        "-O",
        &output,
    ]);
    assert_ne!(status, 0);
    assert!(
        stderr.contains("unparsable vcf record with allele R"),
        "{stderr}"
    );
}

/// The command line `tool` `flag` `input` `more`.
fn line<'a>(tool: &'a str, flag: &'a str, input: &'a str, more: &[&'a str]) -> Vec<&'a str> {
    [&[tool, flag, input][..], more].concat()
}

/// The samples are not in order, so the genotypes are parsed at the read. Every tool adds to its
/// codec's words the file as it opened it: GATK's as it is given, Picard's as a URI.
#[test]
fn every_tool_words_a_refused_record_as_its_reader_does() {
    let good = "chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\t0/1:3\n";
    let malformed = "htsjdk.tribble.TribbleException: The provided VCF file is malformed at \
                     approximately line number 9: ";
    let refused = [
        (
            "chr1\t20\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t7/1:3\t0/1:3\n",
            "htsjdk.tribble.TribbleException$InternalCodecException: The allele with index 7 is \
             not defined in the REF/ALT columns in the record"
                .to_string(),
        ),
        (
            "chr1\t20\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\n",
            format!(
                "{malformed}there are 1 genotypes while the header requires that 2 genotypes be \
                 present for all records at chr1:20"
            ),
        ),
        (
            "chr1\t20\t.\tA\tC\t50x\t.\tDP=5\tGT:DP\t0/1:3\t0/1:3\n",
            "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing \
             LineIteratorImpl(SynchronousLineReader) just after record at: chr1:10-10"
                .to_string(),
        ),
        (
            "chr1\t3000000000\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\t0/1:3\n",
            format!("{malformed}3000000000 is not a valid start position in the VCF format"),
        ),
        (
            "chr1\t20\t.\tA\tC\t50\t.\tEND=3000000000\tGT:DP\t0/1:3\t0/1:3\n",
            format!("{malformed}the END value in the INFO field is not valid"),
        ),
    ];
    let whole = vcf("whole", &[GOOD]);
    for (at, (record, what)) in refused.iter().enumerate() {
        let input = vcf(&format!("refused{at}"), &[]);
        let text = HEADER.replace("\tA\n", "\tb\ta\n") + good + record;
        std::fs::write(&input, text).expect("the input");
        let output = format!("{input}.out.vcf");
        let list = format!("{input}.interval_list");
        let source = ["--source-dictionary", &whole, "--replace", "-O", &output];
        let walkers = [
            line("CountVariants", "-V", &input, &[]),
            line("ValidateVariants", "-V", &input, &[]),
            line(
                "VariantsToTable",
                "-V",
                &input,
                &["-F", "POS", "-O", &output],
            ),
            line("SelectVariants", "-V", &input, &["-O", &output]),
            line("VariantFiltration", "-V", &input, &["-O", &output]),
            line(
                "RemoveNearbyIndels",
                "-V",
                &input,
                &["--min-indel-spacing", "5", "-O", &output],
            ),
            line("UpdateVCFSequenceDictionary", "-V", &input, &source),
            line("CountVariants", "-V", &whole, &["-L", &input]),
        ];
        let tools = [
            line("SortVcf", "-I", &input, &["-O", &output]),
            line("MergeVcfs", "-I", &input, &["-O", &output]),
            line("FixVcfHeader", "-I", &input, &["-O", &output]),
            line("FilterVcf", "-I", &input, &["-O", &output]),
            line("MakeSitesOnlyVcf", "-I", &input, &["-O", &output]),
            line("VcfToIntervalList", "-I", &input, &["-O", &list]),
            line(
                "VcfFormatConverter",
                "-I",
                &input,
                &["--REQUIRE_INDEX", "false", "-O", &output],
            ),
            line(
                "SplitVcfs",
                "-I",
                &input,
                &["--SNP_OUTPUT", &output, "--INDEL_OUTPUT", &list],
            ),
            line(
                "UpdateVcfSequenceDictionary",
                "-I",
                &input,
                &["-SD", &whole, "-O", &output],
            ),
        ];
        let sources = [input.clone(), format!("file://{input}")];
        for (tools, source) in [&walkers[..], &tools[..]].into_iter().zip(sources) {
            for args in tools {
                let (status, stderr) = run(args);
                let expected = format!("{what}, for input source: {source}");
                assert!(
                    status == 3 && stderr.contains(&expected),
                    "{args:?} {status}: {stderr}"
                );
            }
        }
    }
}

#[test]
fn a_walker_refuses_a_record_that_is_no_interval() {
    for (case, record, span) in [
        (
            "zero",
            "chr1\t0\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3\n",
            "start:0 end:0",
        ),
        (
            "back",
            "chr1\t20\t.\tA\tC\t50\t.\tEND=15\tGT:DP\t0/1:3\n",
            "start:20 end:15",
        ),
    ] {
        let input = vcf(case, &[record, LATER]);
        let output = format!("{input}.out.vcf");
        for args in [
            &["CountVariants", "-V", &input][..],
            &["VariantsToTable", "-V", &input, "-F", "POS", "-O", &output],
            &["SelectVariants", "-V", &input, "-O", &output],
            &[
                "RemoveNearbyIndels",
                "-V",
                &input,
                "--min-indel-spacing",
                "5",
                "-O",
                &output,
            ],
        ] {
            let (status, stderr) = run(args);
            let expected =
                format!("java.lang.IllegalArgumentException: Invalid interval. Contig:chr1 {span}");
            assert!(
                status == 3 && stderr.contains(&expected),
                "{args:?} {status}: {stderr}"
            );
        }
    }
}

/// Genotypes are read where a tool asks for them, and `split` drops the empty names at the end.
#[test]
fn a_record_no_tool_looks_into_is_counted() {
    let input = vcf(
        "counted",
        &[
            "chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t7/1:3\n",
            "chr1\t20\t.\tA\tC\t50\tq;\tDP=5\tGT:DP\t0/1:3\n",
        ],
    );
    let output = format!("{input}.count");
    let (status, stderr) = run(&["CountVariants", "-V", &input, "-O", &output]);
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(std::fs::read_to_string(&output).expect("the count"), "2");
}

#[test]
fn a_file_of_other_features_is_no_variant_file() {
    let input = vcf("other", &[]).replace(".vcf", ".bed");
    std::fs::write(&input, "chr1\t0\t10\n").expect("the input");
    let (status, stderr) = run(&["CountVariants", "-V", &input]);
    let expected = format!(
        "File file://{input} is of the wrong type. It should contain Features of type \
         VariantContext, but instead contains Features of type(s): [BEDFeature]"
    );
    assert!(
        status == 2 && stderr.contains(&expected),
        "{status}: {stderr}"
    );
}

#[test]
fn an_undeclared_key_is_an_illegal_state_unless_lenient() {
    let record = "chr1\t10\t.\tA\tC\t50\t.\tYY=5\tGT:DP\t0/1:3\n";
    let input = vcf("undeclared", &[record]);
    let output = format!("{input}.out.vcf");
    for tool in [
        &["SelectVariants"][..],
        &["RemoveNearbyIndels", "--min-indel-spacing", "10"],
        &["CalculateGenotypePosteriors", "--skip-population-priors"],
        &[
            "UpdateVCFSequenceDictionary",
            "--source-dictionary",
            &input,
            "--replace",
        ],
    ] {
        let args = [tool, &["-V", &input, "-O", &output]].concat();
        let (status, stderr) = run(&args);
        let expected = "java.lang.IllegalStateException: Key YY found in VariantContext field \
                        INFO at chr1:10 but this key isn't defined in the VCFHeader.";
        assert!(
            status == 3 && stderr.contains(expected),
            "{args:?} {status}: {stderr}"
        );
        let (status, stderr) = run(&[&args[..], &["--lenient"]].concat());
        let written = std::fs::read_to_string(&output).expect("the output");
        assert!(
            status == 0 && written.contains("YY=5"),
            "{args:?} {status}: {stderr}"
        );
    }
}

#[test]
fn validate_variants_does_not_report_a_bad_number_in_a_sample() {
    let input = vcf(
        "number",
        &["chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:1.5\n"],
    );
    for extra in [&[][..], &["--warn-on-errors"]] {
        let mut args = vec!["ValidateVariants", "-V", &input];
        args.extend(extra);
        let (status, stderr) = run(&args);
        assert_eq!(status, 3);
        assert!(
            stderr.contains("java.lang.NumberFormatException: For input string: \"1.5\""),
            "{stderr}"
        );
    }
}

#[test]
fn validate_variants_meets_the_next_record_before_it_refuses_one() {
    let unused = "chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/0:3\n";
    let input = vcf(
        "ahead",
        &[unused, "chr1\t20\t.\tA\tR\t50\t.\tDP=5\tGT:DP\t0/1:3\n"],
    );
    let (_, stderr) = run(&["ValidateVariants", "-V", &input]);
    assert!(
        stderr.contains("unparsable vcf record with allele R"),
        "{stderr}"
    );
    let (_, stderr) = run(&["ValidateVariants", "-V", &vcf("alone", &[unused, LATER])]);
    assert!(stderr.contains("fails strict validation"), "{stderr}");
}

#[test]
fn the_inputs_own_count_line_stays_beside_the_standard_one() {
    let input = vcf("counts", &[GOOD]);
    let output = format!("{input}.out.vcf");
    let (status, stderr) = run(&["CalculateGenotypePosteriors", "-V", &input, "-O", &output]);
    assert_eq!(status, 0, "{stderr}");
    let text = std::fs::read_to_string(&output).expect("the output");
    let lines = text.lines().filter(|line| line.contains("<ID=AC,"));
    assert_eq!(lines.count(), 2, "{text}");
}

#[test]
fn filter_mutect_calls_writes_the_genotypes_it_read() {
    let dir = std::env::temp_dir().join("gatk-cli-odd-vcf-records-mutect");
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let file = |name: &str, text: &str| {
        let path = dir.join(name).to_string_lossy().to_string();
        std::fs::write(&path, text).expect("an input");
        path
    };
    let reference = file("r.fasta", &format!(">chr1\n{}\n", "ACGT".repeat(60)));
    file("r.fasta.fai", "chr1\t240\t6\t240\t241\n");
    file("r.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:240\n");
    let input = file(
        "calls.vcf",
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"x\">\n\
         ##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"x\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">\n\
         ##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=ECNT,Number=1,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=GERMQ,Number=1,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=MBQ,Number=R,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=MFRL,Number=R,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=MMQ,Number=R,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=MPOS,Number=A,Type=Integer,Description=\"x\">\n\
         ##INFO=<ID=POPAF,Number=A,Type=Float,Description=\"x\">\n\
         ##INFO=<ID=TLOD,Number=A,Type=Float,Description=\"x\">\n\
         ##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"x\">\n\
         ##contig=<ID=chr1,length=240>\n\
         ##tumor_sample=A\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n\
         chr1\t101\t.\tA\tC\t.\t.\tAS_SB_TABLE=12,13|3,3;DP=32;ECNT=1;MBQ=30,30;MFRL=373,370;\
         MMQ=60,60;MPOS=49;POPAF=7.30;TLOD=13.47\tGT:AD:AF:DP\t0/1:25,6:.:31\n",
    );
    file("calls.vcf.stats", "statistic\tvalue\ncallable\t1000000.0\n");
    let output = dir.join("out.vcf").to_string_lossy().to_string();
    let (status, stderr) = run(&[
        "FilterMutectCalls",
        "-R",
        &reference,
        "-V",
        &input,
        "-O",
        &output,
    ]);
    assert_eq!(status, 0, "{stderr}");
    let text = std::fs::read_to_string(&output).expect("the output");
    // AF is missing, so it leaves the FORMAT column.
    assert!(text.ends_with("\tGT:AD:DP\t0/1:25,6:31\n"), "{text}");
}

/// GATK 4.7.0.0's words on a haploid genotype. A split record that keeps the stop of a deletion
/// without its `END` is no record: by reading, and so is the text of the whole one.
#[test]
fn a_record_the_tool_has_no_answer_for_is_refused() {
    let haploid = vcf(
        "haploid",
        &["chr1\t10\t.\tA\tC\t50\t.\tDP=5\tGT:PL\t0:0,10\n"],
    );
    let output = format!("{haploid}.out.vcf");
    let (status, stderr) = run(&["CalculateGenotypePosteriors", "-V", &haploid, "-O", &output]);
    assert_eq!(status, 3, "{stderr}");
    assert!(
        stderr.contains(
            "java.lang.IllegalStateException: Genotype posteriors not yet implemented for ploidy \
             != 2"
        ),
        "{stderr}"
    );
    let fasta = haploid.replace(".vcf", ".fasta");
    let bases = "ACGT".repeat(10);
    for (path, text) in [
        (fasta.clone(), format!(">chr1\n{bases}\n")),
        (format!("{fasta}.fai"), "chr1\t40\t6\t40\t41\n".to_string()),
        (
            fasta.replace(".fasta", ".dict"),
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:40\n".to_string(),
        ),
    ] {
        std::fs::write(path, text).expect("the reference");
    }
    let split = |case: &str, alternates: &str, declared: &str| {
        let record = format!("chr1\t9\t.\tA\t{alternates}\t50\t.\tEND=30\tGT:DP\t0/1:3\n");
        let input = vcf(case, &[&record]);
        let text = std::fs::read_to_string(&input).expect("the input");
        let text = text.replacen("##contig", &format!("{declared}##contig"), 1);
        std::fs::write(&input, text).expect("the input");
        let output = format!("{input}.out.vcf");
        let (status, stderr) = run(&[
            "LeftAlignAndTrimVariants",
            "-R",
            &fasta,
            "-V",
            &input,
            "-O",
            &output,
            "--split-multi-allelics",
            "--disable-sequence-dictionary-validation",
        ]);
        (
            status,
            stderr,
            std::fs::read_to_string(output).unwrap_or_default(),
        )
    };
    let (status, stderr, _) = split("undeclared", "<DEL>", "");
    assert_eq!(status, 3, "{stderr}");
    assert!(
        stderr.contains(
            "java.lang.IllegalStateException: Key END found in VariantContext field INFO at \
             chr1:9 but this key isn't defined in the VCFHeader."
        ),
        "{stderr}"
    );
    let end = "##INFO=<ID=END,Number=1,Type=Integer,Description=\"x\">\n";
    let (status, stderr, written) = split("deletion", "<DEL>", end);
    assert_eq!(status, 0, "{stderr}");
    assert!(written.contains("\tA\t<DEL>\t50\t.\tEND=30\t"), "{written}");
    let (status, stderr, _) = split("deletion-or", "<DEL>,C", end);
    assert_eq!(status, 3, "{stderr}");
    assert!(
        stderr.contains(
            "java.lang.IllegalStateException: BUG: GenomeLoc chr1:9-30 has a size == 22 but the \
             variation reference allele has length 1 this = [VC Unknown @ chr1:9-30 Q50.00 of \
             type=SNP alleles=[A*, C]"
        ),
        "{stderr}"
    );
}
