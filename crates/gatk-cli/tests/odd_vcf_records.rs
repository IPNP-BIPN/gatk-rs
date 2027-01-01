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

/// The reference and the walk's dictionary are asked for the contig of the record they are at; the
/// messages are read in the Java.
#[test]
fn a_contig_the_reference_or_the_truth_lacks_is_refused() {
    let known = vcf("known-contig", &[GOOD]);
    let input = vcf("unknown-contig", &[GOOD, &GOOD.replace("chr1", "chr2")]);
    let past = vcf("past-the-contig", &[GOOD, LATER]);
    let fasta = format!("{known}.fasta");
    std::fs::write(&fasta, format!(">chr1\n{}\n", "A".repeat(500))).expect("a reference");
    std::fs::write(format!("{fasta}.fai"), "chr1\t500\t6\t500\t501\n").expect("its index");
    let dictionary = fasta.replace(".fasta", ".dict");
    std::fs::write(dictionary, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n").expect("a dictionary");
    let output = format!("{input}.out");
    let annotate = [
        "VariantAnnotator",
        "-R",
        &fasta,
        "--disable-sequence-dictionary-validation",
        "-O",
        &output,
        "-V",
    ];
    for (input, expected, what) in [
        (
            &input,
            2,
            "Contig chr2 not present in the sequence dictionary [chr1]",
        ),
        (
            &past,
            3,
            "htsjdk.samtools.SAMException: Query asks for data past end of contig. Query contig \
             chr1 start:900 stop:900 contigLength:500",
        ),
    ] {
        let (status, stderr) = run(&[&annotate[..], &[input.as_str()]].concat());
        assert_eq!(status, expected, "{stderr}");
        assert!(stderr.contains(what), "{stderr}");
    }
    // Reads that know one contig, asked at a site of another.
    let reads = format!("{input}.sam");
    std::fs::write(
        &reads,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000\n@RG\tID:r\tSM:A\n",
    )
    .expect("reads");
    let mixing = ["-I", &reads, "-O", &output];
    let (status, stderr) = run(&line("CalculateMixingFractions", "-V", &input, &mixing));
    assert_eq!(status, 2, "{stderr}");
    let unknown = "Contig chr2 not present in reads sequence dictionary";
    assert!(stderr.contains(unknown), "{stderr}");
    let summary = ["--evaluation", &input, "--summary", &output];
    let longer = vcf("known-contig-longer", &[GOOD, LATER]);
    let (status, stderr) = run(&line("Concordance", "--truth", &longer, &summary));
    assert_eq!(status, 3, "{stderr}");
    assert!(
        stderr.contains("java.lang.NullPointerException"),
        "{stderr}"
    );
}

/// Sorted samples' genotypes are parsed when a tool looks at them, and the codec is by then at the
/// record after: the refusal gives its line, and quotes its columns.
#[test]
fn a_late_refusal_is_where_the_reader_is() {
    let bad = "chr1\t20\t.\tA\tC\t50\t.\tDP=5\tGT:DP\t0/1:3:4\n";
    let refusal = |line: usize, values: &str| {
        format!(
            "htsjdk.tribble.TribbleException: The provided VCF file is malformed at approximately \
             line number {line}: There are too many keys for the sample A, keys = GT:DP\t{values}"
        )
    };
    let last = refusal(9, "0/1:3:4, values = 20");
    let before = refusal(10, "0/1:3, values = 900");
    for (case, after, expected) in [("late-last", "", last), ("late", LATER, before)] {
        let input = vcf(case, &[GOOD, bad, after]);
        let output = format!("{input}.out.vcf");
        let (status, stderr) = run(&line("FixVcfHeader", "-I", &input, &["-O", &output]));
        assert_eq!(status, 3, "{stderr}");
        assert!(stderr.contains(&expected), "{stderr}");
    }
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
    let few = "htsjdk.tribble.TribbleException: Line 8: there aren't enough columns for line ";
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
        ("\n", format!("{few} (we expected 9 tokens, and saw 1 )")),
        // Its last column is not to be taken for the start of the next line.
        (
            "chr1\t20\t.\tA\tC\t50\n",
            format!("{few}chr1\t20\t.\tA\tC\t50 (we expected 9 tokens, and saw 6 )"),
        ),
    ];
    let whole = vcf("whole", &[GOOD]);
    for (at, (record, what)) in refused.iter().enumerate() {
        let input = vcf(&format!("refused{at}"), &[]);
        let later = good.replace("\t10\t", "\t900\t");
        let text = HEADER.replace("\tA\n", "\tb\ta\n") + good + record + &later;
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
        let fasta = format!("{input}.fasta");
        std::fs::write(&fasta, format!(">chr1\n{}\n", "A".repeat(1000))).expect("a reference");
        std::fs::write(format!("{fasta}.fai"), "chr1\t1000\t6\t1000\t1001\n").expect("its index");
        let dictionary = fasta.replace(".fasta", ".dict");
        std::fs::write(dictionary, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("a dictionary");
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
            &[
                "CountFalsePositives",
                "--disable-sequence-dictionary-validation",
                "-V",
                &input,
                "-R",
                &fasta,
                "-L",
                "chr1",
                "-O",
                &output,
            ],
        ] {
            // A query passes over a record that ends before the contig begins.
            if case == "zero" && args[0] == "CountFalsePositives" {
                continue;
            }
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

/// `trimAlleles` cuts the REF of a symbolic deletion down to its first base, and the record keeps
/// an `END` that is no longer its own.
#[test]
fn a_subset_whose_end_no_longer_fits_is_refused() {
    let input = vcf("trimmed-end", &[]);
    let record = "chr1\t100\t.\tACG\t<DEL>\t50\t.\tEND=200\tGT\t0/1\t0/0\n";
    let text = HEADER.replace("\tA\n", "\tA\tB\n") + record;
    std::fs::write(&input, text).expect("the input");
    let output = format!("{input}.out.vcf");
    let (status, stderr) = run(&line(
        "SelectVariants",
        "-V",
        &input,
        &["-sn", "A", "-O", &output],
    ));
    assert_eq!(status, 3, "{stderr}");
    let expected = "htsjdk.tribble.TribbleException: Badly formed variant context at location \
                    chr1:100; getEnd() was 100 but this VariantContext contains an END key with \
                    value 200";
    assert!(stderr.contains(expected), "{stderr}");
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
    let input = vcf("undeclared-key", &[record]);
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

/// GATK 4.7.0.0's words on a haploid genotype. The rest is by reading: unused alternates taken
/// from a call without alleles, and a split record, which is none when it keeps the stop of a
/// deletion without its `END`.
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
    let uncalled = vcf("uncalled", &["chr1\t10\t.\tA\tC\t50\t.\tDP=5\tDP\t3\n"]);
    let output = format!("{uncalled}.out.vcf");
    let (status, stderr) = run(&[
        "SelectVariants",
        "-V",
        &uncalled,
        "--remove-unused-alternates",
        "-O",
        &output,
    ]);
    assert_eq!(status, 3, "{stderr}");
    assert!(
        stderr.contains(
            "java.lang.IllegalArgumentException: numAlleles and ploidy must both exceed 0, but \
             they are numAlleles: 1, ploidy: 0"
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

/// A record of another contig than the one asked for does not parse. GATK never decodes it, so each
/// tool ends as if it were not there, whether the port streams its records or holds them; a record
/// that a query meets is refused, and by the tabix reader before the codec when its position is no
/// number.
#[test]
fn a_record_no_query_meets_is_not_refused() {
    let dir = std::env::temp_dir().join("gatk-cli-odd-vcf-other-contig");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let bases = "A".repeat(1000);
    for (name, text) in [
        (
            "ref.fasta",
            &format!(">chr1\n{bases}\n>chr2\n{bases}\n")[..],
        ),
        (
            "ref.fasta.fai",
            "chr1\t1000\t6\t1000\t1001\nchr2\t1000\t1013\t1000\t1001\n",
        ),
        (
            "ref.dict",
            "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n",
        ),
    ] {
        std::fs::write(path(name), text).expect("the reference");
    }
    let header = HEADER.replace(
        "length=1000000>",
        "length=1000>\n##contig=<ID=chr2,length=1000>\n\
         ##ALT=<ID=NON_REF,Description=\"x\">\n\
         ##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"x\">",
    );
    // The index is the one of the file whose lines all parse, each as long as what replaces it.
    let written = |name: &str, records: &str, (good, bad): (&str, &str)| {
        let input = path(name);
        for records in [records, &records.replace(good, bad)] {
            let text = format!("{header}{records}");
            let bytes = if name.ends_with(".gz") {
                let level = gatk_engine::bgzf::HTSJDK_COMPRESSION_LEVEL;
                gatk_engine::bgzf::compress(text.as_bytes(), level).expect("compressed")
            } else {
                text.into_bytes()
            };
            std::fs::write(&input, bytes).expect("the input");
            if records.contains(good) {
                let (status, stderr) = run(&["IndexFeatureFile", "-I", &input]);
                assert_eq!(status, 0, "{stderr}");
            }
        }
        input
    };
    let other = "chr2\t100\t.\tA\tC\t51\t.\tDP=5\tGT:DP\t0/1:3\n";
    let sites = format!("{GOOD}{LATER}{other}");
    let sites = written("sites.vcf", &sites, ("\t51\t", "\t5x\t"));
    let block = "chr1\t10\t.\tA\tC,<NON_REF>\t50\t.\tDP=5\tGT:DP:PL\t0/1:3:50,0,50,60,60,99\n";
    let gvcf = format!("{block}{other}");
    let gvcf = written("one.g.vcf", &gvcf, ("\t51\t", "\t5x\t"));
    let (reference, out) = (path("ref.fasta"), path("out.vcf"));
    let records = |path: &str| -> Vec<String> {
        let text = std::fs::read_to_string(path).unwrap_or_default();
        let records = text.lines().filter(|line| !line.starts_with('#'));
        records.map(str::to_string).collect()
    };

    let filter = ["VariantFiltration", "-V", &sites, "-O", &out, "-L", "chr1"];
    let cluster = ["--cluster-size", "2", "--cluster-window-size", "10"];
    let (status, stderr) = run(&[&filter[..], &cluster].concat());
    assert_eq!(status, 0, "{stderr}");
    assert_eq!(records(&out).len(), 2);
    // A SNP's neighbours are asked of the input, by its index.
    let unindexed = path("unindexed.vcf");
    std::fs::write(&unindexed, format!("{header}{GOOD}{LATER}")).expect("the input");
    let filter = ["VariantFiltration", "-V", &unindexed, "-O", &out];
    let (status, stderr) = run(&[&filter[..], &cluster].concat());
    assert_eq!(status, 2, "{stderr}");
    let refusal = "must support random access to enable queries by interval";
    assert!(stderr.contains(refusal), "{stderr}");

    let fasta = path("out.fasta");
    let alternate = ["FastaAlternateReferenceMaker", "-R", &reference, "-V"];
    let (status, stderr) = run(&[&alternate[..], &[&sites, "-O", &fasta, "-L", "chr1"]].concat());
    assert_eq!(status, 0, "{stderr}");
    let changed = std::fs::read_to_string(&fasta).expect("the output");
    assert_eq!(changed.matches('C').count(), 2, "{changed}");

    // In shards the port holds the records; without them it streams.
    for more in [&["--max-variants-per-shard", "5"][..], &[]] {
        let combine = ["CombineGVCFs", "-R", &reference, "-V", &gvcf, "-L", "chr1"];
        let (status, stderr) = run(&[&combine[..], &["-O", &out], more].concat());
        assert_eq!(status, 0, "{more:?}: {stderr}");
    }

    let genotype = ["GenotypeGVCFs", "-R", &reference, "-V", &sites, "-O", &out];
    let (status, stderr) = run(&[&genotype[..], &["-L", "chr1"]].concat());
    assert_eq!(status, 0, "{stderr}");

    for (name, message) in [
        (
            "met.vcf",
            "htsjdk.tribble.TribbleException: The provided VCF file is malformed at approximately \
             line number 12: 9x0 is not a valid start position in the VCF format, for input source: ",
        ),
        (
            "met.vcf.gz",
            "java.lang.NumberFormatException: For input string: \"9x0\"",
        ),
    ] {
        let met = format!("{GOOD}{LATER}{other}");
        let met = written(name, &met, ("\t900\t", "\t9x0\t"));
        for tool in ["CountVariants", "SelectVariants"] {
            let (status, stderr) = run(&[tool, "-V", &met, "-L", "chr1", "-O", &out]);
            assert_eq!(status, 3, "{tool} {name}: {stderr}");
            assert!(stderr.contains(message), "{tool} {name}: {stderr}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `FastaAlternateReferenceMaker` queries its variants at every base, whatever the intervals.
#[test]
fn the_alternate_reference_maker_wants_an_index() {
    let input = vcf("no-index", &[GOOD]);
    std::fs::remove_file(format!("{input}.idx")).expect("its index");
    let fasta = input.replace(".vcf", ".fasta");
    let bases = "A".repeat(40);
    std::fs::write(&fasta, format!(">chr1\n{bases}\n")).expect("the reference");
    std::fs::write(format!("{fasta}.fai"), "chr1\t40\t6\t40\t41\n").expect("its index");
    let dictionary = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:40\n";
    std::fs::write(input.replace(".vcf", ".dict"), dictionary).expect("its dictionary");
    let output = input.replace(".vcf", ".out.fasta");
    let (status, stderr) = run(&[
        "FastaAlternateReferenceMaker",
        "-R",
        &fasta,
        "-V",
        &input,
        "-O",
        &output,
        "--disable-sequence-dictionary-validation",
    ]);
    assert_eq!(status, 2, "{stderr}");
    let refusal = format!(
        "Input {input} must support random access to enable queries by interval. If it's a file, \
         please index it using the bundled tool IndexFeatureFile"
    );
    assert!(stderr.contains(&refusal), "{stderr}");
}

/// Java's `GZIPInputStream`, by which a Picard tool reads a `.vcf.gz` that has no tabix index,
/// takes a gzip that is not in blocks.
#[test]
fn a_picard_tool_reads_a_plain_gzip() {
    use std::io::Write;
    let plain = vcf("gzip", &[GOOD, LATER]);
    let gz = format!("{plain}.gz");
    let file = std::fs::File::create(&gz).expect("the gzip");
    let mut encoder = flate2::write::GzEncoder::new(file, flate2::Compression::default());
    (encoder.write_all(&std::fs::read(&plain).expect("the input"))).expect("compressed");
    encoder.finish().expect("compressed");
    let output = |input: &str, name: &str| format!("{input}.{name}");
    let written = |input: &str| -> Vec<Vec<u8>> {
        let (sites, list) = (output(input, "sites.vcf"), output(input, "interval_list"));
        let (snps, indels) = (output(input, "snps.vcf"), output(input, "indels.vcf"));
        for args in [
            &["MakeSitesOnlyVcf", "-I", input, "-O", &sites][..],
            &["VcfToIntervalList", "-I", input, "-O", &list],
            &[
                "SplitVcfs",
                "-I",
                input,
                "--SNP_OUTPUT",
                &snps,
                "--INDEL_OUTPUT",
                &indels,
            ],
        ] {
            let (status, stderr) = run(args);
            assert_eq!(status, 0, "{args:?}: {stderr}");
        }
        let read = |path: &String| std::fs::read(path).expect("the output");
        [sites, list, snps, indels].iter().map(read).collect()
    };
    assert_eq!(written(&gz), written(&plain));
}

/// Where the features of a `-L` file lie is checked as a typed interval is, and the `a;b` of GATK 3
/// is refused before a file is looked for.
#[test]
fn an_interval_off_its_contig_or_in_the_legacy_syntax_is_refused() {
    let input = vcf("intervals-driving", &[GOOD, LATER]);
    let past = vcf(
        "intervals-past",
        &[GOOD, &GOOD.replace("\t10\t", "\t2000000\t")],
    );
    for (intervals, expected, what) in [
        (
            past.as_str(),
            2,
            "Badly formed genome unclippedLoc: Parameters to GenomeLocParser are incorrect:The \
             genome loc coordinates 2000000-2000000 exceed the contig size (1000000)",
        ),
        (
            "chr1:1-10;chr1:20-30",
            1,
            "Argument -L chr1:1-10;chr1:20-30 has a bad value: The legacy -L",
        ),
    ] {
        let (status, stderr) = run(&["CountVariants", "-V", &input, "-L", intervals]);
        assert_eq!(status, expected, "{stderr}");
        assert!(stderr.contains(what), "{stderr}");
    }
}

/// `UpdateVCFSequenceDictionary` compares the input with the dictionary it is to write, `--replace`
/// or not.
#[test]
fn a_dictionary_that_is_not_the_records_does_not_replace_theirs() {
    let input = vcf("another-dictionary", &[GOOD]);
    let dictionary = format!("{input}.dict");
    std::fs::write(&dictionary, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n").expect("a dictionary");
    let output = format!("{input}.out.vcf");
    let update = [
        "--source-dictionary",
        &dictionary,
        "--replace",
        "-O",
        &output,
    ];
    let (status, stderr) = run(&line("UpdateVCFSequenceDictionary", "-V", &input, &update));
    assert_eq!(status, 2, "{stderr}");
    let refusal =
        "Input files best available and features have incompatible contigs: Found contigs \
                   with the same name but different lengths";
    assert!(stderr.contains(refusal), "{stderr}");
}

/// Three Picard tools give the writer the header their reader made, which knows the file's version.
#[test]
fn picard_does_not_write_the_header_of_a_vcf_4_3() {
    let input = vcf("version-4-3", &[GOOD]);
    let text = std::fs::read_to_string(&input).expect("the input");
    std::fs::write(&input, text.replace("VCFv4.2", "VCFv4.3")).expect("the input");
    let output = format!("{input}.out.vcf");
    let (status, stderr) = run(&["FilterVcf", "-I", &input, "-O", &output]);
    assert_eq!(status, 3, "{stderr}");
    let refusal =
        "java.lang.IllegalArgumentException: Writing VCF version VCF4_3 is not implemented";
    assert!(stderr.contains(refusal), "{stderr}");
    let (status, stderr) = run(&["SortVcf", "-I", &input, "-O", &output]);
    assert_eq!(status, 0, "{stderr}");
}

/// A `GATKPath` and a `FeatureInput` take a `file:` URI; the header keeps the text typed.
#[test]
fn a_file_uri_is_the_path_it_names() {
    let input = vcf("a file uri", &[GOOD, LATER]);
    let output = format!("{input}.out.vcf");
    let uri = |path: &str| format!("file://{}", path.replace(' ', "%20"));
    let mask = ["--mask", &uri(&input), "--mask-name", "M", "-O"].map(str::to_string);
    let mut args = vec![
        "VariantFiltration".to_string(),
        "-V".to_string(),
        uri(&input),
    ];
    args.extend(mask);
    args.push(uri(&output));
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let (status, stderr) = run(&args);
    assert_eq!(status, 0, "{stderr}");
    let written = std::fs::read_to_string(&output).expect("the output");
    assert_eq!(written.matches("\tM\t").count(), 2, "{written}");
    let typed = format!("--output {}", uri(&output));
    assert!(written.contains(&typed), "{written}");
    assert!(std::path::Path::new(&format!("{output}.idx")).exists());

    // `-L` and `PrintVariantsSpark`'s input are Strings, of which GATK makes such a path.
    let bed = format!("{input}.bed");
    std::fs::write(&bed, "chr1\t5\t15\n").expect("the intervals");
    let index = run(&["IndexFeatureFile", "-I", &input]);
    assert_eq!(index.0, 0, "{}", index.1);
    let sites = format!("{input}.sites.vcf");
    let made = run(&["MakeSitesOnlyVcf", "-I", &input, "-O", &sites]);
    assert_eq!(made.0, 0, "{}", made.1);
    let (bed, input, sites) = (uri(&bed), uri(&input), uri(&sites));
    for (args, records) in [
        (&["SelectVariants", "-V", &input, "-L", &bed][..], 1),
        (&["PrintVariantsSpark", "-V", &sites], 2),
    ] {
        let (status, stderr) = run(&[args, &["-O", &output]].concat());
        assert_eq!(status, 0, "{stderr}");
        let written = std::fs::read_to_string(&output).expect("the output");
        let written = written.lines().filter(|line| !line.starts_with('#'));
        assert_eq!(written.count(), records, "{}", args[0]);
    }
}

/// A record that is skipped keeps its genotypes unread, whatever they hold.
#[test]
fn a_table_reads_the_genotypes_of_its_rows() {
    let bad = "chr1\t20\t.\tA\tC\t50\tlow\tDP=5\tGT:DP\t7/1:3\n";
    let input = vcf("table-of-genotypes", &[GOOD, bad, LATER]);
    let output = format!("{input}.table");
    let args = [
        "VariantsToTable",
        "-V",
        &input,
        "-F",
        "POS",
        "-GF",
        "GT",
        "-O",
        &output,
    ];
    let (status, stderr) = run(&args);
    assert_eq!(status, 0, "{stderr}");
    let written = std::fs::read_to_string(&output).expect("the table");
    assert_eq!(written, "POS\tA.GT\n10\tA/C\n900\tA/C\n");
    let (status, stderr) = run(&[&args[..], &["--show-filtered"]].concat());
    assert_eq!(status, 3, "{stderr}");
    let expected =
        "TribbleException$InternalCodecException: The allele with index 7 is not defined";
    assert!(stderr.contains(expected), "{stderr}");
}

/// `SelectVariants.apply` makes its no-calls before the expressions that follow the subset, which
/// see the counts they leave.
#[test]
fn an_expression_sees_the_no_calls_of_filtered_genotypes() {
    let filtered = "chr1\t10\t.\tA\tC\t50\t.\tDP=5;AC=1;AN=2\tGT:FT:DP\t0/1:low:3\n";
    let called = LATER.replace("DP=5\t", "DP=5;AC=1;AN=2\t");
    let input = vcf("no-calls-first", &[filtered, &called]);
    let output = format!("{input}.out.vcf");
    let more = ["-select", "AN == 2", "--lenient", "-O", &output];
    for (no_calls, expected) in [(&[][..], 2), (&["--set-filtered-gt-to-nocall"], 1)] {
        let args = [&line("SelectVariants", "-V", &input, &more)[..], no_calls].concat();
        let (status, stderr) = run(&args);
        assert_eq!(status, 0, "{stderr}");
        let written = std::fs::read_to_string(&output).expect("the output");
        let records = written.lines().filter(|line| !line.starts_with('#'));
        assert_eq!(records.count(), expected, "{no_calls:?}: {written}");
    }
}

/// An interval file that is not there, and a file that is none.
#[test]
fn a_file_of_no_intervals_is_refused_in_gatks_words() {
    let input = vcf("no-intervals", &[GOOD]);
    let text = format!("{input}.txt");
    std::fs::write(&text, "chr1:1-10\n").expect("a file");
    let missing = format!("{input}.intervals");
    let neither = format!(
        "Couldn't read file {text}. Error was: The file {text} exists, but does not contain \
         Features (ie., is not in a supported Feature file format such as vcf, bcf, bed, or \
         interval_list), and does not have one of the supported interval file extensions ([.list, \
         .intervals]). Please rename your file with the appropriate extension. If {text} is NOT \
         supposed to be a file, please move or rename the file at location {text}"
    );
    let gone = format!(
        "Couldn't read file file://{missing}. Error was: The interval file does not exist."
    );
    for (intervals, expected) in [(&text, neither), (&missing, gone)] {
        let (status, stderr) = run(&["CountVariants", "-V", &input, "-L", intervals]);
        assert_eq!(status, 2, "{stderr}");
        assert!(stderr.contains(&expected), "{stderr}");
    }
}

/// `--fully-decode` writes each value again as the header declares it, and refuses one that is not
/// so; `--lenient` leaves the count of the values out of it. A plain run copies them.
#[test]
fn a_fully_decoded_record_is_written_as_it_is_declared() {
    let info = "##INFO=<ID=QD,Number=1,Type=Float,Description=\"x\">\n\
                ##FORMAT=<ID=XF,Number=1,Type=Float,Description=\"x\">\n##contig";
    let record = "chr1\t10\t.\tA\tC\t50\t.\tINFO\tGT:XF\t0/1:5f\n";
    let input = vcf("fully-decoded", &[GOOD]);
    let output = format!("{input}.out.vcf");
    let (plain, lenient) = (
        &["--fully-decode"][..],
        &["--fully-decode", "--lenient"][..],
    );
    let invalid = "htsjdk.tribble.TribbleException$InvalidHeader: Your input file has a malformed \
                   header: Discordant field size detected for field DP at chr1:10.  Field had 2 \
                   values but the header says this should have 1 values";
    for (value, more, expected) in [
        ("QD=5d;DP=+5", &[][..], Ok("DP=+5;QD=5d\tGT:XF\t0/1:5f")),
        ("QD=5d;DP=+5", plain, Ok("DP=5;QD=5.00\tGT:XF\t0/1:5.00")),
        ("QD=1e3", plain, Ok("QD=1000.00\tGT:XF\t0/1:5.00")),
        ("DP=1,2", plain, Err(invalid)),
        ("DP=1,2", lenient, Ok("DP=1,2\tGT:XF\t0/1:5.00")),
        ("DP=0x5", lenient, Err("DP")),
    ] {
        let text = HEADER.replacen("##contig", info, 1) + &record.replace("INFO", value);
        std::fs::write(&input, text).expect("the input");
        let run = run(&[&["SelectVariants", "-V", &input, "-O", &output], more].concat());
        assert_eq!(
            run.0,
            if expected.is_ok() { 0 } else { 3 },
            "{value}: {}",
            run.1
        );
        match expected {
            Ok(fields) => {
                let written = std::fs::read_to_string(&output).expect("the output");
                assert!(written.ends_with(&format!("\t{fields}\n")), "{written}");
            }
            Err(message) => assert!(run.1.contains(message), "{}", run.1),
        }
    }
}

/// Of two faults the walk names the one it meets first: what the tool refuses of a record, unless
/// the reader has met a line that does not parse by then, one record ahead, or two under `-L`.
#[test]
fn the_first_of_two_faults_is_the_one_refused() {
    let output = std::env::temp_dir().join("gatk-cli-odd-vcf-two-faults.table");
    let output = output.to_string_lossy();
    let missing = (2, "Missing field DP in vc");
    let unread = (3, "unparsable vcf record with allele X");
    for (between, whole, queried) in [
        (2, missing, missing),
        (1, missing, unread),
        (0, unread, unread),
    ] {
        let mut records = vec![GOOD.replace("DP=5", "AC=1")];
        records.extend((0..between).map(|at| GOOD.replace("\t10\t", &format!("\t{}\t", 20 + at))));
        let sound = [records.concat(), LATER.to_string()].concat();
        // The index is that of the file whose lines all parse.
        let input = vcf(&format!("two-faults-{between}"), &[&sound]);
        let text = format!("{HEADER}{}", sound.replace("\t900\t.\tA", "\t900\t.\tX"));
        std::fs::write(&input, text).expect("the input");
        for (more, (status, message)) in [(&[][..], whole), (&["-L", "chr1"], queried)] {
            let table = ["VariantsToTable", "-V", &input, "-F", "DP", "-O", &output];
            let (ended, stderr) = run(&[&table[..], &["--error-if-missing-data"], more].concat());
            assert_eq!(ended, status, "{between} {more:?}: {stderr}");
            assert!(stderr.contains(message), "{between} {more:?}: {stderr}");
        }
    }
}

/// A filter's name is the user's, and the first record it is put on refuses one VCF cannot hold.
#[test]
fn a_filter_name_no_record_takes_is_refused() {
    let input = vcf("filter-name", &[GOOD]);
    let output = format!("{input}.out.vcf");
    let run = |name, expression| {
        let line = ["VariantFiltration", "-V", &input, "-O", &output];
        let filter = ["--filter-name", name, "--filter-expression", expression];
        run(&[&line[..], &filter].concat())
    };
    for name in ["low q", "a;b", ""] {
        let (status, told) = run(name, "DP > 1");
        let expected = format!(
            "java.lang.IllegalStateException: Filter '{name}' contains an illegal character. It \
             must conform to the regex ;'^[!-:<-~]+$"
        );
        assert!(status == 3 && told.contains(&expected), "{status} {told}");
        assert_eq!(run(name, "DP > 9").0, 0, "put on no record");
    }
}

/// Without a reference the contigs written are the best dictionary's, not lines without a length.
#[test]
fn an_annotated_file_has_the_lengths_of_the_dictionary_given() {
    let input = vcf("no-length", &[GOOD]);
    let text = std::fs::read_to_string(&input).expect("the input");
    let start = text.find("##contig=<ID=chr1").expect("a contig");
    let end = start + text[start..].find('\n').expect("its end");
    let line = &text[start..end];
    let bare = text.replacen(line, "##contig=<ID=chr1>", 1);
    std::fs::write(&input, bare).expect("the input");
    let (dictionary, output) = (format!("{input}.dict"), format!("{input}.out.vcf"));
    std::fs::write(&dictionary, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:7777\n").expect("the dictionary");
    let named = ["--sequence-dictionary", &dictionary];
    let run = run(&[
        &["VariantAnnotator", "-V", &input, "-O", &output][..],
        &named,
    ]
    .concat());
    assert_eq!(run.0, 0, "{}", run.1);
    let written = std::fs::read_to_string(&output).expect("the output");
    assert!(
        written.contains("##contig=<ID=chr1,length=7777>\n"),
        "{written}"
    );
}
