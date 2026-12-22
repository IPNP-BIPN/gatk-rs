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

#[test]
fn an_undeclared_key_is_an_illegal_state() {
    let input = vcf(
        "undeclared",
        &["chr1\t10\t.\tA\tC\t50\t.\tYY=5\tGT:DP\t0/1:3\n"],
    );
    let (status, stderr) = run(&[
        "SelectVariants",
        "-V",
        &input,
        "-O",
        &format!("{input}.out.vcf"),
    ]);
    assert_eq!(status, 3);
    assert!(
        stderr.contains(
            "java.lang.IllegalStateException: Key YY found in VariantContext field INFO at \
             chr1:10 but this key isn't defined in the VCFHeader."
        ),
        "{stderr}"
    );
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
