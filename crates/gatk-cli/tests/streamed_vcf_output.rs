//! What a VCF read and written as its records come has in common with one held whole: a `.bcf`
//! output is BCF, an empty element of an INFO list is `.` (decision 0056), a genotype the codec
//! refuses is refused though nobody asked for it, and `--mask` takes any file with features.

const INPUT: &str = "##fileformat=VCFv4.2\n\
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n\
##INFO=<ID=EMP,Number=.,Type=String,Description=\"e\">\n\
##contig=<ID=chr1,length=1000>\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t10\t.\tA\tC\t50\t.\tDP=3;EMP=a,,b\n\
chr1\t20\t.\tA\tC\t50\t.\tDP=9;EMP=a,b\n";

/// VariantFiltration over [`INPUT`], written to a file of this name.
fn filtered(name: &str) -> Vec<u8> {
    let dir = std::env::temp_dir().join(format!("gatk-cli-streamed-vcf-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    std::fs::write(dir.join("in.vcf"), INPUT).expect("the input");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let args = [
        "VariantFiltration",
        "-V",
        &path("in.vcf"),
        "--filter-expression",
        "DP < 5",
        "--filter-name",
        "low",
        "-O",
        &path(name),
    ]
    .map(str::to_string);
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    assert!(
        !std::fs::read_dir(&dir)
            .expect("the directory")
            .any(|file| file
                .expect("a file")
                .file_name()
                .to_string_lossy()
                .contains("partial")),
        "a partial file is left"
    );
    std::fs::read(dir.join(name)).expect("the output")
}

#[test]
fn a_bcf_output_is_bcf() {
    assert!(filtered("out.bcf").starts_with(b"BCF\x02"));
}

#[test]
fn an_empty_list_element_is_written_as_missing() {
    let text = String::from_utf8(filtered("out.vcf")).expect("text");
    let infos: Vec<&str> = (text.lines())
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').nth(7).expect("an INFO"))
        .collect();
    assert_eq!(infos, ["DP=3;EMP=a,.,b", "DP=9;EMP=a,b"]);
}

/// A fresh directory, and the path of a name in it.
fn scratch(name: &str) -> impl Fn(&str) -> String {
    let dir = std::env::temp_dir().join(format!("gatk-cli-streamed-vcf-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    std::fs::write(dir.join("in.vcf"), INPUT).expect("the input");
    move |name| dir.join(name).to_string_lossy().to_string()
}

fn run(args: &[&str]) -> (i32, String) {
    let args: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
    let outcome = gatk_cli::run(&args);
    (outcome.status, outcome.stderr)
}

/// The columns of a VCF's records.
fn columns(path: &str) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(path).unwrap_or_default();
    let records = text.lines().filter(|line| !line.starts_with('#'));
    records
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect()
}

/// Two samples and two records, the second at `position` with this genotype.
fn genotyped(samples: &str, position: i32, genotype: &str) -> String {
    format!(
        "##fileformat=VCFv4.2\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
         ##contig=<ID=chr1,length=1000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n\
         chr1\t10\t.\tA\tC\t50\t.\t.\tGT\t0/1\t0/1\n\
         chr1\t{position}\t.\tA\tC\t50\t.\t.\tGT\t{genotype}\t0/1\n"
    )
}

/// htsjdk parses the genotypes as it reads when the samples are not in alphabetical order, and
/// leaves them unread otherwise. The record is one a tool asks for, or lies between two it does.
#[test]
fn a_bad_genotype_is_refused_where_the_samples_are_unsorted() {
    let path = scratch("bad-genotype");
    let (input, bad, out) = (path("in.vcf"), path("bad.vcf"), path("out.vcf"));
    for position in [15, 20] {
        for (samples, status) in [("b\ta", 3), ("a\tb", 0)] {
            std::fs::write(&bad, genotyped(samples, position, "0/7")).expect("an input");
            assert_eq!(run(&["IndexFeatureFile", "-I", &bad]).0, 0);
            for (args, source) in [
                (&["MakeSitesOnlyVcf", "-I", &bad][..], "file://"),
                (&["SelectVariants", "-V", &input, "--concordance", &bad], ""),
                (&["VariantAnnotator", "-V", &input, "--dbsnp", &bad], ""),
                (
                    &[
                        "VariantFiltration",
                        "-V",
                        &input,
                        "--mask",
                        &bad,
                        "--mask-name",
                        "M",
                    ],
                    "",
                ),
            ] {
                let (ran, stderr) = run(&[args, &["-O", &out]].concat());
                let tool = args[0];
                assert_eq!(ran, status, "{tool} {samples} {position}: {stderr}");
                let refusal = format!(
                    "htsjdk.tribble.TribbleException$InternalCodecException: The allele with \
                     index 7 is not defined in the REF/ALT columns in the record, for input \
                     source: {source}{bad}\n"
                );
                assert_eq!(stderr.contains(&refusal), status == 3, "{tool}: {stderr}");
                if tool == "MakeSitesOnlyVcf" && status == 0 {
                    let widths: Vec<usize> = columns(&out).iter().map(Vec::len).collect();
                    assert_eq!(widths, [8, 8]);
                }
            }
        }
    }
}

/// `--warn-on-errors` keeps going past what the validation finds, and not past a genotype that
/// cannot be built.
#[test]
fn a_negative_allele_index_ends_a_validation_that_only_warns() {
    let path = scratch("negative-index");
    let bad = path("bad.vcf");
    for samples in ["b\ta", "a\tb"] {
        std::fs::write(&bad, genotyped(samples, 20, "0/-1")).expect("an input");
        let (status, stderr) = run(&["ValidateVariants", "-V", &bad, "--warn-on-errors"]);
        assert_eq!(status, 3, "{samples}: {stderr}");
        let refusal = "java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 2";
        assert!(stderr.contains(refusal), "{samples}: {stderr}");
    }
}
