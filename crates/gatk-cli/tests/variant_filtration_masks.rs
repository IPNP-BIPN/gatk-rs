//! `VariantFiltration --mask` over a file of each format of features, against GATK 4.7.0.0.
//!
//! Golden from `tools/readfilter-conformance/VariantFiltrationDump.java`: the masks, and the FILTER
//! column GATK writes under each.

use gatk_corpus as corpus;

fn unescape(text: &str) -> String {
    text.replace("\\n", "\n").replace("\\t", "\t")
}

#[test]
fn a_mask_of_each_format_filters_what_the_reference_filters() {
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/variant_filtration.txt.gz"),
    );
    let dir = std::env::temp_dir().join(format!("gatk-rs-mask-kinds-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).to_string_lossy().into_owned();
    let run = |line: &[&str]| {
        let line: Vec<String> = line.iter().map(|word| word.to_string()).collect();
        gatk_cli::run(&line)
    };
    let records = (golden.lines())
        .find_map(|line| line.strip_prefix("input\trecords\t"))
        .expect("the records");
    std::fs::write(path("in.vcf"), unescape(records)).unwrap();
    let filters = |vcf: &str| -> Vec<String> {
        let records = vcf.lines().filter(|line| !line.starts_with('#'));
        let column = |line: &str| line.split('\t').nth(6).unwrap_or_default().to_string();
        records.map(column).collect()
    };

    let mut formats = 0;
    for row in golden
        .lines()
        .filter_map(|line| line.strip_prefix("maskfile\t"))
    {
        let (format, text) = row.split_once('\t').expect("a mask");
        let (mask, output) = (path(&format!("kind.{format}")), path("out.vcf"));
        std::fs::write(&mask, unescape(text)).unwrap();
        // The port's own index, or none where its IndexFeatureFile does not take the format.
        let indexed = run(&["IndexFeatureFile", "-I", &mask]).status == 0;
        let line = ["VariantFiltration", "-V", &path("in.vcf"), "-O", &output];
        let ended = run(&[&line[..], &["--mask", &mask, "--mask-name", "m"]].concat());
        let expected: Vec<String> = (golden.lines())
            .filter_map(|line| line.strip_prefix(&format!("vcfline\tkind-{format}\t")))
            .map(unescape)
            .collect();
        assert!(!expected.is_empty(), "GATK takes a mask in {format}");
        if indexed {
            assert_eq!(ended.status, 0, "{format}: {}", ended.stderr);
            let written = std::fs::read_to_string(&output).unwrap();
            assert_eq!(filters(&written), filters(&expected.join("\n")), "{format}");
            formats += 1;
        } else {
            assert_ne!(ended.status, 0, "{format} has no index to be read by");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(formats >= 5, "{formats} formats");
}
