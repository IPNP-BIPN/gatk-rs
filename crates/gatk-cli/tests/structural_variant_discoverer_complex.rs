//! `StructuralVariantDiscoverer` on contigs that align as complex events.
//!
//! GATK's walker runs the classes of `SvDiscoverFromLocalAssemblyContigAlignmentsSpark` and writes
//! one list, which is that tool's `merged_simple.vcf`: the recorded run of the Spark tool on
//! `sv_assembly.bam` is what the walker must write from the same contigs sorted by name.

use gatk_corpus as corpus;

fn records(vcf: &[u8]) -> Vec<String> {
    String::from_utf8_lossy(vcf)
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

#[test]
fn complex_contigs_are_interpreted_as_the_spark_tool_does() {
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/spark_walkers.txt.gz"),
    );
    let recorded = |prefix: &str| {
        let line = golden.lines().find_map(|line| line.strip_prefix(prefix));
        corpus::decode_base64(line.unwrap_or_else(|| panic!("the golden has {prefix}")))
    };
    let dir = std::env::temp_dir().join("gatk-cli-svd-complex");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).display().to_string();
    for name in [
        "sv_assembly.bam",
        "sv_contigs.fasta",
        "sv_contigs.fasta.fai",
        "sv_contigs.dict",
    ] {
        std::fs::write(path(name), recorded(&format!("input\t{name}\t"))).expect("a fixture");
    }
    let run = |arguments: &[&str]| {
        let arguments: Vec<String> = arguments.iter().map(|text| text.to_string()).collect();
        let ran = gatk_cli::run(&arguments);
        assert_eq!(ran.status, 0, "{arguments:?}: {}", ran.stderr);
    };
    let (contigs, sorted, called) = (path("sv_assembly.bam"), path("by_name.bam"), path("o.vcf"));
    run(&[
        "SortSamSpark",
        "-I",
        &contigs,
        "-O",
        &sorted,
        "-SO",
        "queryname",
    ]);
    run(&[
        "StructuralVariantDiscoverer",
        "-I",
        &sorted,
        "-R",
        &path("sv_contigs.fasta"),
        "--outputVCFName",
        &called,
    ]);
    let expected = records(&recorded("file\tassembly\tassembled_s_merged_simple.vcf\t"));
    assert!(
        expected.iter().any(|line| line.contains("CPX_EVENT=")),
        "a record that comes from a complex event"
    );
    assert_eq!(records(&std::fs::read(&called).expect("a VCF")), expected);
}
