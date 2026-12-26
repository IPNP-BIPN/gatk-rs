//! A tool that looks at no genotype writes the genotype columns as the file had them.
//!
//! htsjdk keeps the columns as text until something asks for a genotype, and its writer copies the
//! text: `05` stays `05`, the FORMAT order stays the input's, and neither an FT the header does not
//! declare nor a sample with too many fields is refused. The lines expected here are GATK
//! 4.7.0.0's, measured on this file.

const HEADER: &str = "##fileformat=VCFv4.2
##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"x\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"x\">
##contig=<ID=chr20,length=64444167>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
";

/// Each record's INFO as written, and its genotype columns.
const RECORDS: [(&str, &str); 4] = [
    (
        "DP=5;ExcessHet=60.0",
        "GT:GQ:DP:PL\t0/1:05:3:10,0,20\t./.:.:.:.",
    ),
    ("ExcessHet=1.0", "GT:GQ:DP\t0/1:99:3\t0|1"),
    ("ExcessHet=1.0", "GT:GQ:FT\t0/1:07:LowGQ\t0/1:99:."),
    ("ExcessHet=1.0", "GT:GQ\t0/7:zz:1:2\t0/1:99:."),
];

fn record(index: usize, filter: &str) -> String {
    let (info, genotypes) = RECORDS[index];
    let position = 100_010 + 10 * index;
    format!("chr20\t{position}\t.\tA\tC\t50\t{filter}\t{info}\t{genotypes}")
}

fn run(tool: &str, arguments: &[&str]) -> gatk_cli::Outcome {
    // The tests run at once: a directory for each run.
    static RUNS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let run = RUNS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "gatk-cli-genotypes-copied-{}-{run}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let lines: Vec<String> = (0..RECORDS.len()).map(|index| record(index, ".")).collect();
    std::fs::write(path("in.vcf"), format!("{HEADER}{}\n", lines.join("\n"))).expect("the input");
    let arguments: Vec<String> = std::iter::once(tool)
        .chain(arguments.iter().copied())
        .map(|argument| match argument {
            "IN" => path("in.vcf"),
            "OUT" => path("out.vcf"),
            argument => argument.to_string(),
        })
        .collect();
    let mut outcome = gatk_cli::run(&arguments);
    outcome.stdout = std::fs::read_to_string(path("out.vcf")).unwrap_or_default();
    let _ = std::fs::remove_dir_all(&dir);
    outcome
}

fn written(tool: &str, arguments: &[&str]) -> Vec<String> {
    let outcome = run(tool, arguments);
    assert_eq!(outcome.status, 0, "{tool}: {}", outcome.stderr);
    let lines = outcome.stdout.lines();
    lines
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

const WALKER: [&str; 6] = [
    "-V",
    "IN",
    "-O",
    "OUT",
    "--create-output-variant-index",
    "false",
];

#[test]
fn a_record_is_copied_with_the_columns_it_had() {
    let whole: Vec<String> = (0..4).map(|index| record(index, ".")).collect();
    assert_eq!(written("SelectVariants", &WALKER), whole);
    assert_eq!(written("RemoveNearbyIndels", &WALKER), whole);
    let picard = ["-I", "IN", "-O", "OUT", "--CREATE_INDEX", "false"];
    assert_eq!(written("MergeVcfs", &picard), whole);
    let mut unindexed = picard.to_vec();
    unindexed.extend(["--REQUIRE_INDEX", "false"]);
    assert_eq!(written("VcfFormatConverter", &unindexed), whole);
}

#[test]
fn a_site_expression_reads_no_genotype() {
    let mut filtration = WALKER.to_vec();
    filtration.extend(["--filter-expression", "ExcessHet > 54.69"]);
    filtration.extend(["--filter-name", "EH"]);
    let filtered: Vec<String> = ["EH", "PASS", "PASS", "PASS"]
        .iter()
        .enumerate()
        .map(|(index, filter)| record(index, filter))
        .collect();
    assert_eq!(written("VariantFiltration", &filtration), filtered);
    let mut selection = WALKER.to_vec();
    selection.extend(["-select", "ExcessHet < 50.0"]);
    let selected: Vec<String> = (1..4).map(|index| record(index, ".")).collect();
    assert_eq!(written("SelectVariants", &selection), selected);
}

#[test]
fn a_genotype_asked_for_is_parsed_and_refused() {
    let mut subset = WALKER.to_vec();
    subset.extend(["-sn", "A"]);
    let outcome = run("SelectVariants", &subset);
    assert_ne!(outcome.status, 0);
    assert!(
        outcome.stderr.contains("There are too many keys"),
        "{}",
        outcome.stderr
    );
}
