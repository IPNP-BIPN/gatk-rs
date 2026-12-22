//! The SV call tools read, cluster and write a record at a time where the whole input used to be
//! held. A run under `-L` still holds it, so the two are compared over intervals that keep every
//! record. The input is longer than the batches the streamed runs write in, its calls overlap, and
//! two of the clusters stay open across a batch.

use std::path::Path;

fn gatk(arguments: &str) {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments.split_whitespace())
        .output()
        .expect("the tool runs");
    assert!(
        output.status.success(),
        "{arguments}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

/// Calls on two contigs, a few hundred bases apart, `shift` moving where each one ends.
fn calls(path: &Path, name: &str, count: usize, shift: usize) {
    let mut text = String::from("##fileformat=VCFv4.2\n");
    for (id, number, kind) in [
        ("SVTYPE", "1", "String"),
        ("SVLEN", "1", "Integer"),
        ("END", "1", "Integer"),
        ("ALGORITHMS", ".", "String"),
    ] {
        text += &format!("##INFO=<ID={id},Number={number},Type={kind},Description=\"{id}\">\n");
    }
    text += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##FORMAT=<ID=ECN,Number=1,Type=Integer,Description=\"Expected copy number\">\n\
             ##contig=<ID=chr1,length=600000>\n##contig=<ID=chr2,length=600000>\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n";
    for contig in ["chr1", "chr2"] {
        for call in 0..count {
            let start = 1000 + call * 157;
            // One call in 500 is long enough to keep its cluster open over the next thousand.
            let length = match call % 500 {
                7 => 300_000,
                _ => 60 + (call * 37 + shift) % 9000,
            };
            let kind = if call % 3 == 0 { "DUP" } else { "DEL" };
            let sign = if kind == "DEL" { "-" } else { "" };
            let genotypes = ["0/1:2\t0/0:2", "0/0:2\t1/1:2", "0/1:2\t0/1:2"][call % 3];
            text += &format!(
                "{contig}\t{start}\t{name}{contig}_{call}\tN\t<{kind}>\t.\tPASS\tEND={};SVTYPE={kind};SVLEN={sign}{length};ALGORITHMS=manta\tGT:ECN\t{genotypes}\n",
                start + length
            );
        }
    }
    std::fs::write(path, text).expect("the calls");
}

#[test]
fn a_streamed_run_writes_what_a_whole_one_does() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-sv-streamed-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let at = |name: &str| dir.join(name).display().to_string();
    let write = |name: &str, text: &str| std::fs::write(at(name), text).expect("an input");

    calls(Path::new(&at("calls.vcf")), "call", 1800, 0);
    calls(Path::new(&at("truth.vcf")), "truth", 1500, 11);
    let bases = "ACGTTGCAAC".repeat(60_000);
    write("ref.fa", &format!(">chr1\n{bases}\n>chr2\n{bases}\n"));
    write(
        "ref.fa.fai",
        "chr1\t600000\t6\t600000\t600001\nchr2\t600000\t600013\t600000\t600001\n",
    );
    write(
        "ref.dict",
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:600000\n@SQ\tSN:chr2\tLN:600000\n",
    );
    write("ploidy.tsv", "SAMPLE\tchr1\tchr2\na\t2\t2\nb\t2\t2\n");
    write(
        "strata.tsv",
        "NAME\tSVTYPE\tMIN_SIZE\tMAX_SIZE\tTRACKS\nsmall\tDEL\t50\t5000\tNA\nlarge\tDEL\t5000\tNA\tNA\n",
    );
    write(
        "clustering.tsv",
        "NAME\tRECIPROCAL_OVERLAP\tSIZE_SIMILARITY\tBREAKEND_WINDOW\tSAMPLE_OVERLAP\nsmall\t0.5\t0.0\t500\t0.0\nlarge\t0.8\t0.0\t1000\t0.0\n",
    );
    for input in ["calls.vcf", "truth.vcf"] {
        gatk(&format!("IndexFeatureFile -I {}", at(input)));
    }

    let (calls, truth, reference) = (at("calls.vcf"), at("truth.vcf"), at("ref.fa"));
    let dictionary = at("ref.dict");
    let clustered = format!(
        "-R {reference} -V {calls} --ploidy-table {}",
        at("ploidy.tsv")
    );
    let strata = format!("--stratify-config {}", at("strata.tsv"));
    let groups = format!("--clustering-config {}", at("clustering.tsv"));
    for (name, arguments) in [
        ("cluster", format!("SVCluster {clustered} --algorithm SINGLE_LINKAGE")),
        ("clique", format!("SVCluster {clustered} --algorithm MAX_CLIQUE --variant-prefix sv")),
        ("grouped", format!("GroupedSVCluster {clustered} {strata} {groups}")),
        (
            "stratify",
            format!("SVStratify --sequence-dictionary {dictionary} -V {calls} {strata} --output-prefix s"),
        ),
        (
            "concordance",
            format!("SVConcordance --sequence-dictionary {dictionary} --evaluation {calls} --truth {truth}"),
        ),
    ] {
        let arguments = format!("{arguments} --add-output-vcf-command-line false");
        let (streamed, whole) = (at(&format!("{name}.vcf")), at(&format!("{name}.whole.vcf")));
        gatk(&format!("{arguments} -O {streamed}"));
        gatk(&format!("{arguments} -O {whole} -L chr1 -L chr2"));
        let read = |path: &str| std::fs::read_to_string(path).expect("an output");
        assert!(read(&streamed) == read(&whole), "{name}");
        assert!(read(&streamed).lines().count() > 1200, "{name}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
