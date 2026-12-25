//! The SV call tools and the mitochondrial filters read, cluster and write a record at a time where
//! the whole input used to be held. A run into a pipe still holds it, so the SV tools' others are
//! compared with that one, over all the input and under intervals that keep every record. The input
//! is longer than the batches the streamed runs write in, its calls overlap, and two of the clusters
//! stay open across a batch.

use std::path::Path;

/// What the tool wrote on its standard output.
fn gatk(arguments: &str) -> Vec<u8> {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments.split_whitespace())
        .output()
        .expect("the tool runs");
    assert!(
        output.status.success(),
        "{arguments}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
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

/// One sample's copy-number segments, near the other samples' on both contigs.
fn segments(path: &Path, sample: usize, count: usize) {
    let mut text = format!(
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n\
         ##FORMAT=<ID=QS,Number=1,Type=Integer,Description=\"Quality\">\n\
         ##contig=<ID=chr1,length=600000>\n##contig=<ID=chr2,length=600000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts{sample}\n"
    );
    for contig in ["chr1", "chr2"] {
        for call in 0..count {
            let start = 1000 + call * 390 + sample * 40;
            let length = 150 + (call * 37 + sample * 11) % 800;
            let (kind, copies) = [("DEL", 1), ("DUP", 3)][(call / 7 + sample / 3) % 2];
            text += &format!(
                "{contig}\t{start}\t.\tN\t<{kind}>\t.\t.\tEND={}\tGT:CN:QS\t0/1:{copies}:{}\n",
                start + length,
                10 + (call + sample) % 40
            );
        }
    }
    std::fs::write(path, text).expect("the segments");
}

#[test]
fn a_streamed_mitochondrial_filter_decides_on_the_whole_file() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-mt-streamed-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let at = |name: &str| dir.join(name).display().to_string();
    // The depth and the fraction, in thousandths, of the one alternate of each call.
    let calls: Vec<(usize, usize)> = (0..2000).map(|n| (n % 90, n * 7 % 250)).collect();
    let mut text = String::from(
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description=\"By allele\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Depths\">\n\
         ##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Fractions\">\n\
         ##contig=<ID=chrM,length=16569>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n",
    );
    for (index, (depth, fraction)) in calls.iter().enumerate() {
        text += &format!(
            "chrM\t{}\t.\tA\tC\t.\tPASS\tAS_FilterStatus=SITE\tGT:AD:AF\t0/1:500,{depth}:0.{fraction:03}\n",
            index * 8 + 1
        );
    }
    std::fs::write(at("calls.vcf"), text).expect("the calls");
    let marked = |arguments: &str, filter: &str| -> Vec<bool> {
        let (input, output) = (at("calls.vcf"), at("out.vcf"));
        gatk(&format!("{arguments} -V {input} -O {output}"));
        let text = std::fs::read_to_string(&output).expect("an output");
        (text.lines().filter(|line| !line.starts_with('#')))
            .map(|line| line.split('\t').nth(6) == Some(filter))
            .collect()
    };
    let low: Vec<bool> = calls.iter().map(|(_, fraction)| *fraction < 100).collect();
    let low_sites = low.iter().filter(|low| **low).count();
    let tool = "MTLowHeteroplasmyFilterTool --max-allowed-low-hets";
    let name = "mt_many_low_hets";
    assert!(marked(&format!("{tool} {}", low_sites - 1), name) == low);
    assert!(marked(&format!("{tool} {low_sites}"), name) == [false; 2000]);

    let numt = marked("NuMTFilterTool --autosomal-coverage 10", "possible_numt");
    let cutoff = (0..90)
        .find(|depth| !numt[*depth])
        .expect("a depth that passes");
    assert!(cutoff > 0);
    let shallow: Vec<bool> = calls.iter().map(|(depth, _)| *depth < cutoff).collect();
    assert!(numt == shallow);
    let _ = std::fs::remove_dir_all(&dir);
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
    let mut pedigree = String::new();
    let mut joint = String::new();
    for sample in 0..4 {
        let name = format!("s{sample}.vcf");
        segments(Path::new(&at(&name)), sample, 1500);
        pedigree += &format!("f{sample}\ts{sample}\t0\t0\t{}\t0\n", 1 + sample % 2);
        joint += &format!(" -V {}", at(&name));
        gatk(&format!("IndexFeatureFile -I {}", at(&name)));
    }
    write("cohort.ped", &pedigree);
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
        (
            "joint",
            format!("JointGermlineCNVSegmentation -R {reference}{joint} --pedigree {}", at("cohort.ped")),
        ),
    ] {
        let arguments = format!("{arguments} --add-output-vcf-command-line false");
        let whole = gatk(&format!(
            "{arguments} -O /dev/stdout --create-output-variant-index false"
        ));
        assert!(whole.split(|byte| *byte == b'\n').count() > 1200, "{name}");
        let streamed = at(&format!("{name}.vcf"));
        for intervals in ["", "-L chr1 -L chr2"] {
            gatk(&format!("{arguments} -O {streamed} {intervals}"));
            let written = std::fs::read(&streamed).expect("an output");
            assert!(written == whole, "{name} {intervals}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// GATK names the record it stopped at with its genotypes: the streamed run, which hands them to the
/// cluster, must too. With `--fast-mode` too, where they are gone from the cluster itself.
#[test]
fn a_refused_record_is_named_with_its_genotypes() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-sv-refused-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let at = |name: &str| dir.join(name).display().to_string();
    let write = |name: &str, text: &str| std::fs::write(at(name), text).expect("an input");
    calls(Path::new(&at("calls.vcf")), "call", 20, 0);
    let bases = "A".repeat(600_000);
    write("ref.fa", &format!(">chr1\n{bases}\n>chr2\n{bases}\n"));
    write(
        "ref.fa.fai",
        "chr1\t600000\t6\t600000\t600001\nchr2\t600000\t600013\t600000\t600001\n",
    );
    write(
        "ref.dict",
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:600000\n@SQ\tSN:chr2\tLN:600000\n",
    );
    // No ploidy for `b`, which the clusters only `a` carries need.
    write("ploidy.tsv", "SAMPLE\tchr1\tchr2\na\t2\t2\n");
    for mode in ["true", "false"] {
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
            .args(["SVCluster", "-R", &at("ref.fa"), "-V", &at("calls.vcf")])
            .args(["--ploidy-table", &at("ploidy.tsv"), "--fast-mode", mode])
            .args(["--algorithm", "SINGLE_LINKAGE", "-O", &at("out.vcf")])
            .args([
                "--pesr-breakend-window",
                "0",
                "--depth-breakend-window",
                "0",
            ])
            .output()
            .expect("the tool runs");
        let said = String::from_utf8_lossy(&output.stderr);
        if mode == "false" {
            // Every sample is there: nothing is asked of the ploidy table.
            assert!(output.status.success(), "{said}");
            continue;
        }
        assert_eq!(output.status.code(), Some(3), "{said}");
        let named = said
            .split(" GT=[[a ")
            .nth(1)
            .unwrap_or_else(|| panic!("{said}"));
        assert!(named.contains("],[b "), "{said}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
