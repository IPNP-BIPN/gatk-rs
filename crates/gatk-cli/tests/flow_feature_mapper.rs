//! `FlowFeatureMapper --emit-ref-confidence GVCF` through the command line, against GATK 4.7.0.0:
//! the header and index of a run that finds nothing, the feature that ends one, and the GQ bands.
//!
//! Golden from `tools/readfilter-conformance/FlowFeatureMapperDump.java`, its `gvcf` rows.

use gatk_corpus as corpus;
use std::io::Read;

/// The dump's reference: `TGCA` over and over, with a run of `N` from 1500 to 1509.
fn write_reference(dir: &std::path::Path) {
    const LENGTH: usize = 9960;
    let bases: Vec<u8> = (0..LENGTH)
        .map(|i| {
            if (1499..1509).contains(&i) {
                b'N'
            } else {
                b"TGCA"[i % 4]
            }
        })
        .collect();
    let mut fasta = String::from(">chr1\n");
    for line in bases.chunks(60) {
        fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
        fasta.push('\n');
    }
    let dictionary = format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{LENGTH}\n");
    for (name, text) in [
        ("reference.fasta", fasta),
        (
            "reference.fasta.fai",
            format!("chr1\t{LENGTH}\t6\t60\t61\n"),
        ),
        ("reference.dict", dictionary),
    ] {
        std::fs::write(dir.join(name), text).expect("the reference");
    }
}

#[test]
fn gvcf_mode_is_the_references() {
    let text = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/flow_feature_mapper.txt.gz"),
    );
    let section = |prefix: &str| -> Option<String> {
        (text.lines())
            .find_map(|line| line.strip_prefix(prefix))
            .map(|found| found.replace("\\t", "\t").replace("\\n", "\n"))
    };
    let dir = std::env::temp_dir().join(format!("gatk-cli-flow-mapper-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    write_reference(&dir);
    let path = |name: &str| dir.join(name).display().to_string();
    let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:9960\n\
                  @RG\tID:rg1\tPL:ULTIMA\tFO:TGCA\tSM:sample\n";
    let reads = section("sam\treads=").expect("the reads");
    std::fs::write(path("reads.sam"), header.to_string() + &reads).expect("the reads");

    let runs = [
        ("feature", ".g.vcf", ""),
        ("feature-gz", ".g.vcf.gz", ""),
        ("nothing", ".g.vcf", "--max-score 0.0"),
        ("nothing-gz", ".g.vcf.gz", "--max-score 0.0"),
        (
            "bands",
            ".g.vcf",
            "--max-score 0.0 -GQB 20 -GQB 100 --floor-blocks true",
        ),
        ("bands-zero", ".g.vcf", "-GQB 0 -GQB 20"),
        ("bands-twice", ".g.vcf", "-GQB 20 -GQB 20"),
        ("bands-order", ".g.vcf", "-GQB 60 -GQB 20"),
        ("bands-high", ".g.vcf", "-GQB 101"),
        ("bands-negative", ".g.vcf", "-GQB -1"),
    ];
    for (label, extension, extra) in runs {
        let home = dir.join(label);
        std::fs::create_dir_all(&home).expect("a directory");
        let out = home.join(format!("out{extension}"));
        let line = format!(
            "FlowFeatureMapper -I {} -O {} -R {} -ERC GVCF --add-output-vcf-command-line false {extra}",
            path("reads.sam"),
            out.display(),
            path("reference.fasta"),
        );
        let argv: Vec<String> = line.split_whitespace().map(str::to_string).collect();
        let ran = gatk_cli::run(&argv);
        if let Some(error) = section(&format!("error\tgvcf-{label}\t")) {
            let (class, message) = error.split_once(':').expect("a class and a message");
            let status = if class.contains("CommandLineException") {
                1
            } else {
                3
            };
            assert_eq!(ran.status, status, "{label}: {}", ran.stderr);
            assert!(ran.stderr.contains(message), "{label}: {}", ran.stderr);
            assert!(
                status == 1 || ran.stderr.contains(class),
                "{label}: {}",
                ran.stderr
            );
            continue;
        }
        assert_eq!(ran.status, 0, "{label}: {}", ran.stderr);
        let mut files: Vec<String> = std::fs::read_dir(&home)
            .expect("the directory")
            .map(|file| {
                file.expect("a file")
                    .file_name()
                    .to_string_lossy()
                    .to_string()
            })
            .collect();
        files.sort();
        let bytes = std::fs::read(&out).expect("the VCF");
        let mut written = files.join("\n") + "\n";
        if extension.ends_with(".gz") {
            flate2::read::MultiGzDecoder::new(&bytes[..])
                .read_to_string(&mut written)
                .expect("a block compressed VCF");
        } else {
            written += std::str::from_utf8(&bytes).expect("text");
        }
        let expected = section(&format!("gvcf\t{label}=")).expect("the golden's run");
        assert_eq!(written, expected, "{label}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
