//! Conformance for HaplotypeCaller's variant resources against GATK 4.6.2.0, every run of the dump
//! replayed through the command line, in the dump's order.
//!
//! Golden from `tools/readfilter-conformance/HcResourcesDump.java`, over `HcEndToEndDump`'s reads
//! and resource VCFs written from a first plain run's calls: `--dbsnp` alone, beside comparisons
//! (untagged, tagged, the dbSNP file itself, and tagged `DB`, which is refused), in GVCF mode, and
//! `--population-callset` in VCF, GVCF and base-pair-resolution mode, with and without reference
//! samples assumed, and RampedHaplotypeCaller with all three. Then a callset of one record at a
//! time, its AC, MLEAC and AN in every shape the priors read or refuse (4.7.0.0). Each output is
//! compared from its ##INFO and ##FORMAT lines to its last record; an untagged comparison is named
//! by its absolute path, so the oracle's directory is read as this test's.

use gatk_corpus as corpus;

/// A run: its label, the tool, the BAM and the reference, and the extra arguments.
type Run<'a> = (&'a str, &'a str, (&'a str, &'a str), Vec<&'a str>);

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/hc_resources.txt.gz"),
    )
}

fn unescape(text: &str) -> String {
    text.replace("\\t", "\t").replace("\\n", "\n")
}

fn section(text: &str, kind: &str, name: &str) -> String {
    unescape(
        text.lines()
            .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
            .unwrap_or_else(|| panic!("the golden carries {kind}/{name}")),
    )
}

fn scratch(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// `writeReference`: each contig in lines of sixty, with the index and dictionary.
fn write_reference(dir: &std::path::Path, contigs: &[(&str, String)]) -> String {
    let mut fasta = String::new();
    let mut fai = String::new();
    let mut dict = String::from("@HD\tVN:1.6\n");
    for (name, bases) in contigs {
        fasta.push_str(&format!(">{name}\n"));
        let offset = fasta.len();
        for line in bases.as_bytes().chunks(60) {
            fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
            fasta.push('\n');
        }
        fai.push_str(&format!("{name}\t{}\t{offset}\t60\t61\n", bases.len()));
        dict.push_str(&format!("@SQ\tSN:{name}\tLN:{}\n", bases.len()));
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(dir.join("reference.fasta.fai"), fai).expect("the index");
    std::fs::write(dir.join("reference.dict"), dict).expect("the dictionary");
    dir.join("reference.fasta").to_string_lossy().to_string()
}

/// The BAM and its index, written from the golden's SAM text.
fn write_bam(dir: &std::path::Path, sam: &str) -> String {
    let (header, records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("a writer")
        .with_index();
    for record in &records {
        writer.write(record).expect("a record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join("input.bam"), bam).expect("the BAM file");
    std::fs::write(dir.join("input.bai"), bai).expect("the index file");
    dir.join("input.bam").to_string_lossy().to_string()
}

/// The index the dump gave the file, without which GATK refuses to query it.
fn index(path: &str) {
    let outcome = gatk_cli::run(&["IndexFeatureFile", "-I", path].map(str::to_string));
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
}

#[test]
fn every_run_matches_the_golden_in_the_dumps_order() {
    let text = golden();
    let dir = scratch("gatk-cli-hc-resources");
    let e2e_contigs: Vec<(&str, String)> = ["chr1", "chr2"]
        .iter()
        .map(|&contig| (contig, section(&text, "fasta", &format!("e2e:{contig}"))))
        .collect();
    let sub = dir.join("e2e");
    std::fs::create_dir_all(&sub).expect("a set directory");
    let e2e_reference = write_reference(&sub, &e2e_contigs);
    let e2e_bam = write_bam(&sub, &section(&text, "sam", "e2e"));
    let e2e = (e2e_bam.as_str(), e2e_reference.as_str());
    let resource = |name: &str| {
        let path = dir.join(format!("{name}.vcf"));
        std::fs::write(&path, section(&text, "vcf", name)).expect("a resource");
        let path = path.to_string_lossy().to_string();
        index(&path);
        path
    };
    let (db, co, po) = (resource("dbsnp"), resource("comp"), resource("population"));
    let (db, co, po) = (db.as_str(), co.as_str(), po.as_str());
    let gvcf = ["-ERC", "GVCF", "--sample-name", "s1", "-L", "chr1"];
    let mut runs: Vec<Run<'_>> = vec![
        ("hc-plain", "HaplotypeCaller", e2e, vec![]),
        ("hc-dbsnp", "HaplotypeCaller", e2e, vec!["--dbsnp", db]),
        (
            "hc-dbsnp-comp",
            "HaplotypeCaller",
            e2e,
            vec!["--dbsnp", db, "--comparison", co, "--comparison:truth", db],
        ),
        (
            "hc-comp-is-dbsnp",
            "HaplotypeCaller",
            e2e,
            vec!["--dbsnp", db, "--comparison", db],
        ),
        (
            "hc-comp-tagged-db",
            "HaplotypeCaller",
            e2e,
            vec!["--comparison:DB", co],
        ),
        (
            "hc-dbsnp-gvcf",
            "HaplotypeCaller",
            e2e,
            [&["--dbsnp", db][..], &gvcf[..]].concat(),
        ),
        (
            "hc-population-vcf",
            "HaplotypeCaller",
            e2e,
            vec!["--population-callset", po],
        ),
        (
            "hc-population-gvcf",
            "HaplotypeCaller",
            e2e,
            [&["--population-callset", po][..], &gvcf[..]].concat(),
        ),
        (
            "hc-population-gvcf-numref",
            "HaplotypeCaller",
            e2e,
            vec![
                "--population-callset",
                po,
                "--num-reference-samples-if-no-call",
                "5",
                "-ERC",
                "GVCF",
                "--sample-name",
                "s2",
                "-L",
                "chr1",
            ],
        ),
        (
            "hc-population-bp",
            "HaplotypeCaller",
            e2e,
            vec![
                "--population-callset",
                po,
                "-ERC",
                "BP_RESOLUTION",
                "--sample-name",
                "s1",
                "-L",
                "chr1:250-450",
            ],
        ),
        (
            "ramped-resources",
            "RampedHaplotypeCaller",
            e2e,
            [
                &[
                    "--dbsnp",
                    db,
                    "--comparison:truth",
                    co,
                    "--population-callset",
                    po,
                ][..],
                &gvcf[..],
            ]
            .concat(),
        ),
    ];
    let callsets: Vec<(String, String)> = (text.lines())
        .filter_map(|line| Some(line.strip_prefix("vcf\t")?.split_once('=')?.0))
        .filter(|name| !["dbsnp", "comp", "population"].contains(name))
        .map(|name| (format!("hc-population-{name}"), resource(name)))
        .collect();
    assert_eq!(callsets.len(), 18);
    for (label, path) in &callsets {
        let extra = "-ERC BP_RESOLUTION --sample-name s1 -L chr1:299-301".split(' ');
        let extra = ["--population-callset", path].into_iter().chain(extra);
        runs.push((label, "HaplotypeCaller", e2e, extra.collect()));
    }
    let oracle_dir = "/work/hc-resources-dump/";
    let our_dir = format!("{}/", dir.to_string_lossy());
    for (case, tool, (bam, reference), extra) in runs {
        let output = dir.join(format!("out-{case}.vcf"));
        let mut args: Vec<String> = [
            tool,
            "-I",
            bam,
            "-O",
            &output.to_string_lossy(),
            "-R",
            reference,
        ]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        let refusal = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("error\t{case}\t")));
        if let Some(refusal) = refusal {
            let (class, message) = refusal.split_once(':').expect("a class and a message");
            let user = class == "org.broadinstitute.hellbender.exceptions.UserException";
            assert_eq!(outcome.status, if user { 2 } else { 3 }, "{case}");
            assert!(
                outcome.stderr.contains(message),
                "{case}: {}",
                outcome.stderr
            );
            continue;
        }
        assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
        let written = std::fs::read_to_string(&output).expect("the output");
        let mut in_body = false;
        let body: String = written
            .lines()
            .filter(|line| {
                in_body |= line.starts_with("#CHROM");
                (in_body || line.starts_with("##INFO") || line.starts_with("##FORMAT"))
                    && !line.is_empty()
            })
            .map(|line| format!("{line}\n"))
            .collect();
        assert_eq!(
            body,
            section(&text, "out", case).replace(oracle_dir, &our_dir),
            "{case}"
        );
    }
}

/// A side file is asked for what overlaps each region, a kilobase ahead: a line the codec refuses
/// ends the run there and nowhere else, and a file without an index at the first query.
#[test]
fn a_side_file_is_read_where_the_regions_are() {
    let text = golden();
    let dir = scratch("gatk-cli-hc-side-files");
    let contigs: Vec<(&str, String)> = ["chr1", "chr2"]
        .iter()
        .map(|&contig| (contig, section(&text, "fasta", &format!("e2e:{contig}"))))
        .collect();
    let reference = write_reference(&dir, &contigs);
    let bam = write_bam(&dir, &section(&text, "sam", "e2e"));
    let side = dir.join("side.vcf").to_string_lossy().to_string();
    let output = dir.join("out.vcf").to_string_lossy().to_string();
    for (argument, name) in [
        ("--dbsnp", "dbsnp"),
        ("--comparison:truth", "comp"),
        ("--population-callset", "population"),
        ("--alleles", "comp"),
    ] {
        let plain = section(&text, "vcf", name);
        let run = |side_text: &str| {
            std::fs::write(&side, side_text).expect("a side file");
            let args = [
                "HaplotypeCaller",
                "-I",
                &bam,
                "-O",
                &output,
                "-R",
                &reference,
                "-L",
                "chr1",
                argument,
                &side,
            ];
            // A process of its own: the golden's runs draw from this one's generator.
            let mut command = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"));
            let outcome = command.args(args).output().expect("a run");
            let stderr = String::from_utf8_lossy(&outcome.stderr).into_owned();
            let written = std::fs::read_to_string(&output).unwrap_or_default();
            let records: Vec<String> = (written.lines())
                .filter(|line| !line.starts_with('#'))
                .map(str::to_string)
                .collect();
            (outcome.status.code(), stderr, records)
        };
        let (status, stderr, _) = run(&plain);
        assert_eq!(status, Some(2), "{argument}: {stderr}");
        assert!(
            stderr.contains("must support random access to enable queries by interval"),
            "{argument}: {stderr}"
        );
        index(&side);
        let (status, stderr, called) = run(&plain);
        assert_eq!(status, Some(0), "{argument}: {stderr}");
        assert!(!called.is_empty());
        // One base changed for another keeps the index right.
        let (far, near) = ("chr2\t400\t", "chr1\t300\t");
        let refused = |at: &str| {
            let line = (plain.lines().find(|line| line.starts_with(at))).expect("a record");
            let mut fields: Vec<&str> = line.split('\t').collect();
            fields[4] = "Q";
            plain.replacen(line, &fields.join("\t"), 1)
        };
        let (status, stderr, records) = run(&refused(far));
        assert_eq!(status, Some(0), "{argument}: {stderr}");
        assert_eq!(records, called, "{argument}");
        let (status, stderr, _) = run(&refused(near));
        assert_eq!(status, Some(3), "{argument}: {stderr}");
        assert!(
            stderr.contains("unparsable vcf record with allele Q"),
            "{argument}: {stderr}"
        );
        std::fs::remove_file(format!("{side}.idx")).expect("the index");
    }
}
