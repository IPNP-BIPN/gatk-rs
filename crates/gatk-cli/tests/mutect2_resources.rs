//! Conformance for Mutect2's `--germline-resource` and `--panel-of-normals` against GATK 4.6.2.0,
//! every run of the dump replayed through the command line.
//!
//! Golden from `tools/readfilter-conformance/Mutect2ResourcesDump.java`: resources written from a
//! plain run's calls (common, rare and missing AFs, a multiallelic record, a longer
//! representation, an AF of the wrong length), with `--max-population-af`,
//! `--genotype-germline-sites`, `--af-of-alleles-not-in-resource`, a normal, GVCF mode and
//! `--genotype-pon-sites`, a record overlapping a call without starting at it, and the refusals of a reference of other bases, an AF read past the
//! alternates and a missing resource. Each output is compared from its header lines (the command
//! line aside) on; a refusal by its message, the dump's directory masked as `<dir>`.

use gatk_corpus as corpus;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/mutect2_resources.txt.gz"),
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

fn scratch(case: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("gatk-cli-mutect2-resources-{case}"));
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
fn write_bam(dir: &std::path::Path, sam: &str, name: &str) -> String {
    let (header, records) = htsjdk_bam::sam_file::read_sam(sam).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("a writer")
        .with_index();
    for record in &records {
        writer.write(record).expect("a record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join(format!("{name}.bam")), bam).expect("the BAM file");
    std::fs::write(dir.join(format!("{name}.bai")), bai).expect("the index file");
    dir.join(format!("{name}.bam"))
        .to_string_lossy()
        .to_string()
}

/// The index the dump gave the file, without which GATK refuses to query it.
fn index(path: &str) {
    let outcome = gatk_cli::run(&["IndexFeatureFile", "-I", path].map(str::to_string));
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
}

/// A run in its own process: the callers draw from one generator per process, and the golden test
/// beside this one counts its draws.
fn apart(args: &[&str]) -> (i32, String) {
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(args)
        .output()
        .expect("the binary");
    let stderr = String::from_utf8_lossy(&run.stderr).into_owned();
    (run.status.code().expect("an exit code"), stderr)
}

/// The loci before 100 read the resource as far as 1001 and one record past that, so the one after
/// is not refused; nor is it from 820 to 1000, where no locus varies and none asks.
#[test]
fn a_record_past_every_query_is_not_refused() {
    let text = golden();
    let dir = scratch("past");
    let reference = write_reference(&dir, &[("chr1", section(&text, "fasta", "chr1"))]);
    let bam = write_bam(&dir, &section(&text, "sam", "input"), "input");
    let path = dir.join("germline.vcf").to_string_lossy().to_string();
    let good = section(&text, "vcf", "germline").replace("TT\tAT\t.\t", "TT\tAT\t51\t");
    std::fs::write(&path, &good).expect("a resource");
    index(&path);
    std::fs::write(&path, good.replace("\t51\t", "\t5x\t")).expect("a resource");
    let output = dir.join("out.vcf").to_string_lossy().to_string();
    let run = |interval: &str| {
        let args = ["Mutect2", "-I", &bam, "-R", &reference, "-O", &output];
        apart(&[&args[..], &["--germline-resource", &path, "-L", interval]].concat())
    };
    for interval in ["chr1:1-100", "chr1:820-1000"] {
        let (status, stderr) = run(interval);
        assert_eq!(status, 0, "{interval}: {stderr}");
    }
    let (status, stderr) = run("chr1:1100-1250");
    assert_eq!(status, 3, "{stderr}");
    let refusal = "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing";
    assert!(stderr.contains(refusal), "{stderr}");
}

#[test]
fn every_run_matches_the_golden_in_the_dumps_order() {
    let text = golden();
    let dir = scratch("golden");
    let contigs = vec![("chr1", section(&text, "fasta", "chr1"))];
    let reference = write_reference(&dir, &contigs);
    let one = write_bam(&dir, &section(&text, "sam", "input"), "input");
    let both = write_bam(&dir, &section(&text, "sam", "both"), "both");
    let vcf = |name: &str| {
        let path = dir.join(format!("{name}.vcf"));
        std::fs::write(&path, section(&text, "vcf", name)).expect("a resource");
        let path = path.to_string_lossy().to_string();
        index(&path);
        path
    };
    let germline = vcf("germline");
    let pon = vcf("pon");
    let bad_ref = vcf("bad-ref");
    let wrong_length = vcf("wrong-length");
    let overlap = vcf("overlap");
    let missing = dir.join("absent.vcf").to_string_lossy().to_string();
    let g = "--germline-resource";
    let p = "--panel-of-normals";
    let runs: Vec<(&str, &str, Vec<&str>)> = vec![
        ("plain", &one, vec![]),
        ("germline", &one, vec![g, &germline]),
        (
            "germline-max-af",
            &one,
            vec![g, &germline, "--max-population-af", "0.9"],
        ),
        (
            "germline-sites",
            &one,
            vec![g, &germline, "--genotype-germline-sites"],
        ),
        (
            "germline-default-af",
            &one,
            vec![g, &germline, "--af-of-alleles-not-in-resource", "1e-4"],
        ),
        (
            "germline-tumor-normal",
            &both,
            vec![g, &germline, "--normal-sample", "s2"],
        ),
        (
            "germline-gvcf",
            &one,
            vec![g, &germline, "-ERC", "GVCF", "-L", "chr1:380-460"],
        ),
        ("pon", &one, vec![p, &pon]),
        ("pon-genotyped", &one, vec![p, &pon, "--genotype-pon-sites"]),
        (
            "both",
            &one,
            vec![
                g,
                &germline,
                p,
                &pon,
                "--genotype-pon-sites",
                "--max-population-af",
                "0.6",
            ],
        ),
        // Deletions starting a base before the first two calls and spanning them: genotyping reads
        // the records starting at a call, so no POPAF from them, no PON flag, and no refusal over
        // a reference at another position; isActive still sees them overlap.
        ("germline-overlap", &one, vec![g, &overlap]),
        ("pon-overlap", &one, vec![p, &overlap]),
        (
            "pon-overlap-genotyped",
            &one,
            vec![p, &overlap, "--genotype-pon-sites"],
        ),
        ("bad-ref", &one, vec![g, &bad_ref]),
        ("wrong-length", &one, vec![g, &wrong_length]),
        (
            "wrong-length-max-af",
            &one,
            vec![g, &wrong_length, "--max-population-af", "0.5"],
        ),
        ("missing", &one, vec![g, &missing]),
    ];
    let shown = dir.to_string_lossy().to_string();
    // Twice: the resources held, then block compressed and indexed, and read near each locus.
    let indexed = |path: &str| {
        let Ok(resource) = std::fs::read(path) else {
            return path.to_string();
        };
        let path = format!("{path}.gz");
        let mut writer = gatk_engine::bgzf::writer(Vec::new(), 5);
        std::io::Write::write_all(&mut writer, &resource).expect("the resource");
        std::fs::write(&path, writer.finish().expect("the resource")).expect("the resource");
        index(&path);
        path
    };
    let twice = [false, true].into_iter().flat_map(|near| {
        (runs.iter()).map(move |(case, bam, extra)| (near, *case, *bam, extra.clone()))
    });
    for (near, case, bam, extra) in twice {
        let output = dir.join(format!("out-{case}.vcf"));
        let mut args: Vec<String> = [
            "Mutect2",
            "-I",
            bam,
            "-O",
            &output.to_string_lossy(),
            "-R",
            &reference,
        ]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
        args.extend(extra.iter().map(|arg| {
            if near && arg.ends_with(".vcf") {
                indexed(arg)
            } else {
                arg.to_string()
            }
        }));
        let outcome = gatk_cli::run(&args);
        let refusal = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("error\t{case}\t")));
        if let Some(refusal) = refusal {
            let message = unescape(refusal.split_once(':').expect("a class and a message").1)
                .replace("<dir>", &shown);
            assert_ne!(outcome.status, 0, "{case} should be refused");
            assert!(
                outcome.stderr.contains(&message),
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
                (in_body || (line.starts_with("##") && !line.starts_with("##GATKCommandLine")))
                    && !line.is_empty()
            })
            .map(|line| format!("{line}\n"))
            .collect();
        assert_eq!(body, section(&text, "out", case), "{case}, near: {near}");
    }
}
