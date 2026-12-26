//! Conformance for the callers with GKL's native partially determined PairHMM against GATK 4.7.0.0,
//! every run of `tools/readfilter-conformance/GklPdhmmDump.java` replayed through the command line.
//! `GKL_PDHMM_DUMP` names another dump. The kernel's own answers are `gatk-engine`'s `gkl_pdhmm` test. In a file, so a process, of its
//! own: like the dump's JVM, a process carries one random generator from run to run.

use gatk_corpus as corpus;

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

fn scratch() -> std::path::PathBuf {
    let dir = std::env::temp_dir().join("gatk-cli-gkl-pdhmm");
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

/// `GklPdhmmDump`'s runs: GKL's native kernel at each of its levels, what its arguments refuse,
/// and the runs that build no partially determined haplotype, where nothing reads them.
#[test]
fn the_native_kernel_gives_the_references_calls() {
    let text = match std::env::var("GKL_PDHMM_DUMP") {
        Ok(path) => std::fs::read_to_string(path).expect("the dump"),
        // This file is `gkl_pdhmm_avx512` too, over another golden.
        Err(_) => corpus::read_golden(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../gatk-tools/tests/data")
                .join(concat!(env!("CARGO_CRATE_NAME"), ".txt.gz")),
        ),
    };
    let dir = scratch();
    let contigs =
        ["chr1", "chr2"].map(|contig| (contig, section(&text, "fasta", &format!("e2e:{contig}"))));
    let reference = write_reference(&dir, &contigs);
    let bam = write_bam(&dir, &section(&text, "sam", "e2e"));
    let java = "--pair-hmm-implementation LOGLESS_CACHING --smith-waterman JAVA \
                --dragen-pd-pair-hmm-implementation AVX_LOGLESS_CACHING";
    let pd = format!(
        "{java} --use-pdhmm --pileup-detection --pileup-detection-enable-indel-pileup-calling"
    );
    let mut runs: Vec<(String, &str, String)> = Vec::new();
    // The levels the dump's host has.
    let has = |label: &str| text.contains(&format!("\nout\t{label}="));
    for level in ["SCALAR", "AVX2", "AVX512"] {
        let label = format!("hc-{}", level.to_lowercase());
        if !has(&label) {
            continue;
        }
        let at = format!("{pd} --native-dragen-pd-pair-avx-level {level}");
        runs.push((label.clone(), "HaplotypeCaller", at.clone()));
        runs.push((
            format!("{label}-overlap"),
            "HaplotypeCaller",
            format!("{at} --use-pdhmm-overlap-optimization -L chr1:1190-1240 --pdhmm-results-file"),
        ));
        runs.push((
            format!("{label}-genotyper"),
            "HaplotypeCaller",
            format!("{at} -L chr1:1150-1300 --debug-genotyper-output"),
        ));
    }
    let plain =
        |label: &str, tool: &'static str, arguments: String| (label.to_string(), tool, arguments);
    runs.push(plain("hc-no-pdhmm", "HaplotypeCaller", java.to_string()));
    runs.push(plain("mutect2", "Mutect2", format!("{pd} -L chr2")));
    runs.push(plain(
        "memory-zero-no-pdhmm",
        "HaplotypeCaller",
        format!("{java} -L chr2:360-440 --native-dragen-pd-pair-memory-limit 0"),
    ));
    let scalar = format!("{pd} --native-dragen-pd-pair-avx-level SCALAR -L chr2:360-440");
    for (label, argument) in [
        ("memory-one", "--native-dragen-pd-pair-memory-limit 1"),
        ("memory-zero", "--native-dragen-pd-pair-memory-limit 0"),
        ("memory-negative", "--native-dragen-pd-pair-memory-limit -1"),
        ("threads-one", "--native-dragen-pd-pair-hmm-threads 1"),
        ("threads-zero", "--native-dragen-pd-pair-hmm-threads 0"),
        (
            "openmp-on",
            "--native-dragen-pd-pair-open-mp-settings ENABLE",
        ),
        (
            "openmp-off",
            "--native-dragen-pd-pair-open-mp-settings DISABLE",
        ),
    ] {
        runs.push(plain(
            label,
            "HaplotypeCaller",
            format!("{scalar} {argument}"),
        ));
    }
    let overlap = "--use-pdhmm-overlap-optimization";
    for (label, arguments) in [
        ("margin", format!("{scalar} {overlap}")),
        (
            "margin-zero",
            format!("{scalar} {overlap} --allele-informative-reads-overlap-margin 0"),
        ),
        (
            "sample-without-reads",
            format!("{scalar} --read-filter SampleReadFilter --sample s1"),
        ),
        (
            "native-pair-hmm",
            scalar.replace(" LOGLESS_CACHING", " AVX_LOGLESS_CACHING"),
        ),
    ] {
        let arguments = format!("{arguments} --pdhmm-results-file");
        runs.push(plain(label, "HaplotypeCaller", arguments));
    }
    if !has("hc-scalar") {
        runs.retain(|(label, ..)| label.starts_with("hc-avx"));
    }
    let labels = text.lines().filter_map(|line| {
        let line = line
            .strip_prefix("out\t")
            .or(line.strip_prefix("error\t"))?;
        line.split(['=', '\t']).next()
    });
    let mut expected: Vec<&str> = labels.collect();
    let mut ran: Vec<&str> = runs.iter().map(|(label, ..)| label.as_str()).collect();
    expected.sort_unstable();
    ran.sort_unstable();
    assert_eq!(ran, expected, "every run of the dump, and no other");

    for (label, tool, extra) in &runs {
        let output = dir.join(format!("out-{label}.vcf"));
        let file = dir.join(format!("file-{label}.txt"));
        let mut args = vec![tool.to_string(), "-I".to_string(), bam.clone()];
        args.extend(["-O".to_string(), output.display().to_string()]);
        args.extend(["-R".to_string(), reference.clone()]);
        args.extend(extra.split_whitespace().map(str::to_string));
        let writes_file = extra.ends_with("-file") || extra.ends_with("-output");
        if writes_file {
            args.push(file.display().to_string());
        }
        let outcome = gatk_cli::run(&args);
        if let Some(refusal) = text
            .lines()
            .find_map(|line| line.strip_prefix(&format!("error\t{label}\t")))
        {
            let (_, message) = refusal.split_once(':').expect("a class and a message");
            assert_eq!(outcome.status, 3, "{label}: {}", outcome.stderr);
            assert!(
                outcome.stderr.contains(message),
                "{label}: {}",
                outcome.stderr
            );
            continue;
        }
        assert_eq!(outcome.status, 0, "{label}: {}", outcome.stderr);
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
        assert_eq!(body, section(&text, "out", label), "{label}");
        if writes_file {
            let written = std::fs::read_to_string(&file).expect("the file");
            let expected = section(&text, "file", label);
            for (line, (ours, theirs)) in written.lines().zip(expected.lines()).enumerate() {
                assert_eq!(ours, theirs, "{label}, line {line}");
            }
            assert_eq!(written.len(), expected.len(), "{label}");
        }
    }
}
