//! `HaplotypeCaller`'s draws from the generator, against GATK 4.7.0.0: the positional
//! downsampler's and `QualByDepth`'s, interleaved as the reference's lazy traversal makes them.
//!
//! Golden from `tools/readfilter-conformance/HcDrawOrderDump.java`: one sample over one random
//! contig, a homozygous SNP every 300 bases whose QD above 35 draws, and three starts holding more
//! reads than the downsampler keeps, between them. A downsampler that draws all of a contig's
//! draws before its first region is called shifts every QD after the first stack and keeps other
//! reads at the stacks.
//!
//! Three runs in the dump's order, alone in their process: the generator is one per process on both
//! sides. The whole contig; two intervals with a stack in the gap between them; one interval with
//! a stack in the padding after it, whose draws come once the loci run out.

use gatk_corpus as corpus;

fn section(text: &str, kind: &str, name: &str) -> String {
    text.lines()
        .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
        .unwrap_or_else(|| panic!("the golden carries {kind}/{name}"))
        .replace("\\t", "\t")
        .replace("\\n", "\n")
}

#[test]
fn the_downsamplers_draws_fall_between_the_regions_qd_draws() {
    let text = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/hc_draw_order.txt.gz"),
    );
    let dir = std::env::temp_dir().join("gatk-cli-haplotype-caller-draw-order");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");

    let bases = section(&text, "fasta", "chr1");
    let mut fasta = String::from(">chr1\n");
    for line in bases.as_bytes().chunks(60) {
        fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(
        dir.join("reference.fasta.fai"),
        format!("chr1\t{}\t6\t60\t61\n", bases.len()),
    )
    .expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{}\n", bases.len()),
    )
    .expect("the dictionary");

    let (header, records) =
        htsjdk_bam::sam_file::read_sam(&section(&text, "sam", "input")).expect("the SAM text");
    let mut writer = htsjdk_bam::writer::BamWriter::new(Vec::new(), &header)
        .expect("a writer")
        .with_index();
    for record in &records {
        writer.write(record).expect("a record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join("input.bam"), bam).expect("the BAM file");
    std::fs::write(dir.join("input.bai"), bai).expect("the index file");

    let runs: [(&str, &[&str]); 3] = [
        ("default", &[]),
        ("gap", &["-L", "chr1:1-1500", "-L", "chr1:1700-4000"]),
        ("tail", &["-L", "chr1:1-3300"]),
    ];
    for (case, extra) in runs {
        let output = dir.join(format!("out-{case}.vcf"));
        let mut args: Vec<String> = [
            "HaplotypeCaller",
            "-I",
            &dir.join("input.bam").to_string_lossy(),
            "-O",
            &output.to_string_lossy(),
            "-R",
            &dir.join("reference.fasta").to_string_lossy(),
        ]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 0, "{case}: {}", outcome.stderr);
        let written = std::fs::read_to_string(&output).expect("the output");
        let body: String = written
            .lines()
            .skip_while(|line| !line.starts_with("#CHROM"))
            .filter(|line| !line.is_empty())
            .map(|line| format!("{line}\n"))
            .collect();
        assert_eq!(body, section(&text, "out", case), "{case}");
    }
}
