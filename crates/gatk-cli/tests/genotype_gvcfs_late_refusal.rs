//! `GenotypeGVCFs` with a heterozygosity GATK 4.7.0.0 accepts at parse time and refuses at the
//! first site it genotypes, against `gatk-rs-oracle-arm64:4.7.0.0` over the same files.
//!
//! The input is `GenotypeGVCFsDump`'s GVCF (`genotype_gvcfs.txt.gz`) with an insertion added after
//! its last site. GenotypeGVCFs genotypes with a null prior calculator
//! (`GenotypeGVCFsEngine.calculateGenotypes`, line 248), so `GenotypePriorCalculator.assumingHW`
//! is never reached; what refuses is `AlleleFrequencyCalculator.calculate`'s `new Dirichlet`
//! (`Dirichlet.java:26`), whose pseudocounts `--heterozygosity` and `--indel-heterozygosity`
//! scale. A value above one is accepted.
//!
//! # What this suite is for
//!
//!  * **the refusal is GATK's exception, at the first site whose pseudocounts go negative;**
//!  * **and the VCF `closeTool` closes holds the header and every record written before it.**
//!
//! Its own test binary: the records before the refusal carry `QD` drawn from the process's one
//! generator, so this run has to be the process's first, as the oracle's was its JVM's.

use gatk_corpus as corpus;

/// `GenotypeGVCFsDump.CONTIG_LENGTH`.
const CONTIG_LENGTH: usize = 199_980;

fn golden() -> String {
    corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/genotype_gvcfs.txt.gz"),
    )
}

fn section(text: &str, kind: &str, name: &str) -> String {
    text.lines()
        .find_map(|line| line.strip_prefix(&format!("{kind}\t{name}=")))
        .unwrap_or_else(|| panic!("the golden carries {kind}/{name}"))
        .replace("\\t", "\t")
        .replace("\\n", "\n")
}

/// The VCF from its `#CHROM` line on.
fn body(path: &std::path::Path) -> String {
    std::fs::read_to_string(path)
        .expect("the output")
        .lines()
        .filter(|line| !line.starts_with("##") && !line.is_empty())
        .map(|line| format!("{line}\n"))
        .collect()
}

#[test]
fn a_negative_heterozygosity_leaves_what_came_before_it() {
    let text = golden();
    let dir = std::env::temp_dir().join("gatk-cli-genotype-gvcfs-late-refusal");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let mut fasta = String::from(">chr1\n");
    for _ in 0..CONTIG_LENGTH / 60 {
        fasta.push_str(&"ACGT".repeat(15));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(
        dir.join("reference.fasta.fai"),
        format!("chr1\t{CONTIG_LENGTH}\t6\t60\t61\n"),
    )
    .expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{CONTIG_LENGTH}\n"),
    )
    .expect("the dictionary");
    let input = dir.join("input.g.vcf");
    std::fs::write(
        &input,
        section(&text, "vcf", "input")
            + "chr1\t1600\t.\tA\tAC,<NON_REF>\t.\t.\t.\tGT:AD:DP:GQ:PL\t0/1:8,4,0:12:50:900,0,900,900,900,900\n",
    )
    .expect("the input");
    // (case, arguments, the oracle's body): the indel's pseudocount fails at the insertion, after
    // the dump's three calls, which the oracle writes as the dump's default run wrote them; the
    // reference's fails at the first variant site, before any.
    let chrom = section(&text, "out", "default")
        .lines()
        .next()
        .expect("a #CHROM line")
        .to_string()
        + "\n";
    let runs: [(&str, &[&str], String); 2] = [
        (
            "indel-heterozygosity",
            &["--indel-heterozygosity", "-0.1"],
            section(&text, "out", "default"),
        ),
        ("heterozygosity", &["--heterozygosity", "-0.1"], chrom),
    ];
    for (case, extra, expected) in runs {
        let output = dir.join(format!("out-{case}.vcf"));
        let mut args: Vec<String> = ["GenotypeGVCFs", "-V", &input.to_string_lossy()]
            .iter()
            .map(|arg| arg.to_string())
            .collect();
        args.extend(["-O".to_string(), output.to_string_lossy().to_string()]);
        args.extend([
            "-R".to_string(),
            dir.join("reference.fasta").to_string_lossy().to_string(),
        ]);
        args.extend(extra.iter().map(|arg| arg.to_string()));
        let outcome = gatk_cli::run(&args);
        assert_eq!(outcome.status, 3, "{case}: {}", outcome.stderr);
        assert!(
            outcome.stderr.lines().any(|line| line
                == "java.lang.IllegalArgumentException: Dirichlet parameters may not be negative"),
            "{case}: {}",
            outcome.stderr
        );
        assert_eq!(body(&output), expected, "{case}");
        assert!(
            std::path::PathBuf::from(format!("{}.idx", output.display())).exists(),
            "{case}: the index"
        );
    }
}
