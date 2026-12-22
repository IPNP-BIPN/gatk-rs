//! What the replay of GATK 4.7.0.0's own integration tests showed: inputs the reference refuses
//! and this port took, or refused in other words. Each message is GATK's
//! own, from the run CI measured, with the paths of this test in place of its own.

use std::path::Path;

const VCF: &str = "##fileformat=VCFv4.2\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
    ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
    ##FORMAT=<ID=RD,Number=1,Type=Integer,Description=\"Depth\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts1\n\
    chr2\t10\t.\tC\tT\t50\t.\t.\tGT:GQ:RD\t0/1:9:2\t./.:.:.\n";

/// The exit status and the message of the run's one refusal, empty for a run that is not refused.
fn refusal(arguments: &[&str]) -> (i32, String) {
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args(arguments)
        .output()
        .unwrap();
    let message = String::from_utf8_lossy(&run.stderr)
        .lines()
        .find_map(|line| line.split_once("USER ERROR has occurred: "))
        .map(|(_, message)| message.to_string())
        .unwrap_or_default();
    (run.status.code().unwrap(), message)
}

#[test]
fn the_reference_refuses_these_inputs() {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/calibrate_dragstr_parallel");
    let bam = data.join("reads.bam").display().to_string();
    let fasta = data.join("reference.fasta").display().to_string();
    let dir = std::env::temp_dir().join(format!("replay-refusals-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let dir = dir.canonicalize().unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let vcf = at("in.vcf");
    std::fs::write(&vcf, VCF).unwrap();
    let on_chr9 = at("chr9.vcf");
    std::fs::write(&on_chr9, VCF.replace("chr2\t10", "chr9\t1")).unwrap();
    // A reference of another genome, and one with an index and no dictionary.
    for (name, contig) in [("other", "chr9"), ("bare", "chr1")] {
        std::fs::write(at(&format!("{name}.fasta")), format!(">{contig}\nACGT\n")).unwrap();
        let index = format!("{contig}\t4\t{}\t4\t5\n", contig.len() + 2);
        std::fs::write(at(&format!("{name}.fasta.fai")), index).unwrap();
    }
    std::fs::write(at("other.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr9\tLN:4\n").unwrap();
    let (out, other, bare) = (at("out"), at("other.fasta"), at("bare.fasta"));
    let folder = dir.display().to_string();
    let workspace = format!("gendb://{}", at("none"));
    let not_there = at("not/there");
    let empty = at("empty.vcf");
    std::fs::write(&empty, "").unwrap();

    for (arguments, message) in [
        // `UnixPath.toUri` ends a directory's with a slash.
        (
            vec!["SelectVariants", "-V", &folder, "-O", &out],
            format!("Couldn't read file file://{folder}/. Error was: It isn't a regular file"),
        ),
        (
            vec!["PrintReads", "-I", &bam, "-R", &other, "-O", &out],
            "Input files reference and reads have incompatible contigs: No overlapping contigs \
             found."
                .to_string(),
        ),
        (
            vec!["PrintReads", "-I", &bam, "-R", &bare, "-O", &out],
            format!(
                "Fasta dict file file://{} for reference file://{bare} does not exist. Please see \
                 https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format \
                 for help creating it.",
                at("bare.dict")
            ),
        ),
        // Several inputs, which the port does not merge here: the reference is asked for first.
        (
            vec!["PrintReads", "-I", &bam, "-I", "x.cram", "-O", &out],
            "A reference file is required when using CRAM files.  A reference is specified with \
             the -R command line argument."
                .to_string(),
        ),
        (
            vec!["CreateSomaticPanelOfNormals", "-R", &fasta, "-V", &workspace, "-O", &out],
            format!("GenomicsDB workspace drivingVariantFile:{workspace} does not exist"),
        ),
        // An empty evaluation, which no codec takes, is met before the truth is parsed.
        (
            vec!["Concordance", "--truth", &vcf, "--eval", &empty, "--summary", &out],
            format!("Cannot read file://{empty} because no suitable codecs found"),
        ),
        // Even with no stratification that reads the reference: the walker's window does.
        (
            vec!["VariantEval", "-R", &fasta, "--eval", &vcf, "-O", &out],
            "Given reference file does not have data at the requested contig(chr2)!".to_string(),
        ),
        (
            vec!["VariantEval", "-R", &other, "--eval", &on_chr9, "-O", &not_there],
            format!(
                "Could not create file at path:{not_there} due to {not_there} (No such file or \
                 directory)"
            ),
        ),
        // A field of a genotype decodes them all, which the message then prints by sample name.
        (
            vec![
                "VariantsToTable", "-V", &vcf, "-GF", "RD", "--error-if-missing-data", "-O", &out,
            ],
            "Missing field RD in vc Unknown at [VC Unknown @ chr2:10 Q50.00 of type=SNP \
             alleles=[C*, T] attr={} GT=[[s1 ./.],[s2 C*/T GQ 9 {RD=2}]] filters="
                .to_string(),
        ),
    ] {
        let tool = arguments[0];
        assert_eq!(refusal(&arguments), (2, message), "{tool}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `VCFHeader.setSequenceDictionary`: a source VCF hands over the assembly of its contigs too.
#[test]
fn an_updated_dictionary_keeps_its_assembly() {
    let dir = std::env::temp_dir().join(format!("replay-assembly-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let at = |name: &str| dir.join(name).display().to_string();
    let (vcf, source, out) = (at("in.vcf"), at("source.vcf"), at("out.vcf"));
    std::fs::write(&vcf, VCF).unwrap();
    let contig = "##contig=<ID=chr2,length=20,assembly=b37>\n";
    let with_contig = VCF.replacen("##FORMAT", &format!("{contig}##FORMAT"), 1);
    std::fs::write(&source, with_contig).unwrap();
    let tool = "UpdateVCFSequenceDictionary";
    let arguments = [tool, "-V", &vcf, "--source-dictionary", &source, "-O", &out];
    assert_eq!(refusal(&arguments), (0, String::new()));
    let written = std::fs::read_to_string(&out).unwrap();
    assert!(written.contains(contig), "{written}");
    let _ = std::fs::remove_dir_all(&dir);
}
