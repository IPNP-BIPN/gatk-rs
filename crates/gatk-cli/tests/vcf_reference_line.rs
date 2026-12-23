//! The header lines a tool adds of itself. `##reference` is `Path.toUri()` of `--reference`:
//! absolute, escaped, and the name given even when it is a symbolic link (GATK 4.7.0.0,
//! SelectVariants over a linked FASTA).

#[test]
fn a_linked_reference_is_named_by_its_own_escaped_uri() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-reference-line-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("a b")).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    for (name, text) in [
        ("ref.fasta", ">chr1\nACGT\n"),
        ("ref.fasta.fai", "chr1\t4\t6\t4\t5\n"),
        ("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n"),
    ] {
        std::fs::write(path(name), text).expect("the reference");
        std::os::unix::fs::symlink(path(name), path(&format!("a b/{name}"))).expect("its link");
    }
    let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=4>\n\
               #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t2\t.\tC\tG\t.\t.\t.\n";
    std::fs::write(path("in.vcf"), vcf).expect("the input");
    let args = [
        "SelectVariants",
        "-V",
        &path("in.vcf"),
        "-R",
        &path("a b/ref.fasta"),
        "-O",
        &path("out.vcf"),
    ];
    let outcome = gatk_cli::run(&args.map(str::to_string));
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    let written = std::fs::read_to_string(path("out.vcf")).expect("the output");
    let line = format!("##reference=file://{}/a%20b/ref.fasta", dir.display());
    assert!(written.lines().any(|written| written == line), "{written}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// `SVAnnotate` asks for no `getDefaultToolVCFHeaderLines`, whatever the argument says.
#[test]
fn sv_annotate_names_neither_itself_nor_its_command_line() {
    let dir = std::env::temp_dir().join(format!("gatk-cli-sv-annotate-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = |name: &str| dir.join(name).to_string_lossy().to_string();
    let vcf = "##fileformat=VCFv4.2\n##ALT=<ID=DEL,Description=\"Deletion\">\n\
               ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
               ##contig=<ID=chr1,length=400>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
               chr1\t20\tsv\tN\t<DEL>\t.\t.\tEND=90\n";
    std::fs::write(path("in.vcf"), vcf).expect("the input");
    let command = ["SVAnnotate", "-V", &path("in.vcf"), "-O", &path("out.vcf")];
    let outcome = gatk_cli::run(&command.map(str::to_string));
    assert_eq!(outcome.status, 0, "{}", outcome.stderr);
    let written = std::fs::read_to_string(path("out.vcf")).expect("the output");
    assert!(written.contains("##INFO=<ID=PREDICTED_LOF,"), "{written}");
    let own = ["##source=", "##GATKCommandLine="];
    assert!(!own.iter().any(|line| written.contains(line)), "{written}");
    let _ = std::fs::remove_dir_all(&dir);
}
