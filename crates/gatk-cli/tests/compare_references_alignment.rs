//! `CompareReferences --base-comparison FULL_ALIGNMENT` around MUMmer, on stand-ins for its three
//! programs, so it needs none: what each is given, the VCF made of the table, and the refusals. The
//! real programs run in the replay of `testFullAlignmentMode`, in the image that has them.
#![cfg(unix)]

use std::os::unix::fs::PermissionsExt;

#[test]
fn full_alignment_runs_the_three_programs_on_the_path() {
    let root = std::env::temp_dir().join(format!("gatk-rs-mummer-{}", std::process::id()));
    let bin = root.join("bin");
    std::fs::create_dir_all(&bin).expect("a directory");
    std::fs::create_dir_all(root.join("out")).expect("a directory");
    let write = |name: &str, text: &str| std::fs::write(root.join(name), text).expect("a file");
    // Contig 2 is the same in both and is not aligned.
    for (name, bases, length, md5) in [("a", "ACGTaCGT", 8, "1"), ("b", "ACGTGTaCGT", 10, "2")] {
        write(
            &format!("{name}.fasta"),
            &format!(">1\n{bases}\n>2\nACGT\n"),
        );
        write(
            &format!("{name}.fasta.fai"),
            &format!(
                "1\t{length}\t3\t{length}\t{}\n2\t4\t{}\t4\t5\n",
                length + 1,
                length + 7
            ),
        );
        write(
            &format!("{name}.dict"),
            &format!("@HD\tVN:1.6\n@SQ\tSN:1\tLN:{length}\tM5:{md5}\n@SQ\tSN:2\tLN:4\tM5:3\n"),
        );
    }
    let program = |name: &str, script: &str| {
        let path = bin.join(name);
        let log = root.join("log");
        let log = log.display();
        std::fs::write(
            &path,
            format!("#!/bin/sh\necho {name} \"$1\" \"$2\" >> '{log}'\n{script}"),
        )
        .expect("a program");
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755))
            .expect("an executable");
    };
    let log = root.join("log");
    program(
        "nucmer",
        &format!(
            "/bin/cat \"$4\" \"$5\" >> '{}'\necho delta > \"$3.delta\"\n",
            log.display()
        ),
    );
    program("delta-filter", "/bin/cat \"$2\"\n");
    let row = |alt: &str| format!("4\t.\t{alt}{}", "\\t1".repeat(11)).replace('\t', "\\t");
    program(
        "show-snps",
        &format!(
            "[ \"$(/bin/cat \"$2\")\" = delta ] || exit 9\nprintf '{}\\n{}\\n'\n",
            row("G"),
            row("T")
        ),
    );
    // SAFETY: this file holds one test, so nothing else in the process reads the environment.
    unsafe { std::env::set_var("PATH", &bin) };
    let at = |name: &str| root.join(name).display().to_string();
    let run = || {
        gatk_cli::run(&[
            "CompareReferences".to_string(),
            "-R".to_string(),
            at("a.fasta"),
            "-refcomp".to_string(),
            at("b.fasta"),
            "--output".to_string(),
            at("table"),
            "--base-comparison".to_string(),
            "FULL_ALIGNMENT".to_string(),
            "--base-comparison-output".to_string(),
            at("out"),
            "--tmp-dir".to_string(),
            at("."),
        ])
    };

    let ran = run();
    assert_eq!(ran.status, 0, "{}", ran.stderr);
    let log = std::fs::read_to_string(&log).expect("the log");
    let log: Vec<&str> = log.lines().collect();
    assert_eq!(log[0], "nucmer --mum -p");
    assert_eq!(log[1..5], [">1", "ACGTaCGT", ">1", "ACGTGTaCGT"]);
    assert!(log[5].starts_with("delta-filter -1 /"), "{log:?}");
    assert!(log[6].starts_with("show-snps -rlTH /"), "{log:?}");
    assert_eq!(log.len(), 7);
    let vcf = std::fs::read_to_string(root.join("out/a.fasta_b.fasta.vcf")).expect("the VCF");
    assert_eq!(
        vcf,
        "##fileformat=VCFv4.2\n##contig=<ID=1,length=8>\n##contig=<ID=2,length=4>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t3\t.\tG\tGGT\t.\t.\t.\n"
    );
    assert!(root.join("out/a.fasta_b.fasta.vcf.idx").exists());

    program("delta-filter", "exit 5\n");
    let ran = run();
    assert_eq!(ran.status, 2);
    assert!(
        ran.stderr
            .contains("Error running delta-filter. Exit with code 5"),
        "{}",
        ran.stderr
    );
    std::fs::remove_file(bin.join("show-snps")).expect("it was there");
    let ran = run();
    assert_eq!(ran.status, 2);
    assert!(
        ran.stderr
            .contains("show-snps not found on the environment"),
        "{}",
        ran.stderr
    );
    assert!(ran.stderr.contains("bioconda mummer4"), "{}", ran.stderr);
    std::fs::remove_dir_all(&root).expect("the directory");
}
