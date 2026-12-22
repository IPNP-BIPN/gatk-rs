//! DepthOfCoverage over a reference that does not carry the reads' contig, dictionary validation
//! off: `apply` reads the reference base under a locus only without `--include-ref-n-sites`, so
//! that flag decides between the refusal and the table, and `--print-base-counts` decides nothing.
//! Every file the writer opened is left empty by a refusal. Found by the tool's t=2 array; every
//! case below measured in gatk-rs-oracle:4.7.0.0.

fn run(args: &[&str]) -> gatk_cli::Outcome {
    gatk_cli::run(&args.iter().map(|arg| arg.to_string()).collect::<Vec<_>>())
}

#[test]
fn only_include_ref_n_sites_spares_the_reference_base() {
    let dir = std::env::temp_dir().join("gatk-cli-depth-of-coverage-absent-contig");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    for (name, text) in [
        ("ref.fasta", ">chrOther\nACGTACGTAC\n"),
        ("ref.fasta.fai", "chrOther\t10\t10\t10\t11\n"),
        ("ref.dict", "@HD\tVN:1.6\n@SQ\tSN:chrOther\tLN:10\n"),
        ("master.dict", "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:20\n"),
        (
            "reads.sam",
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n@RG\tID:g\tSM:s\n\
             r\t0\tchr1\t2\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g\n",
        ),
    ] {
        std::fs::write(dir.join(name), text).unwrap();
    }
    let printed = run(&[
        "PrintReads",
        "-I",
        &path("reads.sam"),
        "-O",
        &path("reads.bam"),
    ]);
    assert_eq!(printed.status, 0, "{}", printed.stderr);

    let cover = |out: &str, more: &[&str]| {
        std::fs::create_dir_all(dir.join(out)).unwrap();
        let (reads, reference, master) =
            (path("reads.bam"), path("ref.fasta"), path("master.dict"));
        let output = path(&format!("{out}/cov"));
        let mut args = vec![
            "DepthOfCoverage",
            "-I",
            &reads,
            "-R",
            &reference,
            "-O",
            &output,
        ];
        args.extend(["--sequence-dictionary", &master, "-L", "chr1:1-6"]);
        args.push("--disable-sequence-dictionary-validation");
        args.extend(more);
        run(&args)
    };
    let table = |rows: [&str; 7]| rows.map(|row| format!("{row}\n")).concat();
    for (out, base_counts, expected) in [
        (
            "plain",
            "false",
            table([
                "Locus,Total_Depth,Average_Depth_sample,Depth_for_s",
                "chr1:1,0,0.00,0",
                "chr1:2,1,1.00,1",
                "chr1:3,1,1.00,1",
                "chr1:4,1,1.00,1",
                "chr1:5,1,1.00,1",
                "chr1:6,0,0.00,0",
            ]),
        ),
        (
            "counts",
            "true",
            table([
                "Locus,Total_Depth,Average_Depth_sample,Depth_for_s,s_base_counts",
                "chr1:1,0,0.00,0,A:0 C:0 G:0 T:0 N:0 ",
                "chr1:2,1,1.00,1,A:1 C:0 G:0 T:0 N:0 ",
                "chr1:3,1,1.00,1,A:0 C:1 G:0 T:0 N:0 ",
                "chr1:4,1,1.00,1,A:0 C:0 G:1 T:0 N:0 ",
                "chr1:5,1,1.00,1,A:0 C:0 G:0 T:1 N:0 ",
                "chr1:6,0,0.00,0,A:0 C:0 G:0 T:0 N:0 ",
            ]),
        ),
    ] {
        let ran = cover(
            out,
            &["--include-ref-n-sites", "--print-base-counts", base_counts],
        );
        assert_eq!(ran.status, 0, "{}", ran.stderr);
        assert_eq!(
            std::fs::read_to_string(dir.join(out).join("cov")).unwrap(),
            expected
        );
    }

    let absent = "Contig chr1 not present in the sequence dictionary [chrOther]";
    for (out, more, status, message) in [
        ("absent", vec![], 2, absent),
        ("absent-counts", vec!["--print-base-counts"], 2, absent),
        (
            "fragments",
            vec!["--include-ref-n-sites", "--count-type", "COUNT_FRAGMENTS"],
            3,
            "Fragment based counting is currently unsupported",
        ),
        (
            "bins",
            vec!["--nBins", "0", "--start", "0"],
            2,
            "the start must be at least 1",
        ),
    ] {
        let ran = cover(out, &more);
        assert_eq!(ran.status, status, "{out}: {}", ran.stderr);
        assert!(ran.stderr.contains(message), "{out}: {}", ran.stderr);
        let mut left: Vec<(String, u64)> = std::fs::read_dir(dir.join(out))
            .unwrap()
            .map(|entry| entry.unwrap())
            .map(|entry| {
                (
                    entry.file_name().into_string().unwrap(),
                    entry.metadata().unwrap().len(),
                )
            })
            .collect();
        left.sort();
        let opened = [
            "cov",
            "cov.sample_cumulative_coverage_counts",
            "cov.sample_cumulative_coverage_proportions",
            "cov.sample_interval_statistics",
            "cov.sample_interval_summary",
            "cov.sample_statistics",
            "cov.sample_summary",
        ];
        assert_eq!(left, opened.map(|name| (name.to_string(), 0)), "{out}");
    }
}
