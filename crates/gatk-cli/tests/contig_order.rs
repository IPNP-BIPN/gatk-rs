//! Files whose contigs do not come in the order the traversal takes them. GATK 4.7.0.0 asks each
//! file's index for one interval after another, so it finds every record, in the intervals' order.

/// `name.vcf` and `name.vcf.gz`, indexed, whose records come on `contigs` one after another, under
/// a header that declares `chrA` before `chrB`.
fn vcfs(name: &str, contigs: [&str; 2]) -> [String; 2] {
    let declared = "##contig=<ID=chrA,length=1000>\n##contig=<ID=chrB,length=1000>\n";
    indexed(name, declared, contigs)
}

fn indexed(name: &str, declared: &str, contigs: [&str; 2]) -> [String; 2] {
    let dir = std::env::temp_dir().join(format!("gatk-cli-contig-order-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let plain = dir.join(format!("{name}.vcf")).display().to_string();
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    let mut text = format!("##fileformat=VCFv4.2\n{declared}{columns}\n");
    for contig in contigs {
        text += &format!("{contig}\t10\t.\tA\tC\t50\tPASS\t.\n");
        text += &format!("{contig}\t20\t.\tA\tC\t50\tPASS\t.\n");
    }
    std::fs::write(&plain, text).expect("the input");
    run(&["IndexFeatureFile", "-I", &plain]);
    let compressed = format!("{plain}.gz");
    run(&["SelectVariants", "-V", &plain, "-O", &compressed]);
    [plain, compressed]
}

fn run(args: &[&str]) {
    let args: Vec<String> = args.iter().map(|arg| arg.to_string()).collect();
    let outcome = gatk_cli::run(&args);
    assert_eq!(outcome.status, 0, "{args:?}: {}", outcome.stderr);
}

/// The sites `args` writes to its `-O`.
fn sites(args: &[&str], output: &str) -> Vec<String> {
    run(&[args, &["-O", output]].concat());
    let text = std::fs::read_to_string(output).expect("the output");
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').take(2).collect::<Vec<_>>().join(":"))
        .collect()
}

#[test]
fn a_contig_the_file_has_first_and_the_intervals_last_is_not_missed() {
    for input in vcfs("driving", ["chrB", "chrA"]) {
        for tool in [
            &["SelectVariants"][..],
            &["VariantFiltration"],
            &["VariantFiltration", "--cluster-window-size", "5"],
        ] {
            let args = [tool, &["-V", &input, "-L", "chrB", "-L", "chrA:15-30"]].concat();
            let found = sites(&args, &format!("{input}.out.vcf"));
            assert_eq!(found, ["chrA:20", "chrB:10", "chrB:20"], "{args:?}");
        }
    }
}

#[test]
fn a_track_in_another_order_is_found_all_the_same() {
    let [driving, _] = vcfs("sorted", ["chrA", "chrB"]);
    for track in vcfs("track", ["chrB", "chrA"]) {
        for (track_argument, expected) in [("--concordance", 4), ("--discordance", 0)] {
            let args = ["SelectVariants", "-V", &driving, track_argument, &track];
            let found = sites(&args, &format!("{track}.out.vcf"));
            assert_eq!(found.len(), expected, "{args:?}");
        }
    }
}

#[test]
fn a_concordance_over_intervals_takes_both_files_in_the_intervals_order() {
    let [truth, _] = vcfs("truth", ["chrA", "chrB"]);
    for evaluation in vcfs("evaluation", ["chrB", "chrA"]) {
        let summary = format!("{evaluation}.summary");
        run(&[
            "Concordance",
            "--truth",
            &truth,
            "--evaluation",
            &evaluation,
            "-L",
            "chrA",
            "-L",
            "chrB",
            "--summary",
            &summary,
        ]);
        let text = std::fs::read_to_string(&summary).expect("the summary");
        assert!(text.contains("SNP\t4\t0\t0\t"), "{text}");
    }
}

/// The index names the contigs of a file without `##contig` lines, and gives them no length.
#[test]
fn a_file_without_contig_lines_takes_its_contigs_from_its_index() {
    for bare in indexed("bare", "", ["chrB", "chrA"]) {
        let output = format!("{bare}.out.vcf");
        let args = ["SelectVariants", "-V", &bare, "-L", "chrA:15-30"];
        assert_eq!(sites(&args, &output), ["chrA:20"]);

        let whole = ["SelectVariants", "-V", &bare, "-L", "chrA", "-O", &output];
        let outcome = gatk_cli::run(&whole.map(String::from));
        assert_eq!(outcome.status, 2);
        assert!(
            outcome
                .stderr
                .contains("chrA: Invalid interval. Contig:chrA start:1 end:0"),
            "{}",
            outcome.stderr
        );
    }
}
