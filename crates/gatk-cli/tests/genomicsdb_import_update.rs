//! `GenomicsDBImport --genomicsdb-update-workspace-path`: new samples land in an existing
//! workspace as GenomicsDB 1.5.5 lays them.
//!
//! Measured against GATK 4.7.0.0 on three NA12878 chr20 GVCFs (an import of two samples, then one
//! more; an import of one, then two more in batches of one): every file of the workspace equal,
//! fragment and row-bounds names aside. What is checked here is the shape of that rule, on files
//! small enough to keep: the callsets extended, the rows numbered after the existing ones, one
//! row-bounds file and one fragment per batch and array, and nothing else of the workspace touched.

const HEADER: &str = "##fileformat=VCFv4.2\n\
    ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n\
    ##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n\
    ##contig=<ID=chr1,length=1000>\n";

fn gvcf(dir: &std::path::Path, sample: &str) -> String {
    let path = dir.join(format!("{sample}.g.vcf"));
    std::fs::write(
        &path,
        format!(
            "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n\
             chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\t.\tGT\t0/1\n"
        ),
    )
    .expect("a fixture");
    let indexed = gatk_cli::run(&[
        "IndexFeatureFile".to_string(),
        "-I".into(),
        path.display().to_string(),
    ]);
    assert_eq!(indexed.status, 0, "{}", indexed.stderr);
    path.display().to_string()
}

fn import(arguments: &[&str]) -> gatk_cli::Outcome {
    let mut argv = vec!["GenomicsDBImport".to_string()];
    argv.extend(arguments.iter().map(|argument| argument.to_string()));
    gatk_cli::run(&argv)
}

/// Every file under `dir`, by path relative to it, with its bytes.
fn files(dir: &std::path::Path) -> std::collections::BTreeMap<String, Vec<u8>> {
    let mut found = std::collections::BTreeMap::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(next) = stack.pop() {
        for entry in std::fs::read_dir(&next).expect("a directory").flatten() {
            let path = entry.path();
            if path.is_dir() {
                stack.push(path);
            } else {
                let relative = path
                    .strip_prefix(dir)
                    .expect("inside")
                    .display()
                    .to_string();
                found.insert(relative, std::fs::read(&path).expect("a file"));
            }
        }
    }
    found
}

#[test]
fn an_update_adds_rows_after_the_existing_ones_and_touches_nothing_else() {
    let root =
        std::env::temp_dir().join(format!("gatk-cli-genomicsdb-update-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let (a, b, c, d) = (
        gvcf(&root, "A"),
        gvcf(&root, "B"),
        gvcf(&root, "C"),
        gvcf(&root, "D"),
    );
    let workspace = root.join("ws");
    let workspace = workspace.display().to_string();
    let first = import(&[
        "-V",
        &a,
        "-V",
        &b,
        "-L",
        "chr1:1-100",
        "--genomicsdb-workspace-path",
        &workspace,
    ]);
    assert_eq!(first.status, 0, "{}", first.stderr);
    let before = files(std::path::Path::new(&workspace));

    // A sample already there is refused before anything is written.
    let duplicate = import(&["-V", &b, "--genomicsdb-update-workspace-path", &workspace]);
    assert_ne!(duplicate.status, 0);
    assert!(
        duplicate
            .stderr
            .contains("Duplicate sample name found: B. Sample was originally in"),
        "{}",
        duplicate.stderr
    );
    assert_eq!(files(std::path::Path::new(&workspace)), before);

    // Two more, a batch each; -L is ignored for the workspace's own intervals.
    let update = import(&[
        "-V",
        &d,
        "-V",
        &c,
        "--batch-size",
        "1",
        "-L",
        "chr1:1-10",
        "--genomicsdb-update-workspace-path",
        &workspace,
    ]);
    assert_eq!(update.status, 0, "{}", update.stderr);
    let after = files(std::path::Path::new(&workspace));
    for (path, bytes) in &before {
        if path != "callset.json" {
            assert_eq!(after.get(path), Some(bytes), "{path} changed");
        }
    }
    let callset = String::from_utf8(after["callset.json"].clone()).expect("text");
    for (row, name) in ["A", "B", "C", "D"].iter().enumerate() {
        assert!(
            callset.contains(&format!(
                "\"sample_name\": \"{name}\",\n    \"row_idx\": \"{row}\""
            )),
            "{callset}"
        );
    }
    let added: Vec<&String> = after
        .keys()
        .filter(|path| !before.contains_key(*path))
        .collect();
    let bounds: Vec<String> = added
        .iter()
        .filter(|path| path.contains("genomicsdb_meta_dir/genomicsdb_meta_"))
        .map(|path| {
            String::from_utf8(after[*path].clone())
                .expect("text")
                .split_whitespace()
                .collect()
        })
        .collect();
    let mut bounds = bounds;
    bounds.sort();
    assert_eq!(
        bounds,
        [
            "{\"lb_row_idx\":0,\"max_valid_row_idx_in_array\":2}",
            "{\"lb_row_idx\":0,\"max_valid_row_idx_in_array\":3}"
        ]
    );
    let fragments: std::collections::BTreeSet<&str> = added
        .iter()
        .filter_map(|path| path.split('/').nth(1).filter(|part| part.starts_with("__")))
        .collect();
    assert_eq!(fragments.len(), 2, "{added:?}");

    // The interval list of the workspace, and a workspace that is not there.
    let list = root.join("ws.interval_list").display().to_string();
    let listed = import(&[
        "--genomicsdb-update-workspace-path",
        &workspace,
        "--output-interval-list-to-file",
        &list,
    ]);
    assert_eq!(listed.status, 0, "{}", listed.stderr);
    assert_eq!(
        std::fs::read_to_string(&list).expect("the list"),
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nchr1\t1\t100\t+\t.\n"
    );
    let missing = root.join("nope").display().to_string();
    let absent = import(&["-V", &c, "--genomicsdb-update-workspace-path", &missing]);
    assert!(absent
        .stderr
        .contains("We require an existing valid workspace when incremental import is set"));
    std::fs::remove_dir_all(&root).ok();
}
