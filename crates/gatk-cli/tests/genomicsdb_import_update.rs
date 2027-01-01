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

/// `gatk_cli::run` shares process state between tools, so the tests here take turns.
static SERIAL: std::sync::Mutex<()> = std::sync::Mutex::new(());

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
    let _turn = SERIAL
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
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
    let e = gvcf(&root, "E");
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

    // An update that fails in its second batch leaves the workspace as it was.
    let broken = gvcf(&root, "F");
    let text = std::fs::read_to_string(&broken).expect("the fixture");
    std::fs::write(&broken, text.replace("GT\t0/1", "GT\t0/x")).expect("the fixture");
    let consolidate = |variants: &[&str]| {
        let mut arguments = vec!["--consolidate", "--batch-size", "1"];
        arguments.extend(variants.iter().flat_map(|path| ["-V", path]));
        arguments.extend(["--genomicsdb-update-workspace-path", &workspace]);
        import(&arguments)
    };
    let refused = consolidate(&[&e, &broken]);
    assert_eq!(refused.status, 3, "{}", refused.stderr);
    assert!(
        refused.stderr.contains("This message is the port's own"),
        "{}",
        refused.stderr
    );
    assert_eq!(files(std::path::Path::new(&workspace)), after);

    // A consolidated one leaves a single fragment and a single row-bounds file.
    let consolidated = consolidate(&[&e]);
    assert_eq!(consolidated.status, 0, "{}", consolidated.stderr);
    let whole = files(std::path::Path::new(&workspace));
    let count = |ending: &str| whole.keys().filter(|path| path.ends_with(ending)).count();
    assert_eq!(count("/__book_keeping.tdb.gz"), 1);
    let meta = "genomicsdb_meta_dir/genomicsdb_meta_";
    assert_eq!(whole.keys().filter(|path| path.contains(meta)).count(), 1);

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

/// `--output-interval-list-to-file` prints the arrays as the file system lists them, as GATK
/// 4.7.0.0 does: measured on twelve contigs, one array each and merged into seven and twelve.
#[test]
fn the_interval_list_is_in_the_folder_s_order() {
    let _turn = SERIAL
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let root =
        std::env::temp_dir().join(format!("gatk-cli-genomicsdb-list-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let (workspace, list) = (root.join("ws"), root.join("list"));
    let (at, listed) = (workspace.display().to_string(), list.display().to_string());
    let input = gvcf(&root, "A");
    let intervals: Vec<String> = (0..12)
        .map(|n| format!("chr1:{}-{}", n * 50 + 1, n * 50 + 20))
        .collect();
    let mut arguments = vec!["-V", &input, "--genomicsdb-workspace-path", &at];
    for interval in &intervals {
        arguments.extend(["-L", interval]);
    }
    let made = import(&arguments);
    assert_eq!(made.status, 0, "{}", made.stderr);
    let asked = import(&[
        "--genomicsdb-update-workspace-path",
        &at,
        "--output-interval-list-to-file",
        &listed,
    ]);
    assert_eq!(asked.status, 0, "{}", asked.stderr);
    let printed: Vec<String> = std::fs::read_to_string(&list)
        .expect("the list")
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| line.split('\t').take(3).collect::<Vec<_>>().join("$"))
        .collect();
    let folder: Vec<String> = std::fs::read_dir(&workspace)
        .expect("the workspace")
        .flatten()
        .filter_map(|entry| entry.file_name().into_string().ok())
        .filter(|name| name.contains('$'))
        .collect();
    assert_eq!(printed.len(), 12);
    assert_eq!(printed, folder);
    std::fs::remove_dir_all(&root).ok();
}

/// `--consolidate` over batches leaves what one batch of every sample writes, as TileDB's
/// consolidation does (measured on GATK 4.7.0.0): the same files, fragment names aside.
#[test]
fn consolidated_batches_are_one_batch() {
    let _turn = SERIAL
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let root = std::env::temp_dir().join(format!(
        "gatk-cli-genomicsdb-consolidate-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let inputs: Vec<String> = ["A", "B", "C"]
        .iter()
        .map(|name| gvcf(&root, name))
        .collect();
    let run = |name: &str, extra: &[&str]| {
        // The same workspace path each time: `__array_schema.tdb` records it.
        let workspace = root.join("ws").display().to_string();
        let _ = std::fs::remove_dir_all(&workspace);
        let mut arguments = vec![
            "-L",
            "chr1:1-100",
            "--genomicsdb-workspace-path",
            &workspace,
        ];
        for input in &inputs {
            arguments.extend(["-V", input.as_str()]);
        }
        arguments.extend(extra);
        let ran = import(&arguments);
        assert_eq!(ran.status, 0, "{name}: {}", ran.stderr);
        files(std::path::Path::new(&workspace))
            .into_iter()
            .map(|(path, bytes)| {
                let masked: Vec<String> = path
                    .split('/')
                    .map(|part| {
                        if part.starts_with("__") && !part.contains('.') {
                            "<fragment>".to_string()
                        } else if part.starts_with("genomicsdb_meta_")
                            && part != "genomicsdb_meta_dir"
                            && !part.contains("column")
                        {
                            "<meta>".to_string()
                        } else {
                            part.to_string()
                        }
                    })
                    .collect();
                (masked.join("/"), bytes)
            })
            .collect::<std::collections::BTreeMap<_, _>>()
    };
    let one = run("one batch", &[]);
    let consolidated = run("consolidated", &["--batch-size", "1", "--consolidate"]);
    let date = |bytes: &Vec<u8>| -> Vec<u8> {
        String::from_utf8_lossy(bytes)
            .lines()
            .filter(|line| !line.starts_with("##GATKCommandLine"))
            .collect::<Vec<_>>()
            .join("\n")
            .into_bytes()
    };
    assert_eq!(one.len(), consolidated.len());
    for (path, bytes) in &one {
        let other = &consolidated[path];
        if path == "vcfheader.vcf" {
            assert_eq!(date(bytes), date(other));
        } else {
            assert_eq!(bytes, other, "{path}");
        }
    }
    std::fs::remove_dir_all(&root).ok();
}

/// The third column of a sample map names the input's index, which need not lie beside the input.
#[test]
fn a_sample_map_names_the_index_of_an_input_that_has_none_beside_it() {
    let _turn = SERIAL
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner());
    let root =
        std::env::temp_dir().join(format!("gatk-cli-genomicsdb-index-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(root.join("elsewhere")).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let input = gvcf(&root, "A");
    let index = root.join("elsewhere/A.idx").display().to_string();
    std::fs::rename(format!("{input}.idx"), &index).expect("an index");
    let map = root.join("map.txt").display().to_string();
    for (named, status) in [(format!("\t{index}"), 0), (String::new(), 2)] {
        std::fs::write(&map, format!("A\t{input}{named}\n")).expect("a sample map");
        let workspace = root.join(format!("ws{status}")).display().to_string();
        let run = import(&[
            "--sample-name-map",
            &map,
            "-L",
            "chr1:1-100",
            "--genomicsdb-workspace-path",
            &workspace,
        ]);
        assert_eq!(run.status, status, "{}", run.stderr);
        assert_eq!(run.stderr.contains("An index is required"), status == 2);
    }
    std::fs::remove_dir_all(&root).expect("a scratch directory");
}
