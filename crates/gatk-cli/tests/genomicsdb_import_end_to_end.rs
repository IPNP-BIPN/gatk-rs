//! `GenomicsDBImport` replayed against GATK 4.6.2.0: its refusals, and every byte of the workspaces
//! it writes.
//!
//! Golden from `tools/readfilter-conformance/GenomicsDBImportDump.java`, which records each run's
//! command line, what it printed or why it failed, and everything in the workspace. Three things
//! differ from one run of the reference to the next and are masked on both sides: a fragment's
//! name, a batch's row-bounds file's name, and the `Date` in `vcfheader.vcf`. The array's absolute
//! path in `__array_schema.tdb` moves with the directory and is reduced to the array's own name.
//! The tiles are compared as what they inflate to (decision 0056), see `inflated`.
//!
//! All of it is skipped until a CI run has produced the golden, and the suite that freezes the
//! tool's argument declarations with it: the parser cannot read this tool's arguments before that.
//! The refusals that are the port's own are checked beside the replay, since the reference has
//! nothing to say about them.

use gatk_corpus as corpus;

/// Where the golden lands once a CI run has produced it.
const GOLDEN: &str = "../gatk-tools/tests/data/genomicsdb_import.txt.gz";

const PORT_OWN: &str = "This message is the port's own and not GATK's.";

/// Runs of a sample column htslib cannot parse: the reference answers that all went well and leaves
/// the record out of the workspace, which the port refuses to do.
const RECORD_LOST: [&str; 4] = [
    "column-int-letters",
    "column-float-letters",
    "column-undeclared",
    "column-more-values",
];

fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut characters = text.chars();
    while let Some(character) = characters.next() {
        if character != '\\' {
            out.push(character);
            continue;
        }
        match characters.next() {
            Some('t') => out.push('\t'),
            Some('n') => out.push('\n'),
            Some('\\') => out.push('\\'),
            Some(other) => {
                out.push('\\');
                out.push(other);
            }
            None => out.push('\\'),
        }
    }
    out
}

fn is_dir_named(path: &std::path::Path, prefix: &str) -> bool {
    path.is_dir()
        && path
            .file_name()
            .is_some_and(|name| name.to_string_lossy().starts_with(prefix))
}

/// The dump's `stableBytes`.
fn stable_bytes(path: &std::path::Path) -> Vec<u8> {
    let raw = std::fs::read(path).expect("a written file");
    let name = path.file_name().expect("a name").to_string_lossy();
    if name == "vcfheader.vcf" {
        let cwd = std::env::current_dir().expect("a cwd");
        let text = String::from_utf8(raw).expect("a text header");
        let text = text.replace(&format!("{}/", cwd.display()), "<cwd>/");
        let mut out = String::with_capacity(text.len());
        let mut rest = text.as_str();
        while let Some(at) = rest.find("Date=\"") {
            let (before, after) = rest.split_at(at + "Date=\"".len());
            out.push_str(before);
            out.push_str("<masked>");
            let end = after.find('"').expect("a closed Date");
            rest = &after[end..];
        }
        out.push_str(rest);
        return out.into_bytes();
    }
    if name == "__array_schema.tdb" {
        let length = i32::from_le_bytes(raw[8..12].try_into().expect("four bytes")) as usize;
        let array = String::from_utf8(raw[12..12 + length].to_vec()).expect("a path");
        let mut out = raw[..8].to_vec();
        out.extend_from_slice(array.rsplit('/').next().expect("a name").as_bytes());
        out.extend_from_slice(&raw[12 + length..]);
        return out;
    }
    raw
}

/// A tile file's zlib streams, in order, with where each starts. Bytes after the last stream, or
/// one that does not inflate, leave the file as it is, so it then differs from the reference.
fn streams(raw: &[u8]) -> Option<Vec<(usize, Vec<u8>)>> {
    let mut found = Vec::new();
    let mut at = 0;
    while at < raw.len() {
        let mut inflate = flate2::Decompress::new(true);
        let mut out = Vec::with_capacity(1 << 16);
        loop {
            out.reserve(1 << 16);
            let before = inflate.total_in() as usize;
            let written = out.len();
            let status = inflate
                .decompress_vec(
                    &raw[at + before..],
                    &mut out,
                    flate2::FlushDecompress::Finish,
                )
                .ok()?;
            if status == flate2::Status::StreamEnd {
                break;
            }
            if inflate.total_in() as usize == before && out.len() == written {
                return None;
            }
        }
        found.push((at, out));
        at += inflate.total_in() as usize;
    }
    Some(found)
}

/// Decision 0056 compares what a workspace holds, not how its deflate chose matches: the port's
/// zlib-rs writes other streams than the reference's C zlib. So each fragment's tile files become
/// their inflated tiles, length-prefixed, and `__book_keeping.tdb.gz` its gunzipped bytes with each
/// offset into a tile file (the one thing a different deflate moves) replaced by the number of the
/// stream it points at. An offset is checked to fall on a stream start of a file of that fragment
/// (or on its end, for an empty var tile); one that does not stays as it is and so differs.
fn inflated(rows: Vec<(String, Option<Vec<u8>>)>) -> Vec<(String, Option<Vec<u8>>)> {
    let in_fragment = |name: &str| {
        name.rsplit('/')
            .nth(1)
            .is_some_and(|dir| dir.starts_with("fragment-"))
    };
    let leaf = |name: &str| name.rsplit('/').next().expect("a name").to_string();
    let is_tiles = |name: &str| {
        in_fragment(name) && name.ends_with(".tdb") && leaf(name) != "__tiledb_fragment.tdb"
    };
    // Per fragment: every tile file's stream starts and length, by name.
    let mut starts: std::collections::BTreeMap<String, Vec<(String, Vec<usize>, usize)>> =
        Default::default();
    let mut out = Vec::with_capacity(rows.len());
    for (name, bytes) in &rows {
        let Some(raw) = bytes.as_ref().filter(|_| is_tiles(name)) else {
            continue;
        };
        if let Some(found) = streams(raw) {
            let fragment = name.rsplit_once('/').expect("a fragment").0.to_string();
            let at = found.iter().map(|(at, _)| *at).collect();
            starts
                .entry(fragment)
                .or_default()
                .push((leaf(name), at, raw.len()));
        }
    }
    for (name, bytes) in rows {
        let Some(raw) = bytes.as_ref() else {
            out.push((name, bytes));
            continue;
        };
        if is_tiles(&name) {
            let Some(found) = streams(raw) else {
                out.push((name, bytes));
                continue;
            };
            let mut flat = Vec::new();
            for (_, tile) in found {
                flat.extend_from_slice(&(tile.len() as u64).to_le_bytes());
                flat.extend_from_slice(&tile);
            }
            out.push((name, Some(flat)));
        } else if in_fragment(&name) && leaf(&name) == "__book_keeping.tdb.gz" {
            let fragment = name.rsplit_once('/').expect("a fragment").0.to_string();
            let files = starts.remove(&fragment).unwrap_or_default();
            let mut plain = Vec::new();
            let gunzipped =
                std::io::Read::read_to_end(&mut flate2::read::GzDecoder::new(&raw[..]), &mut plain);
            match gunzipped.ok().and_then(|_| renumber(&plain, &files)) {
                Some(stable) => out.push((name, Some(stable))),
                None => out.push((name, bytes)),
            }
        } else {
            out.push((name, bytes));
        }
    }
    out
}

/// The book-keeping's tail, as the writer lays it out: a list of tile offsets per attribute and
/// one for the coordinates, a list of var-tile offsets and one of var-tile sizes per attribute
/// (empty for a fixed one), then the last tile's cell count. Its length follows from the counts of
/// attributes, var attributes and tiles, which the fragment's files give.
fn renumber(plain: &[u8], files: &[(String, Vec<usize>, usize)]) -> Option<Vec<u8>> {
    let var = files
        .iter()
        .filter(|(name, ..)| name.ends_with("_var.tdb"))
        .count();
    let fixed = files
        .iter()
        .filter(|(name, ..)| !name.ends_with("_var.tdb") && name != "__coords.tdb")
        .count();
    let tiles = files
        .iter()
        .find(|(name, ..)| name == "__coords.tdb")?
        .1
        .len();
    let words = (fixed + 1) * (1 + tiles) + 2 * fixed + 2 * var * tiles + 1;
    let head = plain.len().checked_sub(words * 8)?;
    let word = |index: usize| -> i64 {
        i64::from_le_bytes(
            plain[head + index * 8..head + index * 8 + 8]
                .try_into()
                .expect("8 bytes"),
        )
    };
    let mut stable = plain[..head].to_vec();
    let mut index = 0;
    // Where `offset` falls among one file's stream starts, or None if it is no start nor its end.
    let number = |offset: i64, at: &[usize], length: usize| -> Option<i64> {
        let offset = usize::try_from(offset).ok()?;
        match at.binary_search(&offset) {
            Ok(found) => Some(found as i64),
            Err(found) if offset == length => Some(found as i64),
            Err(_) => None,
        }
    };
    for section in 0..2 {
        let lists = if section == 0 { fixed + 1 } else { fixed };
        for _ in 0..lists {
            let count = usize::try_from(word(index)).ok()?;
            let offsets: Vec<i64> = (0..count).map(|at| word(index + 1 + at)).collect();
            index += 1 + count;
            stable.extend_from_slice(&(count as i64).to_le_bytes());
            // The file whose every stream start, in order, these offsets can name.
            let numbered = files.iter().find_map(|(name, at, length)| {
                let wanted = if section == 0 {
                    !name.ends_with("_var.tdb")
                } else {
                    name.ends_with("_var.tdb")
                };
                if !wanted {
                    return None;
                }
                let renamed: Option<Vec<i64>> = offsets
                    .iter()
                    .map(|offset| number(*offset, at, *length))
                    .collect();
                // Each tile starts where the one before it ends, so no stream is passed over: that
                // would be another attribute's file.
                renamed.filter(|renamed| {
                    renamed.windows(2).all(|pair| pair[1] - pair[0] <= 1)
                        && (section == 1 || renamed.len() == at.len())
                })
            });
            match (count, numbered) {
                (0, _) => {}
                (_, Some(renamed)) => renamed
                    .iter()
                    .for_each(|value| stable.extend_from_slice(&value.to_le_bytes())),
                (_, None) => return None,
            }
        }
    }
    stable.extend_from_slice(&plain[head + index * 8..]);
    Some(stable)
}

/// The dump's `stableName` walk: each path under the workspace, fragments and row bounds numbered.
fn workspace_rows(workspace: &std::path::Path) -> Vec<(String, Option<Vec<u8>>)> {
    fn walk(dir: &std::path::Path, prefix: &str, found: &mut Vec<(String, Option<Vec<u8>>)>) {
        let entries: Vec<std::path::PathBuf> = std::fs::read_dir(dir)
            .expect("a directory")
            .flatten()
            .map(|entry| entry.path())
            .collect();
        let mut fragments: Vec<&std::path::PathBuf> = entries
            .iter()
            .filter(|path| is_dir_named(path, "__"))
            .collect();
        fragments.sort_by_key(|path| {
            let name = path.file_name().expect("a name").to_string_lossy();
            name.rsplit('_')
                .next()
                .and_then(|stamp| stamp.parse::<u128>().ok())
                .expect("a fragment's timestamp")
        });
        let mut metas: Vec<&std::path::PathBuf> = entries
            .iter()
            .filter(|path| {
                !path.is_dir()
                    && path
                        .file_name()
                        .is_some_and(|name| name.to_string_lossy().starts_with("genomicsdb_meta_"))
            })
            .collect();
        metas.sort_by_key(|path| std::fs::read(path).expect("a row-bounds file"));
        for path in &entries {
            let name = path
                .file_name()
                .expect("a name")
                .to_string_lossy()
                .to_string();
            let stable = if let Some(index) = fragments.iter().position(|one| *one == path) {
                format!("fragment-{index}")
            } else if let Some(index) = metas.iter().position(|one| *one == path) {
                format!("genomicsdb_meta_{index}.json")
            } else {
                name
            };
            let relative = if prefix.is_empty() {
                stable
            } else {
                format!("{prefix}/{stable}")
            };
            if path.is_dir() {
                found.push((relative.clone(), None));
                walk(path, &relative, found);
            } else {
                found.push((relative, Some(stable_bytes(path))));
            }
        }
    }
    let mut found = Vec::new();
    if workspace.is_dir() {
        walk(workspace, "", &mut found);
    }
    found.sort();
    found
}

fn replay(text: &str, root: &std::path::Path) {
    std::fs::create_dir_all(root.join("genomicsdb-dump")).expect("a scratch directory");
    std::env::set_current_dir(root).expect("the scratch directory");
    let cwd = std::env::current_dir()
        .expect("a cwd")
        .display()
        .to_string();

    let mut labels = Vec::new();
    for line in text.lines() {
        let fields: Vec<&str> = line.splitn(3, '\t').collect();
        match fields[..] {
            ["input", name, encoded] => {
                let path = format!("genomicsdb-dump/{name}");
                std::fs::write(&path, corpus::decode_base64(encoded)).expect("a fixture");
                if name != "noindex.g.vcf" {
                    // An input that does not index is refused before its index is looked at.
                    gatk_cli::run(&["IndexFeatureFile", "-I", &path].map(String::from));
                }
            }
            ["argv", label, _] => labels.push(label.to_string()),
            _ => {}
        }
    }
    assert!(!labels.is_empty(), "the golden holds no runs");
    let row = |kind: &str, label: &str| -> Option<String> {
        let prefix = format!("{kind}\t{label}\t");
        text.lines()
            .find(|line| line.starts_with(&prefix))
            .map(|line| unescape(&line[prefix.len()..]))
    };
    let mut failures = Vec::new();
    for label in &labels {
        let argv: Vec<String> = row("argv", label)
            .expect("a command line")
            .split('\t')
            .map(|word| word.replace("<cwd>/", &format!("{cwd}/")))
            .collect();
        // An update's first import is a run of its own into the same workspace.
        let place = label.strip_suffix("-first").unwrap_or(label);
        let out_dir = root.join("genomicsdb-dump/out").join(place);
        std::fs::create_dir_all(&out_dir).expect("an output directory");
        if let Some((name, encoded)) = row("place", label)
            .as_deref()
            .and_then(|row| row.split_once('\t'))
        {
            std::fs::write(
                out_dir.join("ws").join(name),
                corpus::decode_base64(encoded),
            )
            .expect("a file of the workspace");
        }
        let ran = gatk_cli::run(&argv);
        let died = text.contains(&format!("\ndied\t{label}\t"));
        if died || RECORD_LOST.contains(&label.as_str()) {
            if ran.status != 3 || !ran.stderr.contains(PORT_OWN) || out_dir.join("ws").exists() {
                failures.push(format!(
                    "{label}: not refused: {} {}",
                    ran.status, ran.stderr
                ));
            }
            continue;
        }
        let stderr = ran.stderr.replace(&format!("{cwd}/"), "<cwd>/");
        match row("error", label) {
            Some(error) => {
                let (class, message) = error.split_once(':').unwrap_or((error.as_str(), ""));
                let status = if class.starts_with("org.broadinstitute.barclay") {
                    1
                } else if class.contains("hellbender.exceptions.UserException")
                    || class.contains("UnableToCreateGenomicsDBWorkspace")
                {
                    2
                } else {
                    3
                };
                if ran.status != status
                    || (message != "null" && !stderr.contains(message))
                    || (status == 3 && !stderr.contains(class))
                {
                    failures.push(format!(
                        "{label}: status {}, reference refused with {error:?}; stderr {stderr:?}",
                        ran.status
                    ));
                }
                continue;
            }
            None if ran.status != 0 => {
                failures.push(format!("{label}: status {}: {stderr}", ran.status));
                continue;
            }
            None => {}
        }
        let returned = row("returned", label).expect("a returned row");
        let expected = format!(
            "{}Tool returned:\n{returned}\n",
            row("stdout", label).expect("a stdout row")
        );
        let stdout = ran.stdout.replace(&format!("{cwd}/"), "<cwd>/");
        if stdout != expected {
            failures.push(format!(
                "{label}: stdout {stdout:?}, reference {expected:?}"
            ));
        }

        let mut reference: Vec<(String, Option<Vec<u8>>)> = Vec::new();
        let dir_prefix = format!("dir\t{label}\t");
        let file_prefix = format!("file\t{label}\t");
        for line in text.lines() {
            if let Some(name) = line.strip_prefix(&dir_prefix) {
                reference.push((name.to_string(), None));
            } else if let Some(rest) = line.strip_prefix(&file_prefix) {
                let (name, encoded) = rest.split_once('\t').expect("a file row");
                reference.push((name.to_string(), Some(corpus::decode_base64(encoded))));
            }
        }
        reference.sort();
        let reference = inflated(reference);
        let produced = inflated(workspace_rows(&out_dir.join("ws")));
        let names = |rows: &[(String, Option<Vec<u8>>)]| -> Vec<String> {
            rows.iter().map(|(name, _)| name.clone()).collect()
        };
        // An update's first import is seen in what the update leaves.
        if place != label {
            continue;
        }
        if names(&produced) != names(&reference) {
            failures.push(format!(
                "{label}: files {:?}, reference {:?}",
                names(&produced),
                names(&reference)
            ));
            continue;
        }
        for ((name, ours), (_, theirs)) in produced.iter().zip(&reference) {
            if ours != theirs {
                failures.push(format!("{label}/{name} differs from the reference"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

const HEADER: &str = "##fileformat=VCFv4.2\n\
    ##FILTER=<ID=PASS,Description=\"All filters passed\">\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n\
    ##INFO=<ID=END,Number=1,Type=Integer,Description=\"end\">\n\
    ##contig=<ID=chr1,length=1000>\n\
    ##contig=<ID=chr2,length=500>\n";

fn vcf(sample: &str, records: &str) -> String {
    format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n{records}")
}

/// What this port refuses says so, is not a user error of GATK's, and leaves no workspace.
fn refusals(root: &std::path::Path) {
    let dir = root.join("refusals");
    std::fs::create_dir_all(&dir).expect("a directory");
    std::env::set_current_dir(&dir).expect("the directory");
    let record = "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\t.\tGT\t0/1\n";
    for (name, text) in [
        ("a.g.vcf", vcf("A", record)),
        ("b.g.vcf", vcf("B", record)),
        (
            "undeclared.g.vcf",
            vcf(
                "U",
                "chr1\t5\t.\tA\tC,<NON_REF>\t.\t.\tNOT_IN_HEADER=1\tGT\t0/1\n",
            ),
        ),
    ] {
        std::fs::write(name, text).expect("a fixture");
        let ran = gatk_cli::run(&["IndexFeatureFile", "-I", name].map(String::from));
        assert_eq!(ran.status, 0, "{}", ran.stderr);
    }
    for name in ["a.g.vcf", "b.g.vcf"] {
        let packed = format!("{name}.gz");
        let ran = gatk_cli::run(&["SelectVariants", "-V", name, "-O", &packed].map(String::from));
        assert_eq!(ran.status, 0, "{}", ran.stderr);
    }
    let to = |list: &[&str]| -> Vec<String> { list.iter().map(|s| (*s).to_string()).collect() };
    let line = |workspace: &str, rest: &str| {
        let line = format!("--genomicsdb-workspace-path {workspace} -L chr1 {rest}");
        to(&line.split(' ').collect::<Vec<_>>())
    };
    for (label, rest) in [
        (
            "undeclared-field",
            line("ws-undeclared", "-V undeclared.g.vcf"),
        ),
        // GATK's process is aborted by its native library.
        (
            "no-segment",
            line("ws-segment", "-V a.g.vcf --genomicsdb-segment-size 0"),
        ),
        // GATK imports the first sample and says nothing of the second.
        (
            "negative-batch",
            line(
                "ws-batch",
                "-V a.g.vcf.gz -V b.g.vcf.gz --batch-size -1 --bypass-feature-reader",
            ),
        ),
    ] {
        let mut argv = vec!["GenomicsDBImport".to_string()];
        argv.extend(rest.clone());
        let ran = gatk_cli::run(&argv);
        assert_ne!(ran.status, 0, "{label}");
        assert!(ran.stderr.contains(PORT_OWN), "{label}: {}", ran.stderr);
        for argument in rest.iter().filter(|argument| argument.starts_with("ws-")) {
            assert!(
                !std::path::Path::new(argument).exists(),
                "{label} left {argument} behind"
            );
        }
    }
}

#[test]
fn the_workspace_is_the_references_and_the_refusals_say_whose_they_are() {
    let root = std::env::temp_dir().join("gatk-cli-genomicsdb-import");
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("a scratch directory");
    let root = root.canonicalize().expect("a scratch directory");
    let golden = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(GOLDEN);
    if !golden.exists() {
        eprintln!("skipping: {GOLDEN} and the tool's declarations are frozen from a CI run");
        return;
    }
    refusals(&root);
    let text = corpus::read_golden(&golden);
    replay(&text, &root);
}
