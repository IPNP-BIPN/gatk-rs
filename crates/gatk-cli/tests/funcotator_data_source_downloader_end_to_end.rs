//! `FuncotatorDataSourceDownloader --extract-after-download` against GATK 4.7.0.0, through the
//! command line: an archive with a name in each of the two long spellings, GNU's and pax's, and a
//! link. Golden from `tools/readfilter-conformance/FuncotatorDataSourceDownloaderDump.java`.

use gatk_corpus as corpus;
use sha2::Digest;

/// The tree as the dump prints it: a directory by its path, a file with its digest, a link with its
/// target.
fn tree(root: &std::path::Path, at: &str, lines: &mut Vec<String>) {
    let path = root.join(at);
    if let Ok(target) = std::fs::read_link(&path) {
        lines.push(format!("{at} -> {}", target.display()));
    } else if path.is_dir() {
        lines.push(at.to_string());
        let mut names: Vec<_> = std::fs::read_dir(&path)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .collect();
        names.sort();
        for name in names {
            tree(root, &format!("{at}/{name}"), lines);
        }
    } else {
        let sum = sha2::Sha256::digest(std::fs::read(&path).unwrap());
        let sum: String = sum.iter().map(|byte| format!("{byte:02x}")).collect();
        lines.push(format!("{at}={sum}"));
    }
}

#[test]
fn the_archive_is_unpacked_as_gatk_unpacks_it() {
    let golden = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/funcotator_data_source_downloader.txt.gz"),
    );
    let lines = |prefix: &str| -> Vec<&str> {
        golden
            .lines()
            .filter_map(|line| line.strip_prefix(prefix))
            .collect()
    };
    let dir = std::env::temp_dir().join(format!("gatk-cli-funco-ds-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("tree")).unwrap();
    let archive = corpus::decode_base64(lines("fixture\tlinks=")[0]);
    std::fs::write(dir.join("links.tar.gz"), archive).unwrap();
    std::fs::write(dir.join("plain.sha256"), "not read\n").unwrap();
    let path = |name: &str| dir.join(name).display().to_string();
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_gatk-rs"))
        .args([
            "FuncotatorDataSourceDownloader",
            "-O",
            &path("tree/links.tar.gz"),
        ])
        .args([
            "--testing-override-path-for-datasources",
            &path("links.tar.gz"),
        ])
        .args([
            "--testing-override-path-for-datasources-sha256",
            &path("plain.sha256"),
        ])
        .args(["--extract-after-download", "true"])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{stderr}");
    let mut ours = Vec::new();
    tree(&dir.join("tree"), "ds", &mut ours);
    assert_eq!(ours, lines("tree\t"));
    std::fs::remove_dir_all(&dir).unwrap();
}
