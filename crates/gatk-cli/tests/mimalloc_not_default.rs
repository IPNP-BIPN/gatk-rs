//! The shipped `gatk` binary keeps the system allocator: `mimalloc` is a feature a build asks for,
//! never one it gets by default (docs/speed/targets.md, entry 7). A merge once put it back in
//! `default`, and every build linked it again without a line of code changing.

/// The `[features]` table of a manifest, line by line, up to the next table.
fn feature_lines(manifest: &str) -> Vec<&str> {
    manifest
        .lines()
        .skip_while(|line| line.trim() != "[features]")
        .skip(1)
        .take_while(|line| !line.trim_start().starts_with('['))
        .collect()
}

/// Whether the manifest declares a `mimalloc` feature at all.
fn declares_mimalloc(manifest: &str) -> bool {
    feature_lines(manifest)
        .iter()
        .any(|line| line.trim_start().starts_with("mimalloc ="))
}

/// Whether `default` names `mimalloc`. A `default = [` list spread over several lines is read
/// whole, up to the line that closes it; no `default` key at all is an empty default.
fn default_names_mimalloc(manifest: &str) -> bool {
    let default: String = feature_lines(manifest)
        .into_iter()
        .skip_while(|line| !line.trim_start().starts_with("default"))
        .scan(false, |closed, line| {
            if *closed {
                return None;
            }
            *closed = line.contains(']');
            Some(line)
        })
        .collect();
    default.contains("mimalloc")
}

#[test]
fn mimalloc_is_a_feature_and_not_a_default_one() {
    let manifest = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"))
        .expect("gatk-cli's Cargo.toml");
    // The feature still exists, so `--features mimalloc` builds the binary to compare against.
    assert!(declares_mimalloc(&manifest), "the mimalloc feature is gone");
    assert!(
        !default_names_mimalloc(&manifest),
        "mimalloc is a default feature again"
    );
}

#[test]
fn the_check_sees_mimalloc_in_default() {
    // The features table as the lot's merge left it, which this test exists to refuse.
    let merged = "[features]\ndefault = [\"mimalloc\"]\nmimalloc = [\"dep:mimalloc\"]\n\n\
                  [dependencies]\n";
    assert!(default_names_mimalloc(merged));
    // Over two lines, and beside another feature.
    let spread = "[features]\ndefault = [\n  \"other\",\n  \"mimalloc\",\n]\n";
    assert!(default_names_mimalloc(spread));
    // A `mimalloc` dependency outside the table is not a default feature.
    let outside = "[features]\nmimalloc = [\"dep:mimalloc\"]\n\n[dependencies]\n\
                   mimalloc = { version = \"0.1\", optional = true }\n";
    assert!(!default_names_mimalloc(outside));
    assert!(declares_mimalloc(outside));
}
