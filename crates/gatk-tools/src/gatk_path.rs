//! The names Java gives a file in GATK's messages and headers.

/// `File.getAbsolutePath`: the working directory in front of a relative name, and nothing else.
///
/// Java does not normalise here, and the empty path is the working directory ITSELF rather than a
/// trailing separator on it, which is what makes `--annotated-intervals=` print `/work`.
pub fn absolute_path(path: &str) -> String {
    if path.starts_with('/') {
        return path.to_string();
    }
    let working = std::env::current_dir()
        .map(|directory| directory.display().to_string())
        .unwrap_or_default();
    if path.is_empty() {
        working
    } else {
        format!("{working}/{path}")
    }
}

/// `Path.toUri().toString()` for a local path: `file://` in front of the ABSOLUTE path, the
/// characters a URI cannot carry escaped, and a trailing slash when the path is an existing
/// directory.
pub fn file_uri(path: &str) -> String {
    let absolute = absolute_path(path);
    let mut out = String::from("file:///");
    for byte in absolute.bytes() {
        // A `Path` keeps no empty name: `a//b` is `a/b`.
        if byte == b'/' && out.ends_with('/') {
            continue;
        }
        let keep = byte.is_ascii_alphanumeric() || b"/-_.!~*'()@&=+$,;:".contains(&byte);
        if keep {
            out.push(byte as char);
        } else {
            out.push_str(&format!("%{byte:02X}"));
        }
    }
    if std::path::Path::new(&absolute).is_dir() && !out.ends_with('/') {
        out.push('/');
    }
    out
}
