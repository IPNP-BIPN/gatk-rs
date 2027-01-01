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

/// The local path of a `file:` URI, for an argument whose class is an `HtsPath`: `None` for a text
/// that is no such URI, which is then the path itself.
pub fn of_file_uri(text: &str) -> Option<String> {
    let path = text.strip_prefix("file:")?;
    let path = path.strip_prefix("//").unwrap_or(path);
    if !path.starts_with('/') || path.contains(['?', '#']) {
        return None;
    }
    let mut parts = path.split('%');
    let mut bytes = parts.next()?.as_bytes().to_vec();
    for part in parts {
        let escaped = part.get(..2)?;
        bytes.push(u8::from_str_radix(escaped, 16).ok()?);
        bytes.extend(&part.as_bytes()[2..]);
    }
    let plain = |byte: u8| !byte.is_ascii_control() && !b" \"<>\\^`{|}".contains(&byte);
    path.bytes()
        .all(plain)
        .then(|| String::from_utf8(bytes).ok())?
}

#[cfg(test)]
mod tests {
    use super::of_file_uri;

    #[test]
    fn a_file_uri_names_a_local_path() {
        for (text, path) in [
            ("file:///d/a%20b.vcf", Some("/d/a b.vcf")),
            ("file:/d/%C3%A9.vcf", Some("/d/\u{e9}.vcf")),
            ("file://host/a.vcf", None),
            ("file:///d/a b.vcf", None),
            ("file:///d/a%2", None),
            ("/d/a%20b.vcf", None),
            ("gendb:///d", None),
        ] {
            assert_eq!(of_file_uri(text).as_deref(), path, "{text}");
        }
    }
}
