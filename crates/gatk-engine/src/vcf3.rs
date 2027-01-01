//! `VCF3Codec`, which GATK registers beside `VCFCodec`: a VCF 3.3 is a feature file too.
//!
//! The two codecs share their reader and differ in what a line may say, so a version 3 file is read
//! as the version 4 text that says the same:
//!
//! - a header line's values come in a fixed order, without their names (`VCF3Parser`), and an
//!   unbounded number is `-1`;
//! - a record that passed has the FILTER `0`, `PASS` being a filter like any other.
//!
//! Picard's `VCFFileReader` knows `VCFCodec` alone and refuses such a file: its readers do not come
//! here.
//!
//! Ported from `htsjdk.variant.vcf.VCF3Codec` and `VCF3Parser` (htsjdk 5.0.0).

use std::borrow::Cow;

/// `VCF3Codec.canDecode`, over a file's first bytes, plain or gzip.
pub use htsjdk_tribble::vcf::can_decode_v3 as can_decode;

/// A feature file's text, in version 4's words when it is a VCF 3.3.
pub fn text(text: String) -> String {
    if can_decode(text.as_bytes()) {
        lines(&text)
    } else {
        text
    }
}

/// [`line`] of every line.
pub fn lines(text: &str) -> String {
    let lines = text.lines().flat_map(|one| [line(one), "\n".into()]);
    lines.collect()
}

/// A line of a VCF 3.3 in version 4's words. One `VCF3Codec` refuses becomes one `VCFCodec` refuses,
/// GATK's refusal of a header not saying why.
pub fn line(line: &str) -> Cow<'_, str> {
    if line == "##fileformat=VCFv3.3" {
        return "##fileformat=VCFv4.0".into();
    }
    // `VCF3Parser` is given no order for a contig's values, and throws.
    if line.starts_with("##contig=") {
        return "##INFO=<>".into();
    }
    let compound = &["ID", "Number", "Type", "Description"][..];
    let kinds = [
        ("##INFO=", compound),
        ("##FORMAT=", compound),
        ("##FILTER=", &["ID", "Description"][..]),
    ];
    for (kind, names) in kinds {
        let Some(values) = line.strip_prefix(kind) else {
            continue;
        };
        let mut quoted = false;
        let values: Vec<String> = values
            .split(|c| {
                quoted ^= c == '"';
                c == ',' && !quoted
            })
            .map(|value| value.replace('"', ""))
            .collect();
        if values.len() != names.len() {
            return line.into();
        }
        let named: Vec<String> = (names.iter().zip(&values))
            .map(|(name, value)| match (*name, &value[..]) {
                ("Description", _) => format!("{name}=\"{}\"", value.replace('\\', "\\\\")),
                ("Number", "-1") => "Number=.".to_string(),
                ("Number", "A" | "R" | "G") => format!("{name}={value}"),
                ("Number", _) if value.parse::<i32>().is_err() => "Number=none".to_string(),
                _ => format!("{name}={value}"),
            })
            .collect();
        return format!("{kind}<{}>", named.join(",")).into();
    }
    let mut fields: Vec<&str> = line.splitn(8, '\t').collect();
    match fields.get_mut(6) {
        Some(filter) if *filter == "0" => *filter = "PASS",
        // Twice, which version 4 reads as one filter of that name.
        Some(filter) if *filter == "PASS" => *filter = "PASS;PASS",
        _ => return line.into(),
    }
    fields.join("\t").into()
}

#[cfg(test)]
mod tests {
    /// What GATK 4.7.0.0's `SelectVariants` writes back of such lines, or refuses them.
    #[test]
    fn a_line_says_the_same_in_version_4() {
        let same = |three: &str, four: &str| assert_eq!(super::line(three), four);
        same("##fileformat=VCFv3.3", "##fileformat=VCFv4.0");
        same("##fileformat=VCFv3.2", "##fileformat=VCFv3.2");
        same("##source=me", "##source=me");
        same(
            "##INFO=XX,-1,Integer,\"Any, number\\of them\"",
            "##INFO=<ID=XX,Number=.,Type=Integer,Description=\"Any, number\\\\of them\">",
        );
        same(
            "##FILTER=q10,\"Below 10\"",
            "##FILTER=<ID=q10,Description=\"Below 10\">",
        );
        same("##INFO=XX,1,Integer", "##INFO=XX,1,Integer");
        for refused in [
            "XX,.,Integer,\"a\"",
            "<ID=XX,Number=1,Type=Integer,Description=\"a\">",
        ] {
            let line = super::line(&format!("##INFO={refused}")).into_owned();
            assert!(line.contains("Number=none"), "{line}");
        }
        let record = |filter: &str| format!("1\t5\t.\tA\tC\t9\t{filter}\tDP=0\tGT\t0/1");
        same(&record("0"), &record("PASS"));
        same(&record("PASS"), &record("PASS;PASS"));
        same(&record("q10"), &record("q10"));
    }
}
