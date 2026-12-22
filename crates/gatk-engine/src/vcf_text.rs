//! A VCF data line as GATK writes it, made readable by a strict reader.
//!
//! GATK 4.7.0.0 writes an allele-specific INFO value with an empty element where an allele has no
//! data: Mutect2's GVCF carries `AS_MQ=57.52,`, the second element being `<NON_REF>`'s. VCF 4.5
//! §1 says "Zero length fields are not allowed, a dot (.) must be used instead", and §1.6.1.8
//! gives INFO as `key[=value[,...,value]]`. noodles refuses the line and keeps refusing it
//! (zaeleus/noodles#514); bcftools 1.25 reads the empty element as missing. Reading goes through
//! [`fill_empty_list_elements`] first, so `57.52,` is read as `57.52,.`, and so does writing: the
//! port writes `AS_MQ=57.52,.` where GATK 4.7.0.0 writes `AS_MQ=57.52,`, a deliberate divergence
//! (decision 0056, Benjamin, 2026-12-09) with the same value, both meaning missing.

use std::borrow::Cow;

/// `line` with every empty element of an INFO list value replaced by `.`.
///
/// A whole empty value (`NS=`) is left as it is, an error for the reader as it is for noodles.
/// Header lines and lines without an INFO column come back unchanged. FORMAT values are not
/// touched: no golden written by GATK has an empty element there.
///
/// shortcut: the rewrite does not look at the header, so a `Number=1` String value holding `a,,b`
/// would become `a,.,b`; no golden has one, make it header-aware if one turns up.
pub fn fill_empty_list_elements(line: &str) -> Cow<'_, str> {
    if line.starts_with('#') {
        return Cow::Borrowed(line);
    }
    let Some(info) = line.split('\t').nth(7) else {
        return Cow::Borrowed(line);
    };
    // Almost every line has none: an empty element leaves one of these, whatever is around it.
    let bytes = info.as_bytes();
    if !bytes.ends_with(b",")
        && !(bytes.windows(2)).any(|pair| matches!(pair, b"=," | b",," | b",;"))
    {
        return Cow::Borrowed(line);
    }
    let fixed: Vec<String> = info
        .split(';')
        .map(|entry| match entry.split_once('=') {
            Some((key, v)) if v.contains(',') => {
                let v: Vec<&str> = v
                    .split(',')
                    .map(|e| if e.is_empty() { "." } else { e })
                    .collect();
                format!("{key}={}", v.join(","))
            }
            _ => entry.to_string(),
        })
        .collect();
    let fixed = fixed.join(";");
    if fixed == info {
        return Cow::Borrowed(line);
    }
    let mut columns: Vec<&str> = line.split('\t').collect();
    columns[7] = &fixed;
    Cow::Owned(columns.join("\t"))
}

#[cfg(test)]
mod tests {
    use super::fill_empty_list_elements as fill;

    fn info(i: &str) -> String {
        format!("chr1\t10\t.\tA\tC,<NON_REF>\t.\t.\t{i}\tGT\t0/1")
    }

    #[test]
    fn empty_elements_become_missing() {
        assert_eq!(fill(&info("AS_MQ=57.52,")), info("AS_MQ=57.52,."));
        assert_eq!(fill(&info("X=,5")), info("X=.,5"));
        assert_eq!(fill(&info("DP=3;X=1,,2;DB")), info("DP=3;X=1,.,2;DB"));
        assert_eq!(fill(&info("X=1,;DB")), info("X=1,.;DB"));
    }

    #[test]
    fn everything_else_is_left_alone() {
        for i in ["NS=", "DB", "AS_MQ=57.52,60.00", ".", "X=a=,b"] {
            assert!(
                matches!(fill(&info(i)), std::borrow::Cow::Borrowed(_)),
                "{i}"
            );
        }
        let header = "##INFO=<ID=AS_MQ,Number=A,Type=Float,Description=\"a,\">";
        assert_eq!(fill(header), header);
        assert_eq!(fill("chr1\t10\t."), "chr1\t10\t.");
    }
}
