//! Every ported tool's default read filters are GATK 4.7.0.0's `getDefaultReadFilters()`, in its
//! order.
//!
//! Golden from `tools/argument-conformance/DefaultReadFiltersDump.java`: one line per `GATKTool`,
//! the filters' class names in the order the tool returns them, the ones it inherits from its
//! walker included. A tool with no entry in `plugin_ownership::default_filters` resolves no
//! defaults at all, so it silently keeps the reads GATK drops: ASEReadCounter counted duplicates
//! and secondary alignments that way. This fails for any ported tool the table does not answer
//! for.

use gatk_corpus as corpus;

#[test]
fn every_ported_tool_has_the_goldens_default_read_filters() {
    let text = corpus::read_golden(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../gatk-tools/tests/data/default_read_filters.txt.gz"),
    );
    let mut wrong = Vec::new();
    let mut checked = 0;
    for line in text.lines() {
        let (tool, filters) = line.split_once('\t').expect("tool and filters");
        assert!(!filters.starts_with("ERROR"), "{line}");
        if gatk_cli::runner(tool).is_none() {
            continue;
        }
        checked += 1;
        let expected: Vec<&str> = filters.split(',').filter(|name| !name.is_empty()).collect();
        let port = gatk_tools::plugin_ownership::default_filters(tool).map(<[&str]>::to_vec);
        if port.as_ref() != Some(&expected) {
            wrong.push(format!("{tool}: GATK {expected:?}, port {port:?}"));
        }
    }
    assert!(checked > 100, "only {checked} tools checked");
    assert!(
        wrong.is_empty(),
        "{} tools:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
