//! `--known-sites` read through their indexes, a window at a time, as the reads reach it.
//!
//! GATK asks each file for the sites around every read. Reading the files whole before the first
//! read instead cost a scattered run all of dbSNP for its one shard, and 8 bytes of memory a site,
//! half a gigabyte of them for dbSNP over a genome.

use super::feature_queries::FeatureQueries;
use gatk_tools::base_recalibrator::KnownSites;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

/// Files that all [`FeatureQueries::have_sites`].
pub(super) struct Windows {
    files: Mutex<Vec<FeatureQueries>>,
    damaged: AtomicBool,
}

impl Windows {
    pub(super) fn new(files: Vec<FeatureQueries>) -> Self {
        Self {
            files: Mutex::new(files),
            damaged: AtomicBool::new(false),
        }
    }

    /// The known sites that overlap `contig:start-end`.
    pub(super) fn sites(&self, contig: &str, start: i32, end: i32) -> Arc<KnownSites> {
        let mut sites = KnownSites::default();
        let mut files = self.files.lock().expect("a counting thread panicked");
        for file in files.iter_mut() {
            if file.sites(contig, start, end, &mut sites).is_none() {
                self.damaged.store(true, Ordering::Relaxed);
            }
        }
        sites.sort();
        Arc::new(sites)
    }

    /// Whether a window ended at a line that does not decode, and so may lack sites. GATK's queries
    /// are narrower, and may never reach that line.
    pub(super) fn damaged(&self) -> bool {
        self.damaged.load(Ordering::Relaxed)
    }
}

/// The span `decode_line` gives a site line that it can be shown to accept, without building the
/// record: decoding every INFO field of dbSNP's 1.4 million lines at chr20 was most of the CPU
/// spent before counting. `None` for any line this cannot vouch for, which `decode_line` then
/// decodes or refuses with its own message.
///
/// Vouched for, check by check against `decode_line` on a file without samples: exactly eight
/// non-empty columns (so the splitter's condensing never applies), a `POS` that parses, any `ID`,
/// a `QUAL` that is `.` or is not negative, a `FILTER` other than `0`, an INFO without a space and
/// without an `END` key (the one key that moves the stop), a reference of `ACGTN` in either case and
/// alternates of upper-case `ACGTN`, none equal to the reference or to another. The stop is then
/// the record's: the start plus the reference's length, less one.
///
/// With `genotypes` the header names samples, and a line has a FORMAT after its INFO: what follows
/// is not looked at, as the codec parses genotypes only when they are asked for.
pub(super) fn plain_site_span(line: &str, genotypes: bool) -> Option<(&str, i64, i64)> {
    let plain = |allele: &[u8], any_case: bool| {
        !allele.is_empty()
            && allele.iter().all(|&base| {
                let base = if any_case {
                    base.to_ascii_uppercase()
                } else {
                    base
                };
                matches!(base, b'A' | b'C' | b'G' | b'T' | b'N')
            })
    };
    if line.starts_with('#') {
        return None;
    }
    let mut columns = line.split('\t');
    let mut next = || columns.next().filter(|column| !column.is_empty());
    let (contig, pos, _id, reference, alternates, qual, filter, info) = (
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
        next()?,
    );
    if columns.next().is_some() != genotypes {
        return None;
    }
    let start = i64::from(pos.parse::<i32>().ok()?);
    if qual != "." && !qual.parse::<f64>().is_ok_and(|qual| qual >= 0.0) {
        return None;
    }
    if !gatk_engine::feature_reader::ordinary_filter(filter) || info.contains(' ') {
        return None;
    }
    if info
        .split(';')
        .any(|field| field.split('=').next() == Some("END"))
    {
        return None;
    }
    if !plain(reference.as_bytes(), true) {
        return None;
    }
    let mut seen: Vec<&[u8]> = Vec::new();
    for alternate in alternates.split(',') {
        let alternate = alternate.as_bytes();
        if !plain(alternate, false)
            || alternate.eq_ignore_ascii_case(reference.as_bytes())
            || seen.contains(&alternate)
        {
            return None;
        }
        seen.push(alternate);
    }
    Some((contig, start, start + reference.len() as i64 - 1))
}

#[cfg(test)]
mod tests {
    use super::plain_site_span;

    /// Every line the fast path vouches for, `decode_line` decodes to the same span. The lines are
    /// the cases each check is there for; `GATK_RS_KNOWN_SITES_CHECK` names a real VCF (dbSNP, say)
    /// to hold every one of its lines to the same rule.
    #[test]
    fn a_span_vouched_for_is_the_decoded_records() {
        const HEADER: &str = "##fileformat=VCFv4.2\n\
            ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
            ##INFO=<ID=F,Number=0,Type=Flag,Description=\"Flag\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let crafted = [
            ("chr20\t100\trs1\tA\tC\t.\tPASS\tF;X=1", true),
            ("chr20\t100\t.\tACGT\tA,AC\t30.5\t.\t.", true),
            ("chr20\t100\t.\tacgn\tA\t1e3\tq10;s50\tX=a,b", true),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tXEND=5", true),
            ("chr20\t100\t.\tA\ta\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tEND=500", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tF;END", false),
            ("chr20\t100\t.\tA\t.\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tA\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC,C\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\t<DEL>\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\t*\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\t0\t.", false),
            ("chr20\t100\t.\tA\tC\tabc\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t-5\tPASS\t.", false),
            ("chr20\tx\t.\tA\tC\t.\tPASS\t.", false),
            ("chr20\t4294967396\t.\tA\tC\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\t.\textra", false),
            ("chr20\t100\t\tA\tC\t.\tPASS\t.", false),
            ("chr20\t100\t.\tA\tC\t.\tPASS\tX=a b", false),
            ("#chr20\t100\t.\tA\tC\t.\tPASS\t.", false),
        ];
        let file = htsjdk_vcf::reader::read_vcf(HEADER).expect("the header parses");
        for (line, vouched) in crafted {
            assert_eq!(plain_site_span(line, false).is_some(), vouched, "{line}");
            agrees(line, &file);
        }
        // With a sample, FORMAT and whatever follows it is not read.
        let sampled = HEADER.replace("INFO\n", "INFO\tFORMAT\ts\n");
        let sampled = htsjdk_vcf::reader::read_vcf(&sampled).expect("the header parses");
        for (columns, vouched) in [("", false), ("\tGT\t0/1", true), ("\tGT\t0/9", true)] {
            let line = format!("chr20\t100\t.\tA\tC\t.\tPASS\t.{columns}");
            assert_eq!(plain_site_span(&line, true).is_some(), vouched, "{line}");
            agrees(&line, &sampled);
        }
        if let Ok(path) = std::env::var("GATK_RS_KNOWN_SITES_CHECK") {
            let text = std::fs::read_to_string(&path).expect("the file reads");
            let file = htsjdk_vcf::reader::read_vcf(
                &text
                    .lines()
                    .take_while(|line| line.starts_with('#'))
                    .map(|line| format!("{line}\n"))
                    .collect::<String>(),
            )
            .expect("the header parses");
            let (mut lines, mut vouched) = (0, 0);
            for line in text.lines().filter(|line| !line.starts_with('#')) {
                lines += 1;
                vouched += usize::from(agrees(line, &file));
            }
            println!("{path}: {vouched} of {lines} lines vouched for, every one as decoded");
        }
    }

    /// Whether the fast path vouched for `line`; panics if it did and `decode_line` disagrees.
    fn agrees(line: &str, file: &htsjdk_vcf::reader::VcfFile) -> bool {
        let Some((contig, start, stop)) = plain_site_span(line, !file.header.samples.is_empty())
        else {
            return false;
        };
        let decoded =
            htsjdk_vcf::record_parse::decode_line(line, &file.header, 1, file.codec_version)
                .unwrap_or_else(|error| panic!("{line}: vouched for, refused with {error:?}"))
                .unwrap_or_else(|| panic!("{line}: vouched for, skipped"));
        let record = decoded.variant;
        assert_eq!(
            (record.contig.as_str(), record.start, record.stop),
            (contig, start, stop),
            "{line}"
        );
        true
    }
}
