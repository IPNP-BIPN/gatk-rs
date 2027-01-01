//! `GtfToBed`, ported from `org.broadinstitute.hellbender.tools.walkers.conversion.GtfToBed` and
//! `GtfInfo` (GATK 4.6.2.0).
//!
//! A Gencode GTF reduced to one row per gene, or one per transcript. The whole tool is a map keyed
//! by gene or transcript id, a comparator, and four columns.
//!
//! # What it calls a BED is one-based
//!
//! ```java
//! String line = info.getInterval().getContig() + "\t" +
//!         info.getInterval().getStart() + "\t" +
//!         info.getInterval().getEnd() + "\t" +
//!         info.getGeneName();
//! ```
//!
//! `Interval.getStart()` is the GTF's own start, which is one-based and closed, and nothing
//! converts it. Every coordinate in the file is therefore one greater than the same feature would
//! carry in any other BED, and the golden says so on every row.
//!
//! # A gene is as wide as its transcripts
//!
//! Each transcript takes the gene's start down and its end up, so a gene row can be wider than the
//! gene line the file carried. That matters twice, because `--use-basic-transcript` is applied
//! BEFORE the widening: a transcript it drops never widens its gene, so the flag changes the GENE
//! rows as well as which rows are written.
//!
//! # The flag that sounds like a sort is a filter
//!
//! `--sort-by-transcript` decides which of the two kinds of row is written and nothing else. The
//! order is the same either way: the dictionary's contig INDEX, then the start, then the key, so
//! two features beginning at one position are separated by their gene or transcript id compared as
//! STRINGS.

use std::collections::BTreeMap;

use crate::gtf_codec::{Gene, GtfLine};
use crate::main_entry::Thrown;

/// Which kind of row an entry will be.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EntryType {
    Gene,
    Transcript,
}

/// `GtfInfo`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GtfInfo {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    /// `None` where Java's is `null`, which the row then says.
    pub gene_name: Option<String>,
    pub kind: EntryType,
}

impl GtfInfo {
    fn of(line: &GtfLine, kind: EntryType) -> Self {
        GtfInfo {
            contig: line.contig.to_string(),
            start: line.start,
            end: line.end,
            gene_name: line.field("gene_name").map(str::to_string),
            kind,
        }
    }
}

/// `featureInfoMap`: gene and transcript ids to their intervals. A transcript may have no id.
#[derive(Debug, Default)]
pub struct Rows(BTreeMap<Option<String>, GtfInfo>);

impl Rows {
    /// The traversal of `genes`, whose iterator reads one ahead of it.
    pub fn walk<'a>(
        &mut self,
        genes: impl Iterator<Item = Result<Gene<'a>, Thrown>>,
        use_basic: bool,
    ) -> Result<(), Thrown> {
        let mut genes = genes.peekable();
        while let Some(gene) = genes.next() {
            let gene = gene?;
            if let Some(Err(refused)) = genes.next_if(Result::is_err) {
                return Err(refused);
            }
            self.apply(&gene, use_basic)?;
        }
        Ok(())
    }

    /// `apply`. `use_basic` is `--use-basic-transcript`, which keeps only transcripts carrying a
    /// `tag` whose value is `basic`. The reference processes such a transcript once per matching
    /// tag, which is idempotent, so a transcript tagged twice lands once.
    fn apply(&mut self, gene: &Gene, use_basic: bool) -> Result<(), Thrown> {
        let transcripts = gene.transcripts("getAllFeatures()")?;
        let id = |line: &GtfLine, name: &str| line.field(name).map(str::to_string);
        let row = GtfInfo::of(&gene.line, EntryType::Gene);
        self.0.insert(id(&gene.line, "gene_id"), row);
        for transcript in transcripts {
            let line = &transcript.line;
            if use_basic && !line.optional("tag").any(|tag| tag == "basic") {
                continue;
            }
            let row = GtfInfo::of(line, EntryType::Transcript);
            self.0.insert(id(line, "transcript_id"), row);
            // A transcript is not always of the gene it is under.
            let gene = self.0.get_mut(&id(line, "gene_id")).ok_or_else(|| {
                Thrown::non_user(
                    "java.lang.NullPointerException",
                    "Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.conversion.\
                     GtfInfo.getStart()\" because the return value of \
                     \"java.util.Map.get(Object)\" is null",
                )
            })?;
            // `updateGeneInterval` makes the row anew from the transcript.
            if line.start < gene.start || line.end > gene.end {
                *gene = GtfInfo {
                    start: gene.start.min(line.start),
                    end: gene.end.max(line.end),
                    ..GtfInfo::of(line, EntryType::Gene)
                };
            }
        }
        Ok(())
    }

    /// `GtfInfoComparator`: contig index, then start, then the key as a string.
    fn sorted(&self, dictionary: &[String]) -> Result<Vec<(Option<&str>, &GtfInfo)>, Thrown> {
        let mut entries = Vec::new();
        for (key, info) in &self.0 {
            let index = dictionary.iter().position(|name| *name == info.contig);
            // The sort of a single row compares nothing, so nothing is asked of its contig.
            if index.is_none() && self.0.len() > 1 {
                return Err(Thrown::non_user(
                    "java.lang.IllegalArgumentException",
                    format!("could not get sequence for {}", info.contig),
                ));
            }
            entries.push(((index, info.start, key.as_deref()), info));
        }
        entries.sort_by_key(|(place, _)| *place);
        let rows = entries.into_iter().map(|((_, _, key), info)| (key, info));
        Ok(rows.collect())
    }

    /// `writeToBed`, the rows sorted by the ORDER of `dictionary`, which is
    /// `--sequence-dictionary`. The line separator is the platform's, which on the runner that
    /// produced the golden is a newline.
    pub fn bed(&self, dictionary: &[String], sort_by_transcript: bool) -> Result<String, Thrown> {
        let selected = match sort_by_transcript {
            true => EntryType::Transcript,
            false => EntryType::Gene,
        };
        let mut out = String::new();
        for (key, info) in self.sorted(dictionary)? {
            if info.kind == selected {
                out.push_str(&bed_line(key, info, selected));
                out.push('\n');
            }
        }
        Ok(out)
    }
}

/// `onTraversalStart`, for a run without a dictionary.
pub fn no_dictionary() -> Thrown {
    Thrown::user("Sequence Dictionary must be specified (sequence-dictionary).")
}

/// `formatBedLine`, whose start is the GTF's own.
fn bed_line(key: Option<&str>, info: &GtfInfo, kind: EntryType) -> String {
    let name = info.gene_name.as_deref().unwrap_or("null");
    let mut line = format!("{}\t{}\t{}\t{name}", info.contig, info.start, info.end);
    if kind == EntryType::Transcript {
        line.push(',');
        line.push_str(key.unwrap_or("null"));
    }
    line
}
