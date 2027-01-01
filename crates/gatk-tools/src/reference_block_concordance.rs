//! `ReferenceBlockConcordance`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.validation.ReferenceBlockConcordance`
//! (GATK 4.6.2.0).
//!
//! Two GVCFs walked side by side by [`gatk_engine::concordance_walker`], and the reference blocks
//! they hold turned into three metrics files.
//!
//! # The histograms are keyed by a Java `Pair`'s `toString`, and sorted as strings
//!
//! The tool's own comment says the key should have been a pair of integers and is a `String`
//! because `MetricsFile` cannot read arbitrary types. `Pair.toString` is `length,GQ` with no space
//! and no brackets, and the metrics file sorts its bins as strings, so the golden's truth
//! histogram runs `1,80`, `100,20`, `50,40`, `50,60`: neither the lengths' order nor the file's.
//!
//! # The concordance histogram counts BASES, not blocks
//!
//! ```java
//! confidenceConcordanceHistogram.increment(pair.toString(), truthInterval.intersect(evalInterval).getLengthOnReference());
//! ```
//!
//! It fires only while both sides currently hold a block, and each side's held block is cleared as
//! soon as a step no longer overlaps it. So the value is the number of bases the two blocks share,
//! and a pair of blocks that merely appear in the same file contributes nothing.
//!
//! # Only the genotype decides what is walked
//!
//! Both filters are `isHomRef` on genotype 0, so a filtered block is walked like any other and a
//! variant site is dropped from both sides. A multi-sample file passes that filter on its first
//! sample and is refused afterwards, by the length extraction.

use gatk_engine::concordance_walker::ConcordanceRecord;
use htsjdk_metrics::file::{Histogram, MetricsFile};
use std::collections::HashMap;
use std::rc::Rc;

/// One reference block, as far as this tool reads one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Block {
    /// Shared by the blocks of a contig, which a GVCF has millions of.
    pub contig: Rc<str>,
    pub start: i32,
    /// `getEnd()`, which the `END` attribute sets.
    pub end: i32,
    /// `getGQ()` of genotype 0.
    pub gq: i32,
    /// Whether the record's genotype 0 is hom-ref, which is the only filter the tool has.
    pub is_hom_ref: bool,
    /// `isFiltered()`, which only the walk asks for.
    pub filtered: bool,
    /// How many genotypes the record carries, which the length extraction refuses unless it is 1.
    pub genotypes: usize,
    /// The record as `toStringDecodeGenotypes` renders it, which the refusal quotes.
    pub rendered: String,
}

impl Block {
    /// `getLengthOnReference()`.
    pub fn length(&self) -> i32 {
        self.end - self.start + 1
    }
}

impl ConcordanceRecord for Block {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.start
    }
    fn is_filtered(&self) -> bool {
        self.filtered
    }
}

/// The refusal the length extraction raises.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MultiSample {
    pub rendered: String,
}

impl MultiSample {
    pub fn java_class(&self) -> &str {
        "java.lang.IllegalStateException"
    }

    pub fn message(&self) -> String {
        format!(
            "A multisample GVCF file was provided, however, only single sample GVCFs are currently \
             supported. This occurred when reading \"{}\".",
            self.rendered
        )
    }
}

/// A histogram keyed by a `Pair` of integers, which the file names by [`pair_key`].
#[derive(Debug, Clone, Default)]
pub struct PairHistogram {
    bins: HashMap<(i32, i32), f64>,
}

impl PairHistogram {
    pub fn increment_by(&mut self, pair: (i32, i32), amount: f64) {
        *self.bins.entry(pair).or_insert(0.0) += amount;
    }

    /// The bins as the metrics file writes them: sorted by the key AS A STRING.
    pub fn sorted(&self) -> Vec<(String, f64)> {
        let mut sorted: Vec<(String, f64)> = self
            .bins
            .iter()
            .map(|((first, second), count)| (pair_key(*first, *second), *count))
            .collect();
        sorted.sort_by(|left, right| left.0.cmp(&right.0));
        sorted
    }
}

/// `new Pair<>(a, b).toString()`, which is what both keys are built from.
pub fn pair_key(first: i32, second: i32) -> String {
    format!("{first},{second}")
}

/// The three histograms one run produces, and the block each side holds.
#[derive(Debug, Clone, Default)]
pub struct Histograms {
    pub truth_blocks: PairHistogram,
    pub eval_blocks: PairHistogram,
    pub confidence_concordance: PairHistogram,
    current_truth: Option<Block>,
    current_eval: Option<Block>,
}

impl Histograms {
    /// `apply` over one step of the walk: the blocks it carries, each having passed the hom-ref
    /// filter.
    pub fn apply(&mut self, truth: Option<Block>, eval: Option<Block>) -> Result<(), MultiSample> {
        // The step's own span, which is whichever side it carries: both sides of a step are at the
        // same locus, so either one answers.
        let from_truth = truth.is_some();
        if let Some(block) = truth {
            self.truth_blocks.increment_by(key_of(&block)?, 1.0);
            self.current_truth = Some(block);
        }
        if let Some(block) = eval {
            self.eval_blocks.increment_by(key_of(&block)?, 1.0);
            self.current_eval = Some(block);
        }
        let step = if from_truth {
            &self.current_truth
        } else {
            &self.current_eval
        };

        // `!currentTruthVariantContext.overlaps(truthVersusEval)`, which drops a held block as soon
        // as the walk has passed it.
        let held = |block: &Option<Block>| match (block, step) {
            (Some(block), Some(step)) => overlaps(block, step),
            _ => false,
        };
        let (truth_held, eval_held) = (held(&self.current_truth), held(&self.current_eval));
        if !truth_held {
            self.current_truth = None;
        }
        if !eval_held {
            self.current_eval = None;
        }

        if let (Some(truth), Some(eval)) = (&self.current_truth, &self.current_eval) {
            if overlaps(truth, eval) {
                self.confidence_concordance.increment_by(
                    (truth.gq, eval.gq),
                    f64::from(intersection_length(truth, eval)),
                );
            }
        }
        Ok(())
    }
}

/// `extractLengthAndGQ`, which refuses anything but a single sample.
fn key_of(block: &Block) -> Result<(i32, i32), MultiSample> {
    if block.genotypes != 1 {
        return Err(MultiSample {
            rendered: block.rendered.clone(),
        });
    }
    Ok((block.length(), block.gq))
}

fn overlaps(left: &Block, right: &Block) -> bool {
    left.contig == right.contig && left.start <= right.end && right.start <= left.end
}

/// `SimpleInterval.intersect(...).getLengthOnReference()`.
fn intersection_length(left: &Block, right: &Block) -> i32 {
    left.end.min(right.end) - left.start.max(right.start) + 1
}

/// One of the three metrics files, which carry a histogram and no metric rows.
///
/// `headers` are the two the engine adds, which the golden masks.
pub fn write_histogram(histogram: &PairHistogram, headers: &[String]) -> String {
    let mut file = MetricsFile::new();
    for header in headers {
        file.add_header(header);
    }
    file.histograms.push(Histogram {
        bin_label: "BIN".to_string(),
        value_label: "VALUE".to_string(),
        key_class: "java.lang.String".to_string(),
        bins: histogram.sorted(),
    });
    file.write()
}
