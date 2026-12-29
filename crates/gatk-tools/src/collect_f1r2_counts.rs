//! `CollectF1R2Counts`, ported from `F1R2CountsCollector`, `DepthOneHistograms`,
//! `F1R2FilterConstants` and `F1R2FilterUtils` (GATK 4.6.2.0).
//!
//! The counts Mutect2's orientation-bias filter is trained on: for every three-base reference
//! context, how deep the reference sites were, and what the alt sites looked like. The traversal is
//! a `LocusWalker`, already ported; what is here is the collector, which decides which pileups
//! count at all and which of three places a site is written to.
//!
//! # A site goes to exactly one of three places
//!
//! A reference site increments a depth histogram for its context. An alt site with exactly one alt
//! read increments a depth-one histogram keyed by context, alt base and orientation. Any other alt
//! site becomes a row of the alt table. The alt base is chosen by
//!
//! ```java
//! final int[] baseCountsCopy = Arrays.copyOf(baseCounts, baseCounts.length);
//! baseCountsCopy[refBase.ordinal()] = -1;
//! final int altBaseIndex = MathUtils.maxElementIndex(baseCountsCopy);
//! final boolean referenceSite = baseCounts[altBaseIndex] == 0;
//! ```
//!
//! so a tie between two alt bases goes to the lower base index, and a pileup with no alt read at
//! all reads as a reference site. The alt table's `depth` column is `refCount + altCount` rather
//! than the pileup's depth, so a site with two different alt bases reports less than it saw.
//!
//! # Every skip is a skip of the whole site
//!
//! ```java
//! for (final Map.Entry<String, ReadPileup> entry : splitPileup.entrySet()) {
//!     ...
//!     if (!isPileupGood(samplePileup)) { return; }
//!     ...
//!     if (referenceSite) { ...; return; }
//!     if (altCount == 1) { ...; return; }
//! ```
//!
//! Every branch but the alt-table one leaves `process` rather than the iteration, so at any site
//! only the samples up to the first one that returns are counted at all. The order they arrive in
//! is a `HashMap` order over the sample names, not the header's: over `alpha` and `bravo` it is
//! `bravo` first, and every one of alpha's alt sites is lost because bravo is a reference site at
//! each of them. [`sample_order`] is that order.
//!
//! # The shape of the output does not depend on the data
//!
//! All 64 contexts are present whether or not they were seen, and every histogram is prefilled with
//! the bins from one to `--f1r2-max-depth`. The reference histograms come out in the `HashMap`
//! order of their 64 context strings, which is reproducible; the alt histograms are keyed by a pair
//! holding an enum, whose `hashCode` is an identity hash, so THEIR order is not reproducible from
//! one JVM to the next and [`alt_histograms`] hands them back sorted by label instead.

use gatk_engine::java_exception::at;
use gatk_engine::java_hash::{hash_map_order, string_hash_code};
use gatk_engine::pileup::{DELETION_BASE, DELETION_QUAL};
use htsjdk_metrics::file::Histogram;
use std::cmp::Ordering;
use std::collections::HashMap;

/// `F1R2FilterConstants.REF_CONTEXT_PADDING`, which sets the k-mer size to three.
pub const REF_CONTEXT_PADDING: usize = 1;

/// `F1R2FilterConstants.REFERENCE_CONTEXT_SIZE`.
pub const REFERENCE_CONTEXT_SIZE: usize = 2 * REF_CONTEXT_PADDING + 1;

/// `F1R2FilterConstants.DEFAULT_MAX_DEPTH`.
pub const DEFAULT_MAX_DEPTH: i32 = 200;

/// `F1R2FilterConstants.binName`.
pub const BIN_NAME: &str = "depth";

/// The four bases, in the order `BaseUtils` indexes them, which is what settles a tie.
pub const BASES: &[u8; 4] = b"ACGT";

/// `ReadOrientation`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ReadOrientation {
    F1R2,
    F2R1,
}

impl ReadOrientation {
    pub fn label(&self) -> &'static str {
        match self {
            ReadOrientation::F1R2 => "F1R2",
            ReadOrientation::F2R1 => "F2R1",
        }
    }
}

/// `CollectF1R2CountsArgumentCollection`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Args {
    pub min_median_map_qual: i32,
    pub min_base_quality: i32,
    pub max_depth: i32,
}

impl Default for Args {
    fn default() -> Self {
        Args {
            min_median_map_qual: 50,
            min_base_quality: 20,
            max_depth: DEFAULT_MAX_DEPTH,
        }
    }
}

/// `SequenceUtil.generateAllKmers(3)`, mapped to strings.
///
/// The generator is a breadth-first walk over a `LinkedList` that ends by REMOVING the first
/// complete k-mer and adding it back at the end, so the list is lexicographic with `AAA` last
/// rather than first. That is the insertion order into the histogram maps, and therefore part of
/// what decides [`ref_context_order`].
pub fn all_kmers() -> Vec<String> {
    let mut kmers = Vec::with_capacity(64);
    for first in *BASES {
        for second in *BASES {
            for third in *BASES {
                kmers.push(String::from_utf8(vec![first, second, third]).expect("ascii"));
            }
        }
    }
    let first = kmers.remove(0);
    kmers.push(first);
    kmers
}

/// The order `refSiteHistograms.get(sample).values()` walks the 64 contexts in.
pub fn ref_context_order() -> Vec<String> {
    let entries: Vec<(String, i32)> = all_kmers()
        .into_iter()
        .map(|kmer| {
            let hash = string_hash_code(&kmer);
            (kmer, hash)
        })
        .collect();
    hash_map_order(&entries).expect("64 three-base strings do not treeify a bucket")
}

/// The order `splitBySample`'s map hands the samples over in.
pub fn sample_order(samples: &[String]) -> Vec<String> {
    let entries: Vec<(String, i32)> = samples
        .iter()
        .map(|name| (name.clone(), string_hash_code(name)))
        .collect();
    hash_map_order(&entries).expect("a handful of sample names do not treeify a bucket")
}

/// The bases before, at and after a locus, in upper case.
pub type Context = [u8; REFERENCE_CONTEXT_SIZE];

/// One pileup element, reduced to what the collector reads from it. The sample is borrowed from
/// the header: a name per element per locus was most of a run's allocations.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Element<'a> {
    pub sample: &'a str,
    /// The read's, looked into at `offset` only when [`base`](Self::base) or [`qual`](Self::qual)
    /// is asked for: a read may have none, and a locus or a sample passed over never asks.
    pub bases: &'a [u8],
    pub quals: &'a [u8],
    pub offset: i32,
    pub reverse_strand: bool,
    pub first_of_pair: bool,
    pub mapping_quality: i32,
    pub deletion: bool,
    pub after_insertion: bool,
    pub before_deletion_start: bool,
}

impl<'a> Element<'a> {
    /// What `process` reads of a pileup element, `sample` being its read's.
    pub fn from_pileup(
        element: &gatk_engine::pileup::PileupElement<'a>,
        sample: Option<&'a str>,
    ) -> Self {
        let flags = element.read.flags;
        Element {
            sample: sample.unwrap_or_default(),
            bases: &element.read.read_bases,
            quals: &element.read.base_qualities,
            offset: element.offset,
            reverse_strand: flags & 0x10 != 0,
            first_of_pair: flags & 0x1 != 0 && flags & 0x40 != 0,
            mapping_quality: element.mapping_qual() as i32,
            deletion: element.is_deletion(),
            after_insertion: element.is_after_insertion(),
            before_deletion_start: element.is_before_deletion_start(),
        }
    }

    /// `PileupElement.getBase()`, which is `D` for a deletion and counts nowhere.
    pub fn base(&self) -> u8 {
        if self.deletion {
            DELETION_BASE
        } else {
            at(self.bases, self.offset)
        }
    }

    /// `PileupElement.getQual()`.
    pub fn qual(&self) -> u8 {
        if self.deletion {
            DELETION_QUAL
        } else {
            at(self.quals, self.offset)
        }
    }

    /// `ReadUtils.isF1R2`, which for an UNPAIRED read makes a forward read F2R1 and a reverse read
    /// F1R2, `isFirstOfPair` being false when the flag is not set.
    pub fn orientation(&self) -> ReadOrientation {
        if self.reverse_strand != self.first_of_pair {
            ReadOrientation::F1R2
        } else {
            ReadOrientation::F2R1
        }
    }
}

/// One row of the alt table, as `AltSiteRecord` writes it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AltSiteRecord {
    /// Bytes and not a string: a genome has millions of these.
    pub context: Context,
    pub ref_count: i32,
    pub alt_count: i32,
    pub ref_f1r2: i32,
    pub alt_f1r2: i32,
    pub alt: u8,
}

impl AltSiteRecord {
    /// The `depth` column, which is the two counts added and not the pileup's depth.
    pub fn depth(&self) -> i32 {
        self.ref_count + self.alt_count
    }

    /// The row as the table writer lays it out.
    pub fn line(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            self.context.escape_ascii(),
            self.ref_count,
            self.alt_count,
            self.ref_f1r2,
            self.alt_f1r2,
            self.depth(),
            self.alt as char
        )
    }
}

/// What the elements of one sample at a locus add up to. Their order does not matter: they can come
/// from a pileup, or from one read after the other.
#[derive(Debug, Clone, Copy)]
pub struct Site {
    /// The elements with each of [`BASES`], and those of them that are F1R2.
    bases: [i32; 4],
    f1r2: [i32; 4],
    elements: i32,
    indels: i32,
    /// The mapping qualities under the least median: how many, and the highest. Then the lowest of
    /// the others.
    under: i32,
    highest_under: i32,
    lowest_over: i32,
}

impl Site {
    pub const EMPTY: Site = Site {
        bases: [0; 4],
        f1r2: [0; 4],
        elements: 0,
        indels: 0,
        under: 0,
        highest_under: i32::MIN,
        lowest_over: i32::MAX,
    };

    /// Adds an element, if its base quality lets it count.
    pub fn add(&mut self, element: &Element, args: &Args) {
        // A quality is a signed byte.
        if i32::from(element.qual() as i8) <= args.min_base_quality {
            return;
        }
        self.elements += 1;
        if element.deletion || element.after_insertion || element.before_deletion_start {
            self.indels += 1;
        }
        if element.mapping_quality < args.min_median_map_qual {
            self.under += 1;
            self.highest_under = self.highest_under.max(element.mapping_quality);
        } else {
            self.lowest_over = self.lowest_over.min(element.mapping_quality);
        }
        // `ReadPileup.getBaseCounts` counts only the four bases.
        if let Some(index) = base_index(element.base()) {
            self.bases[index] += 1;
            self.f1r2[index] += i32::from(element.orientation() == ReadOrientation::F1R2);
        }
    }

    fn depth(&self) -> i32 {
        self.bases.iter().sum()
    }

    /// `isPileupGood`: some depth, few indels, and a median mapping quality that is not too low.
    fn is_good(&self, args: &Args) -> bool {
        let depth = self.depth();
        // A hundredth of the depth, truncated, so at any depth below a hundred a single indel
        // element is enough.
        if depth == 0 || self.indels > depth / 100 {
            return false;
        }
        // Which side of the limit most of the qualities are on is the side their median is on.
        match self.under.cmp(&(self.elements - self.under)) {
            Ordering::Less => true,
            Ordering::Greater => false,
            // Half and half: the median is the mean of the two nearest to the limit.
            Ordering::Equal => {
                i64::from(self.highest_under) + i64::from(self.lowest_over)
                    >= 2 * i64::from(args.min_median_map_qual)
            }
        }
    }
}

/// The counts of one sample.
#[derive(Debug, Clone, Default)]
struct Counts {
    /// By depth, the reference sites of each context, at its [`context_index`].
    refs: Vec<[i64; 64]>,
    /// By context, alt base and orientation, the sites of each depth with one alt read.
    alts: HashMap<(Context, u8, ReadOrientation), HashMap<i32, i64>>,
    table: Vec<AltSiteRecord>,
}

/// The counts of one run.
#[derive(Debug, Clone)]
pub struct Collector {
    args: Args,
    samples: Vec<String>,
    /// In the order of the samples.
    counts: Vec<Counts>,
}

/// A place in a run to come back to: each sample's counts there but for the alt table, and how many
/// rows that had. The tables only grow, so their lengths do for a copy of them.
#[derive(Debug, Clone)]
pub struct Mark(Vec<(Counts, usize)>);

impl Collector {
    pub fn mark(&self) -> Mark {
        let counts = self.counts.iter().map(|counts| {
            let but_table = Counts {
                refs: counts.refs.clone(),
                alts: counts.alts.clone(),
                table: Vec::new(),
            };
            (but_table, counts.table.len())
        });
        Mark(counts.collect())
    }

    /// Forgets every locus since `mark`.
    pub fn undo_to(&mut self, mark: &Mark) {
        for (counts, (before, rows)) in self.counts.iter_mut().zip(&mark.0) {
            let mut table = std::mem::take(&mut counts.table);
            table.truncate(*rows);
            *counts = Counts {
                table,
                ..before.clone()
            };
        }
    }

    /// The loci `later` processed, after this one's. Both count the same samples.
    pub fn append(&mut self, later: Collector) {
        for (counts, later) in self.counts.iter_mut().zip(later.counts) {
            if counts.refs.len() < later.refs.len() {
                counts.refs.resize(later.refs.len(), [0; 64]);
            }
            for (sites, later) in counts.refs.iter_mut().zip(later.refs) {
                for (sites, later) in sites.iter_mut().zip(later) {
                    *sites += later;
                }
            }
            for (key, bins) in later.alts {
                let sites = counts.alts.entry(key).or_default();
                for (depth, later) in bins {
                    *sites.entry(depth).or_default() += later;
                }
            }
            counts.table.extend(later.table);
        }
    }

    pub fn new(args: Args, samples: &[String]) -> Self {
        let samples = sample_order(samples);
        Collector {
            args,
            counts: vec![Counts::default(); samples.len()],
            samples,
        }
    }

    /// `F1R2CountsCollector.process` over one locus.
    ///
    /// `ref_context` is the three-base k-mer around the locus, or `None` when it ran off the
    /// reference, which is the first thing the method checks.
    pub fn process(&mut self, elements: &[Element], ref_context: Option<&str>) {
        let context: Option<Context> =
            ref_context.and_then(|context| context.as_bytes().try_into().ok());
        // Nothing is asked of the elements there, and a read may have no quality to give.
        if context.is_none_or(|context| context.contains(&b'N')) {
            return;
        }

        // One sample filters the pileup down to it; any other count splits the pileup by sample,
        // and the split holds only the samples that have a read HERE, in the hash order of that
        // subset.
        let split;
        let order: &[usize] = if self.samples.len() == 1 {
            &[0]
        } else {
            let mut present: Vec<String> = Vec::new();
            for element in elements {
                if !present.iter().any(|known| known == element.sample) {
                    present.push(element.sample.to_string());
                }
            }
            split = (sample_order(&present).iter())
                .map(|name| self.index_of(name).expect("a known sample"))
                .collect::<Vec<_>>();
            &split
        };

        for &sample in order {
            let mut site = Site::EMPTY;
            for element in elements {
                if element.sample == self.samples[sample] {
                    site.add(element, &self.args);
                }
            }
            // A return, not a continue: every sample after this one is skipped too.
            if !self.process_site(sample, &site, context) {
                return;
            }
        }
    }

    /// One sample's part of [`Self::process`]: whether the next sample has its turn, which is only
    /// after a row of the alt table.
    pub fn process_site(&mut self, sample: usize, site: &Site, context: Option<Context>) -> bool {
        let Some(context) = context.filter(|context| !context.contains(&b'N')) else {
            return false;
        };
        if !site.is_good(&self.args) {
            return false;
        }
        let counts = &mut self.counts[sample];
        let ref_index = base_index(context[REF_CONTEXT_PADDING]).expect("a reference base");
        let mut alts = site.bases;
        alts[ref_index] = -1;
        let alt_index = max_element_index(&alts);
        let alt_count = site.bases[alt_index];
        let capped = site.depth().min(self.args.max_depth);

        if alt_count == 0 {
            // A context with another base than the four has no histogram.
            if let Some(index) = context_index(&context) {
                let depth = capped.max(0) as usize;
                if counts.refs.len() <= depth {
                    counts.refs.resize(depth + 1, [0; 64]);
                }
                counts.refs[depth][index] += 1;
            }
            return false;
        }

        let alt = BASES[alt_index];
        let alt_f1r2 = site.f1r2[alt_index];
        if alt_count == 1 {
            let orientation = if alt_f1r2 == 1 {
                ReadOrientation::F1R2
            } else {
                ReadOrientation::F2R1
            };
            let bins = counts.alts.entry((context, alt, orientation)).or_default();
            *bins.entry(capped).or_insert(0) += 1;
            return false;
        }

        counts.table.push(AltSiteRecord {
            context,
            ref_count: site.bases[ref_index],
            alt_count,
            ref_f1r2: site.f1r2[ref_index],
            alt_f1r2,
            alt,
        });
        true
    }

    fn index_of(&self, sample: &str) -> Option<usize> {
        self.samples.iter().position(|known| known == sample)
    }

    fn counts_of(&self, sample: &str) -> Option<&Counts> {
        Some(&self.counts[self.index_of(sample)?])
    }

    /// The files `closeAndArchiveFiles` puts in the archive, by name, for every sample: the alt
    /// table always, since its writer exists from the start, and the two histogram files only
    /// once `writeHistograms` ran, which is on success.
    pub fn files(&self, histograms_written: bool) -> Vec<(String, String)> {
        let mut files = Vec::new();
        for sample in &self.samples {
            let stem = crate::get_sample_name::url_encode_utf8(sample);
            files.push((format!("{stem}.alt_table"), self.alt_table_text(sample)));
            if histograms_written {
                let mut refs = htsjdk_metrics::file::MetricsFile::new();
                refs.add_header(sample);
                refs.histograms = self.ref_histograms(sample);
                files.push((format!("{stem}.ref_histogram"), refs.write()));
                let mut alts = htsjdk_metrics::file::MetricsFile::new();
                alts.add_header(sample);
                alts.histograms = self.alt_histograms(sample);
                files.push((format!("{stem}.alt_histogram"), alts.write()));
            }
        }
        files
    }

    pub fn samples(&self) -> &[String] {
        &self.samples
    }

    pub fn alt_table(&self, sample: &str) -> &[AltSiteRecord] {
        self.counts_of(sample).map_or(&[], |counts| &counts.table)
    }

    /// The alt table file, header line included.
    pub fn alt_table_text(&self, sample: &str) -> String {
        let mut out = format!("#<METADATA>SAMPLE={sample}\n");
        out.push_str("context\tref_count\talt_count\tref_f1r2\talt_f1r2\tdepth\talt\n");
        for record in self.alt_table(sample) {
            out.push_str(&record.line());
            out.push('\n');
        }
        out
    }

    /// The reference histograms, in the order the reference walks its map.
    pub fn ref_histograms(&self, sample: &str) -> Vec<Histogram> {
        let refs: &[[i64; 64]] = self.counts_of(sample).map_or(&[], |counts| &counts.refs);
        ref_context_order()
            .into_iter()
            .map(|context| {
                let index = context_index(context.as_bytes()).expect("three of the four bases");
                let count = |depth: i32| {
                    refs.get(depth.max(0) as usize)
                        .map_or(0, |sites| sites[index])
                };
                histogram(&context, count, self.args.max_depth)
            })
            .collect()
    }

    /// The alt histograms, SORTED BY LABEL rather than in the reference's own order, which is an
    /// identity hash order and is not reproducible.
    pub fn alt_histograms(&self, sample: &str) -> Vec<Histogram> {
        let alts = self.counts_of(sample).map(|counts| &counts.alts);
        let mut histograms: Vec<Histogram> = Vec::new();
        for kmer in all_kmers() {
            let context: Context = kmer.as_bytes().try_into().expect("three bases");
            for alt in *BASES {
                if alt == context[REF_CONTEXT_PADDING] {
                    continue;
                }
                for orientation in [ReadOrientation::F1R2, ReadOrientation::F2R1] {
                    let bins = alts.and_then(|alts| alts.get(&(context, alt, orientation)));
                    let count = |depth: i32| *bins.and_then(|bins| bins.get(&depth)).unwrap_or(&0);
                    let label = format!("{kmer}_{}_{}", alt as char, orientation.label());
                    histograms.push(histogram(&label, count, self.args.max_depth));
                }
            }
        }
        histograms.sort_by(|left, right| left.value_label.cmp(&right.value_label));
        histograms
    }
}

/// One prefilled histogram: every bin from one to `max_depth`, with its count. A maximum under one
/// prefills nothing, and is then the one bin that every site is counted in.
fn histogram(label: &str, count: impl Fn(i32) -> i64, max_depth: i32) -> Histogram {
    let alone = (max_depth < 1 && count(max_depth) > 0).then_some(max_depth);
    Histogram {
        bin_label: BIN_NAME.to_string(),
        value_label: label.to_string(),
        key_class: "java.lang.Integer".to_string(),
        bins: (1..=max_depth)
            .chain(alone)
            .map(|depth| (depth.to_string(), count(depth) as f64))
            .collect(),
    }
}

/// A context's place among the 64, or `None` with another base than the four.
fn context_index(context: &[u8]) -> Option<usize> {
    (context.iter()).try_fold(0, |index, base| Some(4 * index + base_index(*base)?))
}

/// `BaseUtils.simpleBaseToBaseIndex`, for the upper-case bases this sees.
fn base_index(base: u8) -> Option<usize> {
    BASES.iter().position(|candidate| *candidate == base)
}

/// `MathUtils.maxElementIndex`, which keeps the FIRST maximum and so settles a tie on the lower
/// base index.
fn max_element_index(counts: &[i32; 4]) -> usize {
    let mut best = 0;
    for index in 1..counts.len() {
        if counts[index] > counts[best] {
            best = index;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use gatk_engine::java_random::JavaRandom;

    /// The counts and `isPileupGood` as the reference has them, over the list of the elements that
    /// count, are those of the site the elements add up to.
    #[test]
    fn a_site_is_what_the_list_of_its_elements_is() {
        let mut random = JavaRandom::new(3);
        let mut pick = |bound: i32| random.next_int_bound(bound);
        let (mut good, mut halved) = (0, 0);
        for round in 0..20_000 {
            let args = Args {
                min_median_map_qual: 20 + pick(3),
                ..Args::default()
            };
            // Mostly shallow; some deep enough for an indel to be let through.
            let count = if round % 20 == 0 {
                100 + pick(400)
            } else {
                pick(9)
            };
            let reads: Vec<_> = (0..count)
                .map(|_| ([b"ACGTN"[pick(5) as usize]], [20 + u8::from(pick(4) > 0)]))
                .collect();
            let elements: Vec<Element> = (reads.iter())
                .map(|(bases, quals)| Element {
                    sample: "s",
                    bases,
                    quals,
                    offset: 0,
                    reverse_strand: pick(2) == 0,
                    first_of_pair: pick(2) == 0,
                    mapping_quality: 18 + pick(7),
                    deletion: pick(200) == 0,
                    after_insertion: pick(200) == 0,
                    before_deletion_start: pick(200) == 0,
                })
                .collect();
            let mut site = Site::EMPTY;
            for element in &elements {
                site.add(element, &args);
            }

            let pileup: Vec<&Element> = (elements.iter())
                .filter(|element| i32::from(element.qual()) > args.min_base_quality)
                .collect();
            let of_base = |base: u8| pileup.iter().filter(move |element| element.base() == base);
            let is_f1r2 = |element: &&&Element| element.orientation() == ReadOrientation::F1R2;
            assert_eq!(site.bases, BASES.map(|base| of_base(base).count() as i32));
            assert_eq!(
                site.f1r2,
                BASES.map(|base| of_base(base).filter(is_f1r2).count() as i32)
            );

            let depth: i32 = site.bases.iter().sum();
            let is_indel =
                |e: &&&Element| e.deletion || e.after_insertion || e.before_deletion_start;
            let indels = pileup.iter().filter(is_indel).count() as i32;
            let qualities: Vec<f64> = (pileup.iter())
                .map(|element| element.mapping_quality as f64)
                .collect();
            let median = jmath::percentile::median(&qualities);
            let expected =
                depth > 0 && indels <= depth / 100 && median >= args.min_median_map_qual as f64;
            assert_eq!(
                site.is_good(&args),
                expected,
                "{qualities:?} under {args:?}"
            );
            good += i32::from(expected);
            halved += i32::from(depth > 0 && 2 * site.under == site.elements);
        }
        assert!(good > 5000 && halved > 1000, "{good} {halved}");
    }
}
