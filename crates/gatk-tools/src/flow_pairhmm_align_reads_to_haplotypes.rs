//! `FlowPairHMMAlignReadsToHaplotypes`: every read scored against every haplotype, and what the
//! concise format makes of it.
//!
//! The `FlowBased` engine is ported as the tool runs it, with exact matching: the read's flow
//! matrix read off along the haplotype's key, the start stepped by four flows. The `FlowBasedHMM`
//! engine is not. Above all the concise format's reference score is recorded from inside the branch
//! that raises the best score, and so depends on the order of the haplotype FASTA.
//!
//! Ported from
//! `org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AlleleLikelihoodWriter`,
//! `org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ConciseAlleleLikelihoodWriter`
//! and `org.broadinstitute.hellbender.tools.walkers.featuremapping.FlowPairHMMAlignReadsToHaplotypes`
//! in GATK 4.6.2.0.

use std::ops::Range;

use crate::flow_based_read::FlowRead;

/// One haplotype of the FASTA: its name, and whether `--ref-haplotype` named it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Haplotype {
    pub name: String,
    pub is_reference: bool,
}

impl Haplotype {
    /// `new Haplotype(bases, name.equals(refHaplotypeName))`, which is an equality on the NAME.
    ///
    /// A `--ref-haplotype` the FASTA does not name leaves every haplotype non-reference, which is
    /// the same state as not passing the argument at all.
    pub fn new(name: &str, reference_name: Option<&str>) -> Haplotype {
        Haplotype {
            name: name.to_string(),
            is_reference: reference_name == Some(name),
        }
    }
}

/// `%.3f` and `%.03f`, which are the same format written two ways.
///
/// An infinity is printed by name rather than as a number, so the concise format's reference
/// column can read `Infinity` and its score column `-Infinity`.
pub fn three_decimals(value: f64) -> String {
    gatk_engine::java_format::format_decimals(value, 3)
}

// ================================================================================================
// The expanded format.
// ================================================================================================

/// The header of the expanded format: `Read` and then one column per haplotype.
pub fn expanded_header(haplotypes: &[Haplotype]) -> String {
    let mut line = String::from("Read");
    for haplotype in haplotypes {
        line.push('\t');
        line.push_str(&haplotype.name);
    }
    line
}

/// One row of the expanded format: the read's name and its score against each haplotype.
pub fn expanded_row(read: &str, scores: &[f64]) -> String {
    let mut line = String::from(read);
    for score in scores {
        line.push('\t');
        line.push_str(&three_decimals(*score));
    }
    line
}

/// The whole expanded file.
///
/// The header is written once, before the first buffer of reads, rather than once per buffer.
pub fn expanded_file(haplotypes: &[Haplotype], rows: &[(String, Vec<f64>)]) -> String {
    let mut text = expanded_header(haplotypes);
    text.push('\n');
    for (read, scores) in rows {
        text.push_str(&expanded_row(read, scores));
        text.push('\n');
    }
    text
}

// ================================================================================================
// The concise format.
// ================================================================================================

/// The header of the concise format, whose five columns are fixed.
pub const CONCISE_HEADER: &str = "Read\tBest_hap\tBest_score\tDiff_from_second\tDiff_from_ref";

/// What one read's scores reduce to in the concise format.
#[derive(Debug, Clone, PartialEq)]
pub struct Concise {
    /// The best haplotype's name, EMPTY when no score beat negative infinity.
    pub best_haplotype: String,
    pub best_score: f64,
    pub second_best_score: f64,
    /// The reference's score, recorded only while the reference was the best so far.
    pub reference_score: f64,
}

impl Concise {
    pub fn difference_from_second(&self) -> f64 {
        self.best_score - self.second_best_score
    }

    pub fn difference_from_reference(&self) -> f64 {
        self.best_score - self.reference_score
    }
}

/// The concise reduction of one read's row.
///
/// Three things follow from where the assignments sit. The best score is raised only by a STRICTLY
/// greater score, so the first of an exact tie wins. The second-best score is raised either by the
/// score the best one displaces or by a score that beats it without beating the best. And the
/// REFERENCE SCORE IS ASSIGNED INSIDE THE FIRST BRANCH, so it is recorded only while the reference
/// is the best haplotype seen so far: a reference that comes after a better haplotype leaves it at
/// negative infinity, and the difference from it is then an infinity.
pub fn concise(haplotypes: &[Haplotype], scores: &[f64]) -> Concise {
    let mut best_haplotype = String::new();
    let mut best_score = f64::NEG_INFINITY;
    let mut second_best_score = f64::NEG_INFINITY;
    let mut reference_score = f64::NEG_INFINITY;
    for (haplotype, score) in haplotypes.iter().zip(scores.iter()) {
        if *score > best_score {
            second_best_score = best_score;
            best_score = *score;
            best_haplotype = haplotype.name.clone();
            if haplotype.is_reference {
                reference_score = *score;
            }
        } else if *score > second_best_score {
            second_best_score = *score;
        }
    }
    Concise {
        best_haplotype,
        best_score,
        second_best_score,
        reference_score,
    }
}

/// One row of the concise format.
pub fn concise_row(read: &str, concise: &Concise) -> String {
    format!(
        "{read}\t{}\t{}\t{}\t{}",
        concise.best_haplotype,
        three_decimals(concise.best_score),
        three_decimals(concise.difference_from_second()),
        three_decimals(concise.difference_from_reference())
    )
}

/// The whole concise file.
pub fn concise_file(haplotypes: &[Haplotype], rows: &[(String, Vec<f64>)]) -> String {
    let mut text = String::from(CONCISE_HEADER);
    text.push('\n');
    for (read, scores) in rows {
        text.push_str(&concise_row(read, &concise(haplotypes, scores)));
        text.push('\n');
    }
    text
}

// ================================================================================================
// The walk.
// ================================================================================================

/// `BUFFER_SIZE_LIMIT`: how many reads are scored in one go.
///
/// The buffer decides only when the matrix is computed, not what it holds, so a file of fewer
/// reads than this is one buffer and comes out the same as any other.
pub const BUFFER_SIZE_LIMIT: usize = 50;

/// The buffers a run of `count` reads is split into, as their lengths.
pub fn buffers(count: usize) -> Vec<usize> {
    let mut lengths = vec![BUFFER_SIZE_LIMIT; count / BUFFER_SIZE_LIMIT];
    // The last buffer is flushed at the end of the traversal whatever its length, INCLUDING when
    // it is empty: a count that is a multiple of the limit still gets a final empty flush.
    lengths.push(count % BUFFER_SIZE_LIMIT);
    lengths
}

/// The two engines the tool accepts, by the name `-E` takes.
pub const ENGINES: [&str; 2] = ["FlowBased", "FlowBasedHMM"];

/// The refusal any other engine produces.
///
/// It is a bare `RuntimeException` rather than a `UserException`, so it reads as a crash and not
/// as an argument being wrong.
pub const UNKNOWN_ENGINE_MESSAGE: &str = "Accepted engines are FlowBasedHMM or FlowBased";

pub fn is_known_engine(name: &str) -> bool {
    ENGINES.contains(&name)
}

// ================================================================================================
// The FlowBased engine.
// ================================================================================================

/// `FlowBasedAlignmentLikelihoodEngine.ALIGNMENT_UNCERTAINTY`, the step of the start search.
const ALIGNMENT_UNCERTAINTY: usize = 4;
/// `COMMON_PROB_VALUE_1` and `_2`, whose logarithms the optimised computation looks up.
const COMMON_PROB_VALUE_1: f64 = 0.988;
const COMMON_PROB_VALUE_2: f64 = 0.001;

/// `Precision.equals(x, y)`: equal to within one ulp.
fn within_one_ulp(x: f64, y: f64) -> bool {
    if x.is_nan() || y.is_nan() {
        return false;
    }
    let order = |value: f64| {
        let bits = value.to_bits() as i64;
        if bits < 0 {
            i64::MIN - bits
        } else {
            bits
        }
    };
    (order(x) - order(y)).abs() <= 1
}

/// `Math.log10`, correctly rounded as the JVM's is: the platform's can be an ulp away, which a
/// sum of a read's flows carries into its likelihood.
///
/// Remembered by the input's bits, which is exact because the function is: a read's flow
/// probabilities are few distinct values, and every haplotype and every shift took the logarithm
/// of each again, most of this tool's CPU. The cache is direct-mapped and per thread, so it is
/// bounded and needs no lock; a collision only costs a recomputation.
fn log10(value: f64) -> f64 {
    const SLOTS: usize = 1024;
    thread_local! {
        static CACHE: std::cell::RefCell<Vec<(u64, f64)>> =
            // A NaN's bits never come back as an input's with this payload, so an empty slot
            // never matches; and a NaN input is computed, not looked up.
            std::cell::RefCell::new(vec![(f64::NAN.to_bits() ^ 1, 0.0); SLOTS]);
    }
    if value.is_nan() {
        return jmath::math::log10(value);
    }
    let bits = value.to_bits();
    let slot = (bits ^ (bits >> 29) ^ (bits >> 47)) as usize % SLOTS;
    CACHE.with_borrow_mut(|cache| {
        let entry = &mut cache[slot];
        if entry.0 != bits {
            *entry = (bits, jmath::math::log10(value));
        }
        entry.1
    })
}

/// `FlowBasedHaplotype`: the haplotype's key and the base each of its flows reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FlowHaplotype {
    pub key: Vec<i32>,
    pub flow_order: Vec<u8>,
}

impl FlowHaplotype {
    /// `None` where `baseArrayToKey`'s period guard trips.
    pub fn new(bases: &[u8], flow_order: &str) -> Option<FlowHaplotype> {
        let key = crate::flow_based_read::base_array_to_key(bases, flow_order)?;
        let order = flow_order.as_bytes();
        let flow_order = (0..key.len()).map(|i| order[i % order.len()]).collect();
        Some(FlowHaplotype { key, flow_order })
    }
}

/// The likelihoods of one read against haplotypes, one after another.
pub struct Scorer {
    /// The base the read's first flow reads.
    read_first: u8,
    /// How many hmers a flow has.
    hmers: usize,
    /// The logarithm of each hmer's probability at each flow, flow after flow: every start and
    /// every haplotype reads the same few, and a logarithm is most of a cell's cost.
    terms: Vec<f64>,
    /// Where in the last haplotype's key the read fitted best, and so likely in the next one's.
    pub likely: usize,
}

/// How many starts are added up side by side.
const LANES: usize = 8;

impl Scorer {
    pub fn new(read: &FlowRead, optimized: bool, likely: usize) -> Self {
        let hmers = read.max_hmer.max(0) as usize + 1;
        let mut terms = vec![0.0; hmers * read.key.len()];
        let mut last = (1.0, 0.0);
        for hmer in 0..hmers {
            for flow in 0..read.key.len() {
                let probability = read.prob(flow, hmer as i32);
                if probability != last.0 {
                    last = (probability, log_probability(probability, optimized));
                }
                terms[flow * hmers + hmer] = last.1;
            }
        }
        Scorer {
            read_first: read.flow_order.first().copied().unwrap_or(0),
            hmers,
            terms,
            likely,
        }
    }

    /// `flowLikelihoodScore` and `optimizedFlowLikelihoodScore` over the haplotype's flows `clip`:
    /// from the first of them reading the read's first base, stepping by four flows, the best sum
    /// of the read's log probabilities. Negative infinity where the read's key does not fit.
    ///
    /// The best sum is the same in whichever order the starts are tried, so the likely one is
    /// among the first, which leaves the others little to add up.
    pub fn score(&mut self, haplotype: &FlowHaplotype, clip: Range<usize>) -> f64 {
        let read_first = |base: &u8| *base == self.read_first;
        let order = &haplotype.flow_order[clip.clone()];
        let first = clip.start + order.iter().position(read_first).unwrap_or(0);
        let Some(room) = clip.end.checked_sub(first + self.terms.len() / self.hmers) else {
            return f64::NEG_INFINITY;
        };
        let starts = room / ALIGNMENT_UNCERTAINTY + 1;
        // A cell past the longest hmer is the longest's. The lanes past the last start read zeros.
        let hmer = |flow: &i32| (*flow & 0xff).min(self.hmers as i32 - 1) as u8;
        let mut key: Vec<u8> = haplotype.key[first..clip.end].iter().map(hmer).collect();
        key.resize(key.len() + LANES * ALIGNMENT_UNCERTAINTY, 0);

        let likely = self.likely.saturating_sub(first) / ALIGNMENT_UNCERTAINTY;
        let mut before = likely.min(starts - 1) / LANES;
        let mut after = before;
        let mut best = f64::NEG_INFINITY;
        let mut attempt = |lanes: usize| {
            let from = lanes * LANES;
            let sums = self.sums(&key[from * ALIGNMENT_UNCERTAINTY..], starts - from, best);
            for (lane, sum) in sums.into_iter().enumerate().take(starts - from) {
                if sum > best {
                    best = sum;
                    self.likely = first + (from + lane) * ALIGNMENT_UNCERTAINTY;
                }
            }
        };
        while after * LANES < starts || before > 0 {
            if after * LANES < starts {
                attempt(after);
                after += 1;
            }
            if before > 0 {
                before -= 1;
                attempt(before);
            }
        }
        best
    }

    /// The read's log probabilities along `key` from its first `LANES` starts, of which `starts`
    /// are, added up in the flows' order. No term is above zero, so sums that are all below `best`
    /// stay below it, and go no further.
    fn sums(&self, key: &[u8], starts: usize, best: f64) -> [f64; LANES] {
        let mut sums = [0.0; LANES];
        for (flow, terms) in self.terms.chunks_exact(self.hmers).enumerate() {
            let key = &key[flow..flow + (LANES - 1) * ALIGNMENT_UNCERTAINTY + 1];
            for (lane, sum) in sums.iter_mut().enumerate() {
                *sum += terms[key[lane * ALIGNMENT_UNCERTAINTY] as usize];
            }
            if flow % 8 == 7 && sums.iter().take(starts).all(|sum| *sum < best) {
                break;
            }
        }
        sums
    }
}

/// The logarithm a flow adds. The optimised computation has two common ones ready, and takes a
/// probability within an ulp of one of theirs for it.
fn log_probability(probability: f64, optimized: bool) -> f64 {
    let mut common = [COMMON_PROB_VALUE_1, COMMON_PROB_VALUE_2].into_iter();
    let ready = common.find(|common| optimized && within_one_ulp(probability, *common));
    log10(ready.unwrap_or(probability))
}

/// `FastaSequenceFile(path, false)`: every record, its name the whole header line.
pub fn read_haplotype_fasta(text: &str) -> Vec<(String, Vec<u8>)> {
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    for line in text.lines() {
        if let Some(name) = line.strip_prefix('>') {
            records.push((name.trim_end().to_string(), Vec::new()));
        } else if let Some((_, bases)) = records.last_mut() {
            bases.extend(line.trim_end().bytes());
        }
    }
    records
}

#[cfg(test)]
mod tests {
    /// The remembered logarithm is the computed one, bit for bit, whether its slot was empty,
    /// held the same input or held another, and for the inputs a logarithm treats apart.
    #[test]
    fn the_remembered_log10_is_the_computed_one() {
        let mut state = 11u64;
        let mut inputs: Vec<f64> = (0..20_000)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (state >> 11) as f64 / (1u64 << 53) as f64
            })
            .collect();
        inputs.extend([
            0.0,
            -0.0,
            1.0,
            -1.0,
            f64::INFINITY,
            f64::MIN_POSITIVE,
            5e-324,
        ]);
        // Twice over, so the second pass reads what the first remembered.
        for value in inputs.iter().chain(inputs.iter()) {
            assert_eq!(
                super::log10(*value).to_bits(),
                jmath::math::log10(*value).to_bits(),
                "{value:e}"
            );
        }
        assert!(super::log10(f64::NAN).is_nan());
    }

    /// Whatever start the haplotype before leaves as the likely one, a score is the greatest of
    /// every start's whole sum: for reads of the haplotypes and of nothing, for keys that do not
    /// fit, and for haplotypes clipped at either end.
    #[test]
    fn a_score_is_the_best_of_every_start_s_sum() {
        use crate::flow_based_read::{FlowArguments, FlowRead};
        use htsjdk_bam::tag::{Tag, TagValue};
        let mut state = 5u32;
        let mut random = move |below: u32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 16) % below
        };
        let drawn: Vec<u8> = (0..500).map(|_| b"TGCA"[random(4) as usize]).collect();
        let window = &drawn[..150];
        let mut haplotypes = [window, &drawn[150..270], &drawn[270..300]]
            .map(<[u8]>::to_vec)
            .to_vec();
        for (at, instead) in [(40, "".as_bytes()), (70, b"GG"), (90, b"C")] {
            haplotypes.push([&window[..at], instead, &window[at + 1..]].concat());
        }
        let (mut fitted, mut apart) = (0, 0);
        for from in (0..100).step_by(3) {
            let bases = if from % 5 == 0 {
                &drawn[300 + from..350 + from]
            } else {
                &window[from..from + 50]
            };
            let mut read = htsjdk_bam::record::BamRecord {
                read_bases: bases.to_vec(),
                base_qualities: (0..50).map(|_| 5 + random(35) as u8).collect(),
                ..Default::default()
            };
            let values = (0..50).map(|_| random(5) as i8 - 2).collect();
            let unsigned = false;
            read.tags
                .insert(Tag::new(b"tp"), TagValue::ByteArray { values, unsigned });
            let read = FlowRead::new(&read, "TGCA", 12, &FlowArguments::default());
            let read = read.expect("a flow read");
            for optimized in [false, true] {
                let mut scorer = super::Scorer::new(&read, optimized, random(200) as usize);
                for haplotype in &haplotypes {
                    let haplotype = super::FlowHaplotype::new(haplotype, "TGCA").expect("a key");
                    let flows = haplotype.key.len();
                    let clip = random(9) as usize..flows - random(9) as usize;
                    for clip in [0..flows, clip] {
                        let bases = &haplotype.flow_order[clip.clone()];
                        let first = bases.iter().position(|base| *base == read.flow_order[0]);
                        let mut best = f64::NEG_INFINITY;
                        for start in (clip.start + first.expect("four flows")..).step_by(4) {
                            if start + read.key.len() > clip.end {
                                break;
                            }
                            let mut sum = 0.0;
                            for flow in 0..read.key.len() {
                                let cell = read.prob(flow, haplotype.key[start + flow]);
                                sum += super::log_probability(cell, optimized);
                            }
                            best = f64::max(best, sum);
                        }
                        let score = scorer.score(&haplotype, clip);
                        assert_eq!(score.to_bits(), best.to_bits(), "{score} for {best}");
                        fitted += usize::from(best > -20.0);
                        apart += usize::from(best == f64::NEG_INFINITY);
                    }
                }
            }
        }
        assert!(fitted > 200 && apart > 100, "{fitted} {apart}");
    }
}
