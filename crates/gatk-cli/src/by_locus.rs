//! Features held whole, asked for by locus: `featureContext.getValues(...)` over a list, answered
//! as a scan of the whole list in its order answers, without the scan.

use std::collections::HashMap;

/// Each contig's features sorted by start, with the longest span among them: a feature that
/// reaches `[start, stop]` starts in `[start - longest, stop]`.
pub struct ByLocus {
    contigs: HashMap<String, Contig>,
}

/// One contig's features as start, stop and list position, sorted by start, and the longest span.
type Contig = (Vec<(i64, i64, usize)>, i64);

impl ByLocus {
    /// The features' contig, start and stop, in the list's order.
    pub fn new<'a>(loci: impl IntoIterator<Item = (&'a str, i64, i64)>) -> Self {
        let mut contigs: HashMap<String, Contig> = HashMap::new();
        for (index, (contig, start, stop)) in loci.into_iter().enumerate() {
            if !contigs.contains_key(contig) {
                contigs.insert(contig.to_string(), Default::default());
            }
            let (features, longest) = contigs.get_mut(contig).expect("inserted above");
            features.push((start, stop, index));
            *longest = (*longest).max(stop - start);
        }
        for (features, _) in contigs.values_mut() {
            features.sort_by_key(|feature| feature.0);
        }
        ByLocus { contigs }
    }

    /// A list of variants, each at its contig, start and stop.
    pub fn of_variants(records: &[htsjdk_vcf::variant::VariantContext]) -> Self {
        Self::new(
            records
                .iter()
                .map(|record| (record.contig.as_str(), record.start, record.stop)),
        )
    }

    /// The list positions, in order, of the features on `contig` with `feature.start <= stop` and
    /// `feature.stop >= start`.
    pub fn overlapping(&self, contig: &str, start: i64, stop: i64) -> Vec<usize> {
        let Some((features, longest)) = self.contigs.get(contig) else {
            return Vec::new();
        };
        let from = features.partition_point(|feature| feature.0 < start.saturating_sub(*longest));
        let to = features.partition_point(|feature| feature.0 <= stop);
        let mut found: Vec<usize> = features[from..to.max(from)]
            .iter()
            .filter(|feature| feature.1 >= start)
            .map(|feature| feature.2)
            .collect();
        found.sort_unstable();
        found
    }

    /// The list positions, in order, of the features on `contig` that start at `start`.
    pub fn starting_at(&self, contig: &str, start: i64) -> Vec<usize> {
        let Some((features, _)) = self.contigs.get(contig) else {
            return Vec::new();
        };
        let from = features.partition_point(|feature| feature.0 < start);
        let to = features.partition_point(|feature| feature.0 <= start);
        let mut found: Vec<usize> = features[from..to].iter().map(|feature| feature.2).collect();
        found.sort_unstable();
        found
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every query answers what the scan answers, over features out of order, overlapping,
    /// zero-length, reversed and on two contigs.
    #[test]
    fn answers_what_a_scan_answers() {
        let mut seed = 7u64;
        let mut next = |bound: i64| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as i64) % bound
        };
        let features: Vec<(&str, i64, i64)> = (0..400)
            .map(|_| {
                let contig = if next(2) == 0 { "a" } else { "b" };
                let start = next(1000);
                (contig, start, start + next(60) - 5)
            })
            .collect();
        let index = ByLocus::new(features.iter().copied());
        for _ in 0..2000 {
            let contig = if next(3) == 0 {
                "c"
            } else if next(2) == 0 {
                "a"
            } else {
                "b"
            };
            let (start, stop) = (next(1100) - 50, next(1100) - 50);
            let scan: Vec<usize> = (0..features.len())
                .filter(|&i| {
                    features[i].0 == contig && features[i].1 <= stop && features[i].2 >= start
                })
                .collect();
            assert_eq!(index.overlapping(contig, start, stop), scan);
            let at: Vec<usize> = (0..features.len())
                .filter(|&i| features[i].0 == contig && features[i].1 == start)
                .collect();
            assert_eq!(index.starting_at(contig, start), at);
        }
    }
}
