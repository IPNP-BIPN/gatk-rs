//! A file's features by contig, so that those an interval overlaps are reached by their position
//! and not by looking at every feature for every interval.

use std::collections::HashMap;

use crate::interval::SimpleInterval;
use crate::variant_source::Located;

/// One contig's features, in the file's order.
struct Contig<'a, T> {
    features: Vec<&'a T>,
    /// The furthest stop up to each of them: unlike the stops themselves, it never goes back.
    reached: Vec<i32>,
    /// Whether they start in order. Where they do not, all of them are looked at.
    sorted: bool,
}

/// The answers of an indexed file's reader, over its features held in memory.
pub struct ContigSpans<'a, T>(HashMap<&'a str, Contig<'a, T>>);

impl<'a, T: Located> ContigSpans<'a, T> {
    pub fn new(features: &'a [T]) -> Self {
        let mut contigs: HashMap<&str, Contig<T>> = HashMap::new();
        for feature in features {
            let contig = contigs.entry(feature.contig()).or_insert(Contig {
                features: Vec::new(),
                reached: Vec::new(),
                sorted: true,
            });
            let last = contig.features.last();
            contig.sorted &= last.is_none_or(|last| last.start() <= feature.start());
            let reached = contig.reached.last().copied().unwrap_or(i32::MIN);
            contig.reached.push(reached.max(feature.stop()));
            contig.features.push(feature);
        }
        ContigSpans(contigs)
    }

    /// The features that overlap `interval`, in the file's order. On a sorted contig they lie
    /// between the first that reaches it and the first that starts after it.
    pub fn overlapping<'q>(
        &'q self,
        interval: &'q SimpleInterval,
    ) -> impl Iterator<Item = &'a T> + 'q
    where
        'a: 'q,
    {
        let contig = self.0.get(interval.contig.as_str());
        contig.into_iter().flat_map(move |contig| {
            let first = if contig.sorted {
                (contig.reached).partition_point(|reached| *reached < interval.start)
            } else {
                0
            };
            (contig.features[first..].iter().copied())
                .take_while(move |feature| !contig.sorted || feature.start() <= interval.end)
                .filter(move |feature| {
                    interval.overlaps(feature.contig(), feature.start(), feature.stop())
                })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct At(&'static str, i32, i32);
    impl Located for At {
        fn contig(&self) -> &str {
            self.0
        }
        fn start(&self) -> i32 {
            self.1
        }
        fn stop(&self) -> i32 {
            self.2
        }
    }

    /// The features found by position are the ones a scan of every feature finds, a long one that
    /// later short ones hide included, on a sorted contig and on an unsorted one.
    #[test]
    fn each_interval_finds_what_a_scan_would() {
        let features = [
            At("1", 5, 5),
            At("1", 10, 400),
            At("1", 12, 12),
            At("1", 300, 310),
            At("2", 90, 95),
            At("2", 20, 30),
        ];
        let spans = ContigSpans::new(&features);
        for (contig, start, end, expected) in [
            ("1", 1, 4, &[][..]),
            ("1", 11, 12, &[10, 12]),
            ("1", 200, 305, &[10, 300]),
            ("2", 25, 92, &[90, 20]),
            ("3", 1, 9, &[]),
        ] {
            let interval = SimpleInterval::new(contig, start, end).expect("an interval");
            let found: Vec<i32> = spans.overlapping(&interval).map(|at| at.1).collect();
            let scanned: Vec<i32> = (features.iter())
                .filter(|at| interval.overlaps(at.0, at.1, at.2))
                .map(|at| at.1)
                .collect();
            assert_eq!(found, expected, "{contig}:{start}-{end}");
            assert_eq!(found, scanned, "{contig}:{start}-{end}");
        }
    }
}
