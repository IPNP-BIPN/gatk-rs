//! Sites by contig and start, for a tool that streams reads past a fixed set of sites and asks,
//! read by read, which sites it can reach: the per-site scan of every read, without holding them.

use std::collections::HashMap;

/// Each site's index under its contig, sorted by start.
pub struct SiteIndex<'a> {
    by_contig: HashMap<&'a str, Vec<(i32, usize)>>,
}

impl<'a> SiteIndex<'a> {
    /// `sites` as (contig, start, index); the index is what [`Self::starting_in`] hands back.
    pub fn new(sites: impl IntoIterator<Item = (&'a str, i32, usize)>) -> Self {
        let mut by_contig: HashMap<&str, Vec<(i32, usize)>> = HashMap::new();
        for (contig, start, index) in sites {
            by_contig.entry(contig).or_default().push((start, index));
        }
        for sites in by_contig.values_mut() {
            sites.sort_unstable();
        }
        SiteIndex { by_contig }
    }

    /// The sites on `contig` whose start is in `[low, high]`.
    pub fn starting_in(
        &self,
        contig: &str,
        low: i32,
        high: i32,
    ) -> impl Iterator<Item = usize> + '_ {
        let sites = self.by_contig.get(contig).map_or(&[][..], Vec::as_slice);
        let from = sites.partition_point(|&(start, _)| start < low);
        sites[from..]
            .iter()
            .take_while(move |&&(start, _)| start <= high)
            .map(|&(_, index)| index)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The index answers what filtering every site answers: ties, both ends of the range, an
    /// empty range, another contig and one never seen.
    #[test]
    fn starting_in_is_the_scan() {
        let contigs = ["a", "b"];
        let sites: Vec<(&str, i32)> = (0..200)
            .map(|i| (contigs[i % 2], ((i * 37) % 50) as i32 + 1))
            .collect();
        let index = SiteIndex::new(sites.iter().enumerate().map(|(i, &(c, s))| (c, s, i)));
        for contig in ["a", "b", "c"] {
            for low in -1..55 {
                for high in [low - 1, low, low + 3, low + 60] {
                    let mut got: Vec<usize> = index.starting_in(contig, low, high).collect();
                    got.sort_unstable();
                    let want: Vec<usize> = (0..sites.len())
                        .filter(|&i| {
                            sites[i].0 == contig && sites[i].1 >= low && sites[i].1 <= high
                        })
                        .collect();
                    assert_eq!(got, want, "{contig} [{low}, {high}]");
                }
            }
        }
    }
}
