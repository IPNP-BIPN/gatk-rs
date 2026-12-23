//! What a variant walker's `ReadsContext` answers, for sites met in order: the reads over a site,
//! read along the sites so that only those around the one at hand are held.

use std::collections::VecDeque;

use gatk_engine::reads::{ReadsDataSource, ReadsError};
use htsjdk_bam::record::BamRecord;

type Records<'a> = Box<dyn Iterator<Item = Result<BamRecord, ReadsError>> + 'a>;
type Open<'a> = Box<dyn Fn(&str, i32) -> Result<Records<'a>, ReadsError> + 'a>;

/// The reads of one input around the site at hand.
pub struct ReadWindow<'a> {
    source: &'a ReadsDataSource,
    open: Open<'a>,
    records: Records<'a>,
    /// The first read that starts past the site.
    next: Option<BamRecord>,
    held: VecDeque<BamRecord>,
    /// The contig, by its place in the reads' header, and the start of the last site.
    site: Option<(i32, i32)>,
}

impl<'a> ReadWindow<'a> {
    /// `open` starts the traversal at a site: of indexed reads, over the rest of its contig at
    /// least, and of others, over the whole file. It starts again if the sites go back, and at each
    /// contig of indexed reads.
    pub fn new(
        source: &'a ReadsDataSource,
        open: impl Fn(&str, i32) -> Result<Records<'a>, ReadsError> + 'a,
    ) -> Self {
        ReadWindow {
            source,
            open: Box::new(open),
            records: Box::new(std::iter::empty()),
            next: None,
            held: VecDeque::new(),
            site: None,
        }
    }

    /// The reads over `start` of `contig`, in file order.
    pub fn over(
        &mut self,
        contig: &str,
        start: i32,
    ) -> Result<impl Iterator<Item = &BamRecord>, ReadsError> {
        let header = self.source.header();
        let sorted = header.attributes.get("SO") == Some("coordinate");
        let index = header.sequences.iter().position(|s| s.name == contig);
        // A contig the reads do not have holds none of them, and moves nothing.
        let index = index.map_or(-2, |index| index as i32);
        if index >= 0 {
            let site = (index, start);
            let indexed = self.source.has_index();
            if (self.site).is_none_or(|last| site < last || (indexed && last.0 != index)) {
                self.held.clear();
                self.records = (self.open)(contig, start)?;
                self.next = self.records.next().transpose()?;
            }
            self.site = Some(site);
            if sorted {
                self.held
                    .retain(|read| read.reference_index == index && read.alignment_end() >= start);
            }
            while let Some(read) = self.next.take() {
                // The reads with no place are last.
                let place = (read.reference_index as u32, read.alignment_start);
                if sorted && place > (index as u32, start) {
                    self.next = Some(read);
                    break;
                }
                if !sorted || (place.0 == index as u32 && read.alignment_end() >= start) {
                    self.held.push_back(read);
                }
                self.next = self.records.next().transpose()?;
            }
        }
        Ok(self.held.iter().filter(move |read| {
            read.reference_index == index
                && read.alignment_start <= start
                && read.alignment_end() >= start
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_window_finds_what_a_scan_would() {
        let mut sam = String::from("@SQ\tSN:a\tLN:9999\n@SQ\tSN:b\tLN:9999\n");
        let mut random = gatk_engine::java_random::JavaRandom::new(7);
        let mut places: Vec<(usize, i32, i32)> = (0..400)
            .map(|_| {
                let contig = random.next_int_bound(2) as usize;
                (
                    contig,
                    1 + random.next_int_bound(300),
                    1 + random.next_int_bound(40),
                )
            })
            .collect();
        places.sort_by_key(|(contig, start, _)| (*contig, *start));
        for (number, (contig, start, length)) in places.iter().enumerate() {
            let (name, bases) = (["a", "b"][*contig], "A".repeat(*length as usize));
            sam.push_str(&format!(
                "r{number}\t0\t{name}\t{start}\t60\t{length}M\t*\t0\t0\t{bases}\t{bases}\n"
            ));
        }
        for order in ["coordinate", "unsorted"] {
            let sam = format!("@HD\tVN:1.6\tSO:{order}\n{sam}");
            let (header, records) = htsjdk_bam::sam_file::read_sam(&sam).expect("a SAM text");
            let (bam, _) =
                gatk_tools::sam_output::write_records(&header, &records, false).expect("a BAM");
            let source = ReadsDataSource::from_bam_bytes(std::path::Path::new("w.bam"), &bam)
                .expect("a source");
            let mut window = ReadWindow::new(&source, |_, _| {
                source
                    .records_all()
                    .map(|records| Box::new(records) as Records)
            });
            // In order, twice over, so that the sites go back once.
            for round in 0..2 {
                for (at, contig) in ["a", "b", "c"].iter().enumerate() {
                    for start in (1..360).step_by(7 + round) {
                        let found: Vec<String> = window
                            .over(contig, start)
                            .expect("the reads")
                            .map(|read| read.read_name.clone())
                            .collect();
                        let scanned: Vec<String> = places
                            .iter()
                            .enumerate()
                            .filter(|(_, (c, s, l))| *c == at && *s <= start && s + l > start)
                            .map(|(number, _)| format!("r{number}"))
                            .collect();
                        assert_eq!(found, scanned, "{contig}:{start}, {order}");
                    }
                }
            }
        }
    }
}
