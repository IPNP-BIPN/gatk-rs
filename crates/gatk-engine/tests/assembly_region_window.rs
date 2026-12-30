//! `RegionWalk` walking a shard a window at a time against walking it whole.
//!
//! A window holds only the reads overlapping it, may be walked while later ones are being read, and
//! a region gets its reads from the windows its loci were in, so everything a tool can see has to
//! come out the same: every evaluator call with its pileup, every active region with its reads in
//! order, and the generator as the regions and the downsampler draw from it in turn.

use gatk_engine::assembly_region::RegionError;
use gatk_engine::assembly_region_iterator::AssemblyRegionArgs;
use gatk_engine::assembly_region_walker::{
    make_read_shards, Downsampler, RegionWalk, Step, WalkedWindow, WalkerError, WalkerReads, Window,
};
use gatk_engine::downsampling::positional_downsample_with;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::java_random::JavaRandom;
use gatk_engine::locus_iterator::elements_of;
use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

fn header() -> SamHeader {
    let mut header = SamHeader::default();
    header.sequences.push(SequenceRecord::new("chr1", 6000));
    header.sequences.push(SequenceRecord::new("chr2", 3000));
    let mut group = ReadGroup::new("rg1");
    group.attributes.set("SM", "sample1");
    header.read_groups.push(group);
    header
}

/// Coordinate-sorted reads with piles at one start (so the downsampler draws), deletions,
/// insertions, soft clips, long spans and coverage gaps.
fn reads() -> Vec<BamRecord> {
    let mut random = JavaRandom::new(7);
    let mut out = Vec::new();
    for (reference_index, length) in [(0, 6000), (1, 3000)] {
        let mut start = 1;
        while start < length - 400 {
            let pile = if random.next_int_bound(9) == 0 {
                8
            } else {
                1 + random.next_int_bound(3)
            };
            for _ in 0..pile {
                let cigar = match random.next_int_bound(6) {
                    0 => "20M5D30M",
                    1 => "10S40M",
                    2 => "25M3I22M",
                    3 => "30M200N20M",
                    _ => "50M",
                };
                let cigar = htsjdk_bam::text_parse::parse_cigar(cigar).expect("a cigar");
                let bases = cigar.read_length() as usize;
                let mut tags = htsjdk_bam::tag::Tags::new();
                tags.insert(Tag::new(b"RG"), TagValue::Str("rg1".to_string()));
                out.push(BamRecord {
                    read_name: format!("r{}", out.len()),
                    reference_index,
                    alignment_start: start,
                    mapping_quality: 60,
                    read_bases: (0..bases)
                        .map(|i| b"ACGT"[(i * 7 + start as usize) % 4])
                        .collect(),
                    base_qualities: vec![30; bases],
                    cigar,
                    tags,
                    ..Default::default()
                });
            }
            // Mostly dense, now and then a gap no read covers.
            start += if random.next_int_bound(40) == 0 {
                300
            } else {
                1 + random.next_int_bound(12)
            };
        }
    }
    out
}

/// How the tool finds what covers a window's loci.
#[derive(Clone, Copy, Debug)]
enum Look {
    /// In the pileups of a walk, the way the others are to agree with.
    Pileups,
    /// In the reads, one after the other.
    Reads,
}

/// Everything the tool sees: the evaluator's calls, then each region with its reads and the
/// generator as the region draws from it.
fn run(window: Option<i32>, look: Look, ahead: usize, intervals: &[SimpleInterval]) -> Vec<String> {
    walk(window, false, look, ahead, reads(), intervals).expect("a traversal")
}

/// The names of the reads over each of the window's loci, which are in the pileup's order.
fn names_over(window: &Window, samples: &[Option<String>], header: &SamHeader) -> Vec<Vec<String>> {
    let mut names = Vec::new();
    if window.loci().is_empty() {
        return names;
    }
    let reads = (window.reads_as_piled_up(samples, header)).expect("reads in order, of the sample");
    for interval in window.loci() {
        let first = names.len();
        names.resize_with(first + interval.size() as usize, Vec::new);
        for read in &reads {
            elements_of(read, (interval.start, interval.end), |position, _| {
                names[first + (position - interval.start) as usize].push(read.read_name.clone());
            })
            .expect("no malformed read");
        }
    }
    names
}

/// `ahead` windows are out at once.
fn walk(
    window: Option<i32>,
    strict_order: bool,
    look: Look,
    ahead: usize,
    reads: Vec<BamRecord>,
    intervals: &[SimpleInterval],
) -> Result<Vec<String>, WalkerError> {
    let header = header();
    let mut walker = WalkerReads::held(&reads, &header);
    walker.window = window;
    walker.strict_order = strict_order;
    let args = AssemblyRegionArgs {
        max_reads_per_alignment_start: 3,
        ..Default::default()
    };
    let new_batch = |_: &BamRecord, previous: &BamRecord, next: &BamRecord| {
        (previous.reference_index, previous.alignment_start)
            != (next.reference_index, next.alignment_start)
    };
    let run = |reads: &[BamRecord], random: &mut JavaRandom| {
        positional_downsample_with(reads, 3, random, false)
    };
    let mut random = JavaRandom::new(42);
    let (mut seen, mut called) = (Vec::new(), Vec::new());
    let shards = make_read_shards(intervals, args.assembly_region_padding, &header).unwrap();
    let downsampler = Downsampler {
        exists: true,
        new_batch: &new_batch,
        run: &run,
    };
    let mut walk = RegionWalk::new(&walker, shards, &args, &header, downsampler, true);
    let mut out: std::collections::VecDeque<WalkedWindow<f64>> = Default::default();
    loop {
        // Only an active region's reads are read.
        while let Some(region) = walk.next_region(&|active| active) {
            let mut region = region?;
            region.fill(&header)?;
            let names: Vec<&str> = (region.region.reads().iter())
                .map(|r| r.read_name.as_str())
                .collect();
            called.push(format!(
                "{:?} {:?} {} {} next={}",
                region.region.span(),
                region.region.padded_span(),
                region.is_active,
                names.join(","),
                // The tool's own draw while calling the region.
                random.next_int(),
            ));
        }
        if out.len() < ahead {
            match walk.step(&mut random)? {
                Step::Window(window) => {
                    let mut answer = |contig: &str, position: i32, names: Vec<String>| {
                        seen.push(format!("{contig}:{position} {}", names.join(",")));
                        f64::from(names.len().is_multiple_of(5) && !names.is_empty())
                    };
                    let samples = [Some("sample1".to_string())];
                    out.push_back(match look {
                        Look::Pileups => window.walk(&samples, &header, &mut |locus, context| {
                            let names = context.map(|c| {
                                (c.pileup.elements.iter())
                                    .map(|e| e.read.read_name.clone())
                                    .collect()
                            });
                            answer(&locus.contig, locus.start, names.unwrap_or_default())
                        }),
                        Look::Reads => {
                            let loci = (window.loci().iter()).flat_map(|interval| {
                                let contig = interval.contig.clone();
                                (interval.start..=interval.end).map(move |p| (contig.clone(), p))
                            });
                            let loci: Vec<(String, i32)> = loci.collect();
                            let names = names_over(&window, &samples, &header);
                            assert_eq!(names.len(), loci.len());
                            let answers =
                                loci.iter().zip(names).map(|((contig, position), names)| {
                                    (!names.is_empty(), answer(contig, *position, names))
                                });
                            window.answered(answers.collect::<Vec<_>>())
                        }
                    });
                    continue;
                }
                Step::Draws if out.is_empty() && !walk.is_releasable() => walk.draw(&mut random),
                Step::Done if out.is_empty() && !walk.is_releasable() => break,
                _ => {}
            }
        }
        if let Some(window) = out.pop_front() {
            walk.take_back(window, &mut |_, prob| (prob, None))?;
        }
    }
    seen.append(&mut called);
    Ok(seen)
}

#[test]
fn windows_walk_what_the_whole_shard_walks() {
    let intervals = [
        SimpleInterval::new("chr1", 1, 2200).unwrap(),
        SimpleInterval::new("chr1", 2500, 5000).unwrap(),
        SimpleInterval::new("chr2", 40, 2900).unwrap(),
    ];
    let whole = run(None, Look::Pileups, 1, &intervals);
    assert!(
        whole.iter().any(|line| line.contains("true")),
        "some region is active"
    );
    for look in [Look::Pileups, Look::Reads] {
        for window in [None, Some(1), Some(7), Some(50), Some(333), Some(5000)] {
            for ahead in [1, 2, 5] {
                let windowed = run(window, look, ahead, &intervals);
                let case = format!("{look:?}, window {window:?}, {ahead} out at once");
                assert_eq!(windowed.len(), whole.len(), "{case}");
                for (a, b) in windowed.iter().zip(&whole) {
                    assert_eq!(a, b, "{case}");
                }
            }
        }
    }
}

/// A read a transformer moved past the next one's start: a window cannot walk it as the whole
/// shard does, so a strict walk says so, and only a windowed one checks.
#[test]
fn a_strict_window_refuses_reads_out_of_order() {
    let intervals = [SimpleInterval::new("chr1", 1, 5000).unwrap()];
    let sorted = reads();
    assert_eq!(
        walk(Some(50), true, Look::Pileups, 3, sorted.clone(), &intervals),
        walk(None, false, Look::Pileups, 1, sorted.clone(), &intervals),
    );
    let mut moved = sorted;
    let at = moved.len() / 3;
    moved[at].alignment_start += 30;
    assert_eq!(
        walk(Some(50), true, Look::Pileups, 3, moved.clone(), &intervals),
        Err(WalkerError::Unsorted)
    );
    // The whole walk is the one that answers: here with the refusal of `AssemblyRegion.add`, which
    // the reference raises too.
    assert!(matches!(
        walk(None, true, Look::Pileups, 1, moved, &intervals),
        Err(WalkerError::Region(RegionError::ReadOutOfOrder { .. }))
    ));
}
