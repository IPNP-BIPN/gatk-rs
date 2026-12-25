//! `FindBadGenomicKmersSpark` (GATK 4.6.2.0): the k-mers a reference holds more than three times.
//!
//! # The order is the partitions' and the tables'
//!
//! The file is written from `collect()`, so nothing sorts it. `getReferenceBasesRDD` cuts each
//! contig into records of 10000 bases overlapping by K-1 and `parallelize`s them into
//! `records / 104 + 1` slices. Each slice counts its k-mers in its own hopscotch map, which it
//! iterates into a `HashPartitioner` over the same number of partitions, and each reducer sums what
//! arrives, map by map, in another map, keeps the counts over three, and iterates that. The partitions
//! come back in order. So what decides a k-mer's place is the order of the slices and of the two
//! tables, all of which are reproduced here.
//!
//! # Where the reference never ends
//!
//! Its table loops for ever on an entry a resize has misplaced ([`HopscotchFailed::Endless`]), which
//! a slice of a million k-mers is all but sure to meet: chr20 alone never finishes. The k-mers are
//! then counted again in tables that find the bucket again after a resize, which is GATK's own
//! output with broadinstitute/gatk#9592.
//!
//! # The second pass is another table
//!
//! `--high-copy-fasta` adds every k-mer of that file, repeats and all, through `SVUtils.uniquify`:
//! a hopscotch set sized for both lists, holding the first list then the second, and iterated.

use crate::hopscotch::{Hopscotch, HopscotchEntry, HopscotchFailed};
use crate::in_order::{each_in_order, threads, Spares};
use crate::sv_kmer::{kmer_of, DustFilteredKmerizer, SvKmerLong};

/// What stops the tool once a k-mer exists.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum KmerFailure {
    /// `canonical`'s `validateArg`: an even K runs until its first k-mer.
    EvenSize,
    /// `charAt(0)` on an empty line of the high-copy FASTA.
    EmptyLine,
    Table(HopscotchFailed),
}

impl From<HopscotchFailed> for KmerFailure {
    fn from(failed: HopscotchFailed) -> KmerFailure {
        KmerFailure::Table(failed)
    }
}

/// `canonical(k)`.
fn canonical(kmer: SvKmerLong, k: i32) -> Result<SvKmerLong, KmerFailure> {
    if k & 1 == 0 {
        return Err(KmerFailure::EvenSize);
    }
    Ok(kmer.canonical(k))
}

/// `REF_RECORD_LEN`.
pub const REF_RECORD_LEN: usize = 10000;
/// `REF_RECORDS_PER_PARTITION`: `1024*1024 / REF_RECORD_LEN`.
pub const REF_RECORDS_PER_PARTITION: usize = 1024 * 1024 / REF_RECORD_LEN;
/// `MAX_KMER_FREQ`.
pub const MAX_KMER_FREQ: i32 = 3;

/// `KmerAndCount`, keyed on the k-mer alone, with its hash, which costs more than the lookup.
#[derive(Clone)]
struct KmerAndCount {
    kmer: SvKmerLong,
    hash: i32,
    count: i32,
    /// Where the slice holds it first: its chunk, by the length of one, and the place in it.
    at: u32,
}

/// One slice's counts, by the partition they go to and then in the order of its table. A k-mer is
/// where the slice holds it, in the low [`PLACE_BITS`], under its count, or under none if that is
/// more than fits, which is then the next number.
struct SliceCounts {
    counts: Vec<u32>,
    /// Where each partition's start, and the end.
    starts: Vec<u32>,
}

/// A slice is some 104 chunks of 10000 bases.
const PLACE_BITS: u32 = 21;

impl SliceCounts {
    fn of(table: &Hopscotch<KmerAndCount>, partitions: usize) -> SliceCounts {
        // Where each number goes, and the number.
        let mut sent: Vec<(u32, u32)> = Vec::with_capacity(table.len());
        for entry in table.iter() {
            assert!(
                entry.at < 1 << PLACE_BITS,
                "a slice of more than its chunks"
            );
            // `Partitioner.nonNegativeMod`.
            let target = entry.hash.rem_euclid(partitions as i32) as u32;
            let count = entry.count as u32;
            if 0 < count && count < 1 << (32 - PLACE_BITS) {
                sent.push((target, count << PLACE_BITS | entry.at));
            } else {
                sent.extend([(target, entry.at), (target, count)]);
            }
        }
        let mut starts = vec![0u32; partitions + 1];
        for (target, _) in &sent {
            starts[*target as usize + 1] += 1;
        }
        for partition in 0..partitions {
            starts[partition + 1] += starts[partition];
        }
        let mut counts = vec![0; sent.len()];
        let mut next = starts.clone();
        for (target, number) in sent {
            let next = &mut next[target as usize];
            counts[*next as usize] = number;
            *next += 1;
        }
        SliceCounts { counts, starts }
    }

    /// The counts that go to a partition, of the slice of these chunks.
    fn of_partition<'a>(
        &'a self,
        partition: usize,
        chunks: &'a [&[u8]],
        k: i32,
    ) -> impl Iterator<Item = KmerAndCount> + 'a {
        let range = self.starts[partition] as usize..self.starts[partition + 1] as usize;
        let mut counts = self.counts[range].iter();
        std::iter::from_fn(move || {
            let packed = *counts.next()?;
            let at = packed & ((1 << PLACE_BITS) - 1);
            let count = match packed >> PLACE_BITS {
                0 => *counts.next()? as i32,
                count => count as i32,
            };
            let chunk = chunks[at as usize / REF_RECORD_LEN];
            let start = at as usize % REF_RECORD_LEN;
            let kmer = kmer_of(&chunk[start..start + k as usize], k).canonical(k);
            Some(KmerAndCount {
                kmer,
                hash: kmer.hash_code(),
                count,
                at,
            })
        })
    }
}

impl HopscotchEntry for KmerAndCount {
    fn key_hash(&self) -> i32 {
        self.hash
    }
    fn collides(&self, other: &Self) -> bool {
        self.kmer == other.kmer
    }
}

#[derive(Clone)]
struct Kmer(SvKmerLong);

impl HopscotchEntry for Kmer {
    fn key_hash(&self) -> i32 {
        self.0.hash_code()
    }
    fn collides(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

/// `getReferenceBasesRDD`'s chunks of one contig. A step that does not advance is the reference's
/// unbounded loop; the caller has refused it.
pub fn chunk_contig<'a>(bases: &'a [u8], k: i32, chunks: &mut Vec<&'a [u8]>) {
    let step = REF_RECORD_LEN as i64 - k as i64 + 1;
    let mut start = 0i64;
    while start < bases.len() as i64 {
        let from = start as usize;
        let to = (start as usize + REF_RECORD_LEN).min(bases.len());
        chunks.push(&bases[from..to]);
        start += step;
    }
}

fn bump(table: &mut Hopscotch<KmerAndCount>, counted: KmerAndCount) -> Result<(), HopscotchFailed> {
    match table.find_mut(counted.hash, |entry| entry.kmer == counted.kmer) {
        Some(entry) => entry.count = entry.count.wrapping_add(counted.count),
        None => {
            table.add_absent(counted)?;
        }
    }
    Ok(())
}

/// `collectUbiquitousKmersInReference`.
pub fn collect_ubiquitous_kmers(
    k: i32,
    max_dust: i32,
    max_frequency: i32,
    chunks: &[&[u8]],
) -> Result<Vec<SvKmerLong>, KmerFailure> {
    let count = |new_table: fn() -> Hopscotch<KmerAndCount>| {
        count_kmers(k, max_dust, max_frequency, chunks, new_table)
    };
    const HASH_SIZE: i32 = 2 * REF_RECORDS_PER_PARTITION as i32;
    match count(|| Hopscotch::new(HASH_SIZE)) {
        Err(KmerFailure::Table(HopscotchFailed::Endless)) => {
            count(|| Hopscotch::new(HASH_SIZE).finding_the_bucket_again())
        }
        counted => counted,
    }
}

fn count_kmers(
    k: i32,
    max_dust: i32,
    max_frequency: i32,
    chunks: &[&[u8]],
    new_table: fn() -> Hopscotch<KmerAndCount>,
) -> Result<Vec<SvKmerLong>, KmerFailure> {
    let partitions = chunks.len() / REF_RECORDS_PER_PARTITION + 1;

    let slice_of = |slice: usize| {
        // `ParallelCollectionRDD.slice`'s positions.
        let start = slice * chunks.len() / partitions;
        &chunks[start..(slice + 1) * chunks.len() / partitions]
    };

    let tables = Spares::default();
    let count_slice = |slice: usize, counts: &mut Hopscotch<KmerAndCount>| {
        counts.clear();
        for (chunk_at, chunk) in slice_of(slice).iter().enumerate() {
            let mut kmers = DustFilteredKmerizer::new(chunk, k, max_dust);
            while let Some((kmer, start)) = kmers.next_at() {
                let kmer = canonical(kmer, k)?;
                bump(
                    counts,
                    KmerAndCount {
                        kmer,
                        hash: kmer.hash_code(),
                        count: 1,
                        at: (chunk_at * REF_RECORD_LEN + start) as u32,
                    },
                )?;
            }
        }
        Ok(SliceCounts::of(counts, partitions))
    };
    let mut shuffled = Vec::with_capacity(partitions);
    each_in_order(
        threads(),
        0..partitions,
        |slice| tables.with(new_table, |counts| count_slice(slice, counts)),
        |counted: Result<_, KmerFailure>| {
            shuffled.push(counted?);
            Ok::<_, KmerFailure>(())
        },
    )?;

    let reduce = |partition: usize, counts: &mut Hopscotch<KmerAndCount>| {
        counts.clear();
        for (slice, arrived) in shuffled.iter().enumerate() {
            for entry in arrived.of_partition(partition, slice_of(slice), k) {
                bump(counts, entry)?;
            }
        }
        let kept = counts.iter().filter(|entry| entry.count > max_frequency);
        Ok(kept.map(|entry| entry.kmer).collect::<Vec<_>>())
    };
    let mut kept = Vec::new();
    each_in_order(
        threads(),
        0..partitions,
        |partition| tables.with(new_table, |counts| reduce(partition, counts)),
        |reduced: Result<_, KmerFailure>| {
            kept.extend(reduced?);
            Ok::<_, KmerFailure>(())
        },
    )?;
    Ok(kept)
}

/// `processFasta` over what `readLine` handed back, whose first character decides each line.
pub fn process_fasta(
    lines: &[Vec<u8>],
    k: i32,
    max_dust: i32,
) -> Result<Vec<SvKmerLong>, KmerFailure> {
    let mut kmers = Vec::new();
    let mut sequence = Vec::new();
    let flush = |sequence: &Vec<u8>, kmers: &mut Vec<SvKmerLong>| -> Result<(), KmerFailure> {
        for kmer in DustFilteredKmerizer::new(sequence, k, max_dust) {
            kmers.push(canonical(kmer, k)?);
        }
        Ok(())
    };
    for line in lines {
        match line.first().ok_or(KmerFailure::EmptyLine)? {
            b'>' => {
                if !sequence.is_empty() {
                    flush(&sequence, &mut kmers)?;
                    sequence.clear();
                }
            }
            _ => sequence.extend_from_slice(line),
        }
    }
    if !sequence.is_empty() {
        flush(&sequence, &mut kmers)?;
    }
    Ok(kmers)
}

/// `SVUtils.uniquify`.
pub fn uniquify(
    first: &[SvKmerLong],
    second: &[SvKmerLong],
) -> Result<Vec<SvKmerLong>, HopscotchFailed> {
    let fill = |mut set: Hopscotch<Kmer>| {
        for kmer in first.iter().chain(second) {
            set.add(Kmer(*kmer))?;
        }
        Ok(set.iter().map(|kmer| kmer.0).collect())
    };
    let new_set = || Hopscotch::new((first.len() + second.len()) as i32);
    match fill(new_set()) {
        Err(HopscotchFailed::Endless) => fill(new_set().finding_the_bucket_again()),
        filled => filled,
    }
}

/// `SVFileUtils.writeKmersFile`.
pub fn kmers_file(kmers: &[SvKmerLong], k: i32) -> String {
    let mut text = String::new();
    for kmer in kmers {
        text.push_str(&kmer.to_text(k));
        text.push('\n');
    }
    text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records_overlap_by_k_less_one() {
        let bases = vec![b'A'; 25000];
        let mut chunks = Vec::new();
        chunk_contig(&bases, 51, &mut chunks);
        let lengths: Vec<usize> = chunks.iter().map(|chunk| chunk.len()).collect();
        // Starts 0, 9950, 19900.
        assert_eq!(lengths, [10000, 10000, 5100]);
    }

    #[test]
    fn a_kmer_needs_more_than_the_frequency() {
        let unit = b"ACGTTGCAAGGCTTAACCGATCGAT".to_vec();
        let mut bases = Vec::new();
        for _ in 0..3 {
            bases.extend_from_slice(&unit);
            bases.extend_from_slice(b"NNNN");
        }
        let few = collect_ubiquitous_kmers(21, 100, 3, &[bases.as_slice()]).unwrap();
        assert!(few.is_empty());
        let many = collect_ubiquitous_kmers(21, 100, 2, &[bases.as_slice()]).unwrap();
        assert_eq!(many.len(), 5);
    }

    #[test]
    fn an_empty_line_is_the_reference_throwing() {
        assert_eq!(
            process_fasta(&[b">a".to_vec(), Vec::new()], 5, 3),
            Err(KmerFailure::EmptyLine)
        );
    }
}
