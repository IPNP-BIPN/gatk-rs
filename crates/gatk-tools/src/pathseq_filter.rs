//! `PSFilter` and its transformers (GATK 4.6.2.0): the first step of PathSeq, without its BWA step.
//!
//! # One partition's order is three tables
//!
//! The file order is not a sort. `filterDuplicateSequences` is a `groupByKey`, whose reducer is
//! Spark's `AppendOnlyMap`, walked in slot order, the slot being the murmur3 of the key's
//! `hashCode`, probed quadratically and doubled at seven tenths. `getPairedAndUnpairedLists` then
//! walks the reads: a read whose name is waiting joins the paired list ahead of its mate, and those
//! still waiting come out in `HashMap` order, a table sized by `--filter-reads-per-partition`.
//!
//! # A read is rebuilt twice, and only the second time is what is written
//!
//! `clearReadAlignment` keeps the name, bases, qualities, pairing and read group, turning a
//! reverse-strand read around, and drops every other tag. It runs again after the pairing flags are
//! set, so a read that lost its mate loses the mate flags too.

use std::collections::{HashSet, VecDeque};
use std::hash::BuildHasherDefault;
use std::io::Read;

use gatk_engine::java_hash::{JavaHashCode, JavaHashMap};
use gatk_engine::java_random::JavaRandom;
use gatk_engine::read;
use htsjdk_bam::cigar::{CigarElement, Op};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sequence::complement;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{MetricBean, MetricsFile, Value};

use crate::bwa_aligner::Sequences;
use crate::external_sort::{Placed, Sorted, SortedRead};
use crate::pathseq_kmers::{kmerize, Kmer, KmerError};
use crate::sv_breakpoints::hash_partition;
use crate::sv_kmer::fnv_long_64;

/// `ADAPTER_SEQUENCES`, each `IlluminaAdapterPair`'s five and three prime in the reference's order.
/// The five prime one, which the three pairs share, is here once: a second look at it finds the same.
const ADAPTERS: [&str; 4] = [
    "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
];

/// `PSFilterArgumentCollection`, without the BWA arguments.
#[derive(Debug, Clone)]
pub struct FilterArguments {
    pub aligned_input: bool,
    pub contigs_to_ignore: Vec<String>,
    pub min_identity: i32,
    pub skip_filters: bool,
    pub max_adapter_mismatches: i32,
    pub min_adapter_length: i32,
    pub dust_mask: i32,
    pub dust_window: i32,
    pub dust_t: f64,
    pub read_trim_threshold: i32,
    pub min_read_length: i32,
    pub quality_threshold: i32,
    pub max_ambiguous_bases: i32,
    pub host_kmer_threshold: i32,
    pub filter_duplicates: bool,
    pub reads_per_partition: i32,
    /// How many the reads come in, which every shuffle keeps.
    pub partitions: usize,
}

/// What the tool hands the writer and the logger.
pub struct Filtered {
    /// The reads that stay, in the places they were given.
    pub reads: Sorted<Placed, fn(&Placed, &Placed) -> std::cmp::Ordering>,
    pub counts: Counts,
    pub metrics: FilterMetrics,
}

/// How many reads have their mate beside them, and how many do not.
#[derive(Clone, Copy)]
pub struct Counts {
    pub paired: usize,
    pub unpaired: usize,
}

/// `PSBwaFilter.apply`: the reads on their way to it, and which of them it keeps.
pub type HostFilter<'a> = (
    Sequences,
    &'a dyn Fn(Sequences) -> Result<Vec<bool>, String>,
);

/// `PSFilterMetrics`.
#[derive(Debug, Clone, Default)]
pub struct FilterMetrics {
    pub primary: i64,
    pub after_prealigned_host: i64,
    pub after_quality: i64,
    pub after_host: i64,
    pub after_deduplication: i64,
    pub final_paired: i64,
}

impl MetricBean for FilterMetrics {
    fn class_name(&self) -> &str {
        "org.broadinstitute.hellbender.tools.spark.pathseq.loggers.PSFilterMetrics"
    }

    fn columns(&self) -> &[&'static str] {
        &[
            "PRIMARY_READS",
            "READS_AFTER_PREALIGNED_HOST_FILTER",
            "READS_AFTER_QUALITY_AND_COMPLEXITY_FILTER",
            "READS_AFTER_HOST_FILTER",
            "READS_AFTER_DEDUPLICATION",
            "FINAL_PAIRED_READS",
            "FINAL_UNPAIRED_READS",
            "FINAL_TOTAL_READS",
            "LOW_QUALITY_OR_LOW_COMPLEXITY_READS_FILTERED",
            "HOST_READS_FILTERED",
            "DUPLICATE_READS_FILTERED",
        ]
    }

    fn values(&self) -> Vec<Value> {
        // `computeDerivedMetrics`.
        [
            self.primary,
            self.after_prealigned_host,
            self.after_quality,
            self.after_host,
            self.after_deduplication,
            self.final_paired,
            self.after_deduplication - self.final_paired,
            self.after_deduplication,
            self.after_prealigned_host - self.after_quality,
            self.primary - self.after_prealigned_host + self.after_quality - self.after_host,
            self.after_host - self.after_deduplication,
        ]
        .into_iter()
        .map(Value::Long)
        .collect()
    }
}

/// `PSFilterFileLogger.close`'s file.
pub fn metrics_file(metrics: &FilterMetrics, headers: &[String]) -> String {
    let mut file = MetricsFile::default();
    for line in headers {
        file.add_header(line);
    }
    file.add_metric(metrics);
    file.write()
}

/// `PSKmerCollection`, read: membership is all the filter asks of it.
pub enum KmerLibrary {
    Set {
        kmer_size: usize,
        mask: Kmer,
        values: HashSet<i64, BuildHasherDefault<KmerHasher>>,
    },
    Bloom {
        kmer_size: usize,
        mask: Kmer,
        filter: LongBloomFilter,
    },
}

/// `LongBloomFilter`: PathSeqBuildKmers builds and writes one, the filter reads it.
pub struct LongBloomFilter {
    total_bits: i64,
    num_hashes: i32,
    bucket_array_size: i32,
    buckets: Vec<Vec<u8>>,
}

impl LongBloomFilter {
    /// `new LongBloomFilter(numElements, fpp)`, with nothing added yet.
    pub fn new(elements: i64, fpp: f64) -> Result<LongBloomFilter, KmerError> {
        // Primes just above the powers of two.
        const LEGAL_BIT_SIZES: [i64; 28] = [
            10007,
            16411,
            32771,
            65537,
            131101,
            262147,
            524309,
            1048583,
            2097169,
            4194319,
            8388617,
            16777259,
            33554467,
            67108879,
            134217757,
            268435459,
            536870923,
            1073741827,
            2147483659,
            4294967311,
            8589934609,
            17179869209,
            34359738337,
            68719476767,
            137438953481,
            274877906951,
            549755813881,
            1099511627791,
        ];
        if elements <= 0 {
            return Err(KmerError::EmptySet);
        }
        if !(fpp > 0.0 && fpp < 1.0) {
            return Err(KmerError::FalsePositiveProbability);
        }
        let ln_2 = std::f64::consts::LN_2;
        let optimal_bits = (-(elements as f64) * fpp.ln() / (ln_2 * ln_2)).ceil() as i64;
        let total_bits = LEGAL_BIT_SIZES
            .into_iter()
            .find(|size| *size > optimal_bits)
            .expect("k-mers that fit in memory need no more than a terabit");
        let bucket_array_size = *gatk_engine::hopscotch::LEGAL_SIZES.last().expect("a size");
        let bytes = (total_bits + 7) / 8;
        let whole = bytes / i64::from(bucket_array_size);
        let mut buckets = vec![vec![0; bucket_array_size as usize]; whole as usize];
        buckets.push(vec![0; (bytes % i64::from(bucket_array_size)) as usize]);
        Ok(LongBloomFilter {
            total_bits,
            num_hashes: ((-fpp.ln() / ln_2).ceil() as i32).max(1),
            bucket_array_size,
            buckets,
        })
    }

    /// Each bit of a key: its array of buckets, its byte in that array, and its mask in the byte.
    fn bits(&self, key: i64) -> impl Iterator<Item = (usize, usize, u8)> {
        const HASH_SEED_2: i64 = 0x6cebe6dca7f118a6;
        let hash1 = fnv_long_64(FNV64_DEFAULT_SEED, key);
        let hash2 = fnv_long_64(HASH_SEED_2, key);
        let (total_bits, array_size) = (self.total_bits, i64::from(self.bucket_array_size));
        (0..i64::from(self.num_hashes)).map(move |i| {
            let bit = hash1
                .wrapping_add(i.wrapping_mul(hash2))
                .rem_euclid(total_bits);
            let byte = bit >> 3;
            (
                (byte / array_size) as usize,
                (byte % array_size) as usize,
                1u8 << (bit & 7),
            )
        })
    }

    pub fn add(&mut self, key: i64) {
        for (array, byte, mask) in self.bits(key) {
            self.buckets[array][byte] |= mask;
        }
    }

    pub fn contains(&self, key: i64) -> bool {
        self.bits(key)
            .all(|(array, byte, mask)| self.buckets[array][byte] & mask != 0)
    }

    /// `getTheoreticalFPP(numElements)`.
    pub fn theoretical_fpp(&self, elements: i64) -> f64 {
        let hashes = f64::from(self.num_hashes);
        let unset = 1.0 - 1.0 / self.total_bits as f64;
        let added = i64::from(self.num_hashes).wrapping_mul(elements) as f64;
        (1.0 - unset.powf(added)).powf(hashes)
    }

    /// The whole file `PSKmerUtils.writeKmerBloomFilter` writes for a filter of `elements` k-mers,
    /// which [`read_kmer_library`] reads: a `PSKmerBloomFilter`, this filter inside it, and its
    /// theoretical false positive probability last.
    pub fn kmer_file(&self, kmer_size: i32, kmer_mask: i64, elements: i64) -> Vec<u8> {
        let mut output = gatk_engine::kryo::Output::new();
        output.write_object(true, |output| {
            output.write_int(kmer_size);
            output.write_long(kmer_mask);
            output.write_object(true, |output| {
                output.write_long(self.total_bits);
                output.write_long((self.total_bits + 7) / 8);
                output.write_int(self.buckets.len() as i32);
                output.write_int(self.bucket_array_size);
                output.write_int(self.buckets.last().map_or(0, Vec::len) as i32);
                output.write_int(self.num_hashes);
                for array in &self.buckets {
                    output.write_bytes(array);
                }
            });
            output.write_long(self.theoretical_fpp(elements).to_bits() as i64);
        });
        output.bytes().to_vec()
    }
}

/// `SVUtils.FNV64_DEFAULT_SEED`.
const FNV64_DEFAULT_SEED: i64 = 14695981039346656037u64 as i64;

/// A k-mer's place in the set: every read of the input is looked up once a base.
#[derive(Default)]
pub struct KmerHasher(u64);

impl std::hash::Hasher for KmerHasher {
    fn write(&mut self, _: &[u8]) {
        unreachable!("a k-mer is hashed as the long it is")
    }

    fn write_i64(&mut self, kmer: i64) {
        let spread = (kmer as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = spread ^ (spread >> 32);
    }

    fn finish(&self) -> u64 {
        self.0
    }
}

/// Kryo's fixed-width reads and its reference marker, over a k-mer file.
struct Input<R>(R);

impl<R: Read> Input<R> {
    fn bytes<const N: usize>(&mut self) -> Result<[u8; N], String> {
        let mut bytes = [0; N];
        match self.0.read_exact(&mut bytes) {
            Ok(()) => Ok(bytes),
            Err(_) => Err("Buffer underflow.".to_string()),
        }
    }

    fn take(&mut self, count: usize) -> Result<Vec<u8>, String> {
        let mut taken = Vec::new();
        match self.0.by_ref().take(count as u64).read_to_end(&mut taken) {
            Ok(read) if read == count => Ok(taken),
            _ => Err("Buffer underflow.".to_string()),
        }
    }

    fn int(&mut self) -> Result<i32, String> {
        self.bytes().map(i32::from_be_bytes)
    }

    fn long(&mut self) -> Result<i64, String> {
        self.bytes().map(i64::from_be_bytes)
    }

    fn marker(&mut self) -> Result<(), String> {
        self.bytes::<1>().map(|_| ())
    }
}

/// `PSKmerUtils.readKmerFilter`: the extension chooses the class. `size` is the file's.
pub fn read_kmer_library(path: &str, file: impl Read, size: u64) -> Result<KmerLibrary, String> {
    let mut input = Input(file);
    if path.ends_with(".hss") {
        input.marker()?;
        let kmer_size = input.int()? as usize;
        let mask = Kmer(input.long()? as u64);
        input.marker()?;
        // The file is eight bytes a k-mer and little else: a table grown to them is held twice.
        let mut values = HashSet::with_capacity_and_hasher(size as usize / 8, Default::default());
        for _ in 0..input.int()? {
            let _capacity = input.int()?;
            for _ in 0..input.int()? {
                values.insert(input.long()?);
            }
        }
        return Ok(KmerLibrary::Set {
            kmer_size,
            mask,
            values,
        });
    }
    input.marker()?;
    let kmer_size = input.int()? as usize;
    let mask = Kmer(input.long()? as u64);
    input.marker()?;
    let total_bits = input.long()?;
    let _total_buckets = input.long()?;
    let num_bucket_arrays = input.int()?;
    let bucket_array_size = input.int()?;
    let final_bucket_array_size = input.int()?;
    let num_hashes = input.int()?;
    let mut buckets = Vec::new();
    for i in 0..num_bucket_arrays {
        let size = if i + 1 == num_bucket_arrays {
            final_bucket_array_size
        } else {
            bucket_array_size
        };
        buckets.push(input.take(size as usize)?);
    }
    Ok(KmerLibrary::Bloom {
        kmer_size,
        mask,
        filter: LongBloomFilter {
            total_bits,
            num_hashes,
            bucket_array_size,
            buckets,
        },
    })
}

impl KmerLibrary {
    fn kmer_size(&self) -> usize {
        match self {
            KmerLibrary::Set { kmer_size, .. } | KmerLibrary::Bloom { kmer_size, .. } => *kmer_size,
        }
    }

    fn contains(&self, kmer: Kmer) -> bool {
        let size = self.kmer_size();
        // `canonicalizeAndMask`. A file holds an odd size, which is the only one `canonical` takes.
        let canonical = |mask: Kmer| kmer.canonical(size).map(|kmer| kmer.mask(mask).0 as i64);
        match self {
            KmerLibrary::Set { mask, values, .. } => {
                canonical(*mask).is_ok_and(|key| values.contains(&key))
            }
            KmerLibrary::Bloom { mask, filter, .. } => {
                canonical(*mask).is_ok_and(|key| filter.contains(key))
            }
        }
    }
}

/// `PSUtils.getMatchesLessDeletions`.
pub fn matches_less_deletions_of(elements: &[CigarElement], nm: i32) -> i32 {
    let (mut aligned, mut deletions, mut insertions) = (0i32, 0i32, 0i32);
    for element in elements {
        match element.op {
            Op::M | Op::Eq | Op::X => aligned += element.length as i32,
            Op::D => deletions += element.length as i32,
            Op::I => insertions += element.length as i32,
            _ => {}
        }
    }
    let substitutions = nm - deletions - insertions;
    let matches = aligned - substitutions;
    if substitutions < 0 || matches < 0 {
        return 0;
    }
    matches - deletions
}

/// `HostAlignmentReadFilter.test`.
/// `HostAlignmentReadFilter.test`, over a line of BWA's.
pub fn host_alignment_keeps(line: &BamRecord, min_identity: i32) -> bool {
    match line.tags.get(Tag::new(b"NM")) {
        Some(TagValue::Int(nm)) => {
            matches_less_deletions_of(&line.cigar.elements, *nm as i32) < min_identity
        }
        _ => true,
    }
}

fn survives_host_alignment(
    record: &BamRecord,
    contigs: &[String],
    ignored: &[String],
    min_identity: i32,
) -> bool {
    if read::is_unmapped(record) {
        return true;
    }
    let contig = usize::try_from(record.reference_index)
        .ok()
        .and_then(|index| contigs.get(index));
    if contig.is_some_and(|contig| ignored.contains(contig)) {
        return true;
    }
    match record.tags.find(Tag::new(b"NM")).as_deref() {
        Some(TagValue::Int(nm)) => {
            matches_less_deletions_of(&record.cigar.elements, *nm as i32) < min_identity
        }
        _ => true,
    }
}

/// `SequenceUtil.reverseComplement`, in place over a copy.
fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().map(|base| complement(*base)).collect()
}

/// The flags `clearReadAlignment` leaves a read of these.
fn cleared_flags(flags: u16) -> u16 {
    match (flags & 0x1 != 0, flags & 0x40 != 0, flags & 0x80 != 0) {
        (false, ..) => 0x4,
        (true, true, _) => 0x4d,
        (true, false, true) => 0x8d,
        (true, false, false) => 0xd,
    }
}

/// `clearReadAlignment`.
fn cleared(record: BamRecord) -> BamRecord {
    // A reverse read stays as it is: the reference reverses `getBases()`, which is a copy.
    let mut out = BamRecord {
        flags: cleared_flags(record.flags),
        ..BamRecord::default()
    };
    let group = Tag::new(b"RG");
    if let Some(value) = record.tags.find(group) {
        out.tags.insert(group, value.into_owned());
    }
    out.read_name = record.read_name;
    out.read_bases = record.read_bases;
    read::set_base_qualities(&mut out, record.base_qualities);
    out
}

/// `StripMateNumberTransformer`: `String.trim`, a mate suffix, and `trim` again.
fn strip_mate_number(record: &mut BamRecord) {
    let is_trimmed = |c: char| c <= ' ';
    let name = record.read_name.trim_matches(is_trimmed);
    if name.ends_with("/1") || name.ends_with("/2") {
        let stripped = name[..name.len() - 2].trim_matches(is_trimmed).to_string();
        record.read_name = stripped;
    }
}

/// `ReadClipper` with `HARDCLIP_BASES`, over a read with no alignment: `stop` is inclusive, and past
/// the end it means the end. An `emptyRead` is the same flags and the read group.
fn hard_clip(record: &mut BamRecord, start: usize, stop: usize) {
    let length = record.read_bases.len();
    if start >= length {
        return;
    }
    let stop = stop.min(length - 1);
    let keep = |values: &mut Vec<u8>| {
        if values.len() == length {
            if start == 0 {
                values.drain(..=stop);
            } else {
                values.truncate(start);
            }
        }
    };
    keep(&mut record.read_bases);
    keep(&mut record.base_qualities);
}

/// The letters of [`ADAPTERS`] but `N`, which any base matches.
const LETTERS: [u8; 4] = *b"ACGT";

/// `AdapterTrimTransformer`: cut where a read has the fewest mismatches with an adapter, at the
/// lowest such place, if they are `max_mismatches` at most over `min_clip_length` bases or more.
fn trim_adapters(record: &mut BamRecord, max_mismatches: i32, min_clip_length: i32) {
    let bases = &record.read_bases;
    let length = bases.len();
    if (length as i32) < min_clip_length || max_mismatches < 0 {
        return;
    }
    let starts = length + 1 - min_clip_length.max(1) as usize;
    // A bit for each base that is not the letter.
    let mut differs = vec![[0u64; 4]; length / 64 + 2];
    for (words, bases) in differs.iter_mut().zip(bases.chunks(64)) {
        for (word, letter) in words.iter_mut().zip(LETTERS) {
            for (at, base) in bases.iter().enumerate() {
                *word |= u64::from(*base != letter) << at;
            }
        }
    }
    let mut best = (max_mismatches.min(length as i32) as usize, length);
    // A bit for each of 64 places that has more than 0, 1, .. mismatches so far.
    let mut more_than = vec![0u64; best.0 + 1];
    for adapter in ADAPTERS {
        for first in (0..starts).step_by(64) {
            let within = u64::MAX >> (64 - (starts - first).min(64));
            let more_than = &mut more_than[..=best.0];
            more_than.fill(0);
            for (at, wanted) in (first..length).zip(adapter.bytes()) {
                let Some(letter) = LETTERS.iter().position(|letter| *letter == wanted) else {
                    continue;
                };
                let (low, high) = (differs[at / 64][letter], differs[at / 64 + 1][letter]);
                let mut mismatch = low >> (at % 64) | high << 1 << (63 - at % 64);
                for more in &mut *more_than {
                    (mismatch, *more) = (mismatch & *more, mismatch | *more);
                }
                if more_than[best.0] & within == within {
                    break;
                }
            }
            let found = more_than.iter().map(|more| !more & within);
            if let Some((mismatches, found)) = found.enumerate().find(|(_, found)| *found != 0) {
                best = best.min((mismatches, first + found.trailing_zeros() as usize));
            }
        }
    }
    hard_clip(record, best.1, length);
}

/// `of` each byte that is one of `letters`, in either case, and `other` of any other.
const fn by_letter<const N: usize>(letters: [u8; N], of: [u64; N], other: u64) -> [u64; 256] {
    let mut table = [other; 256];
    let mut at = 0;
    while at < N {
        table[letters[at] as usize] = of[at];
        table[(letters[at] | 0x20) as usize] = of[at];
        at += 1;
    }
    table
}

/// Whether a base is A, T or N, and, 32 bits up, whether it is G, C or N: their sums count both.
const COUNTED: [u64; 256] = by_letter(*b"ATGCN", [1, 1, 1 << 32, 1 << 32, 1 << 32 | 1], 0);

/// The codes of the bases `DUSTReadTransformer` tells apart, and what stands for any other.
const CODES: [u64; 256] = by_letter(*b"ATCG", [0, 1, 2, 3], NO_CODE as u64);
const NO_CODE: u8 = 4;

/// `SimpleRepeatMaskTransformer`.
fn mask_simple_repeats(record: &mut BamRecord, thresh_at: i32, thresh_gc: i32, window: usize) {
    let bases = record.read_bases.iter();
    let counted: Vec<u64> = bases.map(|base| COUNTED[usize::from(*base)]).collect();
    let over = |counts: u64| counts as i32 >= thresh_at || (counts >> 32) as i32 >= thresh_gc;
    let window = window.min(counted.len());
    let mut counts: u64 = counted[..window].iter().sum();
    let (mut mask_start, mut mask_end) = (0, if over(counts) { window } else { 0 });
    for (start, (leaving, entering)) in (1..).zip(counted.iter().zip(&counted[window..])) {
        counts = counts + entering - leaving;
        if over(counts) {
            if start + window == mask_end + 1 {
                mask_end += 1;
            } else {
                mask(record, mask_start, mask_end);
                (mask_start, mask_end) = (start, start + window);
            }
        }
    }
    mask(record, mask_start, mask_end);
}

/// `WRITE_NS_Q0S` over `start .. end`.
fn mask(record: &mut BamRecord, start: usize, end: usize) {
    for at in start..end.min(record.read_bases.len()) {
        record.read_bases[at] = b'N';
    }
    for at in start..end.min(record.base_qualities.len()) {
        record.base_qualities[at] = 0;
    }
}

#[derive(Clone, Copy)]
struct Perfect {
    start: i32,
    finish: i32,
    score: f64,
}

fn save_masked_regions(
    perfect: &mut VecDeque<Perfect>,
    intervals: &mut Vec<(i32, i32)>,
    wstart: i32,
) {
    let Some(last) = perfect.back().copied() else {
        return;
    };
    if last.start >= wstart {
        return;
    }
    match intervals.last_mut() {
        Some(previous) if last.start < previous.1 + 1 => {
            previous.1 = previous.1.max(last.finish);
        }
        _ => intervals.push((last.start, last.finish)),
    }
    while perfect.back().is_some_and(|p| p.start < wstart) {
        perfect.pop_back();
    }
}

/// `DUSTReadTransformer.runDUST`, the sDUST pseudocode as the reference wrote it. `None` is the
/// `NoSuchElementException` a window of two or less pops from an empty list.
fn run_dust(bases: &[u8], window: i32, tscore: f64) -> Option<Vec<(i32, i32)>> {
    let codes = bases.iter().map(|base| CODES[usize::from(*base)] as u8);
    let mut q: Vec<u8> = codes.collect();
    if q.contains(&NO_CODE) {
        let mut rng = JavaRandom::new(0);
        for code in q.iter_mut().filter(|code| **code == NO_CODE) {
            *code = rng.next_int_bound(4) as u8;
        }
    }
    let all: Vec<u8> = q
        .windows(3)
        .map(|q| q[0] | (q[1] << 2) | (q[2] << 4))
        .collect();
    let mut intervals = Vec::new();
    let mut perfect: VecDeque<Perfect> = VecDeque::new();
    let mut count_suffix = [0i16; 64];
    let mut count_window = [0i16; 64];
    let (mut score_suffix, mut score_window) = (0i32, 0i32);
    // The window's triplets are the ones from `first` to the last read.
    let mut first = 0;
    let mut l = 0i32;
    let length = q.len() as i32;

    for (at, &t) in all.iter().enumerate() {
        let t = usize::from(t);
        let wstart = (at as i32 + 2 - window + 1).max(0);
        save_masked_regions(&mut perfect, &mut intervals, wstart);
        if (at - first) as i32 >= window - 2 {
            let s = usize::from(*all[first..at].first()?);
            first += 1;
            count_window[s] -= 1;
            score_window -= count_window[s] as i32;
            if l > (at - first) as i32 {
                l -= 1;
                count_suffix[s] -= 1;
                score_suffix -= count_suffix[s] as i32;
            }
        }
        let triplets = &all[first..=at];
        l += 1;
        score_window += count_window[t] as i32;
        count_window[t] += 1;
        score_suffix += count_suffix[t] as i32;
        count_suffix[t] += 1;
        if count_suffix[t] as f64 * 10.0 > 2.0 * tscore {
            loop {
                let s = usize::from(triplets[triplets.len() - l as usize]);
                count_suffix[s] -= 1;
                score_suffix -= count_suffix[s] as i32;
                l -= 1;
                if s == t {
                    break;
                }
            }
        }
        if (score_window * 10) as f64 > l as f64 * tscore {
            let mut c = count_suffix;
            let mut r = score_suffix;
            // A `ListIterator`: the cursor is the index the next `next()` answers.
            let mut cursor = 0usize;
            let advance = |cursor: &mut usize, perfect: &VecDeque<Perfect>| {
                let next = perfect.get(*cursor).copied();
                if next.is_some() {
                    *cursor += 1;
                }
                next
            };
            let mut perf = advance(&mut cursor, &perfect);
            let mut max_score = 0.0f64;
            // No part of the window scores more than all of it, so one of more triplets than this
            // is under the threshold. The one more is for the rounding.
            let most = match tscore > 0.0 {
                true => ((score_window as f64 * 10.0 / tscore) as i32).saturating_add(1),
                false => i32::MAX,
            };
            let last = (triplets.len() as i32 - 1).saturating_sub(most).max(0);
            let rest = triplets.len() - l as usize;
            let searched = triplets.get(last as usize..rest).unwrap_or_default();
            for (i, &t) in (last..rest as i32).zip(searched).rev() {
                let t = usize::from(t & 63);
                r += c[t] as i32;
                c[t] += 1;
                let new_score = r as f64 / (triplets.len() as i32 - i - 1) as f64;
                if new_score * 10.0 > tscore {
                    while let Some(current) = perf {
                        if current.start < i + wstart {
                            break;
                        }
                        max_score = max_score.max(current.score);
                        perf = advance(&mut cursor, &perfect);
                    }
                    if new_score >= max_score {
                        max_score = new_score;
                        cursor = cursor.saturating_sub(1);
                        perfect.insert(
                            cursor,
                            Perfect {
                                start: i + wstart,
                                finish: triplets.len() as i32 + 1 + wstart,
                                score: new_score,
                            },
                        );
                        cursor += 1;
                        if cursor < perfect.len() {
                            cursor += 1;
                        }
                    }
                }
            }
        }
    }
    let mut wstart = (length - window + 1).max(0);
    while !perfect.is_empty() {
        save_masked_regions(&mut perfect, &mut intervals, wstart);
        wstart += 1;
    }
    Some(intervals)
}

/// `DUSTReadTransformer.apply`.
fn dust(record: &mut BamRecord, mask_quality: i32, window: i32, tscore: f64) -> Result<(), String> {
    let intervals = run_dust(&record.read_bases, window, tscore)
        .ok_or_else(|| "java.util.NoSuchElementException".to_string())?;
    let with_qualities = record.base_qualities.len() == record.read_bases.len();
    for (start, end) in intervals {
        for at in start..=end {
            record.read_bases[at as usize] = b'N';
            if with_qualities {
                record.base_qualities[at as usize] = mask_quality as u8;
            }
        }
    }
    // `SAMRecordToGATKReadAdapter.setBaseQualities`, over what the read came with too.
    let refused = |quality: &&u8| with_qualities && (**quality as i8) < 0;
    match record.base_qualities.iter().find(refused) {
        Some(quality) => Err(format!(
            "java.lang.IllegalArgumentException: Base quality score {} is invalid",
            *quality as i8
        )),
        None => Ok(()),
    }
}

/// `BaseQualityClipReadTransformer`.
fn clip_low_quality(record: &mut BamRecord, threshold: i32) {
    fn point<'a>(
        threshold: i32,
        qualities: impl Iterator<Item = (usize, &'a u8)>,
    ) -> Option<usize> {
        let (mut sum, mut last_max, mut clip) = (0i32, 0i32, None);
        for (at, quality) in qualities {
            sum += threshold - *quality as i8 as i32;
            if sum >= last_max {
                last_max = sum;
                clip = Some(at);
            }
        }
        clip
    }
    if let Some(right) = point(threshold, record.base_qualities.iter().enumerate().rev()) {
        let length = record.read_bases.len();
        hard_clip(record, right, length);
    }
    if let Some(left) = point(threshold, record.base_qualities.iter().enumerate()) {
        hard_clip(record, 0, left);
    }
}

/// `SVUtils.fnvByteArray64(byte[])`, whose seed the reference notes is the wrong constant.
fn fnv_byte_array_64(bytes: &[u8]) -> i64 {
    let mut start = 1099511628211i64;
    for chunk in bytes.chunks(8) {
        let mut value = 0i64;
        for byte in chunk {
            value = (value << 8) | *byte as i8 as i64;
        }
        start = fnv_long_64(start, value);
    }
    start
}

/// `Hashing.murmur3_32().hashInt`, which is what `AppendOnlyMap.rehash` calls.
pub(crate) fn murmur3_32_int(input: i32) -> i32 {
    let mut k = (input as u32).wrapping_mul(0xcc9e2d51);
    k = k.rotate_left(15).wrapping_mul(0x1b873593);
    let mut h = k;
    h = h.rotate_left(13).wrapping_mul(5).wrapping_add(0xe6546b64);
    h ^= 4;
    h ^= h >> 16;
    h = h.wrapping_mul(0x85ebca6b);
    h ^= h >> 13;
    h = h.wrapping_mul(0xc2b2ae35);
    h ^= h >> 16;
    h as i32
}

/// `Long.hashCode`.
fn long_hash_code(value: i64) -> i32 {
    (value ^ ((value as u64) >> 32) as i64) as i32
}

/// `AppendOnlyMap` keyed on a `Long`, holding the first value and whatever `first` keeps, walked in
/// slot order as `ExternalAppendOnlyMap.iterator` walks it when nothing has spilled.
fn group_by_key<T>(pairs: Vec<(i64, T)>) -> Vec<Vec<T>> {
    let slot_hash = |key: i64| murmur3_32_int(long_hash_code(key)) as u32 as usize;
    let mut capacity = 64usize;
    let mut slots: Vec<Option<usize>> = vec![None; capacity];
    let mut keys: Vec<i64> = Vec::new();
    let mut groups: Vec<Vec<T>> = Vec::new();
    for (key, value) in pairs {
        let mask = capacity - 1;
        let mut position = slot_hash(key) & mask;
        let mut delta = 1;
        loop {
            match slots[position] {
                None => {
                    slots[position] = Some(groups.len());
                    keys.push(key);
                    groups.push(vec![value]);
                    if groups.len() > (0.7 * capacity as f64) as usize {
                        let doubled = capacity * 2;
                        let mut grown = vec![None; doubled];
                        for slot in slots.iter().flatten() {
                            let mut at = slot_hash(keys[*slot]) & (doubled - 1);
                            let mut step = 1;
                            while grown[at].is_some() {
                                at = (at + step) & (doubled - 1);
                                step += 1;
                            }
                            grown[at] = Some(*slot);
                        }
                        slots = grown;
                        capacity = doubled;
                    }
                    break;
                }
                Some(group) if keys[group] == key => {
                    groups[group].push(value);
                    break;
                }
                Some(_) => {
                    position = (position + delta) & mask;
                    delta += 1;
                }
            }
        }
    }
    let order: Vec<usize> = slots.into_iter().flatten().collect();
    let mut taken: Vec<Option<Vec<T>>> = groups.into_iter().map(Some).collect();
    order
        .into_iter()
        .map(|group| taken[group].take().expect("each group once"))
        .collect()
}

/// `getPairedAndUnpairedLists`: a name seen twice joins the paired list, ahead of the read waiting.
/// The reads are by their places in `names`.
fn paired_and_unpaired(reads: &[u32], names: &[String], guess: i32) -> (Vec<u32>, Vec<u32>) {
    let mut paired = Vec::new();
    let mut waiting: JavaHashMap<&str, u32> = JavaHashMap::with_capacity(guess as usize);
    for &read in reads {
        let name = names[read as usize].as_str();
        match waiting.remove(&name) {
            Some(mate) => paired.extend([read, mate]),
            None => {
                waiting.insert(name, read);
            }
        }
    }
    let unpaired = waiting.iter().map(|(_, read)| *read).collect();
    (paired, unpaired)
}

/// `partitionBy(new HashPartitioner(partitions))`: each partition's reads, in the order they were in.
fn shuffled(reads: &[u32], partitions: usize, hash: impl Fn(usize) -> i32) -> Vec<Vec<u32>> {
    let mut shuffled = vec![Vec::new(); partitions];
    for &read in reads {
        shuffled[hash_partition(hash(read as usize), partitions)].push(read);
    }
    shuffled
}

/// `repartitionReadsByName`, and [`paired_and_unpaired`] over each partition.
fn paired_by_partition<'a>(
    reads: &[u32],
    names: &'a [String],
    guess: i32,
    partitions: usize,
) -> impl Iterator<Item = (Vec<u32>, Vec<u32>)> + 'a {
    shuffled(reads, partitions, |read| names[read].java_hash_code())
        .into_iter()
        .map(move |reads| paired_and_unpaired(&reads, names, guess))
}

/// `setPairFlags`.
fn set_pair_flags(
    reads: &[u32],
    names: &[String],
    flags: &mut [u16],
    guess: i32,
    partitions: usize,
) -> Vec<u32> {
    let mut all = Vec::with_capacity(reads.len());
    for (paired, unpaired) in paired_by_partition(reads, names, guess, partitions) {
        for &read in &unpaired {
            // `setIsPaired(false)`: the proper-pair flag goes with it, the mate flags stay.
            flags[read as usize] &= !(0x1 | 0x2);
        }
        all.extend(paired);
        all.extend(unpaired);
    }
    all
}

/// What `filterDuplicateSequences` groups a read by.
fn sequence_key(bases: &[u8]) -> i64 {
    fnv_byte_array_64(bases).min(fnv_byte_array_64(&reverse_complement(bases)))
}

/// `filterDuplicateSequences`: the first unpaired read of a sequence, else its first read.
fn filter_duplicate_sequences(
    reads: &[u32],
    keys: &[i64],
    flags: &[u16],
    partitions: usize,
) -> Vec<u32> {
    shuffled(reads, partitions, |read| long_hash_code(keys[read]))
        .into_iter()
        .flat_map(|reads| {
            let pairs = reads.iter().map(|&read| (keys[read as usize], read));
            group_by_key(pairs.collect())
        })
        .map(|group| {
            let unpaired = |read: &&u32| flags[**read as usize] & 0x1 == 0;
            *group.iter().find(unpaired).unwrap_or(&group[0])
        })
        .collect()
}

/// The transformers and the read filters between the two host filters: whether the read goes on.
fn passes_quality(record: &mut BamRecord, arguments: &FilterArguments) -> Result<bool, String> {
    trim_adapters(
        record,
        arguments.max_adapter_mismatches,
        arguments.min_adapter_length,
    );
    mask_simple_repeats(record, 29, 29, 30);
    mask_simple_repeats(record, 87, 89, 100);
    dust(
        record,
        arguments.dust_mask,
        arguments.dust_window,
        arguments.dust_t,
    )?;
    clip_low_quality(record, arguments.read_trim_threshold);
    if (record.read_bases.len() as i32) < arguments.min_read_length {
        return Ok(false);
    }
    // `BaseQualityReadTransformer`.
    if record.base_qualities.len() == record.read_bases.len() {
        for at in 0..record.read_bases.len() {
            if (record.base_qualities[at] as i8 as i32) < arguments.quality_threshold {
                record.read_bases[at] = b'N';
            }
        }
    }
    let ambiguous = gatk_readfilter::Parameterized::AmbiguousBase {
        max_fraction: 0.05,
        max_bases: Some(arguments.max_ambiguous_bases),
    };
    Ok(ambiguous.decide(record).unwrap_or(false))
}

/// `ContainsKmerReadFilter`: whether `threshold` of the read's k-mers are the host's.
fn is_host(library: &KmerLibrary, bases: &[u8], threshold: i32) -> bool {
    let mut found = 0;
    kmerize(bases, library.kmer_size(), 1).any(|kmer| {
        found += i32::from(library.contains(kmer));
        found >= threshold && found > 0
    })
}

/// `PSFilter.doFilter`, with `load` opening the k-mer file on the first read that needs it, as the
/// task's filter does. `ambiguous` and the rest stay arguments for the caller's read filters.
///
/// The reads that are not the host's wait in `directory` past what a sort holds in memory: the
/// steps that need them together look at their names, their flags and a number for their bases.
/// `place` is where the caller wants each, of so many, by its place in all (the paired ones, mates
/// together, then the others), its partition and its place among the partition's paired reads or
/// others.
pub fn do_filter<P: Fn(usize, usize, usize) -> (u32, u32)>(
    reads: impl Iterator<Item = BamRecord>,
    contigs: &[String],
    arguments: &FilterArguments,
    load_kmers: Option<&dyn Fn() -> Result<KmerLibrary, String>>,
    mut host_filter: Option<HostFilter<'_>>,
    directory: &std::path::Path,
    place: impl FnOnce(Counts) -> P,
) -> Result<Filtered, String> {
    let failed = |error: std::io::Error| error.to_string();
    let mut metrics = FilterMetrics::default();
    let mut library: Option<Result<KmerLibrary, String>> = None;
    let mut kept = Placed::sorter(directory);
    let (mut names, mut flags, mut keys) = (Vec::new(), Vec::new(), Vec::new());
    for record in reads {
        if read::is_secondary_alignment(&record) || read::is_supplementary_alignment(&record) {
            continue;
        }
        metrics.primary += 1;
        if arguments.aligned_input
            && !survives_host_alignment(
                &record,
                contigs,
                &arguments.contigs_to_ignore,
                arguments.min_identity,
            )
        {
            continue;
        }
        metrics.after_prealigned_host += 1;
        let mut record = cleared(record);
        strip_mate_number(&mut record);
        if !arguments.skip_filters && !passes_quality(&mut record, arguments)? {
            continue;
        }
        metrics.after_quality += 1;
        if let Some(load) = load_kmers {
            match library.get_or_insert_with(load) {
                Ok(library) => {
                    if is_host(library, &record.read_bases, arguments.host_kmer_threshold) {
                        continue;
                    }
                }
                // Refused below: a read the filters above refuse comes first.
                Err(_) => continue,
            }
        }
        if let Some((sequences, _)) = &mut host_filter {
            sequences.push(&record.read_bases).map_err(failed)?;
        }
        if arguments.filter_duplicates {
            keys.push(sequence_key(&record.read_bases));
        }
        flags.push(record.flags);
        names.push(record.read_name.clone());
        let (place, read) = ((0, 0), Some(SortedRead::new(record)));
        kept.push(Placed { place, read }).map_err(failed)?;
    }
    if let Some(library) = library {
        library?;
    }
    let mut reads: Vec<u32> = (0..names.len() as u32).collect();
    if let Some((sequences, run)) = host_filter {
        let keeps = run(sequences)?;
        reads.retain(|read| keeps[*read as usize]);
    }
    metrics.after_host = reads.len() as i64;

    let (guess, partitions) = (arguments.reads_per_partition, arguments.partitions);
    if arguments.filter_duplicates {
        reads = set_pair_flags(&reads, &names, &mut flags, guess, partitions);
        reads = filter_duplicate_sequences(&reads, &keys, &flags, partitions);
    }
    metrics.after_deduplication = reads.len() as i64;

    let reads = set_pair_flags(&reads, &names, &mut flags, guess, partitions);
    let (paired, unpaired): (Vec<_>, Vec<_>) =
        paired_by_partition(&reads, &names, guess, partitions).unzip();
    drop(names);
    let counts = Counts {
        paired: paired.iter().map(Vec::len).sum(),
        unpaired: unpaired.iter().map(Vec::len).sum(),
    };
    metrics.final_paired = counts.paired as i64;
    let place = place(counts);
    let mut places = vec![None; flags.len()];
    let lists = paired.iter().enumerate().chain(unpaired.iter().enumerate());
    let in_partitions =
        lists.flat_map(|(partition, reads)| reads.iter().enumerate().map(move |r| (partition, r)));
    for (at, (partition, (item, &read))) in in_partitions.enumerate() {
        places[read as usize] = Some(place(at, partition, item));
    }
    let mut placed = Placed::sorter(directory);
    let kept = kept.finish().map_err(failed)?;
    for ((kept, place), flags) in kept.zip(places).zip(flags) {
        let (mut kept, Some(place)) = (kept.map_err(failed)?, place) else {
            continue;
        };
        kept.place = place;
        if let Some(read) = &mut kept.read {
            read.set_flags(cleared_flags(flags));
        }
        placed.push(kept).map_err(failed)?;
    }
    Ok(Filtered {
        reads: placed.finish().map_err(failed)?,
        counts,
        metrics,
    })
}

/// Scala's `MurmurHash3.bytesHash`.
fn scala_bytes_hash(data: &[u8], seed: i32) -> i32 {
    let mix_last = |hash: i32, data: i32| {
        (hash as u32
            ^ (data as u32)
                .wrapping_mul(0xcc9e2d51)
                .rotate_left(15)
                .wrapping_mul(0x1b873593)) as i32
    };
    let mut hash = seed;
    let (words, rest) = data.as_chunks::<4>();
    for word in words {
        let word = i32::from_le_bytes(*word);
        hash = ((mix_last(hash, word) as u32)
            .rotate_left(13)
            .wrapping_mul(5)
            .wrapping_add(0xe6546b64)) as i32;
    }
    let mut tail = 0u32;
    for (at, byte) in rest.iter().enumerate() {
        tail ^= u32::from(*byte) << (8 * at);
    }
    if !rest.is_empty() {
        hash = mix_last(hash, tail as i32);
    }
    let mut last = hash as u32 ^ data.len() as u32;
    last ^= last >> 16;
    last = last.wrapping_mul(0x85ebca6b);
    last ^= last >> 13;
    last = last.wrapping_mul(0xc2b2ae35);
    last ^= last >> 16;
    last as i32
}

/// Where `new XORShiftRandom(index).nextInt(bound)` starts.
fn spark_xorshift_start(index: i64, bound: i32) -> i32 {
    let bytes = index.to_be_bytes();
    let low = scala_bytes_hash(&bytes, 0x3c074a61);
    let high = scala_bytes_hash(&bytes, low);
    let mut seed = (i64::from(high) << 32) | (i64::from(low) & 0xffff_ffff);
    let mut next = || {
        seed ^= seed << 21;
        seed ^= ((seed as u64) >> 35) as i64;
        seed ^= seed << 4;
        (seed & 0x7fff_ffff) as i32
    };
    // `java.util.Random.nextInt(bound)` over that `next(31)`.
    if bound & (bound - 1) == 0 {
        return ((i64::from(bound) * i64::from(next())) >> 31) as i32;
    }
    loop {
        let bits = next();
        let value = bits % bound;
        if bits.wrapping_sub(value).wrapping_add(bound - 1) >= 0 {
            return value;
        }
    }
}

/// `RDD.repartition`: where the item of that place in partition `from` goes, round the new
/// partitions from where the generator of its own starts, each keeping the order they came in.
pub fn spark_repartition(from: usize, item: usize, partitions: usize) -> usize {
    (spark_xorshift_start(from as i64, partitions as i32) as usize + item + 1) % partitions
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn murmur_matches_guava_on_zero() {
        // `Hashing.murmur3_32().hashInt(0)`.
        assert_eq!(murmur3_32_int(0) as u32, 0x2362f9de);
    }

    #[test]
    fn a_mate_suffix_goes_and_only_a_mate_suffix() {
        let mut record = BamRecord {
            read_name: "a/1".to_string(),
            ..BamRecord::default()
        };
        strip_mate_number(&mut record);
        assert_eq!(record.read_name, "a");
        record.read_name = "a/3".to_string();
        strip_mate_number(&mut record);
        assert_eq!(record.read_name, "a/3");
    }

    /// The trim point is the one the fewest mismatches, then the lowest start, give when each
    /// start is compared base by base, in reads longer than one word of starts.
    #[test]
    fn adapters_are_cut_where_they_differ_least() {
        let mut random = JavaRandom::new(3);
        let mut below = |bound: usize| random.next_int_bound(bound as i32) as usize;
        for _ in 0..2000 {
            let mut bases: Vec<u8> = (0..below(300)).map(|_| b"ACGTN"[below(5)]).collect();
            let (from, adapter) = (below(300), ADAPTERS[below(4)].bytes());
            for (base, letter) in bases.iter_mut().skip(from).zip(adapter) {
                if below(20) > 0 {
                    *base = letter;
                }
            }
            let (max_mismatches, min_clip_length) = (below(5), 1 + below(70));
            let cut = ADAPTERS
                .iter()
                .flat_map(|adapter| (0..bases.len()).map(move |start| (adapter, start)))
                .filter(|(_, start)| start + min_clip_length <= bases.len())
                .map(|(adapter, start)| {
                    let differing =
                        |(base, letter): &(&u8, u8)| *letter != b'N' && **base != *letter;
                    let pairs = bases[start..].iter().zip(adapter.bytes());
                    (pairs.filter(differing).count(), start)
                })
                .filter(|(mismatches, _)| *mismatches <= max_mismatches)
                .min()
                .map_or(bases.len(), |(_, start)| start);
            let mut record = BamRecord {
                read_bases: bases.clone(),
                ..BamRecord::default()
            };
            trim_adapters(&mut record, max_mismatches as i32, min_clip_length as i32);
            assert_eq!(record.read_bases, bases[..cut]);
        }
    }

    #[test]
    fn dust_masks_a_poly_a() {
        let bases = vec![b'A'; 60];
        let intervals = run_dust(&bases, 64, 20.0).unwrap();
        assert_eq!(intervals, [(0, 59)]);
        let plain = b"ACGTTGCAAGGCTTAACCGATCGATGCATCGGATTACGCTAGCTAGGATCCTAGT";
        assert_eq!(run_dust(plain, 64, 20.0).unwrap(), []);
    }

    /// Reads with a part that scores under the threshold before the one that is masked: what
    /// bounds the search leaves the intervals the whole search finds.
    #[test]
    fn dust_masks_repeats_beside_plain_bases() {
        let repeats = b"ACACACACACACACACACACACACGTTGCATCGGATTACGCTAGCTAGGATCC";
        assert_eq!(run_dust(repeats, 64, 20.0).unwrap(), [(0, 23)]);
        let homopolymers = b"TTTTTTTTTTTTCCATTTTTTTTTAGCATCGACTACGACATCAGCATTTTTTTTTT";
        assert_eq!(run_dust(homopolymers, 64, 20.0).unwrap(), [(0, 55)]);
        assert_eq!(
            run_dust(homopolymers, 20, 20.0).unwrap(),
            [(0, 23), (46, 55)]
        );
    }
}
