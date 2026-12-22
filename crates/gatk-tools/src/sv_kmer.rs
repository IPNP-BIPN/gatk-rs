//! `SVKmerLong`, `SVKmerizer` and `SVDUSTFilteredKmerizer` (GATK 4.6.2.0).
//!
//! # Two longs, split at the middle of the k-mer
//!
//! A k-mer of K bases is 2K bits held as two K-bit values, `valHigh` over `valLow`, so an odd K has
//! its middle base straddling them and `valHigh`'s low bit is the middle base's high bit: that is
//! the whole of `canonical`. `SVKmerLong(int)` refuses a K outside 1 to 63, but the no-argument
//! constructor the tools use checks nothing, and a Java shift counts modulo 64, so `--k-size 70`
//! runs and means whatever those shifts mean. `wrapping_shl` and `wrapping_shr` are the same
//! arithmetic, and `>>` stays signed.
//!
//! # A base that is not ACGT still rolls in, as an A
//!
//! The DUST kmerizer keeps its trimer counts honest by treating a bad base as an A and restarting
//! the count of valid bases, so a window can come back good with a score that remembers it. It
//! starts from the poly-A k-mer's score, `(K-2)(K-3)/2`, and returns a k-mer only at a valid count
//! of at least K with the score at or under the limit.

/// `SVUtils.FNV64_DEFAULT_SEED`.
const FNV64_DEFAULT_SEED: i64 = 14695981039346656037u64 as i64;

/// `SVUtils.fnvLong64(start, toHash)`.
pub fn fnv_long_64(mut start: i64, to_hash: i64) -> i64 {
    const MULT: i64 = 1099511628211;
    for shift in [56, 48, 40, 32, 24, 16, 8, 0] {
        start ^= (to_hash >> shift) & 0xff;
        start = start.wrapping_mul(MULT);
    }
    start
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SvKmerLong {
    pub high: i64,
    pub low: i64,
}

/// `(1L << kSize) - 1L`.
fn mask(k: i32) -> i64 {
    1i64.wrapping_shl(k as u32).wrapping_sub(1)
}

/// `SVKmer.reverseComplement(long)`: the 32 bases backwards, each complemented.
fn reverse_complement_long(value: i64) -> i64 {
    const LOW: u64 = 0x5555_5555_5555_5555;
    let backwards = (!value as u64).reverse_bits();
    ((backwards >> 1 & LOW) | (backwards & LOW) << 1) as i64
}

impl SvKmerLong {
    /// `successor`, with the base as its two bits.
    pub fn successor(self, base: i64, k: i32) -> SvKmerLong {
        let mask = mask(k);
        SvKmerLong {
            high: (self.high.wrapping_shl(2) | self.low.wrapping_shr(k.wrapping_sub(2) as u32))
                & mask,
            low: (self.low.wrapping_shl(2) | (base & 3)) & mask,
        }
    }

    pub fn reverse_complement(self, k: i32) -> SvKmerLong {
        let mask = mask(k);
        let comp = 64i32.wrapping_sub(k);
        if k & 1 == 0 {
            return SvKmerLong {
                high: reverse_complement_long(self.low.wrapping_shl(comp as u32)) & mask,
                low: reverse_complement_long(self.high.wrapping_shl(comp as u32)) & mask,
            };
        }
        SvKmerLong {
            high: (reverse_complement_long(self.low.wrapping_shl(comp.wrapping_add(1) as u32))
                .wrapping_shl(1)
                & mask)
                ^ ((self.high & 1) ^ 1),
            low: (reverse_complement_long(self.high.wrapping_shl(comp as u32)) & mask)
                ^ (self.low & 1i64.wrapping_shl(k.wrapping_sub(1) as u32)),
        }
    }

    /// `canonical`, where an even K was refused before this is reached.
    pub fn canonical(self, k: i32) -> SvKmerLong {
        if self.high & 1 == 0 {
            self
        } else {
            self.reverse_complement(k)
        }
    }

    /// `firstTrimer`, whose shift is unsigned.
    fn first_trimer(self, k: i32) -> usize {
        ((self.high as u64).wrapping_shr(k.wrapping_sub(6) as u32)) as i32 as usize
    }

    fn last_trimer(self) -> usize {
        (self.low as i32 & 0x3f) as usize
    }

    /// `hashCode`.
    pub fn hash_code(self) -> i32 {
        fnv_long_64(fnv_long_64(FNV64_DEFAULT_SEED, self.high), self.low) as i32
    }

    /// `toString(kSize)`.
    pub fn to_text(self, k: i32) -> String {
        const BASES: &[u8; 4] = b"ACGT";
        let mut text = Vec::with_capacity(k.max(0) as usize);
        let mut value = self.low;
        for _ in 0..k / 2 {
            text.push(BASES[(value & 3) as usize]);
            value >>= 2;
        }
        if k & 1 == 0 {
            value = self.high;
        } else {
            value |= self.high.wrapping_shl(1);
        }
        for _ in 0..(k + 1) / 2 {
            text.push(BASES[(value & 3) as usize]);
            value >>= 2;
        }
        text.reverse();
        String::from_utf8(text).expect("bases are ASCII")
    }
}

/// `SVKmerizer` over `SVKmerLong`: a bad base rolls nothing in and starts the count again. The
/// count after each k-mer is `kSize - kSpace`, so a `kSpace` of 0 gets past the test for K only
/// with a bad base's help: the adapter sequence gives one k-mer per run of good bases.
pub struct Kmerizer<'a> {
    seq: &'a [u8],
    k: i32,
    advance: i32,
    index: usize,
    next: Option<SvKmerLong>,
}

impl<'a> Kmerizer<'a> {
    pub fn new(seq: &'a [u8], k: i32, k_space: i32) -> Kmerizer<'a> {
        let mut kmerizer = Kmerizer {
            seq,
            k,
            advance: k.wrapping_sub(k_space),
            index: 0,
            next: None,
        };
        kmerizer.next = kmerizer.step(SvKmerLong::default(), 0);
        kmerizer
    }

    fn step(&mut self, mut kmer: SvKmerLong, mut valid: i32) -> Option<SvKmerLong> {
        while self.index < self.seq.len() {
            match self.seq[self.index] {
                b'a' | b'A' => kmer = kmer.successor(0, self.k),
                b'c' | b'C' => kmer = kmer.successor(1, self.k),
                b'g' | b'G' => kmer = kmer.successor(2, self.k),
                b't' | b'T' => kmer = kmer.successor(3, self.k),
                _ => valid = -1,
            }
            self.index += 1;
            valid = valid.wrapping_add(1);
            if valid == self.k {
                return Some(kmer);
            }
        }
        None
    }
}

impl Iterator for Kmerizer<'_> {
    type Item = SvKmerLong;

    fn next(&mut self) -> Option<SvKmerLong> {
        let result = self.next?;
        self.next = self.step(result, self.advance);
        Some(result)
    }
}

/// [`Kmerizer`] with a `kSpace` of 1, each k-mer canonical, for an odd K that a k-mer's halves hold: the
/// other strand is rolled on beside this one.
pub struct CanonicalKmers<'a> {
    bases: std::slice::Iter<'a, u8>,
    k: u32,
    valid: u32,
    forward: SvKmerLong,
    reverse: SvKmerLong,
}

impl<'a> CanonicalKmers<'a> {
    pub fn holds(k: i32) -> bool {
        k & 1 == 1 && (3..=63).contains(&k)
    }

    pub fn new(seq: &'a [u8], k: i32) -> CanonicalKmers<'a> {
        assert!(Self::holds(k), "a K of {k}");
        CanonicalKmers {
            bases: seq.iter(),
            k: k as u32,
            valid: 0,
            forward: SvKmerLong::default(),
            reverse: SvKmerLong::default(),
        }
    }
}

impl Iterator for CanonicalKmers<'_> {
    type Item = SvKmerLong;

    #[inline]
    fn next(&mut self) -> Option<SvKmerLong> {
        let k = self.k;
        for base in self.bases.by_ref() {
            if !matches!(base, b'a' | b'A' | b'c' | b'C' | b'g' | b'G' | b't' | b'T') {
                self.valid = 0;
                continue;
            }
            let code = i64::from(two_bits(*base));
            self.forward = self.forward.successor(code, k as i32);
            let SvKmerLong { high, low } = self.reverse;
            self.reverse = SvKmerLong {
                high: high >> 2 | (3 - code) << (k - 2),
                low: low >> 2 | (high & 3) << (k - 2),
            };
            self.valid += 1;
            if self.valid >= k {
                return Some(match self.forward.high & 1 {
                    0 => self.forward,
                    _ => self.reverse,
                });
            }
        }
        None
    }
}

/// `SVKmerShort`, for the K of 31 `FermiLiteAssemblyHandler` looks for shadowed contigs with.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SvKmerShort(pub i64);

impl SvKmerShort {
    const fn mask(k: i32) -> i64 {
        (1i64 << (k * 2)) - 1
    }

    pub fn successor(self, base: i64, k: i32) -> SvKmerShort {
        SvKmerShort(((self.0 << 2) | (base & 3)) & Self::mask(k))
    }

    pub fn reverse_complement(self, k: i32) -> SvKmerShort {
        SvKmerShort(reverse_complement_long(self.0 << (64 - k * 2)) & Self::mask(k))
    }

    pub fn canonical(self, k: i32) -> SvKmerShort {
        if (self.0 >> k) & 1 == 0 {
            self
        } else {
            self.reverse_complement(k)
        }
    }

    /// `hashCode`, `SVUtils.fnvLong64(2166136261L, valLow)` cut to an int.
    pub fn hash_code(self) -> i32 {
        fnv_long_64(2166136261, self.0) as i32
    }

    /// `new SVKmerizer(seq, k, new SVKmerShort())` run out: the same rule as [`Kmerizer`].
    pub fn kmers(seq: &[u8], k: i32) -> Vec<SvKmerShort> {
        let mut kmers = Vec::new();
        let mut kmer = SvKmerShort(0);
        let mut valid = 0;
        for base in seq {
            match base {
                b'a' | b'A' => kmer = kmer.successor(0, k),
                b'c' | b'C' => kmer = kmer.successor(1, k),
                b'g' | b'G' => kmer = kmer.successor(2, k),
                b't' | b'T' => kmer = kmer.successor(3, k),
                _ => valid = -1,
            }
            valid += 1;
            if valid == k {
                kmers.push(kmer);
                valid = k - 1;
            }
        }
        kmers
    }
}

/// `SVDUSTFilteredKmerizer.canonicalStream`'s source, before `canonical`.
pub struct DustFilteredKmerizer<'a> {
    seq: &'a [u8],
    k: i32,
    max_dust: i32,
    trimer_counts: Vec<i32>,
    score: i32,
    index: usize,
    next: Option<SvKmerLong>,
}

impl<'a> DustFilteredKmerizer<'a> {
    /// The caller has refused a K under 4, which this constructor throws on.
    pub fn new(seq: &'a [u8], k: i32, max_dust: i32) -> DustFilteredKmerizer<'a> {
        let poly_a = k.wrapping_sub(2);
        let mut trimer_counts = vec![0; 64];
        trimer_counts[0] = poly_a;
        let mut kmerizer = DustFilteredKmerizer {
            seq,
            k,
            max_dust,
            trimer_counts,
            score: poly_a.wrapping_mul(poly_a.wrapping_sub(1)) / 2,
            index: 0,
            next: None,
        };
        kmerizer.next = kmerizer.advance(SvKmerLong::default(), 0);
        kmerizer
    }

    fn advance(&mut self, initial: SvKmerLong, mut valid: i32) -> Option<SvKmerLong> {
        let mut result = initial;
        while self.index < self.seq.len() {
            let leaving = result.first_trimer(self.k);
            self.trimer_counts[leaving] = self.trimer_counts[leaving].wrapping_sub(1);
            self.score = self.score.wrapping_sub(self.trimer_counts[leaving]);
            match self.seq[self.index] {
                b'a' | b'A' => result = result.successor(0, self.k),
                b'c' | b'C' => result = result.successor(1, self.k),
                b'g' | b'G' => result = result.successor(2, self.k),
                b't' | b'T' => result = result.successor(3, self.k),
                _ => {
                    result = result.successor(0, self.k);
                    valid = -1;
                }
            }
            let entering = result.last_trimer();
            self.score = self.score.wrapping_add(self.trimer_counts[entering]);
            self.trimer_counts[entering] = self.trimer_counts[entering].wrapping_add(1);
            self.index += 1;
            valid = valid.wrapping_add(1);
            if valid >= self.k && self.score <= self.max_dust {
                return Some(result);
            }
        }
        None
    }
}

impl DustFilteredKmerizer<'_> {
    /// The next k-mer, with where in the sequence it starts.
    pub fn next_at(&mut self) -> Option<(SvKmerLong, usize)> {
        let start = self.index.wrapping_sub(self.k as usize);
        self.next().map(|kmer| (kmer, start))
    }
}

/// What a [`DustFilteredKmerizer`] gives of a window of K bases that it did not refuse.
pub fn kmer_of(window: &[u8], k: i32) -> SvKmerLong {
    // A K-mer keeps two halves of K bits each and no more than 63.
    let mask = mask(k);
    if k > 63 {
        let kept = &window[window.len() - 64..];
        return (kept.iter()).fold(SvKmerLong::default(), |kmer, base| {
            kmer.successor(i64::from(two_bits(*base)), k)
        });
    }
    let mut bits = 0u128;
    let mut eights = window.chunks_exact(8);
    for eight in &mut eights {
        let eight = u64::from_be_bytes(eight.try_into().expect("eight bytes"));
        let codes = (eight >> 1) & 0x0303_0303_0303_0303;
        let codes = codes ^ ((codes >> 1) & 0x0101_0101_0101_0101);
        let codes = (codes | (codes >> 6)) & 0x000f_000f_000f_000f;
        let codes = (codes | (codes >> 12)) & 0x0000_00ff_0000_00ff;
        bits = bits << 16 | u128::from((codes | (codes >> 24)) & 0xffff);
    }
    for base in eights.remainder() {
        bits = bits << 2 | u128::from(two_bits(*base));
    }
    SvKmerLong {
        high: (bits >> k) as i64 & mask,
        low: bits as i64 & mask,
    }
}

/// Sequences with two bits to a base, for the k-mers that are in them. What is not a base is an A.
#[derive(Default)]
pub struct PackedBases(Vec<u8>);

impl PackedBases {
    /// What a k-mer may have after the byte its last base is in.
    const ROOM: usize = 16;

    /// Adds a sequence, and gives the place of its first base.
    pub fn push(&mut self, sequence: &[u8]) -> usize {
        let start = self.0.len().saturating_sub(Self::ROOM);
        self.0.truncate(start);
        let code = |base: &u8| match base {
            b'a' | b'A' | b'c' | b'C' | b'g' | b'G' | b't' | b'T' => two_bits(*base),
            _ => 0,
        };
        self.0.extend((sequence.chunks(4)).map(|four| {
            let byte = four.iter().fold(0, |byte, base| byte << 2 | code(base));
            byte << (2 * (4 - four.len()))
        }));
        self.0.resize(self.0.len() + Self::ROOM, 0);
        start * 4
    }

    /// What a [`DustFilteredKmerizer`] gives of the K bases from a place on.
    #[inline]
    pub fn kmer(&self, place: usize, k: i32) -> SvKmerLong {
        if k > 63 {
            let end = place + k as usize;
            return (end - 64..end).fold(SvKmerLong::default(), |kmer, at| {
                let code = self.0[at / 4] >> (6 - 2 * (at % 4)) & 3;
                kmer.successor(i64::from(code), k)
            });
        }
        let bytes = &self.0[place / 4..place / 4 + 17];
        let shift = 2 * (place % 4);
        let window = u128::from_be_bytes(bytes[..16].try_into().expect("sixteen bytes"));
        let bits = window << shift | u128::from(bytes[16]) >> (8 - shift);
        let bits = bits >> (128 - 2 * k);
        SvKmerLong {
            high: (bits >> k) as i64 & mask(k),
            low: bits as i64 & mask(k),
        }
    }
}

/// A, C, G and T, in either case, as 0 to 3.
fn two_bits(base: u8) -> u8 {
    let code = (base >> 1) & 3;
    code ^ (code >> 1)
}

impl Iterator for DustFilteredKmerizer<'_> {
    type Item = SvKmerLong;

    fn next(&mut self) -> Option<SvKmerLong> {
        let result = self.next?;
        // `kAdvance` is K less the one base a step moves.
        self.next = self.advance(result, self.k.wrapping_sub(1));
        Some(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kmer(text: &str) -> SvKmerLong {
        let k = text.len() as i32;
        text.bytes().fold(SvKmerLong::default(), |kmer, base| {
            kmer.successor(b"ACGT".iter().position(|b| *b == base).unwrap() as i64, k)
        })
    }

    #[test]
    fn text_round_trips_and_the_middle_base_chooses_the_strand() {
        assert_eq!(kmer("ACGTA").to_text(5), "ACGTA");
        // Middle base A: kept. Middle base G: the reverse complement.
        assert_eq!(kmer("TTACC").canonical(5).to_text(5), "TTACC");
        assert_eq!(kmer("TTGCC").canonical(5).to_text(5), "GGCAA");
        assert_eq!(kmer("ACGT").reverse_complement(4).to_text(4), "ACGT");
    }

    #[test]
    fn a_low_complexity_window_is_withheld() {
        let polya = vec![b'A'; 20];
        assert_eq!(DustFilteredKmerizer::new(&polya, 7, 5).count(), 0);
        assert_eq!(DustFilteredKmerizer::new(&polya, 7, 10).count(), 14);
    }

    #[test]
    fn a_window_gives_the_kmer_the_walk_gave() {
        let bases: Vec<u8> = (0..400u32)
            .map(|at| {
                b"ACGTacgtN"[(at * at / 3 + at / 7) as usize % if at % 90 == 0 { 9 } else { 8 }]
            })
            .collect();
        for k in [4, 7, 21, 31, 32, 33, 51, 62, 63, 64, 65, 95, 127, 128, 131] {
            let mut kmers = DustFilteredKmerizer::new(&bases, k, i32::MAX);
            let mut seen = 0;
            while let Some((kmer, start)) = kmers.next_at() {
                assert_eq!(kmer, kmer_of(&bases[start..start + k as usize], k), "{k}");
                seen += 1;
            }
            assert!(seen > 50, "{k}: {seen}");
        }
    }

    #[test]
    fn a_packed_sequence_has_the_kmers_of_its_places() {
        let bases: Vec<u8> = (0..300u32)
            .map(|at| b"acgTACGt"[(at * at / 5 + at / 3) as usize % 8])
            .collect();
        for k in [5, 31, 51, 62, 63, 65, 71] {
            let mut packed = PackedBases::default();
            packed.push(b"ACGTN");
            let start = packed.push(&bases);
            packed.push(b"TT");
            let mut kmers = DustFilteredKmerizer::new(&bases, k, i32::MAX);
            let mut found = 0;
            while let Some((kmer, at)) = kmers.next_at() {
                assert_eq!(packed.kmer(start + at, k), kmer, "K {k} at {at}");
                found += 1;
            }
            assert_eq!(found, 301 - k);
        }
    }

    #[test]
    fn both_strands_rolled_on_give_the_canonical_kmers() {
        let bases: Vec<u8> = (0..500u32)
            .map(|at| {
                b"ACGTacgtN"[(at * at / 3 + at / 7) as usize % if at % 90 == 0 { 9 } else { 8 }]
            })
            .collect();
        for k in [3, 5, 31, 33, 51, 61, 63] {
            let one_by_one: Vec<SvKmerLong> = Kmerizer::new(&bases, k, 1)
                .map(|kmer| kmer.canonical(k))
                .collect();
            assert!(one_by_one.len() > 50);
            assert_eq!(
                CanonicalKmers::new(&bases, k).collect::<Vec<_>>(),
                one_by_one
            );
        }
    }

    #[test]
    fn a_bad_base_costs_a_whole_window() {
        let seq = b"ACGTTGCANACGTTGCA";
        let kmers: Vec<String> = DustFilteredKmerizer::new(seq, 8, 100)
            .map(|kmer| kmer.to_text(8))
            .collect();
        assert_eq!(kmers, ["ACGTTGCA", "ACGTTGCA"]);
    }
}
