//! A fast, fixed-seed hasher (the `FxHasher` of rustc) for the hot maps and sets the standard
//! `RandomState` hashes with SipHash. Those maps are seeded at random per process today, so no
//! output can depend on their iteration order, and swapping the hasher cannot move a byte.

use std::hash::{BuildHasherDefault, Hasher};

/// `FxHasher`: one multiply and rotate per word.
#[derive(Default, Clone, Copy)]
pub struct FxHasher {
    hash: u64,
}

const K: u64 = 0xf135_7aea_2e62_a9c5;

impl FxHasher {
    #[inline]
    fn add(&mut self, word: u64) {
        self.hash = self.hash.wrapping_add(word).wrapping_mul(K);
    }
}

impl Hasher for FxHasher {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks::<8>();
        for word in words {
            self.add(u64::from_le_bytes(*word));
        }
        if !rest.is_empty() {
            // The last eight bytes, though some are in the word before, or all there are.
            let word = match bytes.last_chunk() {
                Some(last) => u64::from_le_bytes(*last),
                None => (rest.iter()).fold(0, |word, byte| (word << 8) | u64::from(*byte)),
            };
            self.add(word ^ ((rest.len() as u64) << 59));
        }
    }

    #[inline]
    fn write_u8(&mut self, value: u8) {
        self.add(u64::from(value));
    }

    #[inline]
    fn write_u32(&mut self, value: u32) {
        self.add(u64::from(value));
    }

    #[inline]
    fn write_u64(&mut self, value: u64) {
        self.add(value);
    }

    #[inline]
    fn write_usize(&mut self, value: usize) {
        self.add(value as u64);
    }

    #[inline]
    fn finish(&self) -> u64 {
        // The multiply leaves the low bits weak (aligned pointers, small integers); hashbrown
        // indexes buckets by them, so bring the well-mixed high bits down.
        self.hash.rotate_left(26)
    }
}

pub type FxBuildHasher = BuildHasherDefault<FxHasher>;
pub type FxHashMap<K, V> = std::collections::HashMap<K, V, FxBuildHasher>;
pub type FxHashSet<K> = std::collections::HashSet<K, FxBuildHasher>;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sets_behave_as_sets() {
        let mut set = FxHashSet::default();
        for i in 0..10_000usize {
            assert!(set.insert(i * 16));
            assert!(!set.insert(i * 16));
        }
        let kmers: FxHashSet<&[u8]> = [&b"ACGTACGTACG"[..], b"ACGTACGTACC", b"A", b""]
            .into_iter()
            .collect();
        assert_eq!(kmers.len(), 4);
        assert!(kmers.contains(&b"A"[..]));
    }
}
