//! `kmer.h` and `htab.c`: the k-mer arithmetic of BFC and its counting hash.

const BFC_CH_KEYBITS: i32 = 50;
const BFC_CH_MAXPRE: i32 = 20;

/// The place of the k-mer that a base does not end.
pub(crate) const NO_KMER: u32 = u32::MAX;

/// `bfc_kmer_t`: the k-mer as two bit planes, and its reverse complement as two more.
pub(crate) type BfcKmer = [u64; 4];

/// `bfc_kmer_null`.
pub(crate) const BFC_KMER_NULL: BfcKmer = [0, 0, 0, 0];

/// `bfc_kmer_append`.
#[inline]
pub(crate) fn bfc_kmer_append(k: i32, x: &mut BfcKmer, c: i32) {
    let mask = (1u64 << k) - 1;
    x[0] = ((x[0] << 1) | (c & 1) as u64) & mask;
    x[1] = ((x[1] << 1) | (c >> 1) as u64) & mask;
    x[2] = (x[2] >> 1) | ((1u64 ^ (c & 1) as u64) << (k - 1));
    x[3] = (x[3] >> 1) | ((1u64 ^ (c >> 1) as u64) << (k - 1));
}

/// `bfc_kmer_change`.
#[inline]
pub(crate) fn bfc_kmer_change(k: i32, x: &mut BfcKmer, d: i32, c: i32) {
    let mut t = !(1u64 << d);
    x[0] = (((c & 1) as u64) << d) | (x[0] & t);
    x[1] = (((c >> 1) as u64) << d) | (x[1] & t);
    t = !(1u64 << (k - 1 - d));
    x[2] = ((1u64 ^ (c & 1) as u64) << (k - 1 - d)) | (x[2] & t);
    x[3] = ((1u64 ^ (c >> 1) as u64) << (k - 1 - d)) | (x[3] & t);
}

/// `bfc_hash_64`.
#[inline]
fn bfc_hash_64(mut key: u64, mask: u64) -> u64 {
    key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = key.wrapping_add(key << 3).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = key.wrapping_add(key << 2).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & mask;
    key
}

/// `bfc_kmer_hash`, the `h` it fills.
#[inline]
pub(crate) fn bfc_kmer_hash(k: i32, x: &BfcKmer) -> [u64; 2] {
    let t = k >> 1;
    let u = usize::from(((x[1] >> t) & 1) > ((x[3] >> t) & 1)); // the middle base always differs
    let mask = (1u64 << k) - 1;
    let h0 = bfc_hash_64(x[u << 1].wrapping_add(x[(u << 1) | 1]) & mask, mask);
    let h1 = bfc_hash_64(h0 ^ x[(u << 1) | 1], mask);
    [h0.wrapping_add(h1) & mask, h1]
}

/// `bfc_ch_t`. C has a khash per prefix, a million of them for some thousands of k-mers. Here they
/// are one table and the prefix is part of what is compared, so the keys alias exactly when they do
/// in C; nothing reads the table in its order.
pub(crate) struct BfcCh {
    k: i32,
    l_pre: i32,
    /// A key as C holds it, its counts in the low 14 bits, and its prefix. 0 is an empty slot: the
    /// count of a key that is there is at least 1.
    slots: Vec<(u64, u32)>,
    size: usize,
}

impl BfcCh {
    /// `bfc_ch_init`.
    pub(crate) fn new(k: i32, mut l_pre: i32) -> BfcCh {
        c_assert!(k <= 63, "bfc_ch_init: k <= 63");
        if k * 2 - l_pre > BFC_CH_KEYBITS {
            l_pre = k * 2 - BFC_CH_KEYBITS;
        }
        if l_pre > BFC_CH_MAXPRE {
            l_pre = BFC_CH_MAXPRE;
        }
        c_assert!(
            k - l_pre < BFC_CH_KEYBITS,
            "bfc_ch_init: k - l_pre < BFC_CH_KEYBITS"
        );
        BfcCh {
            k,
            l_pre,
            slots: vec![(0, 0); 1 << 12],
            size: 0,
        }
    }

    /// Where a key is, or the empty slot it would go to.
    #[inline]
    fn slot(&self, prefix: u32, key: u64) -> usize {
        let mixed = (key >> 14 ^ u64::from(prefix) << 44).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let mut at = (mixed >> (64 - self.slots.len().trailing_zeros())) as usize;
        loop {
            let (held, its) = self.slots[at];
            if held == 0 || (held >> 14 == key >> 14 && its == prefix) {
                return at;
            }
            at = (at + 1) & (self.slots.len() - 1);
        }
    }

    /// `get_subhash`.
    #[inline]
    fn subhash(&self, x: &[u64; 2]) -> (u32, u64) {
        if self.k <= 32 {
            let t = self.k * 2 - self.l_pre;
            let z = (x[0] << self.k) | x[1];
            let key = ((z & ((1u64 << t) - 1)) << 14) | 1;
            ((z >> t) as u32, key)
        } else {
            let t = self.k - self.l_pre;
            let shift = if t + self.k < BFC_CH_KEYBITS {
                self.k
            } else {
                BFC_CH_KEYBITS - t
            };
            let key = ((((x[0] & ((1u64 << t) - 1)) << shift) ^ x[1]) << 14) | 1;
            ((x[0] >> t) as u32, key)
        }
    }

    /// `bfc_ch_insert`. With one thread the sub-table lock never fails, so the return value and
    /// `forced` have no case left.
    ///
    /// Where the k-mer is goes to the end of `places`, whose others are kept true.
    pub(crate) fn insert(&mut self, x: &[u64; 2], is_high: bool, places: &mut Vec<u32>) {
        let (prefix, key) = self.subhash(x);
        let at = self.slot(prefix, key);
        places.push(at as u32);
        let held = &mut self.slots[at].0;
        if *held != 0 {
            if (*held & 0xff) != 0xff {
                *held += 1;
            }
            if is_high && ((*held >> 8) & 0x3f) != 0x3f {
                *held += 1 << 8;
            }
            return;
        }
        self.slots[at] = (key | u64::from(is_high) << 8, prefix);
        self.size += 1;
        if self.size > self.slots.len() / 2 {
            let empty = vec![(0, 0); self.slots.len() * 2];
            let held = std::mem::replace(&mut self.slots, empty);
            let mut moved = vec![0; held.len()];
            for (moved, (key, prefix)) in moved.iter_mut().zip(held) {
                if key != 0 {
                    let at = self.slot(prefix, key);
                    self.slots[at] = (key, prefix);
                    *moved = at as u32;
                }
            }
            for place in places.iter_mut().filter(|place| **place != NO_KMER) {
                *place = moved[*place as usize];
            }
        }
    }

    /// `bfc_ch_kmer_occ`, through `bfc_ch_get`.
    #[inline]
    pub(crate) fn kmer_occ(&self, z: &BfcKmer) -> i32 {
        let x = bfc_kmer_hash(self.k, z);
        let (prefix, key) = self.subhash(&x);
        match self.slots[self.slot(prefix, key)].0 {
            0 => -1,
            held => (held & 0x3fff) as i32,
        }
    }

    /// [`Self::kmer_occ`] of the k-mer that [`Self::insert`] put in this place.
    #[inline]
    pub(crate) fn occ_at(&self, place: u32) -> i32 {
        (self.slots[place as usize].0 & 0x3fff) as i32
    }

    /// `bfc_ch_hist`: `cnt`, and the mode the function returns.
    pub(crate) fn hist(&self) -> ([u64; 256], i32) {
        let mut cnt = [0u64; 256];
        for (key, _) in self.slots.iter().filter(|(key, _)| *key != 0) {
            cnt[(key & 0xff) as usize] += 1;
        }
        let mut max = 0u64;
        let mut max_i = -1;
        for (i, &c) in cnt.iter().enumerate().skip(3) {
            if c > max {
                max = c;
                max_i = i as i32;
            }
        }
        (cnt, max_i)
    }
}
