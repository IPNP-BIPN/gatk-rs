//! The FM-index of `rld0.c`, as three planes of bits in place of its run-length delta code.
//!
//! What `unitig.c` asks of it is the count of each symbol before a place, a few hundred thousand
//! times for one read set. `rld0.c` decodes the runs of a block for each; here it is a few
//! population counts. The index of a read set that a Java buffer can hold is under 2^32 symbols.

const SYMBOLS: u32 = 128;

/// The next 128 symbols, 0 to 4, bit by bit, and how many 1, 2, 3 and 4 come before them. The rest
/// are 0: a read with an N never gets here.
struct Block {
    before: [u32; 4],
    planes: [u128; 3],
}

impl Block {
    /// Where 1, 2, 3 and 4 are, of the places in `here`.
    #[inline]
    fn letters(&self, here: u128) -> [u128; 4] {
        let [one, two, four] = self.planes;
        let (low, high) = (one & here, two & here);
        [low & !high, high & !low, low & high, four & here]
    }
}

/// `rld_t`, for the symbols `$ACGT` and an N that does not occur.
pub(crate) struct Rld {
    blocks: Vec<Block>,
    /// `cnt[c]` is the number of symbols below `c`.
    pub(crate) cnt: [u64; 7],
    /// `mcnt[c + 1]` is the number of `c`, and `mcnt[0]` the total.
    pub(crate) mcnt: [u64; 7],
}

impl Rld {
    /// `rld_enc` of it all and `rld_enc_finish`.
    pub(crate) fn new(bwt: &[u8]) -> Rld {
        let mut index = Rld {
            blocks: Vec::with_capacity(bwt.len() / SYMBOLS as usize + 1),
            cnt: [0; 7],
            mcnt: [0; 7],
        };
        let mut before = [0u32; 4];
        // One block more than the symbols fill, for a place past the last.
        for at in (0..=bwt.len()).step_by(SYMBOLS as usize) {
            let mut planes = [0u128; 3];
            for (eight, symbols) in bwt[at..].chunks(8).take(SYMBOLS as usize / 8).enumerate() {
                let mut bytes = [0; 8];
                bytes[..symbols.len()].copy_from_slice(symbols);
                for (i, plane) in planes.iter_mut().enumerate() {
                    // The low bit of each byte, side by side.
                    let bits = u64::from_le_bytes(bytes) >> i & 0x0101_0101_0101_0101;
                    let bits = bits.wrapping_mul(0x0102_0408_1020_4080) >> 56;
                    *plane |= u128::from(bits) << (8 * eight);
                }
            }
            let block = Block { before, planes };
            for (count, letters) in before.iter_mut().zip(block.letters(u128::MAX)) {
                *count += letters.count_ones();
            }
            index.blocks.push(block);
        }
        index.mcnt[0] = bwt.len() as u64;
        for (count, letters) in index.mcnt[2..].iter_mut().zip(before) {
            *count = u64::from(letters);
        }
        index.mcnt[1] = index.mcnt[0] - index.mcnt[2..].iter().sum::<u64>();
        for c in 1..index.cnt.len() {
            index.cnt[c] = index.cnt[c - 1] + index.mcnt[c];
        }
        index
    }

    /// `rld_rank1a`, less the symbol it returns: how many of each are before `k`.
    #[inline]
    fn rank(&self, k: u64) -> [u64; 6] {
        let block = &self.blocks[(k / u64::from(SYMBOLS)) as usize];
        let here = (1u128 << (k % u64::from(SYMBOLS))) - 1;
        let [a, c, g, t] = block.letters(here);
        let count = |c: usize, bits: u128| u64::from(block.before[c] + bits.count_ones());
        let [a, c, g, t] = [count(0, a), count(1, c), count(2, g), count(3, t)];
        [k - a - c - g - t, a, c, g, t, 0]
    }

    /// The symbol at `k`, and how many of it are before the one after.
    pub(crate) fn symbol(&self, k: u64) -> (usize, u64) {
        let block = &self.blocks[(k / u64::from(SYMBOLS)) as usize];
        let bit = |plane: u128| (plane >> (k % u64::from(SYMBOLS))) as usize & 1;
        let [one, two, four] = block.planes.map(bit);
        let symbol = one | two << 1 | four << 2;
        (symbol, self.rank(k + 1)[symbol])
    }

    /// `rld_extend`.
    pub(crate) fn extend(&self, ik: &RldIntv, ok: &mut [RldIntv; 6], is_back: bool) {
        let (fw, bw) = (usize::from(!is_back), usize::from(is_back));
        let tk = self.rank(ik.x[fw]);
        let tl = self.rank(ik.x[fw].wrapping_add(ik.x[2]));
        let mut start = ik.x[bw];
        for c in [0, 4, 3, 2, 1, 5] {
            let held = tl[c] - tk[c];
            ok[c].x[fw] = self.cnt[c] + tk[c];
            ok[c].x[2] = held;
            ok[c].x[bw] = start;
            start += held;
        }
    }

    /// `rld_extend0`: only the sentinel's interval.
    #[inline]
    pub(crate) fn extend0(&self, ik: &RldIntv, ok0: &mut RldIntv, is_back: bool) {
        let (fw, bw) = (usize::from(!is_back), usize::from(is_back));
        let sentinels = |k: u64| {
            let block = &self.blocks[(k / u64::from(SYMBOLS)) as usize];
            let at = k % u64::from(SYMBOLS);
            let [one, two, four] = block.planes;
            let letters = ((one | two | four) & ((1u128 << at) - 1)).count_ones();
            let before = block.before.iter().map(|count| u64::from(*count));
            k - u64::from(letters) - before.sum::<u64>()
        };
        let tk = sentinels(ik.x[fw]);
        ok0.x[fw] = tk;
        ok0.x[bw] = ik.x[bw];
        ok0.x[2] = sentinels(ik.x[fw].wrapping_add(ik.x[2])) - tk;
    }
}

/// `rldintv_t`.
#[derive(Clone, Copy, Default)]
pub(crate) struct RldIntv {
    pub(crate) x: [u64; 3],
    pub(crate) info: u64,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_rank_counts_what_is_before_it() {
        // Runs that end on a block's edge, cross one and fill whole blocks.
        for runs in [
            vec![(1, 3), (127, 1), (2, 4), (300, 2), (126, 0)],
            (0..900u32)
                .map(|i| ((i * i % 7) as usize, (i * 31 % 5) as u8))
                .collect(),
        ] {
            let mut text = Vec::new();
            for (length, symbol) in runs {
                text.extend(std::iter::repeat_n(symbol, length));
            }
            let index = Rld::new(&text);
            let mut counts = [0u64; 6];
            for (at, symbol) in text.iter().enumerate() {
                assert_eq!(index.rank(at as u64), counts, "{at}");
                counts[*symbol as usize] += 1;
                assert_eq!(
                    index.symbol(at as u64),
                    (*symbol as usize, counts[*symbol as usize])
                );
            }
            assert_eq!(index.rank(text.len() as u64), counts);
            assert_eq!(index.mcnt[0], text.len() as u64);
            assert_eq!(index.mcnt[1..], [&counts[..]].concat());
            assert_eq!(index.cnt[6], text.len() as u64);

            let whole = RldIntv {
                x: [5, 40, 200],
                info: 0,
            };
            for back in [false, true] {
                let (mut all, mut sentinel) = ([RldIntv::default(); 6], RldIntv::default());
                index.extend(&whole, &mut all, back);
                index.extend0(&whole, &mut sentinel, back);
                assert_eq!(sentinel.x, all[0].x);
                assert_eq!(all.iter().map(|one| one.x[2]).sum::<u64>(), 200);
            }
        }
    }
}
