//! The Burrows-Wheeler transform of a reference and its reverse complement, built a block of the
//! text at a time from its end, which is how BWA builds the transform of a large genome.
//!
//! The transform of the text read so far is kept in the image's own layout, half a byte a base. A
//! block of text put before it adds one suffix per base. Where each falls among the suffixes
//! already there is one step of a backward search from the suffix after it; suffixes falling in
//! the same place are ordered by the places of the suffixes after them, one base on, then two,
//! then four (Larsson and Sadakane's doubling). The block's bases are then merged in, in place.
//! Memory is the transform and twenty bytes for each base of a block, a thirty-second of the text.

/// Bases in a block of the transform, `OCC_INTERVAL`.
const BLOCK: usize = 128;
/// Bases of text added at once, unless a thirty-second of the text is more.
const TEXT_BLOCK: usize = 1 << 22;
/// The first bases of a block, up to each of its bases: the low bit of each base's two.
const BEFORE: [[u64; 4]; BLOCK] = {
    let mut before = [[0; 4]; BLOCK];
    let mut at = 0;
    while at < BLOCK {
        let mut base = 0;
        while base < at {
            before[at][base / 32] |= 1 << (62 - 2 * (base % 32));
            base += 1;
        }
        at += 1;
    }
    before
};
/// Backward searches run side by side, so that their cache misses overlap.
const SEARCHES: usize = 16;

/// The text: a forward strand, two bits a base as a `.pac` file packs them, then its reverse
/// complement.
#[derive(Clone, Copy)]
pub(super) struct Strands<'a> {
    pub(super) pac: &'a [u8],
    pub(super) forward: usize,
}

impl Strands<'_> {
    fn len(self) -> usize {
        2 * self.forward
    }

    fn base(self, at: usize) -> u8 {
        let forward = |at: usize| (self.pac[at >> 2] >> ((!at & 3) << 1)) & 3;
        if at < self.forward {
            forward(at)
        } else {
            3 - forward(self.len() - 1 - at)
        }
    }
}

/// 128 bases of the transform and how many of each base come before them.
#[derive(Clone, Copy, Default)]
#[repr(C, align(64))]
struct Block {
    counts: [u64; 4],
    /// 32 bases a word, the first in the highest bits.
    bases: [u64; 4],
}

/// The transform of a text. A rank is a suffix's place among all of them, the empty one included,
/// which is first. The whole text's suffix, at rank `primary`, has no base before it, and the
/// transform holds none for it.
pub(super) struct Transform {
    blocks: Vec<Block>,
    len: usize,
    primary: usize,
    /// How many suffixes start with a lower base, or with none.
    lower: [usize; 5],
}

/// Positions of the text whose ranks are known, latest first.
pub(super) type Landmarks = Vec<(usize, usize)>;

impl Transform {
    /// The transform of `text`, and the rank of a suffix every so often.
    pub(super) fn of(text: Strands<'_>) -> (Transform, Landmarks) {
        Self::by_blocks(text, (text.len() / 32).clamp(TEXT_BLOCK, 1 << 30))
    }

    fn by_blocks(text: Strands<'_>, block: usize) -> (Transform, Landmarks) {
        let mut transform = Transform {
            blocks: vec![Block::default(); text.len() / BLOCK + 1],
            len: 0,
            primary: 0,
            lower: [1; 5],
        };
        let mut landmarks = Vec::new();
        let mut end = text.len();
        while end > 0 {
            let start = end - end.min(block);
            landmarks.push((end, transform.primary));
            transform.prepend(text, start, end, &mut landmarks);
            end = start;
        }
        (transform, landmarks)
    }

    pub(super) fn primary(&self) -> usize {
        self.primary
    }

    /// `L2`: how many bases are lower than each, and how many there are.
    pub(super) fn cumulative(&self) -> [u64; 5] {
        self.lower.map(|count| count as u64 - 1)
    }

    /// The words `bwt_bwtupdate_core` leaves: before every 128 bases the counts of what precedes
    /// them, sixteen bases a word, and the counts of the whole at the end.
    pub(super) fn words(&self) -> impl Iterator<Item = u32> + '_ {
        let full = self.len.div_ceil(BLOCK);
        let halves = |word: u64| [word as u32, (word >> 32) as u32];
        let blocks = self.blocks[..full].iter().enumerate();
        let bases = blocks.flat_map(move |(index, block)| {
            let words = (self.len - index * BLOCK).min(BLOCK).div_ceil(16);
            let counts = block.counts.into_iter().flat_map(halves);
            let bases = block.bases.into_iter();
            counts.chain(
                bases
                    .flat_map(move |word| [(word >> 32) as u32, word as u32])
                    .take(words),
            )
        });
        let whole = (0..4).map(|base| (self.lower[base + 1] - self.lower[base]) as u64);
        bases.chain(whole.flat_map(halves))
    }

    pub(super) fn word_count(&self) -> usize {
        self.len.div_ceil(16) + (self.len.div_ceil(BLOCK) + 1) * 8
    }

    /// How many suffixes below `rank` follow `base`, plus those before all that start with it: the
    /// rank of `base` and a suffix ranked there.
    #[inline(always)]
    fn step(&self, base: u8, rank: usize) -> usize {
        let at = rank - usize::from(rank > self.primary);
        let block = &self.blocks[at / BLOCK];
        // Two bits for a base that is this one, both set.
        let other = !(u64::from(base) * 0x5555_5555_5555_5555);
        let mut same = 0;
        for (bases, before) in block.bases.iter().zip(&BEFORE[at % BLOCK]) {
            let both = bases ^ other;
            same += (both & (both >> 1) & before).count_ones();
        }
        let count = block.counts[base as usize] as usize + same as usize;
        self.lower[base as usize] + count
    }

    /// The text from `start` to `end` put before the text from `end` on, which this transforms.
    fn prepend(&mut self, text: Strands<'_>, start: usize, end: usize, landmarks: &mut Landmarks) {
        let mut places = self.places(text, start, end);
        let whole = places[0];
        let order = self.order(text, start, end, &mut places);
        for (_, rank) in landmarks.iter_mut() {
            let held = *rank;
            *rank += places.partition_point(|&place| place <= held);
        }
        let first = order
            .iter()
            .position(|&new| new == 0)
            .expect("every suffix is in the order");
        self.merge(text, start, end, &places, &order);
        self.primary = whole + first;
        self.len += end - start;
        let mut counts = [0u64; 4];
        for block in &mut self.blocks {
            block.counts = counts;
            for word in block.bases {
                let (high, low) = (
                    word >> 1 & 0x5555_5555_5555_5555,
                    word & 0x5555_5555_5555_5555,
                );
                let both = (high & low).count_ones();
                counts[3] += u64::from(both);
                counts[2] += u64::from(high.count_ones() - both);
                counts[1] += u64::from(low.count_ones() - both);
                counts[0] += u64::from(32 + both - high.count_ones() - low.count_ones());
            }
        }
        for at in start..end {
            let base = text.base(at) as usize;
            for lower in &mut self.lower[base + 1..] {
                *lower += 1;
            }
        }
    }

    /// For each position from `start` to `end`, how many suffixes held are below its own.
    fn places(&self, text: Strands<'_>, start: usize, end: usize) -> Vec<usize> {
        let mut places = vec![0; end - start];
        let stretch = (end - start).div_ceil(SEARCHES);
        // A search from the middle of the block knows its suffix's place only once no suffix held
        // starts with the bases it has read: until then it has the first and last places possible.
        let mut searches: Vec<(usize, usize, usize, usize)> = Vec::with_capacity(SEARCHES);
        let mut stop = start;
        while stop < end {
            let from = end.min(stop + stretch);
            let (low, high) = if from == end {
                (self.primary, self.primary)
            } else {
                (0, self.len + 1)
            };
            searches.push((from, stop, low, high));
            stop = from;
        }
        // Where each search knew.
        let mut known: Vec<usize> = searches.iter().map(|search| search.1).collect();
        for _ in 0..stretch {
            for ((at, stop, low, high), known) in searches.iter_mut().zip(&mut known) {
                if *at == *stop {
                    continue;
                }
                *at -= 1;
                let base = text.base(*at);
                if low == high {
                    *low = self.step(base, *low);
                    *high = *low;
                } else {
                    *low = self.step(base, *low);
                    *high = self.step(base, *high);
                    if low == high {
                        *known = *at;
                    }
                }
                places[*at - start] = *low;
            }
        }
        // The bases read before that, from the place the search on the right ended with.
        for index in (0..searches.len() - 1).rev() {
            let from = searches[index + 1].1;
            let mut place = places[from - start];
            for at in (known[index]..from).rev() {
                place = self.step(text.base(at), place);
                places[at - start] = place;
            }
        }
        places
    }

    /// The suffixes from `start` to `end`, numbered from `start`, in order, and `places`, given in
    /// the text's order, put in that one.
    fn order(&self, text: Strands<'_>, start: usize, end: usize, places: &mut [usize]) -> Vec<u32> {
        let new = end - start;
        // Buckets of consecutive places, some four suffixes in each; then a key of the place in
        // its bucket and the first base, above the suffix's number.
        let shift = ((self.len + 1) / (new / 4 + 1)).max(1).ilog2();
        let mut ends = vec![0u32; ((self.len + 1) >> shift) + 2];
        for place in &*places {
            ends[(place >> shift) + 1] += 1;
        }
        for bucket in 1..ends.len() {
            ends[bucket] += ends[bucket - 1];
        }
        let mut order = vec![0u64; new];
        for (number, &place) in places.iter().enumerate() {
            let slot = &mut ends[place >> shift];
            let within = (place & ((1 << shift) - 1)) as u64;
            let key = within << 2 | u64::from(text.base(start + number));
            order[*slot as usize] = key << 32 | number as u64;
            *slot += 1;
        }
        // `ranks[i]` orders suffix `i` against the others, those not yet told apart having the
        // same; the text held, which follows the last of them, is between two.
        let mut ranks = vec![0u32; new + 1];
        ranks[new] = 2 * places
            .iter()
            .filter(|&&place| place <= self.primary)
            .count() as u32;
        let mut ties: Vec<(usize, usize)> = Vec::new();
        let mut from = 0;
        for (bucket, &to) in ends.iter().enumerate() {
            let to = to as usize;
            if to > from {
                rank_sorted(&mut order, from, to, &mut ranks, &mut ties);
                for (place, suffix) in places[from..to].iter_mut().zip(&order[from..to]) {
                    *place = bucket << shift | (suffix >> 34) as usize;
                }
                from = to;
            }
        }
        // Suffixes with the same rank have as many bases in common as `apart`, at least.
        let mut apart = 1;
        while !ties.is_empty() {
            for (from, to) in std::mem::take(&mut ties) {
                for suffix in &mut order[from..to] {
                    let number = *suffix as u32;
                    *suffix = u64::from(ranks[number as usize + apart]) << 32 | u64::from(number);
                }
                rank_sorted(&mut order, from, to, &mut ranks, &mut ties);
            }
            apart *= 2;
        }
        order.into_iter().map(|suffix| suffix as u32).collect()
    }

    /// Writes the base before each new suffix where the suffix goes, from the last to the first, so
    /// that a base held moves right before anything is written over it.
    fn merge(
        &mut self,
        text: Strands<'_>,
        start: usize,
        end: usize,
        places: &[usize],
        order: &[u32],
    ) {
        let primary = self.primary;
        let mut held = self.len;
        let mut writer = Backward {
            blocks: &mut self.blocks,
            at: self.len + end - start,
            word: 0,
        };
        // The text held had no base before it, and now has the block's last.
        let mut whole = Some(text.base(end - 1));
        for (&new, &place) in order.iter().zip(places).rev() {
            if place <= primary {
                if let Some(base) = whole.take() {
                    writer.move_held(primary, held);
                    held = primary;
                    writer.push(u64::from(base), 1);
                }
            }
            let to = place - usize::from(place > primary);
            writer.move_held(to, held);
            held = to;
            if new > 0 {
                writer.push(u64::from(text.base(start + new as usize - 1)), 1);
            }
        }
        if let Some(base) = whole {
            writer.move_held(primary, held);
            held = primary;
            writer.push(u64::from(base), 1);
        }
        // What is left stays where it is, but for the word being written.
        debug_assert_eq!(held, writer.at);
        writer.move_held(held - held % 32, held);
    }

    /// `bwt_cal_sa`: the position in the text of every `interval`th suffix, minus one for the first.
    pub(super) fn sampled_positions(
        &self,
        interval: usize,
        landmarks: &[(usize, usize)],
    ) -> Vec<u64> {
        let mut sampled = vec![u64::MAX; self.len / interval + 1];
        // From each landmark back to the one before it in the text.
        let stops = landmarks.iter().skip(1).map(|&(at, _)| at).chain([0]);
        let mut walks: Vec<(usize, usize, usize)> = landmarks
            .iter()
            .zip(stops)
            .map(|(&(at, rank), stop)| (at, rank, stop))
            .collect();
        while !walks.is_empty() {
            walks.retain_mut(|(at, rank, stop)| {
                if rank.is_multiple_of(interval) && *rank > 0 {
                    sampled[*rank / interval] = *at as u64;
                }
                if at == stop || *rank == self.primary {
                    return false;
                }
                let place = *rank - usize::from(*rank > self.primary);
                let word = self.blocks[place / BLOCK].bases[place % BLOCK / 32];
                let base = (word >> (62 - 2 * (place % 32))) as u8 & 3;
                *rank = self.step(base, *rank);
                *at -= 1;
                true
            });
        }
        sampled
    }
}

/// Sorts `order[from..to]`, gives each suffix the rank of the first with its key, and adds those
/// with the same key to `ties`.
fn rank_sorted(
    order: &mut [u64],
    from: usize,
    to: usize,
    ranks: &mut [u32],
    ties: &mut Vec<(usize, usize)>,
) {
    order[from..to].sort_unstable();
    let mut first = from;
    for tied in order[from..to].chunk_by(|a, b| a >> 32 == b >> 32) {
        for &suffix in tied {
            ranks[suffix as u32 as usize] = 2 * first as u32 + 1;
        }
        if tied.len() > 1 {
            ties.push((first, first + tied.len()));
        }
        first += tied.len();
    }
}

/// Writes the transform from its end, a word at a time.
struct Backward<'b> {
    blocks: &'b mut [Block],
    /// The bases from here on are written, but for those in `word`.
    at: usize,
    word: u64,
}

impl Backward<'_> {
    /// The low `count` bases of `bases`, 32 at most.
    #[inline(always)]
    fn push(&mut self, bases: u64, count: usize) {
        let bases = bases & (!0 >> (64 - 2 * count));
        // The free bases of the word, at its high end.
        let room = (self.at - 1) % 32 + 1;
        self.word |= bases << (2 * (32 - room));
        if count < room {
            self.at -= count;
            return;
        }
        self.at -= room;
        self.blocks[self.at / BLOCK].bases[self.at % BLOCK / 32] = self.word;
        self.word = 0;
        if count > room {
            self.word = bases >> (2 * room);
            self.at -= count - room;
        }
    }

    /// The bases held from `from` to `to`, moved to end where the last ones written start.
    #[inline(always)]
    fn move_held(&mut self, from: usize, mut to: usize) {
        while to > from {
            let within = (to - 1) % 32 + 1;
            let count = within.min(to - from);
            let word = self.blocks[(to - 1) / BLOCK].bases[(to - 1) % BLOCK / 32];
            let bases = word >> (2 * (32 - within));
            self.push(bases, count);
            to -= count;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The transform and the sampled positions, from the suffixes sorted as strings.
    fn check(forward: &[u8], block: usize) {
        let mut pac = vec![0u8; forward.len() / 4 + 1];
        for (at, base) in forward.iter().enumerate() {
            pac[at >> 2] |= base << ((!at & 3) << 1);
        }
        let strands = Strands {
            pac: &pac,
            forward: forward.len(),
        };
        let text: Vec<u8> = (0..strands.len()).map(|at| strands.base(at)).collect();
        let mut suffixes: Vec<usize> = (0..=text.len()).collect();
        suffixes.sort_by(|&a, &b| text[a..].cmp(&text[b..]));
        let (transform, landmarks) = Transform::by_blocks(strands, block);
        assert_eq!(suffixes[transform.primary], 0);
        let bases: Vec<u8> = suffixes
            .iter()
            .filter(|&&at| at > 0)
            .map(|&at| text[at - 1])
            .collect();
        let held: Vec<u8> = (0..transform.len)
            .map(|at| {
                (transform.blocks[at / BLOCK].bases[at % BLOCK / 32] >> (62 - 2 * (at % 32))) as u8
                    & 3
            })
            .collect();
        assert_eq!(held, bases, "{} bases by {block}", text.len());
        for interval in [1, 32] {
            let sampled = transform.sampled_positions(interval, &landmarks);
            let expected: Vec<u64> = suffixes
                .iter()
                .step_by(interval)
                .map(|&at| at as u64)
                .collect();
            assert_eq!(sampled[1..], expected[1..]);
        }
    }

    #[test]
    fn blocks_give_the_transform_sorting_the_suffixes_gives() {
        let mut random = super::super::Rand48::new(7);
        let mut draw = move |bound: u64| random.next() % bound;
        for length in [1usize, 2, 3, 5, 17, 64, 65, 200, 1000] {
            for block in [1, 7, 32, 100, 129, 4096] {
                let bases: Vec<u8> = (0..length).map(|_| draw(4) as u8).collect();
                check(&bases, block);
            }
        }
        // Runs and repeats, copies far apart and side by side, where suffixes tie.
        for block in [3, 50, 131, 512, 4096] {
            check(&[0; 300], block);
            check(&[0, 1, 0, 1, 2].repeat(80), block);
            let unit: Vec<u8> = (0..171).map(|_| draw(4) as u8).collect();
            let mut copies = unit.repeat(4);
            copies[400] ^= 1;
            check(&copies, block);
        }
    }
}
