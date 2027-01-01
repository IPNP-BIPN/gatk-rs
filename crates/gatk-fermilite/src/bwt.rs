//! `mr_insert_multi` of `mrope.c`: the BWT of a set of strings, a column at a time.
//!
//! C keeps it in B+ trees of run-length blocks, which take batch after batch of strings. A read set
//! comes at once and is small, so here a bucket is written again with a column's symbols in their
//! places: some bytes to copy for each, and no search.
//!
//! shortcut: that is quadratic in the length of a read, and good to some thousands of bases; the
//! rope is the answer for longer ones.

const BLOCK: usize = 64;
const COPY: usize = 32;

/// Symbols from 0 to 4, `$ACGT`, a byte each, and room behind them to copy whole blocks into.
#[derive(Default)]
struct Rows {
    len: usize,
    bytes: Vec<u8>,
}

impl Rows {
    /// Empty, and with room for so many.
    fn reset(&mut self, room: usize) {
        self.len = 0;
        if self.bytes.len() < room + 2 * BLOCK {
            self.bytes.resize(room + room / 2 + 2 * BLOCK, 0);
        }
    }

    /// Adds `n` symbols of `from`, from `at` on.
    #[inline]
    fn push_from(&mut self, from: &Rows, at: usize, n: usize) {
        for some in (0..n).step_by(COPY) {
            let (to, from) = (&mut self.bytes[self.len + some..], &from.bytes[at + some..]);
            to[..COPY].copy_from_slice(&from[..COPY]);
        }
        self.len += n;
    }

    #[inline]
    fn push_run(&mut self, symbol: u8, n: usize) {
        if n == 1 {
            self.bytes[self.len] = symbol;
        } else {
            self.bytes[self.len..self.len + n].fill(symbol);
        }
        self.len += n;
    }
}

/// How many of a symbol are in the first `n` places of a block.
#[inline]
fn count(block: &[u8; BLOCK], symbol: u8, n: usize) -> usize {
    let mut found = 0u8;
    for (at, held) in block.iter().enumerate() {
        found += u8::from(*held == symbol) & u8::from((at as u8) < n as u8);
    }
    usize::from(found)
}

/// How many of each symbol are before a block, which only moves on.
#[derive(Default)]
struct Count {
    block: usize,
    before: [usize; 5],
}

impl Count {
    /// The count of a symbol in all there is.
    #[inline]
    fn of(&mut self, rows: &Rows, symbol: usize) -> usize {
        let block = |at: usize| -> &[u8; BLOCK] {
            let bytes = &rows.bytes[at * BLOCK..(at + 1) * BLOCK];
            bytes.try_into().expect("a block")
        };
        while (self.block + 1) * BLOCK <= rows.len {
            for (symbol, before) in self.before.iter_mut().enumerate() {
                *before += count(block(self.block), symbol as u8, BLOCK);
            }
            self.block += 1;
        }
        self.before[symbol] + count(block(self.block), symbol as u8, rows.len % BLOCK)
    }
}

/// `triple64_t`, a string on its way in: how many rows of its bucket come before its next one, its
/// symbol there, and where the one after is. No row is there already that ends as it does, so C's
/// `l` and `u` are one.
#[derive(Clone, Copy, Default)]
struct Entry {
    rows: usize,
    symbol: u8,
    next: usize,
}

/// The rows of the BWT whose suffixes start with one symbol.
#[derive(Default)]
struct Bucket {
    rows: Rows,
    counts: [usize; 5],
}

/// `mr_insert_multi_aux`: the next symbol of each string, in the order of what follows them.
fn insert_column(bucket: &mut Bucket, entries: &mut [Entry], s: &[u8], spare: &mut Rows) {
    let old = &bucket.rows;
    spare.reset(old.len + entries.len());
    let (mut taken, mut count) = (0, Count::default());
    let mut rest = entries;
    while let Some(first) = rest.first() {
        let at = first.rows;
        let copied = at - spare.len;
        spare.push_from(old, taken, copied);
        taken += copied;
        // These are the same from here on, and go by the order of the reverse complement.
        let same = rest.iter().take_while(|entry| entry.rows == at).count();
        let (group, others) = rest.split_at_mut(same);
        rest = others;
        for entry in group.iter_mut() {
            entry.symbol = s[entry.next];
            entry.next += 1;
            bucket.counts[entry.symbol as usize] += 1;
        }
        if let [entry] = group {
            entry.rows = count.of(spare, entry.symbol as usize);
            spare.push_run(entry.symbol, 1);
            continue;
        }
        let mut held = [0usize; 5];
        for entry in group.iter() {
            held[entry.symbol as usize] += 1;
        }
        let mut before = [0usize; 5];
        for symbol in [0, 4, 3, 2, 1] {
            if held[symbol] != 0 {
                before[symbol] = count.of(spare, symbol);
                spare.push_run(symbol as u8, held[symbol]);
            }
        }
        for entry in group {
            entry.rows = before[entry.symbol as usize];
        }
    }
    spare.push_from(old, taken, old.len - taken);
    std::mem::swap(&mut bucket.rows, spare);
}

/// `mr_insert_multi` under `MR_SO_RCLO` of strings that each end in a 0: they end up in reverse
/// complement lexicographic order, not in the order they were given.
pub(crate) fn bwt(s: &[u8]) -> Vec<u8> {
    c_assert!(
        s.last() == Some(&0),
        "mr_insert_multi: len > 0 && s[len-1] == 0"
    );
    let mut entries: Vec<Entry> = Vec::new();
    let mut start = 0;
    for (at, _) in s.iter().enumerate().filter(|(_, symbol)| **symbol == 0) {
        entries.push(Entry {
            next: start,
            ..Entry::default()
        });
        start = at + 1;
    }
    let mut buckets: [Bucket; 5] = Default::default();
    let mut spare = Rows::default();
    // The first, which is the last, column.
    insert_column(&mut buckets[0], &mut entries, s, &mut spare);
    let mut sorted: Vec<Entry> = Vec::new();
    loop {
        // Those that have come to their 0 are in.
        entries.retain(|entry| entry.symbol != 0);
        if entries.is_empty() {
            break;
        }
        let mut ends = [0usize; 5];
        for entry in &entries {
            ends[entry.symbol as usize] += 1;
        }
        for symbol in 1..5 {
            ends[symbol] += ends[symbol - 1];
        }
        let mut places = [0, ends[0], ends[1], ends[2], ends[3]];
        sorted.clear();
        sorted.resize(entries.len(), Entry::default());
        for entry in &entries {
            let place = &mut places[entry.symbol as usize];
            sorted[*place] = *entry;
            *place += 1;
        }
        let mut ahead = [0usize; 5];
        for symbol in 1..5 {
            for (ahead, count) in ahead.iter_mut().zip(buckets[symbol - 1].counts) {
                *ahead += count;
            }
            let its = &mut sorted[ends[symbol - 1]..ends[symbol]];
            if !its.is_empty() {
                insert_column(&mut buckets[symbol], its, s, &mut spare);
            }
            // The rows of the buckets ahead, which have this column by now.
            for entry in its {
                entry.rows += ahead[entry.symbol as usize];
            }
        }
        std::mem::swap(&mut entries, &mut sorted);
    }
    let rows = |bucket: &Bucket| bucket.rows.bytes[..bucket.rows.len].to_vec();
    buckets.iter().flat_map(rows).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every suffix sorted, one that is the same in two strings by the symbols before it.
    #[test]
    fn the_columns_give_the_bwt_of_the_sorted_suffixes() {
        let mut state = 7u32;
        let mut strings: Vec<Vec<u8>> = (0..120)
            .map(|i| {
                let mut string: Vec<u8> = (0..i % 41)
                    .map(|_| {
                        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                        1 + (state >> 16) as u8 % if i % 3 == 0 { 2 } else { 4 }
                    })
                    .collect();
                string.push(0);
                string
            })
            .collect();
        strings.extend_from_within(20..60);
        strings.push([&[3; 200][..], &[0]].concat());

        // A string is given from its end: row by row, what is left of it and what stands before.
        let complement = |symbol: u8| if symbol == 0 { 0 } else { 5 - symbol };
        let mut rows: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        for string in &strings {
            for at in 0..string.len() {
                let suffix = string[..at].iter().rev().copied().chain([0]).collect();
                rows.push((
                    suffix,
                    string[at..].iter().copied().map(complement).collect(),
                ));
            }
        }
        rows.sort();
        let expected: Vec<u8> = rows
            .iter()
            .map(|(_, before)| complement(before[0]))
            .collect();
        assert_eq!(bwt(&strings.concat()), expected);
    }
}
