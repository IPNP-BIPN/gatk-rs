//! `HopscotchCollection` (GATK 4.6.2.0), whose iteration order is what a tool writes.
//!
//! The Spark SV and PathSeq tools collect k-mers through this table and print them in the order it
//! gives them, so its layout is part of the output: bucket by bucket from the first chain head,
//! each chain in link order, and where an entry lands depends on everything inserted before it.
//!
//! # The index survives the resize that invalidates it
//!
//! ```java
//! final int bucketIndex = hashToIndex(toKey().apply(entry));
//! try {
//!     return insert(entry, bucketIndex, collision);
//! } catch ( final IllegalStateException ise ) {
//!     resize();
//!     return insert(entry, bucketIndex, collision);
//! }
//! ```
//!
//! A failed hopscotch resizes and retries with the bucket computed for the OLD capacity, so the
//! entry heads a chain it does not hash to and `find` will not see it. A failed attempt also leaves
//! the moves it made behind. Both are kept here, since both change what is iterated.
//!
//! When such an entry must later be evicted, the reference looks for it in the chain it hashes to,
//! where it is not, and `linkIntoChain` never returns: `FindBadGenomicKmersSpark` ends on no
//! reference of a chromosome's size. That is [`HopscotchFailed::Endless`] here, and a caller with
//! an answer to give then starts again with [`Hopscotch::finding_the_bucket_again`], the table of
//! broadinstitute/gatk#9592, whose layout differs from the reference's only where the reference has
//! misplaced an entry.
//!
//! # A status byte is a Java byte
//!
//! The high bit marks a chain head and the low seven the offset to the next link, and `+=` on a
//! `byte` truncates. Hence `i8` and wrapping arithmetic throughout.
//!
//! # A table the size of the reference
//!
//! `KmerCleaner` asks for a table from twice the reference over the partition count, narrowed to an
//! `int`, whatever will go in it. The reference's cost is the arrays, four bytes of reference and a
//! status byte a bucket, which its heap holds or does not. Here the entries live elsewhere and a
//! bucket holds a number with 0 for empty, so the two arrays are zeroed pages that only what is
//! touched ever occupies. Entries that few are on a page each, though, so a caller that knows them
//! beforehand asks for [`Hopscotch::for_these`], which leaves the empty buckets out. At the top of
//! the legal sizes `bucket + offset` passes `Integer.MAX_VALUE` and comes back negative, which
//! [`Hopscotch::index`] does as Java does.

/// `SetSizeUtils.legalSizes`.
const LEGAL_SIZES: [i32; 47] = [
    251, 359, 509, 719, 1021, 1447, 2039, 2887, 4093, 5791, 8191, 11579, 16381, 23167, 32749,
    46337, 65521, 92681, 131071, 185363, 262139, 370723, 524287, 741431, 1048573, 1482907, 2097143,
    2965819, 4194301, 5931641, 8388593, 11863279, 16777213, 23726561, 33554393, 47453111, 67108859,
    94906249, 134217689, 189812507, 268435399, 379625047, 536870909, 759250111, 1073741789,
    1518500213, 2147483629,
];

const LOAD_FACTOR: f64 = 0.85;
const SPREADER: i32 = 241;

/// An entry's `toKey().apply(entry).hashCode()` and `entryCollides()`.
pub trait HopscotchEntry: Clone {
    fn key_hash(&self) -> i32;
    fn collides(&self, other: &Self) -> bool;
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HopscotchFailed {
    /// `IllegalStateException` out of a resize that could not place what it already held.
    State(String),
    /// The reference does not return from here.
    Endless,
}

impl HopscotchFailed {
    pub fn message(self) -> String {
        match self {
            HopscotchFailed::State(message) => message,
            HopscotchFailed::Endless => "GATK's hash table never returns from this insertion \
                                         (broadinstitute/gatk#9592). This message is the port's \
                                         own and not GATK's."
                .to_string(),
        }
    }
}

pub struct Hopscotch<T: HopscotchEntry> {
    /// The capacity it was made with, which [`clear`](Self::clear) goes back to.
    initial: i32,
    capacity: i32,
    size: i32,
    /// One more than the entry's place in `entries`, and 0 for an empty bucket; then its hash, for
    /// which no chain is then followed into `entries`.
    buckets: Vec<(u32, i32)>,
    /// A bit per bucket, set when it holds something: a table fills to the last bucket before it
    /// grows, and the search for an empty one is then most of an insertion.
    occupied: Vec<u64>,
    status: Vec<i8>,
    entries: Vec<Option<T>>,
    free: Vec<u32>,
    find_again: bool,
    /// Of [`for_these`](Self::for_these), where the buckets that are left are.
    kept: Option<Kept>,
    /// The arrays of the size before this one, for the next.
    spare: (Vec<(u32, i32)>, Vec<u64>, Vec<i8>),
}

/// The buckets of a table that can come to hold something: runs of them, in order.
struct Kept {
    /// The capacity of the table they are of.
    capacity: i32,
    /// Where each run starts, there and here.
    runs: Vec<(i32, i32)>,
    /// The first run to look at for each of as many equal parts of the table.
    first: Vec<u32>,
}

impl Kept {
    /// The runs that the buckets the hashes go to fill, each next to an empty bucket, and how many
    /// buckets that is. None if there is one that an offset does not cross, that goes around the
    /// end, or if there is little to leave out.
    fn new(capacity: i32, hashes: impl Iterator<Item = i32>) -> Option<(Kept, i32)> {
        let mut homes: Vec<i32> = hashes.map(|hash| spread(hash, capacity)).collect();
        if homes.is_empty() || homes.len() > capacity as usize / 16 {
            return None;
        }
        homes.sort_unstable();
        let mut runs: Vec<(i32, i32)> = Vec::with_capacity(homes.len());
        // The bucket after the run there is, there and here.
        let (mut end, mut size) = (0, -1);
        for home in homes {
            if runs.is_empty() || home > end {
                size += 1;
                runs.push((home, size));
                end = home;
            }
            end += 1;
            size += 1;
            if end - runs.last().expect("a run").0 > i32::from(i8::MAX) || end >= capacity - 1 {
                return None;
            }
        }
        let mut first = vec![0; runs.len()];
        for (run, (start, _)) in runs.iter().enumerate().rev() {
            first[Self::part(*start, capacity, runs.len())] = run as u32;
        }
        // A part with no start in it goes on with the run before.
        for part in 1..first.len() {
            if first[part] == 0 {
                first[part] = first[part - 1];
            }
        }
        Some((
            Kept {
                capacity,
                runs,
                first,
            },
            // The search for what to move goes back as far as an offset does, around the end once.
            (size + 1).max(i32::from(i8::MAX) + 1),
        ))
    }

    fn part(bucket: i32, capacity: i32, parts: usize) -> usize {
        (bucket as u64 * parts as u64 / capacity as u64) as usize
    }

    fn bucket(&self, hash: i32) -> i32 {
        let bucket = spread(hash, self.capacity);
        let part = Self::part(bucket, self.capacity, self.runs.len());
        let first = (self.first[part] as usize).saturating_sub(1);
        let run = (self.runs[first..].iter())
            .take_while(|(start, _)| *start <= bucket)
            .last();
        let (there, here) = run.expect("a hash the table was made for");
        here + (bucket - there)
    }
}

/// `hashToIndex`.
fn spread(hash: i32, capacity: i32) -> i32 {
    let result = SPREADER.wrapping_mul(hash) % capacity;
    if result < 0 {
        result + capacity
    } else {
        result
    }
}

impl<T: HopscotchEntry> Hopscotch<T> {
    /// [`new`](Self::new), for entries whose hashes are among these and no others, which it gives
    /// back in the same order. An entry goes to the first empty bucket after its own, and what
    /// moves stays between the two. So what a bucket has come to is one run with those around it,
    /// and the empty ones between two runs can go, but for one.
    pub fn for_these(capacity: i32, hashes: impl Iterator<Item = i32>) -> Hopscotch<T> {
        match Kept::new(compute_capacity(capacity), hashes) {
            Some((kept, size)) => Hopscotch {
                kept: Some(kept),
                ..Hopscotch::of_size(size)
            },
            None => Hopscotch::new(capacity),
        }
    }

    /// `new HopscotchCollection(capacity)`, through `computeCapacity`.
    pub fn new(capacity: i32) -> Hopscotch<T> {
        Hopscotch::of_size(compute_capacity(capacity))
    }

    fn of_size(capacity: i32) -> Hopscotch<T> {
        Hopscotch {
            initial: capacity,
            capacity,
            size: 0,
            buckets: vec![(0, 0); capacity as usize],
            occupied: empty_bits(Vec::new(), capacity),
            status: vec![0; capacity as usize],
            entries: Vec::new(),
            free: Vec::new(),
            find_again: false,
            kept: None,
            spare: Default::default(),
        }
    }

    /// The table as it was made, in the memory it has grown into.
    pub fn clear(&mut self) {
        self.spare = self.take_arrays(self.initial);
        self.size = 0;
        self.entries.clear();
        self.free.clear();
    }

    /// Empty arrays for a capacity, in the place of those there are, which come back.
    fn take_arrays(&mut self, capacity: i32) -> (Vec<(u32, i32)>, Vec<u64>, Vec<i8>) {
        let (buckets, occupied, status) = std::mem::take(&mut self.spare);
        self.capacity = capacity;
        (
            std::mem::replace(&mut self.buckets, zeroed(buckets, capacity as usize)),
            std::mem::replace(&mut self.occupied, empty_bits(occupied, capacity)),
            std::mem::replace(&mut self.status, zeroed(status, capacity as usize)),
        )
    }

    /// The table that, after a resize, retries in the bucket the entry now hashes to.
    pub fn finding_the_bucket_again(mut self) -> Hopscotch<T> {
        self.find_again = true;
        self
    }

    fn entry(&self, bucket: i32) -> Option<&T> {
        match self.buckets[bucket as usize] {
            (0, _) => None,
            (held, _) => self.entries[held as usize - 1].as_ref(),
        }
    }

    /// The entry a bucket holds, if it has this hash.
    fn entry_of(&self, bucket: i32, hash: i32) -> Option<&T> {
        (self.buckets[bucket as usize].1 == hash)
            .then(|| self.entry(bucket))
            .flatten()
    }

    fn is_empty_bucket(&self, bucket: i32) -> bool {
        self.buckets[bucket as usize].0 == 0
    }

    /// Put the entry `held` numbers, or 0 for none, in a bucket, with its hash.
    fn set(&mut self, bucket: i32, held: (u32, i32)) {
        let (word, bit) = (bucket as usize / 64, 1u64 << (bucket % 64));
        if held.0 == 0 {
            self.occupied[word] &= !bit;
        } else {
            self.occupied[word] |= bit;
        }
        self.buckets[bucket as usize] = held;
    }

    /// An entry, under the number a bucket will hold it by.
    fn store(&mut self, entry: T) -> (u32, i32) {
        let hash = entry.key_hash();
        match self.free.pop() {
            Some(held) => {
                self.entries[held as usize - 1] = Some(entry);
                (held, hash)
            }
            None => {
                self.entries.push(Some(entry));
                (self.entries.len() as u32, hash)
            }
        }
    }

    fn release(&mut self, held: u32) {
        self.entries[held as usize - 1] = None;
        self.free.push(held);
    }

    /// Move what a bucket holds to another, which leaves it empty.
    fn shift(&mut self, to: i32, from: i32) {
        let held = self.buckets[from as usize];
        self.set(from, (0, 0));
        self.set(to, held);
    }

    pub fn len(&self) -> usize {
        self.size as usize
    }

    pub fn is_empty(&self) -> bool {
        self.size == 0
    }

    pub fn capacity(&self) -> i32 {
        self.capacity
    }

    /// `add`: false when an entry that collides was already there.
    pub fn add(&mut self, entry: T) -> Result<bool, HopscotchFailed> {
        self.add_testing(entry, true)
    }

    /// `add` of an entry [`find_mut`](Self::find_mut) has just not found.
    pub fn add_absent(&mut self, entry: T) -> Result<bool, HopscotchFailed> {
        self.add_testing(entry, false)
    }

    fn add_testing(&mut self, entry: T, mut test: bool) -> Result<bool, HopscotchFailed> {
        if self.size == self.capacity {
            self.resize()?;
            // A resize puts back in its chain an entry that an earlier one had misplaced.
            test = true;
        }
        let held = self.store(entry);
        let hash = held.1;
        let bucket = self.hash_to_index(hash);
        let added = match self.insert(held, bucket, test) {
            Err(HopscotchFailed::State(_)) => match self.resize() {
                Ok(()) if self.find_again => self.insert(held, self.hash_to_index(hash), true),
                Ok(()) => self.insert(held, bucket, true),
                Err(failed) => Err(failed),
            },
            added => added,
        };
        if !matches!(added, Ok(true)) {
            self.release(held.0);
        }
        added
    }

    /// `find`: the chain the key hashes to, and no other.
    pub fn find_mut(&mut self, hash: i32, matches: impl Fn(&T) -> bool) -> Option<&mut T> {
        let mut bucket = self.hash_to_index(hash);
        if !self.is_chain_head(bucket) {
            return None;
        }
        loop {
            if self.entry_of(bucket, hash).is_some_and(&matches) {
                let held = self.buckets[bucket as usize].0 as usize;
                return self.entries[held - 1].as_mut();
            }
            let offset = self.offset(bucket);
            if offset == 0 {
                return None;
            }
            bucket = self.index(bucket, offset);
        }
    }

    /// `iterator`: every chain from its head, heads in bucket order.
    pub fn iter(&self) -> impl Iterator<Item = &T> + '_ {
        let next = |bucket: &i32| {
            let offset = self.offset(*bucket);
            (offset != 0).then(|| self.index(*bucket, offset))
        };
        (0..self.capacity)
            .filter(|bucket| self.is_chain_head(*bucket))
            .flat_map(move |head| std::iter::successors(Some(head), next))
            .filter_map(|bucket| self.entry(bucket))
    }

    /// `contains`, of whatever is in the bucket for this hash.
    pub fn contains(&self, hash: i32, matches: impl Fn(&T) -> bool) -> bool {
        let mut bucket = self.hash_to_index(hash);
        if !self.is_chain_head(bucket) {
            return false;
        }
        loop {
            if self.entry_of(bucket, hash).is_some_and(&matches) {
                return true;
            }
            let offset = self.offset(bucket);
            if offset == 0 {
                return false;
            }
            bucket = self.index(bucket, offset);
        }
    }

    /// `findEach`: what the chain holds of a key, in link order.
    pub fn find_each(&self, hash: i32, matches: impl Fn(&T) -> bool) -> Vec<&T> {
        let mut found = Vec::new();
        let mut bucket = self.hash_to_index(hash);
        if !self.is_chain_head(bucket) {
            return found;
        }
        loop {
            found.extend(self.entry_of(bucket, hash).filter(|entry| matches(entry)));
            let offset = self.offset(bucket);
            if offset == 0 {
                return found;
            }
            bucket = self.index(bucket, offset);
        }
    }

    /// `removeEach`, an `ElementIterator` removing all it finds: a removal moves the chain's last
    /// entry into the hole, so the walk backs up to look at what arrived there.
    pub fn remove_each(&mut self, hash: i32, matches: impl Fn(&T) -> bool) -> bool {
        const NONE: i32 = -1;
        let bucket = self.hash_to_index(hash);
        if !self.is_chain_head(bucket) {
            return false;
        }
        let mut current = bucket;
        let mut previous = NONE;
        let advance = |table: &Self, current: &mut i32, previous: &mut i32| loop {
            let offset = table.offset(*current);
            if offset == 0 {
                *current = NONE;
                return;
            }
            *previous = *current;
            *current = table.index(*current, offset);
            if matches(table.entry(*current).expect("a link")) {
                return;
            }
        };
        if !matches(self.entry(current).expect("a head")) {
            advance(self, &mut current, &mut previous);
        }
        let mut removed = false;
        while current != NONE {
            let (remove_at, remove_previous) = (current, previous);
            advance(self, &mut current, &mut previous);
            self.remove_at_index(remove_at, remove_previous);
            if !self.is_empty_bucket(remove_at) {
                current = remove_at;
                previous = remove_previous;
            }
            if current != NONE && !matches(self.entry(current).expect("a link")) {
                advance(self, &mut current, &mut previous);
            }
            removed = true;
        }
        removed
    }

    /// `Collection.removeIf`, through `CompleteIterator`.
    pub fn remove_if(&mut self, doomed: impl Fn(&T) -> bool) {
        const NONE: i32 = -1;
        let mut head = NONE;
        let mut current = NONE;
        let mut previous = NONE;
        let next_head = |table: &Self, head: &mut i32, current: &mut i32, previous: &mut i32| {
            *head += 1;
            while *head < table.capacity {
                if table.is_chain_head(*head) {
                    *current = *head;
                    *previous = NONE;
                    return;
                }
                *head += 1;
            }
            *head = NONE;
        };
        next_head(self, &mut head, &mut current, &mut previous);
        while head != NONE {
            let (remove_at, remove_previous) = (current, previous);
            let offset = self.offset(current);
            if offset == 0 {
                next_head(self, &mut head, &mut current, &mut previous);
            } else {
                previous = current;
                current = self.index(current, offset);
            }
            if doomed(self.entry(remove_at).expect("a link")) {
                self.remove_at_index(remove_at, remove_previous);
                if !self.is_empty_bucket(remove_at) {
                    current = remove_at;
                    previous = remove_previous;
                }
            }
        }
    }

    /// `removeAtIndex`.
    fn remove_at_index(&mut self, bucket: i32, predecessor: i32) {
        let offset = self.offset(bucket);
        self.release(self.buckets[bucket as usize].0);
        if offset == 0 {
            self.set(bucket, (0, 0));
            self.status[bucket as usize] = 0;
            if predecessor != -1 {
                let offset = self.offset(predecessor);
                self.add_status(predecessor, -offset);
            }
        } else {
            let mut previous = bucket;
            let mut next = self.index(previous, offset);
            loop {
                let offset_to_next = self.offset(next);
                if offset_to_next == 0 {
                    break;
                }
                previous = next;
                next = self.index(next, offset_to_next);
            }
            self.shift(bucket, next);
            let offset = self.offset(previous);
            self.add_status(previous, -offset);
        }
        self.size -= 1;
    }

    fn hash_to_index(&self, hash: i32) -> i32 {
        match &self.kept {
            None => spread(hash, self.capacity),
            Some(kept) => kept.bucket(hash),
        }
    }

    /// `insert`, of an entry already stored under `held`, which comes with its hash.
    fn insert(
        &mut self,
        held: (u32, i32),
        bucket: i32,
        test: bool,
    ) -> Result<bool, HopscotchFailed> {
        if !self.is_empty_bucket(bucket) && !self.is_chain_head(bucket) {
            self.evict(bucket)?;
        }
        if self.is_empty_bucket(bucket) {
            self.set(bucket, held);
            self.status[bucket as usize] = i8::MIN;
            self.size += 1;
            return Ok(true);
        }
        let mut end_of_chain = bucket;
        loop {
            if test {
                let entry = self.entries[held.0 as usize - 1].as_ref().expect("stored");
                if self
                    .entry_of(end_of_chain, held.1)
                    .is_some_and(|in_chain| in_chain.collides(entry))
                {
                    return Ok(false);
                }
            }
            let offset = self.offset(end_of_chain);
            if offset == 0 {
                break;
            }
            end_of_chain = self.index(end_of_chain, offset);
        }
        let empty = self.insert_into_chain(bucket, end_of_chain)?;
        self.set(empty, held);
        self.size += 1;
        Ok(true)
    }

    fn insert_into_chain(
        &mut self,
        bucket: i32,
        end_of_chain: i32,
    ) -> Result<i32, HopscotchFailed> {
        let offset_to_end = self.index_diff(bucket, end_of_chain);
        let mut empty = self.find_empty_bucket(bucket);
        let max_offset = offset_to_end + i8::MAX as i32;
        let mut offset_to_empty;
        loop {
            offset_to_empty = self.index_diff(bucket, empty);
            if offset_to_empty <= max_offset {
                break;
            }
            empty = self.hopscotch(bucket, empty)?;
        }
        if offset_to_empty > offset_to_end {
            self.add_status(end_of_chain, offset_to_empty - offset_to_end);
        } else {
            self.link_into_chain(bucket, empty)?;
        }
        Ok(empty)
    }

    fn link_into_chain(&mut self, bucket: i32, empty: i32) -> Result<(), HopscotchFailed> {
        let mut offset_to_empty = self.index_diff(bucket, empty);
        let mut at = bucket;
        let mut offset;
        loop {
            offset = self.offset(at);
            if offset >= offset_to_empty {
                break;
            }
            if offset == 0 {
                return Err(HopscotchFailed::Endless);
            }
            at = self.index(at, offset);
            offset_to_empty -= offset;
        }
        offset -= offset_to_empty;
        self.add_status(at, -offset);
        self.status[empty as usize] = offset as i8;
        Ok(())
    }

    fn evict(&mut self, to_evict: i32) -> Result<(), HopscotchFailed> {
        let (_, hash) = self.buckets[to_evict as usize];
        let bucket = self.hash_to_index(hash);
        let offset_to_evictee = self.index_diff(bucket, to_evict);
        let mut empty = self.find_empty_bucket(bucket);
        let mut from = bucket;
        loop {
            while self.index_diff(bucket, empty) > offset_to_evictee {
                empty = self.hopscotch(from, empty)?;
            }
            if empty == to_evict {
                return Ok(());
            }
            from = empty;
            self.link_into_chain(bucket, empty)?;
            let mut previous = bucket;
            let mut offset_to_next = self.offset(previous);
            let mut next = self.index(previous, offset_to_next);
            loop {
                offset_to_next = self.offset(next);
                if offset_to_next == 0 {
                    break;
                }
                previous = next;
                next = self.index(next, offset_to_next);
            }
            self.shift(empty, next);
            self.status[next as usize] = 0;
            let offset = self.offset(previous);
            self.add_status(previous, -offset);
            empty = next;
        }
    }

    /// The first empty bucket after `bucket`, around the end; the bits past the capacity in the
    /// last word are set from the start.
    fn find_empty_bucket(&self, bucket: i32) -> i32 {
        let from = self.index(bucket, 1) as usize;
        let mut word = from / 64;
        let mut empty = !self.occupied[word] & (u64::MAX << (from % 64));
        while empty == 0 {
            word += 1;
            if word == self.occupied.len() {
                word = 0;
            }
            empty = !self.occupied[word];
        }
        (word * 64) as i32 + empty.trailing_zeros() as i32
    }

    fn is_chain_head(&self, bucket: i32) -> bool {
        self.status[bucket as usize] < 0
    }

    fn offset(&self, bucket: i32) -> i32 {
        (self.status[bucket as usize] & i8::MAX) as i32
    }

    /// `status[bucket] += delta`, a compound assignment on a byte.
    fn add_status(&mut self, bucket: i32, delta: i32) {
        let status = &mut self.status[bucket as usize];
        *status = (*status as i32).wrapping_add(delta) as i8;
    }

    /// `getIndex`, whose sum is an `int`.
    fn index(&self, bucket: i32, offset: i32) -> i32 {
        let result = bucket.wrapping_add(offset);
        if result >= self.capacity {
            result - self.capacity
        } else if result < 0 {
            result + self.capacity
        } else {
            result
        }
    }

    fn index_diff(&self, first: i32, second: i32) -> i32 {
        let result = second - first;
        if result < 0 {
            result + self.capacity
        } else {
            result
        }
    }

    fn hopscotch(&mut self, from: i32, empty: i32) -> Result<i32, HopscotchFailed> {
        let from_to_empty = self.index_diff(from, empty);
        let mut offset_to_empty = self.first_that_may_move(from_to_empty, empty);
        while offset_to_empty > 1 {
            let bucket = self.index(empty, -offset_to_empty);
            let in_bucket = self.offset(bucket);
            if in_bucket != 0
                && in_bucket < offset_to_empty
                && offset_to_empty - in_bucket < from_to_empty
            {
                let to_move = self.index(bucket, in_bucket);
                self.relocate(bucket, to_move, empty);
                return Ok(to_move);
            }
            offset_to_empty -= 1;
        }
        Err(HopscotchFailed::State(format!(
            "Hopscotching failed at load factor {}",
            self.size as f64 / self.capacity as f64
        )))
    }

    /// The first offset, from 127 down, that [`hopscotch`](Self::hopscotch) need look at: over the
    /// status bytes sixteen at a time, where they lie together.
    fn first_that_may_move(&self, from_to_empty: i32, empty: i32) -> i32 {
        const WINDOW: i32 = i8::MAX as i32;
        let Some(start) = (empty - WINDOW).try_into().ok() else {
            return WINDOW;
        };
        let start: usize = start;
        let closest = from_to_empty.min(WINDOW + 1) as u8;
        let mut offset = WINDOW;
        for block in self.status[start..empty as usize].as_chunks::<16>().0 {
            let mut found = false;
            for (at, status) in block.iter().enumerate() {
                let link = (status & i8::MAX) as u8;
                // What the link leaves of the way to the empty bucket; past 127, it goes beyond it.
                let left = (offset as u8 - at as u8).wrapping_sub(link);
                found |= (link != 0) & (left != 0) & (left < closest);
            }
            if found {
                return offset;
            }
            offset -= 16;
        }
        offset
    }

    /// `move`, a keyword here.
    fn relocate(&mut self, predecessor: i32, to_move: i32, empty: i32) {
        let mut predecessor = predecessor;
        let mut to_empty = self.index_diff(to_move, empty);
        let mut next_offset = self.offset(to_move);
        if next_offset == 0 || next_offset > to_empty {
            self.add_status(predecessor, to_empty);
        } else {
            self.add_status(predecessor, next_offset);
            to_empty -= next_offset;
            predecessor = self.index(to_move, next_offset);
            loop {
                next_offset = self.offset(predecessor);
                if next_offset == 0 || next_offset >= to_empty {
                    break;
                }
                to_empty -= next_offset;
                predecessor = self.index(predecessor, next_offset);
            }
            self.status[predecessor as usize] = to_empty as i8;
        }
        if next_offset != 0 {
            self.status[empty as usize] = (next_offset - to_empty) as i8;
        }
        self.shift(empty, to_move);
        self.status[to_move as usize] = 0;
    }

    fn resize(&mut self) -> Result<(), HopscotchFailed> {
        assert!(self.kept.is_none(), "an entry the table was not made for");
        let old_capacity = self.capacity;
        let old_size = self.size;
        let new_capacity = legal_size_above(old_capacity);
        let (old_buckets, old_occupied, old_status) = self.take_arrays(new_capacity);
        self.size = 0;
        // Not in bucket order: a stride of 127 around the old table.
        let mut index = 0;
        loop {
            let held = old_buckets[index as usize];
            if held.0 != 0 {
                let bucket = self.hash_to_index(held.1);
                if let Err(failed) = self.insert(held, bucket, false) {
                    if failed == HopscotchFailed::Endless {
                        return Err(failed);
                    }
                    self.capacity = old_capacity;
                    self.size = old_size;
                    self.buckets = old_buckets;
                    self.occupied = old_occupied;
                    self.status = old_status;
                    return Err(HopscotchFailed::State(format!(
                        "Hopscotching failed at load factor {}, and resizing didn't help.",
                        self.size as f64 / self.capacity as f64
                    )));
                }
            }
            index = ((index as i64 + 127) % old_capacity as i64) as i32;
            if index == 0 {
                break;
            }
        }
        self.spare = (old_buckets, old_occupied, old_status);
        Ok(())
    }
}

/// So many zeros, in the memory of `spare` if it has enough.
fn zeroed<T: Copy + Default>(mut spare: Vec<T>, length: usize) -> Vec<T> {
    if spare.capacity() < length {
        return vec![T::default(); length];
    }
    spare.clear();
    spare.resize(length, T::default());
    spare
}

/// The occupancy of an empty table: no bit set but those past its last bucket.
fn empty_bits(spare: Vec<u64>, capacity: i32) -> Vec<u64> {
    let mut bits = zeroed(spare, (capacity as usize).div_ceil(64));
    if let (Some(last), over @ 1..) = (bits.last_mut(), capacity % 64) {
        *last = u64::MAX << over;
    }
    bits
}

/// `computeCapacity`: the first legal size at or above `size / LOAD_FACTOR`.
fn compute_capacity(size: i32) -> i32 {
    if (size as f64) < LOAD_FACTOR * i32::MAX as f64 {
        let augmented = (size as f64 / LOAD_FACTOR) as i32;
        for legal in LEGAL_SIZES {
            if legal >= augmented {
                return legal;
            }
        }
    }
    LEGAL_SIZES[LEGAL_SIZES.len() - 1]
}

/// `SetSizeUtils.getLegalSizeAbove`, strictly above.
fn legal_size_above(elements: i32) -> i32 {
    LEGAL_SIZES
        .into_iter()
        .find(|&legal| legal > elements)
        .expect("no legal size large enough")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Clone, PartialEq, Debug)]
    struct Key(i32);

    impl HopscotchEntry for Key {
        fn key_hash(&self) -> i32 {
            self.0
        }
        fn collides(&self, other: &Self) -> bool {
            self == other
        }
    }

    #[test]
    fn a_capacity_is_a_legal_size_above_the_load_factor() {
        // 208 / 0.85 is 244; the first legal size at or above it.
        assert_eq!(Hopscotch::<Key>::new(208).capacity(), 251);
        assert_eq!(Hopscotch::<Key>::new(0).capacity(), 251);
    }

    /// 20000 pseudo-random keys reach a failed hopscotch, whose misplaced entry the reference then
    /// evicts for ever; finding the bucket again holds each key once, where it can be found.
    #[test]
    fn a_misplaced_entry_is_endless_and_a_found_one_is_not() {
        let keys = |count: i32| {
            (1..=count).map(|key| key.wrapping_mul(0x9E37_79B1u32 as i32) ^ (key << 7))
        };
        let mut endless = Hopscotch::new(0);
        assert_eq!(
            keys(20_000).find_map(|key| endless.add(Key(key)).err()),
            Some(HopscotchFailed::Endless)
        );
        let mut table = Hopscotch::new(0).finding_the_bucket_again();
        for key in keys(20_000) {
            assert_eq!(table.add(Key(key)), Ok(true));
        }
        for key in keys(20_000) {
            assert_eq!(table.find_each(key, |held| held.0 == key).len(), 1);
        }
    }

    #[test]
    fn it_grows_and_holds_everything_once() {
        let mut table = Hopscotch::new(0);
        for value in 0..5000i32 {
            assert_eq!(table.add(Key(value.wrapping_mul(31))), Ok(true));
        }
        assert_eq!(table.add(Key(31)), Ok(false));
        assert_eq!(table.len(), 5000);
        let mut seen: Vec<i32> = table.iter().map(|key| key.0).collect();
        seen.sort_unstable();
        assert_eq!(seen, (0..5000).map(|v: i32| v * 31).collect::<Vec<_>>());
    }

    /// The entries are close to each other, so that they take each other's buckets.
    #[test]
    fn a_table_for_some_entries_gives_them_as_the_whole_one_does() {
        let mut state = 5u32;
        let mut random = |below: i32| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            (state >> 8) as i32 % below
        };
        // Many of a few, whose buckets are fewer than an offset can cross.
        let few = (0..200).map(|clusters| (9_000, clusters % 4 + 1));
        for (size, clusters) in few.chain([(9_000, 45), (60_000, 300), (300_000, 1_500)]) {
            let mut whole = Hopscotch::new(size);
            let capacity = whole.capacity();
            // The hash that goes to bucket 1.
            let one = (1..capacity).find(|hash| spread(*hash, capacity) == 1);
            let one = i64::from(one.expect("a prime capacity"));
            let mut keys: Vec<i32> = Vec::new();
            for _ in 0..clusters {
                let near = random(capacity - 200);
                for _ in 0..random(9) + 1 {
                    let hash = i64::from(near + random(9)) * one % i64::from(capacity);
                    keys.push(hash as i32 + random(10) * capacity);
                }
            }
            keys.sort_by_key(|key| key.wrapping_mul(0x9E37_79B1u32 as i32));
            keys.dedup();
            let mut some = Hopscotch::for_these(size, keys.iter().copied());
            assert!(some.kept.is_some() && some.capacity() < capacity / 10);
            for key in &keys {
                assert_eq!(whole.add(Key(*key)), Ok(true));
                assert_eq!(some.add(Key(*key)), Ok(true));
            }
            let elsewhere = |bucket: &i32| {
                (whole.entry(*bucket)).is_some_and(|key| spread(key.0, capacity) != *bucket)
            };
            assert!(clusters < 45 || (0..capacity).filter(elsewhere).count() > keys.len() / 10);
            assert!(whole.iter().eq(some.iter()));
            for key in keys.iter().step_by(3) {
                assert_eq!(some.find_each(*key, |held| held.0 == *key), [&Key(*key)]);
                assert!(whole.remove_each(*key, |held| held.0 == *key));
                assert!(some.remove_each(*key, |held| held.0 == *key));
            }
            assert!(whole.iter().eq(some.iter()));
        }
    }

    /// What an output's order rests on: the memory of an earlier filling leaves no trace.
    #[test]
    fn a_cleared_table_fills_as_a_new_one_does() {
        let fill = |table: &mut Hopscotch<Key>, step: i32| -> Vec<i32> {
            for value in 1..9000i32 {
                let _ = table.add(Key(value.wrapping_mul(step)));
            }
            table.iter().map(|key| key.0).collect()
        };
        let new = |step| fill(&mut Hopscotch::new(0).finding_the_bucket_again(), step);
        let mut table = Hopscotch::new(0).finding_the_bucket_again();
        for step in [0x9E37_79B1u32 as i32, 77_777, 31] {
            table.clear();
            assert_eq!(table.capacity(), 251);
            assert_eq!(fill(&mut table, step), new(step));
        }
    }
}
