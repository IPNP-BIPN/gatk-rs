//! `JavaHashMap` against the rules its documentation gives, spelled out over a list for each bucket.

use gatk_engine::java_hash::JavaHashMap;

/// The bucket of an `Integer`: its hash is itself, folded.
fn bucket_of(key: i32, capacity: usize) -> usize {
    (key as u32 ^ (key as u32 >> 16)) as usize & (capacity - 1)
}

/// Against buckets that are lists, through insertions at either end, removals and doublings.
#[test]
fn it_iterates_as_lists_of_entries_do() {
    let mut state = 7u32;
    let mut draw = |bound: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) % bound
    };
    let mut map: JavaHashMap<i32, u32> = JavaHashMap::with_capacity(4);
    let mut lists: Vec<Vec<(i32, u32)>> = vec![Vec::new(); 4];
    let double = |lists: &mut Vec<Vec<(i32, u32)>>| {
        let mut doubled = vec![Vec::new(); lists.len() * 2];
        for entry in std::mem::take(lists).into_iter().flatten() {
            let bucket = bucket_of(entry.0, doubled.len());
            doubled[bucket].push(entry);
        }
        *lists = doubled;
    };
    for step in 0..20_000 {
        let key = (draw(300) * draw(700)) as i32 - 9_000;
        let bucket = bucket_of(key, lists.len());
        let held = lists[bucket].iter().position(|(held, _)| *held == key);
        let count = lists.iter().map(Vec::len).sum::<usize>();
        match (draw(8), held) {
            (0..=3, Some(at)) => {
                let before = std::mem::replace(&mut lists[bucket][at].1, step);
                assert_eq!(map.insert(key, step), Some(before));
            }
            (0..=3, None) => {
                lists[bucket].push((key, step));
                assert_eq!(map.insert(key, step), None);
                if count + 1 > lists.len() * 3 / 4 {
                    double(&mut lists);
                }
            }
            (4, None) => {
                if count > lists.len() * 3 / 4 {
                    double(&mut lists);
                }
                let bucket = bucket_of(key, lists.len());
                lists[bucket].insert(0, (key, step));
                map.insert_at_head(key, step);
            }
            (_, held) => {
                let removed = held.map(|at| lists[bucket].remove(at).1);
                assert_eq!(map.get(&key).copied(), removed);
                assert_eq!(map.remove(&key), removed);
            }
        }
        if step % 500 == 499 {
            let keep = |key: i32| key % 5 != 0;
            map.retain(|key, _| keep(*key));
            lists
                .iter_mut()
                .for_each(|list| list.retain(|entry| keep(entry.0)));
        }
        if step % 50 == 0 {
            let expected: Vec<_> = lists.iter().flatten().copied().collect();
            assert_eq!((map.len(), map.capacity()), (expected.len(), lists.len()));
            let entries: Vec<_> = map.iter().map(|(key, value)| (*key, *value)).collect();
            assert_eq!(entries, expected);
            assert_eq!(map.clone().into_entries().collect::<Vec<_>>(), expected);
        }
    }
    assert!(lists.len() > 64);
}
