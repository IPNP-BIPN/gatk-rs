//! The array-backed binary min-heap that `java.util.PriorityQueue` documents, written from the
//! behaviour recorded in `docs/jdk-derived-code-rewritten-from-behaviour.md` and from the textbook
//! (Williams 1964; Cormen et al., *Introduction to Algorithms*, chapter 6).
//!
//! # Why not `std::collections::BinaryHeap`
//!
//! Elements the comparator calls equal leave the queue in an order decided by the heap's shape, and
//! that order reaches the output of every tool that merges or searches through one. So the moves
//! have to be the ones the spec page lists, tie rules included:
//!
//! - push appends, then swaps the new element with its parent only while it is strictly less, so
//!   it stops below a parent it is equal to;
//! - pop takes the root, puts the last element there and moves it down, taking the right child
//!   only when the left is strictly greater than it, and swapping only while the moving element
//!   is strictly greater than that child.
//!
//! The comparator is always called with its arguments in the order the spec words them.

use std::cmp::Ordering;

/// A priority queue ordered by `compare`, smallest first.
///
/// `F` is the comparator: any function or closure taking two borrowed elements and answering
/// `Less`, `Equal` or `Greater`, which is Java's `Comparator.compare` with the sign as an enum.
#[derive(Debug, Clone)]
pub struct PriorityQueue<T, F> {
    elements: Vec<T>,
    compare: F,
}

impl<T, F: Fn(&T, &T) -> Ordering> PriorityQueue<T, F> {
    /// An empty queue, `new PriorityQueue<>(comparator)`.
    pub fn new(compare: F) -> Self {
        PriorityQueue {
            elements: Vec::new(),
            compare,
        }
    }

    pub fn len(&self) -> usize {
        self.elements.len()
    }

    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// `peek`: the root, which is a smallest element.
    pub fn peek(&self) -> Option<&T> {
        self.elements.first()
    }

    /// The elements in their array order, which is what an iterator over the Java class visits.
    pub fn iter(&self) -> std::slice::Iter<'_, T> {
        self.elements.iter()
    }

    /// The elements in their array order, writable in place.
    ///
    /// The heap is not reordered afterwards: a caller that changes an element's key leaves it
    /// where it was, which is what happens to the reference's queue when its elements are mutated.
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, T> {
        self.elements.iter_mut()
    }

    /// `add` / `offer`.
    pub fn push(&mut self, element: T) {
        push(&mut self.elements, element, &self.compare);
    }

    /// `poll`: removes and returns the root, `None` when empty.
    pub fn pop(&mut self) -> Option<T> {
        pop(&mut self.elements, &self.compare)
    }
}

/// [`PriorityQueue::push`] on the array alone, for a comparator that looks its elements up in what
/// the caller holds beside them.
pub fn push<T>(elements: &mut Vec<T>, element: T, compare: impl Fn(&T, &T) -> Ordering) {
    elements.push(element);
    let mut index = elements.len() - 1;
    while index > 0 {
        let parent = (index - 1) / 2;
        // Strictly less, so an element equal to its parent stays below it.
        if compare(&elements[index], &elements[parent]) != Ordering::Less {
            break;
        }
        elements.swap(index, parent);
        index = parent;
    }
}

/// [`PriorityQueue::pop`] on the array alone, under the comparator every push had.
pub fn pop<T>(elements: &mut Vec<T>, compare: impl Fn(&T, &T) -> Ordering) -> Option<T> {
    // `?` returns `None` early when the queue is empty.
    let last = elements.pop()?;
    if elements.is_empty() {
        return Some(last);
    }
    let root = std::mem::replace(&mut elements[0], last);
    let len = elements.len();
    let mut index = 0;
    loop {
        let left = 2 * index + 1;
        if left >= len {
            break;
        }
        let right = left + 1;
        // The left child unless it is strictly greater than the right one.
        let child =
            if right < len && compare(&elements[left], &elements[right]) == Ordering::Greater {
                right
            } else {
                left
            };
        // Strictly greater, so the moving element stops above a child it is equal to.
        if compare(&elements[index], &elements[child]) != Ordering::Greater {
            break;
        }
        elements.swap(index, child);
        index = child;
    }
    Some(root)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Elements are `(key, label)`; only the key is compared, so equal keys are ties.
    fn by_key(a: &(i32, char), b: &(i32, char)) -> Ordering {
        a.0.cmp(&b.0)
    }

    fn drain<T, F: Fn(&T, &T) -> Ordering>(queue: &mut PriorityQueue<T, F>) -> Vec<T> {
        std::iter::from_fn(|| queue.pop()).collect()
    }

    #[test]
    fn three_equal_elements_come_out_first_third_second() {
        // Push a, b, c: no swap is ever strict, so the array is [a, b, c]. Pop a: c moves to the
        // root, is equal to its only child b, and stays. Then c, then b.
        let mut queue = PriorityQueue::new(by_key);
        for label in ['a', 'b', 'c'] {
            queue.push((1, label));
        }
        let labels: Vec<char> = drain(&mut queue).into_iter().map(|e| e.1).collect();
        assert_eq!(labels, ['a', 'c', 'b']);
    }

    #[test]
    fn four_equal_elements_come_out_first_fourth_third_second() {
        // [a, b, c, d]. Pop a: d to the root, children b and c are equal so the left one, b, is
        // the candidate, and d is not strictly greater: [d, b, c]. Pop d: c to the root, equal to
        // its only child b: [c, b]. Then c, then b.
        let mut queue = PriorityQueue::new(by_key);
        for label in ['a', 'b', 'c', 'd'] {
            queue.push((1, label));
        }
        let labels: Vec<char> = drain(&mut queue).into_iter().map(|e| e.1).collect();
        assert_eq!(labels, ['a', 'd', 'c', 'b']);
    }

    #[test]
    fn a_tie_with_the_right_child_takes_the_left_one() {
        // Push (0,r) (2,x) (1,y) (1,z): z is below x at index 3, strictly less, so they swap:
        // [r, z, y, x]. Pop r: x to the root; children z and y are equal, so the left one, z,
        // is taken: [z, x, y]. Pop z: y to the root, x is greater so it stays: [y, x].
        let mut queue = PriorityQueue::new(by_key);
        for element in [(0, 'r'), (2, 'x'), (1, 'y'), (1, 'z')] {
            queue.push(element);
        }
        assert_eq!(
            queue.iter().map(|e| e.1).collect::<String>(),
            "rzyx",
            "array order after the pushes"
        );
        let labels: String = drain(&mut queue).into_iter().map(|e| e.1).collect();
        assert_eq!(labels, "rzyx");
    }

    #[test]
    fn peek_len_and_pop_on_an_empty_queue() {
        let mut queue = PriorityQueue::new(|a: &i32, b: &i32| a.cmp(b));
        assert!(queue.is_empty());
        assert_eq!(queue.peek(), None);
        assert_eq!(queue.pop(), None);
        queue.push(3);
        queue.push(1);
        assert_eq!((queue.len(), queue.peek()), (2, Some(&1)));
    }

    #[test]
    fn draining_any_input_under_a_total_order_is_sorted() {
        // A small xorshift generator keeps the test deterministic without a dependency.
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..500 {
            let len = (next() % 64) as usize;
            let values: Vec<i64> = (0..len).map(|_| (next() % 20) as i64 - 10).collect();
            let mut queue = PriorityQueue::new(|a: &i64, b: &i64| a.cmp(b));
            // Interleave pops with the pushes so both paths run on many shapes.
            let mut out = Vec::new();
            for (i, v) in values.iter().enumerate() {
                queue.push(*v);
                if i % 5 == 4 {
                    out.push(queue.pop().unwrap());
                }
            }
            let mut rest = drain(&mut queue);
            let mut sorted_rest = rest.clone();
            sorted_rest.sort();
            assert_eq!(rest, sorted_rest);
            out.append(&mut rest);
            let mut expected = values.clone();
            expected.sort();
            out.sort();
            assert_eq!(out, expected, "every element comes out exactly once");
        }
    }
}
