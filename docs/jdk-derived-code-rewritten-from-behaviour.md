# Code taken from the JDK's implementation is rewritten from behaviour

2026-12-08. Same rule as htsjdk-rs decision 0014 and
[licence-compatibility-risk.md](licence-compatibility-risk.md): OpenJDK source is GPL2 and is not
portable into this Apache-2.0 program.

## What was found

A provenance audit (2026-12-07) found two things here that reproduced OpenJDK source rather than
behaviour:

- **Five copies of `java.util.PriorityQueue`'s heap**, described as "`siftUp` and `siftDown`
  transcribed", under the JDK's private method names: `read_threading_graph.rs`
  (`JavaPriorityQueue`), `overhang_fixing_manager.rs`, `multi_feature_walker.rs`,
  `flow_feature_mapper.rs` and `multi_variant.rs`. Three more files carried their own heap with
  the same tie rules: `merge_vcfs.rs`, `assembly_variants_out.rs` and `vcf_comparator.rs`.
- **`DoubleStream.sum()`** in `allele_fraction_cluster.rs`, documented by quoting the JDK's source
  and written with its local variable names; `copy_number_mcmc.rs` and
  `variant_recalibrator_model.rs` had copies of the same loop.

## What replaces them

One heap and one sum, in `gatk-engine` (`priority_queue.rs`, `stream_sum.rs`), written from the
behaviour below by an implementer who was given this page and the callers, and not any JDK source.
The old bodies were deleted by line range, unread, with one exception: while reading a caller's
loop, the implementer saw `merge_vcfs.rs`'s own heap, which was this project's code and not one of
the copies described as transcribed. A search also printed three lines of the
`overhang_fixing_manager.rs` copy; none of them was reused.

Outside the repository, the new heap was run against the JDK-derived `JavaPriorityQueue` it
replaces: 20,000 random runs heavy in ties and 2,000 under random intransitive comparators, with
pushes and pops interleaved, gave the same elements in the same order every time. The new sum
matched the old one bit for bit on 200,000 lists mixing NaN, infinities, subnormals and random bit
patterns.

### The heap

The order in which a priority queue releases elements its comparator calls equal reaches the
output, so the heap has to be the one the Java class documents ("a priority heap", "a balanced
binary heap") with the tie rules below. It is the textbook array-backed binary min-heap (Williams
1964; Cormen et al., *Introduction to Algorithms*, chapter 6):

- The elements sit in an array; the children of index `i` are `2i + 1` and `2i + 2`.
- **Push** appends the element and, while it has a parent and the comparator says it is strictly
  less than that parent, swaps it with the parent. It stops at a parent it is equal to.
- **Pop** takes the root. The last element is removed from the array and, if any remain, put at
  the root and moved down: at each node, the smaller child is the left one unless the comparator
  says the left is strictly greater than the right; if the moving element is strictly greater
  than that child, swap and continue from the child, otherwise stop.
- Peek is the root; length, emptiness and the array order (which an iterator over the Java class
  exposes) are as stored.

### The sum

`DoubleStream.sum()` and `Collectors.summingDouble` are compensated (Kahan) summation, as their
Javadoc says, with two details measured in the oracle's JDK 17.0.19 (traced inside the container,
`AlleleFractionLikelihoods.segmentLogLikelihood`; twenty thousand random lists):

- The textbook Kahan loop (Higham, *Accuracy and Stability of Numerical Algorithms*, algorithm 4.2)
  keeps a running sum `s` and compensation `c`; for each `x`: `y = x - c`, `t = s + y`,
  `c = (t - s) - y`, `s = t`. A plain sum of the same values is kept beside it.
- The result is `s - c`: the compensation is subtracted. Adding it instead differs on 65 of the
  twenty thousand lists, and every one of them agrees with the subtraction.
- If that result is NaN and the plain sum is infinite, the answer is the plain sum.

## Java PR

Does not apply. The change removes JDK-derived code from the Rust port; GATK calls the JDK
directly.
