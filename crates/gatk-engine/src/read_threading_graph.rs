//! Ported from `org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading`
//! (`AbstractReadThreadingGraph`, `ReadThreadingGraph`, `MultiDeBruijnVertex`) and
//! `haplotypecaller.graphs` (`BaseGraph`, `BaseEdge`, `MultiSampleEdge`), GATK 4.6.2.0: the read
//! threading graph as `buildGraphIfNecessary` leaves it, the chain pruners, and (in
//! `dangling_ends`) the recovery of dangling tails and heads. The conversion to a sequence graph is
//! `seq_graph`.
//!
//! # What is built
//!
//! The reference haplotype is threaded first, then each read's runs of usable bases, sample by
//! sample in the order the samples were first seen. A k-mer that occurs twice within any ONE
//! sequence is non-unique: it is never a merge point, so each occurrence gets its own vertex. Every
//! other k-mer is one vertex, shared by all the sequences that contain it, and an edge's
//! multiplicity counts the sequences that walked it.
//!
//! # Order is part of the answer
//!
//! The reference graph is a JGraphT `DefaultDirectedGraph` (jgrapht-core 1.1.0). Vertices and edges
//! compare by identity, the vertex and edge sets are `LinkedHashMap`s, and each vertex's incoming
//! and outgoing edges are an array-backed set in insertion order. `extendChainByOne` follows the
//! FIRST outgoing edge whose target ends in the next base, and the backwards count increase walks
//! the incoming edges in their order, so insertion order decides the graph. Here every collection
//! is a `Vec` in insertion order and a vertex or an edge is its index.
//!
//! The one hash-ordered collection, the set of non-unique k-mers, is only ever asked `contains`.
//!
//! # Two quirks kept on purpose
//!
//! `determineNonUniqueKmers` counts k-mers from the start of the WHOLE sequence, not from the
//! sequence's own `start`, so the bases of a read before its first usable run still decide which
//! k-mers are non-unique. And `findStart` searches `start .. stop - k` exclusive, so the last
//! k-mer of a sequence is never its threading start. Both are the reference's behaviour.

use std::cmp::Reverse;
use std::collections::hash_map::Entry;
use std::collections::{BinaryHeap, HashSet};
use std::ops::Range;

use crate::fx_hash::{FxHashMap, FxHashSet};

use crate::priority_queue::PriorityQueue;

mod dangling_ends;
pub mod junction_trees;

/// A vertex's edges, held in the vertex until there are three: nearly every vertex of an assembly
/// graph has one way in and one way out.
pub(crate) type EdgeList = smallvec::SmallVec<[usize; 2]>;

/// A k-mer's bases, held in place up to 32 (HaplotypeCaller's own are 10 and 25).
pub type Kmer = smallvec::SmallVec<[u8; 32]>;

/// `ANONYMOUS_SAMPLE`: the sample every sequence added without one belongs to, the reference's
/// included.
pub const ANONYMOUS_SAMPLE: &str = "XXX_UNNAMED_XXX";

/// A refusal the reference throws while building.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GraphError {
    /// `IllegalStateException("Found two refSources! ...")`.
    TwoRefSources,
    /// `Utils.validate(!(isRef && uniqueMergeVertex != null), "Found a unique vertex to merge into
    /// the reference graph ...")`.
    UniqueVertexOnReference,
    /// `IllegalStateException("Attempting to add sequence to a graph that has already been built")`.
    AlreadyBuilt,
    /// `SequenceForKmers`'s argument checks.
    InvalidSequence(String),
    /// `IllegalStateException("Graph must have ref source and sink vertices")`.
    NoReferenceSourceOrSink,
    /// `IllegalStateException("Should have eliminated all but the reference sink, ...")`.
    MoreThanOneSink,
    /// `IllegalStateException("Should have eliminated all but the reference source, ...")`.
    MoreThanOneSource,
    /// `Utils.validateArg` in dangling-end recovery: a negative prune factor or branch length, or a
    /// CIGAR whose first or last element is not the M the merge expects.
    IllegalArgument(String),
    /// `IllegalStateException`: recovery before the graph is built, or a dangling end that is no
    /// longer dangling when its turn comes.
    IllegalState(String),
    /// `IndexOutOfBoundsException` or `ArrayIndexOutOfBoundsException`: an index the reference
    /// computes and then reads without a check.
    IndexOutOfBounds,
    /// `NoSuchElementException`: the heaviest edge of a vertex that has none.
    NoSuchElement,
    /// A check of GATK's that the port's own graph meets by the way it is walked. GATK names the
    /// vertex by its identity hash there, so its text is no two runs' the same.
    Unmet(&'static str),
    /// The Smith-Waterman aligner's own refusal.
    Alignment(crate::alignment_utils::AlignmentError),
}

/// `MultiDeBruijnVertex`: a k-mer's bases and the debugging text, `+` once `buildGraphIfNecessary`
/// has found the k-mer tracked.
#[derive(Debug, Clone)]
pub struct Vertex {
    pub sequence: Kmer,
    pub additional_info: &'static str,
}

impl Vertex {
    /// `getSuffix()`: the last base.
    pub fn suffix(&self) -> u8 {
        self.sequence[self.sequence.len() - 1]
    }
}

/// `MultiSampleEdge`: a `BaseEdge` (multiplicity, reference flag) that also keeps the largest
/// per-sample multiplicities, up to `numPruningSamples` of them, for the pruner.
#[derive(Debug, Clone)]
pub struct Edge {
    pub source: usize,
    pub target: usize,
    /// The target's last base, which every base of every read is held against.
    suffix: u8,
    pub is_ref: bool,
    pub multiplicity: i32,
    current_single_sample: i32,
    /// `PriorityQueue<Integer>`, a min-heap: the smallest is what `poll` drops and `peek` reads.
    single_sample: Kept,
    capacity: usize,
}

/// The kept per-sample counts. With one pruning sample, HaplotypeCaller's default, the queue never
/// holds more than one count after a flush, the largest so far, so that is all that is kept.
#[derive(Debug, Clone)]
enum Kept {
    One(i32),
    Heap(BinaryHeap<Reverse<i32>>),
}

impl Edge {
    fn new(
        (source, target): (usize, usize),
        suffix: u8,
        is_ref: bool,
        multiplicity: i32,
        capacity: usize,
    ) -> Edge {
        let single_sample = if capacity == 1 {
            Kept::One(multiplicity)
        } else {
            let mut heap = BinaryHeap::with_capacity(capacity + 1);
            heap.push(Reverse(multiplicity));
            Kept::Heap(heap)
        };
        Edge {
            source,
            target,
            suffix,
            is_ref,
            multiplicity,
            current_single_sample: multiplicity,
            single_sample,
            capacity,
        }
    }

    /// `incMultiplicity`: the total and the current sample's count.
    fn inc_multiplicity(&mut self, increment: i32) {
        self.multiplicity += increment;
        self.current_single_sample += increment;
    }

    /// `flushSingleSampleMultiplicity`: the current sample's count joins the queue, which keeps
    /// only the largest `capacity` of them.
    fn flush_single_sample_multiplicity(&mut self) {
        match &mut self.single_sample {
            // Pushed to a queue of one, then the smaller of the two polled.
            Kept::One(kept) => *kept = (*kept).max(self.current_single_sample),
            Kept::Heap(heap) => {
                heap.push(Reverse(self.current_single_sample));
                if heap.len() == self.capacity + 1 {
                    heap.pop();
                }
            }
        }
        self.current_single_sample = 0;
    }

    /// `getPruningMultiplicity()`: `singleSampleMultiplicities.peek()`, the smallest kept.
    pub fn pruning_multiplicity(&self) -> i32 {
        match &self.single_sample {
            Kept::One(kept) => *kept,
            Kept::Heap(heap) => heap.peek().map(|value| value.0).unwrap_or(0),
        }
    }
}

/// `determineNonUniqueKmers`: the k-mers that come twice in one sequence, one sequence after another
/// and the reference first. A k-mer of A, C, G and T alone is two bits a base, which tells k-mers
/// apart as their bytes do; a sequence with anything else in it is compared as bytes.
///
/// A k-mer the reference has twice is known from the reference. So a read need not be taken k-mer by
/// k-mer where it follows the reference: there it can only repeat a k-mer by coming back to a place
/// it was at before.
struct RepeatedKmers<'a> {
    k: usize,
    /// The reference, when its k-mers are in `slots`.
    reference: &'a [u8],
    /// An open-addressing set of codes, never more than half full, so a probe ends. A slot belongs to
    /// the reference or to the sequence whose number it carries, so nothing is cleared in between.
    slots: Vec<Slot>,
    sequence: u32,
    /// The places on the reference the sequence was at.
    followed: Vec<Range<usize>>,
    repeated: Vec<usize>,
}

#[derive(Clone, Copy, Default)]
struct Slot {
    code: u64,
    /// The number of the sequence the k-mer was met in, [`REFERENCE`] for the reference's.
    sequence: u32,
    /// Where on the reference it is.
    place: u32,
}

const REFERENCE: u32 = u32::MAX;

/// The two bits of a base: distinct for A, C, G and T.
fn bits(base: u8) -> u64 {
    u64::from((base >> 1) & 3)
}

/// Whether there is nothing but A, C, G and T.
fn is_plain(bases: &[u8]) -> bool {
    let plain = |base: u8| (base == b'A') | (base == b'C') | (base == b'G') | (base == b'T');
    bases.iter().fold(true, |all, base| all & plain(*base))
}

/// How many bases two sequences have in common from their start.
fn shared(a: &[u8], b: &[u8]) -> usize {
    let blocks = a.as_chunks::<16>().0.iter().zip(b.as_chunks::<16>().0);
    let same = 16 * blocks.take_while(|(a, b)| a == b).count();
    let rest = a[same..].iter().zip(&b[same..]);
    same + rest.take_while(|(a, b)| a == b).count()
}

impl<'a> RepeatedKmers<'a> {
    /// For sequences of at most `longest` bases, and where each repeated k-mer of the reference
    /// starts.
    fn new(reference: &'a [u8], k: usize, longest: usize) -> (RepeatedKmers<'a>, Vec<usize>) {
        let mut kmers = RepeatedKmers {
            k,
            reference: &[],
            slots: Vec::new(),
            sequence: 0,
            followed: Vec::new(),
            repeated: Vec::new(),
        };
        if (1..=31).contains(&k) {
            let size = (2 * (reference.len() + longest)).next_power_of_two();
            kmers.slots = vec![Slot::default(); size];
        }
        let repeated = kmers.find(reference).to_vec();
        if !kmers.slots.is_empty() && is_plain(reference) {
            for slot in &mut kmers.slots {
                if slot.sequence == kmers.sequence {
                    slot.sequence = REFERENCE;
                }
            }
            kmers.reference = reference;
        }
        (kmers, repeated)
    }

    /// Where a k-mer of `bases` starts that came before, but for those the reference has twice.
    fn find(&mut self, bases: &[u8]) -> &[usize] {
        let k = self.k;
        self.repeated.clear();
        if self.slots.is_empty() || !is_plain(bases) {
            let mut seen = FxHashSet::default();
            let starts = 0..(bases.len() + 1).saturating_sub(k);
            self.repeated
                .extend(starts.filter(|&at| !seen.insert(&bases[at..at + k])));
            return &self.repeated;
        }
        self.sequence += 1;
        self.followed.clear();
        let mut at = 0;
        while at + k <= bases.len() {
            let start = bases[at..at + k - 1].iter();
            let mut code = start.fold(0, |code, base| (code << 2) | bits(*base));
            // One base more at a time, up to a k-mer of the reference.
            let place = loop {
                code = ((code << 2) | bits(bases[at + k - 1])) & ((1 << (2 * k)) - 1);
                match self.place(code, at) {
                    Place::Reference(place) => break place,
                    Place::Before => self.repeated.push(at),
                    Place::New => {}
                }
                at += 1;
                if at + k > bases.len() {
                    return &self.repeated;
                }
            };
            let kmers = 1 + shared(&bases[at + k..], &self.reference[place + k..]);
            let follows = place..place + kmers;
            for before in &self.followed {
                let twice = before.start.max(place)..before.end.min(follows.end);
                self.repeated.extend(twice.map(|on| at + on - place));
            }
            self.followed.push(follows);
            at += kmers;
        }
        &self.repeated
    }

    /// Whether a k-mer is the reference's or came before in the sequence; it did from here on.
    fn place(&mut self, code: u64, at: usize) -> Place {
        let last = self.slots.len() - 1;
        // Fibonacci hashing: the product's high half spreads the code over the slots.
        let mut slot = (code.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) as usize & last;
        loop {
            let held = &mut self.slots[slot];
            if held.sequence != self.sequence && held.sequence != REFERENCE {
                *held = Slot {
                    code,
                    sequence: self.sequence,
                    place: at as u32,
                };
                return Place::New;
            }
            if held.code == code {
                return match held.sequence {
                    REFERENCE => Place::Reference(held.place as usize),
                    _ => Place::Before,
                };
            }
            slot = (slot + 1) & last;
        }
    }
}

enum Place {
    /// On the reference, at this place of it.
    Reference(usize),
    /// Earlier in the sequence.
    Before,
    New,
}

/// `ReadThreadingGraph.determineNonUniqueKmers` over a sequence is not empty.
pub(crate) fn has_non_unique_kmers(sequence: &[u8], kmer_size: usize) -> bool {
    !RepeatedKmers::new(sequence, kmer_size, 0).1.is_empty()
}

/// `SequenceForKmers`: a run of usable bases, and those of its read before it.
#[derive(Debug, Clone)]
struct SequenceForKmers {
    /// Where the read's bases begin in [`ReadThreadingGraph::bases`].
    read: usize,
    start: usize,
    stop: usize,
    count: i32,
    is_ref: bool,
}

/// The reference once it was threaded into the empty graph: its k-mer `i` is vertex `i`, and edge `i`,
/// which goes on from there, is the first out of it. A sequence that goes the same way is counted by
/// where it joins and where it leaves.
#[derive(Default)]
struct ReferenceWalk<'a> {
    bases: &'a [u8],
    /// How many more go along each edge than along the one before, and one more for the end.
    changes: Vec<i32>,
    /// Whether anything but the one edge of the reference leads to each vertex, or nothing does.
    entered: Vec<bool>,
}

impl ReferenceWalk<'_> {
    /// How many bases a sequence shares with the reference on from `vertex`, each a step of
    /// `extendChainByOne` along the reference's edges.
    fn follow(&mut self, vertex: usize, bases: &[u8], k: usize, count: i32) -> usize {
        if vertex + 1 >= self.changes.len() {
            return 0;
        }
        let along = shared(bases, &self.bases[vertex + k..]);
        if along > 0 {
            self.changes[vertex] += count;
            self.changes[vertex + along] -= count;
        }
        along
    }

    /// `increaseCountsInMatchedKmers` from a vertex of the reference, back to the first that is
    /// entered from elsewhere; false from any other vertex.
    fn come_from(&mut self, vertex: usize, k: usize, count: i32) -> bool {
        let Some(entered) = self.entered.get(..=vertex) else {
            return false;
        };
        let back = entered.iter().rev().take(k - 1);
        let along = back.take_while(|entered| !**entered).count();
        self.changes[vertex - along] += count;
        self.changes[vertex] -= count;
        true
    }

    /// Adds what the sequences followed so far to the edges' counts.
    fn count(&mut self, edges: &mut [Edge]) {
        let mut count = 0;
        for (edge, change) in self.changes.iter_mut().enumerate() {
            count += std::mem::take(change);
            if count != 0 {
                edges[edge].inc_multiplicity(count);
            }
        }
    }
}

/// `ReadThreadingGraph`.
#[derive(Debug, Clone)]
pub struct ReadThreadingGraph {
    kmer_size: usize,
    min_base_quality: u8,
    pruning_samples: usize,
    vertices: Vec<Vertex>,
    edges: Vec<Edge>,
    /// Whether each vertex and edge is still in the graph. A removal keeps the others' order, as
    /// removing from a `LinkedHashMap` or an array-backed set does.
    vertex_alive: Vec<bool>,
    edge_alive: Vec<bool>,
    /// How many vertices are still in the graph, `vertexSet().size()`.
    live_vertices: usize,
    outgoing: Vec<EdgeList>,
    incoming: Vec<EdgeList>,
    /// `pending`, a `LinkedHashMap` from sample to its sequences.
    pending: Vec<(String, Vec<SequenceForKmers>)>,
    /// The bases of the pending sequences, one read after the other.
    bases: Vec<u8>,
    /// `kmerToVertexMap`, a `LinkedHashMap`: the entries in insertion order (`None` once removed),
    /// and an index into them.
    /// The vertex of each tracked k-mer, whose sequence is the k-mer.
    kmer_entries: Vec<Option<usize>>,
    kmer_index: FxHashMap<Kmer, usize>,
    non_unique: FxHashSet<Vec<u8>>,
    reference_path: Option<Vec<usize>>,
    ref_source: Option<Vec<u8>>,
    start_only_at_existing_vertex: bool,
    increase_counts_through_branches: bool,
    already_built: bool,
    /// `minMatchingBasesToDanglingEndRecovery`: -1 takes the legacy dangling-head merge.
    min_matching_bases: i32,
    /// `JunctionTreeLinkedDeBruijnGraph` rather than `ReadThreadingGraph`: no non-unique k-mers, a
    /// k-mer merges wherever it is already tracked, the pending sequences are kept for threading
    /// junction trees, and the reference ends are the first and last vertex of the reference path.
    linked: bool,
}

impl ReadThreadingGraph {
    /// `ReadThreadingGraph(kmerSize, debugGraphTransformations, minBaseQualityToUseInAssembly,
    /// numPruningSamples, numDanglingMatchingPrefixBases)`, without the debugging switch. The
    /// dangling-end argument starts at -1 and is set with
    /// `set_min_matching_bases_to_dangling_end_recovery`.
    pub fn new(
        kmer_size: usize,
        min_base_quality: u8,
        pruning_samples: usize,
    ) -> ReadThreadingGraph {
        ReadThreadingGraph {
            kmer_size,
            min_base_quality,
            pruning_samples,
            vertices: Vec::new(),
            edges: Vec::new(),
            vertex_alive: Vec::new(),
            edge_alive: Vec::new(),
            live_vertices: 0,
            outgoing: Vec::new(),
            incoming: Vec::new(),
            pending: Vec::new(),
            bases: Vec::new(),
            kmer_entries: Vec::new(),
            kmer_index: FxHashMap::default(),
            non_unique: FxHashSet::default(),
            reference_path: None,
            ref_source: None,
            start_only_at_existing_vertex: false,
            increase_counts_through_branches: false,
            already_built: false,
            min_matching_bases: -1,
            linked: false,
        }
    }

    /// `JunctionTreeLinkedDeBruijnGraph(kmerSize, debugGraphTransformations,
    /// minBaseQualityToUseInAssembly, numPruningSamples, numDanglingMatchingPrefixBases)`, without
    /// the debugging switch.
    pub fn new_linked(
        kmer_size: usize,
        min_base_quality: u8,
        pruning_samples: usize,
    ) -> ReadThreadingGraph {
        ReadThreadingGraph {
            linked: true,
            ..ReadThreadingGraph::new(kmer_size, min_base_quality, pruning_samples)
        }
    }

    /// Whether this is the linked de Bruijn graph.
    pub fn is_linked(&self) -> bool {
        self.linked
    }

    /// `setThreadingStartOnlyAtExistingVertex`.
    pub fn set_threading_start_only_at_existing_vertex(&mut self, value: bool) {
        self.start_only_at_existing_vertex = value;
    }

    /// The constructor's `numDanglingMatchingPrefixBases`, or `setMinMatchingBasesToDanglingEndRecovery`.
    pub fn set_min_matching_bases_to_dangling_end_recovery(&mut self, value: i32) {
        self.min_matching_bases = value;
    }

    /// `setIncreaseCountsThroughBranches`.
    pub fn set_increase_counts_through_branches(&mut self, value: bool) {
        self.increase_counts_through_branches = value;
    }

    pub fn kmer_size(&self) -> usize {
        self.kmer_size
    }

    /// `vertexSet()`, in its order: the ids of the vertices still in the graph.
    pub fn vertex_ids(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.vertices.len()).filter(|&v| self.vertex_alive[v])
    }

    /// `edgeSet()`, in its order.
    pub fn edge_ids(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.edges.len()).filter(|&e| self.edge_alive[e])
    }

    pub fn vertex(&self, id: usize) -> &Vertex {
        &self.vertices[id]
    }

    pub fn edge(&self, id: usize) -> &Edge {
        &self.edges[id]
    }

    pub fn vertex_count(&self) -> usize {
        self.live_vertices
    }

    pub fn edge_count(&self) -> usize {
        self.edge_ids().count()
    }

    pub fn outgoing_edges(&self, vertex: usize) -> &[usize] {
        &self.outgoing[vertex]
    }

    pub fn incoming_edges(&self, vertex: usize) -> &[usize] {
        &self.incoming[vertex]
    }

    /// `referencePath`, once the reference has been threaded.
    pub fn reference_path(&self) -> Option<&[usize]> {
        self.reference_path.as_deref()
    }

    /// `kmerToVertexMap`, in its order.
    pub fn kmer_to_vertex(&self) -> impl Iterator<Item = (&[u8], usize)> + '_ {
        self.kmer_entries
            .iter()
            .flatten()
            .map(|&vertex| (self.vertices[vertex].sequence.as_slice(), vertex))
    }

    /// `getNonUniqueKmers()`.
    pub fn non_unique_kmers(&self) -> &FxHashSet<Vec<u8>> {
        &self.non_unique
    }

    /// `addSequence(seqName, sequence, isRef)`: the whole sequence, count one, the anonymous sample.
    pub fn add_sequence(&mut self, sequence: &[u8], is_ref: bool) -> Result<(), GraphError> {
        self.add_sequence_for_sample(ANONYMOUS_SAMPLE, sequence, 0, sequence.len(), 1, is_ref)
    }

    /// `addSequence(seqName, sampleName, sequence, start, stop, count, isRef)`.
    pub fn add_sequence_for_sample(
        &mut self,
        sample: &str,
        sequence: &[u8],
        start: usize,
        stop: usize,
        count: i32,
        is_ref: bool,
    ) -> Result<(), GraphError> {
        if self.already_built {
            return Err(GraphError::AlreadyBuilt);
        }
        if stop < start {
            return Err(GraphError::InvalidSequence(format!("Invalid stop {stop}")));
        }
        if count <= 0 {
            return Err(GraphError::InvalidSequence(format!(
                "Invalid count {count}"
            )));
        }
        let read = self.bases.len();
        self.bases.extend_from_slice(&sequence[..stop]);
        self.push_sequence(
            sample,
            SequenceForKmers {
                read,
                start,
                stop,
                count,
                is_ref,
            },
        );
        Ok(())
    }

    fn push_sequence(&mut self, sample: &str, sequence: SequenceForKmers) {
        match self.pending.iter_mut().find(|(name, _)| name == sample) {
            Some((_, list)) => list.push(sequence),
            None => self.pending.push((sample.to_string(), vec![sequence])),
        }
    }

    /// `addRead(read, header)`: each maximal run of usable bases at least `k` long, as its own
    /// sequence of the read's sample, the whole read's bases carried along.
    pub fn add_read(
        &mut self,
        sample: &str,
        bases: &[u8],
        qualities: &[u8],
    ) -> Result<(), GraphError> {
        let qualities = &qualities[..bases.len()];
        let read = self.bases.len();
        let mut end = 0;
        while end < bases.len() {
            let start = end;
            end += self.usable_bases(&bases[start..], &qualities[start..]);
            if end > start && end - start >= self.kmer_size {
                if self.already_built {
                    return Err(GraphError::AlreadyBuilt);
                }
                let copied = self.bases.len() - read;
                self.bases.extend_from_slice(&bases[copied..end]);
                self.push_sequence(
                    sample,
                    SequenceForKmers {
                        read,
                        start,
                        stop: end,
                        count: 1,
                        is_ref: false,
                    },
                );
            }
            // Past the base that ended the run.
            end += 1;
        }
        Ok(())
    }

    /// How many bases are usable one after the other from the first on, sixteen at a time for as
    /// long as all of them are.
    fn usable_bases(&self, bases: &[u8], qualities: &[u8]) -> usize {
        let usable =
            |(base, quality): (&u8, &u8)| self.base_is_usable_for_assembly(*base, *quality);
        let (blocks, _) = bases.as_chunks::<16>();
        let blocks = blocks.iter().zip(qualities.as_chunks::<16>().0);
        let all = |(bases, qualities): &(&[u8; 16], &[u8; 16])| {
            let block = bases.iter().zip(*qualities);
            block.fold(true, |all, base| all & usable(base))
        };
        let sure = 16 * blocks.take_while(all).count();
        let rest = bases[sure..].iter().zip(&qualities[sure..]);
        sure + rest.take_while(|base| usable(*base)).count()
    }

    /// `baseIsUsableForAssembly`: not an `N` (upper case only, as `BaseUtils.Base.N.base` is), and
    /// at the minimum quality.
    fn base_is_usable_for_assembly(&self, base: u8, quality: u8) -> bool {
        (base != b'N') & (quality as i8 >= self.min_base_quality as i8)
    }

    /// `buildGraphIfNecessary`.
    pub fn build_graph_if_necessary(&mut self) -> Result<(), GraphError> {
        if self.already_built {
            return Ok(());
        }
        // `preprocessReads()`: the linked graph tracks no non-unique k-mers.
        if !self.linked {
            self.non_unique = self.determine_non_uniques();
        }

        let bases = std::mem::take(&mut self.bases);
        let pending = std::mem::take(&mut self.pending);
        // Room for the reference and for as many k-mers more, which most graphs stay within.
        let first = pending.iter().flat_map(|(_, sequences)| sequences).next();
        self.reserve(2 * first.map_or(0, |sequence| sequence.stop));
        let mut reference = ReferenceWalk::default();
        for (_, sequences) in &pending {
            for sequence in sequences {
                let bases = &bases[sequence.read..][..sequence.stop];
                self.thread_sequence(sequence, bases, &mut reference)?;
            }
            reference.count(&mut self.edges);
            for edge in &mut self.edges {
                edge.flush_single_sample_multiplicity();
            }
        }
        // `shouldRemoveReadsAfterGraphConstruction()`: the linked graph keeps them, to thread
        // junction trees.
        if self.linked {
            (self.pending, self.bases) = (pending, bases);
        }
        self.already_built = true;
        for vertex in self.kmer_entries.iter().flatten() {
            self.vertices[*vertex].additional_info = "+";
        }
        Ok(())
    }

    fn reserve(&mut self, more: usize) {
        self.vertices.reserve(more);
        self.vertex_alive.reserve(more);
        self.outgoing.reserve(more);
        self.incoming.reserve(more);
        self.edges.reserve(more);
        self.edge_alive.reserve(more);
        self.kmer_entries.reserve(more);
        self.kmer_index.reserve(more);
    }

    /// `determineNonUniques`: every k-mer seen twice within any one pending sequence.
    fn determine_non_uniques(&self) -> FxHashSet<Vec<u8>> {
        let k = self.kmer_size;
        let sequences = || self.pending.iter().flat_map(|(_, sequences)| sequences);
        // `determineNonUniqueKmers` starts at 0, not at `start`.
        let bases = |sequence: &SequenceForKmers| &self.bases[sequence.read..][..sequence.stop];
        let reference = sequences().find(|sequence| sequence.is_ref);
        let reference = reference.map_or(&[][..], bases);
        let longest = sequences().map(|sequence| sequence.stop).max();

        let mut non_unique = FxHashSet::default();
        let mut keep = |bases: &[u8], starts: &[usize]| {
            non_unique.extend(starts.iter().map(|&start| bases[start..start + k].to_vec()));
        };
        let (mut kmers, repeated) = RepeatedKmers::new(reference, k, longest.unwrap_or(0));
        keep(reference, &repeated);
        let mut sequences = sequences().peekable();
        while let Some(sequence) = sequences.next() {
            // Of a read's runs, each holds the bases of those before it.
            if sequences
                .peek()
                .is_none_or(|next| next.read != sequence.read)
            {
                keep(bases(sequence), kmers.find(bases(sequence)));
            }
        }
        non_unique
    }

    /// `findStart`: 0 for the reference, else the first position in `start .. stop - k` whose
    /// k-mer may start a thread.
    fn find_start(&self, sequence: &SequenceForKmers, bases: &[u8]) -> Option<usize> {
        if sequence.is_ref {
            return Some(0);
        }
        let k = self.kmer_size;
        let end = sequence.stop.checked_sub(k)?;
        (sequence.start..end).find(|&i| self.is_threading_start(&bases[i..i + k]))
    }

    /// `isThreadingStart`.
    fn is_threading_start(&self, kmer: &[u8]) -> bool {
        if self.linked {
            // Its set of k-mers is never filled, so a thread that may start only at an existing
            // vertex never starts.
            return !self.start_only_at_existing_vertex;
        }
        if self.start_only_at_existing_vertex {
            self.kmer_index.contains_key(kmer)
        } else {
            !self.non_unique.contains(kmer)
        }
    }

    /// `threadSequence`, given the sequence's bases up to its stop.
    fn thread_sequence<'a>(
        &mut self,
        sequence: &SequenceForKmers,
        bases: &'a [u8],
        reference: &mut ReferenceWalk<'a>,
    ) -> Result<(), GraphError> {
        let Some(start) = self.find_start(sequence, bases) else {
            return Ok(());
        };
        let k = self.kmer_size;
        let first = self.vertices.is_empty();
        let mut vertex = self.get_or_create_kmer_vertex(&bases[start..start + k], true);

        // `INCREASE_COUNTS_BACKWARDS`.
        let before = &bases[start..start + k - 1];
        if self.increase_counts_through_branches || !reference.come_from(vertex, k, sequence.count)
        {
            self.increase_counts_in_matched_kmers(sequence.count, vertex, before);
        }

        if sequence.is_ref {
            if self.ref_source.is_some() {
                return Err(GraphError::TwoRefSources);
            }
            self.reference_path = Some(vec![vertex]);
            self.ref_source = Some(bases[sequence.start..sequence.start + k].to_vec());
        }

        let mut next = start + 1;
        while next + k <= bases.len() {
            let along = reference.follow(vertex, &bases[next + k - 1..], k, sequence.count);
            if along > 0 {
                vertex += along;
                next += along;
                continue;
            }
            vertex =
                self.extend_chain_by_one(vertex, bases, next, sequence.count, sequence.is_ref)?;
            if let Some(entered) = reference.entered.get_mut(vertex) {
                *entered = true;
            }
            if sequence.is_ref {
                if let Some(path) = self.reference_path.as_mut() {
                    path.push(vertex);
                }
            }
            next += 1;
        }
        // The linked graph may come back to a vertex, so its reference is not numbered in order.
        if sequence.is_ref && first && !self.linked {
            let mut entered = vec![false; bases.len() - k + 1];
            entered[0] = true;
            *reference = ReferenceWalk {
                bases,
                changes: vec![0; entered.len()],
                entered,
            };
        }
        Ok(())
    }

    /// `increaseCountsInMatchedKmers`: walk back along the incoming edges whose source ends in the
    /// base before, adding the sequence's count, while the vertex has one way in (or always, if
    /// counts may go through branches).
    fn increase_counts_in_matched_kmers(&mut self, count: i32, vertex: usize, before: &[u8]) {
        let Some((base, before)) = before.split_last() else {
            return;
        };
        // By index: the recursion changes multiplicities, never the incoming lists.
        for index in 0..self.incoming[vertex].len() {
            let edge = self.incoming[vertex][index];
            let previous = self.edges[edge].source;
            if self.vertices[previous].suffix() == *base
                && (self.increase_counts_through_branches || self.incoming[vertex].len() == 1)
            {
                self.edges[edge].inc_multiplicity(count);
                self.increase_counts_in_matched_kmers(count, previous, before);
            }
        }
    }

    /// `getOrCreateKmerVertex`, or `getKmerVertex(kmer, allowRefSource)` and `createVertex` where it
    /// has none: the vertex that tracks a k-mer, a new one the first time. A k-mer that is not unique
    /// is not tracked: each time it comes it has a vertex of its own.
    fn get_or_create_kmer_vertex(&mut self, kmer: &[u8], allow_ref_source: bool) -> usize {
        let is_ref_source = || self.ref_source.as_deref() == Some(kmer);
        let sequence = Kmer::from_slice(kmer);
        if (!allow_ref_source && is_ref_source()) || self.non_unique.contains(kmer) {
            return self.push_vertex(sequence);
        }
        match self.kmer_index.entry(sequence) {
            Entry::Occupied(entry) => {
                self.kmer_entries[*entry.get()].expect("a k-mer in the map has a vertex")
            }
            Entry::Vacant(entry) => {
                entry.insert(self.kmer_entries.len());
                self.kmer_entries.push(Some(self.vertices.len()));
                self.push_vertex(Kmer::from_slice(kmer))
            }
        }
    }

    /// `getKmerVertex(kmer, true)`.
    fn kmer_vertex(&self, kmer: &[u8]) -> Option<usize> {
        self.kmer_index
            .get(kmer)
            .and_then(|&entry| self.kmer_entries[entry])
    }

    /// `addVertex(new MultiDeBruijnVertex(sequence))`.
    fn push_vertex(&mut self, sequence: Kmer) -> usize {
        self.vertices.push(Vertex {
            sequence,
            additional_info: "",
        });
        self.vertex_alive.push(true);
        self.live_vertices += 1;
        self.outgoing.push(EdgeList::new());
        self.incoming.push(EdgeList::new());
        self.vertices.len() - 1
    }

    /// `extendChainByOne`.
    fn extend_chain_by_one(
        &mut self,
        previous: usize,
        sequence: &[u8],
        kmer_start: usize,
        count: i32,
        is_ref: bool,
    ) -> Result<usize, GraphError> {
        let next_base = sequence[kmer_start + self.kmer_size - 1];
        for &edge in &self.outgoing[previous] {
            let edge = &mut self.edges[edge];
            if edge.suffix == next_base {
                edge.inc_multiplicity(count);
                return Ok(edge.target);
            }
        }

        let kmer = &sequence[kmer_start..kmer_start + self.kmer_size];
        // `getNextKmerVertexForChainExtension`: the linked graph merges into any tracked k-mer,
        // the reference source's included, and never refuses.
        let known = self.vertices.len();
        let next = self.get_or_create_kmer_vertex(kmer, self.linked);
        if is_ref && next < known && !self.linked {
            return Err(GraphError::UniqueVertexOnReference);
        }
        self.add_edge(previous, next, is_ref, count);
        Ok(next)
    }

    fn add_edge(&mut self, source: usize, target: usize, is_ref: bool, multiplicity: i32) {
        let edge = self.edges.len();
        self.edges.push(Edge::new(
            (source, target),
            self.vertices[target].suffix(),
            is_ref,
            multiplicity,
            self.pruning_samples,
        ));
        self.edge_alive.push(true);
        self.outgoing[source].push(edge);
        self.incoming[target].push(edge);
    }

    /// `isLowQualityGraph()`: more than a quarter as many non-unique k-mers as tracked ones.
    pub fn is_low_quality_graph(&self) -> bool {
        !self.linked && self.non_unique.len() * 4 > self.kmer_to_vertex().count()
    }

    /// `isRefSource(v)`: no incoming reference edge and an outgoing one, or the only vertex.
    pub fn is_ref_source(&self, vertex: usize) -> bool {
        if self.incoming[vertex].iter().any(|&e| self.edges[e].is_ref) {
            return false;
        }
        if self.outgoing[vertex].iter().any(|&e| self.edges[e].is_ref) {
            return true;
        }
        self.vertex_count() == 1
    }

    /// `isRefSink(v)`.
    pub fn is_ref_sink(&self, vertex: usize) -> bool {
        if self.outgoing[vertex].iter().any(|&e| self.edges[e].is_ref) {
            return false;
        }
        if self.incoming[vertex].iter().any(|&e| self.edges[e].is_ref) {
            return true;
        }
        self.vertex_count() == 1
    }

    /// `getReferenceSourceVertex()`: the first vertex, in vertex order, that is a reference source.
    pub fn reference_source_vertex(&self) -> Option<usize> {
        if self.linked {
            return self
                .reference_path
                .as_ref()
                .and_then(|path| path.first().copied());
        }
        self.vertex_ids().find(|&v| self.is_ref_source(v))
    }

    /// `getReferenceSinkVertex()`.
    pub fn reference_sink_vertex(&self) -> Option<usize> {
        if self.linked {
            return self
                .reference_path
                .as_ref()
                .and_then(|path| path.last().copied());
        }
        self.vertex_ids().find(|&v| self.is_ref_sink(v))
    }

    /// `hasCycles()`: JGraphT's `CycleDetector.detectCycles()`, a self-loop included. Only the
    /// answer is observable, so any traversal will do.
    pub fn has_cycles(&self) -> bool {
        // 0 unvisited, 1 on the current path, 2 finished.
        let mut state = vec![0u8; self.vertices.len()];
        for root in self.vertex_ids() {
            if state[root] != 0 {
                continue;
            }
            let mut stack: Vec<(usize, usize)> = vec![(root, 0)];
            state[root] = 1;
            while let Some(&mut (vertex, ref mut next)) = stack.last_mut() {
                if *next < self.outgoing[vertex].len() {
                    let target = self.edges[self.outgoing[vertex][*next]].target;
                    *next += 1;
                    match state[target] {
                        1 => return true,
                        0 => {
                            state[target] = 1;
                            stack.push((target, 0));
                        }
                        _ => {}
                    }
                } else {
                    state[vertex] = 2;
                    stack.pop();
                }
            }
        }
        false
    }

    /// `inDegreeOf(v)`.
    pub fn in_degree(&self, vertex: usize) -> usize {
        self.incoming[vertex].len()
    }

    /// `outDegreeOf(v)`.
    pub fn out_degree(&self, vertex: usize) -> usize {
        self.outgoing[vertex].len()
    }

    /// `getSources()`: the vertices with no incoming edge, in vertex order.
    pub fn sources(&self) -> Vec<usize> {
        self.vertex_ids()
            .filter(|&v| self.in_degree(v) == 0)
            .collect()
    }

    /// `getSinks()`.
    pub fn sinks(&self) -> Vec<usize> {
        self.vertex_ids()
            .filter(|&v| self.out_degree(v) == 0)
            .collect()
    }

    /// `removeEdge(e)`: out of the edge set and both endpoints' lists, the rest in order.
    pub fn remove_edge(&mut self, edge: usize) {
        if !self.edge_alive[edge] {
            return;
        }
        self.edge_alive[edge] = false;
        let Edge { source, target, .. } = self.edges[edge];
        self.outgoing[source].retain(|e| *e != edge);
        self.incoming[target].retain(|e| *e != edge);
    }

    /// `AbstractReadThreadingGraph.removeVertex`: JGraphT's (its edges first, then the vertex),
    /// and the vertex's sequence out of the k-mer map, whichever vertex the entry pointed to.
    pub fn remove_vertex(&mut self, vertex: usize) {
        if !self.vertex_alive[vertex] {
            return;
        }
        let touching: EdgeList = self.outgoing[vertex]
            .iter()
            .chain(self.incoming[vertex].iter())
            .copied()
            .collect();
        for edge in touching {
            self.remove_edge(edge);
        }
        self.vertex_alive[vertex] = false;
        self.live_vertices -= 1;
        if let Some(entry) = self.kmer_index.remove(&self.vertices[vertex].sequence) {
            self.kmer_entries[entry] = None;
        }
    }

    /// `AbstractReadThreadingGraph.removeSingletonOrphanVertices`: every vertex with no edge at
    /// all. Unlike `BaseGraph`'s, it does not spare an isolated reference source.
    pub fn remove_singleton_orphan_vertices(&mut self) {
        let orphans: Vec<usize> = self
            .vertex_ids()
            .filter(|&v| self.in_degree(v) == 0 && self.out_degree(v) == 0)
            .collect();
        for vertex in orphans {
            self.remove_vertex(vertex);
        }
    }

    /// `removePathsNotConnectedToRef`: keep only the vertices reachable forward from the reference
    /// source and backward from the reference sink. The reference removes them from a `HashSet`,
    /// in hash order, but the result of removing a set does not depend on the order.
    pub fn remove_paths_not_connected_to_ref(&mut self) -> Result<(), GraphError> {
        let (Some(source), Some(sink)) =
            (self.reference_source_vertex(), self.reference_sink_vertex())
        else {
            return Err(GraphError::NoReferenceSourceOrSink);
        };
        let forward = self.reachable(source, true);
        let backward = self.reachable(sink, false);
        let doomed: Vec<usize> = self
            .vertex_ids()
            .filter(|&v| !(forward[v] && backward[v]))
            .collect();
        for vertex in doomed {
            self.remove_vertex(vertex);
        }
        if self.sinks().len() > 1 {
            return Err(GraphError::MoreThanOneSink);
        }
        if self.sources().len() > 1 {
            return Err(GraphError::MoreThanOneSource);
        }
        Ok(())
    }

    /// The vertices reachable from `start` along outgoing edges (or incoming ones), `start`
    /// included: `BaseGraphIterator`, of which only the membership is read.
    fn reachable(&self, start: usize, forward: bool) -> Vec<bool> {
        let mut seen = vec![false; self.vertices.len()];
        let mut stack = vec![start];
        seen[start] = true;
        while let Some(vertex) = stack.pop() {
            let edges = if forward {
                &self.outgoing[vertex]
            } else {
                &self.incoming[vertex]
            };
            for &edge in edges {
                let next = if forward {
                    self.edges[edge].target
                } else {
                    self.edges[edge].source
                };
                if !seen[next] {
                    seen[next] = true;
                    stack.push(next);
                }
            }
        }
        seen
    }
}

impl ReadThreadingGraph {
    /// `getAdditionalSequence(v)`: the whole k-mer at a source, else its last base.
    pub fn additional_sequence(&self, vertex: usize) -> Vec<u8> {
        if self.in_degree(vertex) == 0 {
            self.vertices[vertex].sequence.to_vec()
        } else {
            vec![self.vertices[vertex].suffix()]
        }
    }

    /// `JunctionTreeLinkedDeBruijnGraph.getReferenceBytes(from, to, true, true)`: from the first
    /// occurrence of `from` on the reference path to the last of `to`.
    pub fn linked_reference_bytes(&self, from: usize, to: usize) -> Vec<u8> {
        let path = self.reference_path.as_deref().unwrap_or(&[]);
        let from_index = path.iter().position(|&v| v == from);
        let to_index = path.iter().rposition(|&v| v == to);
        let mut bytes = self.additional_sequence_as_source(from);
        let start = from_index.map(|i| i as isize).unwrap_or(-1) + 1;
        let end = to_index.map(|i| i as isize).unwrap_or(-1);
        let mut i = start;
        while i < end {
            bytes.extend(self.additional_sequence(path[i as usize]));
            i += 1;
        }
        bytes.extend(self.additional_sequence(to));
        bytes
    }

    /// `getAdditionalSequence(v, true)`: the whole k-mer.
    fn additional_sequence_as_source(&self, vertex: usize) -> Vec<u8> {
        self.vertices[vertex].sequence.to_vec()
    }

    /// `addVertex` and `addEdge(source, target)` for the symbolic end the junction trees need: the
    /// edge factory's default edge, multiplicity one and not on the reference.
    fn add_symbolic_end(&mut self, sink: usize) -> usize {
        let vertex = self.push_vertex(Kmer::from_slice(b"_"));
        let edge = self.edges.len();
        self.add_edge(sink, vertex, false, 1);
        edge
    }
}

/// A `Path` as `ChainPruner.findChain` builds it: its edges in order, and the vertex it ends on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chain {
    pub edges: Vec<usize>,
    pub last_vertex: usize,
}

impl Chain {
    /// `getVertices()`: the first edge's source, then every edge's target.
    pub fn vertices(&self, graph: &ReadThreadingGraph) -> Vec<usize> {
        let mut out = vec![graph.edge(self.edges[0]).source];
        out.extend(self.edges.iter().map(|&e| graph.edge(e).target));
        out
    }
}

/// `ChainPruner.findAllChains`: from every source, and then from the end of every chain found,
/// the maximal linear chain behind each outgoing edge. A chain stops at a vertex with other than
/// one way out, more than one way in, or that is the chain's own start.
pub fn find_all_chains(graph: &ReadThreadingGraph) -> Vec<Chain> {
    let mut starts: std::collections::VecDeque<usize> = graph.sources().into();
    let mut seen: HashSet<usize> = starts.iter().copied().collect();
    let mut chains = Vec::new();
    while let Some(start) = starts.pop_front() {
        for &edge in graph.outgoing_edges(start) {
            let chain = find_chain(graph, edge);
            if seen.insert(chain.last_vertex) {
                starts.push_back(chain.last_vertex);
            }
            chains.push(chain);
        }
    }
    chains
}

fn find_chain(graph: &ReadThreadingGraph, start: usize) -> Chain {
    let mut edges = vec![start];
    let first = graph.edge(start).source;
    let mut last = graph.edge(start).target;
    loop {
        if graph.out_degree(last) != 1 || graph.in_degree(last) > 1 || last == first {
            break;
        }
        let next = graph.outgoing_edges(last)[0];
        edges.push(next);
        last = graph.edge(next).target;
    }
    Chain {
        edges,
        last_vertex: last,
    }
}

/// `LowWeightChainPruner.pruneLowWeightChains`: remove every chain whose edges are all
/// non-reference with a pruning multiplicity under `prune_factor`, then the orphans.
pub fn prune_low_weight_chains(graph: &mut ReadThreadingGraph, prune_factor: i32) {
    let chains = find_all_chains(graph);
    let doomed: Vec<Chain> = chains
        .into_iter()
        .filter(|chain| {
            chain.edges.iter().all(|&e| {
                let edge = graph.edge(e);
                edge.pruning_multiplicity() < prune_factor && !edge.is_ref
            })
        })
        .collect();
    for chain in doomed {
        for edge in chain.edges {
            graph.remove_edge(edge);
        }
    }
    graph.remove_singleton_orphan_vertices();
}

/// `Path.getBases()`: the first vertex's whole sequence, then each following vertex's last base
/// (`MultiDeBruijnVertex.getAdditionalSequence(false)` is the suffix).
pub fn chain_bases(graph: &ReadThreadingGraph, chain: &Chain) -> Vec<u8> {
    let mut bases = graph
        .vertex(graph.edge(chain.edges[0]).source)
        .sequence
        .to_vec();
    for &edge in &chain.edges {
        bases.push(graph.vertex(graph.edge(edge).target).suffix());
    }
    bases
}

/// `BaseUtils.BASES_COMPARATOR`: signed bytes in order, then length.
pub(crate) fn compare_bases(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    for (x, y) in a.iter().zip(b) {
        let order = (*x as i8).cmp(&(*y as i8));
        if order != std::cmp::Ordering::Equal {
            return order;
        }
    }
    a.len().cmp(&b.len())
}

/// `Double.compare`: `-0.0` below `0.0`, NaN above everything, NaN equal to NaN.
pub(crate) fn java_double_compare(a: f64, b: f64) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    if a < b {
        return Ordering::Less;
    }
    if a > b {
        return Ordering::Greater;
    }
    let (a, b) = (java_double_bits(a), java_double_bits(b));
    a.cmp(&b)
}

/// `Double.doubleToLongBits`: every NaN collapsed to the canonical one.
fn java_double_bits(value: f64) -> i64 {
    if value.is_nan() {
        0x7ff8_0000_0000_0000
    } else {
        value.to_bits() as i64
    }
}

/// The parameters of `AdaptiveChainPruner`.
#[derive(Debug, Clone, Copy)]
pub struct AdaptivePruning {
    pub initial_error_probability: f64,
    pub log_odds_threshold: f64,
    pub seeding_log_odds_threshold: f64,
    pub max_unpruned_variants: i32,
}

/// `AdaptiveChainPruner.chainLogOdds`: the log odds that the chain is real against the edges
/// leaving its first vertex (left) and entering its last (right), zero at a source or a sink.
///
/// `None` where `QualityUtils.errorProbToQual` throws on the error rate.
pub fn chain_log_odds(
    graph: &ReadThreadingGraph,
    chain: &Chain,
    error_rate: f64,
) -> Option<(f64, f64)> {
    let first = graph.edge(chain.edges[0]).source;
    let last = chain.last_vertex;
    let multiplicity =
        |edges: &[usize]| -> i32 { edges.iter().map(|&e| graph.edge(e).multiplicity).sum() };
    let left_total = multiplicity(graph.outgoing_edges(first));
    let right_total = multiplicity(graph.incoming_edges(last));
    let left = graph.edge(chain.edges[0]).multiplicity;
    let right = graph
        .edge(*chain.edges.last().expect("a chain has an edge"))
        .multiplicity;
    let left_odds = if graph.in_degree(first) == 0 {
        0.0
    } else {
        crate::mutect_engine::log_likelihood_ratio_from_error(left_total - left, left, error_rate)?
    };
    let right_odds = if graph.out_degree(last) == 0 {
        0.0
    } else {
        crate::mutect_engine::log_likelihood_ratio_from_error(
            right_total - right,
            right,
            error_rate,
        )?
    };
    Some((left_odds, right_odds))
}

/// `AdaptiveChainPruner.likelyErrorChains`: grow a subgraph of good chains from seeds, along chains
/// whose log odds pass the threshold, and answer every chain left out, in chain order.
pub fn likely_error_chains(
    graph: &ReadThreadingGraph,
    chains: &[Chain],
    error_rate: f64,
    params: &AdaptivePruning,
) -> Option<Vec<usize>> {
    let odds: Vec<(f64, f64)> = chains
        .iter()
        .map(|chain| chain_log_odds(graph, chain, error_rate))
        .collect::<Option<_>>()?;
    let first_vertex = |c: usize| graph.edge(chains[c].edges[0]).source;
    let starts_on_ref = |c: usize| graph.edge(chains[c].edges[0]).is_ref;

    // `ArrayListMultimap`s: per vertex, its chains in chain order.
    let n = graph.vertices.len();
    let mut seedable: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut good_incoming: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut good_outgoing: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (c, chain) in chains.iter().enumerate() {
        let (left, right) = odds[c];
        if right >= params.log_odds_threshold || starts_on_ref(c) {
            good_incoming[chain.last_vertex].push(c);
        }
        if left >= params.log_odds_threshold || starts_on_ref(c) {
            good_outgoing[first_vertex(c)].push(c);
        }
        if right >= params.seeding_log_odds_threshold && left >= params.seeding_log_odds_threshold {
            seedable[first_vertex(c)].push(c);
            seedable[chain.last_vertex].push(c);
        }
    }

    let bases: Vec<Vec<u8>> = chains
        .iter()
        .map(|chain| chain_bases(graph, chain))
        .collect();
    let mut queue = PriorityQueue::new(|a: &(usize, f64), b: &(usize, f64)| {
        java_double_compare(-a.1, -b.1)
            .then_with(|| {
                compare_bases(
                    &graph.vertex(first_vertex(a.0)).sequence,
                    &graph.vertex(first_vertex(b.0)).sequence,
                )
            })
            .then_with(|| compare_bases(&bases[a.0], &bases[b.0]))
    });

    queue.push((max_weight_chain(graph, chains), f64::INFINITY));
    // The seeding loop walks the multimap's keys in hash order; it only offers chains to the
    // queue and marks vertices processed, and neither depends on the order of the offers.
    let mut processed = vec![false; n];
    for vertex in graph.vertex_ids() {
        if seedable[vertex].len() > 2 {
            for &c in &good_outgoing[vertex] {
                queue.push((c, odds[c].0));
            }
            for &c in &good_incoming[vertex] {
                queue.push((c, odds[c].1));
            }
            processed[vertex] = true;
        }
    }

    let mut good = vec![false; chains.len()];
    let mut has_good_outgoing = vec![false; n];
    let mut variant_count = 0;
    while !queue.is_empty() && variant_count <= params.max_unpruned_variants {
        let (c, _) = queue.pop().expect("not empty");
        if good[c] {
            continue;
        }
        good[c] = true;
        let first = first_vertex(c);
        let new_variant = has_good_outgoing[first];
        has_good_outgoing[first] = true;
        if new_variant {
            variant_count += 1;
        }
        if new_variant && variant_count > params.max_unpruned_variants {
            continue;
        }
        for vertex in [first, chains[c].last_vertex] {
            if !processed[vertex] {
                for &other in &good_outgoing[vertex] {
                    queue.push((other, odds[other].0));
                }
                for &other in &good_incoming[vertex] {
                    queue.push((other, odds[other].1));
                }
                processed[vertex] = true;
            }
        }
    }
    Some((0..chains.len()).filter(|&c| !good[c]).collect())
}

/// `getMaxWeightChain`: the chain holding the heaviest edge, then the longest, then the first
/// vertex's bases; `Stream.max` keeps the FIRST of equals.
fn max_weight_chain(graph: &ReadThreadingGraph, chains: &[Chain]) -> usize {
    let key = |c: usize| {
        let heaviest = chains[c]
            .edges
            .iter()
            .map(|&e| graph.edge(e).multiplicity)
            .max()
            .unwrap_or(0);
        (heaviest, chains[c].edges.len())
    };
    let mut best = 0;
    for c in 1..chains.len() {
        let order = key(c).cmp(&key(best)).then_with(|| {
            compare_bases(
                &graph.vertex(graph.edge(chains[c].edges[0]).source).sequence,
                &graph
                    .vertex(graph.edge(chains[best].edges[0]).source)
                    .sequence,
            )
        });
        // `BinaryOperator.maxBy`: `compare(a, b) >= 0 ? a : b`, a being the running best.
        if order == std::cmp::Ordering::Greater {
            best = c;
        }
    }
    best
}

/// `AdaptiveChainPruner.chainsToRemove`: a first pass at the initial error rate estimates the
/// graph's own error rate (the multiplicity of the probable error chains' last edges over every
/// chain edge's), and a second pass at that rate decides; a chain touching the reference is kept.
pub fn adaptive_chains_to_remove(
    graph: &ReadThreadingGraph,
    chains: &[Chain],
    params: &AdaptivePruning,
) -> Result<Vec<usize>, GraphError> {
    if chains.is_empty() {
        return Ok(Vec::new());
    }
    let refused = |rate: f64| {
        let rate = crate::tsv_table::java_double_to_string(rate);
        GraphError::InvalidSequence(format!("errorRate must be good probability but got {rate}"))
    };
    let initial = params.initial_error_probability;
    let probable =
        likely_error_chains(graph, chains, initial, params).ok_or_else(|| refused(initial))?;
    let error_count: i32 = probable
        .iter()
        .map(|&c| {
            graph
                .edge(*chains[c].edges.last().expect("an edge"))
                .multiplicity
        })
        .sum();
    let total_bases: i32 = chains
        .iter()
        .map(|chain| {
            chain
                .edges
                .iter()
                .map(|&e| graph.edge(e).multiplicity)
                .sum::<i32>()
        })
        .sum();
    let error_rate = f64::from(error_count) / f64::from(total_bases);
    let likely = likely_error_chains(graph, chains, error_rate, params)
        .ok_or_else(|| refused(error_rate))?;
    Ok(likely
        .into_iter()
        .filter(|&c| !chains[c].edges.iter().any(|&e| graph.edge(e).is_ref))
        .collect())
}

/// `AdaptiveChainPruner.pruneLowWeightChains`: `ChainPruner`'s removal with the adaptive choice.
pub fn prune_adaptive(
    graph: &mut ReadThreadingGraph,
    params: &AdaptivePruning,
) -> Result<(), GraphError> {
    let chains = find_all_chains(graph);
    let doomed = adaptive_chains_to_remove(graph, &chains, params)?;
    for c in doomed {
        for &edge in &chains[c].edges {
            graph.remove_edge(edge);
        }
    }
    graph.remove_singleton_orphan_vertices();
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_reference_alone_is_one_chain_of_reference_edges() {
        let mut graph = ReadThreadingGraph::new(4, 10, 1);
        graph.add_sequence(b"ACGTTGCA", true).unwrap();
        graph.build_graph_if_necessary().unwrap();
        assert_eq!(graph.vertex_count(), 5);
        assert_eq!(graph.edge_count(), 4);
        assert!(graph
            .edge_ids()
            .all(|e| graph.edge(e).is_ref && graph.edge(e).multiplicity == 1));
        assert_eq!(graph.reference_path().unwrap(), &[0, 1, 2, 3, 4]);
        assert_eq!(graph.reference_source_vertex(), Some(0));
        assert_eq!(graph.reference_sink_vertex(), Some(4));
        assert!(!graph.has_cycles());
    }

    #[test]
    fn a_repeated_kmer_is_never_merged_into() {
        // ACGT occurs twice in the reference: two vertices, neither in the k-mer map.
        let mut graph = ReadThreadingGraph::new(4, 10, 1);
        graph.add_sequence(b"ACGTACGTT", true).unwrap();
        graph.build_graph_if_necessary().unwrap();
        let acgt = graph
            .vertex_ids()
            .filter(|&v| graph.vertex(v).sequence[..] == *b"ACGT")
            .count();
        assert_eq!(acgt, 2);
        assert!(graph.kmer_to_vertex().all(|(k, _)| k != b"ACGT"));
    }

    /// A number below `bound`, from a linear congruential generator.
    fn below(state: &mut u64, bound: usize) -> usize {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*state >> 33) as usize % bound
    }

    /// A reference and reads of it: cut short or not, with bases changed, lost and added, and with
    /// stretches that come twice, all of them of low entropy, so that short k-mers repeat too.
    fn reference_and_reads(state: &mut u64) -> (Vec<u8>, Vec<Vec<u8>>) {
        let mut reference: Vec<u8> = (0..220).map(|_| b"AACGT"[below(state, 5)]).collect();
        if below(state, 3) == 0 {
            reference.extend_from_within(100..100 + 35);
        }
        if below(state, 8) == 0 {
            reference[50] = b'N';
        }
        let reads = (0..40).map(|_| {
            let start = below(state, 150);
            let mut read = reference[start..start + 20 + below(state, 50)].to_vec();
            for _ in 0..below(state, 4) {
                let at = below(state, read.len());
                match below(state, 6) {
                    0 | 1 => read[at] = b"ACGT"[below(state, 4)],
                    2 => read.truncate(at + 1),
                    3 => drop(read.drain(at..read.len().min(at + 5))),
                    4 => read.extend_from_within(..at),
                    _ => read.insert(at, b"ACGTN"[below(state, 5)]),
                }
                read.push(b'A');
            }
            read
        });
        let reads = reads.collect();
        (reference, reads)
    }

    #[test]
    fn the_non_unique_kmers_are_those_that_come_twice_in_a_sequence() {
        let mut state = 7;
        for round in 0..60 {
            let (reference, reads) = reference_and_reads(&mut state);
            for k in [3, 10, 25, 31, 32] {
                let mut graph = ReadThreadingGraph::new(k, 10, 1);
                let mut expected = FxHashSet::default();
                // Without the reference in every third round, and not the first in every fourth.
                let known = usize::from(round % 3 != 0);
                let first = if round % 4 == 0 { 5 } else { 0 };
                let mut sequences: Vec<(&[u8], bool)> =
                    reads.iter().map(|read| (&read[..], false)).collect();
                for _ in 0..known {
                    sequences.insert(first, (&reference, true));
                }
                for (sequence, is_ref) in sequences {
                    graph.add_sequence(sequence, is_ref).unwrap();
                    let mut seen = HashSet::new();
                    let kmers = sequence.windows(k);
                    expected.extend(kmers.filter(|kmer| !seen.insert(*kmer)).map(<[u8]>::to_vec));
                }
                assert_eq!(graph.determine_non_uniques(), expected, "{round}, k = {k}");
            }
        }
    }

    #[test]
    fn following_the_reference_is_going_one_base_at_a_time() {
        let mut state = 11;
        let (mut merged, mut branches) = (0, 0);
        for round in 0..200 {
            let (reference, reads) = reference_and_reads(&mut state);
            let mut graph = ReadThreadingGraph::new([4, 10, 25][round % 3], 10, 1 + round % 2);
            graph.set_threading_start_only_at_existing_vertex(round % 5 == 0);
            graph.set_increase_counts_through_branches(round % 7 == 0);
            graph.add_sequence(&reference, true).unwrap();
            for (index, read) in reads.iter().enumerate() {
                let sample = ["s1", "s2"][index % 2];
                let quality = |_| if below(&mut state, 30) == 0 { 5 } else { 30 };
                let qualities: Vec<u8> = read.iter().map(quality).collect();
                graph.add_read(sample, read, &qualities).unwrap();
            }

            let mut by_base = graph.clone();
            by_base.non_unique = by_base.determine_non_uniques();
            let (bases, pending) = (by_base.bases.clone(), by_base.pending.clone());
            for (_, sequences) in &pending {
                for sequence in sequences {
                    let bases = &bases[sequence.read..][..sequence.stop];
                    by_base
                        .thread_sequence(sequence, bases, &mut ReferenceWalk::default())
                        .unwrap();
                }
                for edge in &mut by_base.edges {
                    edge.flush_single_sample_multiplicity();
                }
            }

            graph.build_graph_if_necessary().unwrap();
            let edges = |graph: &ReadThreadingGraph| -> Vec<(usize, usize, bool, i32, i32)> {
                let edges = graph.edge_ids().map(|edge| graph.edge(edge));
                edges
                    .map(|edge| {
                        let counts = (edge.multiplicity, edge.pruning_multiplicity());
                        (edge.source, edge.target, edge.is_ref, counts.0, counts.1)
                    })
                    .collect()
            };
            assert_eq!(edges(&graph), edges(&by_base), "round {round}");
            let kmers = |graph: &ReadThreadingGraph| -> Vec<Kmer> {
                let vertices = graph.vertex_ids().map(|vertex| graph.vertex(vertex));
                vertices.map(|vertex| vertex.sequence.clone()).collect()
            };
            assert_eq!(kmers(&graph), kmers(&by_base), "round {round}");
            assert_eq!(graph.reference_path(), by_base.reference_path());
            assert!(graph.kmer_to_vertex().eq(by_base.kmer_to_vertex()));
            let known = reference.len() - graph.kmer_size + 1;
            let into = |edge: &usize| (graph.edge(*edge).source, graph.edge(*edge).target);
            let crossing = graph.edge_ids().map(|edge| into(&edge));
            for (source, target) in crossing {
                merged += usize::from(source >= known && target < known);
                branches += usize::from(source < known && target >= known);
            }
        }
        assert!(
            merged > 500 && branches > 500,
            "{merged} back into the reference, {branches} out of it"
        );
    }

    #[test]
    fn a_reads_runs_of_usable_bases_are_its_sequences() {
        let mut state = 5;
        for _ in 0..200 {
            let length = below(&mut state, 90);
            let odd = 1 + below(&mut state, 40);
            let mut base = || b"ACGTN"[below(&mut state, 5 * odd).saturating_sub(5 * odd - 5)];
            let bases: Vec<u8> = (0..length).map(|_| base()).collect();
            let quality = |_| if below(&mut state, odd) == 0 { 9 } else { 10 };
            let qualities: Vec<u8> = (0..length).map(quality).collect();
            let mut graph = ReadThreadingGraph::new(3, 10, 1);
            graph.add_sequence(b"ACGT", true).unwrap();
            graph.add_read("s1", &bases, &qualities).unwrap();

            let usable = |at: usize| bases[at] != b'N' && qualities[at] >= 10;
            let starts = (0..length).filter(|&at| usable(at) && (at == 0 || !usable(at - 1)));
            let runs = starts.map(|start| {
                let stop = (start..length).find(|&at| !usable(at)).unwrap_or(length);
                (start, stop, &bases[..stop])
            });
            let runs: Vec<_> = runs.filter(|(start, stop, _)| stop - start >= 3).collect();
            let kept = graph.pending.get(1).map_or(&[][..], |(_, runs)| runs);
            let kept: Vec<_> = (kept.iter())
                .map(|run| (run.start, run.stop, &graph.bases[run.read..][..run.stop]))
                .collect();
            assert_eq!(kept, runs);
        }
    }

    #[test]
    fn the_pruning_multiplicity_keeps_the_largest_per_sample_counts() {
        let mut edge = Edge::new((0, 1), b'A', false, 3, 2);
        edge.flush_single_sample_multiplicity();
        edge.inc_multiplicity(1);
        edge.flush_single_sample_multiplicity();
        // Queue was [3, 3], then 1 joined and the smallest left: [3, 3].
        assert_eq!(edge.pruning_multiplicity(), 3);
        assert_eq!(edge.multiplicity, 4);
    }

    #[test]
    fn a_weight_one_bubble_is_pruned_and_the_reference_kept() {
        let reference = b"ACGTTGCATGTCGCATGATGCATGAGAG";
        let mut read = reference.to_vec();
        read[14] = b'T';
        let mut graph = ReadThreadingGraph::new(10, 10, 1);
        graph.add_sequence(reference, true).unwrap();
        graph.add_read("s1", &read, &vec![30; read.len()]).unwrap();
        graph.build_graph_if_necessary().unwrap();
        assert!(graph.vertex_count() > reference.len() - 9);
        prune_low_weight_chains(&mut graph, 2);
        assert_eq!(graph.vertex_count(), reference.len() - 9);
        assert!(graph.edge_ids().all(|e| graph.edge(e).is_ref));
    }
}
