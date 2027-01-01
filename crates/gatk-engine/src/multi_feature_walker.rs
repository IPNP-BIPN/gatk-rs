//! `MultiFeatureWalker`, ported from `org.broadinstitute.hellbender.engine.MultiFeatureWalker`
//! (GATK 4.6.2.0).
//!
//! Several locus-sorted feature files presented as one sorted stream. It is the class under
//! `SiteDepthtoBAF`, `CondenseDepthEvidence`, `PrintSVEvidence` and the rest of the SV family, so
//! its merge order is their file order.
//!
//! # The merge is a heap, and a heap is not stable
//!
//! `MergingIterator` holds a `java.util.PriorityQueue`. Two features that compare equal come out
//! in the order the heap's shape decides, which is neither the order their files were named in nor
//! anything the comparator says: three files each holding the same interval, offered in the order
//! they were named, come out **first, third, second**. The merge therefore runs through the shared
//! [`PriorityQueue`], whose tie rules are recorded in
//! `docs/jdk-derived-code-rewritten-from-behaviour.md`.
//!
//! # A contig the dictionary does not name is not refused, it is misdiagnosed
//!
//! ```java
//! this.contigIndex = context.getDictionary().getSequenceIndex(feature.getContig());
//! ```
//!
//! `getSequenceIndex` answers `-1` for a contig it does not hold, and `-1` sorts before every named
//! contig. So a file holding chr1 then chr2, under a dictionary naming chr1 and chr3, is refused
//! with `inputs are not sorted at chr2:101`. The file is sorted. The dictionary is incomplete. The
//! message says neither.
//!
//! That path needs the input to hold a named contig too: with no overlap at all the run never
//! reaches here, the engine's own dictionary comparison refusing it first as
//! `IncompatibleSequenceDictionaries`, which is not this class's doing and is not ported here.
//!
//! # The sort check fires late, and against the same input
//!
//! `next()` polls, then draws the replacement from the **same** context and compares it against
//! the entry it just returned. So a file that goes backwards is caught only when its next record
//! is pulled, and the message names the locus of the new feature rather than of the one it should
//! have followed. It is also unreachable through an indexed file, since an unsorted file cannot be
//! indexed at all.
//!
//! # On equal sizes the new dictionary is the smaller one
//!
//! ```java
//! if ( newDict.getDictionary().size() <= curDict.getDictionary().size() ) { smallDict = newDict; ... }
//! ```
//!
//! The `<=` decides which source each half of the two refusal messages names when the two
//! dictionaries are the same size, and the reference is offered as `newDict`, so it is the one
//! called small.

use std::cmp::Ordering;
use std::collections::HashMap;

use crate::priority_queue::PriorityQueue;

/// One feature, reduced to what the merge reads and what the tool prints.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Located {
    pub contig: String,
    pub start: i32,
    pub end: i32,
    /// `Feature.toString()`, which is what `ExampleMultiFeatureWalker.apply` prints.
    pub text: String,
}

/// A dictionary and the argument it was read from, which the refusals name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DictSource {
    pub contigs: Vec<String>,
    pub source: String,
}

impl DictSource {
    /// `SAMSequenceDictionary.getSequenceIndex`, which answers -1 rather than refusing.
    pub fn sequence_index(&self, contig: &str) -> i32 {
        self.contigs
            .iter()
            .position(|name| name == contig)
            .map_or(-1, |index| index as i32)
    }
}

/// What the walk refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum WalkerError {
    /// No dictionary anywhere: a `.rd.txt` header carries sample names and a null dictionary.
    NoDictionary,
    /// A contig of the smaller dictionary is absent from the larger.
    ContigAbsent {
        contig: String,
        small_source: String,
        large_source: String,
    },
    /// The two dictionaries hold the same contigs in a different order.
    ContigsOutOfOrder {
        contig: String,
        previous: String,
        large_source: String,
        small_source: String,
    },
    /// An input went backwards, or a contig it names is missing from the dictionary.
    NotSorted { contig: String, start: i32 },
}

impl WalkerError {
    pub fn java_class(&self) -> &str {
        "org.broadinstitute.hellbender.exceptions.UserException"
    }

    pub fn message(&self) -> String {
        match self {
            WalkerError::NoDictionary => {
                // Two spaces after the full stop, as the reference writes it.
                "No dictionary found.  Provide one as --sequence-dictionary or --reference."
                    .to_string()
            }
            WalkerError::ContigAbsent {
                contig,
                small_source,
                large_source,
            } => format!(
                "Contig {contig} in the dictionary read from {small_source} does not appear in \
                 the larger dictionary read from {large_source}"
            ),
            WalkerError::ContigsOutOfOrder {
                contig,
                previous,
                large_source,
                small_source,
            } => format!(
                "Contigs out of order: Contig {contig} comes before contig {previous} in the \
                 dictionary read from {large_source}, but follows it in the dictionary read from \
                 {small_source}"
            ),
            WalkerError::NotSorted { contig, start } => {
                format!("inputs are not sorted at {contig}:{start}")
            }
        }
    }
}

/// `betterDictionary`: the larger of the two, once the smaller is known to be a subset of it in
/// the same relative order.
pub fn better_dictionary(
    new_dict: Option<DictSource>,
    current: Option<DictSource>,
) -> Result<Option<DictSource>, WalkerError> {
    let (new_dict, current) = match (new_dict, current) {
        (new_dict, None) => return Ok(new_dict),
        (None, current) => return Ok(current),
        (Some(new_dict), Some(current)) => (new_dict, current),
    };
    // The `<=` is what decides which source each refusal names when the two are the same size.
    let (small, large) = if new_dict.contigs.len() <= current.contigs.len() {
        (new_dict, current)
    } else {
        (current, new_dict)
    };
    let mut last_index: i32 = -1;
    for contig in &small.contigs {
        let index = large.sequence_index(contig);
        if index == -1 {
            return Err(WalkerError::ContigAbsent {
                contig: contig.clone(),
                small_source: small.source.clone(),
                large_source: large.source.clone(),
            });
        }
        if index <= last_index {
            return Err(WalkerError::ContigsOutOfOrder {
                contig: contig.clone(),
                previous: large.contigs[last_index as usize].clone(),
                large_source: large.source.clone(),
                small_source: small.source.clone(),
            });
        }
        last_index = index;
    }
    Ok(Some(large))
}

/// `setDictionaryAndSamples`, for the sources this walk can be given: the master dictionary, then
/// the reference, in that order.
pub fn choose_dictionary(
    master: Option<DictSource>,
    reference: Option<DictSource>,
) -> Result<DictSource, WalkerError> {
    let chosen = better_dictionary(reference, master)?;
    chosen.ok_or(WalkerError::NoDictionary)
}

/// Where a feature is, which is all the merge reads of it.
pub trait Placed {
    fn contig(&self) -> &str;
    fn start(&self) -> i32;
    fn end(&self) -> i32;
}

impl Placed for &Located {
    fn contig(&self) -> &str {
        &self.contig
    }
    fn start(&self) -> i32 {
        self.start
    }
    fn end(&self) -> i32 {
        self.end
    }
}

/// One entry of the queue: a feature, its contig's index, and the input it came from.
struct Entry<T> {
    input: usize,
    contig_index: i32,
    feature: T,
}

impl<T: Placed> Entry<T> {
    /// `PQEntry.compareTo`: contig index, then start, then end, and nothing after.
    fn compare(&self, other: &Entry<T>) -> Ordering {
        self.contig_index
            .cmp(&other.contig_index)
            .then(self.feature.start().cmp(&other.feature.start()))
            .then(self.feature.end().cmp(&other.feature.end()))
    }
}

type EntryOrder<T> = fn(&Entry<T>, &Entry<T>) -> Ordering;

/// `MergingIterator`: one feature of each input held at a time, handed over in dictionary order.
///
/// The inputs are offered in the order given, which is `FeatureManager.getAllInputs()`'s order.
/// `refuse` is the caller's error for an input out of order.
pub struct Merge<'a, T, I, E> {
    inputs: Vec<I>,
    refuse: fn(WalkerError) -> E,
    indices: HashMap<&'a str, i32>,
    heap: PriorityQueue<Entry<T>, EntryOrder<T>>,
}

impl<'a, T: Placed, E, I: Iterator<Item = Result<T, E>>> Merge<'a, T, I, E> {
    pub fn new(
        inputs: Vec<I>,
        dictionary: &'a DictSource,
        refuse: fn(WalkerError) -> E,
    ) -> Result<Self, E> {
        let mut merge = Merge {
            inputs,
            refuse,
            indices: dictionary
                .contigs
                .iter()
                .enumerate()
                .map(|(index, contig)| (contig.as_str(), index as i32))
                .collect(),
            heap: PriorityQueue::new(Entry::compare as EntryOrder<T>),
        };
        for input in 0..merge.inputs.len() {
            if let Some(entry) = merge.read(input)? {
                merge.heap.push(entry);
            }
        }
        Ok(merge)
    }

    fn read(&mut self, input: usize) -> Result<Option<Entry<T>>, E> {
        let feature = self.inputs[input].next().transpose()?;
        Ok(feature.map(|feature| Entry {
            input,
            contig_index: self.indices.get(feature.contig()).copied().unwrap_or(-1),
            feature,
        }))
    }

    /// The next feature and the index of the input it came from: `PQEntry.getHeader`, which is how
    /// a tool learns whose sample list a record is written against. The feature after it is read
    /// first, so an input that goes backwards is refused before the last one in order is handed
    /// over.
    pub fn next_feature(&mut self) -> Result<Option<(usize, T)>, E> {
        let Some(entry) = self.heap.pop() else {
            return Ok(None);
        };
        if let Some(replacement) = self.read(entry.input)? {
            if replacement.compare(&entry) == Ordering::Less {
                return Err((self.refuse)(WalkerError::NotSorted {
                    contig: replacement.feature.contig().to_string(),
                    start: replacement.feature.start(),
                }));
            }
            self.heap.push(replacement);
        }
        Ok(Some((entry.input, entry.feature)))
    }
}

/// [`Merge`] run to exhaustion over features already read.
pub fn merge(
    inputs: &[Vec<Located>],
    dictionary: &DictSource,
) -> Result<Vec<Located>, WalkerError> {
    let inputs = inputs.iter().map(|input| input.iter().map(Ok)).collect();
    let mut merge = Merge::new(inputs, dictionary, |error| error)?;
    let mut written = Vec::new();
    while let Some((_, feature)) = merge.next_feature()? {
        written.push(feature.clone());
    }
    Ok(written)
}
