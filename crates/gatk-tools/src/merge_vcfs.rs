//! `MergeVcfs`, ported from `picard.vcf.MergeVcfs` (Picard 3.4.0).
//!
//! Several already-sorted VCFs merged by a heap, under a header smart-merged from all of them. The
//! sibling of [`crate::sort_vcf`], and three of its differences are worth naming.
//!
//! # An input that is not sorted is a refusal, not a repair
//!
//! `MergingIterator` checks each iterator's next element against the last one it emitted and throws
//! when the order breaks. The message names the comparator class and no file at all, so an input of
//! twenty files gives no clue which one was wrong.
//!
//! # A tie is not decided by the order the inputs were given
//!
//! `SortVcf` adds every record to one collection and its sort is stable, so its ties follow the
//! input order. Here the heap is over ITERATORS, and the tie falls out of the heap's own discipline
//! rather than out of the input order: both orders of the same pair write the same file, which the
//! golden's `two-files` and `reversed` pin.
//!
//! Reproducing that needs the heap itself, not a stable merge. The merge runs through the shared
//! `gatk_engine::priority_queue::PriorityQueue`, the array-backed binary heap `java.util.PriorityQueue`
//! documents, with the tie rules recorded in `docs/jdk-derived-code-rewritten-from-behaviour.md`:
//! an offered element moves up only past a parent it is STRICTLY smaller than. On a tie the element
//! already nearer the root stays there, which is why the stream that reached the root first keeps
//! winning whatever order the files were given in.
//!
//! # Two comments collapse into one
//!
//! Every `CO=` is added as a header line keyed `MergeVcfs.comment`, and the smart merge keys
//! unstructured lines by their key, so a second note silently replaces nothing and disappears.
//!
//! # The contig check is about indices
//!
//! `isCompatible` requires every contig a later file declares to sit at the SAME index as in the
//! first. A file declaring a subset therefore fails as surely as one declaring a reordering: the
//! subset shifts the index of everything after what it dropped.

use std::cell::{Cell, RefCell};
use std::cmp::Ordering;

use gatk_engine::feature_reader::{read_vcf_with, GenotypeParsing};
use gatk_engine::priority_queue::PriorityQueue;
use htsjdk_vcf::comparator::VariantContextComparator;
use htsjdk_vcf::header::{HeaderLine, VcfHeader};
use htsjdk_vcf::merge::{smart_merge_headers, Source};
use htsjdk_vcf::variant::VariantContext;
use htsjdk_vcf::vcf_file::write_vcf;

/// The key every `CO=` becomes.
pub const COMMENT_KEY: &str = "MergeVcfs.comment";

/// What the tool refuses. The two that name a path carry the golden's mask in its place.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MergeError {
    /// An input with no contig lines and no dictionary supplied.
    MissingDictionary,
    /// A later input whose contigs are not at the same indices as the first's.
    IncompatibleContigs,
    /// A later input whose sorted sample names are not the first's.
    DifferentSamples,
    /// An input whose own records are out of order.
    UnsortedInput,
    /// The reader, the merge or the writer refused.
    Vcf(String, String),
}

impl MergeError {
    pub fn java_class(&self) -> &str {
        match self {
            MergeError::MissingDictionary
            | MergeError::IncompatibleContigs
            | MergeError::DifferentSamples => "java.lang.IllegalArgumentException",
            MergeError::UnsortedInput => "java.lang.IllegalStateException",
            MergeError::Vcf(class, _) => class,
        }
    }

    pub fn message(&self) -> String {
        match self {
            MergeError::MissingDictionary => "A sequence dictionary must be available (either \
                 through the input file or by setting it explicitly)."
                .to_string(),
            MergeError::IncompatibleContigs => {
                "The contig entries in input path <masked> are not compatible with the others."
                    .to_string()
            }
            MergeError::DifferentSamples => {
                "Input path <masked> has sample entries that don't match the other files."
                    .to_string()
            }
            MergeError::UnsortedInput => {
                "The elements of the input Iterators are not sorted \
                 according to the comparator htsjdk.variant.variantcontext.VariantContextComparator"
                    .to_string()
            }
            MergeError::Vcf(_, message) => message.clone(),
        }
    }
}

/// The contig lines of a header, in order.
fn contig_lines(header: &VcfHeader) -> Vec<HeaderLine> {
    header
        .lines
        .iter()
        .filter(|line| matches!(line, HeaderLine::Contig { .. }))
        .cloned()
        .collect()
}

/// The `(id, index)` pairs a contig list declares.
fn contig_indices(lines: &[HeaderLine]) -> Vec<(String, i32)> {
    lines
        .iter()
        .filter_map(|line| match line {
            HeaderLine::Contig { index, fields } => {
                let id = fields
                    .iter()
                    .find(|(key, _)| key == "ID")
                    .map(|(_, value)| value.clone())
                    .unwrap_or_default();
                Some((id, *index))
            }
            _ => None,
        })
        .collect()
}

/// `isCompatible`: every contig this file declares must sit at the same index as in the first.
fn is_compatible(first: &[(String, i32)], later: &[(String, i32)]) -> bool {
    later.iter().all(|(id, index)| {
        first
            .iter()
            .any(|(known, known_index)| known == id && known_index == index)
    })
}

/// `doWork()`: every input's text in, one text out.
pub fn merge(inputs: &[String], comments: &[String]) -> Result<String, MergeError> {
    let mut checks = HeaderChecks::default();
    let mut streams: Vec<Vec<VariantContext>> = Vec::new();
    for input in inputs {
        // `MergeVcfs` never looks at a sample column, so it never parses one, as `VCFFileReader` does.
        let file = read_vcf_with(input, GenotypeParsing::Deferred).map_err(|failure| {
            MergeError::Vcf(failure.error.class().to_string(), failure.error.message())
        })?;
        checks.add(&file.header)?;
        streams.push(file.records);
    }
    let (header, comparator) = checks.finish(comments)?;

    // Each input must already be sorted, which the merging iterator checks as it goes.
    for stream in &streams {
        for pair in stream.windows(2) {
            let order = comparator
                .compare(&pair[0], &pair[1])
                .map_err(|_| MergeError::UnsortedInput)?;
            if order > 0 {
                return Err(MergeError::UnsortedInput);
            }
        }
    }

    let mut records = Vec::new();
    let streams = streams
        .iter()
        .map(|stream| stream.iter().cloned().map(Ok::<_, MergeError>))
        .collect();
    merge_sorted(streams, &comparator, |record| {
        records.push(record);
        Ok(())
    })?;

    write_vcf(&header, &records).map_err(|error| {
        MergeError::Vcf(
            "java.lang.IllegalStateException".to_string(),
            format!("{error:?}"),
        )
    })
}

/// The header checks `doWork` makes of each input as it opens it, in input order, and the merged
/// header they leave.
#[derive(Default)]
pub struct HeaderChecks {
    headers: Vec<VcfHeader>,
    samples: Option<Vec<String>>,
    first_contigs: Option<Vec<(String, i32)>>,
}

impl HeaderChecks {
    /// One input's header, checked against the first's.
    pub fn add(&mut self, header: &VcfHeader) -> Result<(), MergeError> {
        let contigs = contig_lines(header);
        if contigs.is_empty() {
            return Err(MergeError::MissingDictionary);
        }
        let indices = contig_indices(&contigs);
        match &self.first_contigs {
            None => self.first_contigs = Some(indices),
            Some(first) => {
                if !is_compatible(first, &indices) {
                    return Err(MergeError::IncompatibleContigs);
                }
            }
        }
        let mut names = header.samples.clone();
        names.sort();
        match &self.samples {
            None => self.samples = Some(names),
            Some(first) if *first != names => return Err(MergeError::DifferentSamples),
            Some(_) => {}
        }
        // `new LinkedHashSet<>(...)`: an input whose header is one the run already has adds
        // nothing to the merge.
        if !self.headers.contains(header) {
            self.headers.push(header.clone());
        }
        Ok(())
    }

    /// The merged header, with the comments, and the comparator its contigs make.
    pub fn finish(
        self,
        comments: &[String],
    ) -> Result<(VcfHeader, VariantContextComparator), MergeError> {
        let mut headers = self.headers;
        // `COMMENT.forEach(... addMetaDataLine)` on the FIRST header only. `addMetaDataLine` adds
        // an unstructured line only when no line already carries its key, so of two comments the
        // FIRST is the one kept, whatever their values sort as.
        if let Some(header) = headers.first_mut() {
            for comment in comments {
                let taken = header.lines.iter().any(|line| match line {
                    HeaderLine::Unstructured { key, .. } | HeaderLine::Structured { key, .. } => {
                        key == COMMENT_KEY
                    }
                    _ => false,
                });
                if !taken {
                    header.lines.push(HeaderLine::Unstructured {
                        key: COMMENT_KEY.to_string(),
                        value: comment.clone(),
                    });
                }
            }
        }

        let sources: Vec<Source> = headers
            .iter()
            .map(|header| Source {
                header,
                version: None,
            })
            .collect();
        let (merged, _warnings) = smart_merge_headers(&sources, false).map_err(|error| {
            MergeError::Vcf(error.class().to_string(), error.message().to_string())
        })?;
        let mut header = VcfHeader {
            lines: merged,
            samples: self.samples.unwrap_or_default(),
        };
        header.samples.sort();

        let comparator = VariantContextComparator::from_header_lines(&contig_lines(&header))
            .map_err(|error| {
                MergeError::Vcf(error.class().to_string(), error.message().to_string())
            })?;
        Ok((header, comparator))
    }
}

/// `new MergingIterator<>(comparator, iterators)`, drained into `emit`: a `java.util.PriorityQueue`
/// of iterators, ordered by their peeked head. Equal heads leave in the order the heap's shape
/// decides, so this is the shared heap (`gatk_engine::priority_queue`, behaviour in
/// `docs/jdk-derived-code-rewritten-from-behaviour.md`) rather than a stable merge.
///
/// A stream whose next record sorts before the one it last gave, or cannot be compared with it,
/// is [`MergeError::UnsortedInput`], as the whole-list check before the merge refuses it.
pub fn merge_sorted<E: From<MergeError>>(
    mut streams: Vec<impl Iterator<Item = Result<VariantContext, E>>>,
    comparator: &VariantContextComparator,
    mut emit: impl FnMut(VariantContext) -> Result<(), E>,
) -> Result<(), E> {
    // Each stream's peeked head. A `RefCell` because the queue's comparator reads the heads while
    // the loop below replaces them; a comparison that fails is recorded in `failure` and checked
    // after each queue operation, which is where the reference would throw.
    let heads: RefCell<Vec<Option<VariantContext>>> =
        RefCell::new(Vec::with_capacity(streams.len()));
    for stream in &mut streams {
        let head = stream.next().transpose()?;
        heads.borrow_mut().push(head);
    }
    let failure = Cell::new(false);
    let mut queue = PriorityQueue::new(|left: &usize, right: &usize| {
        let heads = heads.borrow();
        let first = heads[*left].as_ref().expect("a live stream");
        let second = heads[*right].as_ref().expect("a live stream");
        match comparator.compare(first, second) {
            Ok(order) => order.cmp(&0),
            Err(_) => {
                failure.set(true);
                Ordering::Equal
            }
        }
    });
    let checked = || {
        if failure.get() {
            Err(MergeError::UnsortedInput)
        } else {
            Ok(())
        }
    };
    for stream in 0..streams.len() {
        if heads.borrow()[stream].is_some() {
            queue.push(stream);
            checked()?;
        }
    }

    while let Some(stream) = queue.pop() {
        checked()?;
        let record = heads.borrow_mut()[stream].take().expect("a live stream");
        let next = streams[stream].next().transpose()?;
        if let Some(next) = &next {
            let sorted = comparator
                .compare(&record, next)
                .map_err(|_| MergeError::UnsortedInput)?;
            if sorted > 0 {
                return Err(MergeError::UnsortedInput.into());
            }
        }
        let more = next.is_some();
        heads.borrow_mut()[stream] = next;
        emit(record)?;
        // `add`: the advanced iterator is offered again if it still has a record.
        if more {
            queue.push(stream);
            checked()?;
        }
    }
    Ok(())
}
