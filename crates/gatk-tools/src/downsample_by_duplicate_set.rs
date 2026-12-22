//! `DownsampleByDuplicateSet`, ported from
//! `org.broadinstitute.hellbender.tools.walkers.consensus.DownsampleByDuplicateSet` and
//! `org.broadinstitute.hellbender.engine.DuplicateSetWalker` (GATK 4.6.2.0).
//!
//! Whole molecules dropped rather than reads, so that a mixture keeps its family-size
//! distribution. The tool is a hundred and five lines over a hundred and fifty of walker, and the
//! walker is where the surprises are.
//!
//! # The last duplicate set of the file escapes every rejection rule
//!
//! ```java
//! private void processLastReadSet(){
//!     if (currentReadsWithSameUMI.getReads().size() > 0){
//!         apply(currentReadsWithSameUMI, ...);
//!     }
//! }
//! ```
//!
//! No `rejectSet` call. A trailing set that is too small, or has an odd number of reads, or is
//! short on one strand, is offered to the tool anyway: at `--min-reads 4` over ten two-read
//! molecules, exactly one molecule is written, and it is the last.
//!
//! # A rejected set does not consume a random draw
//!
//! The rejection happens before `apply`, so a rejectable molecule at the FRONT of a file leaves
//! every later molecule with the decision it had before. Adding one anywhere the walker accepts it
//! would have shifted the whole sequence instead.
//!
//! # A set with an odd number of reads is rejected at the defaults
//!
//! `size() % 2 == 1` is one of the three rules, described in the source as checking that the set is
//! paired, so a three-read molecule is dropped whatever the minimums say.

use gatk_engine::java_random::JavaRandom;
use gatk_engine::reads::{ReadsDataSource, ReadsError};
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::Tag;

use crate::external_sort::ExternalSorter;
use crate::sam_output::{header_for_sam_writer, refused, write_stream, Options, Reads};
use crate::transfer_read_tags::attribute_as_string;

/// `RANDOM_SEED`.
pub const RANDOM_SEED: i64 = 142;

/// The arguments, with the walker's defaults beside the tool's own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Arguments {
    pub fraction_to_keep: f64,
    /// `DEFAULT_MINIMUM_READS_PER_SET`.
    pub minimum_reads: usize,
    /// `DEFAULT_MINIMUM_READS_PER_STRAND`.
    pub minimum_reads_per_strand: usize,
}

impl Arguments {
    /// The defaults, for a given fraction. `--fraction-to-keep` is required, so it has none.
    pub fn keeping(fraction_to_keep: f64) -> Self {
        Arguments {
            fraction_to_keep,
            minimum_reads: 1,
            minimum_reads_per_strand: 0,
        }
    }
}

/// One read, reduced to what the walker reads from it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Read {
    pub name: String,
    /// The molecule number, the part of `MI:Z:<number>/<strand>` before the slash.
    pub molecule: i32,
    /// The strand suffix, which only feeds the per-strand minimum.
    pub strand: String,
}

/// What the walk refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DownsampleError {
    /// A molecule number went backwards.
    NotSortedByMoleculeId,
    /// No read reached the walker, so the last set was never started.
    NoReads,
    /// A JVM exception thrown while a read's `MI` is parsed or added to its set.
    Jvm {
        class: &'static str,
        message: String,
    },
}

impl DownsampleError {
    pub fn java_class(&self) -> &'static str {
        match self {
            DownsampleError::NotSortedByMoleculeId => {
                "org.broadinstitute.hellbender.exceptions.UserException"
            }
            DownsampleError::NoReads => "java.lang.NullPointerException",
            DownsampleError::Jvm { class, .. } => class,
        }
    }

    pub fn message(&self) -> String {
        match self {
            DownsampleError::NotSortedByMoleculeId => {
                "The input bam must be sorted by the molecule ID (MI) tag.".to_string()
            }
            // `processLastReadSet` asks the set it never started for its reads.
            DownsampleError::NoReads => "Cannot invoke \"org.broadinstitute.hellbender.tools.walkers.consensus.ReadsWithSameUMI.getReads()\" because \"this.currentReadsWithSameUMI\" is null".to_string(),
            DownsampleError::Jvm { message, .. } => message.clone(),
        }
    }
}

/// `rejectSet`: the three rules, in the order the reference applies them.
pub fn reject_set(set: &[Read], arguments: &Arguments) -> bool {
    let strands: Vec<&str> = set.iter().map(|read| read.strand.as_str()).collect();
    rejects(&strands, arguments)
}

fn rejects(strands: &[&str], arguments: &Arguments) -> bool {
    // `MoleculeID.countStrands`, which counts the two suffixes separately.
    let count = |wanted: &str| strands.iter().filter(|strand| **strand == wanted).count();
    if count("A").min(count("B")) < arguments.minimum_reads_per_strand {
        return true;
    }
    // "Check that the read set is paired", which an odd count fails whatever the minimums say.
    if strands.len() % 2 == 1 {
        return true;
    }
    strands.len() < arguments.minimum_reads
}

/// The whole traversal: reads grouped by molecule number, each group offered or rejected, and the
/// last group offered without ever being asked.
///
/// Returns the reads written, in order.
pub fn run(reads: &[Read], arguments: &Arguments) -> Result<Vec<Read>, DownsampleError> {
    let mut walk = Walk::new(arguments);
    let mut written = Vec::new();
    for read in reads {
        let tagged = Tagged {
            mi: Some(format!("{}/{}", read.molecule, read.strand)),
            contig: "",
        };
        let (kept, error) = walk.apply(read.clone(), tagged);
        written.extend(kept);
        if let Some(error) = error {
            return Err(error);
        }
    }
    match walk.finish() {
        Ok(kept) => written.extend(kept),
        // An empty walk writes nothing; the refusal is the tool's, not the grouping's.
        Err(DownsampleError::NoReads) => {}
        Err(error) => return Err(error),
    }
    Ok(written)
}

/// A written BAM and its index, with the walk's refusal if it stopped. `closeTool` closes the
/// writer whatever happened, so a walk that throws still leaves the sets applied before it.
/// `None` is an `MI` the reference renders as an identity hash, which no port can reproduce.
pub type Downsampled = Option<((Vec<u8>, Option<Vec<u8>>), Option<DownsampleError>)>;

/// What the walker reads of a read: its `MI` as `getAttributeAsString` renders it, and its contig.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Tagged<'a> {
    mi: Option<String>,
    contig: &'a str,
}

/// `MITag.split("/")`: no slash leaves the whole string, and trailing empty fields are dropped.
fn split(tag: &str) -> Vec<&str> {
    if !tag.contains('/') {
        return vec![tag];
    }
    let mut fields: Vec<&str> = tag.split('/').collect();
    while fields.last() == Some(&"") {
        fields.pop();
    }
    fields
}

fn field(mi: &Option<String>, index: usize) -> Result<&str, DownsampleError> {
    let tag = mi.as_deref().ok_or_else(|| DownsampleError::Jvm {
        class: "java.lang.NullPointerException",
        message: "Cannot invoke \"String.split(String)\" because \"MITag\" is null".to_string(),
    })?;
    let fields = split(tag);
    fields
        .get(index)
        .copied()
        .ok_or_else(|| DownsampleError::Jvm {
            class: "java.lang.ArrayIndexOutOfBoundsException",
            message: format!("Index {index} out of bounds for length {}", fields.len()),
        })
}

/// `MoleculeID.getMoleculeNumberOfRead`.
fn number(read: &Tagged<'_>) -> Result<i32, DownsampleError> {
    let text = field(&read.mi, 0)?;
    // shortcut: Rust's i32 parse is Integer.parseInt for ASCII digits only; parseInt also takes
    // other Unicode digits, which an MI tag has never been seen to carry.
    text.parse().map_err(|_| DownsampleError::Jvm {
        class: "java.lang.NumberFormatException",
        message: format!("For input string: \"{text}\""),
    })
}

/// `MoleculeID.getStrandOfRead`.
fn strand<'a>(read: &'a Tagged<'_>) -> Result<&'a str, DownsampleError> {
    field(&read.mi, 1)
}

/// `DuplicateSetWalker.apply` over every read, then `processLastReadSet`, parsing `MI` where and
/// when the reference does: a read's number as it arrives, its strand when it starts a set or
/// when `rejectSet` counts the strands of the set it joined, and never for a later read of the
/// last set. It holds the reads of one set.
struct Walk<'a, T> {
    arguments: &'a Arguments,
    rng: JavaRandom,
    held: i32,
    current: Vec<(T, Tagged<'a>)>,
}

impl<'a, T> Walk<'a, T> {
    fn new(arguments: &'a Arguments) -> Self {
        Walk {
            arguments,
            rng: JavaRandom::new(RANDOM_SEED),
            held: 0,
            current: Vec::new(),
        }
    }

    /// `new ReadsWithSameUMI(read)`, whose `MoleculeID` reads both halves.
    fn start(&mut self, read: T, tagged: Tagged<'a>) -> Option<DownsampleError> {
        let molecule = match number(&tagged).and_then(|number| strand(&tagged).map(|_| number)) {
            Ok(molecule) => molecule,
            Err(error) => return Some(error),
        };
        self.held = molecule;
        self.current.push((read, tagged));
        None
    }

    /// One read, the reads of the set it closes when that set is kept, and the exception that
    /// stops the walk.
    fn apply(&mut self, read: T, tagged: Tagged<'a>) -> (Vec<T>, Option<DownsampleError>) {
        if self.current.is_empty() {
            return (Vec::new(), self.start(read, tagged));
        }
        let molecule = match number(&tagged) {
            Ok(molecule) => molecule,
            Err(error) => return (Vec::new(), Some(error)),
        };
        if self.held > molecule {
            return (Vec::new(), Some(DownsampleError::NotSortedByMoleculeId));
        }
        if self.held < molecule {
            // `MoleculeID.countStrands`, which reads every strand of the closing set.
            let strands = self
                .current
                .iter()
                .map(|(_, member)| strand(member))
                .collect::<Result<Vec<_>, _>>();
            let rejected = match strands {
                Ok(strands) => rejects(&strands, self.arguments),
                Err(error) => return (Vec::new(), Some(error)),
            };
            let kept = if rejected {
                self.current.clear();
                Vec::new()
            } else {
                self.offer()
            };
            return (kept, self.start(read, tagged));
        }
        // `addRead`, whose second check is `interval.contigsMatch(read)`.
        let contig = self.current[0].1.contig;
        if contig != tagged.contig {
            return (
                Vec::new(),
                Some(DownsampleError::Jvm {
                    class: "java.lang.IllegalStateException",
                    message: format!(
                        "Adding a read from another contig: set contig = {contig}, read contig = {}",
                        tagged.contig
                    ),
                }),
            );
        }
        self.current.push((read, tagged));
        (Vec::new(), None)
    }

    /// `apply(ReadsWithSameUMI)`: the draw, and the set's reads when it is kept.
    fn offer(&mut self) -> Vec<T> {
        let kept = self.rng.next_double() < self.arguments.fraction_to_keep;
        let set = self.current.drain(..);
        if kept {
            set.map(|(read, _)| read).collect()
        } else {
            Vec::new()
        }
    }

    /// `processLastReadSet`: the last set is offered without being asked.
    fn finish(&mut self) -> Result<Vec<T>, DownsampleError> {
        if self.current.is_empty() {
            return Err(DownsampleError::NoReads);
        }
        Ok(self.offer())
    }
}

/// The tool end to end, its BAM in memory: the reads the traversal hands over, walked, and what
/// was written.
pub fn downsample_with(
    source: &ReadsDataSource,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    arguments: &Arguments,
) -> Result<Downsampled, ReadsError> {
    let directory = std::env::temp_dir();
    let run = downsample_to(
        source,
        options,
        filter,
        arguments,
        &directory,
        |header, reads| {
            let index = options.create_output_bam_index;
            write_stream(Vec::new(), header, reads, index, level, deflater)
        },
    )?;
    run.map(|(written, error)| written.map(|files| (files, error)))
        .transpose()
}

/// What a sorted output holds before it spills.
const SORT_BUDGET: usize = 128 << 20;

/// The same run, its reads handed to `write` one at a time, and the walk's refusal if it stopped.
pub fn downsample_to<R>(
    source: &ReadsDataSource,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    arguments: &Arguments,
    directory: &std::path::Path,
    write: impl FnOnce(&SamHeader, &mut Reads) -> R,
) -> Result<Option<(R, Option<DownsampleError>)>, ReadsError> {
    let sequences = &source.header().sequences;
    let mut records = crate::read_walker::traverse_iter(source, &options.intervals, false, filter)?;
    let mut walk = Walk::new(arguments);
    let mut unrenderable = false;
    // `None` until the walk ends, and then what ended it.
    let mut ended: Option<Option<DownsampleError>> = None;
    let mut ready: std::vec::IntoIter<BamRecord> = Vec::new().into_iter();
    let mut kept = std::iter::from_fn(|| loop {
        if let Some(read) = ready.next() {
            return Some(Ok(read));
        }
        if ended.is_some() {
            return None;
        }
        let set = match records.next() {
            Some(Err(error)) => return Some(Err(error)),
            Some(Ok(record)) => {
                let mi = attribute_as_string(&record, "MI");
                if mi.is_none() && record.tags.get(Tag::new(b"MI")).is_some() {
                    unrenderable = true;
                    return Some(Err(refused()));
                }
                let contig = usize::try_from(record.reference_index)
                    .ok()
                    .and_then(|index| sequences.get(index))
                    .map_or("", |sequence| sequence.name.as_str());
                let (set, error) = walk.apply(record, Tagged { mi, contig });
                if error.is_some() {
                    ended = Some(error);
                }
                set
            }
            None => match walk.finish() {
                Ok(set) => {
                    ended = Some(None);
                    set
                }
                Err(error) => {
                    ended = Some(Some(error));
                    Vec::new()
                }
            },
        };
        ready = set.into_iter();
    });

    let header = header_for_sam_writer(source.header(), "GATK DownsampleByDuplicateSet", options);
    // `createSAMWriter(outputBam, false)`: not presorted, so htsjdk's sorting collection puts the
    // reads in the header's order, stably. Coordinate ties break on the read name, which is how
    // the reference writes read10 before read9 at one position of one molecule.
    let compare: Option<fn(&BamRecord, &BamRecord) -> std::cmp::Ordering> =
        match source.header().attributes.get("SO") {
            Some("coordinate") => Some(htsjdk_bam::coordinate::compare),
            Some("queryname") => Some(htsjdk_bam::query_name::compare),
            _ => None,
        };
    let written = match compare {
        None => write(&header, &mut kept),
        Some(compare) => {
            let io = |error: std::io::Error| ReadsError::Io(error.to_string());
            let mut sorter = ExternalSorter::new(compare, SORT_BUDGET, directory);
            let mut stopped = None;
            for read in &mut kept {
                match read {
                    Ok(read) => sorter.push(read).map_err(io)?,
                    Err(error) => {
                        stopped = Some(error);
                        break;
                    }
                }
            }
            let sorted = sorter.finish().map_err(io)?.map(|read| read.map_err(io));
            match stopped {
                Some(error) => write(&header, &mut std::iter::once(Err(error))),
                None => write(&header, &mut { sorted }),
            }
        }
    };
    drop(kept);
    Ok((!unrenderable).then(|| (written, ended.flatten())))
}
