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
use gatk_engine::reads::ReadsDataSource;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;

use crate::sam_output::{header_for_sam_writer, write_groups_to, Options, RewriteError, Written};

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
    // `MoleculeID.countStrands`, which counts the two suffixes separately.
    let a = set.iter().filter(|read| read.strand == "A").count();
    let b = set.iter().filter(|read| read.strand == "B").count();
    if a.min(b) < arguments.minimum_reads_per_strand {
        return true;
    }
    // "Check that the read set is paired", which an odd count fails whatever the minimums say.
    if set.len() % 2 == 1 {
        return true;
    }
    set.len() < arguments.minimum_reads
}

/// The whole traversal: reads grouped by molecule number, each group offered or rejected, and the
/// last group offered without ever being asked.
///
/// Returns the reads written, in order.
pub fn run(reads: &[Read], arguments: &Arguments) -> Result<Vec<Read>, DownsampleError> {
    let mut walker = Walker::new(arguments);
    let mut written = Vec::new();
    for read in reads {
        let tagged = Tagged {
            mi: Some(format!("{}/{}", read.molecule, read.strand)),
            contig: String::new(),
        };
        walker.apply(tagged, read.clone(), &mut written)?;
    }
    // An empty walk writes nothing; the refusal is the tool's, not the grouping's.
    let _ = walker.finish(&mut written);
    Ok(written)
}

/// One read as the walker meets it: its `MI` as `getAttributeAsString` renders it, and its contig.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Tagged {
    pub mi: Option<String>,
    pub contig: String,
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
fn number(read: &Tagged) -> Result<i32, DownsampleError> {
    let text = field(&read.mi, 0)?;
    // shortcut: Rust's i32 parse is Integer.parseInt for ASCII digits only; parseInt also takes
    // other Unicode digits, which an MI tag has never been seen to carry.
    text.parse().map_err(|_| DownsampleError::Jvm {
        class: "java.lang.NumberFormatException",
        message: format!("For input string: \"{text}\""),
    })
}

/// `MoleculeID.getStrandOfRead`.
fn strand(read: &Tagged) -> Result<String, DownsampleError> {
    field(&read.mi, 1).map(str::to_string)
}

/// `DuplicateSetWalker` over reads that each stand for a `T`, parsing `MI` where and when the
/// reference does: a read's number as it arrives, its strand when it starts a set or when
/// `rejectSet` counts the strands of the set it joined, and never for a later read of the last set.
struct Walker<'a, T> {
    arguments: &'a Arguments,
    rng: JavaRandom,
    /// The set being read, and its molecule.
    current: Vec<(Tagged, T)>,
    held: i32,
}

impl<'a, T> Walker<'a, T> {
    fn new(arguments: &'a Arguments) -> Self {
        Walker {
            arguments,
            rng: JavaRandom::new(RANDOM_SEED),
            current: Vec::new(),
            held: 0,
        }
    }

    /// `new ReadsWithSameUMI(read)`, whose `MoleculeID` reads both halves.
    fn start(&mut self, read: Tagged, item: T) -> Result<(), DownsampleError> {
        self.held = number(&read)?;
        strand(&read)?;
        self.current.push((read, item));
        Ok(())
    }

    /// `apply`, adding to `written` the reads of the set `read` closes, if it is kept.
    fn apply(
        &mut self,
        read: Tagged,
        item: T,
        written: &mut Vec<T>,
    ) -> Result<(), DownsampleError> {
        let Some((first, _)) = self.current.first() else {
            return self.start(read, item);
        };
        let molecule = number(&read)?;
        if self.held > molecule {
            return Err(DownsampleError::NotSortedByMoleculeId);
        }
        if self.held < molecule {
            // `MoleculeID.countStrands`, which reads every strand of the closing set.
            let mut set = Vec::with_capacity(self.current.len());
            for (at, (member, _)) in self.current.iter().enumerate() {
                set.push(Read {
                    name: at.to_string(),
                    molecule: self.held,
                    strand: strand(member)?,
                });
            }
            if reject_set(&set, self.arguments) {
                self.current.clear();
            } else {
                self.offer(written);
            }
            return self.start(read, item);
        }
        // `addRead`, whose second check is `interval.contigsMatch(read)`.
        if first.contig != read.contig {
            return Err(DownsampleError::Jvm {
                class: "java.lang.IllegalStateException",
                message: format!(
                    "Adding a read from another contig: set contig = {}, read contig = {}",
                    first.contig, read.contig
                ),
            });
        }
        self.current.push((read, item));
        Ok(())
    }

    /// `processLastReadSet`, which no rejection rule is asked about.
    fn finish(&mut self, written: &mut Vec<T>) -> Result<(), DownsampleError> {
        if self.current.is_empty() {
            return Err(DownsampleError::NoReads);
        }
        self.offer(written);
        Ok(())
    }

    fn offer(&mut self, written: &mut Vec<T>) {
        let kept = self.rng.next_double() < self.arguments.fraction_to_keep;
        let set = self.current.drain(..).map(|(_, item)| item);
        if kept {
            written.extend(set);
        }
    }
}

/// What the walker reads from a read, `None` for an `MI` the reference renders as an identity hash.
fn tagged(read: &BamRecord, header: &SamHeader) -> Option<Tagged> {
    let mi = crate::transfer_read_tags::attribute_as_string(read, "MI");
    if mi.is_none() && read.tags.contains(htsjdk_bam::tag::Tag::new(b"MI")) {
        return None;
    }
    let contig = usize::try_from(read.reference_index)
        .ok()
        .and_then(|index| header.sequences.get(index))
        .map(|sequence| sequence.name.clone())
        .unwrap_or_default();
    Some(Tagged { mi, contig })
}

/// An `MI` the reference renders as an identity hash, which no port can reproduce.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IdentityHash;

/// The tool end to end: the reads the traversal hands over, walked, and the kept ones written to
/// `path` as their sets close.
///
/// `closeTool` closes the writer whatever happened, so a walk that throws still leaves the sets
/// applied before it: its refusal comes beside what was written.
#[allow(clippy::too_many_arguments)]
pub fn downsample_to(
    path: &std::path::Path,
    source: &ReadsDataSource,
    options: &Options,
    filter: &dyn Fn(&BamRecord) -> bool,
    tmp_dir: &std::path::Path,
    level: u32,
    deflater: htsjdk_bgzf::Deflater,
    md5: bool,
    arguments: &Arguments,
) -> Result<(Written, Option<DownsampleError>), RewriteError<IdentityHash>> {
    let mut reads = crate::read_walker::traverse_iter(source, &options.intervals, false, filter)
        .map_err(RewriteError::Traversal)?;
    let mut walker = Walker::new(arguments);
    let mut walking = true;
    let mut stopped = None;
    let sets = || {
        let mut written = Vec::new();
        while walking && written.is_empty() {
            let walked = match reads.next() {
                None => {
                    walking = false;
                    walker.finish(&mut written)
                }
                Some(read) => {
                    let read = read.map_err(RewriteError::Traversal)?;
                    let tagged = tagged(&read, source.header())
                        .ok_or(RewriteError::Refusal(IdentityHash))?;
                    walker.apply(tagged, read, &mut written)
                }
            };
            if let Err(error) = walked {
                walking = false;
                stopped = Some(error);
            }
        }
        Ok((walking || !written.is_empty()).then_some(written))
    };
    let header = header_for_sam_writer(source.header(), "GATK DownsampleByDuplicateSet", options);
    // `createSAMWriter(outputBam, false)`: not presorted, so htsjdk's sorting collection puts the
    // reads in the header's order, stably. Coordinate ties break on the read name, which is how
    // the reference writes read10 before read9 at one position of one molecule.
    let index = options.create_output_bam_index;
    let written = write_groups_to(
        path,
        &header,
        Some(tmp_dir),
        sets,
        index,
        level,
        deflater,
        md5,
    )?;
    Ok((written, stopped))
}
