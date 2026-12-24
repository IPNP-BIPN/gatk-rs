//! `CombineGVCFs`: how several single-sample GVCFs become one multi-sample one.
//!
//! Ported from `org.broadinstitute.hellbender.tools.walkers.CombineGVCFs` and the
//! `MultiVariantWalkerGroupedOnStart` it extends (GATK 4.6.2.0). The merge of the records that meet
//! at a variant is [`crate::reference_confidence_merger`]; what is here is the walk that decides
//! where the output's records start and stop, and the cheap merge it uses where only reference
//! blocks meet.
//!
//! # Every sample's edges cut every other sample's blocks
//!
//! The walker keeps the records that overlap the position it has reached. Each new group of records
//! first closes, at the base before it, whatever the old ones had not yet written; each record's
//! end is a stop, and a record carrying a real alternate stops at EVERY base it covers. So the
//! output's records are the union of every input's edges, and a variant in one sample splits the
//! blocks of all the others around it.
//!
//! # The reference base a closed block takes is read through a window that moves
//!
//! A block that starts after the last written position takes its reference allele from the base
//! after that position, and that base was read when the position was written: from the group's
//! reference window when a new group closed it, and from a window stretched over the whole span
//! being closed when the walker closed it itself. `--ref-padding` moves the first of those windows,
//! and with it which base is read, since the window's SECOND base is the one taken.
//!
//! # The last block written picks its reference from the last record overlapping
//!
//! The stopped records are collected walking the overlap list BACKWARDS, and the block merge takes
//! the first of them. So when two samples' blocks close at one position, the block's reference allele
//! and its start come from the one added last.
//!
//! # `--convert-to-base-pair-resolution` is `--break-bands-at-multiples-of 1`
//!
//! ```java
//! if ( multipleAtWhichToBreakBands == 1 || useBpResolution) {
//!     useBpResolution = true;
//!     multipleAtWhichToBreakBands = 1;
//! }
//! ```
//!
//! Both arguments together are therefore base-pair resolution whatever the grid says, and a grid of
//! one also drops every `END`, which a grid of two does not.

use crate::gvcf_blocks::number;
use crate::multi_variant::Located;
use crate::reference_confidence_merger::{
    is_unmixed_mnp_ignoring_non_ref, make_genotype_call, non_ref, MergeError, MergeNotes, Merger,
    Method,
};
use gatk_engine::feature_reader::{columns, split_byte};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::encoder::is_missing_value;
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::variant::{Genotype, Value, VariantContext};
use std::collections::HashSet;
use std::rc::Rc;
use std::sync::{Arc, OnceLock};

/// What the tool's own arguments and its walker's say.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Arguments {
    /// `--convert-to-base-pair-resolution`.
    pub base_pair_resolution: bool,
    /// `--break-bands-at-multiples-of`.
    pub break_bands_at_multiples_of: i64,
    /// `--call-genotypes`.
    pub call_genotypes: bool,
    /// `--ignore-variants-starting-outside-interval`.
    pub ignore_variants_starting_outside_interval: bool,
    /// `--combine-variants-distance`.
    pub combine_variants_distance: i64,
    /// `--max-distance`.
    pub max_distance: i64,
    /// `--ref-padding`.
    pub ref_padding: i64,
}

impl Default for Arguments {
    fn default() -> Self {
        Arguments {
            base_pair_resolution: false,
            break_bands_at_multiples_of: 0,
            call_genotypes: false,
            ignore_variants_starting_outside_interval: false,
            combine_variants_distance: 0,
            max_distance: i32::MAX as i64,
            ref_padding: 1,
        }
    }
}

/// The reference the walker reads, one-based and inclusive.
pub trait Reference {
    /// The contig's length, which clamps every window.
    fn length(&self, contig: &str) -> i64;
    /// The bases from `start` to `end`.
    fn bases(&mut self, contig: &str, start: i64, end: i64) -> Vec<u8>;
}

/// A contig the walk is on.
struct Contig {
    name: String,
    /// Its place in the dictionary, which `IntervalUtils.isAfter` compares by.
    index: Option<usize>,
    /// Its length in the reference, which clamps every window.
    length: i64,
    /// The user's intervals on it, when there were any: `isWithinInterval`'s overlap detector.
    /// Sorted, those that overlap made one.
    intervals: Option<Vec<(i64, i64)>>,
}

impl Contig {
    /// `isWithinInterval`: true when there are no intervals, or when one overlaps the locus.
    fn is_within_interval(&self, position: i64) -> bool {
        self.intervals.as_ref().is_none_or(|intervals| {
            let reached = intervals.partition_point(|(_, end)| *end < position);
            intervals
                .get(reached)
                .is_some_and(|(start, _)| *start <= position)
        })
    }
}

/// A `ReferenceContext`: an interval, and the window around it that `getBases` reads.
#[derive(Clone)]
struct Context {
    contig: Rc<Contig>,
    interval: (i64, i64),
    window: (i64, i64),
}

impl Context {
    /// `setWindow(left, right)`, clamped to the contig.
    fn set_window(&mut self, left: i64, right: i64) {
        self.window = (
            (self.interval.0 - left).max(1),
            (self.interval.1 + right).min(self.contig.length),
        );
    }

    /// The refusal of [`Context::bases`], when the reference has no such contig.
    fn is_in_the_reference(&self) -> Result<(), Failure> {
        if self.contig.length == 0 {
            return Err(Failure::User(format!(
                "Given reference file does not have data at the requested contig({})!",
                self.contig.name
            )));
        }
        Ok(())
    }

    fn bases(&self, reference: &mut dyn Reference) -> Result<Vec<u8>, Failure> {
        self.is_in_the_reference()?;
        if self.window.1 < self.window.0 {
            return Ok(Vec::new());
        }
        Ok(reference.bases(&self.contig.name, self.window.0, self.window.1))
    }
}

/// `Arrays.copyOfRange(bases, from, ...)`'s failure, when the range starts past the end.
fn check_range(bases: &[u8], from: i64) -> Result<(), Failure> {
    if from < 0 || from > bases.len() as i64 {
        return Err(Failure::Runtime {
            class: "java.lang.ArrayIndexOutOfBoundsException".to_string(),
            message: format!("Array index out of range: {from}"),
        });
    }
    Ok(())
}

/// Why the walk stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Failure {
    /// A `UserException`, with the whole message it prints: a `BadInput` carries its own
    /// `Bad input: ` prefix here.
    User(String),
    /// Anything else the reference throws, by class.
    Runtime { class: String, message: String },
}

impl From<MergeError> for Failure {
    fn from(error: MergeError) -> Self {
        match error {
            MergeError::MissingNonRef { .. } => Failure::User(error.message()),
            other => Failure::Runtime {
                class: other.java_class().to_string(),
                message: other.message(),
            },
        }
    }
}

/// What the walk and the merge know of an input.
pub struct Input {
    /// Its name, which is `VariantContext.getSource()`.
    pub name: String,
    /// The output's columns of its samples, in its own header's order.
    pub samples: Vec<usize>,
}

/// A record as the walk holds it: decoded, or a reference block's line (see [`Blocks`]).
pub struct Held {
    /// The number of its input.
    input: usize,
    start: i64,
    stop: i64,
    form: Form,
}

enum Form {
    Record(VariantContext),
    Block {
        line: String,
        /// Where the contig's name ends in the line, and where FORMAT starts.
        contig: usize,
        format: usize,
        reference: u8,
        /// What the line decodes to, once a site needs it.
        record: OnceLock<VariantContext>,
    },
}

impl Held {
    pub fn new(input: usize, record: VariantContext) -> Self {
        Held {
            input,
            start: record.start,
            stop: record.stop,
            form: Form::Record(record),
        }
    }

    /// The output's columns of the samples it carries, `getSampleNames()`: its input's, or none.
    fn samples<'a>(&self, inputs: &'a [Input]) -> &'a [usize] {
        match &self.form {
            Form::Record(record) if record.genotypes.is_empty() => &[],
            _ => &inputs[self.input].samples,
        }
    }

    /// Whether it has an alternate beside `<NON_REF>`, and so stops at every base it covers.
    fn is_variant(&self) -> bool {
        matches!(&self.form, Form::Record(record) if record.alleles.len() > 2)
    }
}

impl Located for Held {
    fn contig(&self) -> &str {
        match &self.form {
            Form::Record(record) => &record.contig,
            Form::Block { line, contig, .. } => &line[..*contig],
        }
    }

    fn start(&self) -> i64 {
        self.start
    }

    fn end(&self) -> i64 {
        self.stop
    }
}

/// The reference blocks of a GVCF taken as they are read, not decoded: a merged block then copies
/// their sample columns, all but the GT.
///
/// Only a line whose columns the encoder would write back as they are is taken, which is how
/// HaplotypeCaller, Mutect2 and ReblockGVCF write a block of a diploid sample: `<NON_REF>` its one
/// alternate, no ID, QUAL or FILTER, no INFO but `END`, every value there, the FORMAT keys sorted.
/// Decoding such a line refuses nothing. Any other line has to be decoded.
pub struct Blocks<'a> {
    input: usize,
    /// How many samples the input's header names.
    samples: usize,
    /// The FORMAT keys of the output's header; `None` when the encoder does not ask for them.
    declared: Option<&'a HashSet<String>>,
    /// The last FORMAT column met that can be copied, and what its keys after GT hold.
    format: String,
    keys: Vec<Holds>,
}

/// What a FORMAT key holds, by what the encoder does with it.
enum Holds {
    /// GQ, written as 99 at most.
    Quality,
    Integer,
    Integers,
    Text,
}

impl<'a> Blocks<'a> {
    pub fn new(input: usize, samples: usize, declared: Option<&'a HashSet<String>>) -> Self {
        Blocks {
            input,
            samples,
            declared,
            format: String::new(),
            keys: Vec::new(),
        }
    }

    /// The block of `line`, or `None` for a line to decode.
    pub fn held(&mut self, line: &str) -> Option<Held> {
        let mut columns = columns(line);
        let contig = columns.next()?;
        let start: i64 = number(columns.next()?)?.into();
        let id = columns.next()?;
        let reference = columns.next()?;
        let of_a_block = !contig.is_empty()
            && id == "."
            && matches!(reference, "A" | "C" | "G" | "T" | "N")
            && [columns.next()?, columns.next()?, columns.next()?] == ["<NON_REF>", ".", "."];
        if !of_a_block {
            return None;
        }
        let stop = match columns.next()? {
            "." => start,
            info => number(info.strip_prefix("END=")?)?.into(),
        };
        let format = columns.next()?;
        if stop < start || !(format == self.format || self.can_copy(format)) {
            return None;
        }
        let samples = columns.map(|column| self.is_as_written(column).then_some(()));
        if samples.collect::<Option<Vec<()>>>()?.len() != self.samples {
            return None;
        }
        Some(Held {
            input: self.input,
            start,
            stop,
            form: Form::Block {
                contig: contig.len(),
                format: format.as_ptr() as usize - line.as_ptr() as usize,
                reference: reference.as_bytes()[0],
                line: line.to_string(),
                record: OnceLock::new(),
            },
        })
    }

    /// Whether the encoder would write the keys of this FORMAT column so: GT, then the others
    /// sorted, each declared, none of them FT or GL, which are not kept as they are read.
    fn can_copy(&mut self, format: &str) -> bool {
        self.format.clear();
        self.keys.clear();
        let mut last = "";
        for (index, key) in format.split(':').enumerate() {
            let in_place = match index {
                0 => key == "GT",
                _ => key > last && !matches!(key, "GT" | "FT" | "GL"),
            };
            if !in_place || self.declared.is_some_and(|keys| !keys.contains(key)) {
                return false;
            }
            if index > 0 {
                last = key;
                self.keys.push(match key {
                    "GQ" => Holds::Quality,
                    "DP" => Holds::Integer,
                    "AD" | "PL" => Holds::Integers,
                    _ => Holds::Text,
                });
            }
        }
        self.format.push_str(format);
        true
    }

    /// Whether the encoder would write this sample column so, but for its GT, once decoded.
    fn is_as_written(&self, column: &str) -> bool {
        let mut values = split_byte(column, b':');
        matches!(values.next(), Some("0/0" | "./."))
            && self.keys.iter().all(|holds| {
                values.next().is_some_and(|value| match holds {
                    Holds::Quality => value.len() <= 2 && number(value).is_some(),
                    Holds::Integer => number(value).is_some(),
                    Holds::Integers => split_byte(value, b',').all(|one| number(one).is_some()),
                    Holds::Text => !is_missing_value(value) && !value.contains('%'),
                })
            })
            && values.next().is_none()
    }
}

/// Records stopped at one place, which [`Closing::merge`] makes one record.
pub struct Site {
    records: Vec<Arc<Held>>,
    position: i64,
    kind: SiteKind,
}

enum SiteKind {
    /// The merger's, over this reference base.
    Variant { base: u8 },
    /// `referenceBlockMerge`'s, from `start`: right after the last site when it has the base there.
    Block { start: i64, base: Option<u8> },
}

/// What turns the walk's sites into records, each on its own.
pub struct Closing<'a> {
    pub merger: Merger<'a>,
    pub base_pair_resolution: bool,
    pub inputs: &'a [Input],
    /// How many samples the output has.
    pub samples: usize,
    /// The record of a [`Blocks`] line of an input.
    pub decode: &'a (dyn Fn(usize, &str) -> Option<VariantContext> + Sync),
}

/// The walk, fed one record at a time in the merged order.
pub struct Walker<'r> {
    arguments: Arguments,
    reference: &'r mut dyn Reference,
    /// The dictionary's contig order.
    contigs: Vec<String>,
    /// The user's intervals, when there were any.
    intervals: Option<Vec<(String, i64, i64)>>,
    inputs: &'r [Input],
    /// The contig of the last record.
    contig: Option<Rc<Contig>>,

    // `MultiVariantWalkerGroupedOnStart`.
    current: Vec<Arc<Held>>,
    first_current_start: i64,
    last_current_start: i64,

    // `CombineGVCFs`.
    overlapping: Vec<Arc<Held>>,
    /// Which of the output's samples the overlapping records carry.
    samples: Vec<bool>,
    /// Those of the new records, while [`Self::end_previous_states`] runs.
    new_samples: Vec<bool>,
    previous: Option<(Rc<Contig>, i64)>,
    reference_after_previous: u8,
    stored: Option<Context>,
    /// [`Self::create_intermediate_variants`]'s, kept for its room.
    stops: Vec<i64>,

    /// The sites met since the caller took the last ones, in order. When [`Self::accept`] or
    /// [`Self::finish`] fails, what the reference throws first may be the merge of one of them.
    pub sites: Vec<Site>,
    /// Whether `onTraversalSuccess` found state left over and warned about it.
    pub cut_blocks: bool,
}

impl<'r> Walker<'r> {
    /// `samples` is how many the output has.
    pub fn new(
        mut arguments: Arguments,
        reference: &'r mut dyn Reference,
        contigs: Vec<String>,
        intervals: Option<Vec<(String, i64, i64)>>,
        inputs: &'r [Input],
        samples: usize,
    ) -> Self {
        if arguments.base_pair_resolution {
            arguments.break_bands_at_multiples_of = 1;
        }
        Walker {
            arguments,
            reference,
            contigs,
            intervals,
            inputs,
            contig: None,
            current: Vec::new(),
            first_current_start: 0,
            last_current_start: 0,
            overlapping: Vec::new(),
            samples: vec![false; samples],
            new_samples: vec![false; samples],
            previous: None,
            reference_after_previous: 0,
            stored: None,
            stops: Vec::new(),
            sites: Vec::new(),
            cut_blocks: false,
        }
    }

    /// The contig of that name, looked up when it is not the last record's.
    fn contig(&mut self, name: &str) -> Rc<Contig> {
        if let Some(contig) = self.contig.as_ref().filter(|contig| contig.name == name) {
            return Rc::clone(contig);
        }
        let intervals = self.intervals.as_ref().map(|intervals| {
            let mut on_it: Vec<(i64, i64)> = (intervals.iter())
                .filter(|(contig, ..)| contig == name)
                .map(|(_, start, end)| (*start, *end))
                .collect();
            on_it.sort_unstable();
            on_it.dedup_by(|next, last| {
                let overlap = next.0 <= last.1;
                if overlap {
                    last.1 = last.1.max(next.1);
                }
                overlap
            });
            on_it
        });
        let contig = Rc::new(Contig {
            name: name.to_string(),
            index: self.contigs.iter().position(|contig| contig == name),
            length: self.reference.length(name),
            intervals,
        });
        self.contig = Some(Rc::clone(&contig));
        contig
    }

    /// `MultiVariantWalkerGroupedOnStart.apply(variant, ...)`: collect the records that start
    /// together, and hand the previous group over when this one starts elsewhere.
    pub fn accept(&mut self, variant: Arc<Held>) -> Result<(), Failure> {
        let start = variant.start;
        if self.arguments.ignore_variants_starting_outside_interval
            && !self.contig(variant.contig()).is_within_interval(start)
        {
            return Ok(());
        }
        if self.current.is_empty() {
            self.first_current_start = start;
        } else if self.current[0].contig() != variant.contig()
            || self.last_current_start < start - self.arguments.combine_variants_distance
            || self.first_current_start < start - self.arguments.max_distance
        {
            self.apply_group()?;
            self.first_current_start = start;
        }
        self.current.push(variant);
        self.last_current_start = start;
        Ok(())
    }

    /// `afterTraverse` and then `onTraversalSuccess`.
    pub fn finish(&mut self) -> Result<(), Failure> {
        if !self.current.is_empty() {
            self.apply_group()?;
        }
        if self.stored.is_none() {
            return Ok(());
        }
        if let Some(first) = self.overlapping.first().cloned() {
            let contig = self.contig(first.contig());
            let end = last_stop(&self.overlapping);
            self.create_intermediate_variants(&contig, first.start, end)?;
            if !self.overlapping.is_empty() {
                self.cut_blocks = true;
            }
        }
        Ok(())
    }

    /// `apply(List<VariantContext>, List<ReadsContext>)` of the records that started together, which
    /// builds the spanning reference context and hands both to the tool.
    fn apply_group(&mut self) -> Result<(), Failure> {
        let mut group = std::mem::take(&mut self.current);
        let min_start = group.iter().map(|held| held.start).min().expect("a record");
        let max_end = last_stop(&group);
        // `ReferenceContext.setWindow` refuses a negative offset, the start one first.
        if self.arguments.ref_padding < 0 {
            return Err(Failure::Runtime {
                class: "org.broadinstitute.hellbender.exceptions.GATKException".to_string(),
                message: "Reference window starts after the current interval".to_string(),
            });
        }
        let mut context = Context {
            contig: self.contig(group[0].contig()),
            interval: (min_start, max_end),
            window: (min_start, max_end),
        };
        context.set_window(self.arguments.ref_padding, self.arguments.ref_padding);
        self.apply(&mut group, context)?;
        self.current = group;
        Ok(())
    }

    /// `CombineGVCFs.apply`, which leaves `group` empty.
    fn apply(&mut self, group: &mut Vec<Arc<Held>>, context: Context) -> Result<(), Failure> {
        for held in group.iter() {
            if matches!(&held.form, Form::Record(record) if is_unmixed_mnp_ignoring_non_ref(record))
            {
                return Err(Failure::User(format!(
                    "Bad input: Combining gVCFs containing MNPs is not supported. {} contained a MNP at {}:{}",
                    self.inputs[held.input].name,
                    held.contig(),
                    held.start
                )));
            }
        }

        if let Some(first) = self.overlapping.first().cloned() {
            let (last_contig, last_start) = match &self.previous {
                Some((contig, start)) if contig.name == first.contig() => {
                    (Rc::clone(contig), *start)
                }
                _ => (self.contig(first.contig()), first.start),
            };
            let end = if last_contig.name == context.contig.name {
                context.interval.0 - 1
            } else {
                last_stop(&self.overlapping)
            };
            if end < last_start {
                return Err(Failure::Runtime {
                    class: "java.lang.IllegalArgumentException".to_string(),
                    message: format!(
                        "Invalid interval. Contig:{} start:{last_start} end:{end}",
                        last_contig.name
                    ),
                });
            }
            self.create_intermediate_variants(&last_contig, last_start, end)?;
        }

        self.merge_with_new(group, &context)?;

        let replace = match &self.stored {
            None => true,
            Some(stored) => {
                stored.contig.name != context.contig.name || stored.window.1 < context.window.1
            }
        };
        if replace {
            self.stored = Some(context);
        }
        Ok(())
    }

    /// `createIntermediateVariants`: every stop inside the span, each closed with the base the
    /// stretched stored window holds there.
    fn create_intermediate_variants(
        &mut self,
        contig: &Rc<Contig>,
        start: i64,
        end: i64,
    ) -> Result<(), Failure> {
        // `resizeReferenceIfNeeded`.
        let stored = self.stored.as_mut().expect("a stored reference context");
        let left = stored.interval.0 - start;
        let right = end - stored.interval.1;
        stored.set_window(left.max(1), right.max(1));
        let stored = stored.clone();

        let mut stops = std::mem::take(&mut self.stops);
        stops.clear();
        stops.extend(intermediate_stop_sites(
            start,
            end,
            self.arguments.break_bands_at_multiples_of,
        ));
        for held in &self.overlapping {
            if held.is_variant() {
                stops.extend(held.start.max(start)..=held.stop.min(end));
            } else {
                stops.push(held.stop);
            }
        }
        stops.retain(|stop| (start..=end).contains(stop) && contig.is_within_interval(*stop));
        stops.sort_unstable();
        stops.dedup();

        // GATK reads the bases whether a stop needs them or not.
        stored.is_in_the_reference()?;
        if !stops.is_empty() {
            let bases = stored.bases(self.reference)?;
            for stop in &stops {
                let offset = stop - stored.window.0;
                check_range(&bases, offset)?;
                // `Arrays.copyOfRange`'s two bases, zeros past the end.
                let base = |at: i64| bases.get(at as usize).copied().unwrap_or(0);
                let (here, next) = (base(offset), base(offset + 1));
                self.end_previous_states(contig, *stop, here, next, &[], true)?;
            }
        }
        self.stops = stops;
        Ok(())
    }

    /// `mergeWithNewVCs`.
    fn merge_with_new(
        &mut self,
        group: &mut Vec<Arc<Held>>,
        context: &Context,
    ) -> Result<(), Failure> {
        if !self.okay_to_skip(group, context) {
            let start = context.interval.0;
            if start - 1 > 0 {
                let bases = context.bases(self.reference)?;
                check_range(&bases, 1)?;
                let Some(base) = bases.get(1).copied() else {
                    return Err(Failure::Runtime {
                        class: "java.lang.ArrayIndexOutOfBoundsException".to_string(),
                        message: "Index 0 out of bounds for length 0".to_string(),
                    });
                };
                self.end_previous_states(&context.contig, start - 1, base, base, group, false)?;
            }
        }
        self.overlapping.append(group);
        for held in &self.overlapping {
            for sample in held.samples(self.inputs) {
                self.samples[*sample] = true;
            }
        }
        Ok(())
    }

    /// `okayToSkipThisSite`: the group starts right after the last write and shares no sample with
    /// the records still open. The contigs are not compared.
    fn okay_to_skip(&self, group: &[Arc<Held>], context: &Context) -> bool {
        let shares = (group.iter())
            .flat_map(|held| held.samples(self.inputs))
            .any(|sample| self.samples[*sample]);
        matches!(&self.previous, Some((_, start)) if context.interval.0 == start + 1) && !shares
    }

    /// `endPreviousStates`: stop every open record at `position`, write their merge, and keep the
    /// ones that go on. `base` is the reference's there, `next` the one a block right after takes.
    fn end_previous_states(
        &mut self,
        contig: &Rc<Contig>,
        position: i64,
        base: u8,
        next: u8,
        group: &[Arc<Held>],
        force: bool,
    ) -> Result<(), Failure> {
        let inputs = self.inputs;
        let new_samples = || group.iter().flat_map(|held| held.samples(inputs));
        new_samples().for_each(|sample| self.new_samples[*sample] = true);

        let mut stopped: Vec<Arc<Held>> = Vec::with_capacity(self.overlapping.len());
        let mut index = self.overlapping.len();
        while index > 0 {
            index -= 1;
            let held = &self.overlapping[index];
            if held.start <= position || held.contig() != contig.name {
                let samples = held.samples(inputs);
                let covered = !group.is_empty()
                    && !force
                    && samples.iter().all(|sample| self.new_samples[*sample]);
                if held.stop == position || covered {
                    for sample in samples {
                        self.samples[*sample] = false;
                    }
                    stopped.push(self.overlapping.remove(index));
                } else {
                    stopped.push(Arc::clone(held));
                }
            }
        }
        new_samples().for_each(|sample| self.new_samples[*sample] = false);

        // `IntervalUtils.isAfter(pos, prevPos, dictionary)`.
        let after = match &self.previous {
            None => true,
            Some((previous, start)) => {
                let (Some(first), Some(second)) = (contig.index, previous.index) else {
                    return Err(Failure::Runtime {
                        class: "java.lang.IllegalArgumentException".to_string(),
                        message: "Can't do comparison because Locatables' contigs not found in \
                                  sequence dictionary"
                            .to_string(),
                    });
                };
                first > second || (first == second && position > *start)
            }
        };
        if !stopped.is_empty() && after {
            let first = &stopped[0];
            let kind = if stopped.iter().any(|held| held.is_variant()) {
                SiteKind::Variant { base }
            } else {
                match &self.previous {
                    Some((contig, previous))
                        if contig.name == first.contig() && first.start < previous + 1 =>
                    {
                        SiteKind::Block {
                            start: previous + 1,
                            base: Some(self.reference_after_previous),
                        }
                    }
                    _ => SiteKind::Block {
                        start: first.start,
                        base: None,
                    },
                }
            };
            self.previous = Some((self.contig(first.contig()), position));
            self.reference_after_previous = next;
            self.sites.push(Site {
                records: stopped,
                position,
                kind,
            });
        }
        Ok(())
    }
}

/// The last base any of `records` covers.
fn last_stop(records: &[Arc<Held>]) -> i64 {
    records
        .iter()
        .map(|held| held.stop)
        .max()
        .expect("a record")
}

impl Closing<'_> {
    /// The line of `site`'s record on the end of `lines`, as the encoder writes it under a header
    /// with samples that declares END, or `false` when it takes the [record](Self::merge) to say.
    pub fn block_line(&self, site: &Site, lines: &mut String) -> bool {
        use std::fmt::Write as _;

        let SiteKind::Block { start, base } = site.kind else {
            return false;
        };
        let first = &site.records[0];
        let base = match (base, &first.form) {
            (Some(base), _) => base,
            (None, Form::Block { reference, .. }) => *reference,
            (None, Form::Record(_)) => return false,
        };
        if !b"ACGTN".contains(&base) {
            return false;
        }
        let (before, contig, base) = (lines.len(), first.contig(), char::from(base));
        let _ = write!(lines, "{contig}\t{start}\t.\t{base}\t<NON_REF>\t.\t.\t");
        let _ = match !self.base_pair_resolution && site.position != start {
            true => write!(lines, "END={}\t", site.position),
            false => lines.write_str(".\t"),
        };
        let copied = self.copied_columns(&site.records, lines);
        match copied {
            true => lines.push('\n'),
            false => lines.truncate(before),
        }
        copied
    }

    /// The record the reference writes for `site`.
    pub fn merge(&self, site: &Site) -> Result<VariantContext, Failure> {
        let block = |start: i64, base: Option<u8>, genotypes: GenotypesContext| {
            let first = &site.records[0];
            let reference = match (base, &first.form) {
                (None, Form::Record(record)) => record.reference().clone(),
                (Some(base), _)
                | (
                    None,
                    &Form::Block {
                        reference: base, ..
                    },
                ) => Allele::create(&[base], true).map_err(|error| Failure::Runtime {
                    class: "java.lang.IllegalArgumentException".to_string(),
                    message: error.to_string(),
                })?,
            };
            let end = site.position;
            let mut merged = VariantContext::new(first.contig(), start, vec![reference, non_ref()]);
            merged.stop = end;
            if !self.base_pair_resolution && end != start {
                merged.attributes = vec![("END".to_string(), Value::Str(end.to_string()))];
            }
            merged.genotypes = genotypes;
            Ok(merged)
        };
        if let SiteKind::Block { start, base } = site.kind {
            let mut columns = String::new();
            if self.copied_columns(&site.records, &mut columns) {
                // Only the encoder looks at them.
                let genotypes = GenotypesContext::lazy(Vec::new(), columns, Arc::default());
                return block(start, base, genotypes);
            }
        }
        let records = (site.records.iter())
            .map(|held| self.record(held))
            .collect::<Result<Vec<_>, _>>()?;
        match site.kind {
            SiteKind::Variant { base } => Ok(self
                .merger
                .merge(
                    &records,
                    &records[0].contig,
                    site.position,
                    Some(base),
                    false,
                    &mut MergeNotes::default(),
                )?
                .expect("a reference base was given")),
            SiteKind::Block { start, base } => {
                let mut merged = block(start, base, GenotypesContext::default())?;
                merged.genotypes = self.block_genotypes(&records, &merged.alleles).into();
                Ok(merged)
            }
        }
    }

    /// The record `held` is.
    fn record<'h>(&self, held: &'h Held) -> Result<&'h VariantContext, Failure> {
        let (line, record) = match &held.form {
            Form::Record(record) => return Ok(record),
            Form::Block { line, record, .. } => (line, record),
        };
        if record.get().is_none() {
            let decoded = (self.decode)(held.input, line).ok_or_else(|| Failure::Runtime {
                class: "java.lang.IllegalStateException".to_string(),
                message: format!("not a reference block: {line}"),
            })?;
            let _ = record.set(decoded);
        }
        Ok(record.get().expect("set just above"))
    }

    /// FORMAT and the sample columns of `referenceBlockMerge` as the encoder writes them, on the
    /// end of `text`, when every record is a line whose columns can be copied under one FORMAT:
    /// each genotype is a no-call, and a sample without one is given that alone.
    fn copied_columns(&self, records: &[Arc<Held>], text: &mut String) -> bool {
        if self.merger.call_genotypes {
            return false;
        }
        let mut format = None;
        let mut columns: Vec<Option<&str>> = vec![None; self.samples];
        for held in records {
            let Form::Block {
                line, format: at, ..
            } = &held.form
            else {
                return false;
            };
            let mut its = split_byte(&line[*at..], b'\t');
            let its_format = its.next().unwrap_or_default();
            if *format.get_or_insert(its_format) != its_format {
                return false;
            }
            // A sample two of the records carry is written as the later one's.
            for (sample, column) in self.inputs[held.input].samples.iter().zip(its) {
                columns[*sample] = Some(column);
            }
        }
        text.push_str(format.unwrap_or_default());
        for column in columns {
            text.push_str("\t./.");
            // What follows the three characters of the GT.
            text.push_str(column.map_or("", |column| &column[3..]));
        }
        true
    }

    /// `referenceBlockMerge`'s genotypes: each kept, and called again against the block's alleles.
    fn block_genotypes(&self, records: &[&VariantContext], alleles: &[Allele]) -> Vec<Genotype> {
        let method = if self.merger.call_genotypes {
            Method::PreferPls
        } else {
            Method::SetToNoCall
        };
        (records.iter())
            .flat_map(|record| record.genotypes.iter())
            .map(|original| {
                let mut genotype = original.clone();
                make_genotype_call(
                    original.ploidy(),
                    &mut genotype,
                    method,
                    original.pl.as_deref(),
                    alleles,
                    original,
                );
                genotype
            })
            .collect()
    }
}

/// `getIntermediateStopSites`: the base before every multiple of the grid inside the span, and the
/// first one no earlier than the grid itself (or two, for a grid of one).
pub fn intermediate_stop_sites(
    start: i64,
    end: i64,
    multiple: i64,
) -> std::collections::BTreeSet<i64> {
    let mut sites = std::collections::BTreeSet::new();
    if multiple > 0 {
        let mut block_end = if start < multiple + 1 {
            multiple.max(2)
        } else {
            (start / multiple) * multiple
        };
        while block_end <= end {
            sites.insert(block_end - 1);
            block_end += multiple;
        }
    }
    sites
}

#[cfg(test)]
mod tests {
    use super::*;
    use gatk_engine::java_random::JavaRandom;
    use htsjdk_vcf::encoder::{MissingFields, VcfEncoder};
    use htsjdk_vcf::reader::{read_vcf, VcfFile};

    /// `ACGT` over and over, on every contig.
    struct Bases;

    impl Reference for Bases {
        fn length(&self, _: &str) -> i64 {
            400
        }

        fn bases(&mut self, _: &str, start: i64, end: i64) -> Vec<u8> {
            (start..=end).map(|at| b"ACGT"[at as usize % 4]).collect()
        }
    }

    fn header(formats: &[&str], samples: &[&str]) -> String {
        let mut text = "##fileformat=VCFv4.2\n".to_string();
        for (id, number) in [("DP", "1"), ("END", "1")] {
            text += &format!("##INFO=<ID={id},Number={number},Type=Integer,Description=\"\">\n");
        }
        for id in formats {
            text += &format!("##FORMAT=<ID={id},Number=.,Type=String,Description=\"\">\n");
        }
        text += "##contig=<ID=c1,length=400>\n##contig=<ID=c2,length=400>\n";
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        text + columns + "\t" + &samples.join("\t") + "\n"
    }

    /// The record lines of a GVCF: mostly blocks as HaplotypeCaller writes them, and among them
    /// variants, bases no record covers, and blocks the encoder writes otherwise than they are.
    fn lines(random: &mut JavaRandom, samples: usize) -> String {
        let mut text = String::new();
        for contig in ["c1", "c2"] {
            let mut at = 1 + random.next_int_bound(5);
            while at < 370 {
                let form = random.next_int_bound(40);
                let end = match form {
                    0 => at,
                    _ => at + random.next_int_bound(25),
                };
                let mut columns = String::new();
                for _ in 0..samples {
                    let (dp, gq) = (random.next_int_bound(60), random.next_int_bound(100));
                    columns += "\t";
                    columns += &match form {
                        0 => format!("0/1:{dp},9,0:{}:{gq}:{gq},0,50,60,70,90", dp + 9),
                        1 => format!("0/0:{dp}:120:3:0,3,9"),
                        2 => format!("0|0:{dp}:{gq}:3:0,3,9"),
                        3 => format!("0/0:.:{gq}:3:0,3,9"),
                        4 => format!("0/0:{dp}:07:3:0,3,9"),
                        5 => format!("0/0:{dp}:{gq}"),
                        6 => format!("0/0:{gq}:{dp}"),
                        7 => format!("0/0:{dp}:PASS"),
                        8 => format!("0/0:{dp}:{gq}"),
                        9 => format!("0/0:-{dp}.5"),
                        10 => format!("0:{dp}"),
                        _ => format!("0/0:{dp}:{gq}:{}:0,{gq},900", dp / 2),
                    };
                }
                let format = match form {
                    0 => "GT:AD:DP:GQ:PL",
                    6 => "GT:GQ:DP",
                    7 => "GT:DP:FT",
                    8 => "GT:DP:XX",
                    9 => "GT:TLOD",
                    10 => "GT:DP",
                    _ => "GT:DP:GQ:MIN_DP:PL",
                };
                let base = ["A", "C", "G", "T"][at as usize % 4];
                let alternate = match (form, base) {
                    (0, "G") => "T,<NON_REF>",
                    (0, _) => "G,<NON_REF>",
                    _ => "<NON_REF>",
                };
                let info = match end - at {
                    0 => ".".to_string(),
                    _ => format!("END={end}"),
                };
                text += &format!(
                    "{contig}\t{at}\t.\t{base}\t{alternate}\t.\t.\t{info}\t{format}{columns}\n"
                );
                at = end + 1 + 5 * i32::from(random.next_int_bound(8) == 0);
            }
        }
        text
    }

    /// Whether a block's columns are copied or decoded, the line written is the same.
    #[test]
    fn a_block_held_as_its_line_is_merged_as_its_record_is() {
        let formats = ["GT", "AD", "DP", "FT", "GQ", "MIN_DP", "PL", "TLOD"];
        let mut random = JavaRandom::new(47_382_911);
        let (mut sites, mut copied, mut refused) = (0, 0, 0);
        for round in 0..30 {
            let files: Vec<(VcfFile, String)> = [&["s2"][..], &["s1", "s4"], &["s3"]]
                .iter()
                .map(|samples| {
                    let lines = lines(&mut random, samples.len());
                    let head = header(&[&formats[..], &["XX"]].concat(), samples);
                    (read_vcf(&(head + &lines)).expect("a GVCF"), lines)
                })
                .collect();
            let inputs = [vec![1], vec![0, 3], vec![2]].map(|samples| Input {
                name: String::new(),
                samples,
            });
            let mut order: Vec<(&VariantContext, usize, &str)> = Vec::new();
            for (input, (file, lines)) in files.iter().enumerate() {
                let records = file.records.iter().zip(lines.lines());
                order.extend(records.map(|(record, line)| (record, input, line)));
            }
            order.sort_by_key(|(record, ..)| (record.contig.clone(), record.start));

            let output = header(&formats, &["s1", "s2", "s3", "s4"]);
            let output = read_vcf(&output).expect("a header").header;
            let declared: HashSet<String> = formats.map(str::to_string).into();
            let lenient = round % 4 == 0;
            let encoder = VcfEncoder::new(&output).with_missing_fields(match lenient {
                true => MissingFields::Allow,
                false => MissingFields::Refuse,
            });
            let arguments = Arguments {
                base_pair_resolution: round % 5 == 1,
                break_bands_at_multiples_of: [0, 0, 10][round % 3],
                call_genotypes: round % 7 == 3,
                ..Default::default()
            };
            let closing = Closing {
                merger: Merger {
                    header: &output,
                    annotations: Vec::new(),
                    somatic: false,
                    drop_somatic_filtering_annotations: false,
                    call_genotypes: arguments.call_genotypes,
                },
                base_pair_resolution: arguments.base_pair_resolution,
                inputs: &inputs,
                samples: 4,
                decode: &|_, line| {
                    let (record, ..) = order.iter().find(|(.., its)| *its == line)?;
                    Some((*record).clone())
                },
            };
            let mut written = |as_lines: bool| {
                let mut bases = Bases;
                let contigs = vec!["c1".to_string(), "c2".to_string()];
                let mut walker =
                    Walker::new(arguments.clone(), &mut bases, contigs, None, &inputs, 4);
                let declared = (!lenient).then_some(&declared);
                let mut blocks: Vec<Blocks> = (inputs.iter().enumerate())
                    .map(|(input, its)| Blocks::new(input, its.samples.len(), declared))
                    .collect();
                for (record, input, line) in &order {
                    let block = as_lines.then(|| blocks[*input].held(line)).flatten();
                    let held = block.unwrap_or_else(|| Held::new(*input, (*record).clone()));
                    walker.accept(Arc::new(held)).expect("a walk");
                }
                walker.finish().expect("a walk");
                let lines = walker.sites.iter().map(|site| {
                    let merged = closing.merge(site).map_err(|error| format!("{error:?}"))?;
                    let is_copied = merged.genotypes.unparsed().is_some();
                    copied += usize::from(is_copied);
                    let line = (encoder.encode(&merged)).map_err(|error| format!("{error:?}"));
                    let mut direct = "before\n".to_string();
                    assert_eq!(closing.block_line(site, &mut direct), is_copied);
                    let expected = match (is_copied, &line) {
                        (true, Ok(line)) => format!("before\n{line}\n"),
                        _ => "before\n".to_string(),
                    };
                    assert_eq!(direct, expected);
                    line
                });
                lines.collect::<Vec<Result<String, String>>>()
            };
            let decoded = written(false);
            assert_eq!(written(true), decoded, "round {round}");
            sites += decoded.len();
            refused += decoded.iter().filter(|line| line.is_err()).count();
        }
        assert!(
            copied > 1000 && sites > copied + 1000 && refused > 20,
            "{copied} of {sites} copied, {refused} refused"
        );
    }

    #[test]
    fn a_position_is_within_the_intervals_that_cover_it() {
        let intervals = [
            ("c1", 30, 40),
            ("c1", 5, 9),
            ("c2", 1, 3),
            ("c1", 8, 12),
            ("c1", 13, 13),
            ("c1", 35, 36),
        ];
        let mut bases = Bases;
        let given = intervals.map(|(contig, start, end)| (contig.to_string(), start, end));
        let mut walker = Walker::new(
            Arguments::default(),
            &mut bases,
            Vec::new(),
            Some(given.to_vec()),
            &[],
            0,
        );
        for name in ["c1", "c2", "c3"] {
            let contig = walker.contig(name);
            for at in 0..50 {
                let covered = (intervals.iter())
                    .any(|(on, start, end)| *on == name && (*start..=*end).contains(&at));
                assert_eq!(contig.is_within_interval(at), covered, "{name}:{at}");
            }
        }
    }
}
