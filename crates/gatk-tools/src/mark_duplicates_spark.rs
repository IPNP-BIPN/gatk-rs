//! `MarkDuplicatesSpark`: `MarkDuplicatesSparkUtils` and the records it groups, which are GATK's own
//! and not Picard's, over Picard's `OpticalDuplicateFinder`.
//!
//! Two things make this differ from `picard MarkDuplicates`. A read's verdict is its NAME's: the
//! grouping answers with the names that are not duplicates, and every read of such a name, secondary
//! and supplementary ones included, follows it. And the winner of a group is decided by the score
//! and then by the location parsed out of the name, so the order the reads came in only ever shows
//! in which optical duplicate of a set is the one kept.
//!
//! Ported from `org.broadinstitute.hellbender.tools.spark.transforms.markduplicates`,
//! `...utils.read.markduplicates` and its `sparkrecords` (GATK 4.6.2.0), and
//! `picard.sam.markduplicates.util.OpticalDuplicateFinder` and `picard.sam.util.ReadNameParser`.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::hash::Hasher;
use std::io::BufRead;
use std::path::PathBuf;

use crate::external_sort::{ExternalSorter, Spill};
use gatk_engine::read;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_metrics::file::{Histogram, MetricBean, MetricsFile, Value};

/// `LibraryIdGenerator.UNKNOWN_LIBRARY`.
pub const UNKNOWN_LIBRARY: &str = "Unknown Library";
/// `MarkDuplicates.DUPLICATE_TYPE_TAG`, and its two values.
pub const DUPLICATE_TYPE: [u8; 2] = *b"DT";
pub const SEQUENCING: &str = "SQ";
const LIBRARY: &str = "LB";
/// The markers `mark` reads back off a name: never a duplicate, and an optical duplicate.
const NO_OPTICAL_MARKER: i32 = -1;
const OPTICAL_DUPLICATE_MARKER: i32 = -2;
/// `FlowBasedReadUtils.FLOW_BASED_INSIGNIFICANT_END`.
const INSIGNIFICANT_END: i32 = 0;
/// `DEFAULT_MAX_DUPLICATE_SET_SIZE`: a longer list is not looked at.
const MAX_DUPLICATE_SET_SIZE: usize = 300_000;

/// `MarkDuplicatesScoringStrategy`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scoring {
    SumOfBaseQualities,
    TotalMappedReferenceLength,
    FlowSumOfBaseQualities,
}

/// `MarkDuplicates.DuplicateTaggingPolicy`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Tagging {
    DontTag,
    OpticalOnly,
    All,
}

/// `READ_NAME_REGEX`.
#[derive(Debug, Clone)]
pub enum ReadNameRegex {
    /// The optimized capture of the last three colon-separated fields.
    Default,
    /// `null`: no locations at all.
    Off,
    /// The pattern, anchored at both ends because `Matcher.matches` is.
    Pattern(regex::Regex),
}

impl ReadNameRegex {
    /// The argument as given: the default's own text, nothing where it was set to `null`, or a
    /// pattern; one that does not compile is `Pattern.compile`'s failure, whose text it returns.
    pub fn from_arg(value: Option<&str>) -> Result<Self, String> {
        match value {
            Some("<optimized capture of last three ':' separated fields as numeric values>") => {
                Ok(ReadNameRegex::Default)
            }
            None => Ok(ReadNameRegex::Off),
            Some(pattern) => regex::Regex::new(&format!("^(?:{pattern})$"))
                .map(ReadNameRegex::Pattern)
                .map_err(|error| error.to_string()),
        }
    }
}

/// What decides the marking.
#[derive(Debug, Clone)]
pub struct MarkArguments {
    pub scoring: Scoring,
    pub dont_mark_unmapped_mates: bool,
    pub tagging: Tagging,
    pub read_name_regex: ReadNameRegex,
    pub pixel_distance: i32,
    pub flow: FlowArguments,
}

impl MarkArguments {
    /// Whether [`Summaries::push`] looks at a read's bases, not at their number alone.
    pub fn reads_bases(&self) -> bool {
        self.scoring == Scoring::FlowSumOfBaseQualities || self.flow.enabled()
    }

    /// Whether [`Summaries::push`] asks for a read's flow tags.
    pub fn reads_flow_tags(&self) -> bool {
        self.flow.quality_sum_strategy
    }
}

/// The flow half of `MarkDuplicatesSparkArgumentCollection`.
#[derive(Debug, Clone, Default)]
pub struct FlowArguments {
    pub quality_sum_strategy: bool,
    pub end_location_significant: bool,
    pub end_uncertainty: i32,
    pub use_clipped_locations: bool,
    pub skip_start_homopolymers: i32,
    pub q_is_known_end: bool,
}

impl FlowArguments {
    /// `isFlowEnabled`, which `FLOW_Q_IS_KNOWN_END` and the uncertainty alone do not turn on.
    fn enabled(&self) -> bool {
        self.quality_sum_strategy
            || self.end_location_significant
            || self.use_clipped_locations
            || self.skip_start_homopolymers != 0
    }
}

/// A failure inside a Spark task: the job grouping the names, or, `late`, the one zipping their
/// answers back onto the reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TaskFailure {
    pub message: String,
    pub late: bool,
}

fn early(message: String) -> TaskFailure {
    TaskFailure {
        message,
        late: false,
    }
}

/// `MarkDuplicatesScoringStrategy.score`: capped so that a pair's two cannot overflow, and a read
/// that failed the vendor check loses half the range.
fn score(record: &BamRecord, scoring: Scoring) -> i16 {
    let raw: i32 = match scoring {
        Scoring::SumOfBaseQualities => record
            .base_qualities
            .iter()
            .map(|quality| i32::from(*quality as i8))
            .filter(|quality| *quality >= 15)
            .sum(),
        Scoring::TotalMappedReferenceLength => {
            if read::is_unmapped(record) {
                0
            } else {
                record.cigar.reference_length() as i32
            }
        }
        Scoring::FlowSumOfBaseQualities => {
            // `FlowBasedReadUtils.flowSumOfBaseQualities`: a homopolymer scores its first quality.
            let mut sum = 0;
            let (mut last, mut effective) = (0u8, 0i32);
            for (index, base) in record.read_bases.iter().enumerate() {
                if *base != last {
                    effective = i32::from(record.base_qualities[index] as i8);
                }
                if effective >= 15 {
                    sum += effective;
                }
                last = *base;
            }
            sum
        }
    };
    let failed = if read::fails_vendor_quality_check(record) {
        i32::from(i16::MIN / 2)
    } else {
        0
    };
    (raw.min(i32::from(i16::MAX / 2)) + failed) as i16
}

/// `ReadUtils.readHasMappedMate`.
fn has_mapped_mate(record: &BamRecord) -> bool {
    read::is_paired(record) && !read::mate_is_unmapped(record)
}

/// `ReadUtils.getStrandedUnclippedStart`.
fn stranded_unclipped_start(record: &BamRecord) -> i32 {
    if read::is_reverse_strand(record) {
        gatk_engine::read_utils::unclipped_end(record)
    } else {
        gatk_engine::read_utils::unclipped_start(record)
    }
}

/// `FlowBasedRead.CLIPPING_TAG_NAME`.
fn clipping_tag(record: &BamRecord) -> Option<&str> {
    match record.tags.get(Tag::new(b"tm")) {
        Some(TagValue::Str(text)) => Some(text),
        _ => None,
    }
}

/// `FlowBasedReadUtils.readEndMarkedUnclipped`.
fn end_marked_unclipped(record: &BamRecord, q_is_known_end: bool) -> bool {
    clipping_tag(record).is_some_and(|tm| tm.contains('A') || (q_is_known_end && tm.contains('Q')))
}

/// `FlowBasedReadUtils.readEndMarkedUncertain`.
fn end_marked_uncertain(record: &BamRecord) -> bool {
    clipping_tag(record).is_some_and(|tm| tm.contains('Q') || tm.contains('Z'))
}

/// `FlowBasedReadUtils.getReadFlowOrder`: the read's group's, else the first group's that has one.
fn flow_order<'a>(record: &BamRecord, header: &'a SamHeader) -> Option<&'a str> {
    group_index(record, header)
        .and_then(|group| header.read_groups[group].attributes.get("FO"))
        .or_else(|| {
            header
                .read_groups
                .iter()
                .find_map(|group| group.attributes.get("FO"))
        })
}

/// The length `getMarkDupReadStart` and `getMarkDupReadEnd` skip off the read's start or end: whole
/// homopolymers, with the flows that read nothing counted against the number asked for.
fn skipped_homopolymers(
    record: &BamRecord,
    order: Option<&str>,
    skip: i32,
    from_end: bool,
) -> Result<i32, TaskFailure> {
    let bases = &record.read_bases;
    let at = |index: usize| {
        bases[if from_end {
            bases.len() - 1 - index
        } else {
            index
        }]
    };
    if bases.is_empty() {
        return Err(early(
            "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                .to_string(),
        ));
    }
    let order = order.map(str::as_bytes);
    // The reference never comes back from a base its flow order does not hold.
    if order.is_some_and(|flows| !bases.iter().all(|base| flows.contains(base))) {
        return Err(early(format!(
            "Read {} holds a base outside its flow order, where the reference never returns. This \
             message is the port's own and not GATK's.",
            record.read_name
        )));
    }
    let mut base = at(0);
    let mut flow = 0usize;
    let mut left = skip;
    if let Some(flows) = order {
        while flows[flow] != base {
            flow = (flow + 1) % flows.len();
            left -= 1;
        }
    }
    let mut size = 1usize;
    while size < bases.len() {
        if at(size) != base {
            left -= 1;
            if left <= 0 {
                break;
            }
            base = at(size);
            if let Some(flows) = order {
                flow = (flow + 1) % flows.len();
                while flows[flow] != base {
                    left -= 1;
                    flow = (flow + 1) % flows.len();
                }
                if left <= 0 {
                    break;
                }
            }
        }
        size += 1;
    }
    Ok(size as i32)
}

/// `FlowBasedReadUtils.getMarkDupReadStart`.
fn flow_read_start(
    record: &BamRecord,
    end_semantics: bool,
    header: &SamHeader,
    flow: &FlowArguments,
) -> Result<i32, TaskFailure> {
    let unclipped = gatk_engine::read_utils::unclipped_start(record);
    if !end_semantics && flow.skip_start_homopolymers != 0 {
        let start = unclipped
            + skipped_homopolymers(
                record,
                flow_order(record, header),
                flow.skip_start_homopolymers,
                false,
            )?;
        return Ok(if flow.use_clipped_locations {
            start.max(gatk_engine::read_utils::start(record))
        } else {
            start
        });
    }
    Ok(if end_marked_unclipped(record, flow.q_is_known_end) {
        unclipped
    } else if end_semantics && end_marked_uncertain(record) {
        INSIGNIFICANT_END
    } else if flow.use_clipped_locations {
        gatk_engine::read_utils::start(record)
    } else {
        unclipped
    })
}

/// `FlowBasedReadUtils.getMarkDupReadEnd`.
fn flow_read_end(
    record: &BamRecord,
    end_semantics: bool,
    header: &SamHeader,
    flow: &FlowArguments,
) -> Result<i32, TaskFailure> {
    let unclipped = gatk_engine::read_utils::unclipped_end(record);
    if !end_semantics && flow.skip_start_homopolymers != 0 {
        let end = unclipped
            - skipped_homopolymers(
                record,
                flow_order(record, header),
                flow.skip_start_homopolymers,
                true,
            )?;
        return Ok(if flow.use_clipped_locations {
            end.min(gatk_engine::read_utils::end(record))
        } else {
            end
        });
    }
    Ok(if end_marked_unclipped(record, flow.q_is_known_end) {
        unclipped
    } else if end_semantics && end_marked_uncertain(record) {
        INSIGNIFICANT_END
    } else if flow.use_clipped_locations {
        gatk_engine::read_utils::end(record)
    } else {
        unclipped
    })
}

/// `FlowModeFragment.getFlowSumOfBaseQualities`: a homopolymer scores its first quality.
fn flow_fragment_sum(record: &BamRecord, start: i32, end: i32) -> i32 {
    let (start, end) = if read::is_reverse_strand(record) {
        (end, start)
    } else {
        (start, end)
    };
    let first = (start - gatk_engine::read_utils::unclipped_start(record)).max(0) as usize;
    let trimmed = (gatk_engine::read_utils::unclipped_end(record) - end).max(0) as usize;
    let mut sum = 0;
    let (mut last, mut effective) = (0u8, 0i32);
    for index in first..record.read_bases.len().saturating_sub(trimmed) {
        let base = record.read_bases[index];
        if base != last {
            effective = i32::from(record.base_qualities[index] as i8);
        }
        if effective >= 15 {
            sum += effective;
        }
        last = base;
    }
    sum
}

/// `ReadsKey.longKeyForFragment`, sign extension included: its mask keeps an int negative when the
/// reference index is, so such a read's key loses its start.
pub fn fragment_key(start: i32, reverse: bool, reference_index: i32, library: u8) -> i64 {
    (i64::from(start) << 32)
        | i64::from((reference_index << 16) & 0xFFFF_0000_u32 as i32)
        | i64::from((i32::from(library as i8) << 8) & 0xFF00)
        | i64::from(reverse)
}

/// `ReadsKey.longKeyForPair`.
fn pair_key(start: i32, reverse: bool, reference_index: i32) -> i64 {
    (i64::from(start) << 32)
        | i64::from((reference_index << 16) & 0xFFFF_0000_u32 as i32)
        | i64::from(reverse)
}

/// `TransientFieldPhysicalLocation`, the part `ReadNameParser` fills. `-1` throughout until a name
/// parses, and the pixels are compressed to signed shorts for space.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Location {
    tile: i16,
    x: i32,
    y: i32,
}

impl Location {
    const NONE: Location = Location {
        tile: -1,
        x: -1,
        y: -1,
    };

    /// `PhysicalLocation.hasLocation`: `NO_VALUE` is a tile too, whatever the name said.
    fn known(&self) -> bool {
        self.tile != -1
    }

    fn of(tile: i32, x: i32, y: i32) -> Location {
        Location {
            tile: tile as i16,
            x: i32::from(x as i16),
            y: i32::from(y as i16),
        }
    }
}

/// `ReadNameParser.rapidParseInt`: digits until the first thing that is not one, and no digits at
/// all is the `NumberFormatException` the caller turns into no location.
fn rapid_parse_int(text: &str) -> Option<i32> {
    let bytes = text.as_bytes();
    let negative = bytes.first() == Some(&b'-');
    let mut value: i32 = 0;
    let mut digits = false;
    for byte in &bytes[usize::from(negative)..] {
        if !byte.is_ascii_digit() {
            break;
        }
        value = value.wrapping_mul(10).wrapping_add(i32::from(byte - b'0'));
        digits = true;
    }
    digits.then_some(if negative { -value } else { value })
}

/// `Integer.parseInt`.
fn java_parse_int(text: &str) -> Option<i32> {
    let digits = text.strip_prefix(['+', '-']).unwrap_or(text);
    if digits.is_empty() || !digits.bytes().all(|byte| byte.is_ascii_digit()) {
        return None;
    }
    text.parse().ok()
}

/// `ReadNameParser.readLocationInformation`.
fn location(name: &str, regex: &ReadNameRegex) -> Location {
    match regex {
        ReadNameRegex::Off => Location::NONE,
        ReadNameRegex::Default => {
            let fields: Vec<&str> = name.split(':').collect();
            if fields.len() != 5 && fields.len() != 7 {
                return Location::NONE;
            }
            let parsed: Vec<Option<i32>> = fields[fields.len() - 3..]
                .iter()
                .map(|field| rapid_parse_int(field))
                .collect();
            match parsed[..] {
                [Some(tile), Some(x), Some(y)] => Location::of(tile, x, y),
                _ => Location::NONE,
            }
        }
        ReadNameRegex::Pattern(pattern) => {
            let Some(groups) = pattern.captures(name) else {
                return Location::NONE;
            };
            let field = |index: usize| groups.get(index).and_then(|m| java_parse_int(m.as_str()));
            match (field(1), field(2), field(3)) {
                (Some(tile), Some(x), Some(y)) => Location::of(tile, x, y),
                _ => Location::NONE,
            }
        }
    }
}

/// What a `Fragment` or a `Pair` holds once the name has been parsed.
#[derive(Debug, Clone)]
struct Scored {
    /// Its `ReadsKey`; a fragment's is the first half.
    key: (i64, i64),
    /// The [`Summary::span`] it comes from, and its name as [`Answers`] numbers it.
    span: u32,
    group: u32,
    name: Box<str>,
    score: i16,
    first_reverse: bool,
    second_reverse: bool,
    was_flipped: bool,
    read_group: i32,
    location: Location,
    end: i32,
}

impl Scored {
    /// `Pair.getOrientationForOpticalDuplicates`, as far as `handlePairs` looks: an FR and an RF
    /// are the two it counts apart, and any other is neither.
    fn optical_orientation(&self) -> Option<bool> {
        match (self.first_reverse, self.second_reverse) {
            (true, false) => Some(self.was_flipped),
            (false, true) => Some(!self.was_flipped),
            _ => None,
        }
    }
}

/// `PAIRED_ENDS_SCORE_COMPARATOR`, the location reversed; `max` keeps the later of two equal.
fn better(first: &Scored, second: &Scored) -> Ordering {
    let located = |a: &Scored, b: &Scored| -> Ordering {
        if a.first_reverse != b.first_reverse {
            return if a.first_reverse {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }
        a.location
            .tile
            .cmp(&b.location.tile)
            .then(a.location.x.cmp(&b.location.x))
            .then(a.location.y.cmp(&b.location.y))
            .then_with(|| a.name.cmp(&b.name))
    };
    first.score.cmp(&second.score).then(located(second, first))
}

/// `stream.max`: `reduce` over `BinaryOperator.maxBy`, which keeps the left one on a tie.
fn best(group: &[Scored]) -> usize {
    let mut kept = 0;
    for index in 1..group.len() {
        if better(&group[kept], &group[index]).is_lt() {
            kept = index;
        }
    }
    kept
}

/// `OpticalDuplicateFinder.closeEnough`.
fn close_enough(left: &Scored, right: &Scored, distance: i32) -> bool {
    left.location.known()
        && right.location.known()
        && left.read_group == right.read_group
        && left.location.tile == right.location.tile
        && (left.location.x - right.location.x).abs() <= distance
        && (left.location.y - right.location.y).abs() <= distance
}

/// `OpticalDuplicateFinder.findOpticalDuplicates`, the keeper by its index if it is in `list` at all.
///
/// The fast path's threshold is read off the keeper passed in, which here is always one, and not
/// off the one that survives `keeperOrNull`.
fn optical_duplicates(
    list: &[&Scored],
    keeper: Option<usize>,
    regex: &ReadNameRegex,
    distance: i32,
) -> Vec<bool> {
    let mut flags = vec![false; list.len()];
    if matches!(regex, ReadNameRegex::Off) || list.len() < 2 || list.len() > MAX_DUPLICATE_SET_SIZE
    {
        return flags;
    }
    let keeper = keeper.filter(|index| list[*index].location.known());
    if list.len() >= 4 {
        return optical_duplicates_with_graph(list, keeper, distance);
    }
    if let Some(keeper) = keeper {
        for (index, other) in list.iter().enumerate() {
            flags[index] = index != keeper && close_enough(list[keeper], other, distance);
        }
    }
    for left in 0..list.len() {
        if Some(left) == keeper {
            continue;
        }
        for right in (left + 1)..list.len() {
            if Some(right) == keeper || (flags[left] && flags[right]) {
                continue;
            }
            if close_enough(list[left], list[right], distance) {
                let index = if flags[right] { left } else { right };
                flags[index] = true;
            }
        }
    }
    flags
}

/// `getOpticalDuplicatesFlagWithGraph`: union-find over the ends within the distance of each other
/// inside a bucket of `(read group << 16) + tile`, then one read kept per cluster, the keeper in its
/// own and the smallest x, then y, in any other.
fn optical_duplicates_with_graph(
    list: &[&Scored],
    keeper: Option<usize>,
    distance: i32,
) -> Vec<bool> {
    fn find(parent: &mut [usize], index: usize) -> usize {
        let mut root = index;
        while parent[root] != root {
            root = parent[root];
        }
        let mut walk = index;
        while parent[walk] != root {
            let next = parent[walk];
            parent[walk] = root;
            walk = next;
        }
        root
    }

    let mut flags = vec![false; list.len()];
    let mut parent: Vec<usize> = (0..list.len()).collect();
    let mut buckets: BTreeMap<i32, Vec<usize>> = BTreeMap::new();
    for (index, end) in list.iter().enumerate() {
        if end.location.known() {
            let key = (end.read_group << 16).wrapping_add(i32::from(end.location.tile));
            buckets.entry(key).or_default().push(index);
        }
    }
    for members in buckets.values() {
        for (position, left) in members.iter().enumerate() {
            for right in &members[position + 1..] {
                if (list[*left].location.x - list[*right].location.x).abs() <= distance
                    && (list[*left].location.y - list[*right].location.y).abs() <= distance
                {
                    let (a, b) = (find(&mut parent, *left), find(&mut parent, *right));
                    if a != b {
                        parent[a] = b;
                    }
                }
            }
        }
    }
    let cluster: Vec<usize> = (0..list.len())
        .map(|index| find(&mut parent, index))
        .collect();

    let mut representative: Vec<Option<usize>> = vec![None; list.len()];
    if let Some(keeper) = keeper {
        representative[cluster[keeper]] = Some(keeper);
    }
    let keeper_cluster = keeper.map(|index| cluster[index]);
    for index in 0..list.len() {
        let group = cluster[index];
        match representative[group] {
            Some(held) if Some(index) != keeper => {
                let (here, there) = (list[index].location, list[held].location);
                let smaller = here.x < there.x || (here.x == there.x && here.y < there.y);
                if keeper_cluster != Some(group) && smaller {
                    flags[held] = true;
                    representative[group] = Some(index);
                } else {
                    flags[index] = true;
                }
            }
            Some(_) => {}
            None => representative[group] = Some(index),
        }
    }
    flags
}

/// The library of one of the header's read groups.
fn library_name(header: &SamHeader, group: usize) -> &str {
    let attributes = &header.read_groups[group].attributes;
    attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY)
}

/// The header's read group a read names, by its place, with the read's other tags left alone.
fn group_index(record: &BamRecord, header: &SamHeader) -> Option<usize> {
    record.tags.with_str(Tag::new(b"RG"), |id| {
        id.and_then(|id| gatk_engine::read_group::position(header, id))
    })
}

/// `UserException.ReadMissingReadGroup` and `HeaderMissingReadGroup`.
fn missing_read_group(record: &BamRecord) -> String {
    let name = &record.read_name;
    match record
        .tags
        .with_str(Tag::new(b"RG"), |id| id.map(str::to_string))
    {
        None => format!(
            "SAM/BAM/CRAM file (unknown) is malformed: Read {name} is missing the read group (RG) \
             tag, which is required by the GATK.  Please use \
             http://gatkforums.broadinstitute.org/discussion/59/\
             companion-utilities-replacereadgroups to fix this problem"
        ),
        Some(id) => format!(
            "SAM/BAM/CRAM file (unknown) is malformed: Read {name} contains an (RG) tag with the \
             group {id} which is not found in the file header."
        ),
    }
}

/// `constructLibraryIndex`: the libraries in the order the read groups first name them.
pub fn library_index(header: &SamHeader) -> Vec<String> {
    let mut libraries: Vec<String> = Vec::new();
    for group in &header.read_groups {
        let library = group.attributes.get("LB").unwrap_or(UNKNOWN_LIBRARY);
        if !libraries.iter().any(|known| known == library) {
            libraries.push(library.to_string());
        }
    }
    libraries
}

/// What the grouping reads off a read, so the read itself need not be held while the rest of the
/// file is gathered: its name and the flags the name order looks at, the keys its starts give, its
/// scores, and the refusal the grouping raises when it reaches the read, if any.
#[derive(Default)]
struct Summary {
    partition: u32,
    name: Box<str>,
    /// The name as a number, which is what the names are sorted by to be brought together.
    name_hash: u64,
    /// The read's place in the traversal, which finds it again for its verdict and for a refusal
    /// that prints it.
    ordinal: u64,
    /// The span of neighbours by name it was read in, where the reads come grouped; else zero.
    span: u32,
    flags: u16,
    hit_index: Option<i64>,
    reference_index: i32,
    unclipped_start: i32,
    /// A fragment's own start and end, which flow mode keys on instead.
    start: i32,
    end: i32,
    score: i16,
    fragment_score: i16,
    library: u8,
    read_group: i32,
    failure: Option<Box<TaskFailure>>,
}

impl Summary {
    fn has(&self, bit: u16) -> bool {
        self.flags & bit != 0
    }

    fn non_primary(&self) -> bool {
        self.has(SECONDARY | SUPPLEMENTARY)
    }

    /// [`has_mapped_mate`] of the read: `summarize` puts its two other criteria in the flag.
    fn has_mapped_mate(&self) -> bool {
        self.has(PAIRED) && !self.has(MATE_UNMAPPED)
    }

    fn fragment_key(&self, start: i32) -> i64 {
        fragment_key(start, self.has(REVERSE), self.reference_index, self.library)
    }
}

fn take<const N: usize>(input: &mut impl BufRead) -> std::io::Result<[u8; N]> {
    let mut bytes = [0; N];
    input.read_exact(&mut bytes)?;
    Ok(bytes)
}

fn put_text(out: &mut Vec<u8>, text: &str) {
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(text.as_bytes());
}

fn take_text(input: &mut impl BufRead) -> std::io::Result<String> {
    let mut bytes = vec![0; u32::from_le_bytes(take(input)?) as usize];
    input.read_exact(&mut bytes)?;
    String::from_utf8(bytes)
        .map_err(|error| std::io::Error::new(std::io::ErrorKind::InvalidData, error))
}

impl Spill for Summary {
    fn footprint(&self) -> usize {
        // The name, and an allocator's header.
        self.name.len() + 16
    }

    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
        put_text(out, &self.name);
        out.extend_from_slice(&self.name_hash.to_le_bytes());
        out.extend_from_slice(&self.ordinal.to_le_bytes());
        out.extend_from_slice(&self.hit_index.unwrap_or_default().to_le_bytes());
        for field in [
            self.partition as i32,
            self.span as i32,
            self.reference_index,
            self.unclipped_start,
            self.start,
            self.end,
            self.read_group,
        ] {
            out.extend_from_slice(&field.to_le_bytes());
        }
        for field in [self.flags as i16, self.score, self.fragment_score] {
            out.extend_from_slice(&field.to_le_bytes());
        }
        let late = self
            .failure
            .as_ref()
            .map(|failure| 1 + u8::from(failure.late));
        out.extend_from_slice(&[
            self.library,
            u8::from(self.hit_index.is_some()),
            late.unwrap_or(0),
        ]);
        if let Some(failure) = &self.failure {
            put_text(out, &failure.message);
        }
        Ok(())
    }

    fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let name = take_text(input)?.into_boxed_str();
        let name_hash = u64::from_le_bytes(take(input)?);
        let ordinal = u64::from_le_bytes(take(input)?);
        let hit_index = i64::from_le_bytes(take(input)?);
        let fixed: [u8; 37] = take(input)?;
        let int = |at: usize| i32::from_le_bytes(std::array::from_fn(|byte| fixed[4 * at + byte]));
        let short = |at: usize| i16::from_le_bytes([fixed[28 + 2 * at], fixed[29 + 2 * at]]);
        let [library, hit, failed] = [fixed[34], fixed[35], fixed[36]];
        let failure = if failed == 0 {
            None
        } else {
            Some(Box::new(TaskFailure {
                message: take_text(input)?,
                late: failed == 2,
            }))
        };
        Ok(Some(Summary {
            partition: int(0) as u32,
            name,
            name_hash,
            ordinal,
            span: int(1) as u32,
            flags: short(0) as u16,
            hit_index: (hit != 0).then_some(hit_index),
            reference_index: int(2),
            unclipped_start: int(3),
            start: int(4),
            end: int(5),
            score: short(1),
            fragment_score: short(2),
            library,
            read_group: int(6),
            failure,
        }))
    }
}

impl Spill for Scored {
    fn footprint(&self) -> usize {
        self.name.len() + 16
    }

    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
        put_text(out, &self.name);
        out.extend_from_slice(&self.key.0.to_le_bytes());
        out.extend_from_slice(&self.key.1.to_le_bytes());
        for field in [
            self.span as i32,
            self.group as i32,
            self.read_group,
            self.end,
        ] {
            out.extend_from_slice(&field.to_le_bytes());
        }
        out.extend_from_slice(&self.score.to_le_bytes());
        out.extend_from_slice(
            &[self.first_reverse, self.second_reverse, self.was_flipped].map(u8::from),
        );
        Ok(())
    }

    /// The location is not kept: none is parsed before the group is whole.
    fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let name = take_text(input)?.into_boxed_str();
        let key = (
            i64::from_le_bytes(take(input)?),
            i64::from_le_bytes(take(input)?),
        );
        let [span, group] = [take(input)?, take(input)?].map(u32::from_le_bytes);
        let [read_group, end] = [take(input)?, take(input)?].map(i32::from_le_bytes);
        let score = i16::from_le_bytes(take(input)?);
        let [first_reverse, second_reverse, was_flipped] = take(input)?.map(|byte| byte != 0);
        Ok(Some(Scored {
            key,
            span,
            group,
            name,
            score,
            first_reverse,
            second_reverse,
            was_flipped,
            read_group,
            location: Location::NONE,
            end,
        }))
    }
}

/// A key alone.
impl Spill for i64 {
    fn footprint(&self) -> usize {
        0
    }

    fn spill(&self, out: &mut Vec<u8>) -> std::io::Result<()> {
        out.extend_from_slice(&self.to_le_bytes());
        Ok(())
    }

    fn unspill(input: &mut impl BufRead) -> std::io::Result<Option<Self>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        Ok(Some(i64::from_le_bytes(take(input)?)))
    }
}

/// `SAMRecordQueryNameComparator`'s tie-break, the `HI` tag.
pub fn hit_index(record: &BamRecord) -> Option<i64> {
    match record.tags.find(Tag::new(b"HI")).as_deref() {
        Some(TagValue::Int(value)) => Some(*value),
        _ => None,
    }
}

/// What each of the grouping's sorts holds in memory before it spills to the temporary directory.
const SORT_BUDGET: usize = 64 << 20;

type Order<T> = fn(&T, &T) -> Ordering;

/// Every read's [`Summary`], partitions in order, on its way to one group a name.
pub struct Summaries {
    reads: ExternalSorter<Summary, Order<Summary>>,
    /// The keys of the empty fragments, `EmptyFragment`s being a mapped mate's.
    empty_fragments: ExternalSorter<i64, Order<i64>>,
    last_empty: Option<i64>,
    directory: PathBuf,
    grouped: bool,
    /// Where the reads come grouped: the partition and name of the open span, and its number.
    open: (u32, String),
    spans: u32,
    count: u64,
}

impl Summaries {
    /// `grouped` where each partition's reads come with a name's together, which leaves them in
    /// their order; otherwise there is one partition, in `querynameSortReadsIfNecessary`'s.
    pub fn new(grouped: bool, directory: PathBuf) -> Self {
        // The names need only come together: what is decided by their order looks at them again.
        let order: Order<Summary> = if grouped {
            |a, b| (a.partition, a.name_hash, &a.name).cmp(&(b.partition, b.name_hash, &b.name))
        } else {
            |a, b| {
                let hashes = a.name_hash.cmp(&b.name_hash);
                hashes.then_with(|| query_name_order(a, b))
            }
        };
        Summaries {
            reads: ExternalSorter::new(order, SORT_BUDGET, &directory),
            empty_fragments: ExternalSorter::new(i64::cmp, SORT_BUDGET / 2, &directory),
            last_empty: None,
            directory,
            grouped,
            open: (0, String::new()),
            spans: 0,
            count: 0,
        }
    }

    /// The next read of the traversal. `libraries` is [`library_index`] of the same header.
    pub fn push(
        &mut self,
        partition: usize,
        record: &BamRecord,
        header: &SamHeader,
        arguments: &MarkArguments,
        libraries: &[String],
    ) -> std::io::Result<()> {
        let partition = partition as u32;
        let mut summary = summarize(record, header, arguments, libraries);
        summary.partition = partition;
        summary.name = record.read_name.as_str().into();
        let mut hasher = std::hash::DefaultHasher::new();
        hasher.write(record.read_name.as_bytes());
        summary.name_hash = hasher.finish();
        summary.ordinal = self.count;
        self.count += 1;
        if !summary.has(UNMAPPED) {
            // `spanByKey`: neighbours by name, so a name that comes back later is another group.
            if self.grouped
                && (self.spans == 0 || (self.open.0, &*self.open.1) != (partition, &*summary.name))
            {
                self.open = (partition, record.read_name.clone());
                self.spans += 1;
            }
            summary.span = self.spans;
            if !summary.non_primary() && summary.failure.is_none() && summary.has_mapped_mate() {
                let key = summary.fragment_key(summary.unclipped_start);
                if self.last_empty.replace(key) != Some(key) {
                    self.empty_fragments.push(key)?;
                }
            }
        }
        self.reads.push(summary)
    }
}

/// A read's [`Summary`], for its caller to place. `libraries` is [`library_index`] of the same
/// header.
///
/// The refusals are the ones the grouping makes reading a primary: the read group first, then a
/// flow fragment's ends. A secondary or supplementary read is looked at for its name alone.
fn summarize(
    record: &BamRecord,
    header: &SamHeader,
    arguments: &MarkArguments,
    libraries: &[String],
) -> Summary {
    // GATK also takes a read, or a mate, with no reference or no start for an unmapped one.
    let mut flags = record.flags;
    if read::is_unmapped(record) {
        flags |= UNMAPPED;
    }
    if read::mate_is_unmapped(record) {
        flags |= MATE_UNMAPPED;
    }
    let mut summary = Summary {
        flags,
        hit_index: hit_index(record),
        reference_index: record.reference_index,
        end: INSIGNIFICANT_END,
        read_group: -1,
        ..Summary::default()
    };
    if summary.has(UNMAPPED) || summary.non_primary() {
        return summary;
    }
    // `MarkDuplicatesSparkUtils.getLibraryForRead`, and the two refusals behind it.
    let Some(group) = group_index(record, header) else {
        summary.failure = Some(Box::new(early(missing_read_group(record))));
        return summary;
    };
    let library = library_name(header, group);
    summary.library = libraries.iter().position(|l| l == library).unwrap_or(0) as u8;
    summary.read_group = i32::from(group as i16);
    summary.unclipped_start = stranded_unclipped_start(record);
    summary.score = score(record, arguments.scoring);
    summary.start = summary.unclipped_start;
    summary.fragment_score = summary.score;
    let flow = &arguments.flow;
    if summary.has_mapped_mate() || !flow.enabled() {
        return summary;
    }
    // `FlowModeFragment`, which keys on a start of its own.
    let ends = || -> Result<(i32, i32, i16), TaskFailure> {
        let reverse = summary.has(REVERSE);
        let start = if reverse {
            flow_read_end(record, false, header, flow)?
        } else {
            flow_read_start(record, false, header, flow)?
        };
        let end = if !flow.end_location_significant {
            INSIGNIFICANT_END
        } else if reverse {
            flow_read_start(record, true, header, flow)?
        } else {
            flow_read_end(record, true, header, flow)?
        };
        let fragment_score = if end == INSIGNIFICANT_END {
            -1
        } else if flow.quality_sum_strategy && crate::flow_based_read::has_flow_tags(record) {
            flow_fragment_sum(record, start, end).min(i32::from(i16::MAX / 2)) as i16
        } else {
            summary.score
        };
        Ok((start, end, fragment_score))
    };
    match ends() {
        Ok((start, end, fragment_score)) => {
            summary.start = start;
            summary.end = end;
            summary.fragment_score = fragment_score;
        }
        Err(failure) => summary.failure = Some(Box::new(failure)),
    }
    summary
}

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const FIRST: u16 = 0x40;
const SECOND: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const SUPPLEMENTARY: u16 = 0x800;

/// `SAMRecordQueryNameComparator.compare` over two summaries, as `htsjdk_bam::query_name::compare`
/// takes it over the reads.
fn query_name_order(a: &Summary, b: &Summary) -> Ordering {
    let cmp = a.name.cmp(&b.name);
    if cmp != Ordering::Equal {
        return cmp;
    }
    let (a_paired, b_paired) = (a.has(PAIRED), b.has(PAIRED));
    if a_paired || b_paired {
        if !a_paired {
            return Ordering::Greater;
        }
        if !b_paired {
            return Ordering::Less;
        }
        if a.has(FIRST) && b.has(SECOND) {
            return Ordering::Less;
        }
        if a.has(SECOND) && b.has(FIRST) {
            return Ordering::Greater;
        }
    }
    for bit in [REVERSE, SECONDARY, SUPPLEMENTARY] {
        if a.has(bit) != b.has(bit) {
            return a.has(bit).cmp(&b.has(bit));
        }
    }
    match (a.hit_index, b.hit_index) {
        (Some(h1), Some(h2)) => h1.cmp(&h2),
        (Some(_), None) => Ordering::Greater,
        (None, Some(_)) => Ordering::Less,
        (None, None) => Ordering::Equal,
    }
}

/// The verdict on each name as the grouping finds it, by the number of the name's group.
struct Verdicts {
    values: Vec<i32>,
    /// The first name given a second time, as a map filled in the reference's order finds it.
    repeated: Option<(Option<u32>, Box<str>)>,
}

/// The value of a name that is not among those the grouping keeps: its reads are duplicates.
const NOT_KEPT: i32 = i32::MIN;

impl Verdicts {
    /// The name of `group` is not a duplicate. The names given twice are ordered by the span `at`
    /// and then by name, those without a span coming last and in the order they are given.
    fn keep(&mut self, at: Option<u32>, group: u32, name: &str, value: i32) {
        let held = &mut self.values[group as usize];
        if *held == NOT_KEPT {
            *held = value;
        } else if self.repeated.as_ref().is_none_or(|(first, held)| {
            at.is_some_and(|at| (at, name) < (first.unwrap_or(u32::MAX), held))
        }) {
            self.repeated = Some((at, name.into()));
        }
    }
}

/// Why the grouping refused a span.
enum Refusal {
    Task(TaskFailure),
    /// More than two primaries, by their ordinals.
    Primaries(u32, Vec<u64>),
}

/// The items of `sorted` in runs of neighbours that `same` holds together, a run at a time.
fn next_run<T>(
    sorted: &mut std::iter::Peekable<impl Iterator<Item = std::io::Result<T>>>,
    run: &mut Vec<T>,
    same: impl Fn(&T, &T) -> bool,
) -> std::io::Result<bool> {
    run.clear();
    let Some(first) = sorted.next().transpose()? else {
        return Ok(false);
    };
    run.push(first);
    while let Some(item) =
        sorted.next_if(|item| item.as_ref().map_or(true, |item| same(&run[0], item)))
    {
        run.push(item?);
    }
    Ok(true)
}

/// [`Answers::groups`] and [`Answers::values`].
type Names = (Vec<u32>, Vec<i32>);

/// `transformToDuplicateNames`: the names that are not duplicates, with what `mark` reads off
/// each, and the reads of each name.
///
/// `render` prints a partition's reads by their ordinals, for the refusal of a name with more than
/// two primaries.
///
/// `splitByType` is three sorts rather than a map of lists: the keys of the empty fragments, the
/// fragments and the pairs, a key's entries in the order of their spans.
fn names_of_non_duplicates(
    summaries: Summaries,
    arguments: &MarkArguments,
    optical: bool,
    render: &mut dyn FnMut(usize, &[u64]) -> Vec<String>,
) -> std::io::Result<Result<Names, TaskFailure>> {
    // shortcut: u32 numbers, so at most 4 G names.
    let mut groups = vec![0u32; summaries.count as usize];
    let mut verdicts = Verdicts {
        values: Vec::new(),
        repeated: None,
    };
    let by_key: Order<Scored> = |a, b| (a.key, a.span, &a.name).cmp(&(b.key, b.span, &b.name));
    let mut fragments = ExternalSorter::new(by_key, SORT_BUDGET, &summaries.directory);
    let mut pairs = ExternalSorter::new(by_key, SORT_BUDGET, &summaries.directory);
    let mut refusal: Option<((u32, Box<str>), Refusal)> = None;
    let mut reads = summaries.reads.finish()?.peekable();
    let mut run = Vec::new();
    while next_run(&mut reads, &mut run, |a, b| {
        a.partition == b.partition && a.name == b.name
    })? {
        let group = verdicts.values.len() as u32;
        verdicts.values.push(NOT_KEPT);
        for summary in &run {
            groups[summary.ordinal as usize] = group;
        }
        run.retain(|summary| !summary.has(UNMAPPED));
        for reads in run.chunk_by(|a, b| a.span == b.span) {
            let span = reads[0].span;
            let refused = span_of(
                reads,
                (span, group),
                &mut verdicts,
                &mut fragments,
                &mut pairs,
            )?;
            if let Some(refused) = refused {
                let at = (span, reads[0].name.clone());
                if refusal.as_ref().is_none_or(|(first, _)| at < *first) {
                    refusal = Some((at, refused));
                }
            }
        }
    }
    drop(reads);
    match refusal {
        Some((_, Refusal::Task(failure))) => return Ok(Err(failure)),
        Some((_, Refusal::Primaries(partition, ordinals))) => {
            return Ok(Err(early(format!(
                "MarkDuplicatesSpark only supports singleton fragments and pairs. We found the \
                 following group with >2 primary reads: ( {} number of reads). \n{}.",
                ordinals.len(),
                render(partition as usize, &ordinals)
                    .iter()
                    .map(|read| format!("indexpair[{partition},{read}]"))
                    .collect::<Vec<_>>()
                    .join("\n")
            ))));
        }
        None => {}
    }

    let same_key = |a: &Scored, b: &Scored| a.key == b.key;
    let mut keep = |scored: &Scored, value: i32| {
        verdicts.keep(None, scored.group, &scored.name, value);
    };
    let mut run = Vec::new();
    if !fragments.is_empty() {
        let mut fragments = fragments.finish()?.peekable();
        let mut empty = summaries.empty_fragments.finish()?;
        let mut reached = empty.next().transpose()?;
        while next_run(&mut fragments, &mut run, same_key)? {
            let key = run[0].key.0;
            while reached.is_some_and(|empty| empty < key) {
                reached = empty.next().transpose()?;
            }
            if reached == Some(key) {
                continue;
            }
            let group = std::mem::take(&mut run);
            if arguments.flow.end_location_significant {
                handle_fragments_with_end(group, arguments, &mut keep);
            } else {
                handle_fragments(group, arguments, &mut keep);
            }
        }
    }
    let mut pairs = pairs.finish()?.peekable();
    while next_run(&mut pairs, &mut run, same_key)? {
        handle_pairs(&mut run, arguments, optical, &mut keep);
    }
    if let Some((_, name)) = verdicts.repeated {
        return Ok(Err(TaskFailure {
            message: format!(
                "Detected multiple mark duplicate records objects corresponding to read \
                 with name '{name}', this could be the result of the file sort order being \
                 incorrect or that a previous tool has let readnames span multiple \
                 partitions"
            ),
            late: true,
        }));
    }
    Ok(Ok((groups, verdicts.values)))
}

/// One span's mapped reads: its fragment or its pair, or its name kept where it has neither.
fn span_of(
    reads: &[Summary],
    (span, group): (u32, u32),
    verdicts: &mut Verdicts,
    fragments: &mut ExternalSorter<Scored, Order<Scored>>,
    pairs: &mut ExternalSorter<Scored, Order<Scored>>,
) -> std::io::Result<Option<Refusal>> {
    let primaries = || reads.iter().filter(|summary| !summary.non_primary());
    if let Some(failure) = primaries().find_map(|summary| summary.failure.as_ref()) {
        return Ok(Some(Refusal::Task((**failure).clone())));
    }
    let count = primaries().count();
    if count > 2 {
        let ordinals = primaries().map(|summary| summary.ordinal).collect();
        return Ok(Some(Refusal::Primaries(reads[0].partition, ordinals)));
    }
    for summary in primaries().filter(|summary| !summary.has_mapped_mate()) {
        fragments.push(Scored {
            key: (summary.fragment_key(summary.start), 0),
            span,
            group,
            name: summary.name.clone(),
            score: summary.fragment_score,
            first_reverse: summary.has(REVERSE),
            second_reverse: false,
            was_flipped: false,
            read_group: -1,
            location: Location::NONE,
            end: summary.end,
        })?;
    }
    let mut mates = primaries().filter(|summary| summary.has_mapped_mate());
    match (mates.next(), mates.next()) {
        (Some(read1), Some(read2)) => pairs.push(new_pair(read1, read2, (span, group)))?,
        (Some(only), None) => verdicts.keep(Some(span), group, &only.name, NO_OPTICAL_MARKER),
        // Secondary and supplementary reads alone.
        _ if count == 0 => verdicts.keep(Some(span), group, &reads[0].name, NO_OPTICAL_MARKER),
        _ => {}
    }
    Ok(None)
}

/// `handleFragments`: the best of them, once the names are parsed.
fn handle_fragments(
    mut fragments: Vec<Scored>,
    arguments: &MarkArguments,
    keep: &mut impl FnMut(&Scored, i32),
) {
    if fragments.len() > 1 {
        for fragment in &mut fragments {
            fragment.location = location(&fragment.name, &arguments.read_name_regex);
        }
    }
    keep(&fragments[best(&fragments)], NO_OPTICAL_MARKER);
}

/// `handleFragmentsWithEndPosition`: by end, then runs whose ends lie within the uncertainty of
/// the run so far, a best from each. An insignificant end goes with whichever run is open.
fn handle_fragments_with_end(
    mut fragments: Vec<Scored>,
    arguments: &MarkArguments,
    keep: &mut impl FnMut(&Scored, i32),
) {
    if let [only] = &fragments[..] {
        keep(only, 0);
        return;
    }
    fragments.sort_by_key(|fragment| fragment.end);
    let uncertainty = arguments.flow.end_uncertainty;
    let mut run: Vec<Scored> = Vec::new();
    let (mut low, mut high) = (0, 0);
    for fragment in fragments {
        let end = fragment.end;
        if run.is_empty() {
            if end != INSIGNIFICANT_END {
                low = end - uncertainty;
                high = end + uncertainty;
            }
        } else if end == INSIGNIFICANT_END {
            // Simply accumulated.
        } else if low == 0 {
            low = end - uncertainty;
            high = end + uncertainty;
        } else if end >= low && end <= high {
            low = low.min(end - uncertainty);
            high = high.max(end + uncertainty);
        } else {
            handle_fragments(std::mem::take(&mut run), arguments, keep);
            low = end - uncertainty;
            high = end + uncertainty;
        }
        run.push(fragment);
    }
    if !run.is_empty() {
        handle_fragments(run, arguments, keep);
    }
}

/// `Pair`'s constructor: the read further left first, with FR forced when both start alike.
fn new_pair(read1: &Summary, read2: &Summary, (span, group): (u32, u32)) -> Scored {
    let (start1, start2) = (read1.unclipped_start, read2.unclipped_start);
    let (index1, index2) = (read1.reference_index, read2.reference_index);
    let in_order = if index1 != index2 {
        index1 < index2
    } else {
        start1 <= start2
    };
    let (mut first, mut second) = if in_order {
        (read1, read2)
    } else {
        (read2, read1)
    };
    if index1 == index2 && start1 == start2 && first.has(REVERSE) && !second.has(REVERSE) {
        std::mem::swap(&mut first, &mut second);
    }
    Scored {
        key: (
            first.fragment_key(first.unclipped_start),
            pair_key(
                second.unclipped_start,
                second.has(REVERSE),
                second.reference_index,
            ),
        ),
        span,
        group,
        name: read1.name.clone(),
        score: read1.score.wrapping_add(read2.score),
        first_reverse: first.has(REVERSE),
        second_reverse: second.has(REVERSE),
        was_flipped: second.has(FIRST),
        // The FIRST read's in the template's order, not the leftmost's.
        read_group: read1.read_group,
        location: Location::NONE,
        end: INSIGNIFICANT_END,
    }
}

/// `handlePairs`, and `countOpticalDuplicates` under it. One pair is settled before any name is
/// parsed; FR and RF are counted apart only when both are there.
fn handle_pairs(
    pairs: &mut [Scored],
    arguments: &MarkArguments,
    optical: bool,
    keep: &mut impl FnMut(&Scored, i32),
) {
    if let [only] = pairs {
        keep(only, 0);
        return;
    }
    for pair in pairs.iter_mut() {
        pair.location = location(&pair.name, &arguments.read_name_regex);
    }
    let pairs = &*pairs;
    let kept = best(pairs);
    let mut count = |members: &[usize]| {
        let list: Vec<&Scored> = members.iter().map(|index| &pairs[*index]).collect();
        let keeper = members.iter().position(|index| *index == kept);
        let flags = optical_duplicates(
            &list,
            keeper,
            &arguments.read_name_regex,
            arguments.pixel_distance,
        );
        let mut total = 0;
        for (position, flag) in flags.iter().enumerate() {
            if *flag {
                total += 1;
                if optical {
                    keep(list[position], OPTICAL_DUPLICATE_MARKER);
                }
            }
        }
        total
    };
    let orientation = |wanted: bool| -> Vec<usize> {
        (0..pairs.len())
            .filter(|index| pairs[*index].optical_orientation() == Some(wanted))
            .collect()
    };
    let (fr, rf) = (orientation(false), orientation(true));
    let total = if !fr.is_empty() && !rf.is_empty() {
        count(&fr) + count(&rf)
    } else {
        count(&(0..pairs.len()).collect::<Vec<_>>())
    };
    keep(&pairs[kept], total);
}

/// The names that are not duplicates, the reads of each, and what marking them takes:
/// `MarkDuplicatesSpark.mark` once the grouping has answered.
pub struct Answers {
    /// The number of each read's name, by the read's place in the traversal, and each name's value.
    groups: Vec<u32>,
    values: Vec<i32>,
    tagging: Tagging,
    mark_unmapped_mates: bool,
}

/// The grouping over every read's [`Summary`].
///
/// `render` prints a partition's reads by their ordinals, for the refusal that shows them. The
/// outer error is a sort that could not spill to its directory or read back what it had.
pub fn answers(
    summaries: Summaries,
    arguments: &MarkArguments,
    render: &mut dyn FnMut(usize, &[u64]) -> Vec<String>,
) -> std::io::Result<Result<Answers, TaskFailure>> {
    let optical = arguments.tagging != Tagging::DontTag;
    let names = names_of_non_duplicates(summaries, arguments, optical, render)?;
    Ok(names.map(|(groups, values)| Answers {
        groups,
        values,
        tagging: arguments.tagging,
        mark_unmapped_mates: !arguments.dont_mark_unmapped_mates,
    }))
}

impl Answers {
    /// What the traversal's read `ordinal` is marked with.
    ///
    /// The verdict is the name's, so the reads of a name are marked alike whatever order they
    /// come in; only which of them carries the count depends on it, and the metrics only sum it.
    pub fn verdict(&mut self, ordinal: u64, record: &BamRecord) -> Mark {
        let value = &mut self.values[self.groups[ordinal as usize] as usize];
        let mut mark = Mark {
            flags: record.flags & !DUPLICATE,
            kind: None,
            optical: NO_OPTICAL_MARKER,
        };
        match *value {
            OPTICAL_DUPLICATE_MARKER => {
                mark.flags |= DUPLICATE;
                mark.kind = Some(SEQUENCING);
            }
            NOT_KEPT => {
                let unmapped_pair = read::is_unmapped(record)
                    && (!read::is_paired(record) || read::mate_is_unmapped(record));
                if !unmapped_pair && (self.mark_unmapped_mates || !read::is_unmapped(record)) {
                    mark.flags |= DUPLICATE;
                    mark.kind = (self.tagging == Tagging::All).then_some(LIBRARY);
                }
            }
            _ => {
                if self.mark_unmapped_mates || !read::is_unmapped(record) {
                    mark.optical = std::mem::replace(value, NO_OPTICAL_MARKER);
                }
            }
        }
        mark
    }

    /// Marks the traversal's read `ordinal` and returns the optical count it carries for the
    /// metrics.
    pub fn mark(&mut self, ordinal: u64, record: &mut BamRecord) -> i32 {
        let mark = self.verdict(ordinal, record);
        let tag = Tag::new(&DUPLICATE_TYPE);
        record.flags = mark.flags;
        record.tags.remove(tag);
        if let Some(kind) = mark.kind {
            record.tags.insert(tag, TagValue::Str(kind.to_string()));
        }
        mark.optical
    }
}

/// What one read is marked with: its flags, the `DT` it carries if any, and the optical count for
/// the metrics.
pub struct Mark {
    pub flags: u16,
    pub kind: Option<&'static str>,
    pub optical: i32,
}

impl Mark {
    pub fn is_duplicate(&self) -> bool {
        self.flags & DUPLICATE != 0
    }
}

/// The marked reads with, for each, the optical count `mark` leaves in its transient attribute.
pub struct Marked {
    pub reads: Vec<BamRecord>,
    optical_counts: Vec<i32>,
}

/// `MarkDuplicatesSpark.mark`, over partitions already ordered and grouped by name, in memory.
pub fn mark(
    partitions: Vec<Vec<BamRecord>>,
    header: &SamHeader,
    arguments: &MarkArguments,
) -> Result<Marked, TaskFailure> {
    let libraries = library_index(header);
    let unsorted = |error| early(format!("could not sort the reads: {error}"));
    let mut summaries = Summaries::new(true, std::env::temp_dir());
    for (partition, reads) in partitions.iter().enumerate() {
        for record in reads {
            summaries
                .push(partition, record, header, arguments, &libraries)
                .map_err(unsorted)?;
        }
    }
    let mut verdicts = {
        let mut render = |_: usize, ordinals: &[u64]| -> Vec<String> {
            ordinals
                .iter()
                .filter_map(|at| partitions.iter().flatten().nth(*at as usize))
                .map(|read| gatk_engine::assembly_region::render_read(read, header))
                .collect()
        };
        answers(summaries, arguments, &mut render).map_err(unsorted)??
    };
    let mut reads = Vec::new();
    let mut optical_counts = Vec::new();
    for (ordinal, mut record) in (0..).zip(partitions.into_iter().flatten()) {
        optical_counts.push(verdicts.mark(ordinal, &mut record));
        reads.push(record);
    }
    Ok(Marked {
        reads,
        optical_counts,
    })
}

const DUPLICATE: u16 = 0x400;

/// `GATKDuplicationMetrics`.
#[derive(Debug, Clone, Default)]
struct DuplicationMetrics {
    library: String,
    unpaired_reads_examined: i64,
    read_pairs_examined: i64,
    secondary_or_supplementary: i64,
    unmapped_reads: i64,
    unpaired_read_duplicates: i64,
    read_pair_duplicates: i64,
    read_pair_optical_duplicates: i64,
    percent_duplication: f64,
    estimated_library_size: Option<i64>,
}

impl MetricBean for DuplicationMetrics {
    fn class_name(&self) -> &str {
        "org.broadinstitute.hellbender.utils.read.markduplicates.GATKDuplicationMetrics"
    }

    fn columns(&self) -> &[&'static str] {
        &[
            "LIBRARY",
            "UNPAIRED_READS_EXAMINED",
            "READ_PAIRS_EXAMINED",
            "SECONDARY_OR_SUPPLEMENTARY_RDS",
            "UNMAPPED_READS",
            "UNPAIRED_READ_DUPLICATES",
            "READ_PAIR_DUPLICATES",
            "READ_PAIR_OPTICAL_DUPLICATES",
            "PERCENT_DUPLICATION",
            "ESTIMATED_LIBRARY_SIZE",
        ]
    }

    fn values(&self) -> Vec<Value> {
        vec![
            Value::Str(self.library.clone()),
            Value::Long(self.unpaired_reads_examined),
            Value::Long(self.read_pairs_examined),
            Value::Long(self.secondary_or_supplementary),
            Value::Long(self.unmapped_reads),
            Value::Long(self.unpaired_read_duplicates),
            Value::Long(self.read_pair_duplicates),
            Value::Long(self.read_pair_optical_duplicates),
            Value::Double(self.percent_duplication),
            self.estimated_library_size.map_or(Value::Null, Value::Long),
        ]
    }
}

impl DuplicationMetrics {
    /// `DuplicationMetrics.calculateDerivedFields`, which also takes back the zero `generateMetrics`
    /// put where the size has no estimate.
    fn derive(&mut self) {
        self.estimated_library_size = estimate_library_size(
            self.read_pairs_examined - self.read_pair_optical_duplicates,
            self.read_pairs_examined - self.read_pair_duplicates,
        );
        let examined = self.unpaired_reads_examined + self.read_pairs_examined;
        self.percent_duplication = if examined != 0 {
            (self.unpaired_read_duplicates + self.read_pair_duplicates * 2) as f64
                / (self.unpaired_reads_examined + self.read_pairs_examined * 2) as f64
        } else {
            0.0
        };
    }

    /// `calculateRoiHistogram`, a hundred bins from one times the coverage up. Its `Math.exp` is
    /// `StrictMath.exp` here, as in [`f`].
    fn roi_histogram(&self) -> Option<Histogram> {
        let size = self.estimated_library_size?;
        let unique = self.read_pairs_examined - self.read_pair_duplicates;
        let roi = |x: f64| {
            size as f64
                * (1.0
                    - jmath::strict_math::exp(-(x * self.read_pairs_examined as f64) / size as f64))
                / unique as f64
        };
        Some(Histogram {
            bin_label: "BIN".to_string(),
            value_label: "CoverageMult".to_string(),
            key_class: "java.lang.Double".to_string(),
            bins: (1..=100)
                .map(|step| {
                    let x = f64::from(step);
                    (format!("{x:.1}"), roi(x))
                })
                .collect(),
        })
    }
}

/// `DuplicationMetrics.f`.
///
/// Picard writes `Math.exp`; this is `StrictMath.exp` (fdlibm), a named stand-in at most one ulp
/// away (htsjdk-rs decision 0025), as in `roi_histogram`. The `markduplicatesspark` suites hold the
/// library size and histogram it feeds.
fn f(x: f64, c: f64, n: f64) -> f64 {
    c / x - 1.0 + jmath::strict_math::exp(-n / x)
}

/// `DuplicationMetrics.estimateLibrarySize`: forty bisections, and nothing where there is nothing
/// to estimate from.
fn estimate_library_size(read_pairs: i64, unique_read_pairs: i64) -> Option<i64> {
    if read_pairs <= 0 || read_pairs - unique_read_pairs <= 0 {
        return None;
    }
    let (unique, pairs) = (unique_read_pairs as f64, read_pairs as f64);
    let (mut low, mut high) = (1.0f64, 100.0f64);
    while f(high * unique, unique, pairs) > 0.0 {
        high *= 10.0;
    }
    for _ in 0..40 {
        let middle = (low + high) / 2.0;
        let u = f(middle * unique, unique, pairs);
        if u == 0.0 {
            break;
        } else if u > 0.0 {
            low = middle;
        } else if u < 0.0 {
            high = middle;
        }
    }
    Some((unique * (low + high) / 2.0) as i64)
}

/// `MarkDuplicatesSparkUtils.generateMetrics`, a marked read at a time, in any order.
#[derive(Default)]
pub struct Metrics {
    rows: BTreeMap<String, DuplicationMetrics>,
}

impl Metrics {
    /// One read, whether it is marked a duplicate, and the optical count it carries.
    pub fn add(&mut self, record: &BamRecord, duplicate: bool, optical: i32, header: &SamHeader) {
        let library = group_index(record, header)
            .map_or(UNKNOWN_LIBRARY, |group| library_name(header, group));
        if !self.rows.contains_key(library) {
            self.rows.insert(
                library.to_string(),
                DuplicationMetrics {
                    library: library.to_string(),
                    ..Default::default()
                },
            );
        }
        let row = self.rows.get_mut(library).expect("inserted above");
        let unmapped = read::is_unmapped(record);
        let other =
            read::is_secondary_alignment(record) || read::is_supplementary_alignment(record);
        let mate = has_mapped_mate(record);
        if unmapped {
            row.unmapped_reads += 1;
        } else if other {
            row.secondary_or_supplementary += 1;
        } else if !mate {
            row.unpaired_reads_examined += 1;
        } else {
            row.read_pairs_examined += 1;
        }
        if duplicate && !other && !unmapped {
            if mate {
                row.read_pair_duplicates += 1;
            } else {
                row.unpaired_read_duplicates += 1;
            }
        }
        if optical > -1 {
            row.read_pair_optical_duplicates += i64::from(optical);
        }
    }

    /// The metrics file, under `headers`.
    pub fn file(self, header: &SamHeader, headers: &[String]) -> String {
        let mut rows = self.rows;
        let held: BTreeSet<String> = rows.keys().cloned().collect();
        for row in rows.values_mut() {
            row.read_pairs_examined /= 2;
            row.read_pair_duplicates /= 2;
        }
        for library in library_index(header) {
            rows.entry(library.clone())
                .or_insert_with(|| DuplicationMetrics {
                    library,
                    ..Default::default()
                });
        }
        let mut file = MetricsFile::default();
        for line in headers {
            file.add_header(line);
        }
        let mut histogram = None;
        for row in rows.values_mut() {
            row.derive();
            if held.len() == 1 && held.contains(&row.library) {
                histogram = row.roi_histogram();
            }
        }
        for row in rows.into_values() {
            file.add_metric(&row);
        }
        file.histograms.extend(histogram);
        file.write()
    }
}

/// `generateMetrics` and `saveMetricsRDD`: a row for each library the header names or a read fell
/// in, by name, and a histogram when exactly one library held reads.
pub fn metrics_file(marked: &Marked, header: &SamHeader, headers: &[String]) -> String {
    let mut metrics = Metrics::default();
    for (record, optical) in marked.reads.iter().zip(&marked.optical_counts) {
        metrics.add(record, read::is_duplicate(record), *optical, header);
    }
    metrics.file(header, headers)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_name_parses_only_with_five_or_seven_fields() {
        let default = ReadNameRegex::Default;
        assert_eq!(location("a:b:1:2:3", &default), Location::of(1, 2, 3));
        assert_eq!(location("a:b:c:d:1:2:3", &default), Location::of(1, 2, 3));
        assert_eq!(location("b:1:2:3", &default), Location::NONE);
        assert_eq!(location("plain", &default), Location::NONE);
    }

    /// The summaries sort as their reads do under htsjdk's comparator, on every pair of names,
    /// flags and `HI` values that reach one of its tie-breaks.
    #[test]
    fn summaries_take_the_name_order_of_their_reads() {
        let arguments = MarkArguments {
            scoring: Scoring::SumOfBaseQualities,
            dont_mark_unmapped_mates: false,
            tagging: Tagging::DontTag,
            read_name_regex: ReadNameRegex::Default,
            pixel_distance: 100,
            flow: FlowArguments::default(),
        };
        let header = SamHeader::default();
        let mut reads = Vec::new();
        for name in ["a", "b"] {
            for flags in [
                0u16, 0x1, 0x41, 0x81, 0x51, 0x101, 0x801, 0x10, 0x100, 0x800, 0x911,
            ] {
                for hit in [None, Some(1), Some(2)] {
                    let mut read = BamRecord {
                        read_name: name.to_string(),
                        flags,
                        ..BamRecord::default()
                    };
                    if let Some(hit) = hit {
                        read.tags.insert(Tag::new(b"HI"), TagValue::Int(hit));
                    }
                    reads.push(read);
                }
            }
        }
        let summaries: Vec<Summary> = reads
            .iter()
            .map(|read| Summary {
                name: read.read_name.as_str().into(),
                ..summarize(read, &header, &arguments, &[])
            })
            .collect();
        for (left, a) in reads.iter().zip(&summaries) {
            for (right, b) in reads.iter().zip(&summaries) {
                assert_eq!(
                    query_name_order(a, b),
                    htsjdk_bam::query_name::compare(left, right),
                    "{:#x} {:?} against {:#x} {:?}",
                    left.flags,
                    a.hit_index,
                    right.flags,
                    b.hit_index
                );
            }
        }
    }

    #[test]
    fn the_size_has_no_estimate_without_duplicates() {
        assert_eq!(estimate_library_size(10, 10), None);
        assert_eq!(estimate_library_size(0, 0), None);
        assert!(estimate_library_size(10, 8).is_some());
    }
}
