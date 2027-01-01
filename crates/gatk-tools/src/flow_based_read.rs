//! Ported from `org.broadinstitute.hellbender.utils.read.FlowBasedRead` (GATK 4.6.2.0): the flow
//! matrix a flow-based read carries, built from its `tp` and `t0` tags.
//!
//! A flow read's bases are a flow KEY in disguise: the flow order `TGCA` is cycled, and each flow
//! reports how many copies of its base were read, zero included. The matrix has one column per flow
//! and one row per hmer length from zero to `maxHmer`, and a cell is the probability that the flow
//! really held that many bases.
//!
//! # How the `tp` tag fills it
//!
//! ```java
//! final int loc = Math.max(Math.min(flowCall+tp[i], maxHmer),0);
//! if (flowMatrix[loc][flowIdx] == perHmerMinErrorProb) flowMatrix[loc][flowIdx] = probs[i];
//! else                                                 flowMatrix[loc][flowIdx] += probs[i];
//! ```
//!
//! Each base of an hmer carries a `tp` offset and its quality: the quality is the probability of
//! the hmer being `call + tp` long instead. A cell still at the filling value is REPLACED, and one
//! already written is ADDED to, so two bases naming the same length sum. The called cell is then
//! set to `1 - sum`, over the rows below `maxHmer` only, and never lower than 0.1.
//!
//! # The filling value of zero is a different mode
//!
//! `--flow-fill-empty-bins-value 0` does not fill with zero: it estimates a floor from the read's
//! own best quality and divides it by `maxHmer`, which is why the empty-cell probability of the
//! `t0` test and the clipping threshold of `clipProbs` are two different numbers.
//!
//! # Only the production format is ported
//!
//! The vestigial `kr` and `ti` layouts are refused as a port limitation, and so is a read group
//! that is not flow-based, which the reference turns into a `NullPointerException`.

pub use gatk_annotation::flow::base_array_to_key;
use gatk_annotation::flow::base_array_to_key_and_flows;
use gatk_engine::math_utils::java_max;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::header::SamHeader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};

/// `FlowBasedRead.MAX_CLASS`, the maximal hmer when the read group has no `mc`.
pub const MAX_CLASS: i32 = 12;
/// `MINIMAL_CALL_PROB`, the floor of the called cell.
const MINIMAL_CALL_PROB: f64 = 0.1;
/// `FLOW_MATRIX_TAG_NAME`.
pub const FLOW_MATRIX_TAG: &[u8; 2] = b"tp";
/// `FLOW_MATRIX_T0_TAG_NAME`.
pub const FLOW_MATRIX_T0_TAG: &[u8; 2] = b"t0";
/// The two vestigial layouts, `FLOW_MATRiX_OLD_TAG_KR` and `..._TI`.
const OLD_TAG_KR: &[u8; 2] = b"kr";
const OLD_TAG_TI: &[u8; 2] = b"ti";

/// `FlowBasedArgumentCollection`, the arguments that shape the matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct FlowArguments {
    pub use_t0_tag: bool,
    pub remove_longer_than_one_indels: bool,
    pub remove_one_to_zero_probs: bool,
    pub filling_value: f64,
    pub symmetric_indels: bool,
    pub only_ins_or_del: bool,
    pub disallow_larger_probs: bool,
    pub lump_probs: bool,
    pub retain_max_n_probs: bool,
    pub flow_matrix_mods: Option<String>,
    pub keep_boundary_flows: bool,
}

impl Default for FlowArguments {
    fn default() -> Self {
        FlowArguments {
            use_t0_tag: false,
            remove_longer_than_one_indels: false,
            remove_one_to_zero_probs: false,
            filling_value: 0.001,
            symmetric_indels: false,
            only_ins_or_del: false,
            disallow_larger_probs: false,
            lump_probs: false,
            retain_max_n_probs: false,
            flow_matrix_mods: None,
            keep_boundary_flows: false,
        }
    }
}

/// Why a flow read could not be built: the reference's exception, by class and message.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FlowReadError {
    pub class: &'static str,
    pub message: String,
    /// The reference would have gone on, into a layout the port does not read.
    pub port_limitation: bool,
}

impl FlowReadError {
    fn thrown(class: &'static str, message: String) -> Self {
        FlowReadError {
            class,
            message,
            port_limitation: false,
        }
    }

    fn out_of_bounds(index: i64, length: usize) -> Self {
        Self::thrown(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {length}"),
        )
    }

    fn limitation(message: String) -> Self {
        FlowReadError {
            class: "",
            message,
            port_limitation: true,
        }
    }
}

/// `FlowBasedReadUtils.ReadGroupInfo`, for a flow read group: its flow order and maximal class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReadGroupInfo {
    pub flow_order: String,
    pub max_class: i32,
}

/// `NGSPlatform.fromReadGroupPL`, reduced to the two platforms that make a group flow-based.
pub(crate) fn platform(pl: &str) -> Option<&'static str> {
    match pl.to_ascii_uppercase().as_str() {
        "ULTIMA" => Some("ULTIMA"),
        "454" | "LS454" => Some("LS454"),
        _ => None,
    }
}

/// `FlowBasedReadUtils.getReadGroupInfo`: a read without flow tags is refused first.
pub fn read_group_info(
    read: &BamRecord,
    header: &SamHeader,
) -> Result<ReadGroupInfo, FlowReadError> {
    if !has_flow_tags(read) {
        return Err(FlowReadError::thrown(
            "java.lang.IllegalArgumentException",
            format!(
                "read must be flow based: {}",
                gatk_engine::assembly_region::render_read(read, header)
            ),
        ));
    }
    let Some(group) = gatk_engine::read_group::resolve(read, header) else {
        // `Utils.nonNull(name)`, or the null `hdr.getReadGroup(name)` answers.
        return Err(if read.tags.get(Tag::new(b"RG")).is_none() {
            FlowReadError::thrown(
                "java.lang.IllegalArgumentException",
                "Null object is not allowed here.".to_string(),
            )
        } else {
            FlowReadError::thrown(
                "java.lang.NullPointerException",
                "Cannot invoke \"htsjdk.samtools.SAMReadGroupRecord.getPlatform()\" because \
                 \"readGroup\" is null"
                    .to_string(),
            )
        });
    };
    let flow_order = group.attributes.get("FO");
    let platform = group.attributes.get("PL").and_then(platform);
    if platform == Some("ULTIMA") && flow_order.is_none() {
        return Err(malformed_ultima(group));
    }
    let max_class = match group.attributes.get("mc").filter(|_| platform.is_some()) {
        None => MAX_CLASS,
        Some(text) => text.parse::<i32>().map_err(|_| {
            FlowReadError::thrown(
                "java.lang.NumberFormatException",
                format!("For input string: \"{text}\""),
            )
        })?,
    };
    // Neither a group of another platform nor an old one has a flow order to give, and the
    // matrix's construction reads it.
    match flow_order.filter(|_| platform.is_some()) {
        Some(order) => Ok(ReadGroupInfo {
            flow_order: order.to_string(),
            max_class,
        }),
        None => Err(FlowReadError::thrown(
            "java.lang.NullPointerException",
            "Cannot invoke \"String.getBytes()\" because \"flowOrder\" is null".to_string(),
        )),
    }
}

/// What `new ReadGroupInfo` throws over an Ultima group without a flow order, the group in it as
/// `AbstractSAMHeaderRecord.toString` prints one: its attributes, without its identifier.
pub(crate) fn malformed_ultima(group: &htsjdk_bam::header::ReadGroup) -> FlowReadError {
    let attributes: Vec<String> = group
        .attributes
        .iter()
        .map(|(key, value)| format!("{key}={value}"))
        .collect();
    FlowReadError::thrown(
        "java.lang.RuntimeException",
        format!(
            "Malformed Ultima read group identified, aborting: SAMReadGroupRecord{{{}}}",
            attributes.join(", ")
        ),
    )
}

/// `FlowBasedReadUtils.isFlowPlatform`: flow tags, and a read group of a flow platform. The Ultima
/// group with no flow order, which GATK refuses here, is [`read_group_info`]'s refusal.
pub fn is_flow_platform(read: &BamRecord, header: &SamHeader) -> bool {
    has_flow_tags(read)
        && gatk_engine::read_group::resolve(read, header)
            .and_then(|group| group.attributes.get("PL"))
            .and_then(platform)
            .is_some()
}

/// `FlowBasedReadUtils.hasFlowTags`.
pub fn has_flow_tags(read: &BamRecord) -> bool {
    [FLOW_MATRIX_TAG, OLD_TAG_KR, OLD_TAG_TI]
        .iter()
        .any(|name| read.tags.get(Tag::new(name)).is_some())
}

/// `flowOrder` as a read or a haplotype holds it: the base each flow of its key reads.
pub fn cycled(flow_order: &str, flows: usize) -> Vec<u8> {
    let order = flow_order.as_bytes();
    let mut bases = order.repeat(flows.div_ceil(order.len().max(1)));
    bases.truncate(flows);
    bases
}

/// A flow read's key and matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct FlowRead {
    pub key: Vec<i32>,
    /// `flowOrder`: the base each flow of the key reads, the order cycled to the key's length.
    pub flow_order: Vec<u8>,
    pub max_hmer: i32,
    /// `flowMatrix[hmer][flow]`: `maxHmer + 1` rows of `key.len()` cells, one after the other.
    matrix: Vec<f64>,
    per_hmer_min_error_prob: f64,
    /// `validKey`, which a base clipping that leaves too short a read turns off.
    pub valid: bool,
}

/// What `applyClipping` leaves of a read: some of its flows, and of the first and the last of them
/// perhaps not every base.
#[derive(Debug, Clone, PartialEq)]
pub struct Clipping {
    pub flows: std::ops::Range<usize>,
    /// How many bases the first flow loses, whose cells `shiftColumnUp` moves up by as many rows.
    first_loses: i32,
    last_loses: i32,
}

impl FlowRead {
    /// `getProb`: the cell for an hmer of that length, capped at one.
    pub fn prob(&self, flow: usize, hmer: i32) -> f64 {
        debug_assert!(flow < self.key.len());
        let prob = self.matrix[hmer.min(self.max_hmer) as usize * self.key.len() + flow];
        if prob <= 1.0 {
            prob
        } else {
            1.0
        }
    }

    /// The clipping that takes nothing.
    pub fn unclipped(&self) -> Clipping {
        Clipping {
            flows: 0..self.key.len(),
            first_loses: 0,
            last_loses: 0,
        }
    }

    /// [`prob`](Self::prob) of the read `clipping` would leave, for the `flow`th of its flows.
    pub fn clipped_prob(&self, clipping: &Clipping, flow: usize, hmer: i32) -> f64 {
        let flow = clipping.flows.start + flow;
        let mut row = hmer.min(self.max_hmer);
        if flow == clipping.flows.start {
            row += clipping.first_loses;
        }
        if flow + 1 == clipping.flows.end {
            row += clipping.last_loses;
        }
        // Rows moved up leave zeros.
        if row > self.max_hmer {
            return 0.0;
        }
        self.prob(flow, row)
    }

    /// The matrix by its rows: the flows' cells for no base, for one, and so on.
    pub fn rows(&self) -> impl Iterator<Item = &[f64]> {
        self.matrix.chunks_exact(self.key.len().max(1))
    }

    /// [`rows`](Self::rows), to change them.
    fn rows_mut(&mut self) -> impl Iterator<Item = &mut [f64]> {
        self.matrix.chunks_exact_mut(self.key.len().max(1))
    }

    /// Keeps the flows `from..to` alone: their hmers, their bases and their columns.
    fn keep_flows(&mut self, from: usize, to: usize) {
        let (flows, kept) = (self.key.len(), to - from);
        let rows = self.max_hmer as usize + 1;
        for row in 0..rows {
            let start = row * flows + from;
            self.matrix.copy_within(start..start + kept, row * kept);
        }
        self.matrix.truncate(rows * kept);
        self.key = self.key[from..to].to_vec();
        self.flow_order = self.flow_order[from..to].to_vec();
    }

    /// `new FlowBasedRead(read, flowOrder, maxHmer, fbargs)`.
    pub fn new(
        read: &BamRecord,
        flow_order: &str,
        max_hmer: i32,
        args: &FlowArguments,
    ) -> Result<FlowRead, FlowReadError> {
        if read.tags.get(Tag::new(FLOW_MATRIX_TAG)).is_none() {
            return Err(FlowReadError::limitation(
                "the vestigial kr/ti flow matrix layouts are not ported".to_string(),
            ));
        }
        let mut flow_read = read_flow_matrix(read, flow_order, max_hmer, args)?;
        flow_read.implement_matrix_mods(args.flow_matrix_mods.as_deref())?;
        if !args.keep_boundary_flows {
            let unmapped = read.flags & 0x4 != 0;
            let clipped = |element: Option<&htsjdk_bam::cigar::CigarElement>| {
                element.is_some_and(|element| element.op == Op::H)
            };
            if unmapped || !clipped(read.cigar.elements.first()) {
                flow_read.spread(find_first_non_zero(&flow_read.key));
            }
            if unmapped || !clipped(read.cigar.elements.last()) {
                flow_read.spread(find_last_non_zero(&flow_read.key));
            }
        }
        Ok(flow_read)
    }

    /// The flip `applyAlignment` makes first for a reverse read whose direction was set to
    /// `SYNTHESIS`: every row of the matrix reversed, the key reversed, and the flow order
    /// reverse-complemented.
    pub fn flip_to_synthesis(&mut self) {
        self.rows_mut().for_each(<[f64]>::reverse);
        self.key.reverse();
        self.flow_order.reverse();
        for base in self.flow_order.iter_mut() {
            *base = match *base {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                b'a' => b't',
                b't' => b'a',
                b'c' => b'g',
                b'g' => b'c',
                other => other,
            };
        }
    }

    /// `applyAlignment` on a read already in reference direction and in base format, which is
    /// `applyClipping(0, 0, 0, 0, false)`: nothing is clipped, but the zero flows at either end
    /// of the key are dropped, with their columns and their bases of the flow order.
    pub fn apply_alignment(&mut self) -> Result<(), FlowReadError> {
        let length = self.key.len();
        if length == 0 {
            return Err(FlowReadError::thrown(
                "java.lang.IllegalStateException",
                "Weird read clip calculated: left/right/keyLength 0/0/0".to_string(),
            ));
        }
        let mut left = 0;
        while self.key[left] == 0 {
            left += 1;
        }
        let mut right = 0;
        while self.key[length - 1 - right] == 0 {
            right += 1;
        }
        self.keep_flows(left, length - right);
        Ok(())
    }

    /// `applyBaseClipping(clipLeftBase, clipRightBase, spread)` on a read of `read_length` bases.
    ///
    /// A clipping that would leave fewer than `minimal_read_length` bases clips nothing and marks
    /// the read invalid instead.
    pub fn apply_base_clipping(
        &mut self,
        clip_left_base: i32,
        clip_right_base: i32,
        spread: bool,
        read_length: i32,
        minimal_read_length: i32,
    ) -> Result<(), FlowReadError> {
        let clipping = self.base_clipping(
            clip_left_base,
            clip_right_base,
            read_length,
            minimal_read_length,
        )?;
        self.valid = clipping.is_some();
        if let Some(clipping) = clipping {
            self.apply_clipping(&clipping, spread);
        }
        Ok(())
    }

    /// The clipping [`apply_base_clipping`](Self::apply_base_clipping) applies, or `None` where it
    /// marks the read invalid.
    pub fn base_clipping(
        &self,
        clip_left_base: i32,
        clip_right_base: i32,
        read_length: i32,
        minimal_read_length: i32,
    ) -> Result<Option<Clipping>, FlowReadError> {
        if read_length - clip_left_base - clip_right_base < minimal_read_length {
            return Ok(None);
        }
        let key = self.key.iter().copied();
        let left = find_clipping(clip_left_base, key.clone());
        let right = find_clipping(clip_right_base, key.rev());
        self.clipping(left, right).map(Some)
    }

    /// What `applyClipping` leaves, given how many flows go off each end and how many bases of the
    /// flow that is then at the edge.
    fn clipping(
        &self,
        (mut clip_left, left_hmer_clip): (i32, i32),
        (mut clip_right, right_hmer_clip): (i32, i32),
    ) -> Result<Clipping, FlowReadError> {
        let length = self.key.len() as i32;
        if clip_left < 0 || clip_right < 0 || clip_left >= length || clip_right >= length {
            return Err(FlowReadError::thrown(
                "java.lang.IllegalStateException",
                format!(
                    "Weird read clip calculated: left/right/keyLength {clip_left}/{clip_right}/{length}"
                ),
            ));
        }
        let limit = self.max_hmer + 2;
        if left_hmer_clip < 0
            || right_hmer_clip < 0
            || left_hmer_clip >= limit
            || right_hmer_clip >= limit
        {
            return Err(FlowReadError::thrown(
                "java.lang.IllegalStateException",
                format!(
                    "Weird read clip calculated: left/right/maxHmer+2 {left_hmer_clip}/{right_hmer_clip}/{limit}"
                ),
            ));
        }
        let (left_edge, right_edge) = (clip_left, length - 1 - clip_right);
        let left_at = |at: i32| -> Result<i32, FlowReadError> {
            let hmer = usize::try_from(at).ok().and_then(|at| self.key.get(at));
            let hmer = hmer.ok_or_else(|| FlowReadError::out_of_bounds(at as i64, self.key.len()));
            Ok(hmer? - if at == left_edge { left_hmer_clip } else { 0 })
        };
        while left_at(clip_left)? == 0 {
            clip_left += 1;
        }
        let right_at = |at: i32| -> Result<i32, FlowReadError> {
            Ok(left_at(at)? - if at == right_edge { right_hmer_clip } else { 0 })
        };
        while right_at(length - 1 - clip_right)? == 0 {
            clip_right += 1;
        }
        let end = length - clip_right;
        if clip_left > end {
            return Err(FlowReadError::thrown(
                "java.lang.IllegalArgumentException",
                format!("{clip_left} > {end}"),
            ));
        }
        // `getKeyToBase` sets the first element of an array as long as the key that is left.
        if clip_left == end {
            return Err(FlowReadError::out_of_bounds(0, 0));
        }
        // An edge that has moved on is at a flow that keeps all its bases.
        let (first_kept, last_kept) = (clip_left == left_edge, end - 1 == right_edge);
        Ok(Clipping {
            flows: clip_left as usize..end as usize,
            first_loses: if first_kept { left_hmer_clip } else { 0 },
            last_loses: if last_kept { right_hmer_clip } else { 0 },
        })
    }

    /// `applyClipping`: whole flows off each end, then bases off the hmers left at the edges.
    fn apply_clipping(&mut self, clipping: &Clipping, spread: bool) {
        self.keep_flows(clipping.flows.start, clipping.flows.end);
        if let Some(last) = self.key.len().checked_sub(1) {
            self.lose_bases(0, clipping.first_loses);
            self.lose_bases(last, clipping.last_loses);
        }
        if spread {
            self.spread(find_first_non_zero(&self.key));
            self.spread(find_last_non_zero(&self.key));
        }
    }

    /// Takes `lost` bases off a flow's hmer. Its cells move up by as many rows (`shiftColumnUp`),
    /// and leave zeros.
    fn lose_bases(&mut self, flow: usize, lost: i32) {
        self.key[flow] -= lost;
        let flows = self.key.len();
        for row in 0..=self.max_hmer {
            let from = row + lost;
            self.matrix[row as usize * flows + flow] = if from <= self.max_hmer {
                self.matrix[from as usize * flows + flow]
            } else {
                0.0
            };
        }
    }

    /// `spreadFlowLengthProbsAcrossCountsAtFlow`.
    fn spread(&mut self, flow: Option<usize>) {
        let Some(flow) = flow else {
            return;
        };
        let call = self.key[flow];
        let number_to_fill = self.max_hmer - call + 1;
        let cell = |hmer: i32| hmer as usize * self.key.len() + flow;
        let mut total = 0.0;
        for i in call..=self.max_hmer {
            total += self.matrix[cell(i)];
        }
        let fill = java_max(total / number_to_fill as f64, self.per_hmer_min_error_prob);
        for i in call..=self.max_hmer {
            self.matrix[cell(i)] = fill;
        }
    }

    /// `implementMatrixMods` over `getFlowMatrixModsInstructions`.
    fn implement_matrix_mods(&mut self, mods: Option<&str>) -> Result<(), FlowReadError> {
        let Some(mods) = mods else {
            return Ok(());
        };
        let rows = self.max_hmer as usize + 1;
        let mut instructions = vec![0i32; rows];
        let tokens: Vec<&str> = mods.split(',').collect();
        let parse = |text: &str| {
            text.parse::<i32>().map_err(|_| {
                FlowReadError::thrown(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{text}\""),
                )
            })
        };
        let mut i = 0;
        while i + 1 < tokens.len() {
            let hmer = parse(tokens[i])?;
            if hmer < 0 {
                return Err(FlowReadError::thrown(
                    "java.lang.IllegalArgumentException",
                    format!("the index cannot be negative: {hmer}"),
                ));
            }
            if hmer as usize >= rows {
                return Err(FlowReadError::thrown(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "the index points past the last element of the collection or array: {hmer} > {}",
                        rows - 1
                    ),
                ));
            }
            instructions[hmer as usize] = parse(tokens[i + 1])?;
            i += 2;
        }
        for (hmer, hmer2) in instructions.iter().copied().enumerate() {
            if hmer2 == 0 {
                continue;
            }
            if hmer2 < 0 || hmer2 as usize >= rows {
                return Err(FlowReadError::out_of_bounds(hmer2 as i64, rows));
            }
            let hmer2 = hmer2 as usize;
            let flows = self.key.len();
            for pos in 0..flows {
                let (from, to) = (hmer * flows + pos, hmer2 * flows + pos);
                if self.matrix[from] > self.matrix[to] {
                    self.matrix[to] = self.matrix[from];
                }
                if hmer > hmer2 {
                    self.matrix[from] = 0.0;
                }
            }
        }
        Ok(())
    }
}

/// `FlowBasedReadUtils.findLeftClipping` over a key's hmers, or `findRightClipping` over them from
/// the last: the flow the clip stops in, and how many of that flow's bases it takes.
pub fn find_clipping(base_clipping: i32, key: impl Iterator<Item = i32>) -> (i32, i32) {
    if base_clipping == 0 {
        return (0, 0);
    }
    // `FlowBasedKeyCodec.getKeyToBase`: the index of the last base before the flow.
    let mut base = -1;
    for (flow, hmer) in key.enumerate() {
        if base + hmer >= base_clipping {
            return (flow as i32, base_clipping - base - 1);
        }
        base += hmer;
    }
    (0, base_clipping)
}

fn find_first_non_zero(key: &[i32]) -> Option<usize> {
    key.iter().position(|value| *value != 0)
}

fn find_last_non_zero(key: &[i32]) -> Option<usize> {
    key.iter().rposition(|value| *value != 0)
}

/// `Math.pow(10, -q / 10)`, at run time.
fn phred_to_prob(q: f64) -> f64 {
    gatk_engine::math_utils::java_math_pow(std::hint::black_box(10.0f64), -q / 10.0)
}

/// [`phred_to_prob`] of each quality, which is a signed byte.
static QUALITY_PROBS: std::sync::LazyLock<[f64; 256]> = std::sync::LazyLock::new(|| {
    std::array::from_fn(|quality| phred_to_prob(f64::from(quality as u8 as i8)))
});

/// `readFlowMatrix`, the production path, then `applyFilteringFlowMatrix`.
fn read_flow_matrix(
    read: &BamRecord,
    flow_order: &str,
    max_hmer: i32,
    args: &FlowArguments,
) -> Result<FlowRead, FlowReadError> {
    // The key, and the flow of each base.
    let mut base_flows = Vec::with_capacity(read.read_bases.len());
    let each = |flow| base_flows.push(flow);
    let key = base_array_to_key_and_flows(&read.read_bases, flow_order, each).ok_or_else(|| {
        if flow_order.is_empty() {
            return FlowReadError::thrown("java.lang.ArithmeticException", "/ by zero".to_string());
        }
        FlowReadError::thrown(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!(
                "baseArrayToKey periodGuard tripped, on {}, flowOrder: {flow_order} This probably indicates the presence of a base (value) in the sequence that is not included in the provided flow order",
                String::from_utf8_lossy(&read.read_bases)
            ),
        )
    })?;

    let quals: &[u8] = &read.base_qualities;
    let mut per_hmer_min_error_prob = args.filling_value;
    let mut total_min_error_prob = per_hmer_min_error_prob;
    if per_hmer_min_error_prob == 0.0 {
        total_min_error_prob = estimate_min_error_prob(quals);
        per_hmer_min_error_prob = total_min_error_prob / max_hmer as f64;
    }

    let flows = key.len();
    let rows = max_hmer as usize + 1;
    let mut matrix = vec![per_hmer_min_error_prob; rows * flows];

    let tp: &[i8] = match read.tags.get(Tag::new(FLOW_MATRIX_TAG)) {
        Some(TagValue::ByteArray {
            values,
            unsigned: false,
        }) => values,
        _ => {
            return Err(FlowReadError::limitation(
                "a tp tag that is not a signed byte array".to_string(),
            ))
        }
    };
    let t0: Option<Vec<i32>> = match read.tags.get(Tag::new(FLOW_MATRIX_T0_TAG)) {
        None => None,
        Some(TagValue::Str(text)) => {
            let mut scores = Vec::with_capacity(text.len());
            for ch in text.chars() {
                if !(33..=126).contains(&(ch as u32)) {
                    return Err(FlowReadError::thrown(
                        "java.lang.IllegalArgumentException",
                        format!("Invalid fastq character: {ch}"),
                    ));
                }
                scores.push(ch as i32 - 33);
            }
            Some(scores)
        }
        Some(_) => {
            return Err(FlowReadError::limitation(
                "a t0 tag that is not a string".to_string(),
            ))
        }
    };

    let mut special_zero = false;
    if let Some(t0) = &t0 {
        if args.use_t0_tag {
            special_zero = true;
            if t0.len() != tp.len() {
                return Err(FlowReadError::thrown(
                    "org.broadinstitute.hellbender.exceptions.GATKException",
                    format!("Illegal read len(t0)!=len(qual): {}", read.read_name),
                ));
            }
        }
    }

    let quality_probs = &*QUALITY_PROBS;
    let mut t0_probs = Vec::new();
    if special_zero {
        let t0 = t0.as_ref().expect("checked above");
        for i in 0..quals.len() {
            let value = *t0
                .get(i)
                .ok_or_else(|| FlowReadError::out_of_bounds(i as i64, t0.len()))?;
            // SAMUtils.fastqToPhred narrows to a byte.
            t0_probs.push(quality_probs[usize::from(value as u8)]);
        }
    }

    // `parseSingleHmer`, base after base: an offset of zero leaves its cell as it is, by a choice
    // between two values and not by a branch, which half the time would be guessed wrong.
    for (at, flow) in base_flows.iter().enumerate() {
        let offset = *tp
            .get(at)
            .ok_or_else(|| FlowReadError::out_of_bounds(at as i64, tp.len()))?;
        let Some(quality) = quals.get(at) else {
            if offset == 0 {
                continue;
            }
            return Err(FlowReadError::out_of_bounds(at as i64, quals.len()));
        };
        let prob = quality_probs[usize::from(*quality)];
        let loc = (key[*flow] + i32::from(offset)).min(max_hmer).max(0) as usize;
        let cell = &mut matrix[loc * flows + flow];
        let named = if *cell == per_hmer_min_error_prob {
            prob
        } else {
            *cell + prob
        };
        *cell = if offset == 0 { *cell } else { named };
    }
    if special_zero {
        // `parseZeroQuals`, for each flow that read no base.
        let mut qual_ofs = 0usize;
        for (i, run) in key.iter().enumerate() {
            if *run == 0 && qual_ofs != 0 && qual_ofs != t0_probs.len() {
                let mut prob0 = t0_probs[qual_ofs - 1].min(t0_probs[qual_ofs]);
                if prob0 <= total_min_error_prob * 3.0 {
                    prob0 = 0.0;
                }
                matrix[flows + i] = java_max(matrix[flows + i], prob0);
            }
            qual_ofs += *run as usize;
        }
    }
    // Each flow's sum over the hmers, added up in their order, a row of the matrix at a time.
    let mut total_error_probs = vec![0.0; flows];
    for row in matrix.chunks_exact(flows.max(1)).take(max_hmer as usize) {
        for (total, prob) in total_error_probs.iter_mut().zip(row) {
            *total += prob;
        }
    }
    for (i, total) in total_error_probs.iter().enumerate() {
        matrix[key[i].min(max_hmer) as usize * flows + i] =
            java_max(MINIMAL_CALL_PROB, 1.0 - total);
    }

    let mut flow_read = FlowRead {
        flow_order: cycled(flow_order, flows),
        key,
        max_hmer,
        matrix,
        per_hmer_min_error_prob,
        valid: true,
    };
    flow_read.apply_filtering(args)?;
    Ok(flow_read)
}

/// `estimateMinErrorProb`: the read's best quality as a probability, 40 when it has none.
fn estimate_min_error_prob(quals: &[u8]) -> f64 {
    let mut max_qual = 0.0f64;
    for qual in quals {
        let qual = f64::from(*qual as i8);
        if qual > max_qual {
            max_qual = qual;
        }
    }
    if max_qual == 0.0 {
        max_qual = 40.0;
    }
    phred_to_prob(max_qual)
}

impl FlowRead {
    /// `applyFilteringFlowMatrix`, in the reference's order.
    fn apply_filtering(&mut self, args: &FlowArguments) -> Result<(), FlowReadError> {
        let min = self.per_hmer_min_error_prob;
        let rows = self.max_hmer as usize + 1;
        let flows = self.key.len();
        let at = |hmer: usize, flow: usize| hmer * flows + flow;
        let (key, matrix) = (&self.key, &mut self.matrix);
        if args.disallow_larger_probs {
            for cell in matrix.iter_mut() {
                if *cell > 1.0 {
                    *cell = 1.0;
                }
            }
        }
        if args.remove_longer_than_one_indels {
            for i in 0..flows {
                for j in 0..rows {
                    if (j as i32 - key[i]).abs() > 1 {
                        matrix[at(j, i)] = min;
                    }
                }
            }
        }
        if args.remove_one_to_zero_probs {
            for i in 0..flows {
                if key[i] == 0 {
                    for j in 1..rows {
                        matrix[at(j, i)] = min;
                    }
                }
            }
        }
        if args.lump_probs {
            for i in 0..self.max_hmer as usize {
                for j in 0..flows {
                    let fkey = key[j];
                    if matrix[at(i, j)] <= min {
                        continue;
                    }
                    let target = if (i as i32 - fkey) < -1 {
                        fkey - 1
                    } else if (i as i32 - fkey) > 1 {
                        fkey + 1
                    } else {
                        continue;
                    };
                    if target as usize >= rows {
                        return Err(FlowReadError::out_of_bounds(target as i64, rows));
                    }
                    let value = matrix[at(i, j)];
                    matrix[at(target as usize, j)] += value;
                    matrix[at(i, j)] = min;
                }
            }
        }
        // `clipProbs`, of every cell but the calls': all the cells are gone through alike, and the
        // calls put back.
        let threshold = min * 3.0;
        let called = |(flow, hmer): (usize, &i32)| at((*hmer).min(self.max_hmer) as usize, flow);
        let calls: Vec<f64> = key
            .iter()
            .enumerate()
            .map(|call| matrix[called(call)])
            .collect();
        for cell in &mut matrix[..at(self.max_hmer as usize, 0)] {
            *cell = if *cell <= threshold { min } else { *cell };
        }
        for (call, prob) in key.iter().enumerate().zip(calls) {
            matrix[called(call)] = prob;
        }
        if args.symmetric_indels {
            for i in 0..flows {
                let idx = key[i];
                if idx > 1 && idx < self.max_hmer {
                    let idx = idx as usize;
                    let prob = (matrix[at(idx - 1, i)] + matrix[at(idx + 1, i)]) / 2.0;
                    matrix[at(idx - 1, i)] = prob;
                    matrix[at(idx + 1, i)] = prob;
                }
            }
        }
        if args.only_ins_or_del {
            for i in 0..flows {
                let idx = key[i];
                if idx > 1 && idx < self.max_hmer {
                    let idx = idx as usize;
                    if matrix[at(idx - 1, i)] > min && matrix[at(idx + 1, i)] > min {
                        let fix = if matrix[at(idx - 1, i)] > matrix[at(idx + 1, i)] {
                            idx + 1
                        } else {
                            idx - 1
                        };
                        matrix[at(fix, i)] = min;
                    }
                }
            }
        }
        if args.retain_max_n_probs {
            let hmers = self.max_hmer as usize;
            for i in 0..flows {
                let column: Vec<f64> = (0..hmers).map(|j| matrix[at(j, i)]).collect();
                let k = ((key[i] + 1) / 2) as usize;
                let kth = find_kth_largest(&column, k + 1);
                for j in 0..hmers {
                    if matrix[at(j, i)] < kth {
                        matrix[at(j, i)] = min;
                    }
                }
            }
        }
        Ok(())
    }
}

/// `findKthLargest`: a min-heap of `k` that keeps the largest seen, whose head is then the k-th
/// largest, or the smallest of all when there are fewer than `k`.
fn find_kth_largest(nums: &[f64], k: usize) -> f64 {
    let mut sorted: Vec<f64> = nums.to_vec();
    sorted.sort_by(|a, b| b.total_cmp(a));
    let at = k.min(sorted.len()).saturating_sub(1);
    sorted[at]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A clipping that leaves no flow is refused by `getKeyToBase`, before `shiftColumnUp` looks for
    /// a last column, whichever end it is that keeps its edge.
    #[test]
    fn a_clipping_that_leaves_no_flow_is_refused_at_the_first() {
        let read = |key: &[i32]| FlowRead {
            key: key.to_vec(),
            flow_order: cycled("TGCA", key.len()),
            max_hmer: 12,
            matrix: vec![0.0; 13 * key.len()],
            per_hmer_min_error_prob: 0.0,
            valid: true,
        };
        let refused = Err(FlowReadError::out_of_bounds(0, 0));
        // The second flow loses two bases to the left clip, and its other three to the right one.
        assert_eq!(read(&[4, 5]).clipping((1, 2), (0, 3)), refused);
        // The second flow loses both its bases to the left clip, and one more to the right one.
        assert_eq!(read(&[4, 2, 3]).clipping((1, 2), (1, 1)), refused);
        let left = read(&[4, 5]).clipping((1, 2), (0, 2)).unwrap();
        assert_eq!(left.flows, 1..2);
    }
}
