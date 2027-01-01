//! `FlowAnnotatorBase` and its eight members, ported from
//! `org.broadinstitute.hellbender.tools.walkers.annotator.flow` (GATK 4.7.0.0; every file in that
//! package is unchanged since 4.6.2.0), with `FlowBasedKeyCodec.baseArrayToKey`.
//!
//! `VARIANT_TYPE`, `INDEL_CLASSIFY`, `INDEL_LENGTH`, `HMER_INDEL_LENGTH`, `HMER_INDEL_NUC`,
//! `LEFT_MOTIF`/`RIGHT_MOTIF`, `GC_CONTENT` and `CYCLESKIP_STATUS`: the annotations for flow-based
//! sequencing, which describe a variant in **flow space** rather than in base space.
//!
//! # A flow key is a run-length encoding against a repeating flow order
//!
//! ```java
//! final byte flowBase = flowOrderBytes[flowNumber%period];
//! if ((bases[loc]!=flowBase) && ( bases[loc]!= BaseUtils.Base.N.base)) {
//!     result.add(0);
//!     if ( ++periodGuard > period )
//! ```
//!
//! The order cycles (`TGCA` by default), and each flow emits the number of bases it read, zero
//! included. `N` matches **every** flow base, so an ambiguous base is absorbed into whatever run it
//! sits in rather than breaking it.
//!
//! And the guard: more consecutive zeroes than the period means a base the flow order does not
//! contain, which throws rather than looping. That is the only way this function fails.
//!
//! # An hmer indel is one whose flow keys differ in exactly one position
//!
//! The reference and the alternate are each padded with one base before and a homopolymer run
//! plus five bases after, converted to flow keys, and compared. Different lengths, or more than
//! one differing flow, means it is not an hmer indel. The length reported is the **larger** of the
//! two flows, and the nucleotide is the flow order's base at that index.
//!
//! # `VARIANT_TYPE` asks three questions in order
//!
//! `snp` if every alternate is the same length as the reference; otherwise `h-indel` if **every**
//! alternate has a non-zero hmer length; otherwise `non-h-indel`. A site with one hmer indel and
//! one that is not is `non-h-indel`, and a spanning deletion or `<NON_REF>` is skipped in both
//! loops rather than deciding either.
//!
//! # The motifs are five bases, and the left one shifts for an indel
//!
//! ```java
//! if ( a.length() != refLength ) {
//!     motif = motif.substring(1) + vc.getReference().getBaseString().substring(0, 1);
//! }
//! ```
//!
//! For an indel the left motif drops its first base and appends the reference's first, so the two
//! motifs of a mixed site are taken from different windows. A motif that would run off the contig
//! is not truncated: the annotation is **dropped entirely**, and the reference logs it once.
//!
//! # What a window that ends too soon does
//!
//! The window is the caller's: a whole assembly region for HaplotypeCaller, ten bases on either side
//! of the site for GenotypeGVCFs, less where the contig ends. What a step does where the window has
//! no base for it depends on the step:
//!
//! - the base before the variant is asked for without a guard, so a variant at the first base of its
//!   contig stops the run with an `IllegalArgumentException`;
//! - without a base after the variant `isHmerIndel` returns before it puts its two attributes and
//!   before it sets the local context's lists. An eleven-base deletion walked by locus is that:
//!   neither `X_HIL` nor `X_HIN` is written, and `VARIANT_TYPE` takes the missing list for "not an
//!   hmer". The steps that follow meet a null list, and dereference it unless they decline first;
//! - a motif is left out.
//!
//! # A symbolic allele has no bases
//!
//! `Allele.length()` is zero and `Allele.getBases()` empty for `<DEL>`, so it goes through the hmer
//! test as the deletion of the whole reference allele. Only `*` and `<NON_REF>` are skipped.
//!
//! # Reading this file without reading Rust
//!
//! - `&[u8]` is a borrowed, read-only view of a `byte[]`; `&str` is the same for a `String`.
//!   `.as_bytes()` views a string's bytes without copying, as `getBytes()` would with a copy.
//! - `Option<T>` is "a `T` or nothing". Here it stands for three Java things: a `null` list entry
//!   (`Option<String>` inside a `Vec`), an attribute the reference never puts (an `Option<Vec<..>>`
//!   field that is `None`), and an exception (`base_array_to_key`'s `None`).
//! - `Result<T, Refusal>` is "a `T` or the exception thrown instead", and `?` after one hands the
//!   exception on to the caller, as an uncaught one goes up the Java stack.
//! - `let Some(x) = expr else { continue; };` unwraps an `Option` or takes the exit in the block.
//! - `usize` is an unsigned index type, so a position that may be negative is kept in an `i64` and
//!   tested before `as usize` converts it, because a negative value would wrap to a huge index.
//! - `Window<'a>` holds a borrowed slice; `'a` names how long the borrow lasts and has no Java
//!   counterpart: the window cannot outlive the bases it points into.

use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::VariantContext;

/// `FlowBasedRead.DEFAULT_FLOW_ORDER`.
pub const DEFAULT_FLOW_ORDER: &str = "TGCA";

/// The constants `FlowAnnotatorBase` names, with the reference's names and values. They are the
/// text written into the VCF.
pub const C_INSERT: &str = "ins";
pub const C_DELETE: &str = "del";
pub const C_NA: &str = "NA";
pub const C_CSS_CS: &str = "cycle-skip";
pub const C_CSS_PCS: &str = "possible-cycle-skip";
pub const C_CSS_NS: &str = "non-skip";
pub const C_SNP: &str = "snp";
pub const C_NON_H_MER: &str = "non-h-indel";
pub const C_H_MER: &str = "h-indel";

/// `FlowAnnotatorBase.MOTIF_SIZE`: the length of each motif, and the bases after an hmer.
const MOTIF_SIZE: usize = 5;
/// `FlowAnnotatorBase.GC_CONTENT_SIZE`: the window `GC_CONTENT` is measured over.
const GC_CONTENT_SIZE: usize = 10;

/// `FlowBasedKeyCodec.baseArrayToKey`.
///
/// **What**: the bases as a flow key, one count per flow of the cycling `flow_order`.
///
/// **How**: walk the bases once. At each flow, a base that is neither the flow's base nor `N`
/// emits a zero and moves to the next flow; otherwise the whole run of matching bases (and `N`s)
/// is consumed and its length emitted.
///
/// `None` is the reference's `GATKException`: the period guard tripped, which means a base the
/// flow order does not contain. The reference never returns `null`. The golden's `key X TGCA` row
/// (`flow.txt.gz`) is that error.
pub fn base_array_to_key(bases: &[u8], flow_order: &str) -> Option<Vec<i32>> {
    base_array_to_key_and_flows(bases, flow_order, |_| ())
}

/// [`base_array_to_key`], with the flow of each base given to `each`, in the bases' order.
///
/// **What**: the same key, and beside it what the `tp` and quality of a base belong to. `each` is a
/// callback, a `java.util.function.IntConsumer`: the compiler copies its body into the loop, so a
/// caller that has no use for the flows passes one that does nothing and pays nothing.
///
/// **How**: where every base is once in the flow order, as in Ultima's `TGCA`, the walk is over the
/// bases and not over the flows. A base's flow is as far from the flow of the base before as their
/// places in the order are apart, going round it: no way at all within a run, or for an `N`. Under
/// `TGCA`, a `G` (place 1) after a `C` (place 2) is 4 + 1 - 2 = 3 flows on: past `A` and `T`. Each
/// base adds one to its flow, and the flows stepped over keep the zero they started with.
///
/// **Why**: whether the next flow reads the next base is close to a coin toss, and the processor's
/// wrong guesses make the walk over the flows twice as long as this one, which has nothing to
/// guess. The flow tools make a key or more for every read.
///
/// Any other order, such as one of the longer ones that read a base twice, takes the reference's
/// walk.
pub fn base_array_to_key_and_flows(
    bases: &[u8],
    flow_order: &str,
    mut each: impl FnMut(usize),
) -> Option<Vec<i32>> {
    const NOWHERE: u8 = u8::MAX;
    let order = flow_order.as_bytes();
    let period = order.len();
    // `flowNumber % period` of no flows at all, which the reference does not get past.
    if period == 0 && !bases.is_empty() {
        return None;
    }
    // The place in the order of each of the 256 bytes a base could be, looked up by the byte.
    let mut places = [NOWHERE; 256];
    // Whether that says it all: no byte has two places, and an `N`, which goes anywhere, has none.
    let mut once = period < usize::from(NOWHERE) && !order.contains(&b'N');
    for (place, base) in order.iter().enumerate() {
        once &= places[usize::from(*base)] == NOWHERE;
        places[usize::from(*base)] = place as u8;
    }
    if !once {
        return walk_flows(bases, order, each);
    }
    // Zeros for as many flows as there can be, a base being less than a period past the one before
    // it. The key is cut to its length at the end.
    let mut key = vec![0i32; period * bases.len()];
    // The flow of the base before and its place in the order: the first flow, before the first base.
    let (mut flow, mut here) = (0usize, 0usize);
    for base in bases {
        let place = match *base {
            b'N' => here,
            base => usize::from(places[usize::from(base)]),
        };
        // A base that no flow reads: the reference goes round the order once and gives up.
        if place == usize::from(NOWHERE) {
            return None;
        }
        let round = if place < here { period } else { 0 };
        flow += round + place - here;
        here = place;
        key[flow] += 1;
        each(flow);
    }
    key.truncate(if bases.is_empty() { 0 } else { flow + 1 });
    Some(key)
}

/// The reference's own walk, a flow at a time.
fn walk_flows(bases: &[u8], flow: &[u8], mut each: impl FnMut(usize)) -> Option<Vec<i32>> {
    let period = flow.len();
    let mut result: Vec<i32> = Vec::new();
    let mut loc = 0usize;
    let mut flow_number = 0usize;
    let mut period_guard = 0usize;
    while loc < bases.len() {
        let flow_base = flow[flow_number % period];
        // `N` matches every flow base, so it is absorbed rather than breaking a run.
        if bases[loc] != flow_base && bases[loc] != b'N' {
            result.push(0);
            // `++periodGuard > period`: increment first, then compare, so a full period of zeroes
            // is allowed and one more is not.
            period_guard += 1;
            if period_guard > period {
                return None;
            }
        } else {
            let mut count = 0;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') {
                loc += 1;
                count += 1;
                each(flow_number);
            }
            result.push(count);
            period_guard = 0;
        }
        flow_number += 1;
    }
    Some(result)
}

/// `isSpecial`: the spanning deletion and `<NON_REF>`, which every loop here skips.
///
/// ```java
/// return a.equals(Allele.SPAN_DEL) || a.equals(Allele.NON_REF_ALLELE);
/// ```
///
/// Compared by text here. `Allele.equals` also compares the reference flag, but neither constant
/// is a reference allele and neither text can be one.
fn is_special(allele: &Allele) -> bool {
    let bases = allele.display_string();
    bases == "*" || bases == "<NON_REF>"
}

/// `Allele.getBaseString()`, which is **empty** for a symbolic allele and not its text.
///
/// So `<NON_REF>` is shorter than any reference and classifies as a deletion, even though it is
/// skipped everywhere the classification is then read. The golden's `non-ref` row is that.
fn allele_bases(allele: &Allele) -> String {
    if allele.is_symbolic() {
        String::new()
    } else {
        allele.display_string()
    }
}

/// `Allele.length()`: the number of those bases.
fn allele_length(allele: &Allele) -> usize {
    allele_bases(allele).len()
}

/// What the annotations throw rather than answer. None of it is caught: the run ends.
///
/// Each variant holds what its message is made of, so that a user who searches for the text of the
/// reference's exception finds the same one here. An `enum` with fields is a small closed family of
/// classes: `match` has to name each of them, and the compiler refuses a forgotten one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// `Utils.validIndex` in `getReferenceNucleotide`: the index, and how many bases the window has.
    OutsideWindow { index: i64, length: usize },
    /// `baseArrayToKey`'s period guard, over these bases and this flow order.
    PeriodGuard { bases: String, flow_order: String },
    /// A list of the local context that no step has set, by its name, and the method called on it.
    NullList {
        list: &'static str,
        call: &'static str,
    },
}

impl Refusal {
    /// The exception's class, which decides the exit code: none of the three is a `UserException`.
    pub fn java_class(&self) -> &'static str {
        match self {
            Refusal::OutsideWindow { .. } => "java.lang.IllegalArgumentException",
            Refusal::PeriodGuard { .. } => "org.broadinstitute.hellbender.exceptions.GATKException",
            Refusal::NullList { .. } => "java.lang.NullPointerException",
        }
    }

    /// The text of the reference's exception; a null list's is the one Java 17 makes up.
    pub fn message(&self) -> String {
        match self {
            Refusal::OutsideWindow { index, .. } if *index < 0 => {
                format!("the index cannot be negative: {index}")
            }
            Refusal::OutsideWindow { index, length } => format!(
                "the index points past the last element of the collection or array: {index} > {}",
                *length as i64 - 1
            ),
            Refusal::PeriodGuard { bases, flow_order } => format!(
                "baseArrayToKey periodGuard tripped, on {bases}, flowOrder: {flow_order} This \
                 probably indicates the presence of a base (value) in the sequence that is not \
                 included in the provided flow order"
            ),
            Refusal::NullList { list, call } => format!(
                "Cannot invoke \"java.util.List.{call}\" because \"localContext.{list}\" is null"
            ),
        }
    }
}

/// [`base_array_to_key`], with the exception where it is `None`.
fn flow_key(bases: &[u8], flow_order: &str) -> Result<Vec<i32>, Refusal> {
    base_array_to_key(bases, flow_order).ok_or_else(|| Refusal::PeriodGuard {
        bases: String::from_utf8_lossy(bases).into_owned(),
        flow_order: flow_order.to_string(),
    })
}

/// The reference window a flow annotation reads from: `ref.getBases()` and
/// `ref.getWindow().getStart()`, the 1-based position of `bases[0]`.
pub struct Window<'a> {
    pub start: i64,
    pub bases: &'a [u8],
}

impl Window<'_> {
    /// `getReferenceNucleotide`, which does **not** catch: an index outside the window is a
    /// programming error to the reference.
    ///
    /// ```java
    /// Utils.validIndex(index, bases.length);
    /// ```
    ///
    /// The Java comment on that line begins `do not catch`. `Utils.validIndex` throws
    /// `IllegalArgumentException`, which the reference lets escape.
    fn nucleotide(&self, position: i64) -> Result<u8, Refusal> {
        let (index, length) = (position - self.start, self.bases.len());
        // `try_from` refuses a negative index and `get` one past the end, where indexing would stop
        // the program; `and_then` is `Optional.flatMap`.
        let base = usize::try_from(index)
            .ok()
            .and_then(|at| self.bases.get(at));
        base.copied()
            .ok_or(Refusal::OutsideWindow { index, length })
    }

    /// `getReferenceHmerPlus`: the homopolymer run starting at `position`, plus `additional` more
    /// bases, truncated at the window's end rather than refused.
    ///
    /// Empty only when `position` itself is outside the window, which is the reference's caught
    /// `validIndex`: `return new byte[0];`.
    fn hmer_plus(&self, position: i64, additional: usize) -> Vec<u8> {
        let mut index = position - self.start;
        if index < 0 || index as usize >= self.bases.len() {
            return Vec::new();
        }
        let mut out = Vec::new();
        let base0 = self.bases[index as usize];
        out.push(base0);
        index += 1;
        while (index as usize) < self.bases.len() && self.bases[index as usize] == base0 {
            out.push(self.bases[index as usize]);
            index += 1;
        }
        for _ in 0..additional {
            if index as usize >= self.bases.len() {
                break;
            }
            out.push(self.bases[index as usize]);
            index += 1;
        }
        out
    }

    /// `getRefMotif`, which answers the empty string rather than truncating: both `startIndex`
    /// and `endIndex-1` go through `Utils.validIndex`, and either failure is caught as `""`.
    fn motif(&self, start: i64, length: usize) -> String {
        let start_index = start - self.start;
        if start_index < 0 {
            return String::new();
        }
        let end_index = start_index as usize + length;
        if start_index as usize >= self.bases.len() || end_index > self.bases.len() {
            return String::new();
        }
        String::from_utf8_lossy(&self.bases[start_index as usize..end_index]).into_owned()
    }
}

/// What `isHmerIndel` sets in the local context, one entry per alternate in each list.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct HmerIndels {
    /// `FLOW_HMER_INDEL_LENGTH`: 0 for an alternate that is not an hmer indel.
    pub length: Vec<i32>,
    /// `FLOW_HMER_INDEL_NUC`.
    pub nuc: Vec<Option<String>>,
    /// The right motif of an hmer indel whose alleles differ in length; [`right_motif`] fills in the
    /// others.
    right_motif: Vec<Option<String>>,
}

/// Everything the eight annotations compute, in one pass, exactly as the base class does.
///
/// The reference computes these per annotation, each member calling the base class steps it
/// needs into a fresh `LocalContext`. The steps are deterministic and read only the variant, the
/// window and the flow order, so computing all of them once gives each member the values it would
/// compute itself; the caller picks the fields a member writes. A step that throws does so for the
/// members that run it alone, which is why each field holds its own refusal: `IndelClassify` answers
/// where `HmerIndelLength` stops the run.
#[derive(Debug, Clone, PartialEq)]
pub struct FlowAnnotations {
    /// `FLOW_INDEL_CLASSIFY`: `ins`, `del` or `NA`, one per alternate.
    pub indel: Vec<String>,
    /// `FLOW_INDEL_LENGTH`, `None` where the reference puts a null.
    pub indel_length: Vec<Option<i32>>,
    /// The two hmer attributes, `None` where neither is put.
    pub hmer: Result<Option<HmerIndels>, Refusal>,
    /// `FLOW_LEFT_MOTIF`, absent when the window could not supply five bases.
    pub left_motif: Option<Vec<String>>,
    /// `FLOW_RIGHT_MOTIF`.
    pub right_motif: Result<Option<Vec<Option<String>>>, Refusal>,
    /// `FLOW_GC_CONTENT`, a **float** rather than a double.
    pub gc_content: Option<f32>,
    /// `FLOW_CYCLESKIP_STATUS`.
    pub cycle_skip: Result<Vec<String>, Refusal>,
    /// `FLOW_VARIANT_TYPE`.
    pub variant_type: Result<String, Refusal>,
}

/// `indelClassify`: `ins`, `del` or `NA` per alternate, and the length difference.
///
/// ```java
/// indelClassify.add(refLength == a.length() ? C_NA
///         : (refLength < a.length() ? C_INSERT : C_DELETE));
/// ```
///
/// (One line in `FlowAnnotatorBase.java`, wrapped here.)
///
/// Lengths are `Allele.length()` ([`allele_length`]), so `<NON_REF>` is a `del`. The length list
/// holds a null for a special allele and for a same-length one.
fn indel_classify(vc: &VariantContext) -> (Vec<String>, Vec<Option<i32>>) {
    let ref_length = vc
        .alleles
        .iter()
        .find(|a| a.is_reference())
        .map(allele_length)
        .unwrap_or(0);
    let mut classify = Vec::new();
    let mut length = Vec::new();
    for allele in vc.alleles.iter().filter(|a| !a.is_reference()) {
        let allele_length = allele_length(allele);
        classify.push(
            if ref_length == allele_length {
                C_NA
            } else if ref_length < allele_length {
                C_INSERT
            } else {
                C_DELETE
            }
            .to_string(),
        );
        if !is_special(allele) && allele_length != ref_length {
            // `Math.abs(refLength - a.length())`, in `int` arithmetic.
            length.push(Some((ref_length as i32 - allele_length as i32).abs()));
        } else {
            // A null in the list, which the encoder writes as a missing value rather than as 0.
            length.push(None);
        }
    }
    (classify, length)
}

/// `isHmerIndel`, which also produces the right motif for an indel.
///
/// **What**: per alternate, the hmer length (0 if not an hmer indel), its nucleotide (`None` if
/// not), and the right motif for an hmer indel whose alleles differ in length (`None` otherwise,
/// filled in later by [`right_motif`]).
///
/// **How**: pad both alleles with the base before the variant and the hmer plus five bases after
/// its end, convert both to flow keys, and accept only keys of equal length that differ in exactly
/// one flow, where that flow is not zero on both sides.
///
/// The answer holds the reference's three `LinkedList`s, which it fills by appending a default and
/// then replacing the last element. `None` is its early `return;`, before any of them is set.
fn is_hmer_indel(
    vc: &VariantContext,
    window: &Window,
    flow_order: &str,
) -> Result<Option<HmerIndels>, Refusal> {
    let mut found = HmerIndels::default();
    let Some(reference) = vc.alleles.iter().find(|a| a.is_reference()) else {
        return Ok(Some(found));
    };

    for allele in vc.alleles.iter().filter(|a| !a.is_reference()) {
        found.length.push(0);
        found.nuc.push(None);
        found.right_motif.push(None);
        if is_special(allele) {
            continue;
        }

        let before = window.nucleotide(vc.start - 1)?;
        let after = window.hmer_plus(vc.stop + 1, MOTIF_SIZE);
        if after.is_empty() {
            // "probably because the variant is very close to the end of the chromosome": what the
            // alleles before this one were given is lost with it.
            return Ok(None);
        }

        // `buildHaplotype(before, bases, after)` as a closure: `|bases: &[u8]| { .. }` is a Java
        // lambda that also reads `before` and `after` from the enclosing scope.
        let build = |bases: &[u8]| {
            let mut hap = Vec::with_capacity(1 + bases.len() + after.len());
            hap.push(before);
            hap.extend_from_slice(bases);
            hap.extend_from_slice(&after);
            hap
        };
        let ref_hap = build(allele_bases(reference).as_bytes());
        let alt_hap = build(allele_bases(allele).as_bytes());

        // The `refKey == null` test that follows in the reference can never fire.
        let ref_key = flow_key(&ref_hap, flow_order)?;
        let alt_key = flow_key(&alt_hap, flow_order)?;
        if ref_key.len() != alt_key.len() {
            continue;
        }

        // `diffIndex` stays a signed `int` with -1 for "none yet", as in the reference, rather than
        // an `Option`, so the loop reads like the Java. `refBasesCountUpInclHmer` sums the
        // reference key up to and including the differing flow: the offset of the right motif.
        let mut diff_index: i32 = -1;
        let mut ref_bases_up_incl_hmer = 0i32;
        for n in 0..ref_key.len() {
            if diff_index < 0 {
                ref_bases_up_incl_hmer += ref_key[n];
            }
            if ref_key[n] != alt_key[n] {
                if diff_index >= 0 {
                    // A second differing flow: not an hmer indel at all.
                    diff_index = -1;
                    break;
                }
                diff_index = n as i32;
            }
        }
        if diff_index < 0 {
            continue;
        }
        let index = diff_index as usize;
        // `Math.max(refKey[diffIndex], altKey[diffIndex]) == 0`; `.max` on two integers is the
        // same function.
        if ref_key[index].max(alt_key[index]) == 0 {
            continue;
        }

        let length = ref_key[index].max(alt_key[index]);
        let nuc = flow_order.as_bytes()[index % flow_order.len()];
        // "replace last element of list": the slot this allele appended above.
        let last = found.length.len() - 1;
        found.length[last] = length;
        found.nuc[last] = Some((nuc as char).to_string());

        if allele_length(allele) != allele_length(reference) {
            let from = ref_bases_up_incl_hmer as usize;
            let to = (from + MOTIF_SIZE).min(ref_hap.len());
            found.right_motif[last] =
                Some(String::from_utf8_lossy(&ref_hap[from..to]).into_owned());
        }
    }
    Ok(Some(found))
}

/// `variantType`, which asks three questions in order.
///
/// `indel` and `hmer_length` are indexed by the alternate's position, as the reference indexes
/// `localContext.indel.get(i)` over `vc.getAlternateAlleles()`. The reference also treats a null
/// `hmerIndelLength` list as non-hmer; an empty slice, or a short one, has the same effect here
/// because a missing entry fails the match below.
fn variant_type(vc: &VariantContext, indel: &[String], hmer_length: &[i32]) -> String {
    let alternates: Vec<&Allele> = vc.alleles.iter().filter(|a| !a.is_reference()).collect();

    let mut is_snp = true;
    for (index, allele) in alternates.iter().enumerate() {
        if is_special(allele) {
            continue;
        }
        if indel.get(index).map(|c| c != C_NA).unwrap_or(false) {
            is_snp = false;
        }
    }
    if is_snp {
        return C_SNP.to_string();
    }

    let mut is_hmer = true;
    for (index, allele) in alternates.iter().enumerate() {
        if is_special(allele) {
            continue;
        }
        match hmer_length.get(index) {
            Some(length) if *length != 0 => {}
            // A null or a zero makes the whole site non-hmer, so one ordinary indel beside an
            // hmer one decides for both.
            _ => is_hmer = false,
        }
    }
    if is_hmer {
        C_H_MER.to_string()
    } else {
        C_NON_H_MER.to_string()
    }
}

/// `getLeftMotif`, including the shift an indel applies.
///
/// `None` is the reference's early `return;` before `FLOW_LEFT_MOTIF` is put, which also leaves
/// `localContext.leftMotif` null for `cycleSkip`. The `?` after `find(..)` returns `None` at once
/// when there is no reference allele.
fn left_motif(vc: &VariantContext, window: &Window) -> Option<Vec<String>> {
    let reference = vc.alleles.iter().find(|a| a.is_reference())?;
    let ref_bases = reference.display_string();
    let ref_length = ref_bases.len();
    let mut motifs = Vec::new();
    for allele in vc.alleles.iter().filter(|a| !a.is_reference()) {
        let mut motif = window.motif(vc.start - MOTIF_SIZE as i64, MOTIF_SIZE);
        if motif.len() != MOTIF_SIZE {
            // Dropped entirely rather than truncated.
            return None;
        }
        // `&motif[1..]` is `substring(1)` and `&ref_bases[..1]`
        // `substring(0, 1)`; `format!` concatenates.
        if allele_length(allele) != ref_length {
            motif = format!("{}{}", &motif[1..], &ref_bases[..1]);
        }
        motifs.push(motif);
    }
    Some(motifs)
}

/// `getRightMotif`: the window's motif fills every slot the hmer pass left empty.
///
/// The motif starts right after the reference allele, at `vc.getStart() + refLength`, and is the
/// same for every allele; an hmer indel keeps the motif `isHmerIndel` cut from its own padded
/// haplotype.
fn right_motif(
    vc: &VariantContext,
    window: &Window,
    hmer: Option<&HmerIndels>,
) -> Result<Option<Vec<Option<String>>>, Refusal> {
    let Some(reference) = vc.alleles.iter().find(|a| a.is_reference()) else {
        return Ok(None);
    };
    let ref_length = reference.display_string().len() as i64;
    let motif = window.motif(vc.start + ref_length, MOTIF_SIZE);
    if motif.len() != MOTIF_SIZE {
        // The reference returns before putting RIGHT_MOTIF into the attribute map, but the list
        // itself was already built by `isHmerIndel` and stays in the local context. So the
        // annotation is absent while `cycleSkip` still sees a list, with nulls in it.
        return Ok(None);
    }
    // `ok_or` turns "nothing" into the refusal, and `?` returns it. This is
    // `localContext.rightMotif.size()`, on the null `isHmerIndel` leaves where it returned early. The
    // motif is there all the same when the record's end is not its reference allele's: a `<DEL>`.
    let hmer = hmer.ok_or(Refusal::NullList {
        list: "rightMotif",
        call: "size()",
    })?;
    Ok(Some(
        (hmer.right_motif.iter())
            // `if (rightMotif.get(i) == null) rightMotif.set(i, motif)`: `or_else` keeps a present
            // value and supplies the motif for a missing one.
            .map(|existing| existing.clone().or_else(|| Some(motif.clone())))
            .collect(),
    ))
}

/// `gcContent`, which is a `float` and is dropped near a contig edge.
///
/// The ten bases start at `vc.getStart() - 5 + 1`, so the variant's own base is the fifth.
fn gc_content(vc: &VariantContext, window: &Window) -> Option<f32> {
    let begin = vc.start - (GC_CONTENT_SIZE as i64 / 2);
    let seq = window.motif(begin + 1, GC_CONTENT_SIZE);
    if seq.len() != GC_CONTENT_SIZE {
        return None;
    }
    let gc = seq.bytes().filter(|b| *b == b'G' || *b == b'C').count();
    // `(float) gcCount / seq.length()`: a float division, so the value carries single precision
    // into the VCF.
    Some(gc as f32 / seq.len() as f32)
}

/// `cycleSkip`.
///
/// **What**: per alternate, `NA` for a special allele or an indel; otherwise whether replacing the
/// reference with the alternate between the two motifs changes the flow key's length
/// (`cycle-skip`), empties or fills a flow (`possible-cycle-skip`), or neither (`non-skip`).
///
/// The motif lists are dereferenced without a guard, so a variant whose left motif ran off the
/// window makes this throw a `NullPointerException` **before** the annotation gets the chance to
/// decline for want of a flow order. The golden's `CycleSkipStatus near-window-start` row
/// (`flow.txt.gz`) is that. Its `near-window-end` row is the other failure: a right motif that ran
/// off the window leaves a null entry, which becomes the text `null`, and the flow key throws a
/// `GATKException`.
fn cycle_skip(
    vc: &VariantContext,
    flow_order: &str,
    left: Option<&[String]>,
    right: Option<&[Option<String>]>,
) -> Result<Vec<String>, Refusal> {
    let mut css = Vec::new();
    let Some(reference) = vc.alleles.iter().find(|a| a.is_reference()) else {
        return Ok(css);
    };
    let ref_bases = reference.display_string();
    let ref_length = ref_bases.len();

    for allele in vc.alleles.iter().filter(|a| !a.is_reference()) {
        if is_special(allele) || allele_length(allele) != ref_length {
            css.push(C_NA.to_string());
            continue;
        }
        // `final int i = css.size();   // always working on the last`.
        let index = css.len();
        // `localContext.leftMotif.get(i)`, then `localContext.rightMotif.get(i)`: a list that is
        // there has an entry for every alternate.
        // `null` names the list whose `get` throws; the left one is asked first, so where both are
        // missing the message is about the left motif.
        let null = |list| Refusal::NullList {
            list,
            call: "get(int)",
        };
        let left_motif = &left.ok_or(null("leftMotif"))?[index];
        // `left + ref + right` with a null right motif is the string "null" in Java, not an empty
        // string, and those four characters are not bases.
        let right_motif = right.ok_or(null("rightMotif"))?[index]
            .as_deref()
            .unwrap_or("null");
        let key = |bases: &str| {
            let hap = format!("{left_motif}{bases}{right_motif}");
            flow_key(hap.as_bytes(), flow_order)
        };
        let ref_key = key(&ref_bases)?;
        let alt_key = key(&allele_bases(allele))?;
        // The reference compares `cssValue == C_CSS_NS` by reference identity, which holds because
        // both are the same constant; comparing text here gives the same answer.
        let mut value = if ref_key.len() != alt_key.len() {
            C_CSS_CS
        } else {
            C_CSS_NS
        };
        if value == C_CSS_NS {
            for n in 0..ref_key.len() {
                // An exclusive or on "this flow is empty": one side reads nothing where the other
                // reads something, which is a *possible* cycle skip rather than a certain one.
                if (ref_key[n] == 0) ^ (alt_key[n] == 0) {
                    value = C_CSS_PCS;
                    break;
                }
            }
        }
        css.push(value.to_string());
    }
    Ok(css)
}

/// Everything the eight annotations report, computed in the order the base class computes it.
///
/// `flow_order` is the one `establishFlowOrder` settles on; the caller passes the default `TGCA`
/// when none was given, and decides whether an annotation that requires an actual flow order
/// (`CycleSkipStatus`) is written at all.
pub fn annotate(vc: &VariantContext, window: &Window, flow_order: &str) -> FlowAnnotations {
    let (indel, indel_length) = indel_classify(vc);
    let hmer = is_hmer_indel(vc, window, flow_order);
    let left_motif = left_motif(vc, window);
    // The steps a member runs after `isHmerIndel` see one of three things: its exception, which ends
    // the member there; the null lists of its early return; or the lists. `after_hmer` lends them:
    // `and_then` and `map` below run the next step only where there was no exception, and `clone`
    // copies the exception, as each member throws its own.
    let after_hmer = || hmer.as_ref().map_err(Refusal::clone).map(Option::as_ref);
    let right_motif = after_hmer().and_then(|hmer| right_motif(vc, window, hmer));
    let cycle_skip = after_hmer().and_then(|hmer| {
        // The local context's list survives where `getRightMotif` did not write the attribute: it
        // then still has a null for every alternate that is not an hmer indel. `or` takes the first
        // of the two that is there.
        let unfilled = hmer.map(|hmer| &hmer.right_motif[..]);
        let right = right_motif.as_ref().map_err(Refusal::clone)?;
        let right = right.as_deref().or(unfilled);
        cycle_skip(vc, flow_order, left_motif.as_deref(), right)
    });
    let variant_type = after_hmer().map(|hmer| {
        // The null list reads as an empty one: `variantType` tests it for null first, and calls the
        // site a non-hmer indel either way.
        let lengths = hmer.map_or(&[][..], |hmer| &hmer.length[..]);
        variant_type(vc, &indel, lengths)
    });

    FlowAnnotations {
        gc_content: gc_content(vc, window),
        variant_type,
        cycle_skip,
        right_motif,
        left_motif,
        hmer,
        indel,
        indel_length,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_flow_key_counts_runs_against_a_cycling_order() {
        // TGCA: T reads one, G reads none, C reads none, A reads two.
        assert_eq!(base_array_to_key(b"TAA", "TGCA"), Some(vec![1, 0, 0, 2]));
        // N matches whatever flow it lands in.
        assert_eq!(base_array_to_key(b"TNA", "TGCA"), Some(vec![2, 0, 0, 1]));
    }

    #[test]
    fn a_base_outside_the_flow_order_trips_the_period_guard() {
        assert_eq!(base_array_to_key(b"X", "TGCA"), None);
    }

    /// `flowNumber % period` is asked of the first base, so a read of none has its key.
    #[test]
    fn an_order_without_a_flow_stops_at_the_first_base() {
        assert_eq!(base_array_to_key(b"N", ""), None);
        assert_eq!(base_array_to_key(b"", ""), Some(vec![]));
    }
}
