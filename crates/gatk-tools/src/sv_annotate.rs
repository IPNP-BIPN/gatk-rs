//! `SVAnnotate`: what a structural variant is predicted to do to a gene.
//!
//! The answer is one word per transcript, and which word it is depends on the SV type, on which
//! features the two breakpoints land in, and above all on whether the variant SPANS a feature or
//! merely overlaps it. The duplication rule is built entirely out of that difference.
//!
//! Reading the GTF, the BED and the VCF is not ported, nor is the interval tree that makes the
//! lookup fast: the transcripts a variant reaches are given to the rules directly. Every rule that
//! turns a variant and a transcript into a word is.

use crate::main_entry::Thrown;
use crate::sv_contig_alignments::{GATK_EXCEPTION, ILLEGAL_ARGUMENT};
use std::collections::HashMap;

/// The consequence words, as `GATKSVVCFConstants` spells them in the output.
pub const LOF: &str = "PREDICTED_LOF";
pub const INT_EXON_DUP: &str = "PREDICTED_INTRAGENIC_EXON_DUP";
pub const DUP_PARTIAL: &str = "PREDICTED_DUP_PARTIAL";
pub const PARTIAL_EXON_DUP: &str = "PREDICTED_PARTIAL_EXON_DUP";
pub const COPY_GAIN: &str = "PREDICTED_COPY_GAIN";
pub const TSS_DUP: &str = "PREDICTED_TSS_DUP";
pub const INV_SPAN: &str = "PREDICTED_INV_SPAN";
pub const MSV_EXON_OVERLAP: &str = "PREDICTED_MSV_EXON_OVERLAP";
pub const UTR: &str = "PREDICTED_UTR";
pub const INTRONIC: &str = "PREDICTED_INTRONIC";
pub const BREAKEND_EXON: &str = "PREDICTED_BREAKEND_EXONIC";
pub const PARTIAL_DISPERSED_DUP: &str = "PREDICTED_PARTIAL_DISPERSED_DUP";
pub const PROMOTER: &str = "PREDICTED_PROMOTER";
pub const NEAREST_TSS: &str = "PREDICTED_NEAREST_TSS";
pub const NONCODING_SPAN: &str = "PREDICTED_NONCODING_SPAN";
pub const NONCODING_BREAKPOINT: &str = "PREDICTED_NONCODING_BREAKPOINT";
pub const INTERGENIC: &str = "PREDICTED_INTERGENIC";

/// The six duplication answers a multiallelic CNV has reclassified to `MSV_EXON_OVERLAP`.
pub const MSV_EXON_OVERLAP_CLASSIFICATIONS: &[&str] = &[
    LOF,
    INT_EXON_DUP,
    DUP_PARTIAL,
    PARTIAL_EXON_DUP,
    COPY_GAIN,
    TSS_DUP,
];

/// The consequences that make a variant NOT intergenic. `PARTIAL_DISPERSED_DUP` is deliberately
/// absent: a dispersed duplication over a gene leaves the variant intergenic.
pub const PROTEIN_CODING_CONSEQUENCES: &[&str] = &[
    LOF,
    INT_EXON_DUP,
    DUP_PARTIAL,
    PARTIAL_EXON_DUP,
    COPY_GAIN,
    TSS_DUP,
    INV_SPAN,
    MSV_EXON_OVERLAP,
    UTR,
    INTRONIC,
    BREAKEND_EXON,
];

/// `GATKSVVCFConstants.StructuralVariantAnnotationType`, in its order, which sorts two segments of
/// the same interval.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum SvType {
    Del,
    Dup,
    Ins,
    Inv,
    Cpx,
    Bnd,
    Ctx,
    Cnv,
}

/// `GATKSVVCFConstants.ComplexVariantSubtype`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComplexSubtype {
    DDup,
    DupInv,
    InvDup,
    DupInvDup,
    DupInvDel,
    DelInvDup,
    DDupIDel,
    InsIDel,
    DelInv,
    InvDel,
    DelInvDel,
    PiDupFr,
    PiDupRf,
    CtxPpQq,
    CtxPqQp,
    CtxInv,
}

/// The subtypes every DUP segment of which is dispersed rather than tandem.
pub const COMPLEX_SUBTYPES_WITH_DISPERSED_DUP: &[ComplexSubtype] = &[
    ComplexSubtype::DDup,
    ComplexSubtype::DupInv,
    ComplexSubtype::InvDup,
    ComplexSubtype::DupInvDup,
    ComplexSubtype::DupInvDel,
    ComplexSubtype::DelInvDup,
    ComplexSubtype::DDupIDel,
];

/// `SimpleInterval`, closed on both ends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Interval {
    pub contig: String,
    pub start: i32,
    pub end: i32,
}

impl Interval {
    /// The constructor's own validation, which is where two of this tool's arguments end up.
    pub fn new(contig: &str, start: i32, end: i32) -> Result<Interval, AnnotateError> {
        if start > end || start < 1 {
            return Err(AnnotateError::InvalidInterval {
                contig: contig.to_string(),
                start,
                end,
            });
        }
        Ok(Interval {
            contig: contig.to_string(),
            start,
            end,
        })
    }

    pub fn overlaps(&self, other: &Interval) -> bool {
        self.contig == other.contig && self.start <= other.end && other.start <= self.end
    }

    pub fn contains(&self, other: &Interval) -> bool {
        self.contig == other.contig && self.start <= other.start && other.end <= self.end
    }

    /// `subtract`, which leaves the last base of `other` in the rest.
    fn subtract(&self, other: &Interval) -> Result<Interval, AnnotateError> {
        let refused = |why: String| illegal(format!("SimpleIntervaL::subtract(): {why}"));
        if !self.overlaps(other) {
            return Err(refused(format!(
                "The two intervals need to overlap: {self}, {other}"
            )));
        }
        if other.contains(self) {
            return Err(refused(format!(
                "Interval to subtract {other} cannot contain starting interval {self}"
            )));
        }
        if self.start < other.start {
            Interval::new(&self.contig, self.start, other.start)
        } else {
            Interval::new(&self.contig, other.end, self.end)
        }
    }
}

impl std::fmt::Display for Interval {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}:{}-{}", self.contig, self.start, self.end)
    }
}

/// What this tool refuses, and what it accepts and then crashes on.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AnnotateError {
    CpxWithoutIntervals,
    CpxWithoutType,
    CtxWithoutContig2,
    /// `SimpleInterval`'s own message, which is what both the zero promoter window and the
    /// negative breakend length end up producing.
    InvalidInterval {
        contig: String,
        start: i32,
        end: i32,
    },
    /// `Integer.parseInt` on a BED header row, which the argument documentation asks for.
    NumberFormat {
        text: String,
    },
    /// What is thrown over the intervals of a complex variant.
    Thrown(Thrown),
}

fn illegal(message: String) -> AnnotateError {
    AnnotateError::Thrown(Thrown::non_user(ILLEGAL_ARGUMENT, message))
}

impl AnnotateError {
    pub fn message(&self) -> String {
        match self {
            AnnotateError::CpxWithoutIntervals => {
                "Complex (CPX) variant must contain CPX_INTERVALS INFO field".to_string()
            }
            AnnotateError::CpxWithoutType => {
                "Complex (CPX) variant must contain CPX_TYPE INFO field".to_string()
            }
            AnnotateError::CtxWithoutContig2 => {
                "Translocation (CTX) variant represented as a single record must contain CHR2 \
                 INFO field"
                    .to_string()
            }
            AnnotateError::InvalidInterval { contig, start, end } => {
                format!("Invalid interval. Contig:{contig} start:{start} end:{end}")
            }
            AnnotateError::NumberFormat { text } => format!("For input string: \"{text}\""),
            AnnotateError::Thrown(thrown) => thrown.message.clone().unwrap_or_default(),
        }
    }
}

/// The GTF feature types the rules read. Everything else in the file is walked past.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureKind {
    Transcript,
    Exon,
    Cds,
    StartCodon,
    StopCodon,
    Utr,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    pub kind: FeatureKind,
    pub start: i32,
    pub end: i32,
}

/// One transcript, with its features in the order the GTF listed them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Transcript {
    pub gene_name: String,
    pub contig: String,
    pub start: i32,
    pub end: i32,
    pub negative_strand: bool,
    /// `getAllFeatures`, which includes the transcript record itself.
    pub features: Vec<Feature>,
}

impl Transcript {
    pub fn interval(&self) -> Interval {
        Interval {
            contig: self.contig.clone(),
            start: self.start,
            end: self.end,
        }
    }

    /// `getTranscriptionStartSite`: the GTF codec always reassigns start to the earlier coordinate,
    /// so on the minus strand the start site is the transcript's END.
    pub fn transcription_start_site(&self) -> i32 {
        if self.negative_strand {
            self.end
        } else {
            self.start
        }
    }

    fn feature_interval(&self, feature: &Feature) -> Interval {
        Interval {
            contig: self.contig.clone(),
            start: feature.start,
            end: feature.end,
        }
    }
}

/// `getPromoterInterval`: the window upstream of the start site, which on the plus strand ends one
/// base BEFORE it. A window of zero therefore asks for an interval that ends before it begins, and
/// `--promoter-window-length` declares `minValue = 0`, so the argument accepts it.
pub fn promoter_interval(
    transcript: &Transcript,
    promoter_window: i32,
) -> Result<Interval, AnnotateError> {
    let tss = transcript.transcription_start_site();
    let (left, right) = if transcript.negative_strand {
        (tss + 1, tss + promoter_window)
    } else {
        ((tss - promoter_window).max(1), tss - 1)
    };
    Interval::new(&transcript.contig, left, right)
}

/// `variantSpansFeature`.
pub fn variant_spans_feature(variant: &Interval, feature: &Interval) -> bool {
    variant.contains(feature)
}

/// `countBreakendsInsideFeature`: 0, 1 or 2, and a variant that CONTAINS the feature has none
/// inside it however much they overlap.
pub fn count_breakends_inside_feature(variant: &Interval, feature: &Interval) -> i32 {
    if !feature.overlaps(variant) || variant.contains(feature) {
        0
    } else if feature.contains(variant) {
        2
    } else {
        1
    }
}

fn variant_overlaps_transcription_start_site(variant: &Interval, transcript: &Transcript) -> bool {
    let tss = transcript.transcription_start_site();
    variant.overlaps(&Interval {
        contig: transcript.contig.clone(),
        start: tss,
        end: tss,
    })
}

/// `getSimpleConsequence`: coding sequence wins outright, a UTR is remembered and can still be
/// overwritten by a later coding feature, and anything else leaves it intronic.
fn simple_consequence(variant: &Interval, transcript: &Transcript) -> &'static str {
    let mut consequence = INTRONIC;
    for feature in &transcript.features {
        if !variant.overlaps(&transcript.feature_interval(feature)) {
            continue;
        }
        match feature.kind {
            FeatureKind::Cds => return LOF,
            FeatureKind::Utr => consequence = UTR,
            _ => {}
        }
    }
    consequence
}

pub fn annotate_insertion(variant: &Interval, transcript: &Transcript) -> &'static str {
    simple_consequence(variant, transcript)
}

/// `annotateDeletion`: the start site is checked FIRST, so a deletion over it is LOF whatever else
/// it lands in.
pub fn annotate_deletion(variant: &Interval, transcript: &Transcript) -> &'static str {
    if variant_overlaps_transcription_start_site(variant, transcript) {
        LOF
    } else {
        simple_consequence(variant, transcript)
    }
}

/// `annotateDuplication`, which is the whole spanning-versus-overlapping question in one function.
pub fn annotate_duplication(
    variant: &Interval,
    transcript: &Transcript,
    is_dispersed_duplication: bool,
) -> &'static str {
    let transcript_interval = transcript.interval();
    if variant_spans_feature(variant, &transcript_interval) {
        // The same answer whether the duplication is tandem or dispersed, so it is returned before
        // the dispersed case is ever asked.
        return COPY_GAIN;
    }
    if is_dispersed_duplication {
        return PARTIAL_DISPERSED_DUP;
    }
    if variant_overlaps_transcription_start_site(variant, transcript) {
        return TSS_DUP;
    }
    if !transcript_interval.contains(variant) {
        // One breakpoint inside the transcript and one past its end.
        return DUP_PARTIAL;
    }

    // Both breakpoints inside the transcript: the answer is a count of where they landed.
    let mut breakpoints_in_cds = 0;
    let mut breakpoints_in_utr = 0;
    let mut cds_spanned = 0;
    let mut utr_spanned = 0;
    for feature in &transcript.features {
        let interval = transcript.feature_interval(feature);
        if !variant.overlaps(&interval) {
            continue;
        }
        match feature.kind {
            FeatureKind::Cds => {
                if variant_spans_feature(variant, &interval) {
                    cds_spanned += 1;
                } else {
                    breakpoints_in_cds += count_breakends_inside_feature(variant, &interval);
                }
            }
            FeatureKind::Utr => {
                if variant_spans_feature(variant, &interval) {
                    utr_spanned += 1;
                } else {
                    breakpoints_in_utr += count_breakends_inside_feature(variant, &interval);
                }
            }
            _ => {}
        }
    }
    if breakpoints_in_cds == 2 || (breakpoints_in_cds == 1 && breakpoints_in_utr == 1) {
        // The only place the UTR count is read for anything but the UTR answer.
        LOF
    } else if breakpoints_in_cds == 1 {
        PARTIAL_EXON_DUP
    } else if cds_spanned > 0 {
        INT_EXON_DUP
    } else if breakpoints_in_utr > 0 || utr_spanned > 0 {
        UTR
    } else {
        INTRONIC
    }
}

/// `annotateCopyNumberVariant`: annotated as a duplication and then reclassified, because the
/// consequence of a multiallelic CNV depends on the individual's copy number and cannot be decided
/// at the site.
pub fn annotate_copy_number_variant(variant: &Interval, transcript: &Transcript) -> &'static str {
    let consequence = annotate_duplication(variant, transcript, false);
    if MSV_EXON_OVERLAP_CLASSIFICATIONS.contains(&consequence) {
        MSV_EXON_OVERLAP
    } else {
        consequence
    }
}

/// `annotateInversion`: the deletion rule plus the spanning case.
pub fn annotate_inversion(variant: &Interval, transcript: &Transcript) -> &'static str {
    if variant_spans_feature(variant, &transcript.interval()) {
        INV_SPAN
    } else {
        annotate_deletion(variant, transcript)
    }
}

/// `annotateTranslocation`: called only with transcripts the variant reaches, and breaking a gene
/// at all is predicted to break it, so nothing else is looked at.
pub fn annotate_translocation(_variant: &Interval, _transcript: &Transcript) -> &'static str {
    LOF
}

/// `annotateBreakend`: the SIMPLE consequence, not the deletion one, and then LOF downgraded
/// because a low-confidence breakend should not be called loss of function.
pub fn annotate_breakend(variant: &Interval, transcript: &Transcript) -> &'static str {
    let consequence = simple_consequence(variant, transcript);
    if consequence == LOF {
        BREAKEND_EXON
    } else {
        consequence
    }
}

/// `annotateTranscript`. An insertion, deletion, duplication, CNV, inversion, translocation or
/// breakend gets a word; a complex variant gets none at this level, its segments having been
/// resolved into the types above already.
pub fn annotate_transcript(
    variant: &Interval,
    sv_type: SvType,
    includes_dispersed_duplication: bool,
    transcript: &Transcript,
) -> Option<&'static str> {
    match sv_type {
        SvType::Del => Some(annotate_deletion(variant, transcript)),
        SvType::Ins => Some(annotate_insertion(variant, transcript)),
        SvType::Dup => Some(annotate_duplication(
            variant,
            transcript,
            includes_dispersed_duplication,
        )),
        SvType::Cnv => Some(annotate_copy_number_variant(variant, transcript)),
        SvType::Inv => Some(annotate_inversion(variant, transcript)),
        SvType::Ctx => Some(annotate_translocation(variant, transcript)),
        SvType::Bnd => Some(annotate_breakend(variant, transcript)),
        SvType::Cpx => None,
    }
}

/// One piece of a variant, with the type it is annotated as rather than the record's own.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SvSegment {
    pub sv_type: SvType,
    pub interval: Interval,
}

/// The fields of one record the segment rules read.
#[derive(Debug, Clone, PartialEq)]
pub struct Variant {
    pub id: String,
    pub contig: String,
    pub position: i32,
    pub end: i32,
    pub sv_type: SvType,
    pub sv_length: i32,
    pub contig2: Option<String>,
    pub end2: Option<i32>,
    pub strands: Option<String>,
    pub complex_type: Option<ComplexSubtype>,
    pub complex_intervals: Vec<String>,
}

/// `BND_DELETION_STRANDS` and `BND_DUPLICATION_STRANDS`.
pub const BND_DELETION_STRANDS: &str = "+-";
pub const BND_DUPLICATION_STRANDS: &str = "-+";

/// `getAnnotationTypeForBreakend`.
///
/// The length test is `svLen <= maxBreakendLen`, so the conventional SVLEN of -1 is judged to be
/// under ANY maximum, and the interval built from it below ends one base before it starts.
pub fn annotation_type_for_breakend(variant: &Variant, max_breakend_len: i32) -> SvType {
    if matches!(
        variant.complex_type,
        Some(ComplexSubtype::CtxPpQq) | Some(ComplexSubtype::CtxPqQp)
    ) {
        return SvType::Ctx;
    }
    let same_contig = variant.contig2.as_deref() == Some(variant.contig.as_str());
    if max_breakend_len > 0 && same_contig && variant.sv_length <= max_breakend_len {
        match variant.strands.as_deref() {
            // Not enough information to say which, so it stays a breakend.
            None => return SvType::Bnd,
            Some(BND_DELETION_STRANDS) => return SvType::Del,
            Some(BND_DUPLICATION_STRANDS) => return SvType::Dup,
            Some(_) => {}
        }
    }
    SvType::Bnd
}

/// `getSVSegments`. A breakend yields TWO segments, which is why one record can carry two
/// different consequences for the same gene.
pub fn sv_segments(
    variant: &Variant,
    max_breakend_len: i32,
) -> Result<Vec<SvSegment>, AnnotateError> {
    let contig = variant.contig.as_str();
    let pos = variant.position;
    let end2 = variant.end2.unwrap_or(pos);
    match variant.sv_type {
        SvType::Cpx => {
            if variant.complex_intervals.is_empty() {
                return Err(AnnotateError::CpxWithoutIntervals);
            }
            if variant.complex_type.is_none() {
                return Err(AnnotateError::CpxWithoutType);
            }
            let mut out = complex_annotation_intervals(
                &parse_complex_intervals(&variant.complex_intervals)?,
                variant.complex_type,
            )?;
            if variant.complex_type == Some(ComplexSubtype::DDup) {
                // The sink site, which a dDUP carries in CHROM and POS rather than in the
                // intervals field.
                out.push(SvSegment {
                    sv_type: SvType::Ins,
                    interval: Interval::new(contig, pos, pos + 1)?,
                });
            }
            Ok(out)
        }
        SvType::Ctx => {
            let mut out = if variant.complex_type == Some(ComplexSubtype::CtxInv)
                && !variant.complex_intervals.is_empty()
            {
                complex_annotation_intervals(
                    &parse_complex_intervals(&variant.complex_intervals)?,
                    variant.complex_type,
                )?
            } else {
                Vec::new()
            };
            // POS and END separately, in case END is not POS + 1.
            out.push(SvSegment {
                sv_type: SvType::Ctx,
                interval: Interval::new(contig, pos, pos)?,
            });
            out.push(SvSegment {
                sv_type: SvType::Ctx,
                interval: Interval::new(contig, variant.end, variant.end)?,
            });
            let Some(contig2) = variant.contig2.as_deref() else {
                return Err(AnnotateError::CtxWithoutContig2);
            };
            out.push(SvSegment {
                sv_type: SvType::Ctx,
                interval: Interval::new(contig2, end2, end2)?,
            });
            out.push(SvSegment {
                sv_type: SvType::Ctx,
                interval: Interval::new(contig2, end2 + 1, end2 + 1)?,
            });
            Ok(out)
        }
        SvType::Bnd => {
            let annotate_as = annotation_type_for_breakend(variant, max_breakend_len);
            if matches!(annotate_as, SvType::Del | SvType::Dup) {
                return Ok(vec![SvSegment {
                    sv_type: annotate_as,
                    // With SVLEN of -1 this is pos..pos-1, which the interval refuses.
                    interval: Interval::new(contig, pos, pos + variant.sv_length)?,
                }]);
            }
            let mut out = vec![SvSegment {
                sv_type: annotate_as,
                interval: Interval::new(contig, pos, pos)?,
            }];
            match variant.contig2.as_deref() {
                Some(contig2) if contig2 == contig => {
                    // Whichever of SVLEN and END2 the record carries.
                    if variant.sv_length > 0 {
                        out.push(SvSegment {
                            sv_type: annotate_as,
                            interval: Interval::new(
                                contig,
                                pos + variant.sv_length,
                                pos + variant.sv_length,
                            )?,
                        });
                    } else if end2 != pos {
                        out.push(SvSegment {
                            sv_type: annotate_as,
                            interval: Interval::new(contig, end2, end2)?,
                        });
                    }
                }
                Some(contig2) => out.push(SvSegment {
                    sv_type: annotate_as,
                    interval: Interval::new(contig2, end2, end2)?,
                }),
                None => {}
            }
            Ok(out)
        }
        SvType::Ins => Ok(vec![SvSegment {
            sv_type: SvType::Ins,
            interval: Interval::new(contig, pos, pos + 1)?,
        }]),
        other => Ok(vec![SvSegment {
            sv_type: other,
            interval: Interval::new(contig, pos, variant.end)?,
        }]),
    }
}

/// `parseComplexIntervals`: each item reads `SVTYPE_CHROM:POS-END`, and they come back sorted.
///
/// The reference splits an item at EVERY underscore, so the interval on a contig whose name holds
/// one is all of the contig named before it: `DEL_chr1_KI270706v1_random:5-9` is chr1.
pub fn parse_complex_intervals(items: &[String]) -> Result<Vec<SvSegment>, AnnotateError> {
    let mut out = Vec::new();
    for item in items {
        // `String.split` drops the empty strings at the end.
        let mut parts = item.trim_end_matches('_').split('_');
        let name = parts.next().unwrap_or_default();
        let sv_type = sv_type_named(name).ok_or_else(|| {
            illegal(format!(
                "No enum constant org.broadinstitute.hellbender.tools.spark.sv.utils.GATKSVVCFConstants.StructuralVariantAnnotationType.{name}"
            ))
        })?;
        let locus = parts.next().ok_or_else(|| {
            AnnotateError::Thrown(Thrown::non_user(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 1 out of bounds for length 1",
            ))
        })?;
        let (contig, start, end) =
            crate::sv_call_record::simple_interval(locus).map_err(|error| {
                let message = error.message();
                if locus.is_empty() {
                    illegal(message)
                } else {
                    AnnotateError::Thrown(Thrown::user(message))
                }
            })?;
        out.push(SvSegment {
            sv_type,
            interval: Interval::new(&contig, start, end)?,
        });
    }
    out.sort_by(|one, other| {
        let key = |segment: &SvSegment| (segment.interval.start, segment.interval.end);
        (one.interval.contig.cmp(&other.interval.contig))
            .then_with(|| key(one).cmp(&key(other)))
            .then_with(|| one.sv_type.cmp(&other.sv_type))
    });
    Ok(out)
}

/// `getComplexAnnotationIntervals`: the segments a complex variant is annotated by.
///
/// An inversion of the copy that was inserted says nothing of the bases it was copied from: it is
/// dropped when the copy went elsewhere, and loses the duplicated ends, coming last, when the copy
/// stayed beside them. The source of an `INS_iDEL` is dropped too, being a duplication or a
/// deletion and nobody knows which.
pub fn complex_annotation_intervals(
    segments: &[SvSegment],
    complex_type: Option<ComplexSubtype>,
) -> Result<Vec<SvSegment>, AnnotateError> {
    use ComplexSubtype::{
        DDup, DDupIDel, DelInvDup, DupInv, DupInvDel, DupInvDup, InsIDel, InvDup,
    };
    let mut kept = Vec::new();
    let mut inversion: Option<Interval> = None;
    for segment in segments {
        match (segment.sv_type, complex_type) {
            (SvType::Inv, Some(DDup | DDupIDel | InsIDel)) | (SvType::Ins, Some(InsIDel)) => {}
            (SvType::Inv, Some(DupInv | InvDup | DupInvDup | DupInvDel | DelInvDup)) => {
                inversion = Some(segment.interval.clone());
            }
            _ => kept.push(segment.clone()),
        }
    }
    if let Some(mut inversion) = inversion {
        for segment in segments {
            if segment.sv_type == SvType::Dup {
                inversion = inversion.subtract(&segment.interval)?;
            }
        }
        kept.push(SvSegment {
            sv_type: SvType::Inv,
            interval: inversion,
        });
    }
    Ok(kept)
}

/// `getSegmentsForNonCodingAnnotations`: a complex variant's DUP segments are always dispersed, so
/// they are not considered for the promoter or the non-coding elements.
pub fn segments_for_non_coding(segments: &[SvSegment], is_complex: bool) -> Vec<SvSegment> {
    if is_complex {
        segments
            .iter()
            .filter(|segment| segment.sv_type != SvType::Dup)
            .cloned()
            .collect()
    } else {
        segments.to_vec()
    }
}

/// `SVUtils.locatableToSVInterval`, with which the genes' tree is asked for each segment and the
/// non-coding elements' for those [`segments_for_non_coding`] leaves: a contig the VCF does not
/// name has no index there, and one read to its end no end.
pub fn off_the_trees(
    variant: &Variant,
    max_breakend_len: i32,
    have_gtf: bool,
    contigs: &[String],
) -> Result<(), AnnotateError> {
    let dispersed = includes_dispersed_duplication(variant.complex_type);
    let mut segments = sv_segments(variant, max_breakend_len)?;
    if !have_gtf {
        segments = segments_for_non_coding(&segments, dispersed);
    }
    for Interval { contig, end, .. } in segments.iter().map(|segment| &segment.interval) {
        if !contigs.contains(contig) {
            return Err(illegal(format!(
                "Contig {contig} not in provided contig ID to name map"
            )));
        }
        if *end == i32::MAX {
            let message = format!("provided end is negative: {}", i32::MIN);
            return Err(illegal(message));
        }
    }
    Ok(())
}

/// `isIntergenic`: true when nothing protein-coding was found. `PARTIAL_DISPERSED_DUP` is not in
/// that set, so a dispersed duplication over a gene leaves the variant intergenic.
pub fn is_intergenic(consequences: &[(String, Vec<String>)]) -> bool {
    !consequences
        .iter()
        .any(|(consequence, _)| PROTEIN_CODING_CONSEQUENCES.contains(&consequence.as_str()))
}

pub fn includes_dispersed_duplication(complex_type: Option<ComplexSubtype>) -> bool {
    complex_type.is_some_and(|kind| COMPLEX_SUBTYPES_WITH_DISPERSED_DUP.contains(&kind))
}

/// One non-coding element.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NonCodingElement {
    pub name: String,
    pub interval: Interval,
}

/// `SVIntervalTree`: values in interval order. An interval put a second time takes the second
/// value, so of two transcripts, promoters or elements over the same bases only the last is kept.
#[derive(Debug, Clone)]
pub struct IntervalTree<T> {
    contigs: HashMap<String, ContigIntervals<T>>,
}

/// One contig's `(start, end, value)`, sorted, and its longest interval's `end - start`.
#[derive(Debug, Clone)]
struct ContigIntervals<T> {
    entries: Vec<(i32, i32, T)>,
    longest: i32,
}

impl<T> IntervalTree<T> {
    pub fn new(values: impl IntoIterator<Item = (Interval, T)>) -> Self {
        let mut contigs: HashMap<String, ContigIntervals<T>> = HashMap::new();
        for (interval, value) in values {
            let contig = contigs.entry(interval.contig).or_insert(ContigIntervals {
                entries: Vec::new(),
                longest: 0,
            });
            contig.longest = contig.longest.max(interval.end - interval.start);
            contig.entries.push((interval.start, interval.end, value));
        }
        for contig in contigs.values_mut() {
            contig.entries.sort_by_key(|(start, end, _)| (*start, *end));
            // `dedup_by` drops the later of two equals: swapped, the later value is the one kept.
            contig.entries.dedup_by(|later, kept| {
                let same = (later.0, later.1) == (kept.0, kept.1);
                if same {
                    std::mem::swap(later, kept);
                }
                same
            });
        }
        IntervalTree { contigs }
    }

    /// `overlappers`, in interval order.
    pub fn overlappers<'a>(
        &'a self,
        query: &Interval,
    ) -> impl Iterator<Item = &'a (i32, i32, T)> + 'a {
        let (start, end) = (query.start, query.end);
        let entries = match self.contigs.get(&query.contig) {
            Some(contig) => {
                // One that reaches `start` begins at most `longest` before it.
                let from = contig
                    .entries
                    .partition_point(|entry| entry.0 < start - contig.longest);
                let to = contig.entries.partition_point(|entry| entry.0 <= end);
                &contig.entries[from..to.max(from)]
            }
            None => &[],
        };
        entries.iter().filter(move |entry| entry.1 >= start)
    }
}

/// `GTFIntervalTreesContainer`: a protein-coding GTF's transcripts, their promoters and their
/// start sites.
#[derive(Debug, Clone)]
pub struct GtfIntervalTrees {
    transcripts: IntervalTree<Transcript>,
    promoters: IntervalTree<String>,
    start_sites: IntervalTree<String>,
}

impl GtfIntervalTrees {
    /// `buildIntervalTreesFromGTF`, which refuses a promoter window that leaves no interval.
    pub fn new(
        transcripts: Vec<Transcript>,
        promoter_window: i32,
    ) -> Result<GtfIntervalTrees, AnnotateError> {
        let (mut promoters, mut start_sites) = (Vec::new(), Vec::new());
        for transcript in &transcripts {
            let site = transcript.transcription_start_site();
            start_sites.push((
                Interval {
                    contig: transcript.contig.clone(),
                    start: site,
                    end: site,
                },
                transcript.gene_name.clone(),
            ));
            promoters.push((
                promoter_interval(transcript, promoter_window)?,
                transcript.gene_name.clone(),
            ));
        }
        Ok(GtfIntervalTrees {
            transcripts: IntervalTree::new(
                transcripts
                    .into_iter()
                    .map(|transcript| (transcript.interval(), transcript)),
            ),
            promoters: IntervalTree::new(promoters),
            start_sites: IntervalTree::new(start_sites),
        })
    }
}

/// `buildIntervalTreeFromBED`.
pub fn non_coding_tree(elements: Vec<NonCodingElement>) -> IntervalTree<String> {
    IntervalTree::new(
        elements
            .into_iter()
            .map(|element| (element.interval, element.name)),
    )
}

/// The running consequence map, kept as a sorted association list so the output order is the
/// output order.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Consequences {
    entries: Vec<(String, Vec<String>)>,
}

impl Consequences {
    /// `updateVariantConsequenceDict`: a set per consequence, so a name is never repeated.
    pub fn add(&mut self, consequence: &str, name: &str) {
        match self.entries.iter_mut().find(|(key, _)| key == consequence) {
            Some((_, names)) => {
                if !names.iter().any(|existing| existing == name) {
                    names.push(name.to_string());
                }
            }
            None => self
                .entries
                .push((consequence.to_string(), vec![name.to_string()])),
        }
    }

    pub fn contains(&self, consequence: &str) -> bool {
        self.entries.iter().any(|(key, _)| key == consequence)
    }

    /// Every gene named by any consequence, which is what the promoter rule checks against.
    fn named_genes(&self) -> Vec<String> {
        self.entries
            .iter()
            .flat_map(|(_, names)| names.iter().cloned())
            .collect()
    }

    /// `sortVariantConsequenceDict` plus the writer's own key order: the names are sorted inside
    /// each consequence, and the consequences come out alphabetically because the VCF writer sorts
    /// the INFO keys.
    pub fn sorted(&self) -> Vec<(String, Vec<String>)> {
        let mut out: Vec<(String, Vec<String>)> = self
            .entries
            .iter()
            .map(|(key, names)| {
                let mut sorted = names.clone();
                sorted.sort();
                (key.clone(), sorted)
            })
            .collect();
        out.sort();
        out
    }
}

/// What one annotated record carries.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Annotation {
    pub id: String,
    pub consequences: Vec<(String, Vec<String>)>,
    /// Absent when no GTF was given, in which case the flag is not written at all.
    pub intergenic: Option<bool>,
}

/// `annotateStructuralVariant`, in the order it works: the gene overlaps first, then whether it is
/// intergenic, then the promoter and the non-coding elements, then the nearest start site.
pub fn annotate_structural_variant(
    variant: &Variant,
    gtf: Option<&GtfIntervalTrees>,
    non_coding: Option<&IntervalTree<String>>,
    max_breakend_len: i32,
) -> Result<Annotation, AnnotateError> {
    let mut consequences = Consequences::default();
    let complex_type = variant.complex_type;
    let dispersed = includes_dispersed_duplication(complex_type);
    let segments = sv_segments(variant, max_breakend_len)?;

    if let Some(gtf) = gtf {
        for segment in &segments {
            for (_, _, transcript) in gtf.transcripts.overlappers(&segment.interval) {
                if let Some(consequence) =
                    annotate_transcript(&segment.interval, segment.sv_type, dispersed, transcript)
                {
                    consequences.add(consequence, &transcript.gene_name);
                }
            }
        }
    }

    // Read BEFORE the promoter and the non-coding elements are added, so neither can change it.
    let intergenic = is_intergenic(&consequences.sorted());

    let non_coding_segments = segments_for_non_coding(&segments, dispersed);

    if let Some(gtf) = gtf {
        // The promoter is inferred, and only when the gene has no coding consequence already.
        for segment in &non_coding_segments {
            let named = consequences.named_genes();
            for (_, _, gene) in gtf.promoters.overlappers(&segment.interval) {
                if !named.contains(gene) {
                    consequences.add(PROMOTER, gene);
                }
            }
        }
    }

    if let Some(non_coding) = non_coding {
        for segment in &non_coding_segments {
            for (start, end, name) in non_coding.overlappers(&segment.interval) {
                let spanned = segment.interval.start <= *start && *end <= segment.interval.end;
                let consequence = if spanned {
                    NONCODING_SPAN
                } else {
                    NONCODING_BREAKPOINT
                };
                consequences.add(consequence, name);
            }
        }
    }

    // Merged whether or not they are used, so segments that cannot be are refused here.
    let nearest_segments = segments_for_nearest_tss(&non_coding_segments, complex_type)?;
    // The nearest start site, for an intergenic variant that reached no promoter.
    if let Some(gtf) = gtf {
        if intergenic && !consequences.contains(PROMOTER) {
            for segment in nearest_segments {
                if let Some(gene) =
                    nearest_transcription_start_site(&segment.interval, &gtf.start_sites)
                {
                    consequences.add(NEAREST_TSS, gene);
                }
            }
        }
    }

    Ok(Annotation {
        id: variant.id.clone(),
        consequences: consequences.sorted(),
        intergenic: gtf.is_some().then_some(intergenic),
    })
}

/// `getSegmentForNearestTSS`: the subtypes whose remaining segments are merged into one, so that a
/// complex event gets a single nearest start site from its outer breakpoints. Segments that do not
/// touch are refused, and so is an event left with none.
pub fn segments_for_nearest_tss(
    segments: &[SvSegment],
    complex_type: Option<ComplexSubtype>,
) -> Result<Vec<SvSegment>, AnnotateError> {
    let merged = matches!(
        complex_type,
        Some(ComplexSubtype::InsIDel)
            | Some(ComplexSubtype::DDupIDel)
            | Some(ComplexSubtype::DelInv)
            | Some(ComplexSubtype::InvDel)
            | Some(ComplexSubtype::DupInvDel)
            | Some(ComplexSubtype::DelInvDup)
            | Some(ComplexSubtype::DelInvDel)
    );
    if !merged {
        return Ok(segments.to_vec());
    }
    let thrown = |class, message: String| AnnotateError::Thrown(Thrown::non_user(class, message));
    let (first, rest) = segments.split_first().ok_or_else(|| {
        thrown(
            "java.lang.IndexOutOfBoundsException",
            "Index 0 out of bounds for length 0".to_string(),
        )
    })?;
    let mut span = first.interval.clone();
    for next in rest.iter().map(|segment| &segment.interval) {
        // `SimpleInterval.contiguous`, whose sums wrap as an `int` does.
        let contiguous = span.contig == next.contig
            && span.start <= next.end.wrapping_add(1)
            && next.start <= span.end.wrapping_add(1);
        if !contiguous {
            return Err(thrown(
                GATK_EXCEPTION,
                format!("The two intervals need to be contiguous: {span} {next}"),
            ));
        }
        span.start = span.start.min(next.start);
        span.end = span.end.max(next.end);
    }
    Ok(vec![SvSegment {
        sv_type: SvType::Del,
        interval: span,
    }])
}

/// `annotateNearestTranscriptionStartSite`: the nearest start site on the SAME contig.
///
/// The reference asks the interval tree for the greatest site at or below the variant and the
/// least site at or above it, then keeps the one with the smaller gap, comparing with a strict
/// `<`: a tie is the site AFTER the variant's.
///
/// The measured fixture separates its two candidates by more than ten thousand bases either way,
/// so what the golden pins is the ORDERING, not the exact gap: an off-by-one in the arithmetic
/// below would not show up in it.
fn nearest_transcription_start_site<'a>(
    variant: &Interval,
    start_sites: &'a IntervalTree<String>,
) -> Option<&'a String> {
    let sites = &start_sites.contigs.get(&variant.contig)?.entries;
    // The tree orders by start, then by end: a site is [tss, tss + 1), so one at the variant's own
    // start is at or below it, and at or above it too when the variant is one base.
    let at_or_below = sites.partition_point(|site| site.0 <= variant.start);
    let above = if variant.start == variant.end {
        sites.partition_point(|site| site.0 < variant.start)
    } else {
        at_or_below
    };
    let before = at_or_below.checked_sub(1).map(|index| &sites[index]);
    let after = sites.get(above);
    let gap_before = before.map_or(i32::MAX, |site| variant.start - (site.0 + 1));
    let gap_after = after.map_or(i32::MAX, |site| site.0 - (variant.end + 1));
    if gap_before < gap_after {
        before
    } else {
        after
    }
    .map(|site| &site.2)
}

/// `COMPLEX_VARIANT_SUBTYPE_MAP`: a subtype by its VCF name.
pub fn complex_subtype(name: &str) -> Option<ComplexSubtype> {
    Some(match name {
        "dDUP" => ComplexSubtype::DDup,
        "dupINV" => ComplexSubtype::DupInv,
        "INVdup" => ComplexSubtype::InvDup,
        "dupINVdup" => ComplexSubtype::DupInvDup,
        "dupINVdel" => ComplexSubtype::DupInvDel,
        "delINVdup" => ComplexSubtype::DelInvDup,
        "dDUP_iDEL" => ComplexSubtype::DDupIDel,
        "INS_iDEL" => ComplexSubtype::InsIDel,
        "delINV" => ComplexSubtype::DelInv,
        "INVdel" => ComplexSubtype::InvDel,
        "delINVdel" => ComplexSubtype::DelInvDel,
        "piDUP_FR" => ComplexSubtype::PiDupFr,
        "piDUP_RF" => ComplexSubtype::PiDupRf,
        "CTX_PP/QQ" => ComplexSubtype::CtxPpQq,
        "CTX_PQ/QP" => ComplexSubtype::CtxPqQp,
        "CTX_INV" => ComplexSubtype::CtxInv,
        _ => return None,
    })
}

/// `SVType` by name, as `StructuralVariantAnnotationType.valueOf` reads the first symbol of an ALT.
pub fn sv_type_named(name: &str) -> Option<SvType> {
    Some(match name {
        "DEL" => SvType::Del,
        "DUP" => SvType::Dup,
        "CNV" => SvType::Cnv,
        "INS" => SvType::Ins,
        "INV" => SvType::Inv,
        "BND" => SvType::Bnd,
        "CTX" => SvType::Ctx,
        "CPX" => SvType::Cpx,
        _ => return None,
    })
}

fn gtf_attribute<'a>(attributes: &'a str, key: &str) -> Option<&'a str> {
    attributes.split(';').find_map(|entry| {
        let (name, value) = entry.trim().split_once(' ')?;
        (name == key).then(|| value.trim().trim_matches('"'))
    })
}

/// The transcripts of a protein-coding GTF as `buildIntervalTreesFromGTF` walks them: one per
/// `transcript_id`, carrying its own line and every exon, CDS, codon and UTR line under it, and
/// only on a contig `contigs` (the VCF's dictionary) names.
///
/// The GENCODE codec's validation is not ported: a file it would refuse is read here as far as its
/// lines allow.
pub fn transcripts_from_gtf(gtf: &str, contigs: &[String]) -> Vec<Transcript> {
    let mut transcripts: Vec<Transcript> = Vec::new();
    // Each id's first transcript, which its later lines belong to.
    let mut by_id: HashMap<&str, usize> = HashMap::new();
    for line in gtf.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 9 || !contigs.iter().any(|c| c == fields[0]) {
            continue;
        }
        let (Ok(start), Ok(end)) = (fields[3].parse::<i32>(), fields[4].parse::<i32>()) else {
            continue;
        };
        let Some(id) = gtf_attribute(fields[8], "transcript_id") else {
            continue;
        };
        let kind = match fields[2] {
            "transcript" => FeatureKind::Transcript,
            "exon" => FeatureKind::Exon,
            "CDS" => FeatureKind::Cds,
            "start_codon" => FeatureKind::StartCodon,
            "stop_codon" => FeatureKind::StopCodon,
            "UTR" => FeatureKind::Utr,
            _ => continue,
        };
        if kind == FeatureKind::Transcript {
            by_id.entry(id).or_insert(transcripts.len());
            transcripts.push(Transcript {
                gene_name: gtf_attribute(fields[8], "gene_name")
                    .unwrap_or_default()
                    .to_string(),
                contig: fields[0].to_string(),
                start,
                end,
                negative_strand: fields[6] == "-",
                features: vec![Feature { kind, start, end }],
            });
        } else if let Some(&index) = by_id.get(id) {
            transcripts[index]
                .features
                .push(Feature { kind, start, end });
        }
    }
    transcripts
}

/// The non-coding elements of a BED as `buildIntervalTreeFromBED` reads them: the name column, the
/// start made one-based, header lines skipped, and an element on a contig the VCF does not name
/// dropped. A data line whose coordinates do not parse is `Integer.parseInt`'s refusal.
pub fn non_coding_from_bed(
    bed: &str,
    contigs: &[String],
) -> Result<Vec<NonCodingElement>, AnnotateError> {
    let mut elements = Vec::new();
    for line in bed.lines() {
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track")
            || line.starts_with("browser")
        {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 3 {
            continue;
        }
        let start: i32 = fields[1]
            .trim()
            .parse()
            .map_err(|_| AnnotateError::NumberFormat {
                text: fields[1].to_string(),
            })?;
        let end: i32 = fields[2]
            .trim()
            .parse()
            .map_err(|_| AnnotateError::NumberFormat {
                text: fields[2].to_string(),
            })?;
        if !contigs.iter().any(|c| c == fields[0]) {
            continue;
        }
        elements.push(NonCodingElement {
            name: fields
                .get(3)
                .map(|name| name.to_string())
                .unwrap_or_default(),
            interval: Interval {
                contig: fields[0].to_string(),
                start: start + 1,
                end,
            },
        });
    }
    Ok(elements)
}
