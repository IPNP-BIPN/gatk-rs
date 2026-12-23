//! Ported from `org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel`
//! (`calculateRefConfidence` and everything under it) and `AssemblyBasedCallerUtils.getPileupsOverReference`
//! (GATK 4.6.2.0): one reference-confidence record per base of a region, as GVCF mode writes it.
//!
//! At each base of the region's span the reads are piled up again (re-sorted by coordinate, since
//! realignment moved them) and the base gets either the call that starts there or a hom-ref
//! record over `<NON_REF>`. Everything read of a pileup is a sum over its reads, so no pileup is
//! made here: the sums of all the bases are made together, one read after the other, each with the
//! same terms in the same order. That record's likelihoods are the less confident of two: the
//! ref-vs-any likelihoods of the pileup (bases of quality 6 or below ignored, a deletion counted
//! at the reference-model deletion quality, a base alternate when it differs from the reference
//! or is a deletion), capped by the hom-ref likelihood; and the indel likelihoods of the number
//! of reads with no plausible indel of up to ten bases there, capped at forty reads.
//!
//! What a reader would not guess: whether a read has a plausible indel is computed **once per
//! read and call**, at the first base it is asked about, and the answer for every later base is
//! read from that bitset; and the read's bases are laid one to one against the reference by an
//! array that counts soft clips but never fills them, so a read with both a soft clip and an
//! indel ends in zero bytes.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

use gatk_engine::alignment_state::MalformedRead;
use gatk_engine::genotype_likelihood_calculator::each_pl;
use gatk_engine::interval::SimpleInterval;
use gatk_engine::locus_iterator::{elements_of, pieces_of, Piece, Run};
use gatk_engine::pair_hmm::approximate_log10_sum_log10;
use gatk_engine::pileup::PileupElement;
use gatk_engine::qual_quantizer::qual_to_prob_log10;
use gatk_engine::read_states::ReadStateError;
use gatk_engine::read_utils;
use htsjdk_bam::cigar::Op;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::genotypes_context::GenotypesContext;
use htsjdk_vcf::variant::{Genotype, VariantContext};

use crate::calculate_genotype_posteriors::gq_log10_from_likelihoods;
use crate::genotyping_engine::EngineError;
use crate::gvcf_blocks::calculate_gq_from_pls;

/// The hom-ref records over `<NON_REF>` of bases one after the other, before they are made
/// `VariantContext`s: the GVCF block combiner folds most of them into a block and needs only these
/// values, so the eight allocations of a record are made only for a base that is written as one.
#[derive(Debug, Clone, PartialEq)]
pub struct RefSites {
    pub contig: String,
    /// The first base's position.
    pub start: i64,
    pub sample: String,
    pub ploidy: usize,
    pub sites: Vec<RefSite>,
    /// The `ploidy + 1` PLs of each site.
    pub pls: Vec<i32>,
}

/// One base of [`RefSites`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefSite {
    /// One `Allele.create` takes.
    pub ref_base: u8,
    pub ref_depth: i32,
    pub non_ref_depth: i32,
    pub gq: i32,
}

impl RefSite {
    pub fn ref_allele(&self) -> Allele {
        Allele::create(&[self.ref_base], true).expect("a base")
    }

    /// `RefVsAnyResult.getDP()`.
    pub fn depth(&self) -> i32 {
        self.ref_depth + self.non_ref_depth
    }
}

impl RefSites {
    /// The records `makeReferenceConfidenceVariantContext` builds.
    pub fn records(&self) -> impl Iterator<Item = VariantContext> + '_ {
        let non_ref = Allele::from_str("<NON_REF>", false).expect("a symbolic allele");
        let sites = self
            .sites
            .iter()
            .zip(self.pls.chunks_exact(self.ploidy + 1));
        (self.start..)
            .zip(sites)
            .map(move |(position, (site, pl))| {
                let ref_allele = site.ref_allele();
                let alleles = vec![ref_allele.clone(), non_ref.clone()];
                let mut vc = VariantContext::new(&self.contig, position, alleles);
                vc.stop = position;
                let mut genotype = Genotype::new(&self.sample, vec![ref_allele; self.ploidy]);
                genotype.ad = Some(vec![site.ref_depth, site.non_ref_depth]);
                genotype.dp = Some(site.depth());
                genotype.gq = Some(site.gq);
                genotype.pl = Some(pl.to_vec());
                vc.genotypes = GenotypesContext::new(vec![genotype]);
                vc
            })
    }
}

/// What the reference model hands on: the call at a base, or the hom-ref sites up to the next one.
#[derive(Debug, Clone, PartialEq)]
pub enum RefRecord {
    Call(VariantContext),
    Sites(RefSites),
}

impl RefRecord {
    /// The records, those of the sites built.
    pub fn build(records: Vec<RefRecord>) -> Vec<VariantContext> {
        let mut built = Vec::with_capacity(records.len());
        for record in records {
            match record {
                RefRecord::Call(vc) => built.push(vc),
                RefRecord::Sites(sites) => built.extend(sites.records()),
            }
        }
        built
    }
}

/// `ReferenceConfidenceModel.BASE_QUAL_THRESHOLD`.
const BASE_QUAL_THRESHOLD: u8 = 6;
/// `MAX_N_INDEL_INFORMATIVE_READS`.
const MAX_N_INDEL_INFORMATIVE_READS: usize = 40;
/// `INDEL_QUAL`, `Math.round(-4.5 * -10.0)`.
const INDEL_QUAL: u8 = 45;
/// `AlignmentUtils.GAP_CHARACTER`.
const GAP_CHARACTER: u8 = b'-';

/// `SomaticReferenceConfidenceModel`'s one difference in configuration: the `Beta(alpha, beta)`
/// prior on the allele fraction, `Beta(1 - ln 2 / ln minAF, 1)`, absent when `minAF` is zero.
#[derive(Debug, Clone, Copy)]
pub struct SomaticRefConfidence {
    pub af_prior: Option<(f64, f64)>,
}

impl SomaticRefConfidence {
    /// The constructor's prior, from `--minimum-allele-fraction`.
    pub fn from_min_af(min_af: f64) -> SomaticRefConfidence {
        SomaticRefConfidence {
            af_prior: (min_af != 0.0)
                .then(|| (1.0 - jmath::math::log(2.0) / jmath::math::log(min_af), 1.0)),
        }
    }
}

/// The model's switches.
#[derive(Debug, Clone)]
pub struct RefConfidenceArguments {
    /// `--indel-size-to-eliminate-in-ref-model`.
    pub indel_informative_depth_indel_size: usize,
    /// `--reference-model-deletion-quality`.
    pub ref_model_deletion_quality: u8,
    /// `!--dont-use-soft-clipped-bases`.
    pub use_soft_clipped_bases: bool,
    /// `flowBasedModel`: a deletion takes the quality of the base after it when that base is the
    /// reference's (an hmer deletion, taken as left aligned), and one below the threshold is
    /// skipped like a base.
    pub flow_based_model: bool,
}

impl Default for RefConfidenceArguments {
    fn default() -> Self {
        RefConfidenceArguments {
            indel_informative_depth_indel_size: 10,
            ref_model_deletion_quality: 30,
            use_soft_clipped_bases: true,
            flow_based_model: false,
        }
    }
}

/// The span of a region, base by base, with the reads over it.
struct Bases<'a> {
    /// The reference haplotype's, which span the region's padded span.
    ref_bases: &'a [u8],
    /// Where the span starts among them.
    ref_start: usize,
    span: &'a SimpleInterval,
    /// The call that starts at each base of the span, which takes its place: such a base is not
    /// examined.
    calls: Vec<Option<&'a VariantContext>>,
    /// The likelihoods' evidence, by coordinate.
    reads: Vec<&'a BamRecord>,
    /// Whether [`is_mismatch`] takes each of `ref_bases` for a match of itself.
    plain: bool,
}

impl<'a> Bases<'a> {
    fn new(
        ref_bases: &'a [u8],
        span: &'a SimpleInterval,
        padded_start: i32,
        evidence: Vec<&'a BamRecord>,
        variant_calls: &'a [VariantContext],
    ) -> Self {
        // Sorted as references, not copies: the same stable sort with the same comparator.
        let mut reads = evidence;
        reads.sort_by(|a, b| read_utils::compare_read_coordinate(a, b));
        let starting_at = |position| {
            overlapping_variant_context(&span.contig, position, variant_calls)
                .filter(|call| call.start == i64::from(position))
        };
        Bases {
            ref_bases,
            ref_start: (span.start - padded_start) as usize,
            span,
            calls: (span.start..=span.end).map(starting_at).collect(),
            reads,
            plain: !ref_bases.iter().any(|&base| is_mismatch(base, base)),
        }
    }
}

/// `calculateRefConfidence(refHaplotype, ..., activeRegion, readLikelihoods, ploidyModel,
/// variantCalls)` for the one sample, the hom-ref bases left [`RefSites`]: `ref_bases` are the
/// reference haplotype's, which span the region's padded span starting at `padded_start`;
/// `evidence` is the likelihoods' evidence.
#[allow(clippy::too_many_arguments)]
pub fn calculate_ref_confidence_records(
    ref_bases: &[u8],
    span: &SimpleInterval,
    padded_start: i32,
    evidence: Vec<&BamRecord>,
    sample: &str,
    ploidy: usize,
    variant_calls: &[VariantContext],
    arguments: &RefConfidenceArguments,
    population: Option<&crate::population_priors::PopulationPriors>,
) -> Result<Vec<RefRecord>, EngineError> {
    let bases = Bases::new(ref_bases, span, padded_start, evidence, variant_calls);
    let (depths, mut sums) = ref_vs_any(&bases, ploidy, arguments)?;
    let sums = depths.iter().zip(sums.chunks_exact_mut(ploidy + 2));

    let mut memo = Memo::new();
    let mut results = Vec::new();
    // The sites since the last call.
    let mut open: Option<RefSites> = None;
    for ((at, call), (depths, sums)) in bases.calls.iter().enumerate().zip(sums) {
        if let Some(call) = *call {
            results.extend(open.take().map(RefRecord::Sites));
            results.push(RefRecord::Call(match population {
                Some(priors) => priors.apply(call)?,
                None => call.clone(),
            }));
            continue;
        }
        let run = open.get_or_insert_with(|| {
            let most = population.map_or(bases.calls.len() - at, |_| 1);
            RefSites {
                contig: span.contig.clone(),
                start: i64::from(span.start) + at as i64,
                sample: sample.to_string(),
                ploidy,
                sites: Vec::with_capacity(most),
                pls: Vec::with_capacity(most * (ploidy + 1)),
            }
        });
        let ref_base = ref_bases[bases.ref_start + at];
        let site = ref_site(
            ploidy,
            ref_base,
            depths,
            &mut sums[..=ploidy],
            &mut memo,
            &mut run.pls,
        )?;
        run.sites.push(site);
        if let Some(priors) = population {
            let record = run.records().next().expect("the one site");
            results.push(RefRecord::Call(priors.apply(&record)?));
            open = None;
        }
    }
    results.extend(open.map(RefRecord::Sites));
    Ok(results)
}

/// [`calculate_ref_confidence_records`] under `SomaticReferenceConfidenceModel`, at Mutect2's
/// ploidy of two.
pub fn calculate_somatic_ref_confidence(
    ref_bases: &[u8],
    span: &SimpleInterval,
    padded_start: i32,
    evidence: Vec<&BamRecord>,
    sample: &str,
    variant_calls: &[VariantContext],
    somatic: &SomaticRefConfidence,
) -> Result<Vec<VariantContext>, EngineError> {
    let bases = Bases::new(ref_bases, span, padded_start, evidence, variant_calls);
    // `calcGenotypeLikelihoodsOfRefVsAny`, somatic: a base at or under the threshold is skipped
    // unless it is a deletion, and a deletion counts at `DELETION_QUAL`.
    let mut pileups = vec![(0i32, Vec::new()); bases.calls.len()];
    for &read in &bases.reads {
        elements_of(read, (span.start, span.end), |position, element| {
            if !element.is_deletion() && (element.qual() as i8) <= (BASE_QUAL_THRESHOLD as i8) {
                return;
            }
            let at = (position - span.start) as usize;
            let (ref_depth, alt_quals) = &mut pileups[at];
            if element.base() != ref_bases[bases.ref_start + at] || element.is_deletion() {
                alt_quals.push(element.qual());
            } else {
                *ref_depth += 1;
            }
        })
        .map_err(malformed)?;
    }
    let sites = (bases.calls.iter()).zip(pileups).enumerate();
    sites
        .map(|(at, (call, (ref_depth, alt_quals)))| match call {
            Some(call) => Ok((*call).clone()),
            None => somatic_reference_confidence_context(
                ref_bases[bases.ref_start + at],
                sample,
                ref_depth,
                &alt_quals,
                &span.contig,
                span.start + at as i32,
                somatic,
            ),
        })
        .collect()
}

fn malformed(read: MalformedRead) -> EngineError {
    runtime(format!("{:?}", ReadStateError::Malformed(read)))
}

fn runtime(message: String) -> EngineError {
    EngineError::Runtime {
        class: "IllegalStateException".to_string(),
        message,
    }
}

/// `GATKVariantContextUtils.getOverlappingVariantContext`: of the calls overlapping the base, the
/// one starting last.
fn overlapping_variant_context<'v>(
    contig: &str,
    position: i32,
    calls: &'v [VariantContext],
) -> Option<&'v VariantContext> {
    let mut overlaps: Option<&VariantContext> = None;
    for vc in calls {
        let position = i64::from(position);
        if vc.contig == contig
            && vc.start <= position
            && position <= vc.stop
            && overlaps.is_none_or(|o| vc.start > o.start)
        {
            overlaps = Some(vc);
        }
    }
    overlaps
}

/// `makeReferenceConfidenceVariantContext`, without priors, of a base whose reads add up to these
/// depths and likelihoods. Its PLs go to the end of `pls`.
fn ref_site(
    ploidy: usize,
    ref_base: u8,
    depths: &Depths,
    likelihoods: &mut [f64],
    memo: &mut Memo,
    pls: &mut Vec<i32>,
) -> Result<RefSite, EngineError> {
    if !std::mem::replace(&mut memo.is_base[usize::from(ref_base)], true) {
        Allele::create(&[ref_base], true).map_err(|e| runtime(e.to_string()))?;
    }

    // `doIndelRefConfCalc`: the SNP likelihoods capped by the hom-ref one, against the indel
    // likelihoods of the informative reads, and the less confident of the two.
    let hom_ref = likelihoods[0];
    for l in likelihoods.iter_mut() {
        *l = l.min(hom_ref);
    }
    let capped = &*likelihoods;
    let informative = depths.informative.min(MAX_N_INDEL_INFORMATIVE_READS);
    let (indel, indel_gq) = memo.indel[informative].get_or_insert_with(|| {
        let indel = indel_likelihoods(ploidy, informative);
        let gq = gq_log10_from_likelihoods(0, &indel);
        (indel, gq)
    });
    let worst = if *indel_gq > gq_log10_from_likelihoods(0, capped) {
        &indel[..]
    } else {
        capped
    };
    let from = pls.len();
    pls.extend(each_pl(worst));
    Ok(RefSite {
        ref_base,
        ref_depth: depths.reference,
        non_ref_depth: depths.non_ref,
        gq: calculate_gq_from_pls(&pls[from..])?,
    })
}

/// `makeReferenceConfidenceVariantContext` under `SomaticReferenceConfidenceModel`: the depths and
/// the somatic log odds of the alternate reads, written as `TLOD`, and no likelihoods at all, since
/// the somatic model's `doIndelRefConfCalc` does nothing and so sets no GQ or PL.
fn somatic_reference_confidence_context(
    ref_base: u8,
    sample: &str,
    ref_depth: i32,
    alt_quals: &[u8],
    contig: &str,
    position: i32,
    somatic: &SomaticRefConfidence,
) -> Result<VariantContext, EngineError> {
    let log_odds = gatk_engine::mutect_engine::log_likelihood_ratio_with_prior(
        ref_depth,
        alt_quals,
        1,
        somatic.af_prior,
    );
    let non_ref_depth = alt_quals.len() as i32;

    let ref_allele = Allele::create(&[ref_base], true).map_err(|e| runtime(e.to_string()))?;
    let non_ref = Allele::from_str("<NON_REF>", false).expect("a symbolic allele");
    let mut vc = VariantContext::new(
        contig,
        i64::from(position),
        vec![ref_allele.clone(), non_ref],
    );
    vc.stop = i64::from(position);
    let mut genotype = Genotype::new(sample, vec![ref_allele; 2]);
    genotype.ad = Some(vec![ref_depth, non_ref_depth]);
    genotype.dp = Some(ref_depth + non_ref_depth);
    // `addGenotypeData`: `MathUtils.logToLog10(lods.get(NON_REF))`.
    genotype.extended.push((
        "TLOD".to_string(),
        htsjdk_vcf::variant::Value::Double(log_odds * jmath::math::log10(std::f64::consts::E)),
    ));
    vc.genotypes = GenotypesContext::new(vec![genotype]);
    Ok(vc)
}

/// What every base of one `calculateRefConfidence` call shares: `getIndelPLs` per read count, made
/// once.
struct Memo {
    // Per informative read count, `getIndelPLs` and its GQ.
    indel: Vec<Option<(Vec<f64>, f64)>>,
    /// The bytes `Allele.create` took as a reference base.
    is_base: [bool; 256],
}

impl Memo {
    fn new() -> Self {
        Memo {
            indel: vec![None; MAX_N_INDEL_INFORMATIVE_READS + 1],
            is_base: [false; 256],
        }
    }
}

/// What a read adds to the sums of a locus in `calcGenotypeLikelihoodsOfRefVsAny`.
///
/// The sums are the likelihoods of the `ploidy + 1` genotypes and, last, a count of the reads. A
/// read adds `refLikelihood + log10(ploidy)` to hom-ref, `approximateLog10SumLog10(refLikelihood +
/// log10(j), nonRefLikelihood + log10(i))` to each mixed genotype and `nonRefLikelihood +
/// log10(ploidy)` to hom-non-ref, all times its weight. Those depend on the quality and on whether
/// it is an alternate only, so each is computed once, by the reference's own expressions.
#[derive(Clone)]
pub(crate) struct RefVsAnyTerms {
    /// How many sums a locus has.
    pub(crate) width: usize,
    log10_ploidy: f64,
    /// A row of terms for each quality, with the reference's base and with another.
    rows: Vec<f64>,
    /// The same but for the qualities that do not count, whose rows add nothing.
    rows_of_runs: Vec<f64>,
}

/// What an alternate adds to the count of a locus' reads, beside the one of any read: so one number
/// holds both depths, exactly, up to as many reads.
const ALTERNATE: i64 = 1 << 26;

impl RefVsAnyTerms {
    /// The bases that count are those of a quality above `threshold`, compared as Java compares its
    /// bytes.
    pub(crate) fn new(ploidy: usize, threshold: u8, alt_weight: f64) -> Self {
        use jmath::math::log10;
        let width = ploidy + 2;
        let (log10_ploidy, log10_one_third) = (log10(ploidy as f64), -log10(3.0));
        let mut rows = vec![0.0; 512 * width];
        for (number, row) in rows.chunks_exact_mut(width).enumerate() {
            let (qual, is_alt) = ((number / 2) as u8, number % 2 == 1);
            let right = qual_to_prob_log10(qual);
            let wrong = f64::from(qual) * -0.1 + log10_one_third;
            let (reference, non_ref, weight) = if is_alt {
                (wrong, right, alt_weight)
            } else {
                (right, wrong, 1.0)
            };
            row[0] = weight * (reference + log10_ploidy);
            row[ploidy] = weight * (non_ref + log10_ploidy);
            for (i, term) in row.iter_mut().enumerate().take(ploidy).skip(1) {
                let of_ref = reference + log10((ploidy - i) as f64);
                let of_alt = non_ref + log10(i as f64);
                *term = weight * approximate_log10_sum_log10(of_ref, of_alt);
            }
            row[ploidy + 1] = (1 + i64::from(is_alt) * ALTERNATE) as f64;
        }
        let mut rows_of_runs = rows.clone();
        for (qual, rows) in (0..=u8::MAX).zip(rows_of_runs.chunks_exact_mut(2 * width)) {
            if (qual as i8) <= (threshold as i8) {
                rows.fill(0.0);
            }
        }
        RefVsAnyTerms {
            width,
            log10_ploidy,
            rows,
            rows_of_runs,
        }
    }

    /// Adds a read that counts to the sums of a locus.
    pub(crate) fn add(&self, sums: &mut [f64], qual: u8, is_alt: bool) {
        let row = 2 * usize::from(qual) + usize::from(is_alt);
        for (sum, term) in sums.iter_mut().zip(&self.rows[row * self.width..]) {
            *sum += term;
        }
    }

    /// Adds those bases of a run that count to `sums`, which begin with those of its first locus.
    pub(crate) fn add_run(&self, sums: &mut [f64], run: &Run<'_>, ref_bases: &[u8]) {
        /// Where the compiler knows `width` it needs no loop over the terms.
        #[inline(always)]
        fn add(sums: &mut [f64], rows: &[f64], width: usize, run: &Run<'_>, ref_bases: &[u8]) {
            let bases = run.bases.iter().zip(run.quals).zip(ref_bases);
            for (sums, ((base, qual), ref_base)) in sums.chunks_exact_mut(width).zip(bases) {
                let row = 2 * usize::from(*qual) + usize::from(base != ref_base);
                for (sum, term) in sums.iter_mut().zip(&rows[row * width..][..width]) {
                    *sum += term;
                }
            }
        }
        match self.width {
            // Diploid.
            4 => add(sums, &self.rows_of_runs, 4, run, ref_bases),
            width => add(sums, &self.rows_of_runs, width, run, ref_bases),
        }
    }

    /// Takes `log10(ploidy)` off a locus' likelihoods for each of its reads, which every term they
    /// added holds, and gives its depths: the reads with the reference's base, and the alternates.
    pub(crate) fn take_ploidy_off(&self, sums: &mut [f64]) -> (i32, i32) {
        let (count, likelihoods) = sums.split_last_mut().expect("the count");
        let (reads, alternates) = (*count as i64 % ALTERNATE, *count as i64 / ALTERNATE);
        let denominator = reads as f64 * self.log10_ploidy;
        for value in likelihoods {
            *value -= denominator;
        }
        ((reads - alternates) as i32, alternates as i32)
    }
}

/// The [`RefVsAnyTerms`] of the reference model, made once for each ploidy.
fn terms_of(ploidy: usize) -> Arc<RefVsAnyTerms> {
    static MADE: Mutex<BTreeMap<usize, Arc<RefVsAnyTerms>>> = Mutex::new(BTreeMap::new());
    let mut made = MADE.lock().expect("nothing panics under the lock");
    let terms = || Arc::new(RefVsAnyTerms::new(ploidy, BASE_QUAL_THRESHOLD, 1.0));
    made.entry(ploidy).or_insert_with(terms).clone()
}

/// What the reads over a base add up to there, beside its likelihoods.
#[derive(Debug, Clone, Default, PartialEq)]
struct Depths {
    reference: i32,
    non_ref: i32,
    /// Those with no plausible indel there, up to one past the cap.
    informative: usize,
}

/// `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, BASE_QUAL_THRESHOLD, null, true)`
/// and `calcNReadsWithNoPlausibleIndelsReads(pileup, ...)` of each base of the span: its depths,
/// and its sums, the `ploidy + 1` likelihoods first.
fn ref_vs_any(
    bases: &Bases<'_>,
    ploidy: usize,
    arguments: &RefConfidenceArguments,
) -> Result<(Vec<Depths>, Vec<f64>), EngineError> {
    let terms = &*terms_of(ploidy);
    let mut adding = RefVsAny {
        bases,
        arguments,
        terms,
        informative: vec![0; bases.calls.len()],
        sums: vec![0.0; bases.calls.len() * terms.width],
        room: Default::default(),
    };
    for &read in &bases.reads {
        adding.add(read)?;
    }
    let mut sums = adding.sums;
    let loci = sums.chunks_exact_mut(terms.width).zip(adding.informative);
    let depths = loci.zip(&bases.calls).map(|((sums, informative), call)| {
        if call.is_some() {
            sums.fill(0.0);
            return Depths::default();
        }
        let (reference, non_ref) = terms.take_ploidy_off(sums);
        Depths {
            reference,
            non_ref,
            informative: usize::from(informative).min(MAX_N_INDEL_INFORMATIVE_READS + 1),
        }
    });
    let depths = depths.collect();
    Ok((depths, sums))
}

/// The sums of a span's bases while its reads are added.
struct RefVsAny<'b, 'a> {
    bases: &'b Bases<'a>,
    arguments: &'b RefConfidenceArguments,
    terms: &'b RefVsAnyTerms,
    /// By base, the reads with no plausible indel there. Past the cap it is only known to be past.
    informative: Vec<u8>,
    /// By base, its likelihoods and the count of its reads. Those under a call are not looked at.
    sums: Vec<f64>,
    /// Room for the next read's [`informative_bases`].
    room: (Vec<bool>, Vec<i32>),
}

impl<'a> RefVsAny<'_, 'a> {
    fn add(&mut self, read: &'a BamRecord) -> Result<(), EngineError> {
        // Each made once, for the first base that asks.
        let mut informative = None;
        let mut soft_clips = None;
        let span = self.bases.span;
        pieces_of(read, (span.start, span.end), |piece| match piece {
            Piece::Run(run) if self.arguments.use_soft_clipped_bases => {
                self.add_run(&run, &mut informative);
            }
            Piece::Run(run) => (0..run.bases.len()).for_each(|at| {
                let (position, element) = run.element(at);
                self.add_one(position, &element, &mut informative, &mut soft_clips);
            }),
            Piece::One(position, element) => {
                self.add_one(position, &element, &mut informative, &mut soft_clips);
            }
        })
        .map_err(malformed)?;
        if let Some(bits) = informative {
            self.room.0 = bits;
        }
        match soft_clips {
            Some(Err(error)) => Err(error),
            _ => Ok(()),
        }
    }

    /// Whether the base `at` still asks a read if it has no plausible indel there: one read past
    /// the cap, no more are asked.
    fn asks(&self, at: usize) -> bool {
        self.bases.calls[at].is_none()
            && usize::from(self.informative[at]) <= MAX_N_INDEL_INFORMATIVE_READS
    }

    fn add_run(&mut self, run: &Run<'a>, informative: &mut Option<Vec<bool>>) {
        let at = (run.locus - self.bases.span.start) as usize;
        let loci = at..at + run.bases.len();
        let offset = cigar_modified_offset(&run.first);
        if informative.is_none() {
            let first = loci.clone().find(|&at| self.asks(at));
            *informative = first
                .map(|first| self.informative_bases(run.first.read, offset + first - at, first));
        }
        // A base that no longer asks is past the cap already.
        let bits = informative.as_ref().and_then(|bits| bits.get(offset..));
        let counts = self.informative[loci.clone()].iter_mut();
        for (count, bit) in counts.zip(bits.unwrap_or_default()) {
            *count = count.saturating_add(u8::from(*bit));
        }
        let sums = &mut self.sums[at * self.terms.width..];
        let ref_bases = &self.bases.ref_bases[self.bases.ref_start + at..];
        (self.terms).add_run(sums, run, &ref_bases[..run.bases.len()]);
    }

    fn add_one(
        &mut self,
        position: i32,
        element: &PileupElement<'a>,
        informative: &mut Option<Vec<bool>>,
        soft_clips: &mut Option<Result<(i32, i32), EngineError>>,
    ) {
        let (bases, arguments, read) = (self.bases, self.arguments, element.read);
        let at = (position - bases.span.start) as usize;
        if bases.calls[at].is_some() {
            return;
        }
        let ref_base = bases.ref_bases[bases.ref_start + at];
        if self.asks(at)
            && !element.is_before_deletion_start()
            && !element.is_before_insertion()
            && !element.is_deletion()
        {
            let offset = cigar_modified_offset(element);
            let bits = informative.get_or_insert_with(|| self.informative_bases(read, offset, at));
            self.informative[at] += u8::from(bits.get(offset).copied().unwrap_or(false));
        }

        let qual = if element.is_deletion() {
            // `getDeletionQuality(p, refBase, true)`.
            let next = (element.offset + 1) as usize;
            if arguments.flow_based_model && read.read_bases[next] == ref_base {
                read.base_qualities[next]
            } else {
                arguments.ref_model_deletion_quality
            }
        } else {
            element.qual()
        };
        if (qual as i8) <= (BASE_QUAL_THRESHOLD as i8)
            && (arguments.flow_based_model || !element.is_deletion())
        {
            return;
        }
        if !arguments.use_soft_clipped_bases {
            match soft_clips.get_or_insert_with(|| original_soft_clips(read)) {
                Ok((start, end)) if *start <= position && position <= *end => {}
                _ => return,
            }
        }
        // `isAltAfterAssembly`.
        let is_alt = element.base() != ref_base || element.is_deletion();
        let sums = &mut self.sums[at * self.terms.width..][..self.terms.width];
        self.terms.add(sums, qual, is_alt);
    }

    /// [`informative_bases`] of a read whose base `offset` lies on the base `at`, which asks.
    fn informative_bases(&mut self, read: &BamRecord, offset: usize, at: usize) -> Vec<bool> {
        let (bases, size) = (
            self.bases,
            self.arguments.indel_informative_depth_indel_size,
        );
        let reference = (bases.ref_bases, bases.plain);
        let mut bits = std::mem::take(&mut self.room.0);
        let room = (&mut bits, &mut self.room.1);
        informative_bases(read, offset, reference, bases.ref_start + at, size, room);
        bits
    }
}

/// `getOriginalSoftStart` and `getOriginalSoftEnd`: the `os` and `oe` tags finalization wrote.
fn original_soft_clips(read: &BamRecord) -> Result<(i32, i32), EngineError> {
    let clip = |tag, name| match read.tags.find(Tag::new(tag)).as_deref() {
        Some(TagValue::Int(value)) => Ok(*value as i32),
        _ => Err(EngineError::Runtime {
            class: "GATKException".to_string(),
            message: format!("Attempt to read soft clip {name} that was not saved"),
        }),
    };
    Ok((clip(b"os", "start")?, clip(b"oe", "end")?))
}

/// `getIndelPLs(ploidy, n)`, as log10 likelihoods: none informative is all zeros, otherwise each
/// read contributes the no-indel likelihood to hom-ref and a mixture to every other genotype.
fn indel_likelihoods(ploidy: usize, informative: usize) -> Vec<f64> {
    let mut likelihoods = vec![0.0; ploidy + 1];
    if informative == 0 {
        return likelihoods;
    }
    let no_indel = qual_to_prob_log10(INDEL_QUAL);
    let indel = f64::from(INDEL_QUAL) / -10.0;
    let denominator = -jmath::math::log10(ploidy as f64);
    let n = informative as f64;
    likelihoods[0] = n * no_indel;
    for (alt_count, slot) in likelihoods.iter_mut().enumerate().skip(1) {
        let reference = no_indel + jmath::math::log10((ploidy - alt_count) as f64);
        let alternate = indel + jmath::math::log10(alt_count as f64);
        *slot = n * (approximate_log10_sum_log10(reference, alternate) + denominator);
    }
    likelihoods
}

/// `getCigarModifiedOffset`: the offset counting the bases of every element before the current
/// one that consumes the reference or is a soft clip, insertions left out.
fn cigar_modified_offset(element: &PileupElement<'_>) -> usize {
    let counts = |op: Op| op.consumes_reference_bases() || op == Op::S;
    let mut offset = if counts(element.current_cigar_element.op) {
        element.offset_in_current_cigar as usize
    } else {
        0
    };
    for e in element
        .read
        .cigar
        .elements
        .iter()
        .take(element.current_cigar_offset as usize)
    {
        if counts(e.op) {
            offset += e.length as usize;
        }
    }
    offset
}

/// `Nucleotide`'s one-bit-per-base mask: the four bases, the IUPAC codes as their unions, and
/// zero for anything else.
fn nucleotide_mask(base: u8) -> u8 {
    NUCLEOTIDE_MASKS[usize::from(base)]
}

/// [`nucleotide_mask`] of every byte, built once at compile time.
const NUCLEOTIDE_MASKS: [u8; 256] = {
    let mut table = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = nucleotide_mask_of(i as u8);
        i += 1;
    }
    table
};

const fn nucleotide_mask_of(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101,
        b'Y' => 0b1010,
        b'S' => 0b0110,
        b'W' => 0b1001,
        b'K' => 0b1100,
        b'M' => 0b0011,
        b'B' => 0b1110,
        b'D' => 0b1101,
        b'H' => 0b1011,
        b'V' => 0b0111,
        b'N' => 0b1111,
        _ => 0,
    }
}

/// `isMismatchAndNotAnAlignmentGap`.
fn is_mismatch(read_base: u8, ref_base: u8) -> bool {
    nucleotide_mask(read_base) & nucleotide_mask(ref_base) == 0 && read_base != GAP_CHARACTER
}

/// `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne`: the read untouched when it has no
/// indel; otherwise an array as long as its reference bases and soft clips, deletions as gaps of
/// quality zero, insertions and soft clips skipped.
fn aligned_one_to_one(read: &BamRecord) -> (Cow<'_, [u8]>, Cow<'_, [u8]>) {
    let elements = &read.cigar.elements;
    if !elements.iter().any(|e| matches!(e.op, Op::I | Op::D)) {
        return (
            Cow::Borrowed(&read.read_bases),
            Cow::Borrowed(&read.base_qualities),
        );
    }
    let length: usize = elements
        .iter()
        .filter(|e| e.op.consumes_reference_bases() || e.op == Op::S)
        .map(|e| e.length as usize)
        .sum();
    let mut bases = vec![0u8; length];
    let mut quals = vec![0u8; length];
    let mut literal = 0usize;
    let mut padded = 0usize;
    for e in elements {
        let n = e.length as usize;
        if e.op.consumes_read_bases() {
            if e.op.consumes_reference_bases() {
                bases[padded..padded + n].copy_from_slice(&read.read_bases[literal..literal + n]);
                quals[padded..padded + n]
                    .copy_from_slice(&read.base_qualities[literal..literal + n]);
                padded += n;
            }
            literal += n;
        } else if e.op.consumes_reference_bases() {
            for _ in 0..n {
                bases[padded] = GAP_CHARACTER;
                quals[padded] = 0;
                padded += 1;
            }
        }
    }
    (Cow::Owned(bases), Cow::Owned(quals))
}

/// `readHasNoPlausibleIdealsOfSize`'s bitset, computed at `read_start` against the reference from
/// `ref_start`: true where no indel of up to `max_indel_size` bases explains the read better than
/// its alignment. Past its end all are false.
///
/// `plain` is [`Bases::plain`] of `ref_bases`. The bits go into `bits`; `baseline` is room.
fn informative_bases(
    read: &BamRecord,
    read_start: usize,
    (ref_bases, plain): (&[u8], bool),
    ref_start: usize,
    max_indel_size: usize,
    (bits, baseline): (&mut Vec<bool>, &mut Vec<i32>),
) {
    bits.clear();
    let read_length = read.read_bases.len();
    if read_length < read_start + max_indel_size || ref_bases.len() < ref_start + max_indel_size {
        return;
    }
    let (bases, quals) = aligned_one_to_one(read);
    if bases.len() <= read_start + max_indel_size {
        return;
    }
    let reference_shorter = bases.len() > ref_bases.len() - ref_start + read_start;
    let last = if reference_shorter {
        ref_bases.len() - ref_start + read_start + 1 - max_indel_size
    } else {
        bases.len() - max_indel_size
    };
    let past_break = read_length - max_indel_size + 1;

    let aligned = (&bases[read_start..], &quals[read_start..]);
    let reference = &ref_bases[ref_start..];
    baseline_mismatch_qualities(aligned, reference, plain, baseline);
    // True where an indel is plausible, until all of them are flipped.
    bits.resize(bases.len(), false);
    let marked = last.min(past_break);
    for indel_size in 1..=max_indel_size {
        for (read_shift, ref_shift) in [(0, indel_size), (indel_size, 0)] {
            let marked = &mut bits[read_start.min(marked)..marked];
            traverse_for_indel_mismatches(
                marked, aligned, reference, baseline, read_shift, ref_shift,
            );
        }
    }
    for bit in &mut bits[..marked] {
        *bit = !*bit;
    }
    if last < past_break && reference_shorter {
        bits[last - 1] = false;
    }
}

/// `calculateBaselineMMQualities`: from each position on, the summed quality of the mismatches
/// against the reference.
fn baseline_mismatch_qualities(
    (bases, quals): (&[u8], &[u8]),
    reference: &[u8],
    plain: bool,
    results: &mut Vec<i32>,
) {
    const TOGETHER: usize = 16;
    let n = bases.len().min(reference.len());
    // Every one is written below.
    results.resize(n, 0);
    let mut sum = 0i32;
    let blocks = (results.rchunks_mut(TOGETHER))
        .zip(
            bases[..n]
                .rchunks(TOGETHER)
                .zip(quals[..n].rchunks(TOGETHER)),
        )
        .zip(reference[..n].rchunks(TOGETHER));
    for ((results, (bases, quals)), reference) in blocks {
        // Most reads are the reference but for a base or two.
        if plain && bases == reference {
            results.fill(sum);
            continue;
        }
        let bases = bases.iter().zip(quals).zip(reference);
        for (result, ((&base, &qual), &ref_base)) in results.iter_mut().zip(bases).rev() {
            if is_mismatch(base, ref_base) {
                sum += i32::from(qual as i8);
            }
            *result = sum;
        }
    }
}

/// `traverseEndOfReadForIndelMismatches`: walking back from the end of the read with an insertion
/// of `read_shift` bases assumed, or a deletion of `ref_shift`, mark each base where the indel costs
/// no more than the alignment. The bases past `marked` are walked over, and none of them is marked.
fn traverse_for_indel_mismatches(
    marked: &mut [bool],
    (bases, quals): (&[u8], &[u8]),
    reference: &[u8],
    baseline: &[i32],
    read_shift: usize,
    ref_shift: usize,
) {
    let count =
        (bases.len().saturating_sub(read_shift)).min(reference.len().saturating_sub(ref_shift));
    let mut quality_sum = 0i32;
    let shifted = (bases[read_shift.min(bases.len())..].iter())
        .zip(&quals[read_shift.min(quals.len())..])
        .zip(&reference[ref_shift.min(reference.len())..]);
    for (site, ((&base, &qual), &ref_base)) in shifted.take(count).enumerate().rev() {
        if is_mismatch(base, ref_base) {
            quality_sum += i32::from(qual as i8);
            if quality_sum > baseline[0] {
                break;
            }
        }
        if let Some(mark) = marked.get_mut(site) {
            if bases[site] != GAP_CHARACTER && baseline[site] >= quality_sum {
                *mark = true;
            }
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use gatk_engine::java_random::JavaRandom;
    use gatk_engine::locus_iterator::{contexts, AlignmentContext, LocusIteratorOptions};
    use gatk_engine::read_states::{DownsamplingInfo, ReadStateManager};
    use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
    use htsjdk_bam::tag::Tags;
    use std::collections::HashMap;

    /// `chr1`, and a read group for each of the samples, of its name.
    pub(crate) fn header(samples: &[&str]) -> SamHeader {
        let mut header = SamHeader::default();
        header.sequences.push(SequenceRecord::new("chr1", 10_000));
        for sample in samples {
            let mut group = ReadGroup::new(sample);
            group.attributes.set("SM", sample);
            header.read_groups.push(group);
        }
        header
    }

    pub(crate) fn random_bases(random: &mut JavaRandom, length: usize) -> Vec<u8> {
        (0..length)
            .map(|_| b"ACGT"[random.next_int_bound(4) as usize])
            .collect()
    }

    /// Reads by start, each of one of the samples: the reference's bases but for one here and
    /// there and one that half of the reads share at every third, with indels, soft clips,
    /// qualities around every threshold, mates that overlap and adaptors inside.
    pub(crate) fn random_reads(
        random: &mut JavaRandom,
        reference: &[u8],
        samples: &[&str],
        count: usize,
    ) -> Vec<BamRecord> {
        let mut pick = |bound: usize| random.next_int_bound(bound as i32) as usize;
        let mut reads = Vec::with_capacity(count);
        for i in 0..count {
            let mut cigar = ["", "", "4S"][pick(3)].to_string();
            for between in 0..1 + pick(4) {
                if between > 0 {
                    cigar += ["1I", "2D", "4I", "7D"][pick(4)];
                }
                cigar += &format!("{}M", 5 + pick(30));
            }
            cigar += ["", "", "3S"][pick(3)];
            let cigar = htsjdk_bam::text_parse::parse_cigar(&cigar).expect("a cigar");
            let span: usize = (cigar.elements.iter())
                .filter(|e| e.op.consumes_reference_bases())
                .map(|e| e.length as usize)
                .sum();
            let first = pick(reference.len() - span);
            let mut at = first;
            let mut bases = Vec::new();
            for element in &cigar.elements {
                let aligned = element.op.consumes_reference_bases();
                for offset in 0..element.length as usize {
                    if element.op.consumes_read_bases() {
                        let position = at + offset;
                        bases.push(if !aligned || pick(15) == 0 {
                            b"ACGTN"[pick(5)]
                        } else if position % 3 == 0 && pick(2) == 0 {
                            b"ACGT"[position % 4]
                        } else {
                            reference[position]
                        });
                    }
                }
                if aligned {
                    at += element.length as usize;
                }
            }
            let start = first as i32 + 1;
            // Its flags, its mate's start and the fragment's length: reverse and forward with an
            // adaptor inside, forward with a mate that overlaps it, and unpaired.
            let (flags, mate, fragment) = match pick(4) {
                0 => (0x1 | 0x2 | 0x10, start + 1 + pick(20) as i32, -60),
                1 => (0x1 | 0x2 | 0x20, start + 1, 20 + pick(60) as i32),
                2 => (0x1 | 0x2 | 0x20, start + 1 + pick(60) as i32, 300),
                _ => (0, 0, 0),
            };
            let mut tags = Tags::new();
            let sample = samples[pick(samples.len())];
            tags.insert(Tag::new(b"RG"), TagValue::Str(sample.to_string()));
            tags.insert(
                Tag::new(b"os"),
                TagValue::Int((start + pick(9) as i32).into()),
            );
            tags.insert(
                Tag::new(b"oe"),
                TagValue::Int((start + span as i32 - 1 - pick(9) as i32).into()),
            );
            reads.push(BamRecord {
                read_name: format!("r{i}"),
                reference_index: 0,
                alignment_start: start,
                mapping_quality: 60,
                flags,
                mate_reference_index: 0,
                mate_alignment_start: mate,
                inferred_insert_size: fragment,
                base_qualities: (0..bases.len())
                    .map(|_| [2, 6, 7, 10, 11, 25, 29, 37][pick(8)])
                    .collect(),
                read_bases: bases,
                cigar,
                tags,
            });
        }
        reads.sort_by_key(|read| read.alignment_start);
        reads
    }

    /// The pileups of the reads, deletions in and `N`s out, by position.
    pub(crate) fn pileups<'a>(
        reads: impl IntoIterator<Item = &'a BamRecord>,
        samples: &[&str],
        header: &SamHeader,
    ) -> HashMap<i32, AlignmentContext<'a>> {
        let samples: Vec<Option<String>> = samples.iter().map(|s| Some(s.to_string())).collect();
        let options = LocusIteratorOptions {
            include_deletions: true,
            include_ns: false,
        };
        let states = ReadStateManager::new(samples.clone(), DownsamplingInfo::NONE).unwrap();
        let contexts = contexts(reads, samples, header, options, states).unwrap();
        contexts.into_iter().map(|c| (c.position, c)).collect()
    }

    /// [`super::informative_bases`] as the reference has it: a `BitSet`, set and grown a bit at a time.
    mod java {
        use super::super::{aligned_one_to_one, is_mismatch, BamRecord, GAP_CHARACTER};

        /// The bitset of `readHasNoPlausibleIdealsOfSize`, computed at `read_start` against the reference from
        /// `ref_start`: true where no indel of up to `max_indel_size` bases explains the read better than
        /// its alignment.
        pub fn informative_bases(
            read: &BamRecord,
            read_start: usize,
            ref_bases: &[u8],
            ref_start: usize,
            max_indel_size: usize,
        ) -> Vec<bool> {
            let read_length = read.read_bases.len();
            let mut bits = vec![false; read_length.max(1)];
            let mut set = |bits: &mut Vec<bool>, index: usize, value: bool| {
                if index >= bits.len() {
                    bits.resize(index + 1, false);
                }
                bits[index] = value;
            };
            if read_length as i64 - (read_start as i64) < max_indel_size as i64
                || ref_bases.len() as i64 - (ref_start as i64) < max_indel_size as i64
            {
                return bits;
            }
            let secondary_break = read_length as i64 - max_indel_size as i64;
            let (bases, quals) = aligned_one_to_one(read);
            if bases.len() as i64 - read_start as i64 <= max_indel_size as i64 {
                return bits;
            }
            let (last, reference_shorter) =
                if bases.len() < ref_bases.len() - ref_start + read_start + 1 {
                    (bases.len() as i64 - max_indel_size as i64, false)
                } else {
                    (
                        ref_bases.len() as i64 - ref_start as i64 + read_start as i64
                            - max_indel_size as i64
                            + 1,
                        true,
                    )
                };
            let baseline =
                baseline_mismatch_qualities(&bases, &quals, read_start, ref_bases, ref_start);
            for indel_size in 1..=max_indel_size {
                for insertion in [false, true] {
                    traverse_for_indel_mismatches(
                        &mut bits,
                        &mut set,
                        read_start,
                        &bases,
                        &quals,
                        last,
                        secondary_break,
                        ref_start,
                        ref_bases,
                        &baseline,
                        indel_size,
                        insertion,
                    );
                }
            }
            let flip_to = if last <= secondary_break {
                last
            } else {
                secondary_break + 1
            };
            for index in 0..flip_to.max(0) as usize {
                let current = bits.get(index).copied().unwrap_or(false);
                set(&mut bits, index, !current);
            }
            if last <= secondary_break && reference_shorter {
                set(&mut bits, (last - 1) as usize, false);
            }
            bits
        }

        /// `calculateBaselineMMQualities`: from each position on, the summed quality of the mismatches
        /// against the reference.
        fn baseline_mismatch_qualities(
            bases: &[u8],
            quals: &[u8],
            read_start: usize,
            ref_bases: &[u8],
            ref_start: usize,
        ) -> Vec<i32> {
            let n = (bases.len() - read_start).min(ref_bases.len() - ref_start);
            let mut results = vec![0; n];
            let mut sum = 0i32;
            for i in (0..n).rev() {
                if is_mismatch(bases[read_start + i], ref_bases[ref_start + i]) {
                    sum += i32::from(quals[read_start + i] as i8);
                }
                results[i] = sum;
            }
            results
        }

        /// `traverseEndOfReadForIndelMismatches`: walking back from the end of the read with an indel of
        /// `indel_size` assumed, mark each base where the indel costs no more than the alignment.
        #[allow(clippy::too_many_arguments)]
        fn traverse_for_indel_mismatches(
            bits: &mut Vec<bool>,
            set: &mut dyn FnMut(&mut Vec<bool>, usize, bool),
            read_start: usize,
            bases: &[u8],
            quals: &[u8],
            last: i64,
            secondary_break: i64,
            ref_start: usize,
            ref_bases: &[u8],
            baseline: &[i32],
            indel_size: usize,
            insertion: bool,
        ) {
            let global = baseline[0];
            let mut quality_sum = 0i32;
            let insertion_length = if insertion { indel_size as i64 } else { 0 };
            let deletion_length = if insertion { 0 } else { indel_size as i64 };
            let direct = (bases.len() as i64 - read_start as i64 - insertion_length)
                .min(ref_bases.len() as i64 - ref_start as i64 - deletion_length);
            let mut read_offset = direct + insertion_length - 1;
            let mut ref_offset = direct + deletion_length - 1;
            while read_offset >= 0 && ref_offset >= 0 {
                let read_base = bases[read_start + read_offset as usize];
                let ref_base = ref_bases[ref_start + ref_offset as usize];
                if is_mismatch(read_base, ref_base) {
                    quality_sum += i32::from(quals[read_start + read_offset as usize] as i8);
                    if quality_sum > global {
                        break;
                    }
                }
                let site = read_offset.min(ref_offset);
                let at = read_start as i64 + site;
                if bases[at as usize] != GAP_CHARACTER
                    && at < last
                    && at <= secondary_break
                    && baseline[site as usize] >= quality_sum
                {
                    set(bits, at as usize, true);
                }
                read_offset -= 1;
                ref_offset -= 1;
            }
        }
    }

    /// `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, BASE_QUAL_THRESHOLD, null,
    /// true)` and `calcNReadsWithNoPlausibleIndelsReads(pileup, ...)` as the reference has them,
    /// over a pileup.
    fn of_pileup(
        pileup: &[PileupElement<'_>],
        at: usize,
        bases: &Bases<'_>,
        arguments: &RefConfidenceArguments,
        ploidy: usize,
        cache: &mut HashMap<String, Vec<bool>>,
    ) -> (Depths, Vec<f64>) {
        let ref_offset = bases.ref_start + at;
        let ref_base = bases.ref_bases[ref_offset];
        let position = bases.span.start + at as i32;
        let mut depths = Depths::default();
        let log10 = |value: usize| jmath::math::log10(value as f64);
        let mut likelihoods = vec![0.0; ploidy + 1];
        let mut read_count = 0usize;
        for element in pileup {
            let qual = if element.is_deletion() {
                let next = (element.offset + 1) as usize;
                if arguments.flow_based_model && element.read.read_bases[next] == ref_base {
                    element.read.base_qualities[next]
                } else {
                    arguments.ref_model_deletion_quality
                }
            } else {
                element.qual()
            };
            if qual <= BASE_QUAL_THRESHOLD && (arguments.flow_based_model || !element.is_deletion())
            {
                continue;
            }
            if !arguments.use_soft_clipped_bases {
                let (start, end) = original_soft_clips(element.read).unwrap();
                if start > position || end < position {
                    continue;
                }
            }
            read_count += 1;
            let is_alt = element.base() != ref_base || element.is_deletion();
            if is_alt {
                depths.non_ref += 1;
            } else {
                depths.reference += 1;
            }
            let right = qual_to_prob_log10(qual);
            let wrong = f64::from(qual) * -0.1 + -log10(3);
            let (reference, non_ref) = if is_alt {
                (wrong, right)
            } else {
                (right, wrong)
            };
            likelihoods[0] += reference + log10(ploidy);
            likelihoods[ploidy] += non_ref + log10(ploidy);
            for (i, sum) in likelihoods.iter_mut().enumerate().take(ploidy).skip(1) {
                *sum +=
                    approximate_log10_sum_log10(reference + log10(ploidy - i), non_ref + log10(i));
            }
        }
        let denominator = read_count as f64 * log10(ploidy);
        for value in &mut likelihoods {
            *value -= denominator;
        }
        for element in pileup {
            if element.is_before_deletion_start()
                || element.is_before_insertion()
                || element.is_deletion()
            {
                continue;
            }
            let offset = cigar_modified_offset(element);
            let bits = (cache.entry(element.read.read_name.clone())).or_insert_with(|| {
                let max_indel_size = arguments.indel_informative_depth_indel_size;
                java::informative_bases(
                    element.read,
                    offset,
                    bases.ref_bases,
                    ref_offset,
                    max_indel_size,
                )
            });
            if bits.get(offset).copied().unwrap_or(false) {
                depths.informative += 1;
                if depths.informative > MAX_N_INDEL_INFORMATIVE_READS {
                    break;
                }
            }
        }
        (depths, likelihoods)
    }

    /// From any base of a read on, over any part of the reference or the one it lies on, and with
    /// bytes in both that are no bases, not even their own match.
    #[test]
    fn the_bases_with_no_plausible_indel_are_the_references() {
        let mut random = JavaRandom::new(5);
        let (mut set, mut clear, mut odd) = (0, 0, 0);
        let (mut got, mut baseline) = (Vec::new(), Vec::new());
        for round in 0..200 {
            let mut reference = random_bases(&mut random, 160 + round);
            if round % 3 == 0 {
                // Repeats, where an indel costs nothing.
                (0..reference.len()).for_each(|at| reference[at] = b"ACA"[at / 7 % 3]);
            }
            let mut reads = random_reads(&mut random, &reference, &["s"], 40);
            let mut pick = |bound: usize| random.next_int_bound(bound.max(1) as i32) as usize;
            for read in &mut reads {
                let (offset, size) = (pick(read.read_bases.len()), pick(13));
                let lies = read.alignment_start as usize - 1;
                let from = pick(lies + 1);
                let mut ref_bases = reference[from..].to_vec();
                ref_bases.truncate(lies + offset - from + pick(60));
                let start = match pick(3) {
                    0 => pick(ref_bases.len()),
                    _ => (lies + offset - from).min(ref_bases.len()),
                };
                // The same byte in both, where the one lies on the other.
                let at = pick(read.read_bases.len());
                if let (0, Some(base)) = (pick(2), ref_bases.get_mut(lies + at - from)) {
                    *base = b"N.-*a"[pick(5)];
                    read.read_bases[at] = *base;
                }
                let plain = !ref_bases.iter().any(|&base| is_mismatch(base, base));
                let room = (&mut got, &mut baseline);
                informative_bases(read, offset, (&ref_bases, plain), start, size, room);
                let expected = java::informative_bases(read, offset, &ref_bases, start, size);
                for at in 0..got.len().max(expected.len()) {
                    let [got, expected] = [&got, &expected].map(|bits| bits.get(at) == Some(&true));
                    assert_eq!(
                        got, expected,
                        "base {at}, {round}, {offset}, {start}, {size}"
                    );
                    *(if got { &mut set } else { &mut clear }) += 1;
                }
                odd += usize::from(!plain);
            }
        }
        assert!(
            set > 10_000 && clear > 10_000 && odd > 1000,
            "{set} {clear} {odd}"
        );
    }

    /// Added up one read after the other, every base has what its pileup adds up to, to the bit.
    #[test]
    fn the_sums_of_the_reads_are_those_of_the_pileups() {
        let mut random = JavaRandom::new(3);
        let header = header(&["s"]);
        let (mut capped, mut called, mut informative) = (0, 0, 0);
        for round in 0..24 {
            let reference = random_bases(&mut random, 400);
            let mut reads = random_reads(&mut random, &reference, &["s"], 60 + 40 * round);
            if round > 19 {
                // Deeper than a byte counts.
                reads = (reads.iter().flat_map(|r| vec![r.clone(); 2 * round])).collect();
            }
            // The padded span starts at 21, the span at 41.
            let span = SimpleInterval::new("chr1", 41, 360).unwrap();
            let ref_bases = &reference[20..380];
            let calls: Vec<VariantContext> = (0..round as i64 % 5)
                .map(|i| {
                    let start = 45 + 60 * i + i64::from(random.next_int_bound(50));
                    let alleles = vec![
                        Allele::create(b"ACG", true).unwrap(),
                        Allele::create(b"A", false).unwrap(),
                    ];
                    let mut call = VariantContext::new("chr1", start, alleles);
                    call.stop = start + 2;
                    call
                })
                .collect();
            let arguments = RefConfidenceArguments {
                use_soft_clipped_bases: round % 3 != 1,
                flow_based_model: round % 4 == 3,
                ..RefConfidenceArguments::default()
            };
            let ploidy = 1 + round % 3;
            let bases = Bases::new(ref_bases, &span, 21, reads.iter().collect(), &calls);
            let (depths, likelihoods) = ref_vs_any(&bases, ploidy, &arguments).unwrap();

            let somatic = SomaticRefConfidence::from_min_af(0.01 * f64::from(round as u8 % 2));
            let evidence = reads.iter().collect();
            let records = calculate_somatic_ref_confidence(
                ref_bases, &span, 21, evidence, "s", &calls, &somatic,
            )
            .unwrap();

            let pileups = pileups(bases.reads.iter().copied(), &["s"], &header);
            let mut cache = HashMap::new();
            for (at, call) in bases.calls.iter().enumerate() {
                let case = format!("round {round}, base {at}");
                let (position, ref_base) = (span.start + at as i32, ref_bases[20 + at]);
                let pileup =
                    (pileups.get(&position)).map_or(&[][..], |context| &context.pileup.elements);
                let (expected, sums, record) = if let Some(call) = *call {
                    called += 1;
                    (Depths::default(), vec![0.0; ploidy + 1], call.clone())
                } else {
                    let (depths, sums) =
                        of_pileup(pileup, at, &bases, &arguments, ploidy, &mut cache);
                    // The somatic sums, as the reference has them.
                    let counted = || {
                        pileup
                            .iter()
                            .filter(|e| e.is_deletion() || e.qual() > BASE_QUAL_THRESHOLD)
                    };
                    let alternate =
                        |e: &&PileupElement<'_>| e.base() != ref_base || e.is_deletion();
                    let quals: Vec<u8> = counted().filter(alternate).map(|e| e.qual()).collect();
                    let ref_depth = (counted().count() - quals.len()) as i32;
                    let record = somatic_reference_confidence_context(
                        ref_base, "s", ref_depth, &quals, "chr1", position, &somatic,
                    );
                    (depths, sums, record.unwrap())
                };
                assert_eq!(depths[at], expected, "{case}");
                let bits =
                    |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<u64>>();
                let got = &likelihoods[at * (ploidy + 2)..][..=ploidy];
                assert_eq!(bits(got), bits(&sums), "{case}");
                assert_eq!(records[at], record, "{case}");
                informative += usize::from(expected.informative > 0);
                capped += usize::from(expected.informative > MAX_N_INDEL_INFORMATIVE_READS);
            }
        }
        // What makes the order of the reads matter was met.
        assert!(
            called > 20 && capped > 100 && informative > 1000,
            "{called} {capped} {informative}"
        );
    }
}
