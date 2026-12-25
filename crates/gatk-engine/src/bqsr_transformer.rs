//! `BQSRReadTransformer`, ported from `org.broadinstitute.hellbender.transformers` (GATK 4.6.2.0).
//!
//! A read in, the same read out with every base quality replaced. Everything else in the
//! recalibration machinery is an input to this one function: [`crate::recal_datum`] holds the
//! counts, [`crate::covariates`] turns a read into keys, [`crate::recalibration_tables`] stores the
//! datums those keys reach, and [`crate::qual_quantizer`] collapses the answer.
//!
//! # The estimate is `y3 + y4 - y2`
//!
//! ```java
//! final double empiricalQualityForReadGroup = readGroupDatum == null ? priorQualityScore : readGroupDatum.getEmpiricalQuality(priorQualityScore);
//! final double posteriorEmpiricalQualityForReportedQuality = qualityScoreDatum == null ? empiricalQualityForReadGroup :
//!         qualityScoreDatum.getEmpiricalQuality(empiricalQualityForReadGroup);
//! for( final RecalDatum specialCovariateDatum : specialCovariateDatums ) {
//!     if (specialCovariateDatum != null) {
//!         deltaSpecialCovariates += specialCovariateDatum.getEmpiricalQuality(posteriorEmpiricalQualityForReportedQuality) - posteriorEmpiricalQualityForReportedQuality;
//!     }
//! }
//! ```
//!
//! The first two covariates chain: the read group's empirical quality is the prior for the reported
//! quality's. The special covariates do not chain; each contributes its own empirical quality minus
//! that posterior. **A null datum contributes nothing at all**, which is not the same as
//! contributing a zero delta.
//!
//! # And it depends on which reads came before
//!
//! `getEmpiricalQuality(prior)` computes on the first call and returns the cached value ever after,
//! whatever prior is asked for, and the datums live in the table and are shared across every read.
//! So the first read to reach a datum fixes its empirical quality for the whole run. The reference's
//! own comment says so:
//!
//! ```text
//! // TODO: the prior is ignored if the empirical quality for the datum is already cached.
//! ```
//!
//! The golden measures it directly: the same datum asked with a prior of 25 and then of 45 answers
//! 25.0 both times, where a fresh datum asked with 45 answers 45.0. This port takes
//! `&mut RecalibrationTables` for that reason: the mutation is real and hiding it would make the
//! second run of the same table give a different answer for no visible cause.

use htsjdk_bam::header::{ReadGroup, SamHeader};
use htsjdk_bam::record::BamRecord;

use crate::assembly_region::render_read;
use crate::covariates::{
    CovariateError, QualityScoreCovariate, ReadGroupCovariate, StandardCovariateList, LENGTH_BITS,
    NUM_REQUIRED_COVARITES,
};
use crate::java_exception;
use crate::math_utils::{fast_round, qual_to_prob};
use crate::qual_quantizer::{
    bound_qual, QuantizationInfo, QuantizerError, MAX_SAM_QUAL_SCORE, MIN_USABLE_Q_SCORE,
};
use crate::read::set_base_qualities;
use crate::read_group;
use crate::recal_datum::{EventType, MAX_RECALIBRATED_Q_SCORE};
use crate::recalibration_tables::{RecalibrationTables, SharedDatum};

/// `QualityUtils.MAX_QUAL`, the length of a static quantization mapping.
pub const MAX_QUAL: usize = 254;

/// The reference's `READ_GROUP_MISSING_IN_RECAL_TABLE_CODE`.
const READ_GROUP_MISSING_IN_RECAL_TABLE_CODE: i32 = -1;

/// `ApplyBQSRArgumentCollection`, with the defaults the reference declares.
#[derive(Debug, Clone, PartialEq)]
pub struct ApplyBqsrArguments {
    /// `--preserve-qscores-less-than`. A quality below this is left alone entirely, not even
    /// quantized.
    pub preserve_qscores_less_than: i32,
    /// `--quantize-quals`. Zero means no quantization at all; a positive value re-quantizes the
    /// report's map; a negative one keeps the report's.
    pub quantization_levels: i32,
    /// `--static-quantized-quals`, which is a **separate** mechanism from the one above and does not
    /// consult the quantization info.
    pub static_quantization_quals: Vec<i32>,
    /// `--round-down-quantized`.
    pub round_down: bool,
    /// `--emit-original-quals`.
    pub emit_original_quals: bool,
    /// `--use-original-qualities`.
    pub use_original_base_qualities: bool,
    /// `--global-qscore-prior`. Used only when strictly positive.
    pub global_qscore_prior: f64,
    /// `--allow-missing-read-group`. See [`BqsrError::ReadGroupNotInTable`]: it covers a narrower
    /// case than its name suggests.
    pub allow_missing_read_groups: bool,
}

impl Default for ApplyBqsrArguments {
    fn default() -> Self {
        ApplyBqsrArguments {
            preserve_qscores_less_than: MIN_USABLE_Q_SCORE,
            quantization_levels: 0,
            static_quantization_quals: Vec::new(),
            round_down: false,
            emit_original_quals: false,
            use_original_base_qualities: false,
            global_qscore_prior: -1.0,
            allow_missing_read_groups: false,
        }
    }
}

/// The two ways the transformer stops.
#[derive(Debug, Clone, PartialEq)]
pub enum BqsrError {
    /// `GATKException`: the **covariate** does not know this read group, and
    /// `--allow-missing-read-group` was not set. This is the case the flag is for, and it happens
    /// when the recalibration report was written from a different set of read groups than the BAM
    /// has.
    ReadGroupNotInTable(String),
    /// `GATKException`: the covariate knows the read group but the **table** holds no datum for it.
    /// The flag does not cover this, because it is tested before this lookup.
    NoReadGroupDatum(String),
    /// Anything the covariates refuse while computing the keys.
    Covariate(CovariateError),
    /// `resetOriginalBaseQualities` on an `OQ` tag that is no FASTQ text.
    OriginalQualities(crate::read_utils::InvalidFastqCharacter),
    /// `UserException.MalformedRead`: `--emit-original-quals` on a quality that FASTQ text cannot
    /// say, with the read as `GATKRead.toString` prints it.
    IllegalQuality { read: String, quality: u8 },
    /// The report's counts, quantized again to `--quantize-quals` levels.
    Quantizer(QuantizerError),
}

impl BqsrError {
    /// The Java class the reference throws.
    ///
    /// Both of the transformer's own refusals are `GATKException`s rather than `UserException`s,
    /// which is what the documentation above already said and what the caller did not read: a
    /// recalibration table written from a different BAM leaves exit 3, not 2.
    pub fn java_class(&self) -> &'static str {
        match self {
            BqsrError::ReadGroupNotInTable(_) | BqsrError::NoReadGroupDatum(_) => {
                "org.broadinstitute.hellbender.exceptions.GATKException"
            }
            BqsrError::Covariate(error) => error.java_class(),
            BqsrError::Quantizer(error) => error.java_class(),
            BqsrError::OriginalQualities(_) => crate::read_utils::InvalidFastqCharacter::JAVA_CLASS,
            BqsrError::IllegalQuality { .. } => {
                "org.broadinstitute.hellbender.exceptions.UserException$MalformedRead"
            }
        }
    }

    pub fn message(&self) -> String {
        match self {
            // No space after the full stop, which is the reference's concatenation.
            BqsrError::ReadGroupNotInTable(group) => format!(
                "Read group {group} not found in the recalibration table.Set the \
                 allow-missing-read-group command line argument to ignore this error."
            ),
            BqsrError::NoReadGroupDatum(identifier) => {
                format!("readGroupDatum for {identifier} is null")
            }
            BqsrError::Covariate(error) => error.message(),
            BqsrError::Quantizer(error) => error.message(),
            BqsrError::OriginalQualities(error) => error.message(),
            BqsrError::IllegalQuality { read, quality } => format!(
                "Read {read} is malformed: illegal base quality encountered; Cannot encode phred \
                 score: {quality}"
            ),
        }
    }
}

/// `hierarchicalBayesianQualityEstimate`.
///
/// See the module note. The datums are mutated, because reading an empirical quality caches it.
pub fn hierarchical_bayesian_quality_estimate(
    prior_quality_score: f64,
    read_group_datum: Option<&SharedDatum>,
    quality_score_datum: Option<&SharedDatum>,
    special_covariate_datums: &[Option<SharedDatum>],
) -> f64 {
    let empirical_for_read_group = match read_group_datum {
        None => prior_quality_score,
        Some(datum) => datum
            .borrow_mut()
            .empirical_quality_with_prior(prior_quality_score),
    };
    let posterior = match quality_score_datum {
        None => empirical_for_read_group,
        Some(datum) => datum
            .borrow_mut()
            .empirical_quality_with_prior(empirical_for_read_group),
    };

    let mut delta = 0.0;
    for datum in special_covariate_datums.iter().flatten() {
        delta += datum.borrow_mut().empirical_quality_with_prior(posterior) - posterior;
    }
    posterior + delta
}

/// `getBoundedIntegerQual`: `fastRound` and then the `[1, 93]` clamp.
///
/// `fastRound` is `(int)(x + 0.5)`, not `Math.round`, so the double below a half rounds twice and
/// answers 1 where `Math.round` answers 0.
pub fn bounded_integer_qual(recalibrated: f64) -> u8 {
    bound_qual(fast_round(recalibrated), MAX_RECALIBRATED_Q_SCORE)
}

/// `constructStaticQuantizedMapping(staticQuantizedQuals, roundDown)`.
///
/// **It sorts the caller's own list**, which this port reproduces by taking `&mut Vec<i32>`.
///
/// Three things decide the mapping:
///
///  * every quality **below** `MIN_USABLE_Q_SCORE` maps to itself, so the special codes survive;
///  * with one static quality, everything from there up takes it;
///  * otherwise the rounding is in **probability space**, not in Phred space, so the midpoint
///    between two static qualities is not their arithmetic mean. `roundDown` skips the comparison
///    and always takes the lower one.
#[allow(clippy::ptr_arg)]
pub fn construct_static_quantized_mapping(
    // `&mut Vec` and not `&mut [i32]` on purpose: the reference sorts the caller's own list, and a
    // slice would hide that this call has an effect the caller can see.
    static_quantized_quals: &mut Vec<i32>,
    round_down: bool,
) -> Vec<u8> {
    if static_quantized_quals.is_empty() {
        // `createIdentityMatrix(MAX_QUAL)`, whose entries wrap past 127 exactly as a Java byte does.
        return (0..MAX_QUAL).map(|i| i as u8).collect();
    }
    let mut mapping = vec![0u8; MAX_QUAL];
    static_quantized_quals.sort();

    for (i, slot) in mapping
        .iter_mut()
        .enumerate()
        .take(MIN_USABLE_Q_SCORE as usize)
    {
        *slot = i as u8;
    }

    if static_quantized_quals.len() == 1 {
        let only = static_quantized_quals[0] as u8;
        for slot in mapping
            .iter_mut()
            .take(MAX_QUAL)
            .skip(MIN_USABLE_Q_SCORE as usize)
        {
            *slot = only;
        }
        return mapping;
    }

    let mut previous_qual = MIN_USABLE_Q_SCORE;
    let mut previous_prob = qual_to_prob(previous_qual as f64);
    for next_qual in static_quantized_quals.iter().copied() {
        let next_prob = qual_to_prob(next_qual as f64);
        for i in previous_qual..next_qual {
            if let Some(slot) = mapping.get_mut(i as usize) {
                *slot = if round_down {
                    previous_qual as u8
                } else {
                    let this_prob = qual_to_prob(i as f64);
                    if this_prob - previous_prob > next_prob - this_prob {
                        next_qual as u8
                    } else {
                        previous_qual as u8
                    }
                };
            }
        }
        previous_qual = next_qual;
        previous_prob = next_prob;
    }
    for slot in mapping
        .iter_mut()
        .take(MAX_QUAL)
        .skip(previous_qual.max(0) as usize)
    {
        *slot = previous_qual as u8;
    }
    mapping
}

/// `BQSRReadTransformer`.
///
/// It holds the tables mutably, because applying it to a read caches empirical qualities in them.
pub struct BqsrReadTransformer<'a> {
    tables: &'a mut RecalibrationTables,
    covariates: &'a StandardCovariateList,
    header: &'a SamHeader,
    preserve_q_less_than: i32,
    constant_quality_score_prior: f64,
    emit_original_quals: bool,
    use_original_base_qualities: bool,
    static_quantized_mapping: Option<Vec<u8>>,
    quantized_quals: Vec<u8>,
    allow_missing_read_groups: bool,
    /// The terms of each read group's estimates, by its key.
    estimates: Vec<Option<Estimates>>,
    /// The last read's group in the header and its key, which the next read's usually is.
    last_group: Option<(*const ReadGroup, i32)>,
    /// The context and the cycle keys of the read being recalibrated, which are the special
    /// covariates' substitution keys in their order.
    special_keys: [Vec<i32>; 2],
}

/// One read group's terms of the estimate, computed when first needed: the posterior by reported
/// quality, and each special covariate's delta by reported quality and key, with the row's width.
/// NaN is not computed yet. A row's first cell is the key -1, which has no datum, and a datum that
/// is absent is a delta of 0.0: adding either leaves the sum as the reference's `continue` leaves
/// it, since a sum that starts from 0.0 is never -0.0.
struct Estimates {
    /// The read group's datum and the prior it gives, or none when the table has no datum.
    read_group: Option<(SharedDatum, f64)>,
    posterior: Vec<f64>,
    specials: [(Vec<f64>, usize); 2],
    /// One more than the quality a base is given, by its reported quality, cycle key and context:
    /// all that the terms above come to, so that a base like one met before is one look-up. Zero is
    /// not known yet. Empty when it would be too large to be worth it.
    answers: Vec<u8>,
    /// The contexts of a row of `answers`: a context key without its length bits, after a -1.
    contexts: usize,
}

impl Estimates {
    fn new(
        tables: &RecalibrationTables,
        quality_dimension: usize,
        read_group: Option<(SharedDatum, f64)>,
    ) -> Estimates {
        let row = |j: usize| {
            let width = tables.all_tables[j].dimensions()[2] + 1;
            let mut cells = vec![f64::NAN; quality_dimension * width];
            for quality in 0..quality_dimension {
                cells[quality * width] = 0.0;
            }
            (cells, width)
        };
        let specials = [row(NUM_REQUIRED_COVARITES), row(NUM_REQUIRED_COVARITES + 1)];
        let [(_, context_width), (_, cycle_width)] = specials;
        let contexts = (context_width >> LENGTH_BITS) + 2;
        let answers = quality_dimension * cycle_width * contexts;
        Estimates {
            read_group,
            posterior: vec![f64::NAN; quality_dimension],
            specials,
            // Zeroed pages, of which only those of the qualities and cycles met are ever mapped.
            answers: vec![0; if answers <= 1 << 25 { answers } else { 0 }],
            contexts,
        }
    }
}

impl<'a> BqsrReadTransformer<'a> {
    /// The constructor, whose first act is to decide the quantization.
    ///
    /// Zero levels means the identity map, a positive value **different from the report's** means a
    /// re-quantization, and anything else keeps the report's map. The static quantization is a
    /// separate mechanism that does not consult the quantization info at all.
    pub fn new(
        header: &'a SamHeader,
        tables: &'a mut RecalibrationTables,
        quantization_info: &mut QuantizationInfo,
        covariates: &'a StandardCovariateList,
        arguments: &ApplyBqsrArguments,
    ) -> Result<BqsrReadTransformer<'a>, BqsrError> {
        if arguments.quantization_levels == 0 {
            quantization_info.no_quantization();
        } else if arguments.quantization_levels > 0
            && arguments.quantization_levels != quantization_info.quantization_levels
        {
            // A report edited by hand can count fewer than none.
            quantization_info
                .quantize_quality_scores(arguments.quantization_levels)
                .map_err(BqsrError::Quantizer)?;
        }

        let static_quantized_mapping = if arguments.static_quantization_quals.is_empty() {
            None
        } else {
            let mut quals = arguments.static_quantization_quals.clone();
            Some(construct_static_quantized_mapping(
                &mut quals,
                arguments.round_down,
            ))
        };

        Ok(BqsrReadTransformer {
            tables,
            covariates,
            header,
            preserve_q_less_than: arguments.preserve_qscores_less_than,
            constant_quality_score_prior: arguments.global_qscore_prior,
            emit_original_quals: arguments.emit_original_quals,
            use_original_base_qualities: arguments.use_original_base_qualities,
            static_quantized_mapping,
            quantized_quals: quantization_info.quantized_quals.clone(),
            allow_missing_read_groups: arguments.allow_missing_read_groups,
            estimates: Default::default(),
            last_group: None,
            special_keys: Default::default(),
        })
    }

    /// The qualities of `read` as `--emit-original-quals` writes them.
    fn fastq(&self, read: &BamRecord) -> Result<String, BqsrError> {
        let encode = |&quality: &u8| match i32::from(quality) > MAX_SAM_QUAL_SCORE {
            false => Ok(char::from(quality + 33)),
            true => Err(BqsrError::IllegalQuality {
                read: render_read(read, self.header),
                quality,
            }),
        };
        read.base_qualities.iter().map(encode).collect()
    }

    /// `apply(read)`: the read with every usable base quality replaced.
    pub fn apply(&mut self, original: &BamRecord) -> Result<BamRecord, BqsrError> {
        self.apply_owned(original.clone())
    }

    /// [`Self::apply`] on a read the caller gives up, which is then not copied.
    pub fn apply_owned(&mut self, mut read: BamRecord) -> Result<BamRecord, BqsrError> {
        if self.use_original_base_qualities {
            // `ReadUtils.resetOriginalBaseQualities`, which puts the OQ tag back into the qualities
            // and leaves the read alone when there is no OQ.
            if let Some(original_qualities) = crate::read_utils::original_base_qualities(&read)
                .map_err(BqsrError::OriginalQualities)?
            {
                read.base_qualities = original_qualities;
            }
        }

        if self.emit_original_quals && !has_tag(&read, b"OQ") {
            let fastq = self.fastq(&read)?;
            set_tag(&mut read, b"OQ", &fastq);
        }

        // `populateCovariateMatrix` without the indel keys, of which only the substitution keys
        // are read here: refused where it refuses, the read group first, then the quality, the
        // context and the cycle. The quality key is the base's quality, read where it is used.
        let group = read_group::resolve(&read, self.header)
            .ok_or(BqsrError::Covariate(CovariateError::NoReadGroupInHeader))?;
        QualityScoreCovariate::in_read(&read).map_err(BqsrError::Covariate)?;
        let [context_keys, cycle_keys] = &mut self.special_keys;
        self.covariates
            .context
            .substitution_keys(&read, Some(self.header), context_keys)
            .map_err(BqsrError::Covariate)?;
        self.covariates
            .cycle
            .substitution_keys(&read, cycle_keys)
            .map_err(BqsrError::Covariate)?;

        // The reference clears the indel qualities here. They are tags, and this port drops them
        // the same way.
        clear_tag(&mut read, b"BI");
        clear_tag(&mut read, b"BD");

        let rg_key = match self.last_group {
            Some((seen, key)) if std::ptr::eq(seen, group) => key,
            _ => {
                let key = self
                    .covariates
                    .read_group
                    .key_from_value(&ReadGroupCovariate::read_group_identifier(group));
                self.last_group = Some((group, key));
                key
            }
        };

        let mut recalibrated = std::mem::take(&mut read.base_qualities);

        if rg_key == READ_GROUP_MISSING_IN_RECAL_TABLE_CODE {
            if !self.allow_missing_read_groups {
                // The reference names the read's own `RG` attribute here, not the identifier.
                return Err(BqsrError::ReadGroupNotInTable(
                    read_group_attribute(&read).unwrap_or_default(),
                ));
            }
            // Quantized, but not recalibrated: the table has nothing to recalibrate it with.
            for quality in recalibrated.iter_mut() {
                let index = i32::from(*quality as i8);
                *quality = match &self.static_quantized_mapping {
                    Some(mapping) => java_exception::at(mapping, index),
                    None => java_exception::get(&self.quantized_quals, index),
                };
            }
            set_base_qualities(&mut read, recalibrated);
            return Ok(read);
        }

        let substitution = EventType::BaseSubstitution.ordinal() as i32;
        let tables = &*self.tables;
        // A key the covariate gives is a place in its list, so the slabs are found by it.
        let index = usize::try_from(rg_key).expect("a known read group's key");
        if self.estimates.len() <= index {
            self.estimates.resize_with(index + 1, || None);
        }
        let constant_prior = self.constant_quality_score_prior;
        let slab = self.estimates[index].get_or_insert_with(|| {
            let read_group = tables
                .read_group_table()
                .get2_keys(rg_key, substitution)
                .ok()
                .flatten()
                .map(|datum| {
                    let prior = if constant_prior > 0.0 {
                        constant_prior
                    } else {
                        datum.borrow().reported_quality()
                    };
                    (datum, prior)
                });
            Estimates::new(
                tables,
                tables.quality_score_table().dimensions()[1],
                read_group,
            )
        });
        let Some((read_group_datum, prior)) = slab.read_group.clone() else {
            return Err(BqsrError::NoReadGroupDatum(
                ReadGroupCovariate::read_group_identifier(group),
            ));
        };

        // `hierarchicalBayesianQualityEstimate`, a term at a time: each one is a datum's empirical
        // quality, which it computes once with the prior of its first call and keeps. That prior
        // depends only on the read group and the reported quality, so each term is the same for the
        // same keys, and is kept in `slab` by them.
        let posterior_of = |reported: i32| {
            let empirical_for_read_group = read_group_datum
                .borrow_mut()
                .empirical_quality_with_prior(prior);
            match tables
                .quality_score_table()
                .get3_keys(rg_key, reported, substitution)
                .ok()
                .flatten()
            {
                None => empirical_for_read_group,
                Some(datum) => datum
                    .borrow_mut()
                    .empirical_quality_with_prior(empirical_for_read_group),
            }
        };
        // A special covariate's term, 0.0 for a datum that is absent.
        let term_of = |j: usize, reported: i32, key: i32, posterior: f64| {
            tables.all_tables[j]
                .get4_keys(rg_key, reported, key, substitution)
                .ok()
                .flatten()
                .map_or(0.0, |datum| {
                    datum.borrow_mut().empirical_quality_with_prior(posterior) - posterior
                })
        };
        let [context_keys, cycle_keys] = &self.special_keys;
        let Estimates {
            read_group: _,
            posterior: posteriors,
            specials: [(context_terms, context_width), (cycle_terms, cycle_width)],
            answers,
            contexts,
        } = slab;
        // A read clipped to nothing has 0 for its keys, which is no context's.
        let answers = match context_keys.first() {
            Some(0) => &mut [][..],
            _ => &mut answers[..],
        };
        for ((slot, &context_key), &cycle_key) in
            recalibrated.iter_mut().zip(context_keys).zip(cycle_keys)
        {
            let quality = *slot;
            if i32::from(quality as i8) < self.preserve_q_less_than {
                continue;
            }
            let row = usize::from(quality) * *cycle_width + (cycle_key + 1) as usize;
            let context = (context_key + (1 << LENGTH_BITS)) >> LENGTH_BITS;
            let mut answer = answers.get_mut(row * *contexts + context as usize);
            if let Some(&mut known @ 1..) = answer {
                *slot = known - 1;
                continue;
            }
            let reported = i32::from(quality);
            // A key of -1 is skipped and its datum stays absent, which is why the first bases of
            // a read, which have no context, are recalibrated from fewer covariates.
            let q = quality as usize;
            let (context_cell, cycle_cell) = ((context_key + 1) as usize, (cycle_key + 1) as usize);
            let raw = if q < posteriors.len()
                && context_key >= -1
                && cycle_key >= -1
                && context_cell < *context_width
                && cycle_cell < *cycle_width
            {
                let mut posterior = posteriors[q];
                if posterior.is_nan() {
                    posterior = posterior_of(reported);
                    posteriors[q] = posterior;
                }
                let context = &mut context_terms[q * *context_width + context_cell];
                if context.is_nan() {
                    *context = term_of(NUM_REQUIRED_COVARITES, reported, context_key, posterior);
                }
                let context = *context;
                let cycle = &mut cycle_terms[q * *cycle_width + cycle_cell];
                if cycle.is_nan() {
                    *cycle = term_of(NUM_REQUIRED_COVARITES + 1, reported, cycle_key, posterior);
                }
                posterior + ((0.0 + context) + *cycle)
            } else {
                // Keys the cells do not hold, computed each time.
                let posterior = posterior_of(reported);
                let mut delta = 0.0;
                for (j, key) in [(0, context_key), (1, cycle_key)] {
                    if key >= 0 {
                        delta += term_of(NUM_REQUIRED_COVARITES + j, reported, key, posterior);
                    }
                }
                posterior + delta
            };
            let quantized = self.quantized_quals[bounded_integer_qual(raw) as usize];
            // Quantized twice when the static mapping is on, which the reference's own TODO calls
            // out and this port keeps.
            *slot = match &self.static_quantized_mapping {
                None => quantized,
                Some(mapping) => mapping[quantized as usize],
            };
            if let Some(answer) = &mut answer {
                // 255 stays unknown, and is computed each time.
                **answer = slot.wrapping_add(1);
            }
        }
        set_base_qualities(&mut read, recalibrated);
        Ok(read)
    }
}

fn has_tag(read: &BamRecord, name: &[u8; 2]) -> bool {
    read.tags.contains(htsjdk_bam::tag::Tag::new(name))
}

fn read_group_attribute(read: &BamRecord) -> Option<String> {
    read.tags.iter().find_map(|(tag, value)| {
        (tag.name() == *b"RG").then(|| match value {
            htsjdk_bam::tag::TagValue::Str(text) => text.clone(),
            other => format!("{other:?}"),
        })
    })
}

fn set_tag(read: &mut BamRecord, name: &[u8; 2], value: &str) {
    read.tags.insert(
        htsjdk_bam::tag::Tag::new(name),
        htsjdk_bam::tag::TagValue::Str(value.to_string()),
    );
}

/// `setAttribute(name, null)`, which writes the tags anew, sorted, whether the read holds it or not.
fn clear_tag(read: &mut BamRecord, name: &[u8; 2]) {
    read.tags.remove(htsjdk_bam::tag::Tag::new(name));
}

/// `QualityUtils.MAX_SAM_QUAL_SCORE`, re-exported so a reader of this module sees the ceiling the
/// recalibrated qualities are clamped to.
pub const RECALIBRATED_CEILING: i32 = MAX_SAM_QUAL_SCORE;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recal_datum::RecalDatum;
    use std::cell::RefCell;
    use std::rc::Rc;

    fn datum(observations: i64, mismatches: f64, quality: i8) -> SharedDatum {
        Rc::new(RefCell::new(
            RecalDatum::new(observations, mismatches, quality).unwrap(),
        ))
    }

    #[test]
    fn clearing_a_tag_the_read_does_not_hold_still_sorts_the_others() {
        let mut bytes = BamRecord::default().encode().unwrap();
        bytes.extend_from_slice(b"XSZa\0NMZb\0");
        let size = bytes.len() as i32 - 4;
        bytes[..4].copy_from_slice(&size.to_le_bytes());
        let (mut read, _) = BamRecord::decode(&bytes).unwrap().unwrap();
        assert_eq!(read.encode().unwrap(), bytes);
        clear_tag(&mut read, b"BI");
        assert!(read.encode().unwrap().ends_with(b"NMZb\0XSZa\0"));
    }

    #[test]
    fn a_null_datum_contributes_nothing_rather_than_a_zero_delta() {
        // Every datum absent: the prior comes straight back.
        assert_eq!(
            hierarchical_bayesian_quality_estimate(25.0, None, None, &[None, None]),
            25.0
        );
        // A special covariate with no read group or quality datum takes its delta against the
        // prior itself.
        let special = datum(1000, 1.0, 30);
        let estimate =
            hierarchical_bayesian_quality_estimate(25.0, None, None, &[Some(special), None]);
        assert_eq!(estimate, 25.0);
    }

    #[test]
    fn the_datum_cache_makes_the_estimate_order_dependent() {
        let shared = datum(1000, 1.0, 30);
        let first = hierarchical_bayesian_quality_estimate(25.0, None, Some(&shared), &[]);
        let second = hierarchical_bayesian_quality_estimate(45.0, None, Some(&shared), &[]);
        assert_eq!(first, second, "the second prior is ignored");
        let fresh = datum(1000, 1.0, 30);
        let alone = hierarchical_bayesian_quality_estimate(45.0, None, Some(&fresh), &[]);
        assert_ne!(
            alone, second,
            "a fresh datum answers the prior it was given"
        );
    }

    #[test]
    fn the_rounding_is_fast_round_and_then_the_clamp() {
        // Rounded twice, where Math.round answers 0.
        assert_eq!(bounded_integer_qual(0.499_999_999_999_999_94), 1);
        assert_eq!(bounded_integer_qual(0.0), 1);
        assert_eq!(bounded_integer_qual(-1.0), 1);
        assert_eq!(bounded_integer_qual(93.5), 93);
        assert_eq!(bounded_integer_qual(200.0), 93);
        assert_eq!(bounded_integer_qual(1.5), 2);
    }

    #[test]
    fn the_static_mapping_sorts_the_callers_list() {
        let mut quals = vec![40, 10, 30, 20];
        let mapping = construct_static_quantized_mapping(&mut quals, false);
        assert_eq!(quals, vec![10, 20, 30, 40]);
        // Everything below the usable minimum is itself.
        for (i, value) in mapping.iter().enumerate().take(MIN_USABLE_Q_SCORE as usize) {
            assert_eq!(*value, i as u8);
        }
        // And everything above the largest static quality is that quality.
        assert_eq!(mapping[93], 40);
    }

    #[test]
    fn one_static_quality_swallows_everything_above_the_minimum() {
        let mut quals = vec![30];
        let mapping = construct_static_quantized_mapping(&mut quals, false);
        assert_eq!(mapping[5], 5);
        assert_eq!(mapping[6], 30);
        assert_eq!(mapping[93], 30);
    }
}
