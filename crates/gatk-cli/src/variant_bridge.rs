//! Between htsjdk's `VariantContext` and the reduced record the ported statics read.
//!
//! # Why there are two models at all
//!
//! `htsjdk_vcf::variant::VariantContext` is the file: an id, a QUAL, applied-or-not filters, typed
//! attributes and genotypes whose alleles are alleles. `gatk_engine::variant_context_utils::Variant`
//! is what the ported GATK statics were written against, and it is deliberately smaller -- "as much
//! of a `VariantContext` as these functions read and write", which is the contig, the span, the
//! alleles, the genotypes and the attributes as strings. Neither is wrong. A tool that only decides
//! whether to keep a record needs the small one; a tool that WRITES the record back needs the file.
//!
//! `SelectVariants` is the first ported tool that needs both, so this is where they meet.
//!
//! # The rule that makes the trip lossless
//!
//! Going down is a rendering: every attribute becomes the string the encoder would have written.
//! Going back up is NOT the inverse rendering, because it cannot be: a decoded INFO flag is
//! `Value::Bool(true)` and prints as `KEY`, while the string it renders to is empty and would print
//! as `KEY=`. So the trip back is a DIFF against the record it came from. A key whose rendered
//! string is unchanged keeps the original `Value` -- flag, list and all -- and only a key the
//! pipeline actually rewrote becomes a `Value::Str`. The three the pipeline rewrites are AC, AN and
//! AF, which `calculateChromosomeCounts` sets as text in the reference as well.
//!
//! Genotype alleles make the same trip through indices, because that is what
//! `gatk_engine::subset_alleles` works in: a call is a position in the record's allele list and a
//! no-call is `None`. The list they index is the record's list AFTER the subset, which is why the
//! write-back reads the alleles it is given rather than the ones the original carried.

use gatk_engine::jexl::{Context as JexlContext, Value as JexlValue};
use gatk_engine::subset_alleles::Genotype as EngineGenotype;
use gatk_engine::variant_context_utils::{Allele as EngineAllele, Variant};
use gatk_tools::select_variants::{genotype_jexl_context, FilterRecord, Record};
use htsjdk_vcf::allele::Allele as VcfAllele;
use htsjdk_vcf::variant::{Genotype as VcfGenotype, Value, VariantContext};

/// One record in the engine's model, and what an expression over it reads.
pub struct Bridged {
    pub record: Record,
    pub filter_record: FilterRecord,
}

/// What `Value.format()` would write, which is what the string model holds.
///
/// `None` is the one thing a string model cannot represent, and only a `false` flag produces it;
/// such a field is dropped by the encoder, so the empty string here is a value no key reaches.
fn rendered(value: &Value) -> String {
    value.format().unwrap_or_default()
}

/// The bases the reduced model measures: the DISPLAY string, so that `*` stays one base and a
/// symbolic allele keeps its angle brackets rather than becoming empty.
fn engine_allele(allele: &VcfAllele) -> EngineAllele {
    EngineAllele {
        bases: allele.display_string().into_bytes(),
        is_reference: allele.is_reference(),
    }
}

/// The index of a genotype's allele in the record's list, which is how the reference stores a call.
///
/// A no-call is `None`. An allele the record does not declare is `None` as well rather than an
/// error: htsjdk's own `GenotypesContext` allows it, and the reference reads such a call as no
/// call when it counts chromosomes.
fn allele_index(alleles: &[VcfAllele], allele: &VcfAllele) -> Option<usize> {
    if allele.is_no_call() {
        return None;
    }
    alleles.iter().position(|candidate| candidate == allele)
}

fn engine_genotype(genotype: &VcfGenotype, alleles: &[VcfAllele]) -> EngineGenotype {
    let mut attributes: Vec<(String, String)> = Vec::new();
    // `FT` is a field of its own in htsjdk and an attribute in the reduced model, and it is the
    // attribute `setFilteredGenotypeToNocall` reads, so it goes first.
    // `is_filtered()`, not `filters`: the reduced model's `is_filtered` counts any FT but `PASS`
    // and `.`, so only a genotype htsjdk calls filtered may carry one.
    if let Some(filters) = genotype.filters.as_ref().filter(|_| genotype.is_filtered()) {
        attributes.push(("FT".to_string(), filters.clone()));
    }
    for (key, value) in &genotype.extended {
        attributes.push((key.clone(), rendered(value)));
    }
    EngineGenotype {
        alleles: genotype
            .alleles
            .iter()
            .map(|allele| allele_index(alleles, allele))
            .collect(),
        pl: genotype.pl.clone(),
        gq: genotype.gq,
        ad: genotype.ad.clone(),
        dp: genotype.dp,
        attributes,
    }
}

/// The record as the ported statics read it.
pub fn to_engine(vc: &VariantContext) -> Bridged {
    to_engine_for(vc, true)
}

/// [`to_engine`], with the JEXL contexts left empty when no expression will read them: they are a
/// map per record and one per genotype, and building them is most of the bridge's cost.
pub fn to_engine_for(vc: &VariantContext, jexl: bool) -> Bridged {
    to_engine_reading(vc, jexl.then_some(None))
}

/// [`to_engine_for`] with the JEXL contexts holding only `names` when there are some: what every
/// expression reads, which [`gatk_engine::jexl::Expression::identifiers`] lists. `None` builds no
/// context, `Some(None)` the whole one.
pub fn to_engine_reading(
    vc: &VariantContext,
    names: Option<Option<&std::collections::HashSet<String>>>,
) -> Bridged {
    let jexl = names.is_some();
    let genotypes: Vec<EngineGenotype> = vc
        .genotypes
        .iter()
        .map(|genotype| engine_genotype(genotype, &vc.alleles))
        .collect();
    let variant = Variant {
        contig: vc.contig.clone(),
        start: vc.start as i32,
        stop: vc.stop as i32,
        alleles: vc.alleles.iter().map(engine_allele).collect(),
        genotypes,
        attributes: vc
            .attributes
            .iter()
            .map(|(key, value)| (key.clone(), rendered(value)))
            .collect(),
    };
    let filter_record = if jexl {
        filter_record_reading(vc, names.flatten())
    } else {
        FilterRecord {
            id: vc.id.clone(),
            filters: vc.filters.clone().unwrap_or_default(),
            info: JexlContext::new(),
            genotype_fields: Vec::new(),
            samples: Vec::new(),
        }
    };
    Bridged {
        record: Record {
            variant,
            samples: vc
                .genotypes
                .iter()
                .map(|genotype| genotype.sample_name.clone())
                .collect(),
        },
        filter_record,
    }
}

/// The record as a JEXL expression sees it, with only `names` in its contexts when there are some.
pub fn filter_record_reading(
    vc: &VariantContext,
    names: Option<&std::collections::HashSet<String>>,
) -> FilterRecord {
    let wanted = |key: &str| names.is_none_or(|names| names.contains(key));
    // `VariantContextUtils.match`'s view of the record: what a JEXL expression can name, which is
    // the id, the filters, the INFO map and one map per genotype.
    FilterRecord {
        id: vc.id.clone(),
        filters: vc.filters.clone().unwrap_or_default(),
        info: {
            // `VariantJEXLContext.get`, whose resolution order is a fixed map, then the INFO
            // attributes, then a filter NAME that the record carries. The fixed names are why an
            // expression can say `QUAL > 50` at all: none of them is an INFO field, and a context
            // holding the attributes alone refuses the expression as an unknown variable.
            // The values are the OBJECTS the reference's map hands JEXL, not their text: `POS` is
            // an `Integer`, `QUAL` a `Double`, `N_ALLELES` an `Integer`, and an INFO attribute the
            // `String` htsjdk's codec decoded it to. That is what makes `QUAL > 50` an answer
            // rather than a `NumberFormatException` (#1142).
            let mut context: JexlContext = JexlContext::new();
            if wanted("CHROM") {
                context.insert("CHROM".to_string(), JexlValue::Str(vc.contig.clone()));
            }
            if wanted("POS") {
                context.insert("POS".to_string(), JexlValue::Int(vc.start as i32));
            }
            // `-10 * getLog10PError()`, which is the QUAL column back again. A record whose QUAL
            // was `.` carries no error, and `hasLog10PError()` is what the writer asks; the value
            // here is the number either way, because the context has no null.
            if wanted("QUAL") {
                context.insert(
                    "QUAL".to_string(),
                    JexlValue::Double(-10.0 * vc.log10_p_error),
                );
            }
            if wanted("N_ALLELES") {
                context.insert(
                    "N_ALLELES".to_string(),
                    JexlValue::Int(vc.alleles.len() as i32),
                );
            }
            // `isFiltered() ? "1" : "0"`, which is what makes `FILTER == "1"` an expression.
            let filtered = vc
                .filters
                .as_ref()
                .is_some_and(|filters| !filters.is_empty());
            // `isFiltered() ? "1" : "0"`: a STRING on both branches, which is the one fixed name
            // whose value is text rather than a number.
            if wanted("FILTER") {
                context.insert(
                    "FILTER".to_string(),
                    JexlValue::Str(if filtered { "1" } else { "0" }.to_string()),
                );
            }
            for (key, value) in &vc.attributes {
                if wanted(key) {
                    context.insert(key.clone(), JexlValue::Str(rendered(value)));
                }
            }
            // A filter the record carries resolves to `"1"` under its own name.
            for filter in vc.filters.iter().flatten().filter(|filter| wanted(filter)) {
                context
                    .entry(filter.clone())
                    .or_insert_with(|| JexlValue::Str("1".to_string()));
            }
            context
        },
        genotype_fields: {
            vc.genotypes
                .iter()
                .map(|genotype| {
                    let mut fields = genotype_jexl_context(genotype);
                    if names.is_some() {
                        fields.retain(|key, _| wanted(key));
                    }
                    fields
                })
                .collect()
        },
        samples: vc
            .genotypes
            .iter()
            .map(|genotype| genotype.sample_name.clone())
            .collect(),
    }
}

/// An engine allele back as the file's, by identity where the record already had it.
///
/// Identity rather than reconstruction, because `Allele::create` is not a total inverse of
/// `display_string`: a symbolic allele's brackets and the star allele go through it, and htsjdk's
/// own equality counts the reference flag. An allele the subset produced that the original did not
/// carry cannot be looked up, and that one is built.
fn vcf_allele(original: &[VcfAllele], allele: &EngineAllele) -> VcfAllele {
    let text = String::from_utf8_lossy(&allele.bases).to_string();
    original
        .iter()
        // The length first: a decoded allele's bases are a line's text, so the display string is
        // the bases themselves and only an allele of the same length can be the one.
        .find(|candidate| {
            candidate.len() == allele.bases.len()
                && candidate.is_reference() == allele.is_reference
                && candidate.display_string() == text
        })
        .cloned()
        .unwrap_or_else(|| {
            VcfAllele::from_str(&text, allele.is_reference).unwrap_or_else(|_| VcfAllele::no_call())
        })
}

/// The attributes of the written record: the original's `Value` wherever the string is unchanged,
/// and a `Value::Str` wherever the pipeline rewrote it.
///
/// Order is the engine's, which is the original's order with anything added at the end, because
/// that is where `set_attribute` puts a key the record did not have. The encoder sorts, so the
/// order does not reach the file; it is kept so that a divergence can be read.
fn written_attributes(
    original: &[(String, Value)],
    engine: &[(String, String)],
) -> Vec<(String, Value)> {
    engine
        .iter()
        .enumerate()
        .map(|(index, (key, text))| {
            // The same place first, where an attribute the bridge carried through still is; the
            // keys are a map's, so the one found there is the one a search would find.
            let held = original
                .get(index)
                .filter(|(name, _)| name == key)
                .or_else(|| original.iter().find(|(name, _)| name == key))
                .filter(|(_, value)| rendered(value) == *text);
            match held {
                Some((_, value)) => (key.clone(), value.clone()),
                None => (key.clone(), Value::Str(text.clone())),
            }
        })
        .collect()
}

fn written_genotype(
    original: Option<&VcfGenotype>,
    sample_name: &str,
    genotype: &EngineGenotype,
    alleles: &[VcfAllele],
) -> VcfGenotype {
    let filters = genotype
        .attributes
        .iter()
        .find(|(key, _)| key == "FT")
        .map(|(_, value)| value.clone());
    let extended: Vec<(String, String)> = genotype
        .attributes
        .iter()
        .filter(|(key, _)| key != "FT")
        .cloned()
        .collect();
    VcfGenotype {
        sample_name: sample_name.to_string(),
        alleles: genotype
            .alleles
            .iter()
            .map(|call| match call {
                Some(index) => alleles
                    .get(*index)
                    .cloned()
                    .unwrap_or_else(VcfAllele::no_call),
                None => VcfAllele::no_call(),
            })
            .collect(),
        phased: original.is_some_and(|genotype| genotype.phased),
        gq: genotype.gq,
        dp: genotype.dp,
        ad: genotype.ad.clone(),
        pl: genotype.pl.clone(),
        filters,
        extended: written_attributes(
            original
                .map(|genotype| genotype.extended.as_slice())
                .unwrap_or(&[]),
            &extended,
        ),
    }
}

/// The record to write: the one that was decoded, with what the pipeline changed applied to it.
///
/// The id, the QUAL and the applied-or-not distinction of the filters are carried across
/// untouched, because nothing in the pipeline can reach them: `SelectVariants` selects records and
/// rewrites alleles, and a record it keeps is the record the file had.
/// [`from_engine`] without the genotypes: the site, as an expression over the record reads it.
pub fn from_engine_site(original: &VariantContext, record: &Record) -> VariantContext {
    VariantContext {
        contig: record.variant.contig.clone(),
        start: record.variant.start as i64,
        stop: record.variant.stop as i64,
        id: original.id.clone(),
        alleles: record
            .variant
            .alleles
            .iter()
            .map(|allele| vcf_allele(&original.alleles, allele))
            .collect(),
        log10_p_error: original.log10_p_error,
        filters: original.filters.clone(),
        attributes: written_attributes(&original.attributes, &record.variant.attributes),
        genotypes: Vec::new().into(),
    }
}

pub fn from_engine(original: &VariantContext, record: &Record) -> VariantContext {
    let alleles: Vec<VcfAllele> = record
        .variant
        .alleles
        .iter()
        .map(|allele| vcf_allele(&original.alleles, allele))
        .collect();
    let genotypes = record
        .variant
        .genotypes
        .iter()
        .zip(record.samples.iter())
        .map(|(genotype, sample_name)| {
            let held = original
                .genotypes
                .iter()
                .find(|candidate| candidate.sample_name == *sample_name);
            written_genotype(held, sample_name, genotype, &alleles)
        })
        .collect();
    VariantContext {
        contig: record.variant.contig.clone(),
        start: record.variant.start as i64,
        stop: record.variant.stop as i64,
        id: original.id.clone(),
        alleles,
        log10_p_error: original.log10_p_error,
        filters: original.filters.clone(),
        attributes: written_attributes(&original.attributes, &record.variant.attributes),
        genotypes,
    }
}
