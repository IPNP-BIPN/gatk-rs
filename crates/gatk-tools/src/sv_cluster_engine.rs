//! `SVClusterEngine` as a stream, and the two CNV linkages, ported from GATK 4.7.0.0.
//!
//! `SVCluster`, `GroupedSVCluster` and `JointGermlineCNVSegmentation` drive engines one record at a
//! time and write what each call to `addAndFlush` returns, so the ORDER in which clusters leave the
//! engine is part of the output: the walkers' `SortingCollection` sorts by contig and start alone,
//! stably, so two records at one start come out in the order they left the engine. That order is
//! the one `idToClusterMap`, a `HashMap<Integer, Cluster>`, iterates in, and the members of a
//! seeded cluster come out of `HashSet<Integer>` copies; both are [`JavaHashMap`] here, whose
//! layout is the measured one. [`crate::sv_cluster::cluster`] answers only which records belong
//! together.
//!
//! # A cluster is closed by a position, not by a contig
//!
//! Every cluster carries the largest start an item may have and still join it. A new item past
//! that position closes the cluster, which is collapsed there and then, once the item is placed.
//! A new contig closes everything.
//!
//! # Two linkages beside the canonical one
//!
//! `CNVLinkage` pads each record by a fraction of its OWN length and joins depth-only copy-number
//! records whose padded intervals overlap; one carrier on both sides must also have lost or gained
//! the same number of copies. `BinnedCNVLinkage` pads by whole bins of the model's intervals
//! instead, and lets any item on the contig join, since its bound is the contig's length.

use std::cell::Cell;
use std::collections::VecDeque;

use gatk_engine::java_hash::{JavaHashCode, JavaHashMap};
use gatk_engine::variant_getters::genotype_int;
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::attributes::AttributeError;
use htsjdk_vcf::variant::Genotype;

use crate::sv_cluster::{CallRecord, Linkage};
use crate::sv_collapser::{is_carrier, Member};
use crate::sv_stratify::SvType;

/// A refusal raised inside an engine or a linkage, as the Java class and message.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EngineError {
    pub class: &'static str,
    pub message: String,
}

impl EngineError {
    fn illegal_state(message: String) -> Self {
        EngineError {
            class: "java.lang.IllegalStateException",
            message,
        }
    }

    fn illegal_argument(message: String) -> Self {
        EngineError {
            class: "java.lang.IllegalArgumentException",
            message,
        }
    }
}

impl From<AttributeError> for EngineError {
    fn from(error: AttributeError) -> EngineError {
        EngineError {
            class: error.class(),
            message: error.message(),
        }
    }
}

/// `SVClusterLinkage`.
pub trait EngineLinkage {
    /// What the linkage reads off an item, worked out once when the item enters the engine rather
    /// than at each of the pairs it is tested in.
    type Key;
    fn key(&self, item: &Member) -> Self::Key;
    fn are_clusterable(
        &self,
        a: &Member,
        a_key: &Self::Key,
        b: &Member,
        b_key: &Self::Key,
    ) -> Result<bool, EngineError>;
    fn max_clusterable_start(&self, item: &Member, key: &Self::Key) -> Result<i32, EngineError>;
}

/// `SVClusterEngine.CLUSTERING_TYPE`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ClusteringType {
    SingleLinkage,
    MaxClique,
}

/// A list of item ids as a hash key, `List.hashCode` being the one its Javadoc specifies.
#[derive(Debug, Clone, PartialEq)]
struct IdList(Vec<i32>);

impl JavaHashCode for IdList {
    fn java_hash_code(&self) -> i32 {
        let mut hash: i32 = 1;
        for id in &self.0 {
            hash = hash.wrapping_mul(31).wrapping_add(*id);
        }
        hash
    }
}

#[derive(Debug, Clone)]
struct Cluster {
    max_clusterable_start: i32,
    items: Vec<i32>,
}

/// `new HashSet<>(collection)`'s iteration order over item ids.
fn hash_set_order(items: &[i32]) -> Vec<i32> {
    JavaHashMap::<i32, ()>::copy_of(items.iter())
        .keys()
        .copied()
        .collect()
}

/// One entry of `idToItemMap`: the item while a cluster still holds it, its linkage key, its own
/// `getMaxClusterableStartingPosition`, and how many open clusters hold it.
struct Item<K> {
    held: Option<Box<(Member, K)>>,
    max_clusterable_start: i32,
    clusters: u32,
    /// The call of [`Engine::cluster`] that last tested the item (`distinct`) and the one that
    /// found it linked, so that neither is a list search.
    tested: Cell<u32>,
    linked: Cell<u32>,
}

/// `SVClusterEngine`, one item at a time. What leaves it is each closed cluster's members, in the
/// order the engine collapses them; the caller collapses.
///
/// `processCluster` drops every item no open cluster holds any more, which is what bounds the
/// engine's memory to the clusters still open; the count of holders per item is that rule.
pub struct Engine<L: EngineLinkage> {
    clustering: ClusteringType,
    pub linkage: L,
    clusters: JavaHashMap<i32, Cluster>,
    /// The items from id `first_item` on: the ones before it have all left the engine.
    items: VecDeque<Item<L::Key>>,
    first_item: i32,
    current_contig: Option<String>,
    last_start: i32,
    next_cluster: i32,
    round: u32,
}

impl<L: EngineLinkage> Engine<L> {
    pub fn new(clustering: ClusteringType, linkage: L) -> Self {
        Engine {
            clustering,
            linkage,
            clusters: JavaHashMap::new(),
            items: VecDeque::new(),
            first_item: 0,
            current_contig: None,
            last_start: 0,
            next_cluster: 0,
            round: 0,
        }
    }

    /// `addAndFlush`.
    pub fn add_and_flush(&mut self, item: Member) -> Result<Vec<Vec<Member>>, EngineError> {
        if self.current_contig.as_deref() != Some(item.call.contig_a.as_str()) {
            let result = self.flush();
            self.current_contig = Some(item.call.contig_a.clone());
            self.last_start = 0;
            let id = self.register(item)?;
            self.seed(vec![id]);
            return Ok(result);
        }
        let id = self.register(item)?;
        let to_process = self.cluster(id)?;
        Ok(to_process
            .into_iter()
            .map(|cluster| self.process(cluster))
            .collect())
    }

    /// `flush`: every open cluster, in the map's order.
    pub fn flush(&mut self) -> Vec<Vec<Member>> {
        let ids: Vec<i32> = self.clusters.keys().copied().collect();
        let result = ids.into_iter().map(|id| self.process(id)).collect();
        self.items.clear();
        self.first_item = 0;
        self.next_cluster = 0;
        result
    }

    fn register(&mut self, item: Member) -> Result<i32, EngineError> {
        if item.call.position_a < self.last_start {
            return Err(EngineError::illegal_state(
                "Items must be added in order of increasing start coordinate".to_string(),
            ));
        }
        self.last_start = item.call.position_a;
        let key = self.linkage.key(&item);
        let max_clusterable_start = self.linkage.max_clusterable_start(&item, &key)?;
        self.items.push_back(Item {
            held: Some(Box::new((item, key))),
            max_clusterable_start,
            clusters: 0,
            tested: Cell::new(0),
            linked: Cell::new(0),
        });
        Ok(self.first_item + self.items.len() as i32 - 1)
    }

    /// The first item an open cluster holds, which starts no later than any other: every cluster
    /// still to be closed is made of it and of later ones.
    pub fn first_held(&self) -> Option<&Member> {
        (self.items.front()?.held.as_deref()).map(|(member, _)| member)
    }

    fn item(&self, id: i32) -> &Item<L::Key> {
        &self.items[(id - self.first_item) as usize]
    }

    fn item_mut(&mut self, id: i32) -> &mut Item<L::Key> {
        &mut self.items[(id - self.first_item) as usize]
    }

    fn held(&self, id: i32) -> &(Member, L::Key) {
        self.item(id)
            .held
            .as_ref()
            .expect("an item an open cluster holds")
    }

    /// `getMaxClusterableStartingPositionByIds`. Its check that the items share one contig always
    /// passes here: a new contig flushes the engine before its first item is registered.
    fn max_start_of(&self, ids: &[i32]) -> i32 {
        ids.iter()
            .map(|id| self.item(*id).max_clusterable_start)
            .fold(i32::MIN, i32::max)
    }

    /// A new cluster under the next id, holding `items`.
    fn seed(&mut self, items: Vec<i32>) {
        for id in &items {
            self.item_mut(*id).clusters += 1;
        }
        let max_clusterable_start = self.max_start_of(&items);
        let id = self.next_cluster;
        self.next_cluster += 1;
        self.clusters.insert(
            id,
            Cluster {
                max_clusterable_start,
                items,
            },
        );
    }

    /// The `linked` set: each item an open cluster holds, `distinct`, tested once against `id`.
    fn mark_linked(&self, id: i32, round: u32) -> Result<(), EngineError> {
        let (item, key) = self.held(id);
        for (_, cluster) in self.clusters.iter() {
            for other in &cluster.items {
                let marks = self.item(*other);
                if *other == id || marks.tested.replace(round) == round {
                    continue;
                }
                let (other_item, other_key) = self.held(*other);
                if self
                    .linkage
                    .are_clusterable(item, key, other_item, other_key)?
                {
                    marks.linked.set(round);
                }
            }
        }
        Ok(())
    }

    fn cluster(&mut self, id: i32) -> Result<Vec<i32>, EngineError> {
        // A fresh stamp per call: `tested` and `linked` hold the round an item was last marked in.
        self.round = self.round.wrapping_add(1);
        if self.round == 0 {
            for item in &self.items {
                item.tested.set(0);
                item.linked.set(0);
            }
            self.round = 1;
        }
        let round = self.round;
        self.mark_linked(id, round)?;
        let is_linked = |item: &i32| self.item(*item).linked.get() == round;
        let position = self.held(id).0.call.position_a;
        let mut to_process = Vec::new();
        let mut to_augment = Vec::new();
        let mut to_seed: JavaHashMap<IdList, ()> = JavaHashMap::new();
        for (cluster_id, cluster) in self.clusters.iter() {
            if position > cluster.max_clusterable_start {
                to_process.push(*cluster_id);
                continue;
            }
            match self.clustering {
                ClusteringType::MaxClique => {
                    let linked_here: Vec<i32> =
                        cluster.items.iter().copied().filter(is_linked).collect();
                    if linked_here.len() == cluster.items.len() {
                        to_augment.push(*cluster_id);
                    } else if !linked_here.is_empty() {
                        to_seed.insert(IdList(linked_here), ());
                    }
                }
                ClusteringType::SingleLinkage => {
                    if cluster.items.iter().any(is_linked) {
                        to_augment.push(*cluster_id);
                    }
                }
            }
        }

        if !to_seed.is_empty() {
            let mut triggered: Vec<Vec<i32>> =
                to_seed.keys().map(|list| hash_set_order(&list.0)).collect();
            for cluster_id in &to_augment {
                let items = &self.clusters.get(cluster_id).expect("a cluster").items;
                triggered.push(hash_set_order(items));
            }
            triggered.sort_by_key(Vec::len);
            for index in 0..triggered.len() {
                let seed = &triggered[index];
                let is_subset = triggered[index + 1..]
                    .iter()
                    .any(|other| seed.iter().all(|item| other.contains(item)));
                if !is_subset {
                    let mut items = seed.clone();
                    items.push(id);
                    self.seed(items);
                }
            }
        }

        match self.clustering {
            ClusteringType::SingleLinkage => {
                if !to_augment.is_empty() {
                    // `combineClusters`: the clusters' items, distinct, in the order listed. Single
                    // linkage clusters never share an item, so `distinct` has nothing to drop.
                    let mut items: Vec<i32> = Vec::new();
                    for cluster_id in &to_augment {
                        let removed = self.clusters.remove(cluster_id).expect("a cluster");
                        for item in removed.items {
                            self.item_mut(item).clusters -= 1;
                            debug_assert_eq!(self.item(item).clusters, 0);
                            items.push(item);
                        }
                    }
                    items.push(id);
                    self.seed(items);
                }
            }
            ClusteringType::MaxClique => {
                let start = self.item(id).max_clusterable_start;
                for cluster_id in &to_augment {
                    let cluster = self.clusters.get_mut(cluster_id).expect("a cluster");
                    cluster.items.push(id);
                    cluster.max_clusterable_start = cluster.max_clusterable_start.max(start);
                    self.item_mut(id).clusters += 1;
                }
            }
        }
        if to_augment.is_empty() && to_seed.is_empty() {
            self.seed(vec![id]);
        }
        Ok(to_process)
    }

    /// `processCluster`: the cluster leaves the map, and each of its items leaves the engine with
    /// it unless another open cluster still holds it.
    fn process(&mut self, cluster_id: i32) -> Vec<Member> {
        let cluster = self.clusters.remove(&cluster_id).expect("a cluster");
        let members = cluster
            .items
            .iter()
            .map(|id| {
                let item = self.item_mut(*id);
                item.clusters -= 1;
                if item.clusters == 0 {
                    item.held.take().expect("a held item").0
                } else {
                    item.held.as_ref().expect("a held item").0.clone()
                }
            })
            .collect();
        while self.items.front().is_some_and(|item| item.held.is_none()) {
            self.items.pop_front();
            self.first_item += 1;
        }
        members
    }
}

/// `SVCallRecord.isDepthOnly`.
pub fn is_depth_only(member: &Member) -> bool {
    member.call.algorithms.len() == 1
        && member.call.algorithms[0] == crate::sv_cluster::DEPTH_ALGORITHM
}

fn is_simple_cnv(member: &Member) -> bool {
    matches!(member.call.sv_type, SvType::Del | SvType::Dup | SvType::Cnv)
}

fn has_alt(member: &Member) -> bool {
    member
        .alleles
        .iter()
        .any(|allele| !allele.is_no_call() && !allele.is_reference())
}

/// `getCarrierSampleSet`, in genotype order.
fn carriers(member: &Member) -> Result<Vec<String>, EngineError> {
    carrier_samples(member.call.sv_type, has_alt(member), &member.genotypes)
}

/// [`carriers`] of a record given by its parts.
pub fn carrier_samples(
    sv_type: SvType,
    alt: bool,
    genotypes: &[Genotype],
) -> Result<Vec<String>, EngineError> {
    let mut out = Vec::new();
    for genotype in genotypes {
        let carrier = is_carrier(sv_type, alt, genotype).map_err(|error| EngineError {
            class: error.class(),
            message: error.message(),
        })?;
        if carrier && !out.contains(&genotype.sample_name) {
            out.push(genotype.sample_name.clone());
        }
    }
    Ok(out)
}

fn has_extended(genotype: &Genotype, key: &str) -> bool {
    genotype.extended.iter().any(|(name, _)| name == key)
}

/// `SVClusterLinkage.getCopyState`.
fn copy_state(genotype: Option<&Genotype>, matched: Option<&Genotype>) -> Result<i32, EngineError> {
    match genotype {
        None => match matched {
            Some(matched) => Ok(genotype_int(matched, "ECN", -1)?),
            None => Err(EngineError::illegal_argument(
                "Both genotypes are null".to_string(),
            )),
        },
        Some(genotype) => Ok(genotype_int(
            genotype,
            "CN",
            genotype_int(genotype, "RD_CN", -1)?,
        )?),
    }
}

/// `SVClusterLinkage.hasSampleOverlap`.
pub fn has_sample_overlap(a: &Member, b: &Member, minimum: f64) -> Result<bool, EngineError> {
    if minimum <= 0.0 || minimum.is_nan() {
        return Ok(true);
    }
    if a.call.sv_type == SvType::Cnv || b.call.sv_type == SvType::Cnv {
        let mut samples: Vec<&str> = Vec::new();
        for genotype in a.genotypes.iter().chain(b.genotypes.iter()) {
            if !samples.contains(&genotype.sample_name.as_str()) {
                samples.push(&genotype.sample_name);
            }
        }
        if samples.is_empty() {
            return Ok(true);
        }
        let mut matches = 0;
        for sample in &samples {
            let genotype_a = a.genotypes.iter().find(|g| g.sample_name == *sample);
            let genotype_b = b.genotypes.iter().find(|g| g.sample_name == *sample);
            if copy_state(genotype_a, genotype_b)? == copy_state(genotype_b, genotype_a)? {
                matches += 1;
            }
        }
        return Ok(f64::from(matches) / samples.len() as f64 >= minimum);
    }
    let samples_a = carriers(a)?;
    let samples_b = carriers(b)?;
    let denominator = samples_a.len().max(samples_b.len());
    if denominator == 0 {
        return Ok(true);
    }
    let shared = samples_a.iter().filter(|s| samples_b.contains(s)).count();
    Ok(shared as f64 / denominator as f64 >= minimum)
}

/// `SVCallRecordUtils.sortAlleles`: by display string.
fn sorted_alleles(alleles: &[Allele]) -> Vec<String> {
    let mut out: Vec<String> = alleles.iter().map(Allele::display_string).collect();
    out.sort();
    out
}

/// A contig's length in the dictionary.
fn contig_length(dictionary: &[(String, i32)], contig: &str) -> i32 {
    dictionary
        .iter()
        .find(|(name, _)| name == contig)
        .map(|(_, length)| *length)
        .unwrap_or(0)
}

/// How a CNV linkage pads a record: by a fraction of its length, or by whole model bins.
#[derive(Debug, Clone)]
pub enum Padding {
    Fraction,
    /// The model's call intervals as (contig index, start, end), in their list order.
    Bins(Vec<(usize, i32, i32)>),
}

/// `CNVLinkage` and `BinnedCNVLinkage`.
#[derive(Debug, Clone)]
pub struct CnvLinkage {
    pub dictionary: Vec<(String, i32)>,
    pub padding_fraction: f64,
    pub min_sample_overlap: f64,
    pub padding: Padding,
}

impl CnvLinkage {
    fn contig_index(&self, contig: &str) -> usize {
        self.dictionary
            .iter()
            .position(|(name, _)| name == contig)
            .unwrap_or(usize::MAX)
    }

    /// `getPaddedRecordInterval`, as (start, end), and the refusal of one that is off its contig.
    fn padded(&self, member: &Member) -> Result<(i32, i32), EngineError> {
        let contig = &member.call.contig_a;
        let (start, end) = (member.call.position_a, member.call.position_b);
        let length = contig_length(&self.dictionary, contig);
        let (padded_start, padded_end) = match &self.padding {
            Padding::Fraction => {
                let padding = (self.padding_fraction * f64::from(end - start + 1)) as i32;
                if padding < 0 {
                    return Err(EngineError::illegal_argument(
                        "padding must be >= 0".to_string(),
                    ));
                }
                // Java's own arithmetic, which goes round.
                (start.wrapping_sub(padding), end.wrapping_add(padding))
            }
            Padding::Bins(bins) => {
                let index = self.contig_index(contig);
                let key = |bin: &(usize, i32, i32)| (bin.0, bin.1, bin.2);
                // `TreeMap<GenomeLoc, Integer>`: the map is sorted by locus, and each entry's value
                // is its position in the list.
                let mut sorted: Vec<(usize, &(usize, i32, i32))> =
                    bins.iter().enumerate().collect();
                sorted.sort_by_key(|(_, bin)| key(bin));
                let start_bin = sorted
                    .iter()
                    .find(|(_, bin)| key(bin) >= (index, start, start))
                    .map(|(at, _)| *at);
                let Some(start_index) = start_bin else {
                    return Err(EngineError::illegal_state(format!(
                        "Call start {contig}:{start} for  call at {contig}:{start}-{end} not found in model call intervals."
                    )));
                };
                let end_bin = sorted
                    .iter()
                    .rev()
                    .find(|(_, bin)| key(bin) <= (index, end, end))
                    .map(|(at, _)| *at);
                let Some(end_index) = end_bin else {
                    return Err(EngineError::illegal_state(format!(
                        "Call end {contig}:{end} for call at {contig}:{start}-{end} not found in model call intervals."
                    )));
                };
                let (start_index, end_index) = (start_index as i32, end_index as i32);
                let bins_in_call = end_index - start_index + 1;
                if bins_in_call <= 0 {
                    return Err(EngineError::illegal_state(format!(
                        "Copy number call at {contig}:{start}-{end} does not align with supplied model calling intervals. Use the filtered intervals input from GermlineCNVCaller for this cohort/model."
                    )));
                }
                let pad = java_round(f64::from(bins_in_call) * self.padding_fraction) as i32;
                // A fraction below zero can ask for a bin that is not there.
                let bin = |at: i32| {
                    let held = usize::try_from(at).ok().and_then(|at| bins.get(at));
                    held.ok_or_else(|| EngineError {
                        class: "java.lang.IndexOutOfBoundsException",
                        message: format!("Index {at} out of bounds for length {}", bins.len()),
                    })
                };
                let first = bin(start_index.wrapping_sub(pad).max(0))?;
                let last = bin(end_index.wrapping_add(pad).min(bins.len() as i32 - 1))?;
                (
                    if first.0 == index { first.1 } else { start },
                    if last.0 == index { last.2 } else { end },
                )
            }
        };
        // `IntervalUtils.trimIntervalToContig`.
        let (trimmed_start, trimmed_end) = (padded_start.max(1), padded_end.min(length));
        if trimmed_start > length || trimmed_end < 1 {
            return Err(EngineError::illegal_argument(format!(
                "Invalid interval {contig}:{start}-{end} for record {}",
                member.call.id
            )));
        }
        if trimmed_start > trimmed_end {
            return Err(EngineError::illegal_argument(format!(
                "Invalid interval. Contig:{contig} start:{trimmed_start} end:{trimmed_end}"
            )));
        }
        Ok((trimmed_start, trimmed_end))
    }
}

/// `Math.round(double)` as its Javadoc specifies it: the closest long, ties toward positive infinity.
fn java_round(value: f64) -> i64 {
    (value + 0.5).floor() as i64
}

impl EngineLinkage for CnvLinkage {
    type Key = ();

    fn key(&self, _item: &Member) {}

    fn are_clusterable(&self, a: &Member, _: &(), b: &Member, _: &()) -> Result<bool, EngineError> {
        if !is_depth_only(a) || !is_depth_only(b) {
            return Ok(false);
        }
        if !is_simple_cnv(a) || !is_simple_cnv(b) {
            return Ok(false);
        }
        if a.call.contig_a != a.call.contig_b {
            return Err(EngineError::illegal_state(
                "Variant A is a CNV but interchromosomal".to_string(),
            ));
        }
        if b.call.contig_a != b.call.contig_b {
            return Err(EngineError::illegal_state(
                "Variant B is a CNV but interchromosomal".to_string(),
            ));
        }
        if a.call.sv_type != b.call.sv_type {
            return Ok(false);
        }
        let interval_a = self.padded(a)?;
        let interval_b = self.padded(b)?;
        let overlaps = a.call.contig_a == b.call.contig_a
            && interval_a.0 <= interval_b.1
            && interval_b.0 <= interval_a.1;
        if !overlaps {
            return Ok(false);
        }
        if !has_sample_overlap(a, b, self.min_sample_overlap)? {
            return Ok(false);
        }
        let carriers_a = carriers(a)?;
        let carriers_b = carriers(b)?;
        let mut sorted_a = carriers_a.clone();
        let mut sorted_b = carriers_b.clone();
        sorted_a.sort();
        sorted_b.sort();
        if carriers_a.len() == 1 && sorted_a == sorted_b {
            let sample = &carriers_a[0];
            let genotype_a = a.genotypes.iter().find(|g| g.sample_name == *sample);
            let genotype_b = b.genotypes.iter().find(|g| g.sample_name == *sample);
            if let (Some(genotype_a), Some(genotype_b)) = (genotype_a, genotype_b) {
                if has_extended(genotype_a, "CN") && has_extended(genotype_b, "CN") {
                    let delta_a = genotype_a.ploidy() as i32 - genotype_int(genotype_a, "CN", 0)?;
                    let delta_b = genotype_b.ploidy() as i32 - genotype_int(genotype_b, "CN", 0)?;
                    if delta_a != delta_b {
                        return Ok(false);
                    }
                } else if sorted_alleles(&genotype_a.alleles) != sorted_alleles(&genotype_b.alleles)
                {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    fn max_clusterable_start(&self, item: &Member, _: &()) -> Result<i32, EngineError> {
        let length = contig_length(&self.dictionary, &item.call.contig_a);
        if let Padding::Bins(_) = self.padding {
            return Ok(length);
        }
        if !is_simple_cnv(item) {
            return Ok(0);
        }
        let call_length = item.call.length.unwrap_or(0);
        let theoretical = ((f64::from(item.call.position_b)
            + self.padding_fraction * f64::from(call_length + length))
            / (1.0 + self.padding_fraction))
            .floor() as i32;
        Ok(theoretical.min(length))
    }
}

/// `CanonicalSVLinkage` over collapser members.
#[derive(Debug, Clone)]
pub struct CanonicalLinkage {
    pub dictionary: Vec<(String, i32)>,
    pub linkage: Linkage,
}

impl EngineLinkage for CanonicalLinkage {
    /// The record the linkage reads, and the length of its contig.
    type Key = (CallRecord, i32);

    fn key(&self, member: &Member) -> (CallRecord, i32) {
        let record = CallRecord {
            id: member.call.id.clone(),
            sv_type: member.call.sv_type,
            contig_a: member.call.contig_a.clone(),
            position_a: member.call.position_a,
            contig_b: member.call.contig_b.clone(),
            position_b: member.call.position_b,
            strand_a: member.call.strand_a,
            strand_b: member.call.strand_b,
            length: member.call.length,
            algorithms: member.call.algorithms.clone(),
            // The sample overlap is tested on the members, in `are_clusterable`.
            carriers: Vec::new(),
            cpx_subtype: member.call.cpx_subtype.clone(),
            cpx_intervals: member.call.cpx_intervals.clone(),
        };
        let length = contig_length(&self.dictionary, &record.contig_a);
        (record, length)
    }

    fn are_clusterable(
        &self,
        a: &Member,
        (record_a, _): &(CallRecord, i32),
        b: &Member,
        (record_b, _): &(CallRecord, i32),
    ) -> Result<bool, EngineError> {
        if !self
            .linkage
            .without_samples()
            .are_clusterable(record_a, record_b)
        {
            return Ok(false);
        }
        let threshold = self
            .linkage
            .parameters_for(record_a, record_b)
            .map_or(0.0, |parameters| parameters.sample_overlap);
        has_sample_overlap(a, b, threshold)
    }

    fn max_clusterable_start(
        &self,
        _: &Member,
        (record, length): &(CallRecord, i32),
    ) -> Result<i32, EngineError> {
        Ok(self.linkage.max_clusterable_start(record, *length))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sv_call_record::SvCallRecord;

    fn member(id: &str, sv_type: SvType, start: i32, length: i32, algorithm: &str) -> Member {
        Member {
            call: SvCallRecord {
                id: id.to_string(),
                contig_a: "chr1".to_string(),
                position_a: start,
                strand_a: None,
                contig_b: "chr1".to_string(),
                position_b: start + length - 1,
                strand_b: None,
                sv_type,
                cpx_subtype: None,
                cpx_intervals: Vec::new(),
                length: Some(length),
                evidence: Vec::new(),
                algorithms: vec![algorithm.to_string()],
                attributes: Vec::new(),
                log10_p_error: None,
            },
            alleles: Vec::new(),
            genotypes: Vec::new(),
            filters: Vec::new(),
        }
    }

    fn engine(clustering: ClusteringType) -> Engine<CanonicalLinkage> {
        Engine::new(
            clustering,
            CanonicalLinkage {
                dictionary: vec![("chr1".to_string(), 1_000_000)],
                linkage: Linkage::default(),
            },
        )
    }

    /// Every group the engine hands out, as member ids, in the order it hands them out.
    fn emitted(mut engine: Engine<CanonicalLinkage>, items: Vec<Member>) -> Vec<Vec<String>> {
        let mut out = Vec::new();
        for item in items {
            out.extend(engine.add_and_flush(item).expect("ordered items"));
        }
        out.extend(engine.flush());
        out.into_iter()
            .map(|group| group.into_iter().map(|member| member.call.id).collect())
            .collect()
    }

    /// Two records at one start, too different to cluster: the shorter one's cluster can be joined
    /// only up to 92 bases on, the longer one's up to 420, so a record at +200 closes the shorter
    /// one first although it was added second. The output sorts by start alone and stably, so this
    /// is the order they are written in (`chr20:54902774` of the cohort test set).
    #[test]
    fn a_shorter_record_added_later_leaves_first() {
        let items = vec![
            member("long", SvType::Del, 1000, 841, "wham"),
            member("short", SvType::Del, 1000, 185, "manta"),
            member("next", SvType::Del, 1200, 100, "manta"),
        ];
        let expected = vec![vec!["short"], vec!["long"], vec!["next"]];
        for clustering in [ClusteringType::SingleLinkage, ClusteringType::MaxClique] {
            assert_eq!(emitted(engine(clustering), items.clone()), expected);
        }
    }

    /// A CNV links a deletion and a duplication that do not link with each other: max clique
    /// writes it in two clusters, and both get the whole record.
    #[test]
    fn an_item_in_two_max_cliques_leaves_with_both() {
        let items = vec![
            member("del", SvType::Del, 1000, 1001, "depth"),
            member("cnv", SvType::Cnv, 1000, 1001, "depth"),
            member("dup", SvType::Dup, 1000, 1001, "depth"),
        ];
        assert_eq!(
            emitted(engine(ClusteringType::MaxClique), items.clone()),
            vec![vec!["del", "cnv"], vec!["cnv", "dup"]]
        );
        assert_eq!(
            emitted(engine(ClusteringType::SingleLinkage), items),
            vec![vec!["del", "cnv", "dup"]]
        );
    }

    #[test]
    fn an_item_before_the_last_start_is_refused() {
        let mut engine = engine(ClusteringType::SingleLinkage);
        engine
            .add_and_flush(member("a", SvType::Del, 1000, 100, "manta"))
            .unwrap();
        engine
            .add_and_flush(member("b", SvType::Del, 1100, 100, "manta"))
            .unwrap();
        let refused = engine
            .add_and_flush(member("c", SvType::Del, 1050, 100, "manta"))
            .unwrap_err();
        assert_eq!(
            refused.message,
            "Items must be added in order of increasing start coordinate"
        );
    }
}
