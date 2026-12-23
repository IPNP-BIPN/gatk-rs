//! `PathSeqBuildReferenceTaxonomy`, ported from the tool, `PSBuildReferenceTaxonomyUtils`,
//! `PSTree` and `PSPathogenReferenceTaxonProperties` (GATK 4.6.2.0).
//!
//! The NCBI taxonomy dump and one or two accession catalogs turned into the tree PathSeq scores
//! against, trimmed to the taxa the reference actually holds. The tool writes a Kryo serialisation
//! of the tree and the map beside it; the bytes are [`crate::pathseq_kryo`]'s.
//!
//! # Every map the file's order passes through is a `HashMap`
//!
//! The database carries its nodes, each node's children and the contig-to-taxon map in their
//! maps' own iteration order, and those orders are set upstream: the order the properties map
//! hands `addNode` its taxa decides where each node lands in the tree's map, and the order a
//! taxon's contigs come out of ITS map decides the order they reach the output one. So every
//! collection on that path is a [`JavaHashMap`], built with the constructor the reference uses,
//! because the capacity a map was built with is part of its order:
//!
//! - the properties map and the output map are `new HashMap<>()`;
//! - a taxon's contigs are `new HashMap<>(SVUtils.hashMapCapacity(1))`, which is TWO buckets;
//! - `retainNodes` rebuilds the tree as `new HashMap<>(idsToKeep.size())` and every node's children
//!   as `new HashSet<>(children)` before removing the ones it drops. It runs THREE times, the
//!   middle one inside `checkStructure`, and each run re-sizes every table.
//!
//! Sets consulted only for membership (the reachable nodes, the relevant ones, the accessions not
//! found) are ordinary sets: their order reaches nothing.
//!
//! # The map is keyed by the contig name, not by the accession
//!
//! ```java
//! addReferenceAccessionToTaxon(taxId, nameAndLength._1, nameAndLength._2, taxIdToProperties);
//! ```
//!
//! `nameAndLength._1` is the record's NAME. The accession is only ever the key the catalog is
//! searched with; what lands in the taxon's list, and therefore in the map the tool writes, is the
//! whole contig name. An entry looks up as `ref|NC_BACT.1|`, not as `NC_BACT.1`, and anything
//! reading that map has to know the reference's naming rather than NCBI's.
//!
//! # A reference name is read for `taxid|` first
//!
//! ```java
//! for (int i = 0; i < tokens.length - 1 && recordTaxId == PSTree.NULL_NODE; i++) {
//!     if (tokens[i].equals("ref")) { recordAccession = tokens[i + 1]; }
//!     else if (tokens[i].equals("taxid")) { recordTaxId = parseTaxonId(tokens[i + 1]); }
//! }
//! ```
//!
//! The loop stops at the first taxon id, so a name carrying both `ref|` and `taxid|` is placed by
//! its taxon and its accession is never looked up. A name carrying neither falls back to the first
//! WORD of the first bar-delimited token.
//!
//! # A blank line ends a catalog
//!
//! `while ((line = reader.readLine()) != null && !line.isEmpty())` stops on the first empty line, so
//! everything after it is invisible and its contigs are merely reported as not found. A line with
//! too few columns, on the other hand, is a refusal, and its message says GenBank whatever format
//! was being read.
//!
//! # The length filter is on the map, not the tree
//!
//! `--min-non-virus-contig-length` decides which contigs reach the map; the tree's node lengths
//! were summed before it ran and still count the contigs it drops. So a node can carry a length no
//! reachable contig accounts for. A contig whose path holds the virus node, 10239, is never
//! dropped whatever its length.

use gatk_engine::java_hash::{HashOrderError, JavaHashMap};
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::io::BufRead;

/// `PSTree.NULL_NODE`.
pub const NULL_NODE: i32 = 0;

/// `PSTaxonomyConstants.ROOT_ID`.
pub const ROOT_ID: i32 = 1;

/// `PSTaxonomyConstants.VIRUS_ID`, the node the length filter is exempted by.
pub const VIRUS_ID: i32 = 10239;

/// What the run refuses.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TaxonomyError {
    /// `parseTaxonId` on anything that is not an integer.
    NotAnInteger { value: String },
    /// A catalog line with fewer columns than the format needs. The message names GenBank whatever
    /// the format was.
    TooFewColumns {
        expected: usize,
        found: usize,
        line: u64,
    },
    /// Neither catalog given.
    NoCatalog,
    /// Nothing in the reference landed on a taxon.
    NoRelevantTaxa,
    /// A names or nodes line with too few columns.
    MalformedDump { file: &'static str, found: usize },
    /// An `IOException` out of a file already open.
    Unreadable { file: &'static str },
}

impl TaxonomyError {
    pub fn java_class(&self) -> &str {
        "org.broadinstitute.hellbender.exceptions.UserException$BadInput"
    }

    /// The message as `UserException.BadInput` prints it, its "Bad input: " prefix included.
    pub fn message(&self) -> String {
        let body = match self {
            TaxonomyError::Unreadable { file } => return format!("Error reading from {file} file"),
            TaxonomyError::NotAnInteger { value } => {
                format!("Expected taxonomy ID to be an integer but found \"{value}\"")
            }
            TaxonomyError::TooFewColumns {
                expected,
                found,
                line,
            } => format!(
                "Expected at least {expected} tab-delimited columns in GenBank catalog file, \
                 but only found {found} on line {line}"
            ),
            TaxonomyError::NoCatalog => {
                "At least one of --refseq-catalog or --genbank-catalog must be specified"
                    .to_string()
            }
            TaxonomyError::NoRelevantTaxa => {
                "Did not find any taxa corresponding to reference sequence names.\n\n\
                 Check that reference names follow one of the required formats:\n\n\
                 \t...|ref|<accession.version>|...\n\
                 \t...|taxid|<taxonomy_id>|...\n\
                 \t<accession.version><mask>..."
                    .to_string()
            }
            TaxonomyError::MalformedDump { file, found } => format!(
                "Expected at least {} columns in tax dump {file} file but found {found}",
                if *file == "names" { 4 } else { 3 }
            ),
        };
        format!("Bad input: {body}")
    }
}

/// `parseTaxonId`.
fn parse_taxon_id(value: &str) -> Result<i32, TaxonomyError> {
    value
        .parse::<i32>()
        .map_err(|_| TaxonomyError::NotAnInteger {
            value: value.to_string(),
        })
}

/// `String.split("\\s*\\|\\s*")`, whose trailing empty fields Java drops unless nothing was split.
fn split_bars(text: &str) -> Vec<&str> {
    let space = |c: char| matches!(c, ' ' | '\t' | '\n' | '\x0b' | '\x0c' | '\r');
    let mut fields: Vec<&str> = text.split('|').collect();
    let last = fields.len() - 1;
    for (at, field) in fields.iter_mut().enumerate() {
        if at > 0 {
            *field = field.trim_start_matches(space);
        }
        if at < last {
            *field = field.trim_end_matches(space);
        }
    }
    while last > 0 && fields.last().is_some_and(|field| field.is_empty()) {
        fields.pop();
    }
    fields
}

/// `look` at each line of `reader`, `file` to the user, until it says there is no more to see.
fn each_line(
    mut reader: impl BufRead,
    file: &'static str,
    mut look: impl FnMut(&str) -> Result<bool, TaxonomyError>,
) -> Result<(), TaxonomyError> {
    let unreadable = |_| TaxonomyError::Unreadable { file };
    let mut line = Vec::new();
    loop {
        line.clear();
        if (reader.read_until(b'\n', &mut line)).map_err(unreadable)? == 0 {
            return Ok(());
        }
        let text = line.strip_suffix(b"\n").unwrap_or(&line);
        let text = text.strip_suffix(b"\r").unwrap_or(text);
        if !look(&String::from_utf8_lossy(text))? {
            return Ok(());
        }
    }
}

/// `PSPathogenReferenceTaxonProperties`.
#[derive(Debug, Clone)]
pub struct TaxonProperties {
    pub name: Option<String>,
    pub rank: Option<String>,
    pub parent: i32,
    /// The running total, which `addAccession` adds to whether or not the name was already there.
    pub length: i64,
    /// `new HashMap<>(SVUtils.hashMapCapacity(1))`, which asks for two buckets.
    pub accessions: JavaHashMap<String, i64>,
}

impl Default for TaxonProperties {
    fn default() -> Self {
        TaxonProperties {
            name: None,
            rank: None,
            parent: NULL_NODE,
            length: 0,
            accessions: JavaHashMap::with_capacity(2),
        }
    }
}

impl TaxonProperties {
    fn named(name: &str) -> Self {
        TaxonProperties {
            name: Some(name.to_string()),
            ..Default::default()
        }
    }

    fn add_accession(&mut self, name: &str, length: i64) {
        self.accessions.insert(name.to_string(), length);
        self.length += length;
    }
}

/// `addReferenceAccessionToTaxon`: `putIfAbsent`, then the accession.
fn add_reference_accession(
    properties: &mut JavaHashMap<i32, TaxonProperties>,
    tax_id: i32,
    name: &str,
    length: i64,
) {
    if !properties.contains_key(&tax_id) {
        properties.insert(tax_id, TaxonProperties::default());
    }
    properties
        .get_mut(&tax_id)
        .expect("just inserted")
        .add_accession(name, length);
}

/// One node of `PSTree`.
#[derive(Debug, Clone, Default)]
pub struct TreeNode {
    pub name: Option<String>,
    pub rank: Option<String>,
    pub parent: i32,
    pub length: i64,
    /// A `HashSet<Integer>`, so its order is the file's.
    pub children: JavaHashMap<i32, ()>,
}

/// `PSTree`.
#[derive(Debug, Clone)]
pub struct PsTree {
    root: i32,
    nodes: JavaHashMap<i32, TreeNode>,
}

impl PsTree {
    pub fn new(root: i32) -> Self {
        let mut nodes = JavaHashMap::new();
        nodes.insert(
            root,
            TreeNode {
                name: Some("root".to_string()),
                rank: Some("root".to_string()),
                parent: NULL_NODE,
                length: 0,
                children: JavaHashMap::new(),
            },
        );
        PsTree { root, nodes }
    }

    /// `addNode`, which creates a placeholder for a parent it has not seen.
    pub fn add_node(&mut self, id: i32, name: &str, parent: i32, length: i64, rank: &str) {
        if !self.nodes.contains_key(&id) {
            self.nodes.insert(id, TreeNode::default());
        }
        let node = self.nodes.get_mut(&id).expect("just inserted");
        node.name = Some(name.to_string());
        node.parent = parent;
        node.length = length;
        node.rank = Some(rank.to_string());
        if !self.nodes.contains_key(&parent) {
            self.nodes.insert(parent, TreeNode::default());
        }
        self.nodes
            .get_mut(&parent)
            .expect("just inserted")
            .children
            .insert(id, ());
    }

    /// The root's fields as a file holds them, which `addNode` refuses to set.
    pub fn set_root(
        &mut self,
        name: Option<String>,
        rank: Option<String>,
        parent: i32,
        length: i64,
    ) {
        let node = self.nodes.get_mut(&self.root).expect("the root exists");
        node.name = name;
        node.rank = rank;
        node.parent = parent;
        node.length = length;
    }

    /// `getNodeIDs`, in the tree map's own order.
    pub fn node_ids(&self) -> Vec<i32> {
        self.nodes.keys().copied().collect()
    }

    pub fn root(&self) -> i32 {
        self.root
    }

    /// The nodes in the order the serializer writes them.
    pub fn nodes(&self) -> impl Iterator<Item = (&i32, &TreeNode)> {
        self.nodes.iter()
    }

    /// Whether every order this tree would write was measured: the node map's and each node's
    /// children's.
    pub fn check_order(&self) -> Result<(), HashOrderError> {
        self.nodes.check()?;
        for (_, node) in self.nodes.iter() {
            node.children.check()?;
        }
        Ok(())
    }

    pub fn has_node(&self, id: i32) -> bool {
        self.nodes.contains_key(&id)
    }

    pub fn name_of(&self, id: i32) -> Option<&str> {
        self.nodes.get(&id).and_then(|node| node.name.as_deref())
    }

    pub fn rank_of(&self, id: i32) -> Option<&str> {
        self.nodes.get(&id).and_then(|node| node.rank.as_deref())
    }

    pub fn parent_of(&self, id: i32) -> i32 {
        self.nodes.get(&id).map_or(NULL_NODE, |node| node.parent)
    }

    pub fn length_of(&self, id: i32) -> i64 {
        self.nodes.get(&id).map_or(0, |node| node.length)
    }

    /// `getPathOf`, from the node up to the root.
    pub fn path_of(&self, id: i32) -> Vec<i32> {
        let mut path = Vec::new();
        let mut seen = BTreeSet::new();
        let mut current = id;
        while current != NULL_NODE {
            if !seen.insert(current) {
                break;
            }
            match self.nodes.get(&current) {
                Some(node) => {
                    path.push(current);
                    current = node.parent;
                }
                None => break,
            }
        }
        path
    }

    /// `traverse`, breadth first from the root.
    fn reachable(&self) -> BTreeSet<i32> {
        let mut visited = BTreeSet::new();
        let mut queue = VecDeque::new();
        queue.push_back(self.root);
        while let Some(id) = queue.pop_front() {
            if visited.contains(&id) {
                continue;
            }
            if let Some(node) = self.nodes.get(&id) {
                queue.extend(node.children.keys().copied());
            }
            visited.insert(id);
        }
        visited
    }

    /// `removeUnreachableNodes`.
    pub fn remove_unreachable_nodes(&mut self) -> BTreeSet<i32> {
        let reachable = self.reachable();
        let unreachable: BTreeSet<i32> = self
            .nodes
            .keys()
            .copied()
            .filter(|id| !reachable.contains(id))
            .collect();
        self.retain_nodes(&reachable);
        unreachable
    }

    /// `retainNodes`, which also cuts the pointers that would dangle.
    ///
    /// The new map is `new HashMap<>(idsToKeep.size())` filled in the old one's order, and every
    /// node kept is a `copy()`, whose children are `new HashSet<>(this.children)`, so each table is
    /// re-sized by what it holds now.
    pub fn retain_nodes(&mut self, keep: &BTreeSet<i32>) {
        let mut kept: JavaHashMap<i32, TreeNode> = JavaHashMap::with_capacity(keep.len());
        for (id, mut node) in std::mem::take(&mut self.nodes).into_entries() {
            if !keep.contains(&id) {
                continue;
            }
            let children: Vec<i32> = node.children.keys().copied().collect();
            node.children = JavaHashMap::copy_of(children.iter());
            node.children.retain(|child, _| keep.contains(child));
            if !keep.contains(&node.parent) {
                node.parent = NULL_NODE;
            }
            kept.insert(id, node);
        }
        self.nodes = kept;
    }
}

/// `parseReferenceRecords`: the contigs that name a taxon go straight to the properties, the rest
/// go to a map from accession to the contig's name and length.
#[allow(clippy::type_complexity)]
pub fn parse_reference_records(
    records: &[(String, i64)],
    properties: &mut JavaHashMap<i32, TaxonProperties>,
) -> Result<BTreeMap<String, (String, i64)>, TaxonomyError> {
    let mut by_accession = BTreeMap::new();
    for (name, length) in records {
        let tokens = split_bars(name);
        let mut accession: Option<String> = None;
        let mut tax_id = NULL_NODE;
        let mut index = 0;
        while index + 1 < tokens.len() && tax_id == NULL_NODE {
            if tokens[index] == "ref" {
                accession = Some(tokens[index + 1].to_string());
            } else if tokens[index] == "taxid" {
                tax_id = parse_taxon_id(tokens[index + 1])?;
            }
            index += 1;
        }
        if tax_id == NULL_NODE {
            let accession = accession.unwrap_or_else(|| {
                // The default accession is the first word of the first token.
                tokens
                    .first()
                    .map(|token| token.split(' ').next().unwrap_or("").to_string())
                    .unwrap_or_default()
            });
            by_accession.insert(accession, (name.clone(), *length));
        } else {
            add_reference_accession(properties, tax_id, name, *length);
        }
    }
    Ok(by_accession)
}

/// Which columns a catalog holds its taxon and its accession in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CatalogFormat {
    RefSeq,
    GenBank,
}

impl CatalogFormat {
    fn tax_id_column(&self) -> usize {
        match self {
            CatalogFormat::RefSeq => 0,
            CatalogFormat::GenBank => 6,
        }
    }

    fn accession_column(&self) -> usize {
        match self {
            CatalogFormat::RefSeq => 2,
            CatalogFormat::GenBank => 1,
        }
    }
}

/// `parseCatalog`, which returns the accessions still not found.
pub fn parse_catalog(
    catalog: impl BufRead,
    format: CatalogFormat,
    by_accession: &BTreeMap<String, (String, i64)>,
    properties: &mut JavaHashMap<i32, TaxonProperties>,
    not_found_in: Option<&BTreeSet<String>>,
) -> Result<BTreeSet<String>, TaxonomyError> {
    let mut not_found: BTreeSet<String> = match not_found_in {
        Some(previous) => previous.clone(),
        None => by_accession.keys().cloned().collect(),
    };
    // A catalog has every accession of NCBI, and the reference few of them.
    let wanted: HashMap<&str, &(String, i64)> = by_accession
        .iter()
        .map(|(accession, contig)| (accession.as_str(), contig))
        .collect();
    let tax_column = format.tax_id_column();
    let accession_column = format.accession_column();
    let min_columns = tax_column.max(accession_column) + 1;
    let mut line_number: u64 = 1;
    each_line(catalog, "catalog", |line| {
        // The read loop stops at the first empty line, so everything after it is invisible.
        if line.is_empty() {
            return Ok(false);
        }
        // `split("\t", minColumns + 1)`, whose last field keeps everything left.
        let fields = || line.trim().splitn(min_columns + 1, '\t');
        let (Some(tax_id), Some(accession)) =
            (fields().nth(tax_column), fields().nth(accession_column))
        else {
            return Err(TaxonomyError::TooFewColumns {
                expected: min_columns,
                found: fields().count(),
                line: line_number,
            });
        };
        let tax_id = parse_taxon_id(tax_id)?;
        if let Some((name, length)) = wanted.get(accession) {
            add_reference_accession(properties, tax_id, name, *length);
            not_found.remove(accession);
        }
        line_number += 1;
        Ok(true)
    })?;
    Ok(not_found)
}

/// `parseNamesFile`, which keeps only the scientific names.
pub fn parse_names(
    names: impl BufRead,
    properties: &mut JavaHashMap<i32, TaxonProperties>,
) -> Result<(), TaxonomyError> {
    each_line(names, "taxonomy dump names", |line| {
        let tokens = split_bars(line);
        if tokens.len() < 4 {
            return Err(TaxonomyError::MalformedDump {
                file: "names",
                found: tokens.len(),
            });
        }
        if tokens[3] != "scientific name" {
            return Ok(true);
        }
        let tax_id = parse_taxon_id(tokens[0])?;
        match properties.get_mut(&tax_id) {
            Some(existing) => existing.name = Some(tokens[1].to_string()),
            None => {
                properties.insert(tax_id, TaxonProperties::named(tokens[1]));
            }
        }
        Ok(true)
    })
}

/// `parseNodesFile`, which returns the taxa it had never seen.
pub fn parse_nodes(
    nodes: impl BufRead,
    properties: &mut JavaHashMap<i32, TaxonProperties>,
) -> Result<Vec<i32>, TaxonomyError> {
    let mut not_found = Vec::new();
    each_line(nodes, "taxonomy dump nodes", |line| {
        let tokens = split_bars(line);
        if tokens.len() < 3 {
            return Err(TaxonomyError::MalformedDump {
                file: "nodes",
                found: tokens.len(),
            });
        }
        let tax_id = parse_taxon_id(tokens[0])?;
        let parent = parse_taxon_id(tokens[1])?;
        if !properties.contains_key(&tax_id) {
            // A node the reference and the names file never mentioned is named after its id.
            not_found.push(tax_id);
            properties.insert(tax_id, TaxonProperties::named(&format!("tax_{tax_id}")));
        }
        let node = properties.get_mut(&tax_id).expect("just inserted");
        node.rank = Some(tokens[2].to_string());
        if tax_id != ROOT_ID {
            // The root's parent stays unset.
            node.parent = parent;
        }
        Ok(true)
    })?;
    Ok(not_found)
}

/// `buildTaxonomicTree`.
pub fn build_taxonomic_tree(
    properties: &JavaHashMap<i32, TaxonProperties>,
) -> Result<PsTree, TaxonomyError> {
    let mut tree = PsTree::new(ROOT_ID);
    for (tax_id, taxon) in properties.iter() {
        if *tax_id == ROOT_ID {
            continue;
        }
        match (&taxon.name, taxon.parent, &taxon.rank) {
            (Some(name), parent, Some(rank)) if parent != NULL_NODE => {
                tree.add_node(*tax_id, name, parent, taxon.length, rank);
            }
            // A node missing a name, a parent or a rank is simply left out.
            _ => {}
        }
    }
    tree.remove_unreachable_nodes();
    // `checkStructure` finds nothing left to remove, but it removes it anyway, and that rebuild
    // re-sizes every table.
    tree.remove_unreachable_nodes();

    let mut relevant: BTreeSet<i32> = BTreeSet::new();
    for (tax_id, taxon) in properties.iter() {
        if !taxon.accessions.is_empty() && tree.has_node(*tax_id) {
            relevant.extend(tree.path_of(*tax_id));
        }
    }
    if relevant.is_empty() {
        return Err(TaxonomyError::NoRelevantTaxa);
    }
    tree.retain_nodes(&relevant);
    Ok(tree)
}

/// `removeUnusedTaxIds`.
pub fn remove_unused_tax_ids(properties: &mut JavaHashMap<i32, TaxonProperties>, tree: &PsTree) {
    properties.retain(|tax_id, _| tree.has_node(*tax_id));
}

/// `buildAccessionToTaxIdMap`, which is the map keyed by contig name.
pub fn build_accession_to_tax_id(
    properties: &JavaHashMap<i32, TaxonProperties>,
    tree: &PsTree,
    min_non_virus_contig_length: i64,
) -> JavaHashMap<String, i32> {
    let mut map = JavaHashMap::new();
    for (tax_id, taxon) in properties.iter() {
        let is_virus = tree.path_of(*tax_id).contains(&VIRUS_ID);
        for (name, length) in taxon.accessions.iter() {
            if is_virus || *length >= min_non_virus_contig_length {
                map.insert(name.clone(), *tax_id);
            }
        }
    }
    map
}

/// The whole run: the reference's contigs, the catalogs and the two dump files, in.
///
/// The third element is the accessions no catalog accounted for, which the reference only logs.
#[allow(clippy::type_complexity)]
pub fn build(
    contigs: &[(String, i64)],
    refseq_catalog: Option<&str>,
    genbank_catalog: Option<&str>,
    names: &str,
    nodes: &str,
    min_non_virus_contig_length: i64,
) -> Result<(PsTree, JavaHashMap<String, i32>, BTreeSet<String>), TaxonomyError> {
    if refseq_catalog.is_none() && genbank_catalog.is_none() {
        return Err(TaxonomyError::NoCatalog);
    }
    let mut properties: JavaHashMap<i32, TaxonProperties> = JavaHashMap::new();
    let by_accession = parse_reference_records(contigs, &mut properties)?;
    let mut not_found: Option<BTreeSet<String>> = None;
    if let Some(text) = refseq_catalog {
        not_found = Some(parse_catalog(
            text.as_bytes(),
            CatalogFormat::RefSeq,
            &by_accession,
            &mut properties,
            None,
        )?);
    }
    if let Some(text) = genbank_catalog {
        not_found = Some(parse_catalog(
            text.as_bytes(),
            CatalogFormat::GenBank,
            &by_accession,
            &mut properties,
            not_found.as_ref(),
        )?);
    }
    parse_names(names.as_bytes(), &mut properties)?;
    parse_nodes(nodes.as_bytes(), &mut properties)?;
    let tree = build_taxonomic_tree(&properties)?;
    remove_unused_tax_ids(&mut properties, &tree);
    let map = build_accession_to_tax_id(&properties, &tree, min_non_virus_contig_length);
    Ok((tree, map, not_found.unwrap_or_default()))
}
