//! Pangenome network generation from CD-HIT clusters
//!

use crate::line_reader::LineReader;
use anyhow::{Context, Result};
use petgraph::graph::{EdgeIndex, NodeIndex};
use petgraph::stable_graph::StableGraph;
use petgraph::Undirected;
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::sync::atomic::{AtomicU64, Ordering};

pub type Graph<N, E> = StableGraph<N, E, Undirected>;

/// The genome part of a sequence ID: everything before the first `_`
/// (the whole ID if it has none), exactly `id.split('_').next().unwrap()`.
#[inline]
pub(crate) fn genome_prefix(id: &str) -> &str {
    match id.as_bytes().iter().position(|&byte| byte == b'_') {
        Some(end) => &id[..end],
        None => id,
    }
}

#[inline]
fn parse_canonical_u32(s: &str) -> Option<u32> {
    let bytes = s.as_bytes();
    if bytes.is_empty() || (bytes.len() > 1 && bytes[0] == b'0') {
        return None;
    }
    let mut val: u32 = 0;
    for &b in bytes {
        if !b.is_ascii_digit() {
            return None;
        }
        val = val.checked_mul(10)?.checked_add((b - b'0') as u32)?;
    }
    Some(val)
}

/// Bijective parser for canonical `genome_scaffold_gene` sequence IDs.
///
/// Rejects leading zeros and non-digits so distinct strings can never collide
/// onto the same packed key.
#[inline]
pub(crate) fn parse_packed_seq_id(s: &str) -> Option<(u32, u32, u32)> {
    let (a, rest) = s.split_once('_')?;
    let (b, c) = rest.split_once('_')?;
    Some((
        parse_canonical_u32(a)?,
        parse_canonical_u32(b)?,
        parse_canonical_u32(c)?,
    ))
}

/// Compact sequence ID -> CD-HIT cluster ID lookup.
#[derive(Default)]
struct CompactClusterMap {
    packed: crate::reference::fxhash::HashMap<(u32, u32, u32), u32>,
    other: crate::reference::fxhash::HashMap<String, usize>,
}

impl CompactClusterMap {
    #[inline]
    fn insert(&mut self, seq_id: &str, cluster: usize) {
        if let (Some(key), Ok(cid)) = (parse_packed_seq_id(seq_id), u32::try_from(cluster)) {
            if !self.other.is_empty() {
                self.other.remove(seq_id);
            }
            self.packed.insert(key, cid);
        } else {
            if let Some(key) = parse_packed_seq_id(seq_id) {
                self.packed.remove(&key);
            }
            self.other.insert(seq_id.to_string(), cluster);
        }
    }

    #[inline]
    fn get(&self, seq_id: &str) -> Option<usize> {
        if let Some(key) = parse_packed_seq_id(seq_id) {
            if let Some(&cid) = self.packed.get(&key) {
                return Some(cid as usize);
            }
            if !self.other.is_empty() {
                return self.other.get(seq_id).copied();
            }
            None
        } else {
            self.other.get(seq_id).copied()
        }
    }

    fn len(&self) -> usize {
        self.packed.len() + self.other.len()
    }
}

/// Memory-compact sequence ID -> CD-HIT centroid lookup.
///
/// Interns each unique centroid string once and packs canonical
/// `genome_scaffold_gene` keys into `(u32, u32, u32)`.
#[derive(Default)]
pub struct CompactCentroidMap {
    centroids: Vec<String>,
    packed: crate::reference::fxhash::HashMap<(u32, u32, u32), u32>,
    other: crate::reference::fxhash::HashMap<String, u32>,
}

impl CompactCentroidMap {
    #[inline]
    pub fn get(&self, seq_id: &str) -> Option<&str> {
        let idx = if let Some(key) = parse_packed_seq_id(seq_id) {
            *self.packed.get(&key)?
        } else {
            *self.other.get(seq_id)?
        };
        self.centroids.get(idx as usize).map(String::as_str)
    }

    #[inline]
    fn insert_indexed(&mut self, seq_id: &str, centroid_idx: u32) {
        if let Some(key) = parse_packed_seq_id(seq_id) {
            self.packed.insert(key, centroid_idx);
        } else {
            self.other.insert(seq_id.to_string(), centroid_idx);
        }
    }

    fn to_hash_map(&self) -> HashMap<String, String> {
        let mut out = HashMap::with_capacity(self.packed.len() + self.other.len());
        for (&(a, b, c), &idx) in &self.packed {
            out.insert(format!("{}_{}_{}", a, b, c), self.centroids[idx as usize].clone());
        }
        for (k, &idx) in &self.other {
            out.insert(k.clone(), self.centroids[idx as usize].clone());
        }
        out
    }
}

/// Gene node in the pangenome graph
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct GeneNode {
    pub size: usize,
    #[serde(skip)]
    pub creation_order: usize,
    pub centroid: Vec<String>,
    pub max_len_id: usize,
    pub members: BTreeSet<usize>,
    pub seq_ids: HashSet<String>,
    pub has_end: bool,
    pub protein: Vec<String>,
    pub dna: Vec<String>,
    pub annotation: String,
    pub description: String,
    pub lengths: Vec<usize>,
    pub long_centroid_id: (usize, String),
    pub paralog: bool,
    pub merged_dna: bool,
}

impl Default for GeneNode {
    fn default() -> Self {
        Self {
            size: 0,
            creation_order: 0,
            centroid: Vec::new(),
            max_len_id: 0,
            members: BTreeSet::new(),
            seq_ids: HashSet::new(),
            has_end: false,
            protein: Vec::new(),
            dna: Vec::new(),
            annotation: String::new(),
            description: String::new(),
            lengths: Vec::new(),
            long_centroid_id: (0, String::new()),
            paralog: false,
            merged_dna: false,
        }
    }
}

/// Edge data in the pangenome graph
#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub struct GeneEdge {
    pub size: usize,
    pub members: BTreeSet<usize>,
    #[serde(skip)]
    pub insertion_order: u64,
}

pub(crate) fn add_ordered_edge(
    graph: &mut Graph<GeneNode, GeneEdge>,
    first: NodeIndex,
    second: NodeIndex,
    mut edge: GeneEdge,
) -> EdgeIndex {
    // Petgraph can reuse edge slots, so a slot is not an insertion timestamp.
    static NEXT_EDGE: AtomicU64 = AtomicU64::new(1);
    edge.insertion_order = NEXT_EDGE.fetch_add(1, Ordering::Relaxed);
    graph.add_edge(first, second, edge)
}

pub(crate) fn ordered_edges(
    graph: &Graph<GeneNode, GeneEdge>,
    node: NodeIndex,
    scratch: &mut Vec<(u64, EdgeIndex, NodeIndex)>,
) {
    use petgraph::visit::EdgeRef;
    scratch.clear();
    scratch.extend(
        graph
            .edges(node)
            .map(|edge| (edge.weight().insertion_order, edge.id(), edge.target())),
    );
    scratch.sort_unstable_by_key(|&(order, edge, _)| (order, edge));
}

#[derive(Debug)]
struct ClusterData {
    prot_sequence: String,
    dna_sequence: String,
    annotation: String,
    description: String,
}

/// Network-building results: graph, paralog centroid contexts, and
/// sequence ID -> centroid.
pub type NetworkParts = (
    Graph<GeneNode, GeneEdge>,
    HashMap<String, Vec<(NodeIndex, usize)>>,
    HashMap<String, String>,
);

/// Memory-compact network-building results using `CompactCentroidMap`.
pub type CompactNetworkParts = (
    Graph<GeneNode, GeneEdge>,
    HashMap<String, Vec<(NodeIndex, usize)>>,
    CompactCentroidMap,
);

/// Generate pangenome network from CD-HIT output
pub fn generate_network(
    cluster_file: &str,
    data_file: &str,
    prot_seq_file: &str,
    all_dna: bool,
) -> Result<NetworkParts> {
    let (graph, centroid_context, compact) =
        generate_network_compact(cluster_file, data_file, prot_seq_file, all_dna)?;
    Ok((graph, centroid_context, compact.to_hash_map()))
}

/// Generate pangenome network while streaming sequence IDs from `prot_seq_file`
/// and returning a memory-compact `CompactCentroidMap`.
pub fn generate_network_compact(
    cluster_file: &str,
    data_file: &str,
    prot_seq_file: &str,
    all_dna: bool,
) -> Result<CompactNetworkParts> {
    build_network(cluster_file, data_file, prot_seq_file, all_dna, false)
}

/// The CLI does not need repeated paralog payloads until their family is
/// collapsed. Keep the partially populated graph private until then.
pub struct PendingNetwork(CompactNetworkParts);

impl PendingNetwork {
    pub fn load(cluster_file: &str, data_file: &str, prot_seq_file: &str) -> Result<Self> {
        build_network(cluster_file, data_file, prot_seq_file, false, true).map(Self)
    }

    pub fn counts(&self) -> (usize, usize) {
        let (graph, _, _) = &self.0;
        (graph.node_count(), graph.edge_count())
    }

    pub fn collapse(self) -> Result<(Graph<GeneNode, GeneEdge>, CompactCentroidMap)> {
        let Self((mut graph, contexts, ids)) = self;
        crate::clean_network::collapse_paralogs_deferred(&mut graph, &contexts)?;
        Ok((graph, ids))
    }
}

fn build_network(
    cluster_file: &str,
    data_file: &str,
    prot_seq_file: &str,
    all_dna: bool,
    defer_copies: bool,
) -> Result<CompactNetworkParts> {
    let t0 = std::time::Instant::now();
    let (seq_to_cluster, cluster_centroids, paralogs) = parse_cluster_file(cluster_file)?;
    let t_clstr = t0.elapsed();
    let t1 = std::time::Instant::now();
    let cluster_data = load_cluster_data(data_file, &cluster_centroids, &seq_to_cluster)?;
    let t_data = t1.elapsed();
    let t2 = std::time::Instant::now();

    let mut builder = GraphBuilder::new(
        &seq_to_cluster,
        &cluster_centroids,
        &cluster_data,
        &paralogs,
        all_dna,
    )?;
    builder.defer_copies = defer_copies;
    {
        use std::io::{Read, Seek, SeekFrom};
        let ranges = crate::line_reader::line_chunks(
            prot_seq_file,
            0,
            rayon::current_num_threads().max(1),
        )?;
        let seq_to_cluster_ref = &seq_to_cluster;
        let cluster_to_cidx_ref = &builder.cluster_to_centroid_idx;
        struct ResolvedEntry {
            packed: Option<(u32, u32, u32)>,
            seq_id: String,
            cluster: u32,
            centroid_idx: u32,
        }
        let chunks: Result<Vec<Vec<ResolvedEntry>>> = ranges
            .into_par_iter()
            .map(|(start, end)| -> Result<Vec<ResolvedEntry>> {
                let mut file = File::open(prot_seq_file)?;
                file.seek(SeekFrom::Start(start))?;
                let mut remaining = (end - start) as usize;
                let mut buf = vec![0u8; 256 * 1024];
                let mut carry = Vec::new();
                let mut at_line_start = true;
                let mut out = Vec::new();
                let mut handle_id = |id: &str| {
                    let packed = parse_packed_seq_id(id);
                    let cluster = match packed {
                        Some(key) => match seq_to_cluster_ref.packed.get(&key) {
                            Some(&c) => c as usize,
                            None => return,
                        },
                        None => match seq_to_cluster_ref.other.get(id) {
                            Some(&c) => c,
                            None => return,
                        },
                    };
                    if cluster >= cluster_to_cidx_ref.len() {
                        return;
                    }
                    let centroid_idx = cluster_to_cidx_ref[cluster];
                    if centroid_idx == u32::MAX {
                        return;
                    }
                    out.push(ResolvedEntry {
                        packed,
                        seq_id: id.to_string(),
                        cluster: cluster as u32,
                        centroid_idx,
                    });
                };
                while remaining > 0 {
                    let to_read = remaining.min(buf.len());
                    let n = file.read(&mut buf[..to_read])?;
                    if n == 0 {
                        break;
                    }
                    remaining -= n;
                    let chunk = &buf[..n];
                    let mut pos = 0usize;
                    if !carry.is_empty() {
                        if let Some(nl) = memchr::memchr(b'\n', chunk) {
                            carry.extend_from_slice(&chunk[..nl]);
                            if let Some(rest) = carry.strip_prefix(b">") {
                                let e = rest
                                    .iter()
                                    .position(|b| b.is_ascii_whitespace())
                                    .unwrap_or(rest.len());
                                let id = std::str::from_utf8(&rest[..e])?;
                                handle_id(id);
                            }
                            carry.clear();
                            pos = nl + 1;
                            at_line_start = true;
                        } else {
                            carry.extend_from_slice(chunk);
                            continue;
                        }
                    }
                    while pos < n {
                        if at_line_start && chunk[pos] == b'>' {
                            if let Some(rel_nl) = memchr::memchr(b'\n', &chunk[pos..]) {
                                let header = &chunk[pos + 1..pos + rel_nl];
                                let e = header
                                    .iter()
                                    .position(|b| b.is_ascii_whitespace())
                                    .unwrap_or(header.len());
                                let id = std::str::from_utf8(&header[..e])?;
                                handle_id(id);
                                pos += rel_nl + 1;
                                at_line_start = true;
                            } else {
                                carry.extend_from_slice(&chunk[pos..]);
                                at_line_start = false;
                                break;
                            }
                        } else if let Some(rel_gt) = memchr::memchr(b'>', &chunk[pos..]) {
                            let gt = pos + rel_gt;
                            if gt > 0 && chunk[gt - 1] == b'\n' {
                                pos = gt;
                                at_line_start = true;
                            } else {
                                pos = gt + 1;
                                at_line_start = false;
                            }
                        } else {
                            at_line_start = chunk[n - 1] == b'\n';
                            break;
                        }
                    }
                }
                if !carry.is_empty() {
                    if let Some(rest) = carry.strip_prefix(b">") {
                        let e = rest
                            .iter()
                            .position(|b| b.is_ascii_whitespace())
                            .unwrap_or(rest.len());
                        let id = std::str::from_utf8(&rest[..e])?;
                        handle_id(id);
                    }
                }
                Ok(out)
            })
            .collect();
        for chunk in chunks? {
            for entry in chunk {
                builder.push_resolved(
                    entry.packed,
                    entry.seq_id,
                    entry.cluster as usize,
                    entry.centroid_idx,
                )?;
            }
        }
    }
    let parts = builder.finish();
    log::info!(
        "Initial network breakdown: parse_clstr {:.3}s, load_cluster_data {:.3}s, build_graph {:.3}s",
        t_clstr.as_secs_f64(),
        t_data.as_secs_f64(),
        t2.elapsed().as_secs_f64()
    );
    Ok(parts)
}

/// `generate_network`, with the protein-file sequence IDs supplied by the
/// caller (evaluated where `load_sequence_ids` would have run, so errors
/// are reported in the same order).
pub fn generate_network_with_ids(
    cluster_file: &str,
    data_file: &str,
    all_dna: bool,
    seq_ids: impl FnOnce() -> Result<Vec<String>>,
) -> Result<NetworkParts> {
    let (seq_to_cluster, cluster_centroids, paralogs) = parse_cluster_file(cluster_file)?;
    let cluster_data = load_cluster_data(data_file, &cluster_centroids, &seq_to_cluster)?;
    let seq_ids = seq_ids()?;

    let mut builder = GraphBuilder::new(
        &seq_to_cluster,
        &cluster_centroids,
        &cluster_data,
        &paralogs,
        all_dna,
    )?;
    for seq_id in &seq_ids {
        builder.push_seq_id(seq_id)?;
    }
    let (graph, centroid_context, compact) = builder.finish();
    Ok((graph, centroid_context, compact.to_hash_map()))
}

/// Parse CD-HIT .clstr file, detecting paralog clusters inline without
/// retaining a genome-ID list for every sequence.
fn parse_cluster_file(
    cluster_file: &str,
) -> Result<(CompactClusterMap, HashMap<usize, String>, HashSet<usize>)> {
    let mut lines = LineReader::open(cluster_file)
        .with_context(|| format!("Failed to open cluster file: {}", cluster_file))?;

    let mut seq_to_cluster = CompactClusterMap::default();
    let mut cluster_centroids = HashMap::new();
    let mut paralogs = HashSet::new();
    let mut seen_clusters = crate::reference::fxhash::HashSet::default();
    let mut revisited_clusters = HashSet::new();
    let mut current_seen_u32 = crate::reference::fxhash::HashSet::default();
    let mut current_seen_str = crate::reference::fxhash::HashSet::default();
    let mut current_cluster = 0usize;
    let mut active_cluster: Option<usize> = None;

    while let Some(line) = lines.next_line() {
        let line = line?;
        if line.starts_with('>') {
            // New cluster
            current_cluster = line
                .split_whitespace()
                .last()
                .and_then(|s| s.parse().ok())
                .unwrap_or(0);
            if active_cluster != Some(current_cluster) {
                current_seen_u32.clear();
                current_seen_str.clear();
                if !seen_clusters.insert(current_cluster) {
                    revisited_clusters.insert(current_cluster);
                }
                active_cluster = Some(current_cluster);
            }
        } else if let Some(gt) = memchr::memchr(b'>', line.as_bytes()) {
            if active_cluster.is_none() {
                seen_clusters.insert(current_cluster);
                active_cluster = Some(current_cluster);
            }
            let after = &line[gt + 1..];
            let second = match memchr::memchr(b'>', after.as_bytes()) {
                Some(end) => &after[..end],
                None => after,
            };
            let seq_id = match memchr::memmem::find(second.as_bytes(), b"...") {
                Some(end) => &second[..end],
                None => second,
            };
            seq_to_cluster.insert(seq_id, current_cluster);

            if !paralogs.contains(&current_cluster) {
                let genome = genome_prefix(seq_id);
                let is_dup = if let Some(g) = parse_canonical_u32(genome) {
                    !current_seen_u32.insert(g)
                } else {
                    !current_seen_str.insert(genome.to_string())
                };
                if is_dup {
                    paralogs.insert(current_cluster);
                }
            }

            // Check if this is the representative (marked with *)
            if line.trim().ends_with('*') {
                cluster_centroids.insert(current_cluster, seq_id.to_string());
            }
        }
    }

    // Standard CD-HIT files never repeat a cluster ID; if a malformed file
    // does, resolve paralogs across its split blocks with exact parity.
    if !revisited_clusters.is_empty() {
        let mut revisited_seen: HashMap<usize, HashSet<String>> = HashMap::new();
        let mut lines = LineReader::open(cluster_file)?;
        let mut cur = 0usize;
        while let Some(line) = lines.next_line() {
            let line = line?;
            if line.starts_with('>') {
                cur = line
                    .split_whitespace()
                    .last()
                    .and_then(|s| s.parse().ok())
                    .unwrap_or(0);
            } else if revisited_clusters.contains(&cur) && !paralogs.contains(&cur) {
                if let Some((_, after)) = line.split_once('>') {
                    let second = after.split('>').next().unwrap_or("");
                    let seq_id = second.split("...").next().unwrap_or("");
                    let genome = genome_prefix(seq_id).to_string();
                    if !revisited_seen.entry(cur).or_default().insert(genome) {
                        paralogs.insert(cur);
                    }
                }
            }
        }
    }

    Ok((seq_to_cluster, cluster_centroids, paralogs))
}

/// Load cluster metadata from CSV
fn load_cluster_data(
    data_file: &str,
    cluster_centroids: &HashMap<usize, String>,
    seq_to_cluster: &CompactClusterMap,
) -> Result<HashMap<usize, ClusterData>> {
    let mut lines = LineReader::open(data_file)
        .with_context(|| format!("Failed to open data file: {}", data_file))?;

    let centroid_ids: crate::reference::fxhash::HashSet<&str> = cluster_centroids.values().map(String::as_str).collect();
    let mut cluster_data = HashMap::new();

    // The header (first line) decides the schema; the remaining lines are
    // scanned in parallel line ranges and applied in file order, so later
    // lines overwrite earlier ones and the first error wins, as before.
    let standard_schema = match lines.next_line() {
        None => None,
        Some(line) => Some(line?.starts_with("gff_file,scaffold_name,")),
    };
    if let Some(standard_schema) = standard_schema {
        let body_start = lines.position();
        drop(lines);
        let ranges =
            crate::line_reader::line_chunks(data_file, body_start, rayon::current_num_threads())?;
        let chunks: Vec<_> = ranges
            .into_par_iter()
            .map(
                |(start, end)| -> (Vec<(usize, ClusterData)>, Option<std::io::Error>) {
                    let mut found = Vec::new();
                    let mut lines = match LineReader::open_range(data_file, start, end) {
                        Ok(lines) => lines,
                        Err(error) => return (found, Some(error)),
                    };
                    while let Some(line) = lines.next_line() {
                        let line = match line {
                            Ok(line) => line,
                            Err(error) => return (found, Some(error)),
                        };
                        let lb = line.as_bytes();
                        let mut commas = memchr::memchr_iter(b',', lb);
                        let (Some(_), Some(c2), Some(c3)) = (commas.next(), commas.next(), commas.next()) else {
                            continue;
                        };
                        if !centroid_ids.contains(&line[c2 + 1..c3]) {
                            continue;
                        }
                        let mut fields = [""; 8];
                        let mut count = 0;
                        for field in line.split(',').take(8) {
                            fields[count] = field;
                            count += 1;
                        }
                        let fields = &fields[..count];
                        if fields.len() >= 7 {
                            let seq_id = fields[2];
                            if true {
                                if let Some(cluster) = seq_to_cluster.get(seq_id) {
                                    found.push((
                                        cluster,
                                        ClusterData {
                                            prot_sequence: fields[4].to_string(),
                                            dna_sequence: fields
                                                [if standard_schema { 5 } else { 3 }]
                                            .to_string(),
                                            annotation: fields[6].to_string(),
                                            description: if standard_schema {
                                                fields.get(7).unwrap_or(&"").to_string()
                                            } else {
                                                fields[5].to_string()
                                            },
                                        },
                                    ));
                                }
                            }
                        }
                    }
                    (found, None)
                },
            )
            .collect();
        for (found, error) in chunks {
            for (cluster, data) in found {
                cluster_data.insert(cluster, data);
            }
            if let Some(error) = error {
                return Err(error.into());
            }
        }
    }

    if cluster_data.len() != cluster_centroids.len() {
        anyhow::bail!(
            "Missing gene metadata for {} cluster centroids",
            cluster_centroids.len() - cluster_data.len()
        );
    }
    Ok(cluster_data)
}

/// Load sequence IDs from FASTA
pub fn load_sequence_ids(fasta_file: &str) -> Result<Vec<String>> {
    let file = File::open(fasta_file)?;
    let reader = BufReader::new(file);
    let mut seq_ids = Vec::new();

    for line in reader.lines() {
        let line = line?;
        if line.starts_with('>') {
            let id = line[1..]
                .split_whitespace()
                .next()
                .unwrap_or("")
                .to_string();
            seq_ids.push(id);
        }
    }

    Ok(seq_ids)
}

/// Streaming pangenome graph builder.
struct GraphBuilder<'a> {
    seq_to_cluster: &'a CompactClusterMap,
    cluster_centroids: &'a HashMap<usize, String>,
    cluster_to_centroid_idx: Vec<u32>,
    cluster_is_paralog: Vec<bool>,
    cluster_data: &'a HashMap<usize, ClusterData>,
    cluster_data_dense: Vec<Option<&'a ClusterData>>,
    all_dna: bool,
    defer_copies: bool,
    graph: Graph<GeneNode, GeneEdge>,
    centroid_context: HashMap<String, Vec<(NodeIndex, usize)>>,
    seqid_to_centroid: CompactCentroidMap,
    node_map: HashMap<usize, NodeIndex>,
    node_map_dense: Vec<NodeIndex>,
    edge_index: crate::reference::fxhash::HashMap<(NodeIndex, NodeIndex), EdgeIndex>,
    node_members_acc: Vec<Vec<usize>>,
    node_seq_ids_acc: Vec<Vec<String>>,
    edge_members_acc: Vec<Vec<usize>>,
    prev: Option<NodeIndex>,
    previous_location: Option<(usize, usize)>,
    next_paralog_id: usize,
}

impl<'a> GraphBuilder<'a> {
    fn new(
        seq_to_cluster: &'a CompactClusterMap,
        cluster_centroids: &'a HashMap<usize, String>,
        cluster_data: &'a HashMap<usize, ClusterData>,
        paralogs: &'a HashSet<usize>,
        all_dna: bool,
    ) -> Result<Self> {
        let max_cluster = cluster_centroids
            .keys()
            .chain(paralogs.iter())
            .copied()
            .max()
            .map_or(0, |m| m + 1);
        let dense_len = max_cluster;
        let mut centroids = Vec::with_capacity(cluster_centroids.len());
        let mut cluster_to_centroid_idx = vec![u32::MAX; dense_len];
        for (&cluster, centroid) in cluster_centroids {
            let idx = u32::try_from(centroids.len()).context("Too many CD-HIT clusters")?;
            centroids.push(centroid.clone());
            cluster_to_centroid_idx[cluster] = idx;
        }
        let mut cluster_is_paralog = vec![false; dense_len];
        for &c in paralogs {
            cluster_is_paralog[c] = true;
        }
        let mut cluster_data_dense: Vec<Option<&'a ClusterData>> = vec![None; dense_len];
        for (&c, d) in cluster_data {
            if c < cluster_data_dense.len() {
                cluster_data_dense[c] = Some(d);
            }
        }
        let seqid_to_centroid = CompactCentroidMap {
            centroids,
            packed: crate::reference::fxhash::HashMap::with_capacity_and_hasher(
                seq_to_cluster.len(),
                Default::default(),
            ),
            other: Default::default(),
        };
        // Panaroo keeps the CD-HIT cluster ID for regular nodes and numbers
        // paralog occurrences after the cluster IDs, in encounter order.
        let next_paralog_id = cluster_centroids.keys().max().map_or(0, |id| id + 2);
        let node_map_dense = vec![NodeIndex::end(); dense_len];
        Ok(Self {
            seq_to_cluster,
            cluster_centroids,
            cluster_to_centroid_idx,
            cluster_is_paralog,
            cluster_data,
            cluster_data_dense,
            all_dna,
            defer_copies: false,
            graph: Graph::with_capacity(cluster_centroids.len(), cluster_centroids.len() * 2),
            centroid_context: HashMap::new(),
            seqid_to_centroid,
            node_map: HashMap::new(),
            node_map_dense,
            edge_index: crate::reference::fxhash::HashMap::with_capacity_and_hasher(
                cluster_centroids.len() * 2,
                Default::default(),
            ),
            node_members_acc: Vec::with_capacity(cluster_centroids.len()),
            node_seq_ids_acc: Vec::with_capacity(cluster_centroids.len()),
            edge_members_acc: Vec::with_capacity(cluster_centroids.len() * 2),
            prev: None,
            previous_location: None,
            next_paralog_id,
        })
    }

    fn push_seq_id(&mut self, seq_id: &str) -> Result<()> {
        let packed = parse_packed_seq_id(seq_id);
        let current_cluster = match packed {
            Some(key) => match self.seq_to_cluster.packed.get(&key) {
                Some(&c) => c as usize,
                None => return Ok(()),
            },
            None => match self.seq_to_cluster.other.get(seq_id) {
                Some(&c) => c,
                None => return Ok(()),
            },
        };
        let centroid_idx = if current_cluster < self.cluster_to_centroid_idx.len() {
            let idx = self.cluster_to_centroid_idx[current_cluster];
            if idx == u32::MAX {
                return Ok(());
            }
            idx
        } else {
            return Ok(());
        };
        self.push_resolved(packed, seq_id.to_string(), current_cluster, centroid_idx)
    }

    #[inline]
    fn push_node_member(&mut self, node_idx: NodeIndex, genome_id: usize, seq_id: String) {
        let i = node_idx.index();
        if i >= self.node_members_acc.len() {
            self.node_members_acc.resize_with(i + 1, Vec::new);
            self.node_seq_ids_acc.resize_with(i + 1, Vec::new);
        }
        let m = &mut self.node_members_acc[i];
        if m.last() != Some(&genome_id) {
            m.push(genome_id);
        }
        self.node_seq_ids_acc[i].push(seq_id);
    }

    #[inline]
    fn push_edge_member(&mut self, edge_idx: EdgeIndex, genome_id: usize) {
        let i = edge_idx.index();
        if i >= self.edge_members_acc.len() {
            self.edge_members_acc.resize_with(i + 1, Vec::new);
        }
        let m = &mut self.edge_members_acc[i];
        if m.last() != Some(&genome_id) {
            m.push(genome_id);
        }
    }

    fn push_resolved(
        &mut self,
        packed: Option<(u32, u32, u32)>,
        seq_id: String,
        current_cluster: usize,
        centroid_idx: u32,
    ) -> Result<()> {
        let centroid = &self.seqid_to_centroid.centroids[centroid_idx as usize];

        if let Some(key) = packed {
            self.seqid_to_centroid.packed.insert(key, centroid_idx);
        } else {
            self.seqid_to_centroid
                .other
                .insert(seq_id.clone(), centroid_idx);
        }

        let (genome_id, scaffold) = if let Some((g, s, _)) = packed {
            (g as usize, s as usize)
        } else {
            let mut parts = seq_id.split('_');
            let genome_id: usize = parts.next().unwrap_or("").parse().unwrap_or(0);
            let scaffold = parts
                .next()
                .context("Sequence ID is missing its scaffold index")?
                .parse::<usize>()?;
            (genome_id, scaffold)
        };
        let is_contig_start = self.previous_location != Some((genome_id, scaffold));
        self.previous_location = Some((genome_id, scaffold));

        let is_paralog = self.cluster_is_paralog[current_cluster];
        let existing_node = self.node_map_dense[current_cluster];
        let has_node = existing_node != NodeIndex::end();

        if is_contig_start {
            // Start of a contig
            if let Some(p) = self.prev {
                self.graph[p].has_end = true;
            }

            if has_node && !is_paralog {
                // Existing non-paralog node
                let node_idx = existing_node;
                self.graph[node_idx].size += 1;
                self.graph[node_idx].has_end = true;
                self.push_node_member(node_idx, genome_id, seq_id);
                if let Some(data) = self.cluster_data_dense[current_cluster] {
                    self.graph[node_idx].lengths.push(data.dna_sequence.len());
                    if self.all_dna {
                        self.graph[node_idx].dna.push(data.dna_sequence.clone());
                    }
                }
                self.prev = Some(node_idx);
            } else {
                // New node (or paralog)
                let node_idx = add_node(
                    &mut self.graph,
                    &mut self.node_map,
                    current_cluster,
                    self.cluster_centroids,
                    self.cluster_data,
                    genome_id,
                    &seq_id,
                    is_paralog,
                    true,
                    self.defer_copies && is_paralog && self.centroid_context.contains_key(centroid),
                )?;
                if !is_paralog {
                    self.node_map_dense[current_cluster] = node_idx;
                } else {
                    self.graph[node_idx].creation_order = self.next_paralog_id;
                    self.next_paralog_id += 1;
                    self.centroid_context
                        .entry(centroid.clone())
                        .or_insert_with(Vec::new)
                        .push((node_idx, genome_id));
                }
                self.prev = Some(node_idx);
            }
        } else {
            // Middle of contig
            if is_paralog {
                // Create new paralog node
                let node_idx = add_node(
                    &mut self.graph,
                    &mut self.node_map,
                    current_cluster,
                    self.cluster_centroids,
                    self.cluster_data,
                    genome_id,
                    &seq_id,
                    true,
                    false,
                    self.defer_copies && self.centroid_context.contains_key(centroid),
                )?;

                self.graph[node_idx].creation_order = self.next_paralog_id;
                self.next_paralog_id += 1;
                self.centroid_context
                    .entry(centroid.clone())
                    .or_insert_with(Vec::new)
                    .push((node_idx, genome_id));

                if let Some(p) = self.prev {
                    let edge = GeneEdge {
                        size: 1,
                        members: {
                            let mut s = BTreeSet::new();
                            s.insert(genome_id);
                            s
                        },
                        ..GeneEdge::default()
                    };
                    add_indexed_edge(&mut self.graph, &mut self.edge_index, p, node_idx, edge);
                }
                self.prev = Some(node_idx);
            } else if !has_node {
                let node_idx = add_node(
                    &mut self.graph,
                    &mut self.node_map,
                    current_cluster,
                    self.cluster_centroids,
                    self.cluster_data,
                    genome_id,
                    &seq_id,
                    false,
                    false,
                    false,
                )?;
                self.node_map_dense[current_cluster] = node_idx;

                if let Some(p) = self.prev {
                    let edge = GeneEdge {
                        size: 1,
                        members: {
                            let mut s = BTreeSet::new();
                            s.insert(genome_id);
                            s
                        },
                        ..GeneEdge::default()
                    };
                    add_indexed_edge(&mut self.graph, &mut self.edge_index, p, node_idx, edge);
                }
                self.prev = Some(node_idx);
            } else {
                let node_idx = existing_node;
                self.graph[node_idx].size += 1;
                self.push_node_member(node_idx, genome_id, seq_id);

                if let Some(data) = self.cluster_data_dense[current_cluster] {
                    self.graph[node_idx].lengths.push(data.dna_sequence.len());
                    if self.all_dna {
                        self.graph[node_idx].dna.push(data.dna_sequence.clone());
                    }
                }

                if let Some(p) = self.prev {
                    if let Some(edge_idx) = indexed_edge(&self.edge_index, p, node_idx) {
                        self.graph[edge_idx].size += 1;
                        self.push_edge_member(edge_idx, genome_id);
                    } else {
                        let edge = GeneEdge {
                            size: 1,
                            members: {
                                let mut s = BTreeSet::new();
                                s.insert(genome_id);
                                s
                            },
                            ..GeneEdge::default()
                        };
                        add_indexed_edge(&mut self.graph, &mut self.edge_index, p, node_idx, edge);
                    }
                }
                self.prev = Some(node_idx);
            }
        }
        Ok(())
    }

    fn finish(mut self) -> CompactNetworkParts {
        if let Some(p) = self.prev {
            self.graph[p].has_end = true;
        }
        let node_sets: Vec<(usize, BTreeSet<usize>, HashSet<String>)> = self
            .node_members_acc
            .into_par_iter()
            .zip(self.node_seq_ids_acc.into_par_iter())
            .enumerate()
            .filter_map(|(i, (mut m, s))| {
                if m.is_empty() && s.is_empty() {
                    return None;
                }
                m.sort_unstable();
                m.dedup();
                let mut hs = HashSet::with_capacity(s.len() + 1);
                hs.extend(s);
                Some((
                    i,
                    m.into_iter().collect::<BTreeSet<_>>(),
                    hs,
                ))
            })
            .collect();
        for (i, mut m, mut s) in node_sets {
            let w = &mut self.graph[NodeIndex::new(i)];
            if !w.members.is_empty() {
                for &x in &w.members {
                    m.insert(x);
                }
            }
            w.members = m;
            if !w.seq_ids.is_empty() {
                for x in std::mem::take(&mut w.seq_ids) {
                    s.insert(x);
                }
            }
            w.seq_ids = s;
        }
        let edge_sets: Vec<(usize, BTreeSet<usize>)> = self
            .edge_members_acc
            .into_par_iter()
            .enumerate()
            .filter_map(|(i, mut m)| {
                if m.is_empty() {
                    return None;
                }
                m.sort_unstable();
                m.dedup();
                Some((i, m.into_iter().collect::<BTreeSet<_>>()))
            })
            .collect();
        for (i, mut m) in edge_sets {
            let w = &mut self.graph[EdgeIndex::new(i)];
            if !w.members.is_empty() {
                for &x in &w.members {
                    m.insert(x);
                }
            }
            w.members = m;
        }
        (self.graph, self.centroid_context, self.seqid_to_centroid)
    }
}

fn indexed_edge<S: std::hash::BuildHasher>(
    index: &HashMap<(NodeIndex, NodeIndex), EdgeIndex, S>,
    first: NodeIndex,
    second: NodeIndex,
) -> Option<EdgeIndex> {
    index
        .get(&(first, second))
        .or_else(|| index.get(&(second, first)))
        .copied()
}

fn add_indexed_edge<S: std::hash::BuildHasher>(
    graph: &mut Graph<GeneNode, GeneEdge>,
    index: &mut HashMap<(NodeIndex, NodeIndex), EdgeIndex, S>,
    first: NodeIndex,
    second: NodeIndex,
    edge: GeneEdge,
) {
    let edge = add_ordered_edge(graph, first, second, edge);
    index.insert((first, second), edge);
}

fn add_node(
    graph: &mut Graph<GeneNode, GeneEdge>,
    node_map: &mut HashMap<usize, NodeIndex>,
    cluster_id: usize,
    cluster_centroids: &HashMap<usize, String>,
    cluster_data: &HashMap<usize, ClusterData>,
    genome_id: usize,
    seq_id: &str,
    is_paralog: bool,
    has_end: bool,
    defer_payload: bool,
) -> Result<NodeIndex> {
    let centroid = cluster_centroids
        .get(&cluster_id)
        .map(|s| s.clone())
        .unwrap_or_default();
    let data = cluster_data.get(&cluster_id);
    let payload = data.filter(|_| !defer_payload);

    let node = GeneNode {
        size: 1,
        creation_order: cluster_id,
        centroid: vec![centroid.clone()],
        max_len_id: 0,
        members: {
            let mut s = BTreeSet::new();
            s.insert(genome_id);
            s
        },
        seq_ids: {
            let mut s = HashSet::new();
            s.insert(seq_id.to_string());
            s
        },
        has_end,
        protein: payload
            .as_ref()
            .map(|d| vec![d.prot_sequence.clone()])
            .unwrap_or_default(),
        dna: payload
            .as_ref()
            .map(|d| vec![d.dna_sequence.clone()])
            .unwrap_or_default(),
        annotation: payload
            .as_ref()
            .map(|d| d.annotation.clone())
            .unwrap_or_default(),
        description: payload
            .as_ref()
            .map(|d| d.description.clone())
            .unwrap_or_default(),
        lengths: data
            .as_ref()
            .map(|d| vec![d.dna_sequence.len()])
            .unwrap_or_default(),
        long_centroid_id: (
            data.as_ref().map(|d| d.dna_sequence.len()).unwrap_or(0),
            centroid,
        ),
        paralog: is_paralog,
        merged_dna: false,
    };

    let node_idx = graph.add_node(node);
    if !is_paralog {
        node_map.insert(cluster_id, node_idx);
    }
    Ok(node_idx)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indexed_edges_match_graph_lookup_with_parallel_edges_and_loops() {
        let mut graph = Graph::default();
        let a = graph.add_node(GeneNode::default());
        let b = graph.add_node(GeneNode::default());
        let c = graph.add_node(GeneNode::default());
        let mut index = HashMap::new();
        for (first, second) in [(a, b), (b, a), (a, a), (b, c), (a, b), (a, a), (b, a)] {
            add_indexed_edge(
                &mut graph,
                &mut index,
                first,
                second,
                GeneEdge {
                    size: 1,
                    members: BTreeSet::new(),
                    ..GeneEdge::default()
                },
            );
            for x in [a, b, c] {
                for y in [a, b, c] {
                    assert_eq!(indexed_edge(&index, x, y), graph.find_edge(x, y));
                }
            }
        }
    }
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn deferred_payloads_are_restored_even_without_a_merge() -> Result<()> {
        let mut clusters = NamedTempFile::new()?;
        let mut data = NamedTempFile::new()?;
        let mut proteins = NamedTempFile::new()?;
        writeln!(
            clusters,
            ">Cluster 0\n0 1aa, >0_0_0... *\n1 1aa, >0_0_1... at 100%"
        )?;
        writeln!(data, "gff_file,scaffold_name,id,annotation,prot,dna,name,description\na,c,0_0_0,id,K,AAA,example,product")?;
        writeln!(proteins, ">0_0_0\nK\n>0_0_1\nK")?;
        let pending = PendingNetwork::load(
            clusters.path().to_str().unwrap(),
            data.path().to_str().unwrap(),
            proteins.path().to_str().unwrap(),
        )?;
        let (graph, _, _) = &pending.0;
        assert_eq!(
            graph.node_weights().filter(|n| !n.dna.is_empty()).count(),
            1
        );
        let (graph, _) = pending.collapse()?;
        assert_eq!(graph.node_count(), 2);
        for node in graph.node_weights() {
            assert_eq!(node.dna, ["AAA"]);
            assert_eq!(node.protein, ["K"]);
            assert_eq!(node.annotation, "example");
            assert_eq!(node.description, "product");
        }
        Ok(())
    }

    #[test]
    fn genome_prefix_matches_split() {
        for id in ["", "_", "12", "12_3_4", "_x", "7__", "a_b", "0_refound_1"] {
            assert_eq!(genome_prefix(id), id.split('_').next().unwrap());
        }
    }

    /// The pre-optimisation parser, kept to check the streaming one.
    fn parse_cluster_file_reference(
        cluster_file: &str,
    ) -> (
        HashMap<String, usize>,
        HashMap<usize, String>,
        HashMap<usize, Vec<String>>,
    ) {
        let reader = BufReader::new(File::open(cluster_file).unwrap());
        let mut seq_to_cluster = HashMap::new();
        let mut cluster_centroids = HashMap::new();
        let mut cluster_members: HashMap<usize, Vec<String>> = HashMap::new();
        let mut current_cluster = 0;
        for line in reader.lines() {
            let line = line.unwrap();
            if line.starts_with('>') {
                current_cluster = line
                    .split_whitespace()
                    .last()
                    .and_then(|s| s.parse().ok())
                    .unwrap_or(0);
            } else if line.contains('>') {
                let parts: Vec<&str> = line.split('>').collect();
                if parts.len() >= 2 {
                    let seq_id = parts[1].split("...").next().unwrap_or("").to_string();
                    seq_to_cluster.insert(seq_id.clone(), current_cluster);
                    let genome_id = seq_id.split('_').next().unwrap_or("").to_string();
                    cluster_members
                        .entry(current_cluster)
                        .or_insert_with(Vec::new)
                        .push(genome_id);
                    if line.trim().ends_with('*') {
                        cluster_centroids.insert(current_cluster, seq_id);
                    }
                }
            }
        }
        (seq_to_cluster, cluster_centroids, cluster_members)
    }

    #[test]
    fn parse_cluster_file_matches_reference_parser() {
        let mut file = NamedTempFile::new().unwrap();
        write!(
            file,
            ">Cluster 0\n0\t1293aa, >0_0_0... *\n1\t1290aa, >1_0_5... at 99.15%\r\n\
             >Cluster 7\n0\t10aa, >2_3_1...\n1\t10aa, >odd>name... *  \n\
             junk line\n0\t5aa, >nodots\n>Cluster x\n0\t5aa, >3_1_1... *\n\
             1\t5aa, >0_2_9..."
        )
        .unwrap();
        let path = file.path().to_str().unwrap();
        let (a, b, paralogs) = parse_cluster_file(path).unwrap();
        let (x, y, z) = parse_cluster_file_reference(path);
        assert_eq!(a.len(), x.len());
        for (seq_id, &cluster) in &x {
            assert_eq!(a.get(seq_id), Some(cluster));
        }
        assert_eq!(b, y);
        let expected_paralogs: HashSet<usize> = z
            .iter()
            .filter_map(|(&cluster, members)| {
                let unique: HashSet<&str> = members.iter().map(|s| genome_prefix(s)).collect();
                (members.len() != unique.len()).then_some(cluster)
            })
            .collect();
        assert_eq!(paralogs, expected_paralogs);
    }

    #[test]
    fn packed_seq_id_is_bijective_and_rejects_noncanonical_ids() {
        assert_eq!(parse_packed_seq_id("0_0_0"), Some((0, 0, 0)));
        assert_eq!(parse_packed_seq_id("19999_12_4891"), Some((19999, 12, 4891)));
        assert_eq!(parse_packed_seq_id("00_0_1"), None);
        assert_eq!(parse_packed_seq_id("0_01_1"), None);
        assert_eq!(parse_packed_seq_id("0_refound_0"), None);
        assert_eq!(parse_packed_seq_id("1_2"), None);
        assert_eq!(parse_packed_seq_id("1_2_3_4"), None);
    }

    #[test]
    fn test_gene_node_creation() {
        let node = GeneNode::default();
        assert_eq!(node.size, 0);
        assert!(!node.paralog);
    }

    #[test]
    fn test_load_cluster_data_from_seven_column_csv() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(
            file,
            "clustering_id,gff_file,annotation_id,dna_sequence,prot_sequence,description,name"
        )
        .unwrap();
        writeln!(file, "0,genome,0_1,ATG,MP,description,gene").unwrap();

        let mut centroids = HashMap::new();
        centroids.insert(0, "0_1".to_string());
        let mut seq_to_cluster = CompactClusterMap::default();
        seq_to_cluster.insert("0_1", 0);

        let data =
            load_cluster_data(file.path().to_str().unwrap(), &centroids, &seq_to_cluster).unwrap();

        let cluster = data.get(&0).unwrap();
        assert_eq!(cluster.dna_sequence, "ATG");
        assert_eq!(cluster.prot_sequence, "MP");
        assert_eq!(cluster.description, "description");
        assert_eq!(cluster.annotation, "gene");
    }
}
