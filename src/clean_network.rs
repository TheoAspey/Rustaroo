//! Network cleaning algorithms - family collapse and graph cleanup
//!
//! Port of core functions from rustaroo/clean_network.py

use crate::family_index::{CloseCsr, ClusterScratch, FamilyIndex, FamilyLinks};
use crate::merge_nodes::{
    merge_node_in_creation_order, merge_paralog_cluster_in_creation_order, next_creation_order,
    ParalogPayload,
};
use crate::network::Graph;
use crate::network::{ordered_edges, GeneEdge, GeneNode};
use crate::reference::fxhash;
use anyhow::Result;
use petgraph::graph::{EdgeIndex, NodeIndex};
use petgraph::unionfind::UnionFind;
use petgraph::visit::{EdgeRef, IntoEdgeReferences, NodeIndexable};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::mem::size_of;
use std::sync::{OnceLock, RwLock};
use std::time::{Duration, Instant};

pub fn clean_misassembly_edges(graph: &mut Graph<GeneNode, GeneEdge>, threshold: usize) {
    let bad: Vec<_> = graph
        .edge_indices()
        .filter(|&edge| {
            let (first, second) = graph
                .edge_endpoints(edge)
                .expect("Existing edge has endpoints");
            let support = graph[edge].size;
            support < threshold
                && (graph[first].has_end
                    || graph[second].has_end
                    || (support as f64) < 0.05 * graph[first].size.min(graph[second].size) as f64)
        })
        .collect();
    for edge in bad {
        graph.remove_edge(edge);
    }
}

/// Trim low support trailing ends (genes at contig ends with low support)
pub fn trim_low_support_trailing_ends(
    graph: &mut Graph<GeneNode, GeneEdge>,
    min_support: usize,
    max_recursive: usize,
) -> Result<()> {
    let mut candidates: Vec<_> = graph.node_indices().collect();
    for _iteration in 0..max_recursive {
        let bad_nodes: Vec<_> = candidates
            .into_iter()
            .filter(|&node| {
                graph.node_weight(node).is_some()
                    && graph[node].size < min_support
                    && graph.edges(node).count() <= 1
            })
            .collect();
        if bad_nodes.is_empty() {
            break;
        }
        let mut affected = Vec::new();
        for node in bad_nodes {
            affected.extend(graph.neighbors(node));
            graph.remove_node(node);
        }
        affected.sort_unstable();
        affected.dedup();
        candidates = affected;
    }

    Ok(())
}

/// Modified BFS to explore neighborhood up to depth limit
pub fn mod_bfs_edges(
    graph: &Graph<GeneNode, GeneEdge>,
    source: NodeIndex,
    depth_limit: Option<usize>,
) -> Vec<(NodeIndex, NodeIndex, usize)> {
    let mut scratch = BfsScratch::default();
    mod_bfs_edges_with_scratch(graph, source, depth_limit, true, &mut scratch);
    scratch.edges
}

#[derive(Default)]
struct BfsScratch {
    visited_generation: Vec<u32>,
    generation: u32,
    queue: VecDeque<(NodeIndex, usize)>,
    edges: Vec<(NodeIndex, NodeIndex, usize)>,
    reached: Vec<NodeIndex>,
    #[cfg(test)]
    owner: Vec<u32>,
    adjacency: Option<Vec<OnceLock<Box<[NodeIndex]>>>>,
    edge_order: Vec<(u64, EdgeIndex, NodeIndex)>,
}

impl BfsScratch {
    fn with_adjacency_cache() -> Self {
        Self {
            adjacency: Some(Vec::new()),
            ..Self::default()
        }
    }

    fn start_walk(&mut self, bound: usize) {
        self.queue.clear();
        if self.visited_generation.len() < bound {
            self.visited_generation.resize(bound, 0);
        }
        self.generation = self.generation.wrapping_add(1);
        if self.generation == 0 {
            self.visited_generation.fill(0);
            self.generation = 1;
        }
    }

    fn ensure_adjacency(&mut self, bound: usize) {
        if let Some(cache) = &mut self.adjacency {
            if cache.len() < bound {
                cache.resize_with(bound, OnceLock::new);
            }
        }
    }

    fn invalidate_merge(&mut self, graph: &Graph<GeneNode, GeneEdge>, merged: NodeIndex) {
        // Only the merged node and the endpoints of its replacement edges
        // can have stale adjacency. A reused node slot is invalidated too.
        for node in std::iter::once(merged).chain(graph.neighbors(merged)) {
            if let Some(entry) = self
                .adjacency
                .as_mut()
                .and_then(|a| a.get_mut(node.index()))
            {
                entry.take();
            }
        }
    }
}

fn cached_neighbors<'a>(
    graph: &Graph<GeneNode, GeneEdge>,
    node: NodeIndex,
    cache: &'a [OnceLock<Box<[NodeIndex]>>],
    edge_order: &mut Vec<(u64, EdgeIndex, NodeIndex)>,
) -> &'a [NodeIndex] {
    cache[node.index()].get_or_init(|| {
        ordered_edges(graph, node, edge_order);
        edge_order.iter().map(|&(_, _, child)| child).collect()
    })
}

fn mod_bfs_nodes_shared(
    graph: &Graph<GeneNode, GeneEdge>,
    source: NodeIndex,
    depth_limit: usize,
    adjacency: &[OnceLock<Box<[NodeIndex]>>],
    scratch: &mut BfsScratch,
    out: &mut Vec<NodeIndex>,
) {
    let bound = graph.node_bound();
    scratch.start_walk(bound);
    out.clear();
    scratch.visited_generation[source.index()] = scratch.generation;
    scratch.queue.push_back((source, depth_limit));
    while let Some((parent, depth_now)) = scratch.queue.pop_front() {
        for &child in cached_neighbors(graph, parent, adjacency, &mut scratch.edge_order) {
            let slot = &mut scratch.visited_generation[child.index()];
            if *slot != scratch.generation {
                *slot = scratch.generation;
                out.push(child);
                if depth_now > 1 {
                    scratch.queue.push_back((child, depth_now - 1));
                }
            }
        }
    }
    out.push(source);
}

fn mod_bfs_edges_with_scratch<'a>(
    graph: &Graph<GeneNode, GeneEdge>,
    source: NodeIndex,
    depth_limit: Option<usize>,
    record_edges: bool,
    scratch: &'a mut BfsScratch,
) -> &'a [(NodeIndex, NodeIndex, usize)] {
    let bound = graph.node_bound();
    scratch.start_walk(bound);
    scratch.ensure_adjacency(bound);
    scratch.edges.clear();
    scratch.reached.clear();
    scratch.visited_generation[source.index()] = scratch.generation;
    let depth_limit = depth_limit.unwrap_or(graph.node_count());
    scratch.queue.push_back((source, depth_limit));

    while let Some((parent, depth_now)) = scratch.queue.pop_front() {
        let mut discover = |child: NodeIndex| {
            if scratch.visited_generation[child.index()] != scratch.generation {
                scratch.visited_generation[child.index()] = scratch.generation;
                if record_edges {
                    scratch.edges.push((parent, child, depth_now));
                } else {
                    scratch.reached.push(child);
                }
                if depth_now > 1 {
                    scratch.queue.push_back((child, depth_now - 1));
                }
            }
        };
        if let Some(cache) = &mut scratch.adjacency {
            let neighbors = cached_neighbors(graph, parent, cache, &mut scratch.edge_order);
            neighbors.iter().copied().for_each(discover);
        } else {
            ordered_edges(graph, parent, &mut scratch.edge_order);
            for &(_, _, child) in &scratch.edge_order {
                discover(child);
            }
        }
    }

    &scratch.edges
}

#[cfg(test)]
mod bfs_tests {
    use super::*;
    use crate::network::add_ordered_edge;

    #[test]
    fn misassembly_cleaning_respects_support_and_fraction_boundaries() {
        let mut graph = Graph::<GeneNode, GeneEdge>::default();
        let large = graph.add_node(GeneNode {
            size: 100,
            ..Default::default()
        });
        let end = graph.add_node(GeneNode {
            size: 100,
            has_end: true,
            ..Default::default()
        });
        let equal_fraction = graph.add_node(GeneNode {
            size: 100,
            ..Default::default()
        });
        let low_fraction = graph.add_node(GeneNode {
            size: 100,
            ..Default::default()
        });
        let at_threshold = graph.add_node(GeneNode {
            size: 100,
            has_end: true,
            ..Default::default()
        });
        for (node, size) in [
            (end, 5),
            (equal_fraction, 5),
            (low_fraction, 4),
            (at_threshold, 6),
        ] {
            graph.add_edge(
                large,
                node,
                GeneEdge {
                    size,
                    members: BTreeSet::new(),
                    ..GeneEdge::default()
                },
            );
        }
        clean_misassembly_edges(&mut graph, 6);
        assert!(graph.find_edge(large, end).is_none());
        assert!(graph.find_edge(large, equal_fraction).is_some());
        assert!(graph.find_edge(large, low_fraction).is_none());
        assert!(graph.find_edge(large, at_threshold).is_some());
    }

    #[test]
    fn reusable_bfs_preserves_depth_limited_reachability() {
        let mut graph = Graph::<GeneNode, GeneEdge>::default();
        let nodes: Vec<_> = (0..5)
            .map(|_| graph.add_node(GeneNode::default()))
            .collect();
        for (first, second) in [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)] {
            graph.add_edge(
                nodes[first],
                nodes[second],
                GeneEdge {
                    size: 1,
                    members: BTreeSet::new(),
                    ..GeneEdge::default()
                },
            );
        }

        let mut scratch = BfsScratch::default();
        let first = mod_bfs_edges_with_scratch(&graph, nodes[0], Some(2), true, &mut scratch);
        assert_eq!(first.len(), 3);
        assert!(first.contains(&(nodes[0], nodes[1], 2)));
        assert!(first.contains(&(nodes[0], nodes[2], 2)));
        assert!(
            first.contains(&(nodes[1], nodes[3], 1)) || first.contains(&(nodes[2], nodes[3], 1))
        );

        let second = mod_bfs_edges_with_scratch(&graph, nodes[3], Some(1), true, &mut scratch);
        assert_eq!(second.len(), 3);
    }

    #[test]
    fn bfs_preserves_first_seen_edges_after_a_merge() -> Result<()> {
        let mut graph = Graph::default();
        let [first, second, shared, right, left] =
            std::array::from_fn(|_| graph.add_node(GeneNode::default()));
        for (from, to, member) in [
            (first, shared, 0),
            (right, first, 0),
            (second, left, 1),
            (shared, second, 1),
        ] {
            add_ordered_edge(
                &mut graph,
                from,
                to,
                GeneEdge {
                    size: 1,
                    members: BTreeSet::from([member]),
                    ..GeneEdge::default()
                },
            );
        }
        let mut scratch = BfsScratch::with_adjacency_cache();
        mod_bfs_edges_with_scratch(&graph, shared, Some(1), false, &mut scratch);
        assert_eq!(scratch.reached, [first, second]);

        let merged = merge_node_in_creation_order(&mut graph, &[first, second], &mut 1, true)?;
        scratch.invalidate_merge(&graph, merged);
        mod_bfs_edges_with_scratch(&graph, shared, Some(1), false, &mut scratch);
        assert_eq!(scratch.reached, [merged]);
        mod_bfs_edges_with_scratch(&graph, merged, Some(1), false, &mut scratch);
        assert_eq!(scratch.reached, [shared, right, left]);
        let edge = graph.find_edge(merged, shared).unwrap();
        assert_eq!(graph[edge].members, BTreeSet::from([0, 1]));
        assert_eq!(graph[edge].size, 2);
        Ok(())
    }
}

/// Cluster neighbors by sequence similarity (simplified single linkage)
pub fn cluster_neighbors(
    graph: &Graph<GeneNode, GeneEdge>,
    neighbours: &[NodeIndex],
    similarity_threshold: f64,
) -> Vec<Vec<NodeIndex>> {
    let mut clusters: Vec<Vec<NodeIndex>> = Vec::new();

    for &node in neighbours {
        let mut added = false;

        // Try to add to existing cluster
        for cluster in &mut clusters {
            let first_node = cluster[0];

            // Check if similar enough (simplified - in reality uses alignment)
            if are_nodes_similar(graph, node, first_node, similarity_threshold) {
                cluster.push(node);
                added = true;
                break;
            }
        }

        if !added {
            clusters.push(vec![node]);
        }
    }

    clusters
}

/// Check if two nodes are similar (simplified version)
fn are_nodes_similar(
    graph: &Graph<GeneNode, GeneEdge>,
    node1: NodeIndex,
    node2: NodeIndex,
    threshold: f64,
) -> bool {
    let seq1 = &graph[node1].protein[0];
    let seq2 = &graph[node2].protein[0];

    // Simple length-based similarity check (real version uses alignment)
    let len_diff = (seq1.len() as f64 - seq2.len() as f64).abs();
    let max_len = seq1.len().max(seq2.len()) as f64;

    if max_len == 0.0 {
        return false;
    }

    let similarity = 1.0 - (len_diff / max_len);
    similarity >= threshold
}

/// Collapse gene families - merge similar neighboring gene clusters
pub fn collapse_families(
    graph: &mut Graph<GeneNode, GeneEdge>,
    outdir: &str,
    family_threshold: f64,
    len_dif_percent: f64,
    depths: &[usize],
    n_cpu: usize,
    quiet: bool,
) -> Result<()> {
    let seqid_to_centroid: HashMap<String, String> = graph
        .node_weights()
        .flat_map(|node| {
            node.seq_ids
                .iter()
                .map(|seq_id| (seq_id.clone(), node.centroid[0].clone()))
        })
        .collect();
    let index = FamilyIndex::build(
        graph,
        outdir,
        family_threshold,
        len_dif_percent,
        n_cpu,
        false,
    )?;
    collapse_families_indexed(
        graph,
        &seqid_to_centroid,
        &index,
        depths,
        quiet,
        false,
        0.01,
    )
}

/// Read-only lookup from clustering sequence ID to its CD-HIT centroid ID.
pub trait CentroidLookup: Sync {
    fn get_centroid(&self, seq_id: &str) -> Option<&str>;
}

impl<S: std::hash::BuildHasher + Sync> CentroidLookup for HashMap<String, String, S> {
    fn get_centroid(&self, seq_id: &str) -> Option<&str> {
        self.get(seq_id).map(String::as_str)
    }
}

impl CentroidLookup for crate::network::CompactCentroidMap {
    fn get_centroid(&self, seq_id: &str) -> Option<&str> {
        self.get(seq_id)
    }
}

fn node_member_centroids<C: CentroidLookup>(
    graph: &Graph<GeneNode, GeneEdge>,
    node: NodeIndex,
    seqid_to_centroid: &C,
    index: &FamilyIndex,
) -> Result<(Box<[(usize, u32)]>, Box<[u32]>)> {
    let mut members = Vec::with_capacity(graph[node].seq_ids.len());
    for seq_id in &graph[node].seq_ids {
        let member = crate::network::genome_prefix(seq_id).parse::<usize>()?;
        let centroid = if seq_id.contains("refound") {
            graph[node].long_centroid_id.1.as_str()
        } else {
            seqid_to_centroid
                .get_centroid(seq_id)
                .ok_or_else(|| anyhow::anyhow!("Missing centroid for sequence {}", seq_id))?
        };
        let centroid_index = *index
            .centroid_to_index
            .get(centroid)
            .ok_or_else(|| anyhow::anyhow!("Missing indexed centroid {}", centroid))?;
        let centroid_u32 = u32::try_from(centroid_index)
            .map_err(|_| anyhow::anyhow!("Centroid index exceeds u32::MAX"))?;
        members.push((member, centroid_u32));
    }
    members.sort_unstable();
    members.dedup();
    let mut distinct_centroids: Vec<u32> = members.iter().map(|&(_, c)| c).collect();
    distinct_centroids.sort_unstable();
    distinct_centroids.dedup();
    Ok((members.into_boxed_slice(), distinct_centroids.into_boxed_slice()))
}

fn node_centroid_ids_of(
    graph: &Graph<GeneNode, GeneEdge>,
    node: NodeIndex,
    index: &FamilyIndex,
) -> Result<Box<[u32]>> {
    let mut ids = Vec::with_capacity(graph[node].centroid.len());
    for centroid in &graph[node].centroid {
        let idx = *index
            .centroid_to_index
            .get(centroid)
            .ok_or_else(|| anyhow::anyhow!("Missing indexed centroid {}", centroid))?;
        let id = u32::try_from(idx)
            .map_err(|_| anyhow::anyhow!("Centroid index exceeds u32::MAX"))?;
        ids.push(id);
    }
    ids.sort_unstable();
    ids.dedup();
    Ok(ids.into_boxed_slice())
}

#[inline]
fn sorted_u32_disjoint(mut a: &[u32], mut b: &[u32]) -> bool {
    while let (Some(&x), Some(&y)) = (a.first(), b.first()) {
        match x.cmp(&y) {
            std::cmp::Ordering::Less => a = &a[1..],
            std::cmp::Ordering::Greater => b = &b[1..],
            std::cmp::Ordering::Equal => return false,
        }
    }
    true
}

// Store only occupied words: genome identifiers need not be dense.
#[derive(Default)]
struct MemberMask(Vec<(usize, u64)>);

impl MemberMask {
    fn new(members: &BTreeSet<usize>) -> Self {
        let mut words = Vec::<(usize, u64)>::new();
        for &member in members {
            let word = member / 64;
            let bit = 1u64 << (member % 64);
            match words.last_mut() {
                Some((id, bits)) if *id == word => *bits |= bit,
                _ => words.push((word, bit)),
            }
        }
        Self(words)
    }

    fn union_two(first: &Self, second: &Self) -> Self {
        let (mut a, mut b) = (&first.0[..], &second.0[..]);
        let mut out = Vec::with_capacity(a.len().max(b.len()));
        while let (Some(&(i, x)), Some(&(j, y))) = (a.first(), b.first()) {
            match i.cmp(&j) {
                std::cmp::Ordering::Less => {
                    out.push((i, x));
                    a = &a[1..];
                }
                std::cmp::Ordering::Greater => {
                    out.push((j, y));
                    b = &b[1..];
                }
                std::cmp::Ordering::Equal => {
                    out.push((i, x | y));
                    a = &a[1..];
                    b = &b[1..];
                }
            }
        }
        out.extend_from_slice(a);
        out.extend_from_slice(b);
        Self(out)
    }

    fn is_disjoint(&self, other: &Self) -> bool {
        let (mut a, mut b) = (&self.0[..], &other.0[..]);
        while let (Some(&(i, x)), Some(&(j, y))) = (a.first(), b.first()) {
            match i.cmp(&j) {
                std::cmp::Ordering::Less => a = &a[1..],
                std::cmp::Ordering::Greater => b = &b[1..],
                std::cmp::Ordering::Equal => {
                    if x & y != 0 {
                        return false;
                    }
                    a = &a[1..];
                    b = &b[1..];
                }
            }
        }
        true
    }

    fn for_each_overlap(&self, other: &Self, mut f: impl FnMut(usize) -> bool) -> bool {
        let (mut a, mut b) = (&self.0[..], &other.0[..]);
        while let (Some(&(i, x)), Some(&(j, y))) = (a.first(), b.first()) {
            match i.cmp(&j) {
                std::cmp::Ordering::Less => a = &a[1..],
                std::cmp::Ordering::Greater => b = &b[1..],
                std::cmp::Ordering::Equal => {
                    let mut common = x & y;
                    while common != 0 {
                        let bit = common.trailing_zeros() as usize;
                        common &= common - 1;
                        if !f(i * 64 + bit) {
                            return false;
                        }
                    }
                    a = &a[1..];
                    b = &b[1..];
                }
            }
        }
        true
    }
}

const DENSE_WORD_LIMIT: usize = 65_536;

#[derive(Default)]
struct MemberCounts {
    epoch: u32,
    dense: Vec<(u32, u64, u64)>,
    sparse: fxhash::HashMap<usize, (u64, u64)>,
}

impl MemberCounts {
    fn count(&mut self, masks: &[MemberMask], cluster: &[NodeIndex]) -> (usize, usize) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.dense.fill((0, 0, 0));
            self.epoch = 1;
        }
        if !self.sparse.is_empty() {
            self.sparse.clear();
        }
        let epoch = self.epoch;
        let (mut total, mut repeated) = (0usize, 0usize);
        for node in cluster {
            for &(word, bits) in &masks[node.index()].0 {
                let (seen, multiple) = if word < DENSE_WORD_LIMIT {
                    if word >= self.dense.len() {
                        self.dense.resize(word + 1, (0, 0, 0));
                    }
                    let slot = &mut self.dense[word];
                    if slot.0 != epoch {
                        *slot = (epoch, 0, 0);
                    }
                    (&mut slot.1, &mut slot.2)
                } else {
                    let slot = self.sparse.entry(word).or_default();
                    (&mut slot.0, &mut slot.1)
                };
                total += (bits & !*seen).count_ones() as usize;
                let overlap = bits & *seen;
                repeated += (overlap & !*multiple).count_ones() as usize;
                *multiple |= overlap;
                *seen |= bits;
            }
        }
        (total - repeated, total)
    }
}

/// Per-node 2-bit bit-sliced incident edge multiplicity across genomes.
/// If any genome appears on > 3 incident edges of `node`, `has_gt3` is true
/// and `words` is empty; since `deg(second, m) >= shared(first, second, m)`,
/// any node with `has_gt3` immediately fails `split_gene_merge_allowed`.
#[derive(Default, Clone)]
struct EdgeDegreeMask {
    has_gt3: bool,
    words: Box<[(usize, u64, u64)]>,
}

impl EdgeDegreeMask {
    fn from_graph(graph: &Graph<GeneNode, GeneEdge>, node: NodeIndex) -> Self {
        let mut words: fxhash::HashMap<usize, (u64, u64)> = Default::default();
        for edge in graph.edges(node) {
            let mut last_word = usize::MAX;
            let mut word_bits = 0u64;
            for &member in &edge.weight().members {
                let word = member / 64;
                let bit = 1u64 << (member % 64);
                if word != last_word {
                    if last_word != usize::MAX {
                        let (b0, b1) = words.entry(last_word).or_default();
                        if (*b0 & *b1 & word_bits) != 0 {
                            return Self {
                                has_gt3: true,
                                words: Box::new([]),
                            };
                        }
                        let carry = *b0 & word_bits;
                        *b0 ^= word_bits;
                        *b1 ^= carry;
                    }
                    last_word = word;
                    word_bits = bit;
                } else {
                    word_bits |= bit;
                }
            }
            if last_word != usize::MAX {
                let (b0, b1) = words.entry(last_word).or_default();
                if (*b0 & *b1 & word_bits) != 0 {
                    return Self {
                        has_gt3: true,
                        words: Box::new([]),
                    };
                }
                let carry = *b0 & word_bits;
                *b0 ^= word_bits;
                *b1 ^= carry;
            }
        }
        let mut sorted: Vec<(usize, u64, u64)> =
            words.into_iter().map(|(w, (b0, b1))| (w, b0, b1)).collect();
        sorted.sort_unstable_by_key(|&(w, _, _)| w);
        Self {
            has_gt3: false,
            words: sorted.into_boxed_slice(),
        }
    }
}

struct FamilyState {
    links: FamilyLinks,
    close_csr: CloseCsr,
    masks: Vec<MemberMask>,
    node_members: Vec<Box<[(usize, u32)]>>,
    member_centroid_ids: Vec<Box<[u32]>>,
    node_centroid_ids: Vec<Box<[u32]>>,
    edge_degrees: Vec<EdgeDegreeMask>,
    bfs: BfsScratch,
    splits: SplitChecks,
    next_order: usize,
    multi_centroid: bool,
    merge_time: Duration,
}

enum ResolvedCluster {
    NoMerge,
    SingleMerge(Vec<NodeIndex>),
    MultiMerge,
}

#[derive(Default)]
struct Neighborhood {
    order: usize,
    nodes: Vec<NodeIndex>,
    clusters: Vec<Vec<NodeIndex>>,
    resolved: Vec<ResolvedCluster>,
    resolved_valid: bool,
}

fn is_center(graph: &Graph<GeneNode, GeneEdge>, order: usize, node: NodeIndex) -> bool {
    graph
        .node_weight(node)
        .is_some_and(|weight| weight.creation_order == order)
        && graph
            .edges(node)
            .take(3)
            .map(|edge| if edge.source() == edge.target() { 2 } else { 1 })
            .sum::<usize>()
            > 2
}

impl Neighborhood {
    fn stale(
        &self,
        graph: &Graph<GeneNode, GeneEdge>,
        state: &FamilyState,
        revision: usize,
    ) -> bool {
        // A changed edge of any expanded node necessarily led to a retired
        // node in this BFS. Edges beyond the depth limit are not read until
        // conflict resolution, which always uses the current graph.
        state.next_order != revision
            && self.nodes.iter().any(|&node| {
                state.splits.changed[node.index()] > revision
                    && graph
                        .node_weight(node)
                        .is_none_or(|n| n.creation_order >= revision)
            })
    }

    fn collect(
        &mut self,
        graph: &Graph<GeneNode, GeneEdge>,
        node: NodeIndex,
        depth: usize,
        bfs: &mut BfsScratch,
    ) {
        mod_bfs_edges_with_scratch(graph, node, Some(depth), false, bfs);
        bfs.reached.push(node);
        std::mem::swap(&mut self.nodes, &mut bfs.reached);
    }
}

struct FamilyWorkerScratch {
    bfs: BfsScratch,
    cluster: ClusterScratch,
    conflicts: ConflictScratch,
    split_cache: fxhash::HashMap<(NodeIndex, NodeIndex), (usize, bool)>,
    tmp_merges: Vec<Vec<NodeIndex>>,
}

impl Default for FamilyWorkerScratch {
    fn default() -> Self {
        Self {
            bfs: BfsScratch::default(),
            cluster: ClusterScratch::default(),
            conflicts: ConflictScratch::default(),
            split_cache: fxhash::HashMap::default(),
            tmp_merges: Vec::new(),
        }
    }
}

fn precompute_single_center(
    graph: &Graph<GeneNode, GeneEdge>,
    state: &FamilyState,
    job: &mut Neighborhood,
    components: &mut ClusterScratch,
    workers: &mut [FamilyWorkerScratch],
    outlier_support: f64,
) {
    job.clusters = state.links.clusters_parallel(&job.nodes, components);
    job.resolved.clear();
    if job.clusters.len() >= 2 && workers.len() > 1 {
        let cluster_count = job.clusters.len();
        let mut order_idx: Vec<usize> = (0..cluster_count).collect();
        order_idx.sort_unstable_by_key(|&i| std::cmp::Reverse(job.clusters[i].len()));
        let next_idx = std::sync::atomic::AtomicUsize::new(0);
        let clusters_ref = &job.clusters;
        let finished: Vec<Vec<(usize, ResolvedCluster)>> = workers
            .par_iter_mut()
            .map(|w| {
                let mut done = Vec::new();
                loop {
                    let slot = next_idx.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if slot >= order_idx.len() {
                        break;
                    }
                    let idx = order_idx[slot];
                    w.tmp_merges.clear();
                    resolve_readonly(
                        graph,
                        state,
                        clusters_ref[idx].clone(),
                        outlier_support,
                        &mut w.conflicts,
                        &mut w.split_cache,
                        &mut w.tmp_merges,
                    );
                    let res = match w.tmp_merges.len() {
                        0 => ResolvedCluster::NoMerge,
                        1 => ResolvedCluster::SingleMerge(w.tmp_merges.pop().unwrap()),
                        _ => ResolvedCluster::MultiMerge,
                    };
                    done.push((idx, res));
                }
                done
            })
            .collect();
        let mut ordered: Vec<Option<ResolvedCluster>> = (0..cluster_count).map(|_| None).collect();
        for (idx, res) in finished.into_iter().flatten() {
            ordered[idx] = Some(res);
        }
        job.resolved
            .extend(ordered.into_iter().map(|r| r.expect("Every cluster resolved")));
        job.resolved_valid = true;
    } else {
        job.resolved_valid = false;
    }
}

pub fn collapse_families_indexed<C: CentroidLookup>(
    graph: &mut Graph<GeneNode, GeneEdge>,
    seqid_to_centroid: &C,
    index: &FamilyIndex,
    depths: &[usize],
    quiet: bool,
    dna: bool,
    outlier_support: f64,
) -> Result<()> {
    let close_csr = CloseCsr::from_index(index)?;
    let bound = graph.node_bound();
    let mut node_members = vec![Box::<[(usize, u32)]>::default(); bound];
    let mut member_centroid_ids = vec![Box::<[u32]>::default(); bound];
    let mut node_centroid_ids = vec![Box::<[u32]>::default(); bound];
    let mut edge_degrees = vec![EdgeDegreeMask::default(); bound];
    let mut masks = Vec::new();
    masks.resize_with(bound, MemberMask::default);
    {
        let graph = &*graph;
        let error = node_members
            .par_iter_mut()
            .zip(&mut member_centroid_ids)
            .zip(&mut node_centroid_ids)
            .zip(&mut edge_degrees)
            .zip(&mut masks)
            .enumerate()
            .find_map_first(|(i, ((((slot, m_cids), n_cids), deg), mask))| {
                let node = NodeIndex::new(i);
                let weight = graph.node_weight(node)?;
                *mask = MemberMask::new(&weight.members);
                *deg = EdgeDegreeMask::from_graph(graph, node);
                match node_centroid_ids_of(graph, node, index) {
                    Ok(ids) => *n_cids = ids,
                    Err(error) => return Some(error),
                }
                match node_member_centroids(graph, node, seqid_to_centroid, index) {
                    Ok((members, distinct)) => {
                        *slot = members;
                        *m_cids = distinct;
                        None
                    }
                    Err(error) => Some(error),
                }
            });
        if let Some(error) = error {
            return Err(error);
        }
    }
    let mut state = FamilyState {
        links: FamilyLinks::new(graph, index)?,
        close_csr,
        masks,
        node_members,
        member_centroid_ids,
        node_centroid_ids,
        edge_degrees,
        bfs: BfsScratch::with_adjacency_cache(),
        splits: SplitChecks::new(bound),
        next_order: next_creation_order(graph),
        multi_centroid: !dna,
        merge_time: Duration::ZERO,
    };
    let mut components = ClusterScratch::default();
    // Each worker has a u32 centroid-to-position table, not a copy of the graph.
    let table_bytes = state.links.key_count().max(1) * size_of::<u32>();
    let worker_budget = job_memory_limit()
        .map(|total| (total / 32) as usize)
        .unwrap_or(256 * 1024 * 1024)
        .max(256 * 1024 * 1024);
    let width = rayon::current_num_threads().min(1 + worker_budget / table_bytes);
    let mut workers: Vec<_> = (0..width)
        .map(|_| FamilyWorkerScratch::default())
        .collect();
    let mut batch = Vec::<Neighborhood>::new();
    let mut wave_centers = Vec::<(usize, NodeIndex)>::new();
    let mut conflicts = ConflictScratch::default();
    let mut compacted_at = state.next_order;

    for &depth in depths {
        let depth_started = Instant::now();
        if compacted_at != state.next_order {
            state.links.compact();
            compacted_at = state.next_order;
        }
        let mut last_compact_nodes = graph.node_count();
        if !quiet {
            println!("Processing depth: {}", depth);
        }

        let mut search_space: Vec<_> = graph
            .node_indices()
            .map(|node| logical_node_key(graph, node))
            .collect();
        search_space.sort_unstable();
        let mut iteration_num = 1;

        while !search_space.is_empty() {
            if compacted_at != state.next_order
                && graph.node_count().saturating_mul(5) <= last_compact_nodes.saturating_mul(4)
            {
                state.links.compact();
                compacted_at = state.next_order;
                last_compact_nodes = graph.node_count();
            }
            if !quiet {
                println!("Iteration: {}", iteration_num);
            }
            iteration_num += 1;
            let iteration_started = Instant::now();
            let mut centers_examined = 0usize;
            let mut neighborhood_nodes = 0usize;
            let mut bfs_time = Duration::ZERO;
            let mut cluster_time = Duration::ZERO;
            let mut resolve_time = Duration::ZERO;
            state.merge_time = Duration::ZERO;
            let mut recomputed = 0usize;

            // Only new merges enter the next round, already in creation order.
            // A recycled graph slot cannot stand in for its previous occupant.
            let mut pending = std::mem::take(&mut search_space).into_iter();
            let limit = if width > 1 {
                if depth == 1 {
                    64 * width
                } else {
                    8 * width
                }
            } else {
                1
            };
            let volume_cap = 65_536usize.max(4096 * width);
            while pending.len() != 0 {
                let revision = state.next_order;
                let mut count = 0;
                let mut volume = 0;
                let started = Instant::now();
                if width > 1 && limit > 1 {
                    state.bfs.ensure_adjacency(graph.node_bound());
                    let wave_size = width.max(1);
                    while count < limit && volume < volume_cap {
                        wave_centers.clear();
                        let take_max = (limit - count).min(wave_size);
                        for (order, node) in pending.by_ref() {
                            if !is_center(graph, order, node) {
                                continue;
                            }
                            wave_centers.push((order, node));
                            if wave_centers.len() == take_max {
                                break;
                            }
                        }
                        if wave_centers.is_empty() {
                            break;
                        }
                        let start_idx = count;
                        let new_count = count + wave_centers.len();
                        if batch.len() < new_count {
                            batch.resize_with(new_count, Neighborhood::default);
                        }
                        let adjacency = state
                            .bfs
                            .adjacency
                            .as_deref()
                            .expect("BFS adjacency cache");
                        if wave_centers.len() == 1 {
                            let (order, node) = wave_centers[0];
                            batch[start_idx].order = order;
                            mod_bfs_nodes_shared(
                                graph,
                                node,
                                depth,
                                adjacency,
                                &mut workers[0].bfs,
                                &mut batch[start_idx].nodes,
                            );
                            volume += batch[start_idx].nodes.len();
                        } else {
                            let graph_ref = &*graph;
                            let wave_slice = &mut batch[start_idx..new_count];
                            for (slot, &(order, _)) in wave_slice.iter_mut().zip(&wave_centers) {
                                slot.order = order;
                            }
                            let next_slot = std::sync::atomic::AtomicUsize::new(0);
                            struct SyncPtr(*mut Neighborhood);
                            unsafe impl Sync for SyncPtr {}
                            let base = SyncPtr(wave_slice.as_mut_ptr());
                            let base_ref = &base;
                            let centers_ref = &wave_centers;
                            workers.par_iter_mut().for_each(|w| {
                                loop {
                                    let idx = next_slot
                                        .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    if idx >= centers_ref.len() {
                                        break;
                                    }
                                    // SAFETY: each idx in 0..wave_centers.len() is claimed once.
                                    let slot: &mut Neighborhood =
                                        unsafe { &mut *base_ref.0.add(idx) };
                                    mod_bfs_nodes_shared(
                                        graph_ref,
                                        centers_ref[idx].1,
                                        depth,
                                        adjacency,
                                        &mut w.bfs,
                                        &mut slot.nodes,
                                    );
                                }
                            });
                            for slot in &batch[start_idx..new_count] {
                                volume += slot.nodes.len();
                            }
                        }
                        count = new_count;
                    }
                } else {
                    for (order, node) in pending.by_ref() {
                        if !is_center(graph, order, node) {
                            continue;
                        }
                        if count == batch.len() {
                            batch.push(Neighborhood::default());
                        }
                        batch[count].order = order;
                        batch[count].collect(graph, node, depth, &mut state.bfs);
                        volume += batch[count].nodes.len();
                        count += 1;
                        if count == limit || volume >= volume_cap {
                            break;
                        }
                    }
                }
                bfs_time += started.elapsed();

                let started = Instant::now();
                let ready = &mut batch[..count];
                if count > 1 && width > 1 && volume >= 1024 {
                    let graph_ref = &*graph;
                    let state_ref = &state;
                    let mut order_idx: Vec<usize> = (0..count).collect();
                    order_idx.sort_unstable_by_key(|&i| std::cmp::Reverse(ready[i].nodes.len()));
                    let next_job = std::sync::atomic::AtomicUsize::new(0);
                    struct SyncPtr(*mut Neighborhood);
                    unsafe impl Sync for SyncPtr {}
                    let base = SyncPtr(ready.as_mut_ptr());
                    let base_ref = &base;
                    workers.par_iter_mut().for_each(|w| {
                        loop {
                            let slot = next_job.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            if slot >= order_idx.len() {
                                break;
                            }
                            let idx = order_idx[slot];
                            // SAFETY: each idx in 0..count is claimed by at most one worker.
                            let job: &mut Neighborhood = unsafe { &mut *base_ref.0.add(idx) };
                            job.clusters = state_ref.links.clusters(&job.nodes, &mut w.cluster);
                            job.resolved.clear();
                            job.resolved.reserve(job.clusters.len());
                            for cluster in &job.clusters {
                                w.tmp_merges.clear();
                                resolve_readonly(
                                    graph_ref,
                                    state_ref,
                                    cluster.clone(),
                                    outlier_support,
                                    &mut w.conflicts,
                                    &mut w.split_cache,
                                    &mut w.tmp_merges,
                                );
                                let res = match w.tmp_merges.len() {
                                    0 => ResolvedCluster::NoMerge,
                                    1 => ResolvedCluster::SingleMerge(w.tmp_merges.pop().unwrap()),
                                    _ => ResolvedCluster::MultiMerge,
                                };
                                job.resolved.push(res);
                            }
                            job.resolved_valid = true;
                        }
                    });
                } else if count == 1 && width > 1 && ready[0].nodes.len() >= 2048 {
                    precompute_single_center(
                        graph,
                        &state,
                        &mut ready[0],
                        &mut components,
                        &mut workers,
                        outlier_support,
                    );
                } else {
                    for job in ready.iter_mut() {
                        job.clusters = state.links.clusters(&job.nodes, &mut components);
                        job.resolved.clear();
                        job.resolved_valid = false;
                    }
                }
                cluster_time += started.elapsed();

                for job in ready {
                    let mut job_revision = revision;
                    if job.stale(graph, &state, revision) {
                        let node = *job.nodes.last().expect("Center is appended last");
                        if !is_center(graph, job.order, node) {
                            continue;
                        }
                        recomputed += 1;
                        job_revision = state.next_order;
                        let started = Instant::now();
                        job.collect(graph, node, depth, &mut state.bfs);
                        bfs_time += started.elapsed();
                        let started = Instant::now();
                        if width > 1 && job.nodes.len() >= 2048 {
                            precompute_single_center(
                                graph,
                                &state,
                                job,
                                &mut components,
                                &mut workers,
                                outlier_support,
                            );
                        } else {
                            job.clusters = state.links.clusters(&job.nodes, &mut components);
                            job.resolved.clear();
                            job.resolved_valid = false;
                        }
                        cluster_time += started.elapsed();
                    }
                    centers_examined += 1;
                    neighborhood_nodes += job.nodes.len();
                    let started = Instant::now();
                    if job.resolved_valid {
                        for (cluster, res) in job.clusters.drain(..).zip(job.resolved.drain(..)) {
                            let untouched = state.next_order == job_revision
                                || cluster
                                    .iter()
                                    .all(|&n| state.splits.changed[n.index()] <= job_revision);
                            match (untouched, res) {
                                (true, ResolvedCluster::NoMerge) => {}
                                (true, ResolvedCluster::SingleMerge(component)) => {
                                    state.merge(graph, index, &component, &mut search_space)?;
                                }
                                _ => {
                                    state.resolve(
                                        graph,
                                        index,
                                        cluster,
                                        outlier_support,
                                        width > 1,
                                        &mut conflicts,
                                        &mut search_space,
                                    )?;
                                }
                            }
                        }
                    } else {
                        for cluster in job.clusters.drain(..) {
                            state.resolve(
                                graph,
                                index,
                                cluster,
                                outlier_support,
                                width > 1,
                                &mut conflicts,
                                &mut search_space,
                            )?;
                        }
                    }
                    resolve_time += started.elapsed();
                }
                if volume >= volume_cap {
                    batch.clear();
                }
            }

            log::debug!(
                "Cleaning depth {} iteration {}: {} centers, {} neighborhood nodes, {} merges, {:.3}s (BFS {:.3}s, clusters {:.3}s, conflicts {:.3}s, merges {:.3}s, {recomputed} recomputed)",
                depth,
                iteration_num - 1,
                centers_examined,
                neighborhood_nodes,
                search_space.len(),
                iteration_started.elapsed().as_secs_f64(),
                bfs_time.as_secs_f64(),
                cluster_time.as_secs_f64(),
                resolve_time.saturating_sub(state.merge_time).as_secs_f64(),
                state.merge_time.as_secs_f64(),
            );
        }

        log::debug!(
            "Cleaning depth {} completed in {:.3}s",
            depth,
            depth_started.elapsed().as_secs_f64()
        );
    }

    Ok(())
}

#[derive(Default)]
struct ConflictScratch {
    counts: MemberCounts,
    subset: Vec<NodeIndex>,
    components: ClusterScratch,
}

fn resolve_readonly(
    graph: &Graph<GeneNode, GeneEdge>,
    state: &FamilyState,
    mut cluster: Vec<NodeIndex>,
    outlier_support: f64,
    scratch: &mut ConflictScratch,
    split_cache: &mut fxhash::HashMap<(NodeIndex, NodeIndex), (usize, bool)>,
    out_merges: &mut Vec<Vec<NodeIndex>>,
) {
    let (singletons, total) = scratch.counts.count(&state.masks, &cluster);
    if singletons == total {
        out_merges.push(cluster);
        return;
    }
    cluster.sort_by_key(|&node| std::cmp::Reverse(graph[node].size));
    let allow_splits = singletons as f64 / total as f64 >= outlier_support;
    let subset = &mut scratch.subset;
    while cluster.len() > 1 {
        let first = cluster[0];
        subset.clear();
        cluster.retain(|&second| {
            let selected = first == second
                || state.masks[first.index()].is_disjoint(&state.masks[second.index()])
                || (allow_splits && {
                    let rev = state.splits.changed[first.index()]
                        .max(state.splits.changed[second.index()]);
                    let pair = (first, second);
                    if let Some(&(stamp, val)) = state.splits.results.get(&pair) {
                        if stamp == rev {
                            val
                        } else if let Some(&(stamp, val)) = split_cache.get(&pair) {
                            if stamp == rev {
                                val
                            } else {
                                let val = split_gene_merge_allowed_fast(graph, state, first, second);
                                split_cache.insert(pair, (rev, val));
                                val
                            }
                        } else {
                            let val = split_gene_merge_allowed_fast(graph, state, first, second);
                            if split_cache.len() >= 131_072 {
                                split_cache.clear();
                            }
                            split_cache.insert(pair, (rev, val));
                            val
                        }
                    } else if let Some(&(stamp, val)) = split_cache.get(&pair) {
                        if stamp == rev {
                            val
                        } else {
                            let val = split_gene_merge_allowed_fast(graph, state, first, second);
                            split_cache.insert(pair, (rev, val));
                            val
                        }
                    } else {
                        let val = split_gene_merge_allowed_fast(graph, state, first, second);
                        if split_cache.len() >= 131_072 {
                            split_cache.clear();
                        }
                        split_cache.insert(pair, (rev, val));
                        val
                    }
                });
            if selected {
                subset.push(second);
            }
            !selected
        });
        if subset.len() > 1 {
            for component in state.links.clusters(subset, &mut scratch.components) {
                out_merges.push(component);
            }
        }
    }
}

impl FamilyState {
    fn split_allowed(
        &mut self,
        graph: &Graph<GeneNode, GeneEdge>,
        first: NodeIndex,
        second: NodeIndex,
    ) -> bool {
        let revision = self.splits.changed[first.index()].max(self.splits.changed[second.index()]);
        let pair = (first, second);
        if let Some(&(stamp, allowed)) = self.splits.results.get(&pair) {
            if stamp == revision {
                return allowed;
            }
        }
        let allowed = split_gene_merge_allowed_fast(graph, self, first, second);
        if self.splits.results.len() >= 262_144 {
            self.splits.results.clear();
        }
        self.splits.results.insert(pair, (revision, allowed));
        allowed
    }

    fn resolve(
        &mut self,
        graph: &mut Graph<GeneNode, GeneEdge>,
        index: &FamilyIndex,
        mut cluster: Vec<NodeIndex>,
        outlier_support: f64,
        parallel_splits: bool,
        scratch: &mut ConflictScratch,
        search_space: &mut Vec<(usize, NodeIndex)>,
    ) -> Result<()> {
        let (singletons, total) = scratch.counts.count(&self.masks, &cluster);
        if singletons == total {
            return self.merge(graph, index, &cluster, search_space);
        }
        cluster.sort_by_key(|&node| std::cmp::Reverse(graph[node].size));
        let allow_splits = singletons as f64 / total as f64 >= outlier_support;
        let subset = &mut scratch.subset;
        while cluster.len() > 1 {
            let first = cluster[0];
            if allow_splits && parallel_splits && cluster.len() >= 256 {
                let state_ref = &*self;
                let graph_ref = &*graph;
                let computed: Vec<(NodeIndex, usize, bool)> = cluster[1..]
                    .par_iter()
                    .filter_map(|&second| {
                        if state_ref.masks[first.index()]
                            .is_disjoint(&state_ref.masks[second.index()])
                        {
                            return None;
                        }
                        let rev = state_ref.splits.changed[first.index()]
                            .max(state_ref.splits.changed[second.index()]);
                        if let Some(&(stamp, _)) = state_ref.splits.results.get(&(first, second)) {
                            if stamp == rev {
                                return None;
                            }
                        }
                        let val = split_gene_merge_allowed_fast(graph_ref, state_ref, first, second);
                        Some((second, rev, val))
                    })
                    .collect();
                if self.splits.results.len() + computed.len() >= 262_144 {
                    self.splits.results.clear();
                }
                for (second, rev, val) in computed {
                    self.splits.results.insert((first, second), (rev, val));
                }
            }
            subset.clear();
            cluster.retain(|&second| {
                let selected = first == second
                    || self.masks[first.index()].is_disjoint(&self.masks[second.index()])
                    || (allow_splits && self.split_allowed(graph, first, second));
                if selected {
                    subset.push(second);
                }
                !selected
            });
            if subset.len() > 1 {
                for component in self.links.clusters(subset, &mut scratch.components) {
                    self.merge(graph, index, &component, search_space)?;
                }
            }
        }
        Ok(())
    }

    fn merge(
        &mut self,
        graph: &mut Graph<GeneNode, GeneEdge>,
        index: &FamilyIndex,
        cluster: &[NodeIndex],
        search_space: &mut Vec<(usize, NodeIndex)>,
    ) -> Result<()> {
        let started = Instant::now();
        let capacity = cluster
            .iter()
            .map(|n| self.node_members[n.index()].len())
            .sum();
        let mut members = Vec::with_capacity(capacity);
        let mut member_cids = Vec::new();
        let mut node_cids = Vec::new();
        let merged_mask_two = if cluster.len() == 2 {
            Some(MemberMask::union_two(
                &self.masks[cluster[0].index()],
                &self.masks[cluster[1].index()],
            ))
        } else {
            None
        };
        for &node in cluster {
            members.extend_from_slice(&std::mem::take(&mut self.node_members[node.index()]));
            member_cids.extend_from_slice(&std::mem::take(&mut self.member_centroid_ids[node.index()]));
            if self.multi_centroid {
                node_cids.extend_from_slice(&std::mem::take(&mut self.node_centroid_ids[node.index()]));
            } else {
                self.node_centroid_ids[node.index()] = Box::default();
            }
            self.masks[node.index()] = MemberMask::default();
            self.edge_degrees[node.index()] = EdgeDegreeMask::default();
        }
        let merged = merge_node_in_creation_order(
            graph,
            cluster,
            &mut self.next_order,
            self.multi_centroid,
        )?;
        members.sort_unstable();
        members.dedup();
        member_cids.sort_unstable();
        member_cids.dedup();
        let merged_node_cids = if self.multi_centroid {
            node_cids.sort_unstable();
            node_cids.dedup();
            node_cids.into_boxed_slice()
        } else {
            node_centroid_ids_of(graph, merged, index)?
        };
        if merged.index() >= self.node_members.len() {
            let new_len = merged.index() + 1;
            self.node_members.resize_with(new_len, Default::default);
            self.member_centroid_ids
                .resize_with(new_len, Default::default);
            self.node_centroid_ids
                .resize_with(new_len, Default::default);
            self.masks.resize_with(new_len, MemberMask::default);
            self.edge_degrees
                .resize_with(new_len, EdgeDegreeMask::default);
        }
        self.node_members[merged.index()] = members.into_boxed_slice();
        self.member_centroid_ids[merged.index()] = member_cids.into_boxed_slice();
        self.node_centroid_ids[merged.index()] = merged_node_cids;
        self.masks[merged.index()] =
            merged_mask_two.unwrap_or_else(|| MemberMask::new(&graph[merged].members));
        // Only `merged` and its immediate neighbors had their incident edges changed.
        self.edge_degrees[merged.index()] = EdgeDegreeMask::from_graph(graph, merged);
        let mut updated_neighbors: Vec<NodeIndex> = graph.neighbors(merged).collect();
        updated_neighbors.sort_unstable();
        updated_neighbors.dedup();
        for nb in updated_neighbors {
            if nb != merged {
                self.edge_degrees[nb.index()] = EdgeDegreeMask::from_graph(graph, nb);
            }
        }
        self.links.merge(cluster, merged);
        self.bfs.invalidate_merge(graph, merged);
        for node in cluster {
            self.splits.changed[node.index()] = self.next_order;
        }
        self.splits.invalidate_merge(graph, merged, self.next_order);
        search_space.push(logical_node_key(graph, merged));
        self.merge_time += started.elapsed();
        Ok(())
    }
}

fn split_gene_merge_allowed_fast(
    graph: &Graph<GeneNode, GeneEdge>,
    state: &FamilyState,
    first: NodeIndex,
    second: NodeIndex,
) -> bool {
    if !sorted_u32_disjoint(
        &state.node_centroid_ids[first.index()],
        &state.node_centroid_ids[second.index()],
    ) {
        return false;
    }
    let deg_a = &state.edge_degrees[first.index()];
    let deg_b = &state.edge_degrees[second.index()];
    if deg_a.has_gt3 || deg_b.has_gt3 {
        return false;
    }
    let mut shared_edges: Option<Vec<&BTreeSet<usize>>> = None;
    let (mut wa, mut wb) = (&deg_a.words[..], &deg_b.words[..]);
    while let (Some(&(ia, a0, a1)), Some(&(ib, b0, b1))) = (wa.first(), wb.first()) {
        match ia.cmp(&ib) {
            std::cmp::Ordering::Less => wa = &wa[1..],
            std::cmp::Ordering::Greater => wb = &wb[1..],
            std::cmp::Ordering::Equal => {
                // Bit lane overflows (a + b >= 4) iff (a1 & b1) | ((a1 | b1) & a0 & b0).
                let overflow = (a1 & b1) | ((a1 | b1) & a0 & b0);
                if overflow != 0 {
                    let shared = shared_edges.get_or_insert_with(|| {
                        graph
                            .edges(first)
                            .filter(|e| e.target() == second)
                            .map(|e| &e.weight().members)
                            .collect()
                    });
                    if shared.is_empty() {
                        return false;
                    }
                    let mut rem = overflow;
                    while rem != 0 {
                        let bit = rem.trailing_zeros() as usize;
                        rem &= rem - 1;
                        let count_ab = (((a1 >> bit) & 1) * 2 + ((a0 >> bit) & 1))
                            + (((b1 >> bit) & 1) * 2 + ((b0 >> bit) & 1));
                        if count_ab as usize > 3 + shared.len() {
                            return false;
                        }
                        let member = ia * 64 + bit;
                        let s = shared.iter().filter(|m| m.contains(&member)).count();
                        if (count_ab as usize) - s > 3 {
                            return false;
                        }
                    }
                }
                wa = &wa[1..];
                wb = &wb[1..];
            }
        }
    }

    let ca = &state.member_centroid_ids[first.index()];
    let cb = &state.member_centroid_ids[second.index()];
    if !ca.is_empty() && !cb.is_empty() && ca.len().saturating_mul(cb.len()) <= 64 {
        let mut any_close = false;
        let mut all_close = true;
        for &c1 in ca.iter() {
            for &c2 in cb.iter() {
                if state.close_csr.contains(c1 as usize, c2) {
                    any_close = true;
                } else {
                    all_close = false;
                }
            }
        }
        if !any_close {
            return true;
        }
        if all_close {
            return state.masks[first.index()].is_disjoint(&state.masks[second.index()]);
        }
    }

    let pairs_a = &state.node_members[first.index()][..];
    let pairs_b = &state.node_members[second.index()][..];
    let mut cur_a = 0usize;
    let mut cur_b = 0usize;
    state.masks[first.index()].for_each_overlap(&state.masks[second.index()], |member| {
        cur_a += pairs_a[cur_a..].partition_point(|&(m, _)| m < member);
        let end_a = cur_a + pairs_a[cur_a..].partition_point(|&(m, _)| m == member);
        assert!(cur_a != end_a, "Graph member missing from node sequence IDs");
        cur_b += pairs_b[cur_b..].partition_point(|&(m, _)| m < member);
        let end_b = cur_b + pairs_b[cur_b..].partition_point(|&(m, _)| m == member);
        assert!(cur_b != end_b, "Graph member missing from node sequence IDs");
        for &(_, c1) in &pairs_a[cur_a..end_a] {
            for &(_, c2) in &pairs_b[cur_b..end_b] {
                if state.close_csr.contains(c1 as usize, c2) {
                    return false;
                }
            }
        }
        cur_a = end_a;
        cur_b = end_b;
        true
    })
}

fn logical_node_key(graph: &Graph<GeneNode, GeneEdge>, node: NodeIndex) -> (usize, NodeIndex) {
    (graph[node].creation_order, node)
}

#[cfg(test)]
#[derive(Default)]
struct EdgeMemberCounts {
    epoch: u32,
    entries: Vec<(u32, u8)>,
}

#[cfg(test)]
impl EdgeMemberCounts {
    #[inline]
    fn reset(&mut self) {
        self.epoch = self.epoch.wrapping_add(1);
        if self.epoch == 0 {
            self.entries.fill((0, 0));
            self.epoch = 1;
        }
    }

    #[inline]
    fn inc(&mut self, member: usize) -> u8 {
        if member >= self.entries.len() {
            self.entries.resize(member + 1, (0, 0));
        }
        let slot = &mut self.entries[member];
        if slot.0 != self.epoch {
            *slot = (self.epoch, 1);
            1
        } else {
            slot.1 += 1;
            slot.1
        }
    }
}

struct SplitChecks {
    changed: Vec<usize>,
    results: fxhash::HashMap<(NodeIndex, NodeIndex), (usize, bool)>,
    #[cfg(test)]
    edge_counts: EdgeMemberCounts,
}

impl SplitChecks {
    fn new(bound: usize) -> Self {
        Self {
            changed: vec![0; bound],
            results: fxhash::HashMap::default(),
            #[cfg(test)]
            edge_counts: EdgeMemberCounts::default(),
        }
    }

    fn invalidate_merge(
        &mut self,
        graph: &Graph<GeneNode, GeneEdge>,
        merged: NodeIndex,
        order: usize,
    ) {
        if self.changed.len() <= merged.index() {
            self.changed.resize(merged.index() + 1, 0);
        }
        for node in std::iter::once(merged).chain(graph.neighbors(merged)) {
            self.changed[node.index()] = order;
        }
    }

    #[cfg(test)]
    fn allowed(
        &mut self,
        graph: &Graph<GeneNode, GeneEdge>,
        index: &FamilyIndex,
        members: &[Box<[(usize, usize)]>],
        first: NodeIndex,
        second: NodeIndex,
    ) -> bool {
        // The ordered predicate reads only these nodes and their incident
        // edges. A contraction stamps every changed endpoint, including reused slots.
        let revision = self.changed[first.index()].max(self.changed[second.index()]);
        let pair = (first, second);
        if let Some(&(stamp, allowed)) = self.results.get(&pair) {
            if stamp == revision {
                return allowed;
            }
        }
        let allowed =
            split_gene_merge_allowed(graph, index, members, first, second, &mut self.edge_counts);
        // Keep storage bounded even for a single very large neighbourhood.
        if self.results.len() >= 262_144 {
            self.results.clear();
        }
        self.results.insert(pair, (revision, allowed));
        allowed
    }
}

#[cfg(test)]
fn split_gene_merge_allowed(
    graph: &Graph<GeneNode, GeneEdge>,
    index: &FamilyIndex,
    node_members: &[Box<[(usize, usize)]>],
    first: NodeIndex,
    second: NodeIndex,
    edge_member_count: &mut EdgeMemberCounts,
) -> bool {
    if graph[first]
        .centroid
        .iter()
        .any(|centroid| graph[second].centroid.contains(centroid))
    {
        return false;
    }
    edge_member_count.reset();
    for node in [first, second] {
        for edge in graph.edges(node) {
            // Each shared edge was visited from first, including parallel edges.
            if node == second && edge.target() == first {
                continue;
            }
            for &member in &edge.weight().members {
                if edge_member_count.inc(member) > 3 {
                    return false;
                }
            }
        }
    }
    fn member_span(pairs: &[(usize, usize)], member: usize) -> &[(usize, usize)] {
        let start = pairs.partition_point(|&(m, _)| m < member);
        let end = start + pairs[start..].partition_point(|&(m, _)| m == member);
        assert!(start != end, "Graph member missing from node sequence IDs");
        &pairs[start..end]
    }
    for &member in graph[first].members.intersection(&graph[second].members) {
        let a = member_span(&node_members[first.index()], member);
        let b = member_span(&node_members[second.index()], member);
        for &(_, first_centroid) in a {
            for (_, second_centroid) in b {
                if index.close[first_centroid].contains(second_centroid) {
                    return false;
                }
            }
        }
    }
    true
}

/// Collapse paralogous gene copies
pub fn collapse_paralogs(
    graph: &mut Graph<GeneNode, GeneEdge>,
    centroid_context: &HashMap<String, Vec<(NodeIndex, usize)>>,
) -> Result<()> {
    collapse_paralogs_with(graph, centroid_context, |_, _| {})
}

/// Original 1.2.4 per-reference paralog assignment: the test oracle for
/// collapse_paralogs_nearest.
#[cfg(test)]
fn collapse_paralogs_legacy(
    graph: &mut Graph<GeneNode, GeneEdge>,
    centroid_context: &HashMap<String, Vec<(NodeIndex, usize)>>,
    mut prepare: impl FnMut(&mut Graph<GeneNode, GeneEdge>, &[(NodeIndex, usize)]),
) -> Result<()> {
    let mut next_order = next_creation_order(graph);
    let mut ordered_contexts: Vec<_> = centroid_context.iter().collect();
    ordered_contexts.sort_by_cached_key(|(_, contexts)| {
        contexts
            .iter()
            .map(|&(node, _)| logical_node_key(graph, node))
            .min()
    });
    let mut scratch = BfsScratch::with_adjacency_cache();
    let mut targets = vec![usize::MAX; graph.node_bound()];
    let mut workers = vec![DistanceWorker::default()];
    // Contexts refer to original copies only. Contraction preserves every
    // external edge, so connectivity can only grow, even when slots are reused.
    let mut components = UnionFind::<u32>::new(graph.node_bound());
    for edge in graph.edge_references() {
        components.union(edge.source().index() as u32, edge.target().index() as u32);
    }
    let mut walks = 0usize;
    let mut unreachable = 0usize;
    let mut parallel_walks = 0usize;
    for (_, contexts) in ordered_contexts {
        prepare(graph, contexts);
        let mut contexts = contexts.clone();
        contexts.sort_unstable_by_key(|&(node, member)| (logical_node_key(graph, node), member));
        let mut member_paralogs = BTreeMap::<usize, Vec<NodeIndex>>::new();
        for &(node, member) in &contexts {
            member_paralogs.entry(member).or_default().push(node);
        }
        if member_paralogs.len() < 2 {
            continue;
        }
        let Some((reference_member, references)) = paralog_reference(graph, &member_paralogs)
        else {
            continue;
        };
        let mut clusters: Vec<Vec<NodeIndex>> = references.iter().map(|&node| vec![node]).collect();
        let mut members: Vec<_> = references
            .iter()
            .map(|_| BTreeSet::from([reference_member]))
            .collect();
        if graph.node_bound() > targets.len() {
            targets.resize(graph.node_bound(), usize::MAX);
        }
        let mut per_component = fxhash::HashMap::<u32, Vec<NodeIndex>>::default();
        let mut limits = Vec::new();
        let mut seen = fxhash::HashMap::<usize, usize>::default();
        for &(node, member) in &contexts {
            if member != reference_member {
                let rank = seen.entry(member).or_default();
                *rank += 1;
                let slot = &mut targets[node.index()];
                if *slot == usize::MAX {
                    let root = components.find_mut(node.index() as u32);
                    per_component.entry(root).or_default().push(node);
                    *slot = limits.len();
                    limits.push(*rank);
                } else {
                    limits[*slot] = limits[*slot].max(*rank);
                }
            }
        }
        let mut distances = vec![std::collections::BinaryHeap::new(); limits.len()];
        scratch.ensure_adjacency(graph.node_bound());
        let adjacency = scratch
            .adjacency
            .as_deref()
            .expect("Target walk adjacency cache");
        if member_paralogs
            .iter()
            .all(|(&m, copies)| m == reference_member || copies.len() == 1)
        {
            // No target can use a reference already occupied by its own genome.
            // Seeding in reference order breaks equal-distance ties as before.
            let reachable: usize = references
                .iter()
                .filter_map(|node| per_component.remove(&components.find_mut(node.index() as u32)))
                .map(|nodes| nodes.len())
                .sum();
            unreachable += limits.len() - reachable;
            walks += usize::from(reachable != 0);
            walk_targets_legacy(
                graph,
                references,
                &targets,
                reachable,
                adjacency,
                &mut workers[0].scratch,
                |slot, cluster, d| {
                    distances[slot].push((d, cluster));
                },
            );
        } else {
            let jobs: Vec<_> = references
                .iter()
                .copied()
                .enumerate()
                .filter_map(|(cluster, node)| {
                    let root = components.find_mut(node.index() as u32);
                    let reachable = per_component.get(&root);
                    unreachable += limits.len() - reachable.map_or(0, Vec::len);
                    reachable.map(|nodes| (cluster, node, nodes.as_slice()))
                })
                .collect();
            walks += jobs.len();
            let width = distance_width(graph, limits.len()).min(jobs.len()).max(1);
            if workers.len() < width {
                workers.resize_with(width, DistanceWorker::default);
            }
            for batch in jobs.chunks(width) {
                let run =
                    |worker: &mut DistanceWorker,
                     &(_, node, reachable): &(usize, NodeIndex, &[NodeIndex])| {
                        worker.walk(graph, node, &targets, reachable, adjacency);
                    };
                if batch.len() == 1 {
                    run(&mut workers[0], &batch[0]);
                } else {
                    parallel_walks += batch.len();
                    workers
                        .par_iter_mut()
                        .zip(batch)
                        .for_each(|(worker, job)| run(worker, job));
                }
                // Replay hits in reference order. At copy k at most k-1
                // references are occupied by this genome, so retain its k best.
                for (&(cluster, _, _), worker) in batch.iter().zip(&workers) {
                    for &(slot, d) in &worker.hits {
                        let nearest = &mut distances[slot];
                        if nearest.len() < limits[slot] {
                            nearest.push((d, cluster));
                        } else if nearest.peek().is_some_and(|&worst| (d, cluster) < worst) {
                            *nearest.peek_mut().unwrap() = (d, cluster);
                        }
                    }
                }
            }
        }
        let mut reference_contexts = vec![None; references.len()];
        for &(node, member) in &contexts {
            if member == reference_member {
                continue;
            }
            let mut best = distances[targets[node.index()]]
                .iter()
                .filter(|&&(_, cluster)| !members[cluster].contains(&member))
                .min()
                .map(|&(_, cluster)| cluster);
            if best.is_none() {
                let context = weighted_context(graph, node, &mut scratch);
                let mut best_score = f64::NEG_INFINITY;
                for (cluster, cached) in reference_contexts.iter_mut().enumerate() {
                    if members[cluster].contains(&member) {
                        continue;
                    }
                    let reference = cached.get_or_insert_with(|| {
                        weighted_context(graph, references[cluster], &mut scratch)
                    });
                    let score: f64 = context
                        .iter()
                        .filter_map(|(centroid, &depth)| {
                            reference.get(centroid).map(|&reference_depth| {
                                1.0 / (1.0 + depth.abs_diff(reference_depth) as f64)
                            })
                        })
                        .sum();
                    if score > best_score {
                        best_score = score;
                        best = Some(cluster);
                    }
                }
            }
            let best = best.ok_or_else(|| {
                anyhow::anyhow!("No non-conflicting paralog context for genome {}", member)
            })?;
            clusters[best].push(node);
            members[best].insert(member);
        }
        for &(node, _) in &contexts {
            targets[node.index()] = usize::MAX;
        }
        for cluster in clusters {
            if cluster.len() > 1 {
                let merged = merge_node_in_creation_order(graph, &cluster, &mut next_order, true)?;
                scratch.invalidate_merge(graph, merged);
                for node in &cluster[1..] {
                    components.union(cluster[0].index() as u32, node.index() as u32);
                }
            }
        }
    }
    log::info!(
        "Paralog assignment: {walks} graph walks, {unreachable} unreachable targets skipped"
    );
    log::debug!(
        "Paralog distances: {parallel_walks} walks in parallel batches, {} finished from the target side",
        workers.iter().map(|worker| worker.joined).sum::<usize>()
    );
    Ok(())
}

/// Counters and sub-stage timings for one paralog collapse.
#[derive(Default, Debug, Clone)]
pub(crate) struct ParalogStats {
    pub families: usize,
    pub walks: usize,
    pub unreachable: usize,
    pub conflicts: usize,
    pub conflict_walks: usize,
    pub conflicts_without_free_reference: usize,
    pub conflict_genomes_max: usize,
    pub parallel_conflict_genomes: usize,
    pub conflict_walk_nodes: usize,
    pub fallbacks: usize,
    pub probe_joins: usize,
    pub probe_aborts: usize,
    pub probed_targets: usize,
    pub merges: usize,
    pub setup: Duration,
    pub prepare: Duration,
    pub grouping: Duration,
    pub bfs: Duration,
    pub assignment: Duration,
    pub conflict: Duration,
    pub fallback: Duration,
    pub merge: Duration,
}

fn log_paralog_stats(graph: &Graph<GeneNode, GeneEdge>, stats: &ParalogStats) {
    let fingerprint = std::env::var_os("RUSTAROO_PARALOG_FINGERPRINT").is_some_and(|v| v != "0");
    if fingerprint {
        log_graph_fingerprint(graph);
    }
    log::info!(
        "Paralog assignment: {} families, {} graph walks, {} unreachable targets skipped, {} same-genome conflicts ({} target-side walks, {} without a free reference), {} context fallbacks",
        stats.families,
        stats.walks,
        stats.unreachable,
        stats.conflicts,
        stats.conflict_walks,
        stats.conflicts_without_free_reference,
        stats.fallbacks,
    );
    log::info!(
        "Paralog distances: {} walks finished by straggler reverse probes ({} targets), {} probe rounds abandoned; conflict walks visited {} nodes; {} genomes with conflicts or unreachable copies resolved in parallel, at most {} in one family",
        stats.probe_joins,
        stats.probed_targets,
        stats.probe_aborts,
        stats.conflict_walk_nodes,
        stats.parallel_conflict_genomes,
        stats.conflict_genomes_max,
    );
    log::info!(
        "Paralog collapse timings: setup {:.3}s, prepare {:.3}s, grouping {:.3}s, multi-source walks {:.3}s, assignment {:.3}s (deferred genomes {:.3}s wall; thread time in context fallback {:.3}s), merges {:.3}s over {} clusters",
        stats.setup.as_secs_f64(),
        stats.prepare.as_secs_f64(),
        stats.grouping.as_secs_f64(),
        stats.bfs.as_secs_f64(),
        stats.assignment.as_secs_f64(),
        stats.conflict.as_secs_f64(),
        stats.fallback.as_secs_f64(),
        stats.merge.as_secs_f64(),
        stats.merges,
    );
}

pub(crate) fn collapse_paralogs_with(
    graph: &mut Graph<GeneNode, GeneEdge>,
    centroid_context: &HashMap<String, Vec<(NodeIndex, usize)>>,
    prepare: impl FnMut(&mut Graph<GeneNode, GeneEdge>, &[(NodeIndex, usize)]),
) -> Result<()> {
    let stats = collapse_paralogs_nearest(graph, centroid_context, prepare)?;
    log_paralog_stats(graph, &stats);
    Ok(())
}

pub(crate) fn collapse_paralogs_deferred(
    graph: &mut Graph<GeneNode, GeneEdge>,
    centroid_context: &HashMap<String, Vec<(NodeIndex, usize)>>,
) -> Result<()> {
    let stats = collapse_paralogs_impl::<fn(&mut Graph<GeneNode, GeneEdge>, &[(NodeIndex, usize)])>(
        graph,
        centroid_context,
        ParalogMode::Deferred,
    )?;
    log_paralog_stats(graph, &stats);
    Ok(())
}

/// Order-independent digest of nodes and edges, for parity checks.
fn log_graph_fingerprint(graph: &Graph<GeneNode, GeneEdge>) {
    use std::hash::{Hash, Hasher};
    let mut nodes: Vec<_> = graph
        .node_indices()
        .map(|node| {
            let n = &graph[node];
            let mut ids: Vec<_> = n.seq_ids.iter().collect();
            ids.sort_unstable();
            let mut hasher = std::collections::hash_map::DefaultHasher::new();
            (node.index(), n.creation_order, &ids, &n.members, &n.centroid, n.size).hash(&mut hasher);
            (&n.dna, &n.protein, &n.annotation, &n.description, n.paralog).hash(&mut hasher);
            hasher.finish()
        })
        .collect();
    nodes.sort_unstable();
    let mut edges: Vec<_> = graph
        .edge_references()
        .map(|e| {
            let (a, b) = (e.source().index(), e.target().index());
            let w = e.weight();
            let mut hasher = std::collections::hash_map::DefaultHasher::new();
            (a.min(b), a.max(b), w.size, &w.members, w.insertion_order).hash(&mut hasher);
            hasher.finish()
        })
        .collect();
    edges.sort_unstable();
    let mut hasher = std::collections::hash_map::DefaultHasher::new();
    (&nodes, &edges).hash(&mut hasher);
    log::info!(
        "Paralog collapse graph fingerprint: {:016x} ({} nodes, {} edges)",
        hasher.finish(),
        graph.node_count(),
        graph.edge_count()
    );
}

enum ParalogMode<'a, F> {
    Eager(&'a mut F),
    Deferred,
}

/// Degree-<=2 structural twin quotient graph for exact paralog BFS & context scoring.
///
/// Uncollapsed paralog copies with 1 or 2 distinct non-self neighbors that are all
/// permanent anchors share a single quotient node keyed by `(centroid_id, a0, a1)`.
/// Shortest-path distances, minimum-cluster ties, and 5-hop weighted context depths
/// are preserved 100% identically while shrinking 50k-genome paralog graphs ~25-35x.
struct TwinGraph {
    q_of: Vec<u32>,
    is_perm_anchor: Vec<bool>,
    node_centroid: Vec<u32>,
    num_centroids: usize,
    adj: Vec<Vec<u32>>,
    centroid: Vec<u32>,
    multiplicity: Vec<u32>,
    is_twin: Vec<bool>,
    alive: Vec<bool>,
}

impl TwinGraph {
    fn bound(&self) -> usize {
        self.adj.len()
    }

    fn alloc_node(&mut self, centroid: u32, is_twin: bool) -> u32 {
        let q = self.adj.len() as u32;
        self.adj.push(Vec::new());
        self.centroid.push(centroid);
        self.multiplicity.push(1);
        self.is_twin.push(is_twin);
        self.alive.push(true);
        q
    }

    fn build(
        graph: &Graph<GeneNode, GeneEdge>,
        ordered_contexts: &[(&String, &Vec<(NodeIndex, usize)>)],
    ) -> Self {
        let bound = graph.node_bound();
        let mut unique_centroids: Vec<&str> = graph
            .node_weights()
            .filter_map(|n| n.centroid.first().map(String::as_str))
            .collect();
        unique_centroids.sort_unstable();
        unique_centroids.dedup();
        let centroid_map: fxhash::HashMap<&str, u32> = unique_centroids
            .iter()
            .enumerate()
            .map(|(i, &s)| (s, i as u32))
            .collect();
        let num_centroids = unique_centroids.len();

        let mut node_centroid = vec![u32::MAX; bound];
        for node in graph.node_indices() {
            if let Some(c) = graph[node].centroid.first() {
                if let Some(&id) = centroid_map.get(c.as_str()) {
                    node_centroid[node.index()] = id;
                }
            }
        }

        let mut is_perm_anchor = vec![true; bound];
        for &(_, contexts) in ordered_contexts {
            for &(node, _) in contexts {
                if node.index() < bound {
                    is_perm_anchor[node.index()] = false;
                }
            }
        }

        let mut tg = Self {
            q_of: vec![u32::MAX; bound],
            is_perm_anchor,
            node_centroid,
            num_centroids,
            adj: Vec::new(),
            centroid: Vec::new(),
            multiplicity: Vec::new(),
            is_twin: Vec::new(),
            alive: Vec::new(),
        };

        // Pass 1: solo quotient nodes for permanent anchors.
        for node in graph.node_indices() {
            if tg.is_perm_anchor[node.index()] {
                let q = tg.alloc_node(tg.node_centroid[node.index()], false);
                tg.q_of[node.index()] = q;
            }
        }

        // Pass 2: group degree-<=2 uncollapsed paralogs whose neighbors are all permanent anchors.
        let mut twin_map: fxhash::HashMap<(u32, u32, u32), u32> = Default::default();
        for node in graph.node_indices() {
            if tg.is_perm_anchor[node.index()] {
                continue;
            }
            let mut d0 = NodeIndex::end();
            let mut d1 = NodeIndex::end();
            let mut deg = 0u8;
            let mut all_anchors = true;
            for nb in graph.neighbors(node) {
                if nb == node || nb == d0 || nb == d1 {
                    continue;
                }
                if !tg.is_perm_anchor[nb.index()] {
                    all_anchors = false;
                    break;
                }
                if deg == 0 {
                    d0 = nb;
                    deg = 1;
                } else if deg == 1 {
                    d1 = nb;
                    deg = 2;
                } else {
                    deg = 3;
                    break;
                }
            }
            if all_anchors && (deg == 1 || deg == 2) {
                let (a0, a1) = if deg == 1 {
                    (tg.q_of[d0.index()], u32::MAX)
                } else {
                    let x = tg.q_of[d0.index()];
                    let y = tg.q_of[d1.index()];
                    if x < y { (x, y) } else { (y, x) }
                };
                let cid = tg.node_centroid[node.index()];
                match twin_map.entry((cid, a0, a1)) {
                    std::collections::hash_map::Entry::Occupied(slot) => {
                        let q = *slot.get();
                        tg.multiplicity[q as usize] += 1;
                        tg.q_of[node.index()] = q;
                    }
                    std::collections::hash_map::Entry::Vacant(slot) => {
                        let q = tg.alloc_node(cid, true);
                        slot.insert(q);
                        tg.q_of[node.index()] = q;
                    }
                }
            } else {
                let q = tg.alloc_node(tg.node_centroid[node.index()], false);
                tg.q_of[node.index()] = q;
            }
        }

        // Pass 3: populate unsorted, deduplicated adjacency lists.
        for (&(_, a0, a1), &q) in &twin_map {
            tg.adj[q as usize].push(a0);
            tg.adj[a0 as usize].push(q);
            if a1 != u32::MAX {
                tg.adj[q as usize].push(a1);
                tg.adj[a1 as usize].push(q);
            }
        }
        let mut tmp = Vec::<u32>::new();
        for node in graph.node_indices() {
            let q = tg.q_of[node.index()];
            if tg.is_twin[q as usize] {
                continue;
            }
            tmp.clear();
            for nb in graph.neighbors(node) {
                let qv = tg.q_of[nb.index()];
                if qv != q && qv != u32::MAX && !tg.is_twin[qv as usize] {
                    tmp.push(qv);
                }
            }
            if tmp.len() > 1 {
                tmp.sort_unstable();
                tmp.dedup();
            }
            tg.adj[q as usize].extend_from_slice(&tmp);
        }

        tg
    }

    fn update_after_family(
        &mut self,
        graph: &Graph<GeneNode, GeneEdge>,
        contexts: &[(NodeIndex, usize)],
        surviving: &[NodeIndex],
        family_centroid: u32,
    ) {
        let mut dirty_neighbors = Vec::<u32>::new();
        for &(node, _) in contexts {
            let idx = node.index();
            if idx < self.q_of.len() {
                let q = self.q_of[idx];
                self.q_of[idx] = u32::MAX;
                if q != u32::MAX && self.alive[q as usize] {
                    self.alive[q as usize] = false;
                    let old_adj = std::mem::take(&mut self.adj[q as usize]);
                    for nb_q in old_adj {
                        if self.alive[nb_q as usize] {
                            dirty_neighbors.push(nb_q);
                        }
                    }
                }
            }
        }
        dirty_neighbors.sort_unstable();
        dirty_neighbors.dedup();
        for nb_q in dirty_neighbors {
            if self.alive[nb_q as usize] {
                let alive = &self.alive;
                self.adj[nb_q as usize].retain(|&x| alive[x as usize]);
            }
        }

        let first_new_q = self.adj.len() as u32;
        for &s in surviving {
            let idx = s.index();
            if idx >= self.q_of.len() {
                let new_len = idx + 1;
                self.q_of.resize(new_len, u32::MAX);
                self.is_perm_anchor.resize(new_len, false);
                self.node_centroid.resize(new_len, u32::MAX);
            }
            self.is_perm_anchor[idx] = true;
            self.node_centroid[idx] = family_centroid;
            let qs = self.alloc_node(family_centroid, false);
            self.q_of[idx] = qs;
        }
        let mut tmp = Vec::<u32>::new();
        for &s in surviving {
            let qs = self.q_of[s.index()];
            tmp.clear();
            for nb in graph.neighbors(s) {
                if nb.index() < self.q_of.len() {
                    let qv = self.q_of[nb.index()];
                    if qv != u32::MAX && qv != qs {
                        tmp.push(qv);
                    }
                }
            }
            if tmp.len() > 1 {
                tmp.sort_unstable();
                tmp.dedup();
            }
            self.adj[qs as usize].extend_from_slice(&tmp);
            for &qv in &tmp {
                if qv < first_new_q {
                    self.adj[qv as usize].push(qs);
                }
            }
        }
    }
}

#[derive(Default)]
struct TwinScratch {
    visited_gen: Vec<u32>,
    aux_gen: Vec<u32>,
    owner: Vec<u32>,
    generation: u32,
    reached: Vec<u32>,
    frontier: Vec<u32>,
    centroid_gen: Vec<(u32, u8)>,
    centroid_epoch: u32,
    touched: Vec<u32>,
    scores: Vec<f64>,
    // Per-family target bucket table reused across families by the multi-source walker.
    q_bucket: Vec<u32>,
    touched_q: Vec<u32>,
    buckets: Vec<Vec<usize>>,
}

impl TwinScratch {
    fn start_walk(&mut self, bound: usize) {
        if self.visited_gen.len() < bound {
            self.visited_gen.resize(bound, 0);
        }
        self.generation = self.generation.wrapping_add(1);
        if self.generation == 0 {
            self.visited_gen.fill(0);
            self.generation = 1;
        }
    }

    fn start_centroids(&mut self, num_centroids: usize) {
        self.touched.clear();
        if self.centroid_gen.len() < num_centroids {
            self.centroid_gen.resize(num_centroids, (0, 0));
        }
        self.centroid_epoch = self.centroid_epoch.wrapping_add(1);
        if self.centroid_epoch == 0 {
            self.centroid_gen.fill((0, 0));
            self.centroid_epoch = 1;
        }
    }
}

const INV_DIFF: [f64; 5] = [1.0, 1.0 / 2.0, 1.0 / 3.0, 1.0 / 4.0, 1.0 / 5.0];

struct RefContextIndex {
    spans: fxhash::HashMap<u32, (u32, u32)>,
    postings: Vec<(u32, u8)>,
}

impl RefContextIndex {
    fn build(twin_graph: &TwinGraph, references: &[NodeIndex]) -> Self {
        let per_ref: Vec<Vec<(u32, u8)>> = if references.len() >= 4 {
            references
                .par_iter()
                .map_init(TwinScratch::default, |scratch, &node| {
                    weighted_context_twin(twin_graph, node, scratch);
                    scratch
                        .touched
                        .iter()
                        .map(|&cid| (cid, scratch.centroid_gen[cid as usize].1))
                        .collect()
                })
                .collect()
        } else {
            let mut scratch = TwinScratch::default();
            references
                .iter()
                .map(|&node| {
                    weighted_context_twin(twin_graph, node, &mut scratch);
                    scratch
                        .touched
                        .iter()
                        .map(|&cid| (cid, scratch.centroid_gen[cid as usize].1))
                        .collect()
                })
                .collect()
        };

        let mut counts: fxhash::HashMap<u32, u32> = Default::default();
        let mut total = 0usize;
        for ctx in &per_ref {
            total += ctx.len();
            for &(cid, _) in ctx {
                *counts.entry(cid).or_insert(0) += 1;
            }
        }
        let mut spans: fxhash::HashMap<u32, (u32, u32)> =
            fxhash::HashMap::with_capacity_and_hasher(counts.len(), Default::default());
        let mut cursor = 0u32;
        for (cid, count) in counts {
            spans.insert(cid, (cursor, 0));
            cursor += count;
        }
        let mut postings = vec![(0u32, 0u8); total];
        for (cluster, ctx) in per_ref.iter().enumerate() {
            let c_u32 = cluster as u32;
            for &(cid, depth) in ctx {
                let (start, len) = spans.get_mut(&cid).expect("Span initialized");
                postings[(*start + *len) as usize] = (c_u32, depth);
                *len += 1;
            }
        }
        Self { spans, postings }
    }

    #[inline]
    fn postings(&self, cid: u32) -> &[(u32, u8)] {
        match self.spans.get(&cid) {
            Some(&(start, len)) => &self.postings[start as usize..(start + len) as usize],
            None => &[],
        }
    }
}

#[derive(Hash, PartialEq, Eq, Clone, Copy)]
enum FallbackSig {
    Twin(u32),
    Solo([u32; 4]),
}

fn fallback_signature(twin_graph: &TwinGraph, q: u32) -> Option<FallbackSig> {
    if twin_graph.is_twin[q as usize] {
        return Some(FallbackSig::Twin(q));
    }
    let adj = &twin_graph.adj[q as usize];
    if adj.len() <= 4 {
        let mut arr = [u32::MAX; 4];
        arr[..adj.len()].copy_from_slice(adj);
        arr[..adj.len()].sort_unstable();
        return Some(FallbackSig::Solo(arr));
    }
    None
}

fn pick_best_free_score(scores: &[f64], taken: &[u32]) -> Option<usize> {
    let mut best = None;
    let mut best_score = f64::NEG_INFINITY;
    for (cluster, &score) in scores.iter().enumerate() {
        if taken.contains(&(cluster as u32)) {
            continue;
        }
        if score > best_score {
            best_score = score;
            best = Some(cluster);
        }
    }
    best
}

fn restore_deferred_payload(node: &mut GeneNode, payload: &ParalogPayload) {
    node.dna.clone_from(&payload.dna);
    node.protein.clone_from(&payload.protein);
    node.annotation.clone_from(&payload.annotation);
    node.description.clone_from(&payload.description);
}

/// Paralog assignment with one multi-source walk per family.
///
/// Each copy takes the reference cluster minimising (distance, cluster)
/// among clusters its genome does not occupy yet, exactly as the legacy
/// per-reference walks do. The multi-source walk yields the global minimum
/// for every target; only when that cluster is already taken by the copy's
/// own genome is a target-side walk needed, and it stops at the first layer
/// holding a free reference. Distances never change within a family because
/// merges happen only after every copy is assigned.
pub(crate) fn collapse_paralogs_nearest(
    graph: &mut Graph<GeneNode, GeneEdge>,
    centroid_context: &HashMap<String, Vec<(NodeIndex, usize)>>,
    mut prepare: impl FnMut(&mut Graph<GeneNode, GeneEdge>, &[(NodeIndex, usize)]),
) -> Result<ParalogStats> {
    collapse_paralogs_impl(graph, centroid_context, ParalogMode::Eager(&mut prepare))
}

fn collapse_paralogs_impl<F>(
    graph: &mut Graph<GeneNode, GeneEdge>,
    centroid_context: &HashMap<String, Vec<(NodeIndex, usize)>>,
    mut mode: ParalogMode<'_, F>,
) -> Result<ParalogStats>
where
    F: FnMut(&mut Graph<GeneNode, GeneEdge>, &[(NodeIndex, usize)]),
{
    let started = Instant::now();
    let mut stats = ParalogStats::default();
    let mut next_order = next_creation_order(graph);
    let mut ordered_contexts: Vec<_> = centroid_context.iter().collect();
    ordered_contexts.sort_by_cached_key(|(_, contexts)| {
        contexts
            .iter()
            .map(|&(node, _)| logical_node_key(graph, node))
            .min()
    });
    let mut twin_graph = TwinGraph::build(graph, &ordered_contexts);
    let mut walker = TwinScratch::default();
    let mut pool: Vec<TwinScratch> = Vec::new();
    let mut targets = vec![usize::MAX; graph.node_bound()];
    // Contexts refer to original copies only. Contraction preserves every
    // external edge, so connectivity can only grow, even when slots are reused.
    let mut components = UnionFind::<u32>::new(graph.node_bound());
    for edge in graph.edge_references() {
        components.union(edge.source().index() as u32, edge.target().index() as u32);
    }
    stats.setup += started.elapsed();

    for (_, orig_contexts) in ordered_contexts {
        if orig_contexts.is_empty() {
            continue;
        }
        let clock = Instant::now();
        let deferred_payload: Option<(NodeIndex, ParalogPayload)> = match &mut mode {
            ParalogMode::Eager(prepare) => {
                prepare(graph, orig_contexts);
                None
            }
            ParalogMode::Deferred => {
                let source = orig_contexts[0].0;
                let n = &graph[source];
                Some((
                    source,
                    ParalogPayload {
                        dna: n.dna.clone(),
                        protein: n.protein.clone(),
                        annotation: n.annotation.clone(),
                        description: n.description.clone(),
                    },
                ))
            }
        };
        stats.prepare += clock.elapsed();

        let clock = Instant::now();
        let mut contexts = orig_contexts.clone();
        contexts.sort_unstable_by_key(|&(node, member)| (logical_node_key(graph, node), member));
        let mut member_paralogs = BTreeMap::<usize, Vec<NodeIndex>>::new();
        for &(node, member) in &contexts {
            member_paralogs.entry(member).or_default().push(node);
        }
        if member_paralogs.len() < 2 {
            if let Some((source, payload)) = &deferred_payload {
                for &(node, _) in orig_contexts {
                    if node != *source && graph[node].dna.is_empty() {
                        restore_deferred_payload(&mut graph[node], payload);
                    }
                }
            }
            stats.grouping += clock.elapsed();
            continue;
        }
        let Some((reference_member, references)) = paralog_reference(graph, &member_paralogs)
        else {
            if let Some((source, payload)) = &deferred_payload {
                for &(node, _) in orig_contexts {
                    if node != *source && graph[node].dna.is_empty() {
                        restore_deferred_payload(&mut graph[node], payload);
                    }
                }
            }
            stats.grouping += clock.elapsed();
            continue;
        };
        stats.families += 1;
        if graph.node_bound() > targets.len() {
            targets.resize(graph.node_bound(), usize::MAX);
        }
        let ref_roots: Vec<u32> = references
            .iter()
            .map(|node| components.find_mut(node.index() as u32))
            .collect();
        let reference_roots: fxhash::HashSet<u32> = ref_roots.iter().copied().collect();
        let mut reachable = Vec::new();
        let mut target_roots = Vec::new();
        // Context positions of each non-reference genome, in context order.
        let mut genome_positions = BTreeMap::<usize, Vec<usize>>::new();
        for (position, &(node, member)) in contexts.iter().enumerate() {
            if member != reference_member {
                genome_positions.entry(member).or_default().push(position);
                let slot = &mut targets[node.index()];
                if *slot == usize::MAX {
                    *slot = target_roots.len();
                    let root = components.find_mut(node.index() as u32);
                    target_roots.push(root);
                    if reference_roots.contains(&root) {
                        reachable.push(node);
                    }
                }
            }
        }
        stats.unreachable += target_roots.len() - reachable.len();
        stats.grouping += clock.elapsed();

        let clock = Instant::now();
        let mut nearest: Vec<Option<(usize, usize)>> = vec![None; target_roots.len()];
        stats.walks += usize::from(!reachable.is_empty());
        let walk = walk_targets_twin(
            &twin_graph,
            references,
            &targets,
            &reachable,
            &mut walker,
            |slot, cluster, distance| {
                debug_assert!(nearest[slot].is_none());
                nearest[slot] = Some((distance, cluster));
            },
        );
        stats.probe_joins += walk.joins;
        stats.probe_aborts += walk.aborts;
        stats.probed_targets += walk.probed;
        stats.bfs += clock.elapsed();

        // Genomes are independent: a copy may only avoid clusters taken by
        // earlier copies of its own genome. Resolve each genome in context
        // order until its first same-genome conflict or unreachable copy;
        // those genomes then finish in parallel and assignments are
        // committed in context order.
        let clock = Instant::now();
        let mut assigned = vec![usize::MAX; contexts.len()];
        let mut jobs = Vec::new();
        for (&member, positions) in &genome_positions {
            let mut taken = Vec::new();
            let mut conflict_at = None;
            for (k, &position) in positions.iter().enumerate() {
                let node = contexts[position].0;
                let best = match nearest[targets[node.index()]] {
                    Some((_, cluster)) if !taken.contains(&(cluster as u32)) => cluster,
                    _ => {
                        conflict_at = Some(k);
                        break;
                    }
                };
                assigned[position] = best;
                taken.push(best as u32);
            }
            if let Some(k) = conflict_at {
                jobs.push(ConflictJob {
                    member,
                    taken,
                    positions: &positions[k..],
                });
            }
        }
        if !jobs.is_empty() {
            let conflict_clock = Instant::now();
            stats.conflict_genomes_max = stats.conflict_genomes_max.max(jobs.len());
            let use_ref_index = jobs.len() >= 4;
            let ref_index = OnceLock::<RefContextIndex>::new();
            if use_ref_index {
                let has_non_isolated_unreachable = jobs.iter().any(|job| {
                    job.positions.iter().any(|&pos| {
                        let node = contexts[pos].0;
                        let slot = targets[node.index()];
                        nearest[slot].is_none()
                            && !twin_graph.adj[twin_graph.q_of[node.index()] as usize].is_empty()
                    })
                });
                if has_non_isolated_unreachable {
                    let _ = ref_index.set(RefContextIndex::build(&twin_graph, references));
                }
            }
            let reference_contexts: Vec<OnceLock<Box<[(u32, u8)]>>> = if use_ref_index {
                Vec::new()
            } else {
                references.iter().map(|_| OnceLock::new()).collect()
            };
            let score_cache = RwLock::new(fxhash::HashMap::<FallbackSig, Box<[f64]>>::default());
            let shared = ConflictContext {
                twin_graph: &twin_graph,
                contexts: &contexts,
                nearest: &nearest,
                targets: &targets,
                target_roots: &target_roots,
                ref_roots: &ref_roots,
                references,
                use_ref_index,
                ref_index: &ref_index,
                reference_contexts: &reference_contexts,
                score_cache: &score_cache,
            };
            let width = conflict_width_for_bound(twin_graph.bound(), jobs.len());
            if pool.len() < width {
                pool.resize_with(width, TwinScratch::default);
            }
            let outcomes: Vec<Result<ConflictOutcome>> = if width <= 1 {
                jobs.iter()
                    .map(|job| resolve_conflicts(&shared, job, &mut pool[0]))
                    .collect()
            } else {
                stats.parallel_conflict_genomes += jobs.len();
                let next = std::sync::atomic::AtomicUsize::new(0);
                let finished: Vec<Vec<(usize, Result<ConflictOutcome>)>> = pool[..width]
                    .par_iter_mut()
                    .map(|worker| {
                        let mut done = Vec::new();
                        loop {
                            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let Some(job) = jobs.get(i) else {
                                break;
                            };
                            done.push((i, resolve_conflicts(&shared, job, worker)));
                        }
                        done
                    })
                    .collect();
                let mut ordered: Vec<Option<Result<ConflictOutcome>>> =
                    (0..jobs.len()).map(|_| None).collect();
                for (i, outcome) in finished.into_iter().flatten() {
                    ordered[i] = Some(outcome);
                }
                ordered
                    .into_iter()
                    .map(|outcome| outcome.expect("Every conflict job ran"))
                    .collect()
            };
            for outcome in outcomes {
                let outcome = outcome?;
                for &(position, cluster) in &outcome.assigned {
                    assigned[position] = cluster;
                }
                stats.conflicts += outcome.conflicts;
                stats.conflict_walks += outcome.walks;
                stats.conflicts_without_free_reference += outcome.without_free_reference;
                stats.fallbacks += outcome.fallbacks;
                stats.conflict_walk_nodes += outcome.visited;
                stats.fallback += outcome.fallback_time;
            }
            stats.conflict += conflict_clock.elapsed();
        }
        let mut clusters: Vec<Vec<NodeIndex>> = references.iter().map(|&node| vec![node]).collect();
        for (position, &(node, member)) in contexts.iter().enumerate() {
            if member != reference_member {
                clusters[assigned[position]].push(node);
            }
        }
        for &(node, _) in &contexts {
            targets[node.index()] = usize::MAX;
        }
        stats.assignment += clock.elapsed();

        let clock = Instant::now();
        let family_centroid = twin_graph.node_centroid[contexts[0].0.index()];
        let mut surviving = Vec::with_capacity(clusters.len());
        let mut any_merged = false;
        for cluster in clusters {
            if cluster.len() > 1 {
                any_merged = true;
                stats.merges += 1;
                let merged = if let Some((_, payload)) = &deferred_payload {
                    merge_paralog_cluster_in_creation_order(
                        graph,
                        &cluster,
                        payload,
                        &mut next_order,
                    )?
                } else {
                    merge_node_in_creation_order(graph, &cluster, &mut next_order, true)?
                };
                surviving.push(merged);
                for node in &cluster[1..] {
                    components.union(cluster[0].index() as u32, node.index() as u32);
                }
            } else {
                let single = cluster[0];
                if let Some((source, payload)) = &deferred_payload {
                    if single != *source && graph[single].dna.is_empty() {
                        restore_deferred_payload(&mut graph[single], payload);
                    }
                }
                surviving.push(single);
            }
        }
        if any_merged {
            twin_graph.update_after_family(graph, &contexts, &surviving, family_centroid);
        }
        stats.merge += clock.elapsed();
    }
    Ok(stats)
}

fn no_paralog_context(member: usize) -> anyhow::Error {
    anyhow::anyhow!("No non-conflicting paralog context for genome {}", member)
}

/// Context-similarity choice among free clusters for an unreachable copy.
fn fallback_cluster_twin(
    shared: &ConflictContext<'_>,
    node: NodeIndex,
    taken: &[u32],
    scratch: &mut TwinScratch,
) -> Option<usize> {
    let q = shared.twin_graph.q_of[node.index()];
    // Degree-0 fast path: empty context scores 0.0 against every cluster,
    // so strict `>` always selects the first free cluster.
    if shared.twin_graph.adj[q as usize].is_empty() {
        return (0..shared.references.len()).find(|&c| !taken.contains(&(c as u32)));
    }

    if shared.use_ref_index {
        let sig = fallback_signature(shared.twin_graph, q);
        if let Some(sig) = sig {
            if let Some(cached) = shared.score_cache.read().unwrap().get(&sig) {
                return pick_best_free_score(cached, taken);
            }
        }
        let ref_index = shared
            .ref_index
            .get_or_init(|| RefContextIndex::build(shared.twin_graph, shared.references));
        weighted_context_twin(shared.twin_graph, node, scratch);
        scratch.scores.clear();
        scratch.scores.resize(shared.references.len(), 0.0);
        // `scratch.touched` is sorted by ascending centroid_id (= lexicographical `&str`),
        // accumulating each cluster's f64 sum in the exact same order as BTreeMap::iter().
        for &cid in &scratch.touched {
            let depth = scratch.centroid_gen[cid as usize].1;
            for &(cluster, ref_depth) in ref_index.postings(cid) {
                scratch.scores[cluster as usize] += INV_DIFF[depth.abs_diff(ref_depth) as usize];
            }
        }
        let best = pick_best_free_score(&scratch.scores, taken);
        if let Some(sig) = sig {
            let mut map = shared.score_cache.write().unwrap();
            map.entry(sig)
                .or_insert_with(|| scratch.scores.as_slice().into());
        }
        return best;
    }

    // Small-job lazy path: compute only free reference contexts on demand.
    weighted_context_twin(shared.twin_graph, node, scratch);
    let context: Vec<(u32, u8)> = scratch
        .touched
        .iter()
        .map(|&cid| (cid, scratch.centroid_gen[cid as usize].1))
        .collect();
    let mut best = None;
    let mut best_score = f64::NEG_INFINITY;
    for (cluster, cached) in shared.reference_contexts.iter().enumerate() {
        if taken.contains(&(cluster as u32)) {
            continue;
        }
        let reference = cached.get_or_init(|| {
            weighted_context_twin(shared.twin_graph, shared.references[cluster], scratch);
            scratch
                .touched
                .iter()
                .map(|&cid| (cid, scratch.centroid_gen[cid as usize].1))
                .collect::<Vec<_>>()
                .into_boxed_slice()
        });
        // Two-pointer merge over ascending centroid IDs matches BTreeMap::iter() sum order.
        let mut score = 0.0f64;
        let (mut a, mut b) = (&context[..], &reference[..]);
        while let (Some(&(ca, da)), Some(&(cb, db))) = (a.first(), b.first()) {
            match ca.cmp(&cb) {
                std::cmp::Ordering::Less => a = &a[1..],
                std::cmp::Ordering::Greater => b = &b[1..],
                std::cmp::Ordering::Equal => {
                    score += INV_DIFF[da.abs_diff(db) as usize];
                    a = &a[1..];
                    b = &b[1..];
                }
            }
        }
        if score > best_score {
            best_score = score;
            best = Some(cluster);
        }
    }
    best
}

struct ConflictJob<'a> {
    member: usize,
    taken: Vec<u32>,
    positions: &'a [usize],
}

struct ConflictContext<'a> {
    twin_graph: &'a TwinGraph,
    contexts: &'a [(NodeIndex, usize)],
    nearest: &'a [Option<(usize, usize)>],
    targets: &'a [usize],
    target_roots: &'a [u32],
    ref_roots: &'a [u32],
    references: &'a [NodeIndex],
    use_ref_index: bool,
    ref_index: &'a OnceLock<RefContextIndex>,
    reference_contexts: &'a [OnceLock<Box<[(u32, u8)]>>],
    score_cache: &'a RwLock<fxhash::HashMap<FallbackSig, Box<[f64]>>>,
}

#[derive(Default)]
struct ConflictOutcome {
    assigned: Vec<(usize, usize)>,
    conflicts: usize,
    walks: usize,
    without_free_reference: usize,
    fallbacks: usize,
    fallback_time: Duration,
    visited: usize,
}

fn conflict_width_for_bound(node_bound: usize, jobs: usize) -> usize {
    conflict_workers(
        node_bound,
        jobs,
        rayon::current_num_threads(),
        scratch_budget_bytes(),
    )
}

/// Bytes of per-node scratch one conflict worker owns: two walk generations,
/// one auxiliary generation, and an owner, plus the neighbour slot the walk records.
fn worker_mark_bytes(node_bound: usize) -> usize {
    node_bound * (3 * size_of::<u32>() + 2 * size_of::<NodeIndex>())
}

/// How many conflict genomes to resolve at once.
///
/// Families run one at a time, so this is the only parallel width in paralog
/// assignment. A fixed 1 GiB ceiling fitted 7 workers at 10k nodes and 3 at
/// 20k, leaving the rest of the threads idle. The budget is a quarter of the
/// memory the process is allowed to use. Below about 850,000 nodes, 64 mark
/// arrays already fit in 1 GiB, so small runs keep every thread they can fill.
/// One worker is kept when a single array is larger than the quarter.
fn conflict_workers(node_bound: usize, jobs: usize, threads: usize, budget: usize) -> usize {
    let bytes = worker_mark_bytes(node_bound);
    if jobs < 2 || threads == 0 || bytes == 0 {
        return 1;
    }
    threads.min(jobs).min((budget / bytes).max(1))
}

/// Quarter of the job's memory limit. The resident graph stays inside the
/// other three quarters. A cgroup limit is the Slurm allocation; without one,
/// MemAvailable is what this machine can still give the process. When neither
/// is readable the historical 1 GiB ceiling remains.
fn scratch_budget_bytes() -> usize {
    match job_memory_limit() {
        Some(total) => (total / 4).max(1) as usize,
        None => 1024 * 1024 * 1024,
    }
}

pub(crate) fn job_memory_limit() -> Option<u64> {
    cgroup_memory_limit().or_else(mem_available)
}

fn cgroup_memory_limit() -> Option<u64> {
    let raw = std::fs::read_to_string(cgroup_memory_file()?).ok()?;
    parse_memory_limit(&raw)
}

fn cgroup_memory_file() -> Option<std::path::PathBuf> {
    let self_cgroup = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    for line in self_cgroup.lines() {
        let mut parts = line.splitn(3, ':');
        let (Some(id), Some(controllers), Some(path)) = (parts.next(), parts.next(), parts.next())
        else {
            continue;
        };
        // cgroup v2: "0::/job/path". v1 memory lines name the controller.
        let v2 = id == "0" && controllers.is_empty();
        let v1 = controllers.split(',').any(|controller| controller == "memory");
        if !v2 && !v1 {
            continue;
        }
        let root = if v2 {
            std::path::Path::new("/sys/fs/cgroup")
        } else {
            std::path::Path::new("/sys/fs/cgroup/memory")
        };
        let name = if v2 {
            "memory.max"
        } else {
            "memory.limit_in_bytes"
        };
        let file = root.join(path.trim_start_matches('/')).join(name);
        if file.is_file() {
            return Some(file);
        }
    }
    let root = std::path::PathBuf::from("/sys/fs/cgroup/memory.max");
    root.is_file().then_some(root)
}

/// "max", a blank file, or the cgroup-v1 unset sentinel (near 2^63) mean
/// the controller is not limiting this process.
fn parse_memory_limit(raw: &str) -> Option<u64> {
    let text = raw.trim();
    if text.is_empty() || text == "max" {
        return None;
    }
    let bytes: u64 = text.parse().ok()?;
    if bytes == 0 || bytes > (1 << 60) {
        return None;
    }
    Some(bytes)
}

fn mem_available() -> Option<u64> {
    let info = std::fs::read_to_string("/proc/meminfo").ok()?;
    for line in info.lines() {
        let Some(rest) = line.strip_prefix("MemAvailable:") else {
            continue;
        };
        let kb: u64 = rest.split_whitespace().next()?.parse().ok()?;
        return Some(kb.saturating_mul(1024));
    }
    None
}

/// Finish one genome's copies from its first same-genome conflict.
fn resolve_conflicts(
    shared: &ConflictContext<'_>,
    job: &ConflictJob<'_>,
    scratch: &mut TwinScratch,
) -> Result<ConflictOutcome> {
    let mut outcome = ConflictOutcome::default();
    let mut taken = job.taken.clone();
    for &position in job.positions {
        let node = shared.contexts[position].0;
        let slot = shared.targets[node.index()];
        let mut best = match shared.nearest[slot] {
            None => None,
            Some((_, cluster)) if !taken.contains(&(cluster as u32)) => Some(cluster),
            Some(_) => {
                outcome.conflicts += 1;
                let root = shared.target_roots[slot];
                let free = shared
                    .ref_roots
                    .iter()
                    .enumerate()
                    .any(|(cluster, &r)| r == root && !taken.contains(&(cluster as u32)));
                if free {
                    outcome.walks += 1;
                    let (best, visited) = nearest_free_reference_twin(
                        shared.twin_graph,
                        node,
                        shared.references,
                        &taken,
                        scratch,
                    );
                    outcome.visited += visited;
                    best
                } else {
                    outcome.without_free_reference += 1;
                    None
                }
            }
        };
        if best.is_none() {
            let clock = Instant::now();
            outcome.fallbacks += 1;
            best = fallback_cluster_twin(shared, node, &taken, scratch);
            outcome.fallback_time += clock.elapsed();
        }
        let best = best.ok_or_else(|| no_paralog_context(job.member))?;
        outcome.assigned.push((position, best));
        taken.push(best as u32);
    }
    Ok(outcome)
}

fn nearest_free_reference_twin(
    twin_graph: &TwinGraph,
    target: NodeIndex,
    references: &[NodeIndex],
    taken: &[u32],
    scratch: &mut TwinScratch,
) -> (Option<usize>, usize) {
    let qt = twin_graph.q_of[target.index()];
    // If `target` shares a B-twin class with a free reference, distance is guaranteed
    // to be 2 (0 impossible since target != ref; 1 impossible since all neighbors are
    // permanent anchors). Pick the smallest free cluster sharing an anchor neighbor.
    if twin_graph.is_twin[qt as usize] {
        let has_free_same_twin = references
            .iter()
            .enumerate()
            .any(|(c, &r)| !taken.contains(&(c as u32)) && twin_graph.q_of[r.index()] == qt);
        if has_free_same_twin {
            let t_nbs = &twin_graph.adj[qt as usize];
            for (c, &r) in references.iter().enumerate() {
                if taken.contains(&(c as u32)) {
                    continue;
                }
                let qr = twin_graph.q_of[r.index()];
                if qr == qt
                    || twin_graph.adj[qr as usize]
                        .iter()
                        .any(|nb| t_nbs.contains(nb))
                {
                    return (Some(c), 1);
                }
            }
        }
    }

    let bound = twin_graph.bound();
    scratch.start_walk(bound);
    let mark = scratch.generation;
    if scratch.aux_gen.len() < bound {
        scratch.aux_gen.resize(bound, 0);
    }
    if scratch.owner.len() < bound {
        scratch.owner.resize(bound, 0);
    }
    if mark == 1 {
        scratch.aux_gen.fill(0);
    }
    scratch.frontier.clear();
    for (cluster, &node) in references.iter().enumerate() {
        if taken.contains(&(cluster as u32)) {
            continue;
        }
        let q = twin_graph.q_of[node.index()];
        if scratch.aux_gen[q as usize] == mark {
            continue;
        }
        scratch.aux_gen[q as usize] = mark;
        scratch.owner[q as usize] = cluster as u32;
        scratch.frontier.push(q);
    }
    if scratch.aux_gen[qt as usize] == mark {
        return (Some(scratch.owner[qt as usize] as usize), 1);
    }
    scratch.reached.clear();
    scratch.reached.push(qt);
    scratch.visited_gen[qt as usize] = mark;
    let (mut back_start, mut front_start) = (0, 0);
    loop {
        let back_width = scratch.reached.len() - back_start;
        let front_width = scratch.frontier.len() - front_start;
        if back_width == 0 || front_width == 0 {
            return (None, scratch.reached.len() + scratch.frontier.len());
        }
        let mut best: Option<u32> = None;
        if back_width <= front_width {
            let end = scratch.reached.len();
            for i in back_start..end {
                let q = scratch.reached[i];
                for &child in &twin_graph.adj[q as usize] {
                    let seen = &mut scratch.visited_gen[child as usize];
                    if *seen == mark {
                        continue;
                    }
                    *seen = mark;
                    if scratch.aux_gen[child as usize] == mark {
                        let owner = scratch.owner[child as usize];
                        best = Some(best.map_or(owner, |b| b.min(owner)));
                    } else {
                        scratch.reached.push(child);
                    }
                }
            }
            back_start = end;
        } else {
            let end = scratch.frontier.len();
            for i in front_start..end {
                let q = scratch.frontier[i];
                let cluster = scratch.owner[q as usize];
                for &child in &twin_graph.adj[q as usize] {
                    let seen = &mut scratch.aux_gen[child as usize];
                    if *seen == mark {
                        continue;
                    }
                    *seen = mark;
                    scratch.owner[child as usize] = cluster;
                    if scratch.visited_gen[child as usize] == mark {
                        best = Some(best.map_or(cluster, |b| b.min(cluster)));
                    } else {
                        scratch.frontier.push(child);
                    }
                }
            }
            front_start = end;
        }
        if let Some(cluster) = best {
            return (
                Some(cluster as usize),
                scratch.reached.len() + scratch.frontier.len(),
            );
        }
    }
}

fn walk_targets_twin(
    twin_graph: &TwinGraph,
    sources: &[NodeIndex],
    targets: &[usize],
    reachable: &[NodeIndex],
    scratch: &mut TwinScratch,
    mut found: impl FnMut(usize, usize, usize),
) -> TargetWalk {
    let mut stats = TargetWalk::default();
    let mut remaining = reachable.len();
    if remaining == 0 {
        return stats;
    }
    let bound = twin_graph.bound();
    scratch.start_walk(bound);
    if scratch.owner.len() < bound {
        scratch.owner.resize(bound, 0);
    }
    if scratch.q_bucket.len() < bound {
        scratch.q_bucket.resize(bound, u32::MAX);
    }
    for q in scratch.touched_q.drain(..) {
        scratch.q_bucket[q as usize] = u32::MAX;
    }
    scratch.buckets.clear();
    for &target in reachable {
        let slot = targets[target.index()];
        let q = twin_graph.q_of[target.index()];
        let b = &mut scratch.q_bucket[q as usize];
        if *b == u32::MAX {
            *b = scratch.buckets.len() as u32;
            scratch.touched_q.push(q);
            scratch.buckets.push(vec![slot]);
        } else {
            scratch.buckets[*b as usize].push(slot);
        }
    }

    let forward = scratch.generation;
    scratch.reached.clear();
    let mut same_twin_q = Vec::<u32>::new();
    for (cluster, &node) in sources.iter().enumerate() {
        let q = twin_graph.q_of[node.index()];
        if scratch.visited_gen[q as usize] == forward {
            continue;
        }
        scratch.visited_gen[q as usize] = forward;
        scratch.owner[q as usize] = cluster as u32;
        scratch.reached.push(q);
        if scratch.q_bucket[q as usize] != u32::MAX {
            // B-twin holding both a reference and non-reference targets:
            // report at distance 2 right after Layer 0 expands into Layer 1.
            same_twin_q.push(q);
        }
    }

    let mut stragglers: Option<Vec<u32>> = None;
    let mut tentative = Vec::new();
    let mut start = 0usize;
    let mut depth = 0usize;
    while remaining > 0 && start < scratch.reached.len() {
        let end = scratch.reached.len();
        let width = end - start;
        if depth >= 1 && remaining <= STRAGGLER_LIMIT && width >= remaining.max(8) * 4 {
            let pending = stragglers.get_or_insert_with(Vec::new);
            if pending.is_empty() {
                pending.extend(scratch.touched_q.iter().copied());
            }
            pending.retain(|&q| scratch.visited_gen[q as usize] != forward);
            let mut budget = 4 * width;
            tentative.clear();
            let mut complete = true;
            for &q_target in pending.iter() {
                let hit = probe_to_ball_twin(twin_graph, q_target, forward, scratch, &mut budget);
                scratch.reached.truncate(end);
                match hit {
                    Some((extra, cluster)) => {
                        tentative.push((q_target, cluster, depth + extra));
                    }
                    None => {
                        complete = false;
                        break;
                    }
                }
            }
            if complete {
                stats.joins += 1;
                for &(q_target, cluster, distance) in &tentative {
                    let b = scratch.q_bucket[q_target as usize] as usize;
                    for &slot in &scratch.buckets[b] {
                        stats.probed += 1;
                        found(slot, cluster, distance);
                    }
                }
                return stats;
            }
            stats.aborts += 1;
        }
        depth += 1;
        for i in start..end {
            let q = scratch.reached[i];
            let cluster = scratch.owner[q as usize];
            for &child in &twin_graph.adj[q as usize] {
                let mark = &mut scratch.visited_gen[child as usize];
                if *mark == forward {
                    continue;
                }
                *mark = forward;
                scratch.owner[child as usize] = cluster;
                let b = scratch.q_bucket[child as usize];
                if b != u32::MAX {
                    for &slot in &scratch.buckets[b as usize] {
                        found(slot, cluster as usize, depth);
                        remaining -= 1;
                        if remaining == 0 {
                            return stats;
                        }
                    }
                }
                scratch.reached.push(child);
            }
        }
        if depth == 1 && !same_twin_q.is_empty() {
            for q in same_twin_q.drain(..) {
                let min_owner = twin_graph.adj[q as usize]
                    .iter()
                    .map(|&nb| scratch.owner[nb as usize])
                    .min()
                    .expect("B-twin class has at least one permanent anchor neighbor");
                let b = scratch.q_bucket[q as usize] as usize;
                for &slot in &scratch.buckets[b] {
                    found(slot, min_owner as usize, 2);
                    remaining -= 1;
                    if remaining == 0 {
                        return stats;
                    }
                }
            }
        }
        start = end;
    }
    stats
}

fn probe_to_ball_twin(
    twin_graph: &TwinGraph,
    q_target: u32,
    forward: u32,
    scratch: &mut TwinScratch,
    budget: &mut usize,
) -> Option<(usize, usize)> {
    scratch.generation = scratch.generation.checked_add(1)?;
    let probe = scratch.generation;
    let mut start = scratch.reached.len();
    scratch.reached.push(q_target);
    scratch.visited_gen[q_target as usize] = probe;
    let mut distance = 0;
    while start < scratch.reached.len() {
        let end = scratch.reached.len();
        distance += 1;
        let mut best: Option<u32> = None;
        for i in start..end {
            let q = scratch.reached[i];
            for &child in &twin_graph.adj[q as usize] {
                *budget = budget.checked_sub(1)?;
                let mark = &mut scratch.visited_gen[child as usize];
                if *mark == forward {
                    let owner = scratch.owner[child as usize];
                    best = Some(best.map_or(owner, |b| b.min(owner)));
                } else if *mark != probe {
                    *mark = probe;
                    if best.is_none() {
                        scratch.reached.push(child);
                    }
                }
            }
        }
        if let Some(cluster) = best {
            return Some((distance, cluster as usize));
        }
        start = end;
    }
    None
}

fn weighted_context_twin(
    twin_graph: &TwinGraph,
    node: NodeIndex,
    scratch: &mut TwinScratch,
) {
    let q0 = twin_graph.q_of[node.index()];
    let bound = twin_graph.bound();
    scratch.start_walk(bound);
    scratch.start_centroids(twin_graph.num_centroids);
    let mark = scratch.generation;
    let c_epoch = scratch.centroid_epoch;
    scratch.reached.clear();
    scratch.reached.push(q0);
    scratch.visited_gen[q0 as usize] = mark;
    let mut start = 0usize;
    for rem in (1u8..=5u8).rev() {
        let end = scratch.reached.len();
        if start == end {
            break;
        }
        for i in start..end {
            let q = scratch.reached[i];
            for &child in &twin_graph.adj[q as usize] {
                let seen = &mut scratch.visited_gen[child as usize];
                if *seen != mark {
                    *seen = mark;
                    let cid = twin_graph.centroid[child as usize];
                    if cid != u32::MAX {
                        let slot = &mut scratch.centroid_gen[cid as usize];
                        if slot.0 != c_epoch {
                            scratch.touched.push(cid);
                        }
                        *slot = (c_epoch, rem);
                    }
                    if rem > 1 {
                        scratch.reached.push(child);
                    }
                }
            }
        }
        if rem == 5
            && twin_graph.is_twin[q0 as usize]
            && twin_graph.multiplicity[q0 as usize] >= 2
            && !twin_graph.adj[q0 as usize].is_empty()
        {
            let cid = twin_graph.centroid[q0 as usize];
            if cid != u32::MAX {
                let slot = &mut scratch.centroid_gen[cid as usize];
                if slot.0 != c_epoch {
                    scratch.touched.push(cid);
                }
                *slot = (c_epoch, 4);
            }
        }
        start = end;
    }
    scratch.touched.sort_unstable();
}

#[derive(Default, Debug, Clone, Copy)]
struct TargetWalk {
    joins: usize,
    aborts: usize,
    probed: usize,
}

/// Straggler probing starts once this few targets remain unhit.
const STRAGGLER_LIMIT: usize = 64;

/// Multi-source BFS from sources in cluster order, reporting for each
/// reachable target its distance and the smallest nearest cluster.
///
/// Layers stay sorted by owning cluster, so every node is owned by the
/// smallest cluster at its distance. Once a few targets remain and the
/// frontier is broad, the remaining stragglers are walked backwards to the
/// visited ball; a straggler's nearest cluster is the minimum owner among
/// the ball nodes touched on the first reverse layer that touches the ball.
#[cfg(test)]
fn walk_targets(
    graph: &Graph<GeneNode, GeneEdge>,
    sources: &[NodeIndex],
    targets: &[usize],
    reachable: &[NodeIndex],
    adjacency: &[OnceLock<Box<[NodeIndex]>>],
    scratch: &mut BfsScratch,
    mut found: impl FnMut(usize, usize, usize),
) -> TargetWalk {
    let mut stats = TargetWalk::default();
    let mut remaining = reachable.len();
    if remaining == 0 {
        return stats;
    }
    let bound = graph.node_bound();
    scratch.start_walk(bound);
    if scratch.owner.len() < bound {
        scratch.owner.resize(bound, 0);
    }
    let forward = scratch.generation;
    scratch.reached.clear();
    for (cluster, &node) in sources.iter().enumerate() {
        if scratch.visited_generation[node.index()] == forward {
            continue;
        }
        scratch.visited_generation[node.index()] = forward;
        scratch.owner[node.index()] = cluster as u32;
        scratch.reached.push(node);
        let slot = targets[node.index()];
        if slot != usize::MAX {
            found(slot, cluster, 0);
            remaining -= 1;
            if remaining == 0 {
                return stats;
            }
        }
    }
    let mut stragglers: Option<Vec<NodeIndex>> = None;
    let mut tentative = Vec::new();
    let mut start = 0;
    let mut depth = 0;
    while remaining > 0 && start < scratch.reached.len() {
        let end = scratch.reached.len();
        let width = end - start;
        // The visited ball is complete through depth. Bound all reverse
        // probes together by the cost of a broad layer; on exhaustion
        // discard tentative hits and resume the forward walk.
        if remaining <= STRAGGLER_LIMIT && width >= remaining.max(8) * 4 {
            let pending = stragglers.get_or_insert_with(Vec::new);
            if pending.is_empty() {
                pending.extend(reachable.iter().copied());
            }
            pending.retain(|t| scratch.visited_generation[t.index()] != forward);
            let mut budget = 4 * width;
            tentative.clear();
            let mut complete = true;
            for &target in pending.iter() {
                let hit = probe_to_ball(graph, target, forward, adjacency, scratch, &mut budget);
                scratch.reached.truncate(end);
                match hit {
                    Some((extra, cluster)) => {
                        tentative.push((targets[target.index()], cluster, depth + extra))
                    }
                    None => {
                        complete = false;
                        break;
                    }
                }
            }
            if complete {
                stats.joins += 1;
                stats.probed += tentative.len();
                for &(slot, cluster, distance) in &tentative {
                    found(slot, cluster, distance);
                }
                return stats;
            }
            stats.aborts += 1;
        }
        depth += 1;
        for i in start..end {
            let node = scratch.reached[i];
            let cluster = scratch.owner[node.index()];
            for &child in cached_neighbors(graph, node, adjacency, &mut scratch.edge_order) {
                let mark = &mut scratch.visited_generation[child.index()];
                if *mark == forward {
                    continue;
                }
                *mark = forward;
                scratch.owner[child.index()] = cluster;
                let slot = targets[child.index()];
                if slot != usize::MAX {
                    found(slot, cluster as usize, depth);
                    remaining -= 1;
                    if remaining == 0 {
                        return stats;
                    }
                }
                scratch.reached.push(child);
            }
        }
        start = end;
    }
    stats
}

/// Reverse walk from target to the forward ball: (extra distance, cluster).
#[cfg(test)]
fn probe_to_ball(
    graph: &Graph<GeneNode, GeneEdge>,
    target: NodeIndex,
    forward: u32,
    adjacency: &[OnceLock<Box<[NodeIndex]>>],
    scratch: &mut BfsScratch,
    budget: &mut usize,
) -> Option<(usize, usize)> {
    // Preserve all forward marks. If generations run out, finish forward;
    // start_walk clears the marks on rollover before the next search.
    scratch.generation = scratch.generation.checked_add(1)?;
    let probe = scratch.generation;
    let mut start = scratch.reached.len();
    scratch.reached.push(target);
    scratch.visited_generation[target.index()] = probe;
    let mut distance = 0;
    while start < scratch.reached.len() {
        let end = scratch.reached.len();
        distance += 1;
        // Every contact on this layer lies on the ball's last layer; scan
        // the whole layer so equal distances resolve to the smallest owner.
        let mut best: Option<u32> = None;
        for i in start..end {
            let node = scratch.reached[i];
            for &child in cached_neighbors(graph, node, adjacency, &mut scratch.edge_order) {
                *budget = budget.checked_sub(1)?;
                let mark = &mut scratch.visited_generation[child.index()];
                if *mark == forward {
                    let owner = scratch.owner[child.index()];
                    best = Some(best.map_or(owner, |b| b.min(owner)));
                } else if *mark != probe {
                    *mark = probe;
                    if best.is_none() {
                        scratch.reached.push(child);
                    }
                }
            }
        }
        if let Some(cluster) = best {
            return Some((distance, cluster as usize));
        }
        start = end;
    }
    None
}

fn paralog_reference<'a>(
    graph: &Graph<GeneNode, GeneEdge>,
    paralogs: &'a BTreeMap<usize, Vec<NodeIndex>>,
) -> Option<(usize, &'a [NodeIndex])> {
    // Occurrences are sorted by logical node ID, not by isolate.
    paralogs
        .iter()
        .min_by_key(|(_, occurrences)| {
            (
                std::cmp::Reverse(occurrences.len()),
                logical_node_key(graph, occurrences[0]),
            )
        })
        .map(|(&member, occurrences)| (member, occurrences.as_slice()))
}

#[cfg(test)]
#[derive(Default)]
struct DistanceWorker {
    scratch: BfsScratch,
    hits: Vec<(usize, usize)>,
    joined: usize,
}

#[cfg(test)]
fn distance_width(graph: &Graph<GeneNode, GeneEdge>, targets: usize) -> usize {
    // Both directions share one node-only queue. Charge for retained capacity
    // even after graph contractions; adjacency is shared by all workers.
    let bytes = graph.node_bound() * (size_of::<u32>() + 2 * size_of::<NodeIndex>())
        + 2 * targets * size_of::<(usize, usize)>();
    rayon::current_num_threads().min(1 + (1024 * 1024 * 1024) / bytes.max(1))
}

#[cfg(test)]
impl DistanceWorker {
    fn walk(
        &mut self,
        graph: &Graph<GeneNode, GeneEdge>,
        source: NodeIndex,
        slots: &[usize],
        targets: &[NodeIndex],
        adjacency: &[OnceLock<Box<[NodeIndex]>>],
    ) {
        self.hits.clear();
        let scratch = &mut self.scratch;
        scratch.start_walk(graph.node_bound());
        let forward = scratch.generation;
        scratch.reached.clear();
        scratch.reached.push(source);
        scratch.visited_generation[source.index()] = forward;
        if slots[source.index()] != usize::MAX {
            self.hits.push((slots[source.index()], 0));
        }
        let mut start = 0;
        let mut depth = 0;
        while self.hits.len() < targets.len() && start < scratch.reached.len() {
            let end = scratch.reached.len();
            let width = end - start;
            // The visited ball is complete through `depth`. In this undirected
            // graph the first contact from outside is on exactly that layer.
            // Bound all reverse probes together by the cost of a broad layer;
            // on exhaustion discard tentative hits and resume the forward BFS.
            if width >= targets.len().max(8) {
                let confirmed = self.hits.len();
                let mut budget = 3 * width;
                for &target in targets {
                    if scratch.visited_generation[target.index()] == forward {
                        continue;
                    }
                    let extra =
                        distance_to_ball(graph, target, forward, adjacency, scratch, &mut budget);
                    scratch.reached.truncate(end);
                    let Some(extra) = extra else {
                        self.hits.truncate(confirmed);
                        break;
                    };
                    self.hits.push((slots[target.index()], depth + extra));
                }
                if self.hits.len() == targets.len() {
                    self.joined += 1;
                    return;
                }
            }
            depth += 1;
            for i in start..end {
                let node = scratch.reached[i];
                for &child in cached_neighbors(graph, node, adjacency, &mut scratch.edge_order) {
                    let mark = &mut scratch.visited_generation[child.index()];
                    if *mark == forward {
                        continue;
                    }
                    *mark = forward;
                    let slot = slots[child.index()];
                    if slot != usize::MAX {
                        self.hits.push((slot, depth));
                        if self.hits.len() == targets.len() {
                            return;
                        }
                    }
                    scratch.reached.push(child);
                }
            }
            start = end;
        }
    }
}

#[cfg(test)]
fn distance_to_ball(
    graph: &Graph<GeneNode, GeneEdge>,
    target: NodeIndex,
    forward: u32,
    adjacency: &[OnceLock<Box<[NodeIndex]>>],
    scratch: &mut BfsScratch,
    budget: &mut usize,
) -> Option<usize> {
    // Preserve all forward marks. If generations run out, finish forward;
    // start_walk clears the marks on rollover before the next search.
    scratch.generation = scratch.generation.checked_add(1)?;
    let mut start = scratch.reached.len();
    scratch.reached.push(target);
    scratch.visited_generation[target.index()] = scratch.generation;
    let mut distance = 0;
    while start < scratch.reached.len() {
        let end = scratch.reached.len();
        distance += 1;
        for i in start..end {
            let node = scratch.reached[i];
            for &child in cached_neighbors(graph, node, adjacency, &mut scratch.edge_order) {
                *budget = budget.checked_sub(1)?;
                let mark = &mut scratch.visited_generation[child.index()];
                if *mark == forward {
                    return Some(distance);
                }
                if *mark != scratch.generation {
                    *mark = scratch.generation;
                    scratch.reached.push(child);
                }
            }
        }
        start = end;
    }
    None
}

#[cfg(test)]
fn walk_targets_legacy(
    graph: &Graph<GeneNode, GeneEdge>,
    sources: &[NodeIndex],
    targets: &[usize],
    mut remaining: usize,
    adjacency: &[OnceLock<Box<[NodeIndex]>>],
    scratch: &mut BfsScratch,
    mut found: impl FnMut(usize, usize, usize),
) {
    if remaining == 0 {
        return;
    }
    scratch.start_walk(graph.node_bound());
    for (cluster, &node) in sources.iter().enumerate() {
        if scratch.visited_generation[node.index()] == scratch.generation {
            continue;
        }
        scratch.visited_generation[node.index()] = scratch.generation;
        scratch.queue.push_back((node, cluster));
        let slot = targets[node.index()];
        if slot != usize::MAX {
            found(slot, cluster, 0);
            remaining -= 1;
        }
    }
    let mut distance = 0;
    while remaining > 0 && !scratch.queue.is_empty() {
        distance += 1;
        for _ in 0..scratch.queue.len() {
            let (node, cluster) = scratch.queue.pop_front().unwrap();
            for &child in cached_neighbors(graph, node, adjacency, &mut scratch.edge_order) {
                let mark = &mut scratch.visited_generation[child.index()];
                if *mark != scratch.generation {
                    *mark = scratch.generation;
                    let slot = targets[child.index()];
                    if slot != usize::MAX {
                        found(slot, cluster, distance);
                        remaining -= 1;
                        if remaining == 0 {
                            return;
                        }
                    }
                    scratch.queue.push_back((child, cluster));
                }
            }
        }
    }
}

#[cfg(test)]
fn weighted_context<'a>(
    graph: &'a Graph<GeneNode, GeneEdge>,
    node: NodeIndex,
    scratch: &mut BfsScratch,
) -> BTreeMap<&'a str, usize> {
    let mut context = BTreeMap::new();
    for &(_, neighbor, depth) in mod_bfs_edges_with_scratch(graph, node, Some(5), true, scratch) {
        context.insert(graph[neighbor].centroid[0].as_str(), depth);
    }
    context
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn sparse_membership_matches_individual_counts_and_intersections() {
        let sets = [
            BTreeSet::from([0, 1, 63, 64, 128, usize::MAX]),
            BTreeSet::from([0, 63, 65, 127, 129]),
            BTreeSet::from([0, 64, 65, usize::MAX]),
            BTreeSet::from([2, 66, 1280, usize::MAX - 1]),
            BTreeSet::new(),
        ];
        let masks = sets.each_ref().map(MemberMask::new);
        let mut counts = MemberCounts::default();
        for (i, a) in sets.iter().enumerate() {
            for (j, b) in sets.iter().enumerate() {
                assert_eq!(masks[i].is_disjoint(&masks[j]), a.is_disjoint(b));
            }
        }
        for subset in 0..(1 << sets.len()) {
            let cluster: Vec<_> = (0..sets.len())
                .filter(|i| subset & (1 << i) != 0)
                .map(NodeIndex::new)
                .collect();
            let mut expected = HashMap::new();
            for node in &cluster {
                for member in &sets[node.index()] {
                    *expected.entry(member).or_insert(0) += 1;
                }
            }
            let unique = expected.values().filter(|&&n| n == 1).count();
            assert_eq!(counts.count(&masks, &cluster), (unique, expected.len()));
        }
    }

    #[test]
    fn split_support_boundary_uses_the_original_cluster_fraction() -> Result<()> {
        let mut graph = Graph::default();
        let mut mapping = HashMap::new();
        let mut index = FamilyIndex {
            centroid_to_index: HashMap::new(),
            close: vec![HashSet::new(); 6],
        };
        let mut nodes = Vec::new();
        for members in [vec![0, 1], vec![0, 2], vec![3], vec![4]] {
            let mut node = GeneNode::default();
            for member in members {
                let key = mapping.len();
                let name = format!("{member}_0_{key}");
                index.centroid_to_index.insert(name.clone(), key);
                mapping.insert(name.clone(), name.clone());
                node.seq_ids.insert(name.clone());
                node.centroid.push(name);
                node.dna.push("ATG".into());
                node.protein.push("M".into());
                node.members.insert(member);
            }
            node.size = node.members.len();
            nodes.push(graph.add_node(node));
        }
        index.close[1].insert(3);
        for &leaf in &nodes[..3] {
            graph.add_edge(nodes[3], leaf, GeneEdge::default());
        }
        let fraction = 2.0 / 3.0;
        for (support, expected) in [(fraction, 3), (fraction + f64::EPSILON, 4)] {
            let mut trial = graph.clone();
            collapse_families_indexed(&mut trial, &mapping, &index, &[1], true, false, support)?;
            assert_eq!(trial.node_count(), expected);
        }
        Ok(())
    }

    #[test]
    fn split_check_counts_shared_edges_once_and_parallel_edges_separately() {
        let mut graph = Graph::default();
        let [a, b] = [0, 1].map(|id| {
            graph.add_node(GeneNode {
                members: BTreeSet::from([7]),
                centroid: vec![id.to_string()],
                ..Default::default()
            })
        });
        let edge = GeneEdge {
            members: BTreeSet::from([7]),
            ..Default::default()
        };
        for (from, to) in [(a, b), (b, a), (b, b)] {
            graph.add_edge(from, to, edge.clone());
        }
        let mut index = FamilyIndex {
            centroid_to_index: HashMap::new(),
            close: vec![HashSet::new(); 3],
        };
        let members: Vec<Box<[(usize, usize)]>> =
            vec![Box::new([(7, 0), (7, 2)]), Box::new([(7, 1)])];
        let mut counts = EdgeMemberCounts::default();
        assert!(split_gene_merge_allowed(
            &graph,
            &index,
            &members,
            a,
            b,
            &mut counts
        ));
        index.close[2].insert(1);
        assert!(!split_gene_merge_allowed(
            &graph,
            &index,
            &members,
            a,
            b,
            &mut counts
        ));
        assert!(split_gene_merge_allowed(
            &graph,
            &index,
            &members,
            b,
            a,
            &mut counts
        ));
        graph.add_edge(a, a, edge);
        assert!(!split_gene_merge_allowed(
            &graph,
            &index,
            &members,
            b,
            a,
            &mut counts
        ));
    }

    #[test]
    fn split_cache_rechecks_neighbors_and_recycled_slots() -> Result<()> {
        let mut graph = Graph::default();
        let [a, b, left, right, other] =
            std::array::from_fn(|_| graph.add_node(GeneNode::default()));
        let edge = GeneEdge {
            members: BTreeSet::from([3]),
            ..Default::default()
        };
        for (u, v) in [(a, left), (a, right), (b, other), (a, b)] {
            graph.add_edge(u, v, edge.clone());
        }
        let index = FamilyIndex {
            centroid_to_index: HashMap::new(),
            close: Vec::new(),
        };
        let members = vec![Box::<[(usize, usize)]>::default(); 6];
        let mut checks = SplitChecks::new(graph.node_bound());
        assert!(!checks.allowed(&graph, &index, &members, a, b));
        assert!(checks.allowed(&graph, &index, &members, left, b));
        assert!(checks.allowed(&graph, &index, &members, right, b));
        let mut order = 5;
        let merged = merge_node_in_creation_order(&mut graph, &[left, right], &mut order, true)?;
        checks.invalidate_merge(&graph, merged, order);
        assert!(checks.allowed(&graph, &index, &members, a, b));
        let recycled = merge_node_in_creation_order(&mut graph, &[a, merged], &mut order, true)?;
        assert!([left, right].contains(&recycled));
        graph.add_edge(recycled, other, edge.clone());
        graph.add_edge(recycled, other, edge);
        checks.invalidate_merge(&graph, recycled, order);
        assert!(!checks.allowed(&graph, &index, &members, recycled, b));
        Ok(())
    }

    #[test]
    fn equal_copy_paralog_reference_uses_first_occurrence_not_isolate_or_slot() {
        let mut graph = Graph::default();
        let [a, b, c, d] = [8, 10, 4, 12].map(|creation_order| {
            graph.add_node(GeneNode {
                creation_order,
                ..GeneNode::default()
            })
        });
        let mut paralogs = BTreeMap::from([(0, vec![a, b]), (9, vec![c, d])]);
        assert_eq!(paralog_reference(&graph, &paralogs), Some((9, &[c, d][..])));
        paralogs.get_mut(&9).unwrap().pop();
        assert_eq!(paralog_reference(&graph, &paralogs), Some((0, &[a, b][..])));
    }

    #[test]
    fn frontier_trim_matches_full_scans_for_rounds_and_parallel_edges() {
        let mut state = 17u64;
        for _ in 0..200 {
            let mut graph = Graph::default();
            let nodes: Vec<_> = (0..8)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    graph.add_node(GeneNode {
                        size: (state >> 32) as usize % 5,
                        ..Default::default()
                    })
                })
                .collect();
            for _ in 0..20 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let a = nodes[(state >> 32) as usize % nodes.len()];
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let b = nodes[(state >> 32) as usize % nodes.len()];
                graph.add_edge(
                    a,
                    b,
                    GeneEdge {
                        size: 1,
                        members: BTreeSet::new(),
                        ..GeneEdge::default()
                    },
                );
            }
            for rounds in 0..=4 {
                let mut expected = graph.clone();
                for _ in 0..rounds {
                    let bad: Vec<_> = expected
                        .node_indices()
                        .filter(|&node| {
                            expected[node].size < 3 && expected.edges(node).count() <= 1
                        })
                        .collect();
                    if bad.is_empty() {
                        break;
                    }
                    for node in bad {
                        expected.remove_node(node);
                    }
                }
                let mut actual = graph.clone();
                trim_low_support_trailing_ends(&mut actual, 3, rounds).unwrap();
                assert_eq!(
                    actual.node_indices().collect::<Vec<_>>(),
                    expected.node_indices().collect::<Vec<_>>()
                );
                assert_eq!(
                    actual
                        .edge_indices()
                        .map(|edge| (edge, actual.edge_endpoints(edge)))
                        .collect::<Vec<_>>(),
                    expected
                        .edge_indices()
                        .map(|edge| (edge, expected.edge_endpoints(edge)))
                        .collect::<Vec<_>>()
                );
            }
        }
    }

    #[test]
    fn parallel_neighborhoods_revisit_retired_and_recycled_leaves() -> Result<()> {
        let mut graph = Graph::default();
        let hubs = [0, 1].map(|creation_order| {
            graph.add_node(GeneNode {
                creation_order,
                ..Default::default()
            })
        });
        let mut mapping = HashMap::new();
        let index = FamilyIndex {
            centroid_to_index: HashMap::from([("x".into(), 0), ("y".into(), 1)]),
            close: vec![HashSet::new(); 2],
        };
        // Both jobs see the same two pairs before the first hub contracts
        // them. The second contraction recycles a slot from the first pair.
        for i in 0..1024 {
            let mut weight = GeneNode {
                creation_order: i + 2,
                ..Default::default()
            };
            if i < 4 {
                let id = format!("{i}_0_0");
                let family = if i < 2 { "x" } else { "y" };
                mapping.insert(id.clone(), family.to_owned());
                weight.seq_ids.insert(id);
                weight.members.insert(i);
                weight.size = 1;
                weight.centroid.push(family.into());
                weight.dna.push("ATG".into());
                weight.protein.push("M".into());
            }
            let leaf = graph.add_node(weight);
            for hub in hubs {
                graph.add_edge(hub, leaf, GeneEdge::default());
            }
        }
        let run = |threads| -> Result<_> {
            let mut trial = graph.clone();
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()?
                .install(|| {
                    collapse_families_indexed(&mut trial, &mapping, &index, &[2], true, false, 0.1)
                })?;
            assert_eq!(trial.node_count(), 1024);
            let nodes: Vec<_> = trial
                .node_indices()
                .map(|n| (n, trial[n].creation_order, trial[n].members.clone()))
                .collect();
            let edges: Vec<_> = trial
                .edge_references()
                .map(|e| (e.id(), e.source(), e.target()))
                .collect();
            Ok((nodes, edges))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn target_walk_matches_independent_shortest_paths_and_reference_order() {
        let mut graph = Graph::default();
        let nodes: Vec<_> = (0..8)
            .map(|_| graph.add_node(GeneNode::default()))
            .collect();
        for (a, b) in [(0, 1), (1, 2), (2, 3), (2, 4), (4, 5), (6, 7)] {
            graph.add_edge(
                nodes[a],
                nodes[b],
                GeneEdge {
                    size: 1,
                    members: BTreeSet::new(),
                    ..GeneEdge::default()
                },
            );
        }
        let mut scratch = BfsScratch::default();
        let adjacency: Vec<_> = (0..graph.node_bound()).map(|_| OnceLock::new()).collect();
        for sources in [
            vec![nodes[3]],
            vec![nodes[4], nodes[1]],
            vec![nodes[1], nodes[4]],
        ] {
            let full: Vec<_> = sources
                .iter()
                .map(|&s| petgraph::algo::dijkstra(&graph, s, None, |_| 1usize))
                .collect();
            for selected in [vec![], vec![nodes[2]], nodes.clone()] {
                let mut targets = vec![usize::MAX; graph.node_bound()];
                for (i, node) in selected.iter().enumerate() {
                    targets[node.index()] = i;
                }
                let mut hits = vec![None; selected.len()];
                let reachable: Vec<_> = selected
                    .iter()
                    .copied()
                    .filter(|n| full.iter().any(|d| d.contains_key(n)))
                    .collect();
                walk_targets(
                    &graph,
                    &sources,
                    &targets,
                    &reachable,
                    &adjacency,
                    &mut scratch,
                    |slot, r, d| {
                        assert_eq!(hits[slot].replace((d, r)), None);
                    },
                );
                for (i, n) in selected.iter().enumerate() {
                    let expected = full
                        .iter()
                        .enumerate()
                        .filter_map(|(r, ds)| ds.get(n).map(|&d| (d, r)))
                        .min();
                    assert_eq!(hits[i], expected);
                }
            }
        }
    }

    #[test]
    fn two_ended_walk_preserves_distances_on_join_exhaustion_and_rollover() {
        let mut graph = Graph::default();
        let nodes: Vec<_> = (0..160)
            .map(|_| graph.add_node(GeneNode::default()))
            .collect();
        for i in 1..=16 {
            graph.add_edge(nodes[0], nodes[i], GeneEdge::default());
            graph.add_edge(nodes[i], nodes[17], GeneEdge::default());
        }
        for i in 18..nodes.len() {
            graph.add_edge(nodes[i - 1], nodes[i], GeneEdge::default());
        }
        let mut worker = DistanceWorker::default();
        let adjacency: Vec<_> = (0..graph.node_bound()).map(|_| OnceLock::new()).collect();
        let expected = petgraph::algo::dijkstra(&graph, nodes[0], None, |_| 1usize);
        for last in [20, 159, 20, 20] {
            let selected = [nodes[3], nodes[17], nodes[last]];
            let mut slots = vec![usize::MAX; graph.node_bound()];
            for (i, target) in selected.iter().enumerate() {
                slots[target.index()] = i;
            }
            worker.walk(&graph, nodes[0], &slots, &selected, &adjacency);
            worker.hits.sort_unstable();
            for (slot, &node) in selected.iter().enumerate() {
                assert_eq!(worker.hits[slot], (slot, expected[&node]));
            }
            assert_eq!(worker.hits.len(), selected.len());
            if last == 159 {
                worker.scratch.generation = u32::MAX - 2;
            }
        }
        assert_eq!(worker.joined, 2);
    }

    #[test]
    fn later_families_can_traverse_a_previous_cross_component_merge() -> Result<()> {
        let mut graph = Graph::default();
        let mut add = |family: &str, member| {
            let order = graph.node_count();
            graph.add_node(GeneNode {
                creation_order: order,
                size: 1,
                centroid: vec![family.into()],
                seq_ids: HashSet::from([order.to_string()]),
                members: BTreeSet::from([member]),
                dna: vec!["AAA".into()],
                protein: vec!["K".into()],
                ..Default::default()
            })
        };
        let left = add("bridge", 0);
        let right = add("bridge", 1);
        let isolated = add("query", 0);
        let reachable = add("query", 0);
        let target = add("query", 1);
        let path: Vec<_> = (0..6).map(|i| add(&format!("link{i}"), 1)).collect();
        graph.add_edge(reachable, left, GeneEdge::default());
        let mut previous = right;
        for node in path.into_iter().chain([target]) {
            graph.add_edge(previous, node, GeneEdge::default());
            previous = node;
        }
        let contexts = HashMap::from([
            ("bridge".into(), vec![(left, 0), (right, 1)]),
            (
                "query".into(),
                vec![(isolated, 0), (reachable, 0), (target, 1)],
            ),
        ]);
        collapse_paralogs(&mut graph, &contexts)?;
        assert!(graph.node_weight(isolated).is_some());
        assert!(graph
            .node_weights()
            .any(|n| n.seq_ids == HashSet::from(["3".into(), "4".into()])));
        Ok(())
    }

    #[test]
    fn paralog_assignment_preserves_conflicts_fallback_and_merge_order() -> Result<()> {
        let mut graph = Graph::default();
        let mut add = |order: usize, member, centroid: &str| {
            graph.add_node(GeneNode {
                size: 1,
                creation_order: order,
                members: BTreeSet::from([member]),
                seq_ids: HashSet::from([order.to_string()]),
                centroid: vec![centroid.into()],
                dna: vec!["AAA".into()],
                protein: vec!["K".into()],
                ..Default::default()
            })
        };
        let a = add(0, 0, "p");
        let b = add(1, 0, "p");
        let x = add(2, 1, "p");
        let y = add(3, 1, "p");
        let z = add(4, 2, "p");
        let marker = add(5, 0, "marker");
        let other_marker = add(6, 2, "marker");
        for (u, v) in [(a, x), (x, b), (y, a), (b, marker), (z, other_marker)] {
            graph.add_edge(u, v, GeneEdge::default());
        }
        let contexts = HashMap::from([("p".into(), vec![(z, 2), (b, 0), (y, 1), (a, 0), (x, 1)])]);
        let run = |threads| -> Result<_> {
            let mut trial = graph.clone();
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()?
                .install(|| collapse_paralogs(&mut trial, &contexts))?;
            Ok(trial
                .node_weights()
                .filter(|n| n.creation_order > 6)
                .map(|n| (n.creation_order, n.seq_ids.clone()))
                .collect::<BTreeMap<_, _>>())
        };
        let merged = run(4)?;
        assert_eq!(merged, run(1)?);
        // x ties and takes a; y must take b despite being closer to a.
        // Unreachable z matches b's one-hop marker, not a's three-hop marker.
        assert_eq!(merged[&7], HashSet::from(["0".into(), "2".into()]));
        assert_eq!(
            merged[&8],
            HashSet::from(["1".into(), "3".into(), "4".into()])
        );
        Ok(())
    }


    fn lcg(state: &mut u64) -> usize {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*state >> 33) as usize
    }

    #[test]
    fn probed_target_walk_matches_brute_force_distances_and_ties() {
        let mut probes = 0;
        for seed in 0..400u64 {
            let mut rng = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
            let mut graph = Graph::default();
            let n = 60 + lcg(&mut rng) % 400;
            let nodes: Vec<_> = (0..n)
                .map(|_| graph.add_node(GeneNode::default()))
                .collect();
            // Hubs give broad frontiers, chains give distant stragglers,
            // grids give many equal-length paths.
            let hubs = 1 + lcg(&mut rng) % 4;
            for h in 0..hubs {
                for _ in 0..(20 + lcg(&mut rng) % 80) {
                    let v = lcg(&mut rng) % n;
                    if v != h {
                        graph.add_edge(nodes[h], nodes[v], GeneEdge::default());
                    }
                }
            }
            for _ in 0..(lcg(&mut rng) % n) {
                let (u, v) = (lcg(&mut rng) % n, lcg(&mut rng) % n);
                if u != v {
                    graph.add_edge(nodes[u], nodes[v], GeneEdge::default());
                }
            }
            let chain = (lcg(&mut rng) % 20).min(n / 3);
            for i in (n - chain)..n.saturating_sub(1) {
                graph.add_edge(nodes[i], nodes[i + 1], GeneEdge::default());
            }
            if chain > 0 {
                let attach = lcg(&mut rng) % (n - chain);
                graph.add_edge(nodes[attach], nodes[n - chain], GeneEdge::default());
            }
            let sources: Vec<_> = (0..(1 + lcg(&mut rng) % 6))
                .map(|_| nodes[lcg(&mut rng) % n])
                .collect();
            let full: Vec<_> = sources
                .iter()
                .map(|&s| petgraph::algo::dijkstra(&graph, s, None, |_| 1usize))
                .collect();
            let mut selected: Vec<_> = (0..(1 + lcg(&mut rng) % 70))
                .map(|_| nodes[lcg(&mut rng) % n])
                .collect();
            selected.sort_unstable();
            selected.dedup();
            let mut targets = vec![usize::MAX; graph.node_bound()];
            for (i, node) in selected.iter().enumerate() {
                targets[node.index()] = i;
            }
            let reachable: Vec<_> = selected
                .iter()
                .copied()
                .filter(|n| full.iter().any(|d| d.contains_key(n)))
                .collect();
            let adjacency: Vec<_> = (0..graph.node_bound()).map(|_| OnceLock::new()).collect();
            let mut scratch = BfsScratch::default();
            if seed % 7 == 3 {
                scratch.generation = u32::MAX - 3;
            }
            let mut hits = vec![None; selected.len()];
            let walk = walk_targets(
                &graph,
                &sources,
                &targets,
                &reachable,
                &adjacency,
                &mut scratch,
                |slot, r, d| assert_eq!(hits[slot].replace((d, r)), None),
            );
            probes += walk.joins;
            for (i, node) in selected.iter().enumerate() {
                let expected = full
                    .iter()
                    .enumerate()
                    .filter_map(|(r, ds)| ds.get(node).map(|&d| (d, r)))
                    .min();
                assert_eq!(hits[i], expected, "seed {seed} target {i}");
            }
        }
        assert!(probes > 20, "only {probes} walks finished by probes");
    }

    fn random_paralog_graph(
        seed: u64,
    ) -> (
        Graph<GeneNode, GeneEdge>,
        HashMap<String, Vec<(NodeIndex, usize)>>,
    ) {
        let mut rng = seed.wrapping_mul(0xD1B5_4A32_D192_ED03) | 1;
        let mut graph = Graph::default();
        let mut contexts: HashMap<String, Vec<(NodeIndex, usize)>> = HashMap::new();
        let genomes = 3 + lcg(&mut rng) % 12;
        let families = 2 + lcg(&mut rng) % 6;
        let mut order = 0;
        let mut all = Vec::new();
        for f in 0..families {
            let name = format!("fam{f}");
            for g in 0..genomes {
                if lcg(&mut rng) % 4 == 0 {
                    continue;
                }
                let copies = match lcg(&mut rng) % 10 {
                    0..=4 => 1,
                    5..=7 => 2,
                    8 => 3,
                    _ => 4,
                };
                for _ in 0..copies {
                    let node = graph.add_node(GeneNode {
                        size: 1,
                        creation_order: order,
                        members: BTreeSet::from([g]),
                        seq_ids: HashSet::from([format!("{g}_{order}")]),
                        centroid: vec![name.clone()],
                        dna: vec!["AAA".into()],
                        protein: vec!["K".into()],
                        ..Default::default()
                    });
                    order += 1;
                    contexts.entry(name.clone()).or_default().push((node, g));
                    all.push((node, g));
                }
            }
        }
        // Single-copy filler genes carry context and long paths.
        for i in 0..(20 + lcg(&mut rng) % 200) {
            let g = lcg(&mut rng) % genomes;
            let node = graph.add_node(GeneNode {
                size: 1,
                creation_order: order,
                members: BTreeSet::from([g]),
                seq_ids: HashSet::from([format!("{g}_{order}")]),
                centroid: vec![format!("filler{}", i % 17)],
                dna: vec!["AAA".into()],
                protein: vec!["K".into()],
                ..Default::default()
            });
            order += 1;
            all.push((node, g));
        }
        let n = all.len();
        // Contigs: consecutive genes of a genome, with breaks that leave
        // disconnected pieces for the context fallback.
        let mut by_genome: BTreeMap<usize, Vec<NodeIndex>> = BTreeMap::new();
        for &(node, g) in &all {
            by_genome.entry(g).or_default().push(node);
        }
        for nodes in by_genome.values_mut() {
            for i in (1..nodes.len()).rev() {
                let j = lcg(&mut rng) % (i + 1);
                nodes.swap(i, j);
            }
            for w in nodes.windows(2) {
                if lcg(&mut rng) % 6 != 0 {
                    graph.add_edge(w[0], w[1], GeneEdge::default());
                }
            }
        }
        let hubs = lcg(&mut rng) % 3;
        for _ in 0..hubs {
            let hub = all[lcg(&mut rng) % n].0;
            for _ in 0..(10 + lcg(&mut rng) % 60) {
                let v = all[lcg(&mut rng) % n].0;
                if v != hub {
                    graph.add_edge(hub, v, GeneEdge::default());
                }
            }
        }
        for _ in 0..(lcg(&mut rng) % (n / 4 + 1)) {
            let (u, v) = (all[lcg(&mut rng) % n].0, all[lcg(&mut rng) % n].0);
            if u != v {
                graph.add_edge(u, v, GeneEdge::default());
            }
        }
        (graph, contexts)
    }

    fn graph_fingerprint(
        graph: &Graph<GeneNode, GeneEdge>,
    ) -> (
        Vec<(usize, Vec<String>, BTreeSet<usize>, Vec<String>)>,
        Vec<(usize, usize)>,
    ) {
        let mut nodes: Vec<_> = graph
            .node_weights()
            .map(|n| {
                let mut ids: Vec<_> = n.seq_ids.iter().cloned().collect();
                ids.sort();
                (n.creation_order, ids, n.members.clone(), n.centroid.clone())
            })
            .collect();
        nodes.sort();
        let mut edges: Vec<_> = graph
            .edge_references()
            .map(|e| {
                let (a, b) = (
                    graph[e.source()].creation_order,
                    graph[e.target()].creation_order,
                );
                (a.min(b), a.max(b))
            })
            .collect();
        edges.sort_unstable();
        (nodes, edges)
    }

    #[test]
    fn nearest_paralog_assignment_matches_legacy_per_reference_walks() -> Result<()> {
        let mut total = ParalogStats::default();
        for seed in 0..600u64 {
            let (graph, contexts) = random_paralog_graph(seed);
            let mut legacy = graph.clone();
            collapse_paralogs_legacy(&mut legacy, &contexts, |_, _| {})?;
            let mut fast = graph.clone();
            let stats = collapse_paralogs_nearest(&mut fast, &contexts, |_, _| {})?;
            assert_eq!(
                graph_fingerprint(&fast),
                graph_fingerprint(&legacy),
                "seed {seed}"
            );
            total.conflicts += stats.conflicts;
            total.conflict_walks += stats.conflict_walks;
            total.conflicts_without_free_reference += stats.conflicts_without_free_reference;
            total.fallbacks += stats.fallbacks;
            total.merges += stats.merges;
        }
        // The random cohort must exercise every branch.
        assert!(total.conflict_walks > 100, "{total:?}");
        assert!(total.conflicts_without_free_reference > 5, "{total:?}");
        assert!(total.fallbacks > 50, "{total:?}");
        Ok(())
    }

    #[test]
    fn conflict_walk_breaks_equal_distance_ties_by_cluster() -> Result<()> {
        // Reference genome 0 has copies r0, r1, r2; genome 1 has three copies
        // equidistant from several references, cascading through conflicts.
        let mut graph = Graph::default();
        let mut add = |order: usize, member, centroid: &str| {
            graph.add_node(GeneNode {
                size: 1,
                creation_order: order,
                members: BTreeSet::from([member]),
                seq_ids: HashSet::from([order.to_string()]),
                centroid: vec![centroid.into()],
                dna: vec!["AAA".into()],
                protein: vec!["K".into()],
                ..Default::default()
            })
        };
        let r: Vec<_> = (0..3).map(|i| add(i, 0, "p")).collect();
        let t: Vec<_> = (3..6).map(|i| add(i, 1, "p")).collect();
        let hub = add(6, 1, "hub");
        for &x in r.iter().chain(&t) {
            graph.add_edge(x, hub, GeneEdge::default());
        }
        let mut contexts = vec![(t[2], 1), (r[2], 0), (t[0], 1), (r[0], 0), (t[1], 1), (r[1], 0)];
        contexts.reverse();
        let contexts = HashMap::from([("p".to_string(), contexts)]);
        let mut legacy = graph.clone();
        collapse_paralogs_legacy(&mut legacy, &contexts, |_, _| {})?;
        let mut fast = graph.clone();
        let stats = collapse_paralogs_nearest(&mut fast, &contexts, |_, _| {})?;
        assert_eq!(stats.conflict_walks, 2);
        assert_eq!(graph_fingerprint(&fast), graph_fingerprint(&legacy));
        let merged: BTreeMap<_, _> = fast
            .node_weights()
            .filter(|n| n.creation_order > 6)
            .map(|n| (n.creation_order, n.seq_ids.clone()))
            .collect();
        assert_eq!(merged[&7], HashSet::from(["0".into(), "3".into()]));
        assert_eq!(merged[&8], HashSet::from(["1".into(), "4".into()]));
        assert_eq!(merged[&9], HashSet::from(["2".into(), "5".into()]));
        Ok(())
    }

    #[test]
    fn test_trim_trailing_ends() {
        let mut graph = Graph::default();
        let node1 = graph.add_node(GeneNode {
            size: 2,
            ..Default::default()
        });
        let node2 = graph.add_node(GeneNode {
            size: 5,
            ..Default::default()
        });

        graph.add_edge(
            node1,
            node2,
            GeneEdge {
                size: 1,
                members: BTreeSet::new(),
                ..GeneEdge::default()
            },
        );

        let initial_count = graph.node_count();
        trim_low_support_trailing_ends(&mut graph, 3, 2).unwrap();

        // Node with size 2 should be removed (below min_support of 3)
        assert!(graph.node_count() < initial_count);
    }

    #[test]
    fn conflict_workers_follow_the_memory_budget() {
        let gib = 1024 * 1024 * 1024;
        let nodes_10k = 8_694_709;
        let nodes_20k = 20_446_220;

        assert_eq!(conflict_workers(nodes_20k, 1, 64, 85 * gib), 1);
        assert_eq!(conflict_workers(100_000, 64, 64, gib), 64);
        assert_eq!(conflict_workers(nodes_20k, 3, 64, 85 * gib), 3);

        // The old 1 GiB ceiling: 6 workers at the 10k graph, 2 at 20k.
        assert_eq!(conflict_workers(nodes_10k, 10_000, 64, gib), 6);
        assert_eq!(conflict_workers(nodes_20k, 20_000, 64, gib), 2);

        // A quarter of the 220G and 340G jobs covers all 64 threads.
        assert_eq!(conflict_workers(nodes_10k, 10_000, 64, 55 * gib), 64);
        assert_eq!(conflict_workers(nodes_20k, 20_000, 64, 85 * gib), 64);

        // One array larger than the budget still gets a single worker.
        assert_eq!(conflict_workers(nodes_20k, 100, 64, 1024), 1);
        assert!(scratch_budget_bytes() >= gib / 4);
    }

    #[test]
    fn memory_limit_parser_rejects_an_unset_cgroup() {
        assert_eq!(parse_memory_limit("max"), None);
        assert_eq!(parse_memory_limit(""), None);
        assert_eq!(parse_memory_limit("0"), None);
        assert_eq!(parse_memory_limit("9223372036854771712"), None);
        assert_eq!(parse_memory_limit("343597383680"), Some(343_597_383_680));
    }
}
