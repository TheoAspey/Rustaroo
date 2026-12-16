//! Network cleaning algorithms - family collapse and graph cleanup
//!
//! Port of core functions from rustaroo/clean_network.py

use crate::family_index::{ClusterScratch, FamilyIndex, FamilyLinks};
use crate::merge_nodes::{merge_node_in_creation_order, next_creation_order};
use crate::network::Graph;
use crate::network::{ordered_edges, GeneEdge, GeneNode};
use crate::reference::fxhash;
use anyhow::Result;
use petgraph::graph::{EdgeIndex, NodeIndex};
use petgraph::unionfind::UnionFind;
use petgraph::visit::{EdgeRef, IntoEdgeReferences, NodeIndexable};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, VecDeque};
use std::mem::size_of;
use std::sync::OnceLock;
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
) -> Result<Box<[(usize, usize)]>> {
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
        let centroid_index = index
            .centroid_to_index
            .get(centroid)
            .ok_or_else(|| anyhow::anyhow!("Missing indexed centroid {}", centroid))?;
        members.push((member, *centroid_index));
    }
    members.sort_unstable();
    members.dedup();
    Ok(members.into_boxed_slice())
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
}

#[derive(Default)]
struct MemberCounts(fxhash::HashMap<usize, (u64, u64)>);

impl MemberCounts {
    fn count(&mut self, masks: &[MemberMask], cluster: &[NodeIndex]) -> (usize, usize) {
        self.0.clear();
        let (mut total, mut repeated) = (0, 0);
        for node in cluster {
            for &(word, bits) in &masks[node.index()].0 {
                let (seen, multiple) = self.0.entry(word).or_default();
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

struct FamilyState {
    links: FamilyLinks,
    masks: Vec<MemberMask>,
    node_members: Vec<Box<[(usize, usize)]>>,
    bfs: BfsScratch,
    splits: SplitChecks,
    next_order: usize,
    multi_centroid: bool,
    merge_time: Duration,
}

#[derive(Default)]
struct Neighborhood {
    order: usize,
    nodes: Vec<NodeIndex>,
    clusters: Vec<Vec<NodeIndex>>,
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

pub fn collapse_families_indexed<C: CentroidLookup>(
    graph: &mut Graph<GeneNode, GeneEdge>,
    seqid_to_centroid: &C,
    index: &FamilyIndex,
    depths: &[usize],
    quiet: bool,
    dna: bool,
    outlier_support: f64,
) -> Result<()> {
    let mut node_members = vec![Box::<[(usize, usize)]>::default(); graph.node_bound()];
    let mut masks = Vec::new();
    masks.resize_with(graph.node_bound(), MemberMask::default);
    {
        let graph = &*graph;
        let error = node_members
            .par_iter_mut()
            .zip(&mut masks)
            .enumerate()
            .find_map_first(|(i, (slot, mask))| {
                let node = NodeIndex::new(i);
                let weight = graph.node_weight(node)?;
                *mask = MemberMask::new(&weight.members);
                match node_member_centroids(graph, node, seqid_to_centroid, index) {
                    Ok(members) => {
                        *slot = members;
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
        masks,
        node_members,
        bfs: BfsScratch::with_adjacency_cache(),
        splits: SplitChecks::new(graph.node_bound()),
        next_order: next_creation_order(graph),
        multi_centroid: !dna,
        merge_time: Duration::ZERO,
    };
    let mut components = ClusterScratch::default();
    // Each worker has a centroid-to-position table, not a copy of the graph.
    let table_bytes = index.close.len().max(1) * size_of::<usize>();
    let width = rayon::current_num_threads().min(1 + (256 * 1024 * 1024) / table_bytes);
    let mut workers: Vec<_> = (0..width).map(|_| ClusterScratch::default()).collect();
    let mut batch = Vec::<Neighborhood>::new();
    let mut conflicts = ConflictScratch::default();
    let mut compacted_at = state.next_order;

    for &depth in depths {
        let depth_started = Instant::now();
        if compacted_at != state.next_order {
            state.links.compact();
            compacted_at = state.next_order;
        }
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
            let limit = if depth >= 2 && width > 1 {
                8 * width
            } else {
                1
            };
            while pending.len() != 0 {
                let revision = state.next_order;
                let mut count = 0;
                let mut volume = 0;
                let started = Instant::now();
                for (order, node) in pending.by_ref() {
                    // Contraction cannot increase the degree of a surviving node.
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
                    if count == limit || volume >= 65_536 {
                        break;
                    }
                }
                bfs_time += started.elapsed();

                let started = Instant::now();
                let ready = &mut batch[..count];
                if count > 1 && volume >= 2048 {
                    let chunk = count.div_ceil(width);
                    ready
                        .par_chunks_mut(chunk)
                        .zip(&mut workers)
                        .for_each(|(jobs, scratch)| {
                            for job in jobs {
                                job.clusters = state.links.clusters(&job.nodes, scratch);
                            }
                        });
                } else {
                    for job in ready.iter_mut() {
                        job.clusters = state.links.clusters(&job.nodes, &mut components);
                    }
                }
                cluster_time += started.elapsed();

                for job in ready {
                    if job.stale(graph, &state, revision) {
                        let node = *job.nodes.last().expect("Center is appended last");
                        if !is_center(graph, job.order, node) {
                            continue;
                        }
                        recomputed += 1;
                        let started = Instant::now();
                        job.collect(graph, node, depth, &mut state.bfs);
                        bfs_time += started.elapsed();
                        let started = Instant::now();
                        job.clusters = state.links.clusters(&job.nodes, &mut components);
                        cluster_time += started.elapsed();
                    }
                    centers_examined += 1;
                    neighborhood_nodes += job.nodes.len();
                    let started = Instant::now();
                    for cluster in job.clusters.drain(..) {
                        state.resolve(
                            graph,
                            index,
                            cluster,
                            outlier_support,
                            &mut conflicts,
                            &mut search_space,
                        )?;
                    }
                    resolve_time += started.elapsed();
                }
                if volume >= 65_536 {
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

impl FamilyState {
    fn resolve(
        &mut self,
        graph: &mut Graph<GeneNode, GeneEdge>,
        index: &FamilyIndex,
        mut cluster: Vec<NodeIndex>,
        outlier_support: f64,
        scratch: &mut ConflictScratch,
        search_space: &mut Vec<(usize, NodeIndex)>,
    ) -> Result<()> {
        let (singletons, total) = scratch.counts.count(&self.masks, &cluster);
        if singletons == total {
            return self.merge(graph, &cluster, search_space);
        }
        cluster.sort_by_key(|&node| std::cmp::Reverse(graph[node].size));
        let allow_splits = singletons as f64 / total as f64 >= outlier_support;
        let subset = &mut scratch.subset;
        while cluster.len() > 1 {
            let first = cluster[0];
            subset.clear();
            cluster.retain(|&second| {
                let selected = first == second
                    || self.masks[first.index()].is_disjoint(&self.masks[second.index()])
                    || (allow_splits
                        && self
                            .splits
                            .allowed(graph, index, &self.node_members, first, second));
                if selected {
                    subset.push(second);
                }
                !selected
            });
            if subset.len() > 1 {
                for component in self.links.clusters(subset, &mut scratch.components) {
                    self.merge(graph, &component, search_space)?;
                }
            }
        }
        Ok(())
    }

    fn merge(
        &mut self,
        graph: &mut Graph<GeneNode, GeneEdge>,
        cluster: &[NodeIndex],
        search_space: &mut Vec<(usize, NodeIndex)>,
    ) -> Result<()> {
        let started = Instant::now();
        let capacity = cluster
            .iter()
            .map(|n| self.node_members[n.index()].len())
            .sum();
        let mut members = Vec::with_capacity(capacity);
        for node in cluster {
            members.extend_from_slice(&std::mem::take(&mut self.node_members[node.index()]));
            self.masks[node.index()] = MemberMask::default();
        }
        let merged = merge_node_in_creation_order(
            graph,
            cluster,
            &mut self.next_order,
            self.multi_centroid,
        )?;
        members.sort_unstable();
        members.dedup();
        if merged.index() >= self.node_members.len() {
            self.node_members
                .resize_with(merged.index() + 1, Default::default);
            self.masks
                .resize_with(merged.index() + 1, MemberMask::default);
        }
        self.node_members[merged.index()] = members.into_boxed_slice();
        self.masks[merged.index()] = MemberMask::new(&graph[merged].members);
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

fn logical_node_key(graph: &Graph<GeneNode, GeneEdge>, node: NodeIndex) -> (usize, NodeIndex) {
    (graph[node].creation_order, node)
}

struct SplitChecks {
    changed: Vec<usize>,
    results: fxhash::HashMap<(NodeIndex, NodeIndex), (usize, bool)>,
    edge_counts: fxhash::HashMap<usize, u8>,
}

impl SplitChecks {
    fn new(bound: usize) -> Self {
        Self {
            changed: vec![0; bound],
            results: fxhash::HashMap::default(),
            edge_counts: fxhash::HashMap::default(),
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

fn split_gene_merge_allowed(
    graph: &Graph<GeneNode, GeneEdge>,
    index: &FamilyIndex,
    node_members: &[Box<[(usize, usize)]>],
    first: NodeIndex,
    second: NodeIndex,
    edge_member_count: &mut fxhash::HashMap<usize, u8>,
) -> bool {
    if graph[first]
        .centroid
        .iter()
        .any(|centroid| graph[second].centroid.contains(centroid))
    {
        return false;
    }
    edge_member_count.clear();
    for node in [first, second] {
        for edge in graph.edges(node) {
            // Each shared edge was visited from first, including parallel edges.
            if node == second && edge.target() == first {
                continue;
            }
            for &member in &edge.weight().members {
                let count = edge_member_count.entry(member).or_default();
                *count += 1;
                if *count > 3 {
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

pub(crate) fn collapse_paralogs_with(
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
        let mut distances = vec![BinaryHeap::new(); limits.len()];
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
            walk_targets(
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

#[derive(Default)]
struct DistanceWorker {
    scratch: BfsScratch,
    hits: Vec<(usize, usize)>,
    joined: usize,
}

fn distance_width(graph: &Graph<GeneNode, GeneEdge>, targets: usize) -> usize {
    // Both directions share one node-only queue. Charge for retained capacity
    // even after graph contractions; adjacency is shared by all workers.
    let bytes = graph.node_bound() * (size_of::<u32>() + 2 * size_of::<NodeIndex>())
        + 2 * targets * size_of::<(usize, usize)>();
    rayon::current_num_threads().min(1 + (1024 * 1024 * 1024) / bytes.max(1))
}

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

fn walk_targets(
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
        let mut counts = fxhash::HashMap::default();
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
                walk_targets(
                    &graph,
                    &sources,
                    &targets,
                    selected.len(),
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
}
