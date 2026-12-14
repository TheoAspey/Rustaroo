//! Network cleaning algorithms - family collapse and graph cleanup
//!
//! Port of core functions from rustaroo/clean_network.py

use crate::family_index::FamilyIndex;
use crate::merge_nodes::{merge_node_in_creation_order, next_creation_order};
use crate::network::Graph;
use crate::network::{ordered_edges, GeneEdge, GeneNode};
use crate::reference::fxhash;
use anyhow::Result;
use petgraph::graph::{EdgeIndex, NodeIndex};
use petgraph::unionfind::UnionFind;
use petgraph::visit::{EdgeRef, IntoEdgeReferences, NodeIndexable};
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, HashSet, VecDeque};
use std::time::Instant;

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
    adjacency: Option<Vec<Option<Vec<NodeIndex>>>>,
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

    fn invalidate_merge(&mut self, graph: &Graph<GeneNode, GeneEdge>, merged: NodeIndex) {
        // Only the merged node and the endpoints of its replacement edges
        // can have stale adjacency. A reused node slot is invalidated too.
        for node in std::iter::once(merged).chain(graph.neighbors(merged)) {
            if let Some(entry) = self
                .adjacency
                .as_mut()
                .and_then(|a| a.get_mut(node.index()))
            {
                *entry = None;
            }
        }
    }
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
    scratch.edges.clear();
    scratch.reached.clear();
    if let Some(cache) = &mut scratch.adjacency {
        if cache.len() < bound {
            cache.resize_with(bound, || None);
        }
    }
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
            let neighbors = cache[parent.index()].get_or_insert_with(|| {
                ordered_edges(graph, parent, &mut scratch.edge_order);
                scratch
                    .edge_order
                    .iter()
                    .map(|&(_, _, node)| node)
                    .collect()
            });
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

pub fn collapse_families_indexed<C: CentroidLookup>(
    graph: &mut Graph<GeneNode, GeneEdge>,
    seqid_to_centroid: &C,
    index: &FamilyIndex,
    depths: &[usize],
    quiet: bool,
    dna: bool,
    outlier_support: f64,
) -> Result<()> {
    let mut next_order = next_creation_order(graph);
    let mut node_members = vec![Box::<[(usize, usize)]>::default(); graph.node_bound()];
    {
        use rayon::prelude::*;
        let graph = &*graph;
        let error = node_members
            .par_iter_mut()
            .enumerate()
            .find_map_first(|(i, slot)| {
                let node = NodeIndex::new(i);
                graph.node_weight(node)?;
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
    let mut bfs_scratch = BfsScratch::with_adjacency_cache();
    let mut components = crate::family_index::ClusterScratch::default();
    let mut member_counts = fxhash::HashMap::<usize, usize>::default();

    for &depth in depths {
        let depth_started = Instant::now();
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
            let mut merges = 0usize;

            // Only new merges enter the next round, already in creation order.
            // A recycled graph slot cannot stand in for its previous occupant.
            for (order, node) in std::mem::take(&mut search_space) {
                if graph
                    .node_weight(node)
                    .is_none_or(|n| n.creation_order != order)
                {
                    continue;
                }

                let degree: usize = graph
                    .edges(node)
                    .take(3)
                    .map(|edge| if edge.source() == edge.target() { 2 } else { 1 })
                    .sum();
                if degree <= 2 {
                    continue;
                }
                centers_examined += 1;

                // Find neighboring nodes
                mod_bfs_edges_with_scratch(graph, node, Some(depth), false, &mut bfs_scratch);
                let mut neighbours = std::mem::take(&mut bfs_scratch.reached);
                neighbours.push(node);
                neighborhood_nodes += neighbours.len();

                let clusters = index.mergeable_clusters(graph, &neighbours, &mut components)?;
                bfs_scratch.reached = neighbours;

                for cluster in clusters {
                    member_counts.clear();
                    let mut singletons = 0usize;
                    for &n in &cluster {
                        for &member in &graph[n].members {
                            let count = member_counts.entry(member).or_default();
                            match *count {
                                0 => singletons += 1,
                                1 => singletons -= 1,
                                _ => {}
                            }
                            *count += 1;
                        }
                    }

                    if singletons == member_counts.len() {
                        merges += 1;
                        let merged = merge_family_cluster(
                            graph,
                            &cluster,
                            &mut node_members,
                            &mut search_space,
                            &mut next_order,
                            !dna,
                        )?;
                        bfs_scratch.invalidate_merge(graph, merged);
                    } else {
                        let mut cluster = cluster;
                        cluster.sort_by_key(|&node| std::cmp::Reverse(graph[node].size));
                        let singleton_fraction = singletons as f64 / member_counts.len() as f64;
                        while !cluster.is_empty() {
                            let first = cluster[0];
                            let mut subset = Vec::new();
                            cluster.retain(|&second| {
                                if first == second
                                    || graph[first].members.is_disjoint(&graph[second].members)
                                    || (singleton_fraction >= outlier_support
                                        && split_gene_merge_allowed(
                                            graph,
                                            index,
                                            &node_members,
                                            first,
                                            second,
                                        ))
                                {
                                    subset.push(second);
                                    false
                                } else {
                                    true
                                }
                            });
                            if subset.len() > 1 {
                                for component in
                                    index.mergeable_clusters(graph, &subset, &mut components)?
                                {
                                    merges += 1;
                                    let merged = merge_family_cluster(
                                        graph,
                                        &component,
                                        &mut node_members,
                                        &mut search_space,
                                        &mut next_order,
                                        !dna,
                                    )?;
                                    bfs_scratch.invalidate_merge(graph, merged);
                                }
                            }
                        }
                    }
                }
            }

            log::debug!(
                "Cleaning depth {} iteration {}: {} centers, {} neighborhood nodes, {} merges, {:.3}s",
                depth,
                iteration_num - 1,
                centers_examined,
                neighborhood_nodes,
                merges,
                iteration_started.elapsed().as_secs_f64()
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

fn merge_family_cluster(
    graph: &mut Graph<GeneNode, GeneEdge>,
    cluster: &[NodeIndex],
    node_members: &mut Vec<Box<[(usize, usize)]>>,
    search_space: &mut Vec<(usize, NodeIndex)>,
    next_order: &mut usize,
    multi_centroid: bool,
) -> Result<NodeIndex> {
    let capacity = cluster.iter().map(|n| node_members[n.index()].len()).sum();
    let mut members = Vec::with_capacity(capacity);
    for node in cluster {
        members.extend_from_slice(&std::mem::take(&mut node_members[node.index()]));
    }
    let new_node = merge_node_in_creation_order(graph, cluster, next_order, multi_centroid)?;
    members.sort_unstable();
    members.dedup();
    if new_node.index() >= node_members.len() {
        node_members.resize_with(new_node.index() + 1, Default::default);
    }
    node_members[new_node.index()] = members.into_boxed_slice();
    search_space.push(logical_node_key(graph, new_node));
    Ok(new_node)
}

fn logical_node_key(graph: &Graph<GeneNode, GeneEdge>, node: NodeIndex) -> (usize, NodeIndex) {
    (graph[node].creation_order, node)
}

fn split_gene_merge_allowed(
    graph: &Graph<GeneNode, GeneEdge>,
    index: &FamilyIndex,
    node_members: &[Box<[(usize, usize)]>],
    first: NodeIndex,
    second: NodeIndex,
) -> bool {
    if graph[first]
        .centroid
        .iter()
        .any(|centroid| graph[second].centroid.contains(centroid))
    {
        return false;
    }
    let mut edges_seen = HashSet::new();
    let mut edge_member_count = HashMap::<usize, usize>::new();
    for node in [first, second] {
        for edge in graph.edges(node) {
            if !edges_seen.insert(edge.id()) {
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
    let mut scratch = BfsScratch::default();
    // Contexts refer to original copies only. Contraction preserves every
    // external edge, so connectivity can only grow, even when slots are reused.
    let mut components = UnionFind::<u32>::new(graph.node_bound());
    for edge in graph.edge_references() {
        components.union(edge.source().index() as u32, edge.target().index() as u32);
    }
    let mut walks = 0usize;
    let mut unreachable = 0usize;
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
        let mut targets = fxhash::HashMap::default();
        let mut per_component = fxhash::HashMap::<u32, usize>::default();
        let mut limits = Vec::new();
        let mut seen = fxhash::HashMap::<usize, usize>::default();
        for &(node, member) in &contexts {
            if member != reference_member {
                let rank = seen.entry(member).or_default();
                *rank += 1;
                let slot = *targets.entry(node).or_insert_with(|| {
                    let root = components.find_mut(node.index() as u32);
                    *per_component.entry(root).or_default() += 1;
                    limits.push(*rank);
                    limits.len() - 1
                });
                limits[slot] = limits[slot].max(*rank);
            }
        }
        let mut distances = vec![BinaryHeap::new(); targets.len()];
        if member_paralogs
            .iter()
            .all(|(&m, copies)| m == reference_member || copies.len() == 1)
        {
            // No target can use a reference already occupied by its own genome.
            // Seeding in reference order breaks equal-distance ties as before.
            let reachable: usize = references
                .iter()
                .filter_map(|node| per_component.remove(&components.find_mut(node.index() as u32)))
                .sum();
            unreachable += targets.len() - reachable;
            walks += usize::from(reachable != 0);
            walk_targets(
                graph,
                references,
                &targets,
                reachable,
                &mut scratch,
                |slot, cluster, d| {
                    distances[slot].push((d, cluster));
                },
            );
        } else {
            for (cluster, reference) in references.iter().enumerate() {
                let root = components.find_mut(reference.index() as u32);
                let reachable = per_component.get(&root).copied().unwrap_or(0);
                unreachable += targets.len() - reachable;
                walks += usize::from(reachable != 0);
                walk_targets(
                    graph,
                    std::slice::from_ref(reference),
                    &targets,
                    reachable,
                    &mut scratch,
                    |slot, _, d| {
                        // At copy k, at most k-1 references are occupied by
                        // this genome. Keep its k closest (distance, order) pairs.
                        let nearest = &mut distances[slot];
                        if nearest.len() < limits[slot] {
                            nearest.push((d, cluster));
                        } else if nearest.peek().is_some_and(|&worst| (d, cluster) < worst) {
                            *nearest.peek_mut().unwrap() = (d, cluster);
                        }
                    },
                );
            }
        }
        let mut reference_contexts = vec![None; references.len()];
        for &(node, member) in &contexts {
            if member == reference_member {
                continue;
            }
            let mut best = distances[targets[&node]]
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
        for cluster in clusters {
            if cluster.len() > 1 {
                merge_node_in_creation_order(graph, &cluster, &mut next_order, true)?;
                for node in &cluster[1..] {
                    components.union(cluster[0].index() as u32, node.index() as u32);
                }
            }
        }
    }
    log::info!(
        "Paralog assignment: {walks} graph walks, {unreachable} unreachable targets skipped"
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

fn walk_targets(
    graph: &Graph<GeneNode, GeneEdge>,
    sources: &[NodeIndex],
    targets: &fxhash::HashMap<NodeIndex, usize>,
    mut remaining: usize,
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
        if let Some(&slot) = targets.get(&node) {
            found(slot, cluster, 0);
            remaining -= 1;
        }
    }
    let mut distance = 0;
    while remaining > 0 && !scratch.queue.is_empty() {
        distance += 1;
        for _ in 0..scratch.queue.len() {
            let (node, cluster) = scratch.queue.pop_front().unwrap();
            for child in graph.neighbors(node) {
                let mark = &mut scratch.visited_generation[child.index()];
                if *mark != scratch.generation {
                    *mark = scratch.generation;
                    if let Some(&slot) = targets.get(&child) {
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
                let targets = selected
                    .iter()
                    .copied()
                    .enumerate()
                    .map(|(i, n)| (n, i))
                    .collect();
                let mut hits = vec![None; selected.len()];
                walk_targets(
                    &graph,
                    &sources,
                    &targets,
                    selected.len(),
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
        collapse_paralogs(&mut graph, &contexts)?;
        // x ties and takes a; y must take b despite being closer to a.
        // Unreachable z matches b's one-hop marker, not a's three-hop marker.
        let merged: BTreeMap<_, _> = graph
            .node_weights()
            .filter(|n| n.creation_order > 6)
            .map(|n| (n.creation_order, n.seq_ids.clone()))
            .collect();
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
