//! Global candidate preclustering and sparse centroid similarity.

use crate::cdhit::{parse_cdhit_clusters, run_cluster, CdhitConfig};
use crate::network::{GeneEdge, GeneNode, Graph};
use anyhow::{bail, Context, Result};
use bio::pattern_matching::myers::{long::Myers, MyersBuilder};
use petgraph::graph::NodeIndex;
use petgraph::visit::NodeIndexable;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::{Duration, Instant};
use tempfile::TempDir;

pub struct FamilyIndex {
    pub centroid_to_index: HashMap<String, usize>,
    pub close: Vec<HashSet<usize>>,
}

#[derive(Default)]
pub(crate) struct ClusterScratch {
    first: Vec<usize>,
    touched: Vec<usize>,
    parent: Vec<usize>,
    sizes: Vec<usize>,
    groups: Vec<usize>,
}

/// Centroids with the same single owner always occur together in a local
/// search. Contract those keys, not whole connected components: paths via
/// a node outside the neighbourhood must not connect two local families.
pub(crate) struct FamilyLinks {
    keys: Vec<Vec<usize>>,
    links: Vec<Vec<usize>>,
}

impl FamilyLinks {
    pub(crate) fn new(graph: &Graph<GeneNode, GeneEdge>, index: &FamilyIndex) -> Result<Self> {
        let mut keys = vec![Vec::new(); graph.node_bound()];
        for node in graph.node_indices() {
            for name in &graph[node].centroid {
                let id = *index.centroid_to_index.get(name).with_context(|| {
                    format!("Missing centroid in family similarity index: {}", name)
                })?;
                if id >= index.close.len() {
                    bail!("Invalid family similarity index {id} for centroid {name}");
                }
                keys[node.index()].push(id);
            }
        }
        let links = Self::project(&mut keys, &index.close);
        Ok(Self { keys, links })
    }

    pub(crate) fn compact(&mut self) {
        self.links = Self::project(&mut self.keys, &self.links);
    }

    fn project<'a, R>(nodes: &mut [Vec<usize>], rows: &'a [R]) -> Vec<Vec<usize>>
    where
        &'a R: IntoIterator<Item = &'a usize>,
    {
        let mut occurrences = vec![0usize; rows.len()];
        for &id in nodes.iter().flatten() {
            occurrences[id] += 1;
        }
        let mut remap = vec![usize::MAX; rows.len()];
        let mut links = Vec::new();
        for keys in nodes {
            let mut private = None;
            for id in keys.iter_mut() {
                let mapped = &mut remap[*id];
                if *mapped == usize::MAX {
                    let mut allocate = || {
                        links.push(Vec::new());
                        links.len() - 1
                    };
                    *mapped = if occurrences[*id] == 1 {
                        *private.get_or_insert_with(allocate)
                    } else {
                        allocate()
                    };
                }
                *id = *mapped;
            }
            keys.sort_unstable();
            keys.dedup();
        }
        for (old, row) in rows.iter().enumerate() {
            let from = remap[old];
            if from == usize::MAX {
                continue;
            }
            for &to in row {
                if let Some(&other) = remap.get(to) {
                    if other != usize::MAX && other != from {
                        // A link in either direction produces the same union.
                        links[from.min(other)].push(from.max(other));
                    }
                }
            }
        }
        links.par_iter_mut().for_each(|row| {
            row.sort_unstable();
            row.dedup();
            row.shrink_to_fit();
        });
        links
    }

    pub(crate) fn merge(&mut self, cluster: &[NodeIndex], merged: NodeIndex) {
        let mut keys = Vec::new();
        for node in cluster {
            keys.extend(std::mem::take(&mut self.keys[node.index()]));
        }
        keys.sort_unstable();
        keys.dedup();
        if merged.index() >= self.keys.len() {
            self.keys.resize_with(merged.index() + 1, Vec::new);
        }
        self.keys[merged.index()] = keys;
    }

    pub(crate) fn clusters(
        &self,
        nodes: &[NodeIndex],
        scratch: &mut ClusterScratch,
    ) -> Vec<Vec<NodeIndex>> {
        scratch.begin(self.links.len(), nodes.len());
        for (position, node) in nodes.iter().enumerate() {
            for &key in &self.keys[node.index()] {
                scratch.add(key, position);
            }
        }
        for &key in &scratch.touched {
            let row = &self.links[key];
            if row.len() > scratch.touched.len().saturating_mul(16) {
                for &other in &scratch.touched {
                    if row.binary_search(&other).is_ok() {
                        join(
                            &mut scratch.parent,
                            scratch.first[key],
                            scratch.first[other],
                        );
                    }
                }
            } else {
                for &other in row {
                    let pos = scratch.first[other];
                    if pos != usize::MAX {
                        join(&mut scratch.parent, scratch.first[key], pos);
                    }
                }
            }
        }
        scratch.finish(nodes, false)
    }
}

impl FamilyIndex {
    pub fn build(
        graph: &Graph<GeneNode, GeneEdge>,
        outdir: &str,
        threshold: f64,
        length_ratio: f64,
        threads: usize,
        dna: bool,
    ) -> Result<Self> {
        if threads == 0 || !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
            bail!("Family clustering requires positive threads and an identity between 0 and 1");
        }
        let started = Instant::now();
        let mut names = Vec::new();
        let mut sequences = Vec::new();
        let mut centroid_to_index = HashMap::new();
        for node in graph.node_weights() {
            let source = if dna { &node.dna } else { &node.protein };
            if source.len() < node.centroid.len() {
                bail!(
                    "Missing {} sequences for graph centroids",
                    if dna { "DNA" } else { "protein" }
                );
            }
            for (centroid, sequence) in node.centroid.iter().zip(source) {
                if centroid.is_empty() || sequence.is_empty() {
                    bail!("Empty centroid or sequence encountered in the pangenome graph");
                }
                if let Some(&index) = centroid_to_index.get(centroid) {
                    sequences[index] = sequence.as_str();
                } else {
                    centroid_to_index.insert(centroid.clone(), names.len());
                    names.push(centroid.as_str());
                    sequences.push(sequence.as_str());
                }
            }
        }
        if names.is_empty() {
            return Ok(Self {
                centroid_to_index,
                close: Vec::new(),
            });
        }

        let temp = TempDir::new_in(outdir)?;
        let input = temp.path().join("centroids.fasta");
        let mut writer = BufWriter::new(File::create(&input)?);
        for (name, sequence) in names.iter().zip(&sequences) {
            writeln!(writer, ">{}\n{}", name, sequence)?;
        }
        writer.flush()?;
        drop(writer);
        let thresholds: &[f64] = if dna {
            &[0.99, 0.98, 0.95, 0.9]
        } else {
            &[0.99, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5]
        };
        let mut clusters: Vec<Vec<usize>> = (0..names.len()).map(|index| vec![index]).collect();
        let mut current_input = input;
        let mut external = Duration::ZERO;
        for (iteration, &identity) in thresholds.iter().enumerate() {
            let output = temp.path().join(format!("pass_{}.fasta", iteration));
            let pass_started = Instant::now();
            run_cluster(
                path_string(&current_input)?,
                path_string(&output)?,
                &CdhitConfig {
                    identity,
                    length_ratio,
                    threads,
                    dna,
                    accurate: !dna,
                    quiet: true,
                },
            )?;
            external += pass_started.elapsed();
            let parsed = parse_cdhit_clusters(&format!("{}.clstr", path_string(&output)?))?;
            let mut representative_to_cluster = HashMap::new();
            for (cluster, members) in parsed {
                for member in members {
                    representative_to_cluster.insert(member, cluster.clone());
                }
            }
            let mut combined: BTreeMap<String, Vec<usize>> = BTreeMap::new();
            for cluster in clusters {
                let representative_cluster = cluster
                    .iter()
                    .rev()
                    .find_map(|&index| representative_to_cluster.get(names[index]))
                    .context("CD-HIT lost a cluster representative during global preclustering")?;
                combined
                    .entry(representative_cluster.clone())
                    .or_default()
                    .extend(cluster);
            }
            clusters = combined.into_values().collect();
            current_input = output;
        }

        let pairs_started = Instant::now();
        for cluster in &mut clusters {
            cluster.sort_by_key(|&index| sequences[index].len());
        }
        let pair_count: usize = clusters
            .iter()
            .map(|cluster| cluster.len() * cluster.len().saturating_sub(1) / 2)
            .sum();
        let builder = equality_builder(dna);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        let accepted: Vec<Vec<(usize, usize)>> = pool.install(|| {
            clusters
                .par_iter()
                .map(|cluster| {
                    cluster
                        .par_iter()
                        .enumerate()
                        .map(|(offset, &first)| {
                            let mut edges = Vec::new();
                            if offset + 1 == cluster.len() {
                                return edges;
                            }
                            let query = PreparedQuery::new(sequences[first], dna, &builder);
                            let limit = query.threshold_distance(threshold);
                            for &second in &cluster[offset + 1..] {
                                if threshold == 0.0
                                    || query.matches_with_limit(sequences[second], limit)
                                {
                                    edges.push((first, second));
                                }
                            }
                            edges
                        })
                        .collect::<Vec<_>>()
                        .into_iter()
                        .flatten()
                        .collect()
                })
                .collect()
        });
        let mut close = vec![HashSet::new(); names.len()];
        let mut accepted_count = 0;
        for (first, second) in accepted.into_iter().flatten() {
            close[first].insert(second);
            close[second].insert(first);
            accepted_count += 1;
        }
        log::info!(
            "Global {} similarity: {} centroids, {} candidate pairs, {} accepted pairs, {} threads, {:.3}s",
            if dna { "DNA" } else { "protein" }, names.len(), pair_count, accepted_count, threads,
            started.elapsed().as_secs_f64()
        );
        log::info!(
            "Index breakdown: external CD-HIT {:.3}s; pair checks and adjacency {:.3}s",
            external.as_secs_f64(),
            pairs_started.elapsed().as_secs_f64()
        );
        Ok(Self {
            centroid_to_index,
            close,
        })
    }

    pub fn clusters(
        &self,
        graph: &Graph<GeneNode, GeneEdge>,
        nodes: &[NodeIndex],
    ) -> Result<Vec<Vec<NodeIndex>>> {
        let mut scratch = ClusterScratch::default();
        scratch.begin(self.close.len(), nodes.len());
        for (position, &node) in nodes.iter().enumerate() {
            for centroid in &graph[node].centroid {
                let index = *self.centroid_to_index.get(centroid).with_context(|| {
                    format!("Missing centroid in family similarity index: {}", centroid)
                })?;
                scratch.add(index, position);
            }
        }
        // Union order can change the root, not the partition. Emit components
        // and their members in input order below, never in root order.
        let ClusterScratch {
            first,
            touched,
            parent,
            ..
        } = &mut scratch;
        for &centroid in touched.iter() {
            if self.close[centroid].len() <= touched.len() {
                for &neighbor in &self.close[centroid] {
                    if let Some(&other) = first.get(neighbor) {
                        if other != usize::MAX {
                            join(parent, first[centroid], other);
                        }
                    }
                }
            } else {
                for &neighbor in touched.iter() {
                    if self.close[centroid].contains(&neighbor) {
                        join(parent, first[centroid], first[neighbor]);
                    }
                }
            }
        }
        Ok(scratch.finish(nodes, true))
    }
}

impl ClusterScratch {
    fn begin(&mut self, keys: usize, nodes: usize) {
        for id in self.touched.drain(..) {
            self.first[id] = usize::MAX;
        }
        self.first.resize(keys, usize::MAX);
        self.parent.clear();
        self.parent.extend(0..nodes);
    }

    fn add(&mut self, key: usize, position: usize) {
        if self.first[key] == usize::MAX {
            self.first[key] = position;
            self.touched.push(key);
        } else {
            join(&mut self.parent, self.first[key], position);
        }
    }

    fn finish(&mut self, nodes: &[NodeIndex], include_singletons: bool) -> Vec<Vec<NodeIndex>> {
        let Self {
            parent,
            sizes,
            groups,
            ..
        } = self;
        sizes.clear();
        sizes.resize(nodes.len(), 0);
        for position in 0..nodes.len() {
            let r = root(parent, position);
            parent[position] = r;
            sizes[r] += 1;
        }
        let mut result = Vec::<Vec<NodeIndex>>::new();
        groups.clear();
        groups.resize(nodes.len(), usize::MAX);
        for (position, &node) in nodes.iter().enumerate() {
            let r = parent[position];
            if !include_singletons && sizes[r] == 1 {
                continue;
            }
            if groups[r] == usize::MAX {
                groups[r] = result.len();
                result.push(Vec::with_capacity(sizes[r]));
            }
            result[groups[r]].push(node);
        }
        result
    }
}

fn root(parent: &mut [usize], mut node: usize) -> usize {
    while parent[node] != node {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    node
}

fn join(parent: &mut [usize], first: usize, second: usize) {
    let first = root(parent, first);
    let second = root(parent, second);
    parent[second] = first;
}

fn path_string(path: &Path) -> Result<&str> {
    path.to_str().context("CD-HIT requires a UTF-8 path")
}

pub fn reference_identity(first: &str, second: &str, dna: bool) -> f64 {
    let (query, target) = if first.len() > second.len() {
        (second, first)
    } else {
        (first, second)
    };
    if query.is_empty() || target.is_empty() {
        return 0.0;
    }
    let builder = equality_builder(dna);
    PreparedQuery::new(query, dna, &builder).identity(target)
}

struct PreparedQuery {
    forward: Myers<u64>,
    reverse: Option<Myers<u64>>,
    length: usize,
}

impl PreparedQuery {
    fn new(query: &str, dna: bool, builder: &MyersBuilder) -> Self {
        Self {
            forward: builder.build_long_64(query.as_bytes()),
            reverse: dna.then(|| {
                builder.build_long_64(crate::prokka::reverse_complement(query).as_bytes())
            }),
            length: query.len(),
        }
    }

    fn identity(&self, target: &str) -> f64 {
        let score = |matcher: &Myers<u64>| {
            matcher
                .find_all_end(target.as_bytes(), self.length / 2)
                .map(|(_, distance)| 1.0 - distance as f64 / self.length as f64)
                .fold(0.0, f64::max)
        };
        let forward = score(&self.forward);
        if forward == 1.0 {
            return forward;
        }
        self.reverse
            .as_ref()
            .map_or(forward, |reverse| forward.max(score(reverse)))
    }

    fn threshold_distance(&self, threshold: f64) -> usize {
        let passes = |distance: usize| 1.0 - distance as f64 / self.length as f64 >= threshold;
        let (mut low, mut high) = (0, self.length / 2 + 1);
        while low < high {
            let mid = low + (high - low) / 2;
            if passes(mid) {
                low = mid + 1;
            } else {
                high = mid;
            }
        }
        low - 1
    }

    fn matches_with_limit(&self, target: &str, limit: usize) -> bool {
        self.forward
            .find_all_end(target.as_bytes(), limit)
            .next()
            .is_some()
            || self.reverse.as_ref().is_some_and(|reverse| {
                reverse
                    .find_all_end(target.as_bytes(), limit)
                    .next()
                    .is_some()
            })
    }
}

fn equality_builder(dna: bool) -> MyersBuilder {
    let pairs: Vec<(u8, u8)> = if dna {
        b"ACGT".iter().map(|&base| (base, b'N')).collect()
    } else {
        b"*ACBEDGFIHKMLNQPSRTWVYXZ"
            .iter()
            .map(|&base| (base, b'X'))
            .chain([(b'D', b'B'), (b'N', b'B'), (b'E', b'Z'), (b'Q', b'Z')])
            .collect()
    };
    let mut equalities: HashMap<u8, Vec<u8>> = HashMap::new();
    for (first, second) in pairs {
        equalities.entry(first).or_default().push(second);
        equalities.entry(second).or_default().push(first);
    }
    let mut builder = MyersBuilder::new();
    for (base, equivalents) in equalities {
        builder.ambig(base, equivalents);
    }
    builder
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identity_uses_shorter_sequence_and_ambiguities() {
        assert_eq!(reference_identity("ABC", "ZZABCZZ", false), 1.0);
        assert_eq!(reference_identity("DNEQ", "BBZZ", false), 1.0);
        assert_eq!(reference_identity("AAAA", "XXXX", false), 1.0);
        assert_eq!(reference_identity("ACGT", "NNNN", true), 1.0);
        assert_eq!(reference_identity("AAAA", "TTTT", true), 1.0);
        assert_eq!(reference_identity("AAAA", "TTTT", false), 0.0);
    }

    #[test]
    fn prepared_query_reuse_preserves_independent_target_scores() {
        for dna in [false, true] {
            let builder = equality_builder(dna);
            let query = PreparedQuery::new("ACGT", dna, &builder);
            for target in ["ACGT", "TTTTTT", "ACGTTT", "XXXX", "NNNN", "ACGT"] {
                assert_eq!(
                    query.identity(target),
                    reference_identity("ACGT", target, dna)
                );
            }
        }
    }

    #[test]
    fn bounded_threshold_matches_full_identity_at_boundaries() {
        for dna in [false, true] {
            let builder = equality_builder(dna);
            for query in ["A", "ACGT", "DNEQ", "ACGTACGT", "NNNN"] {
                let prepared = PreparedQuery::new(query, dna, &builder);
                for target in ["A", "ACGT", "TTTT", "BBZZ", "ACGTACGA", "NNNN", "XXXX", ""] {
                    let identity = prepared.identity(target);
                    for threshold in [
                        0.0,
                        0.25,
                        0.5,
                        0.75,
                        0.9,
                        1.0,
                        identity,
                        (identity + f64::EPSILON).min(1.0),
                    ] {
                        assert_eq!(
                            threshold == 0.0
                                || prepared.matches_with_limit(
                                    target,
                                    prepared.threshold_distance(threshold)
                                ),
                            identity >= threshold,
                            "dna={dna} query={query} target={target} threshold={threshold}"
                        );
                    }
                    for dna in [false, true] {
                        let builder = equality_builder(dna);
                        for length in [63, 64, 65, 127, 128, 129] {
                            let query: String = (0..length)
                                .map(|i| "ACGT".as_bytes()[(i * 3 + i / 7) % 4] as char)
                                .collect();
                            let prepared = PreparedQuery::new(&query, dna, &builder);
                            let mut target = query.clone().into_bytes();
                            for position in (3..length).step_by(9) {
                                target[position] = b'N';
                            }
                            let target = String::from_utf8(target).unwrap();
                            let identity = prepared.identity(&target);
                            for threshold in [
                                0.0,
                                0.5,
                                0.9,
                                1.0,
                                identity,
                                (identity + f64::EPSILON).min(1.0),
                            ] {
                                assert_eq!(
                                    threshold == 0.0
                                        || prepared.matches_with_limit(
                                            &target,
                                            prepared.threshold_distance(threshold)
                                        ),
                                    identity >= threshold,
                                    "dna={dna} length={length} threshold={threshold}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn sparse_clustering_connects_all_centroids_of_merged_nodes() {
        let mut graph = Graph::default();
        let first = graph.add_node(GeneNode {
            centroid: vec!["a".into(), "b".into()],
            ..Default::default()
        });
        let second = graph.add_node(GeneNode {
            centroid: vec!["c".into()],
            ..Default::default()
        });
        let third = graph.add_node(GeneNode {
            centroid: vec!["d".into()],
            ..Default::default()
        });
        let index = FamilyIndex {
            centroid_to_index: ["a", "b", "c", "d"]
                .iter()
                .enumerate()
                .map(|(index, name)| (name.to_string(), index))
                .collect(),
            close: vec![
                HashSet::new(),
                HashSet::from([2]),
                HashSet::from([1]),
                HashSet::new(),
            ],
        };
        assert_eq!(
            index.clusters(&graph, &[first, second, third]).unwrap(),
            vec![vec![first, second], vec![third]]
        );
    }

    #[test]
    fn projected_links_match_induced_components_before_and_after_slot_reuse() -> Result<()> {
        let mut graph = Graph::default();
        let mut nodes = Vec::new();
        for names in ["ab", "bc", "de", "f", "gh", "i"] {
            nodes.push(graph.add_node(GeneNode {
                centroid: names.chars().map(|c| c.to_string()).collect(),
                ..Default::default()
            }));
        }
        let mut index = FamilyIndex {
            centroid_to_index: ('a'..='i')
                .enumerate()
                .map(|(i, c)| (c.to_string(), i))
                .collect(),
            close: vec![HashSet::new(); 9],
        };
        for (from, to) in [(0, 2), (3, 0), (4, 5), (5, 6), (7, 6), (8, 1), (8, 3)] {
            index.close[from].insert(to);
        }
        let mut links = FamilyLinks::new(&graph, &index)?;
        let mut scratch = ClusterScratch::default();
        for step in 0..=2 {
            for compact in [false, true] {
                if compact {
                    links.compact();
                }
                for mask in 0..(1 << nodes.len()) {
                    let local: Vec<_> = nodes
                        .iter()
                        .rev()
                        .enumerate()
                        .filter(|(i, _)| mask & (1 << i) != 0)
                        .map(|(_, &node)| node)
                        .collect();
                    let mut expected = index.clusters(&graph, &local)?;
                    expected.retain(|group| group.len() > 1);
                    assert_eq!(links.clusters(&local, &mut scratch), expected);
                }
            }
            if step < 2 {
                let pair = [nodes.remove(0), nodes.remove(0)];
                let centroid = pair
                    .iter()
                    .flat_map(|&n| graph[n].centroid.clone())
                    .collect();
                let merged = graph.add_node(GeneNode {
                    centroid,
                    ..Default::default()
                });
                for node in pair {
                    graph.remove_node(node);
                }
                nodes.push(merged);
                links.merge(&pair, merged);
            }
        }
        Ok(())
    }

    #[test]
    fn clustering_ignores_nonlocal_neighbours_and_keeps_node_order() {
        let mut graph = Graph::default();
        let a = graph.add_node(GeneNode {
            centroid: vec!["a".into()],
            ..Default::default()
        });
        let b = graph.add_node(GeneNode {
            centroid: vec!["b".into()],
            ..Default::default()
        });
        let c = graph.add_node(GeneNode {
            centroid: vec!["c".into()],
            ..Default::default()
        });
        let mut close = vec![HashSet::new(); 20];
        close[0].extend(1..20);
        close[1].insert(0);
        let mut index = FamilyIndex {
            centroid_to_index: HashMap::from([("a".into(), 0), ("b".into(), 1), ("c".into(), 2)]),
            close,
        };
        assert_eq!(
            index.clusters(&graph, &[c, a, b]).unwrap(),
            vec![vec![c, a, b]]
        );
        index.close[0].remove(&2);
        assert_eq!(
            index.clusters(&graph, &[c, a, b]).unwrap(),
            vec![vec![c], vec![a, b]]
        );
        let links = FamilyLinks::new(&graph, &index).unwrap();
        let mut scratch = ClusterScratch::default();
        assert_eq!(links.clusters(&[c, a, b], &mut scratch), vec![vec![a, b]]);
        assert!(links.clusters(&[c, b], &mut scratch).is_empty());
    }
}
