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

/// Compact read-only CSR representation of `FamilyIndex::close` with sorted
/// `u32` neighbor lists, avoiding SipHash probes and scattered heap tables on
/// the `split_gene_merge_allowed` hot path.
pub(crate) struct CloseCsr {
    offsets: Vec<usize>,
    data: Vec<u32>,
}

impl CloseCsr {
    pub(crate) fn from_index(index: &FamilyIndex) -> Result<Self> {
        if index.close.len() > u32::MAX as usize {
            bail!("Too many centroids for compact similarity CSR");
        }
        let rows: Vec<Vec<u32>> = index
            .close
            .par_iter()
            .map(|set| {
                let mut row: Vec<u32> = set.iter().map(|&v| v as u32).collect();
                row.sort_unstable();
                row
            })
            .collect();
        let total: usize = rows.iter().map(Vec::len).sum();
        let mut offsets = Vec::with_capacity(rows.len() + 1);
        let mut data = Vec::with_capacity(total);
        offsets.push(0);
        for row in rows {
            data.extend_from_slice(&row);
            offsets.push(data.len());
        }
        Ok(Self { offsets, data })
    }

    #[inline]
    pub(crate) fn row(&self, centroid: usize) -> &[u32] {
        &self.data[self.offsets[centroid]..self.offsets[centroid + 1]]
    }

    #[inline]
    pub(crate) fn contains(&self, first: usize, second: u32) -> bool {
        self.row(first).binary_search(&second).is_ok()
    }
}

#[derive(Default)]
pub(crate) struct ClusterScratch {
    first: Vec<u32>,
    touched: Vec<u32>,
    parent: Vec<u32>,
    sizes: Vec<u32>,
    groups: Vec<u32>,
}

/// Centroids with the same single owner always occur together in a local
/// search. Contract those keys, not whole connected components: paths via
/// a node outside the neighbourhood must not connect two local families.
pub(crate) struct FamilyLinks {
    keys: Vec<Vec<u32>>,
    links: Vec<Vec<u32>>,
}

impl FamilyLinks {
    pub(crate) fn new(graph: &Graph<GeneNode, GeneEdge>, index: &FamilyIndex) -> Result<Self> {
        if index.close.len() >= u32::MAX as usize {
            bail!("Too many centroids for compact family links");
        }
        let mut keys = vec![Vec::new(); graph.node_bound()];
        for node in graph.node_indices() {
            for name in &graph[node].centroid {
                let id = *index.centroid_to_index.get(name).with_context(|| {
                    format!("Missing centroid in family similarity index: {}", name)
                })?;
                if id >= index.close.len() {
                    bail!("Invalid family similarity index {id} for centroid {name}");
                }
                keys[node.index()].push(id as u32);
            }
        }
        let links = Self::project_usize(&mut keys, &index.close);
        Ok(Self { keys, links })
    }

    #[inline]
    pub(crate) fn key_count(&self) -> usize {
        self.links.len()
    }

    pub(crate) fn compact(&mut self) {
        self.links = Self::project_u32(&mut self.keys, &self.links);
    }

    fn remap_keys(nodes: &mut [Vec<u32>], row_count: usize) -> (Vec<u32>, Vec<Vec<u32>>) {
        let mut occurrences = vec![0u32; row_count];
        for &id in nodes.iter().flatten() {
            occurrences[id as usize] = occurrences[id as usize].saturating_add(1);
        }
        let mut remap = vec![u32::MAX; row_count];
        let mut links = Vec::new();
        for keys in nodes {
            let mut private = None;
            for id in keys.iter_mut() {
                let mapped = &mut remap[*id as usize];
                if *mapped == u32::MAX {
                    let mut allocate = || {
                        let next = links.len() as u32;
                        links.push(Vec::new());
                        next
                    };
                    *mapped = if occurrences[*id as usize] == 1 {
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
        (remap, links)
    }

    fn finish_links(mut links: Vec<Vec<u32>>) -> Vec<Vec<u32>> {
        links.par_iter_mut().for_each(|row| {
            row.sort_unstable();
            row.dedup();
            row.shrink_to_fit();
        });
        links
    }

    fn project_usize(nodes: &mut [Vec<u32>], rows: &[HashSet<usize>]) -> Vec<Vec<u32>> {
        let (remap, mut links) = Self::remap_keys(nodes, rows.len());
        for (old, row) in rows.iter().enumerate() {
            let from = remap[old];
            if from == u32::MAX {
                continue;
            }
            for &to in row {
                if let Some(&other) = remap.get(to) {
                    if other != u32::MAX && other != from {
                        // A link in either direction produces the same union.
                        links[from.min(other) as usize].push(from.max(other));
                    }
                }
            }
        }
        Self::finish_links(links)
    }

    fn project_u32(nodes: &mut [Vec<u32>], rows: &[Vec<u32>]) -> Vec<Vec<u32>> {
        let (remap, mut links) = Self::remap_keys(nodes, rows.len());
        for (old, row) in rows.iter().enumerate() {
            let from = remap[old];
            if from == u32::MAX {
                continue;
            }
            for &to in row {
                if let Some(&other) = remap.get(to as usize) {
                    if other != u32::MAX && other != from {
                        links[from.min(other) as usize].push(from.max(other));
                    }
                }
            }
        }
        Self::finish_links(links)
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
                scratch.add(key, position as u32);
            }
        }
        for &key in &scratch.touched {
            let row = &self.links[key as usize];
            if row.len() > scratch.touched.len().saturating_mul(16) {
                for &other in &scratch.touched {
                    if row.binary_search(&other).is_ok() {
                        join(
                            &mut scratch.parent,
                            scratch.first[key as usize],
                            scratch.first[other as usize],
                        );
                    }
                }
            } else {
                let first_key = scratch.first[key as usize];
                for &other in row {
                    let pos = scratch.first[other as usize];
                    if pos != u32::MAX {
                        join(&mut scratch.parent, first_key, pos);
                    }
                }
            }
        }
        scratch.finish(nodes, false)
    }

    /// Parallel clustering for a single large neighborhood (`nodes.len() >= 2048`).
    /// Union order cannot change the resulting equivalence classes, and
    /// `scratch.finish` emits groups and members in exact `nodes` input order.
    pub(crate) fn clusters_parallel(
        &self,
        nodes: &[NodeIndex],
        scratch: &mut ClusterScratch,
    ) -> Vec<Vec<NodeIndex>> {
        let threads = rayon::current_num_threads();
        if threads <= 1 || nodes.len() < 2048 {
            return self.clusters(nodes, scratch);
        }
        scratch.begin(self.links.len(), nodes.len());
        for (position, node) in nodes.iter().enumerate() {
            for &key in &self.keys[node.index()] {
                scratch.add(key, position as u32);
            }
        }
        let touched = &scratch.touched;
        if touched.len() < 1024 {
            for &key in touched {
                let row = &self.links[key as usize];
                if row.len() > touched.len().saturating_mul(16) {
                    for &other in touched {
                        if row.binary_search(&other).is_ok() {
                            join(
                                &mut scratch.parent,
                                scratch.first[key as usize],
                                scratch.first[other as usize],
                            );
                        }
                    }
                } else {
                    let first_key = scratch.first[key as usize];
                    for &other in row {
                        let pos = scratch.first[other as usize];
                        if pos != u32::MAX {
                            join(&mut scratch.parent, first_key, pos);
                        }
                    }
                }
            }
            return scratch.finish(nodes, false);
        }
        let first = &scratch.first;
        let base_parent = &scratch.parent;
        let n_chunks = (threads * 2).min(touched.len().div_ceil(256)).max(1);
        let chunk_size = touched.len().div_ceil(n_chunks);
        let locals: Vec<Vec<u32>> = touched
            .par_chunks(chunk_size)
            .map(|chunk| {
                let mut local = base_parent.clone();
                for &key in chunk {
                    let row = &self.links[key as usize];
                    if row.len() > touched.len().saturating_mul(16) {
                        let fk = first[key as usize];
                        for &other in touched {
                            if row.binary_search(&other).is_ok() {
                                join(&mut local, fk, first[other as usize]);
                            }
                        }
                    } else {
                        let fk = first[key as usize];
                        for &other in row {
                            let pos = first[other as usize];
                            if pos != u32::MAX {
                                join(&mut local, fk, pos);
                            }
                        }
                    }
                }
                local
            })
            .collect();
        for local in locals {
            for (pos, &p) in local.iter().enumerate() {
                if p != pos as u32 {
                    join(&mut scratch.parent, p, pos as u32);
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
        let dna_ambig: Vec<bool> = if dna {
            sequences
                .iter()
                .map(|s| s.bytes().any(|b| !matches!(b, b'A' | b'C' | b'G' | b'T')))
                .collect()
        } else {
            Vec::new()
        };
        let (prot_ambig, prot_hists): (Vec<bool>, Vec<[u16; 26]>) = if !dna {
            let mut ambig = Vec::with_capacity(sequences.len());
            let mut hists = Vec::with_capacity(sequences.len());
            for s in &sequences {
                let mut h = [0u16; 26];
                let mut is_ambig = false;
                for b in s.bytes() {
                    if b.is_ascii_uppercase() && !matches!(b, b'B' | b'X' | b'Z') {
                        let slot = &mut h[(b - b'A') as usize];
                        if *slot == u16::MAX {
                            is_ambig = true;
                        } else {
                            *slot += 1;
                        }
                    } else {
                        is_ambig = true;
                    }
                }
                ambig.push(is_ambig);
                hists.push(h);
            }
            (ambig, hists)
        } else {
            (Vec::new(), Vec::new())
        };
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
                        .map_init(Vec::<MyersBlock>::new, |scratch, (offset, &first)| {
                            let mut edges = Vec::new();
                            if offset + 1 == cluster.len() {
                                return edges;
                            }
                            if threshold == 0.0 {
                                for &second in &cluster[offset + 1..] {
                                    edges.push((first, second));
                                }
                                return edges;
                            }
                            let qseq = sequences[first];
                            let limit = threshold_distance(qseq.len(), threshold);
                            let query = FastQuery::new(qseq, dna, limit, dna && !dna_ambig[first]);
                            let min_shared = qseq.len().saturating_sub(limit);
                            for &second in &cluster[offset + 1..] {
                                let tseq = sequences[second];
                                if !dna && !prot_ambig[first] && !prot_ambig[second] {
                                    let qh = &prot_hists[first];
                                    let th = &prot_hists[second];
                                    let mut shared = 0usize;
                                    for i in 0..26 {
                                        shared += usize::from(qh[i].min(th[i]));
                                    }
                                    if shared < min_shared {
                                        continue;
                                    }
                                }
                                let t_unambig = dna && !dna_ambig[second];
                                if query.matches_within(tseq.as_bytes(), limit, t_unambig, scratch)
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
                scratch.add(index as u32, position as u32);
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
            let c_idx = centroid as usize;
            if self.close[c_idx].len() <= touched.len() {
                for &neighbor in &self.close[c_idx] {
                    if let Some(&other) = first.get(neighbor) {
                        if other != u32::MAX {
                            join(parent, first[c_idx], other);
                        }
                    }
                }
            } else {
                for &neighbor in touched.iter() {
                    let n_idx = neighbor as usize;
                    if self.close[c_idx].contains(&n_idx) {
                        join(parent, first[c_idx], first[n_idx]);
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
            self.first[id as usize] = u32::MAX;
        }
        self.first.resize(keys, u32::MAX);
        self.parent.clear();
        self.parent.extend(0..nodes as u32);
    }

    fn add(&mut self, key: u32, position: u32) {
        let k = key as usize;
        if self.first[k] == u32::MAX {
            self.first[k] = position;
            self.touched.push(key);
        } else {
            join(&mut self.parent, self.first[k], position);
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
            let r = root(parent, position as u32);
            parent[position] = r;
            sizes[r as usize] += 1;
        }
        let mut result = Vec::<Vec<NodeIndex>>::new();
        groups.clear();
        groups.resize(nodes.len(), u32::MAX);
        for (position, &node) in nodes.iter().enumerate() {
            let r = parent[position] as usize;
            if !include_singletons && sizes[r] == 1 {
                continue;
            }
            if groups[r] == u32::MAX {
                groups[r] = result.len() as u32;
                result.push(Vec::with_capacity(sizes[r] as usize));
            }
            result[groups[r] as usize].push(node);
        }
        result
    }
}

#[inline]
fn root(parent: &mut [u32], mut node: u32) -> u32 {
    while parent[node as usize] != node {
        let p = parent[node as usize];
        parent[node as usize] = parent[p as usize];
        node = parent[node as usize];
    }
    node
}

#[inline]
fn join(parent: &mut [u32], first: u32, second: u32) {
    let first = root(parent, first);
    let second = root(parent, second);
    parent[second as usize] = first;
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

fn threshold_distance(length: usize, threshold: f64) -> usize {
    let passes = |distance: usize| 1.0 - distance as f64 / length as f64 >= threshold;
    let (mut low, mut high) = (0, length / 2 + 1);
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

#[derive(Clone, Copy)]
struct MyersBlock {
    positive: u64,
    negative: u64,
    distance: usize,
}

struct BitMyers {
    slots: [u16; 256],
    masks: Box<[u64]>,
    blocks: usize,
    length: usize,
    last_shift: u32,
    last_boundary: u64,
    last_used: u64,
}

impl BitMyers {
    fn new(query: &[u8], dna: bool) -> Self {
        let length = query.len();
        let blocks = length.div_ceil(64).max(1);
        let mut slots = [0u16; 256];
        let mut slot_count = 1u16;
        let equivalents = |base: u8| -> &'static [u8] {
            if dna {
                match base {
                    b'A' | b'C' | b'G' | b'T' => b"N",
                    b'N' => b"ACGT",
                    _ => b"",
                }
            } else {
                match base {
                    b'X' => b"*ACBEDGFIHKMLNQPSRTWVYZ",
                    b'B' => b"DNX",
                    b'Z' => b"EQX",
                    b'D' | b'N' => b"BX",
                    b'E' | b'Q' => b"ZX",
                    b'*' | b'A' | b'C' | b'G' | b'F' | b'I' | b'H' | b'K' | b'M' | b'L'
                    | b'P' | b'S' | b'R' | b'T' | b'W' | b'V' | b'Y' => b"X",
                    _ => b"",
                }
            }
        };
        for &base in query {
            for &sym in std::iter::once(&base).chain(equivalents(base)) {
                let s = &mut slots[usize::from(sym)];
                if *s == 0 {
                    *s = slot_count;
                    slot_count += 1;
                }
            }
        }
        let mut masks = vec![0u64; usize::from(slot_count) * blocks].into_boxed_slice();
        for (i, &base) in query.iter().enumerate() {
            let bit = 1u64 << (i % 64);
            let blk = i / 64;
            for &sym in std::iter::once(&base).chain(equivalents(base)) {
                let s = usize::from(slots[usize::from(sym)]);
                masks[s * blocks + blk] |= bit;
            }
        }
        let last_width = (length - (blocks - 1) * 64).max(1);
        let last_shift = (last_width - 1) as u32;
        let last_boundary = 1u64 << last_shift;
        let last_used = (last_boundary << 1).wrapping_sub(1);
        Self {
            slots,
            masks,
            blocks,
            length,
            last_shift,
            last_boundary,
            last_used,
        }
    }

    #[inline(always)]
    fn matches_within(&self, target: &[u8], limit: usize, scratch: &mut Vec<MyersBlock>) -> bool {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("popcnt") {
            return unsafe { self.matches_within_popcnt(target, limit, scratch) };
        }
        self.matches_within_inner(target, limit, scratch)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    unsafe fn matches_within_popcnt(
        &self,
        target: &[u8],
        limit: usize,
        scratch: &mut Vec<MyersBlock>,
    ) -> bool {
        self.matches_within_inner(target, limit, scratch)
    }

    #[inline(always)]
    fn matches_within_inner(
        &self,
        target: &[u8],
        limit: usize,
        scratch: &mut Vec<MyersBlock>,
    ) -> bool {
        if self.length == 0 || limit >= self.length {
            return !target.is_empty() || self.length <= limit;
        }
        let blocks = self.blocks;
        if blocks == 1 {
            let mut pos = u64::MAX;
            let mut neg = 0u64;
            let mut dist = self.length;
            let shift = self.last_shift;
            for &base in target {
                let eq = self.masks[usize::from(self.slots[usize::from(base)])];
                let xv = eq | neg;
                let xh = ((eq & pos).wrapping_add(pos) ^ pos) | eq;
                let ph = neg | !(xh | pos);
                let mh = pos & xh;
                dist = dist
                    .wrapping_add(((ph >> shift) & 1) as usize)
                    .wrapping_sub(((mh >> shift) & 1) as usize);
                if dist <= limit {
                    return true;
                }
                let ph = ph << 1;
                let mh = mh << 1;
                pos = mh | !(xv | ph);
                neg = ph & xv;
            }
            return false;
        }
        scratch.clear();
        scratch.reserve(blocks);
        for b in 0..blocks {
            scratch.push(MyersBlock {
                positive: u64::MAX,
                negative: 0,
                distance: ((b + 1) * 64).min(self.length),
            });
        }
        let mut active = blocks;
        for &base in target {
            let offset = usize::from(self.slots[usize::from(base)]) * blocks;
            let eqs = &self.masks[offset..offset + blocks];
            let (mut pc, mut nc) = (0u64, 0u64);
            let full = active.min(blocks - 1);
            for (state, &eq) in scratch[..full].iter_mut().zip(eqs) {
                let xv = eq | state.negative;
                let eq_c = eq | nc;
                let xh = ((eq_c & state.positive).wrapping_add(state.positive) ^ state.positive) | eq_c;
                let ph = state.negative | !(xh | state.positive);
                let mh = state.positive & xh;
                let po = (ph >> 63) & 1;
                let no = (mh >> 63) & 1;
                state.distance = state.distance.wrapping_add(po as usize).wrapping_sub(no as usize);
                let ph = (ph << 1) | pc;
                let mh = (mh << 1) | nc;
                state.positive = mh | !(xv | ph);
                state.negative = ph & xv;
                pc = po;
                nc = no;
            }
            if active == blocks {
                let state = &mut scratch[full];
                let eq = eqs[full];
                let xv = eq | state.negative;
                let eq_c = eq | nc;
                let xh = ((eq_c & state.positive).wrapping_add(state.positive) ^ state.positive) | eq_c;
                let ph = state.negative | !(xh | state.positive);
                let mh = state.positive & xh;
                let po = (ph >> self.last_shift) & 1;
                let no = (mh >> self.last_shift) & 1;
                state.distance = state.distance.wrapping_add(po as usize).wrapping_sub(no as usize);
                if state.distance <= limit {
                    return true;
                }
                let ph = (ph << 1) | pc;
                let mh = (mh << 1) | nc;
                state.positive = mh | !(xv | ph);
                state.negative = ph & xv;
                pc = po;
                nc = no;
            }
            let carry = pc as i8 - nc as i8;
            if active < blocks
                && scratch[active - 1]
                    .distance
                    .wrapping_add_signed(-isize::from(carry))
                    <= limit
                && (eqs[active] & 1 != 0 || carry < 0)
            {
                let width = (self.length - active * 64).min(64);
                let mut st = MyersBlock {
                    positive: u64::MAX,
                    negative: 0,
                    distance: (scratch[active - 1].distance + width)
                        .wrapping_add_signed(-isize::from(carry)),
                };
                let eq = eqs[active];
                let boundary = if active + 1 == blocks {
                    self.last_boundary
                } else {
                    1u64 << 63
                };
                let xv = eq | st.negative;
                let eq_c = eq | u64::from(carry < 0);
                let xh = ((eq_c & st.positive).wrapping_add(st.positive) ^ st.positive) | eq_c;
                let mut ph = st.negative | !(xh | st.positive);
                let mut mh = st.positive & xh;
                let next_carry = i8::from(ph & boundary != 0) - i8::from(mh & boundary != 0);
                st.distance = st.distance.wrapping_add_signed(next_carry as isize);
                ph = (ph << 1) | u64::from(carry > 0);
                mh = (mh << 1) | u64::from(carry < 0);
                st.positive = mh | !(xv | ph);
                st.negative = ph & xv;
                scratch[active] = st;
                active += 1;
                if active == blocks && scratch[blocks - 1].distance <= limit {
                    return true;
                }
            }
            while active > 1 {
                let st = &scratch[active - 1];
                let used = if active == blocks {
                    self.last_used
                } else {
                    u64::MAX
                };
                if st.distance > limit + (st.positive & used).count_ones() as usize {
                    active -= 1;
                } else {
                    break;
                }
            }
        }
        false
    }
}

struct DnaTileFilter {
    bits: Box<[u64]>,
    required: usize,
}

impl DnaTileFilter {
    fn new(query: &[u8], limit: usize) -> Option<Self> {
        let min_span = query.len().saturating_sub(limit);
        let required = (min_span.saturating_sub(22) / 12).saturating_sub(limit);
        if required == 0 || query.len() < 12 {
            return None;
        }
        let words = (query.len() / 4).clamp(64, 512).next_power_of_two();
        let mut bits = vec![0u64; words].into_boxed_slice();
        let mask_idx = words - 1;
        for tile in query.windows(12) {
            let (slot, mask) = Self::key(tile, mask_idx);
            bits[slot] |= mask;
        }
        Some(Self { bits, required })
    }

    #[inline(always)]
    fn key(tile: &[u8], mask_idx: usize) -> (usize, u64) {
        let a = u64::from_le_bytes(tile[..8].try_into().unwrap());
        let b = u64::from_le_bytes(tile[4..].try_into().unwrap());
        let h = (a.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ b).wrapping_mul(0x517c_c1b7_2722_0a95);
        let mask = (1u64 << (h >> 58)) | (1u64 << ((h >> 52) & 63)) | (1u64 << ((h >> 46) & 63));
        ((h >> 32) as usize & mask_idx, mask)
    }

    #[inline]
    fn possible(&self, target: &[u8]) -> bool {
        let mask_idx = self.bits.len() - 1;
        let mut hits = 0usize;
        for tile in target.chunks_exact(12) {
            let (slot, mask) = Self::key(tile, mask_idx);
            if self.bits[slot] & mask == mask {
                hits += 1;
                if hits >= self.required {
                    return true;
                }
            }
        }
        false
    }
}

struct FastQuery {
    forward: BitMyers,
    reverse: Option<BitMyers>,
    fwd_tiles: Option<DnaTileFilter>,
    rev_tiles: Option<DnaTileFilter>,
    fwd_exact: Option<memchr::memmem::Finder<'static>>,
    rev_exact: Option<memchr::memmem::Finder<'static>>,
}

impl FastQuery {
    fn new(query: &str, dna: bool, limit: usize, unambig_dna: bool) -> Self {
        let qbytes = query.as_bytes();
        let rc = dna.then(|| crate::prokka::reverse_complement(query));
        let fwd_tiles = if unambig_dna && limit > 0 {
            DnaTileFilter::new(qbytes, limit)
        } else {
            None
        };
        let rev_tiles = if unambig_dna && limit > 0 {
            rc.as_deref().and_then(|r| DnaTileFilter::new(r.as_bytes(), limit))
        } else {
            None
        };
        let fwd_exact = (limit == 0 && unambig_dna)
            .then(|| memchr::memmem::Finder::new(qbytes).into_owned());
        let rev_exact = (limit == 0 && unambig_dna)
            .then(|| rc.as_deref().map(|r| memchr::memmem::Finder::new(r.as_bytes()).into_owned()))
            .flatten();
        Self {
            forward: BitMyers::new(qbytes, dna),
            reverse: rc.as_deref().map(|r| BitMyers::new(r.as_bytes(), dna)),
            fwd_tiles,
            rev_tiles,
            fwd_exact,
            rev_exact,
        }
    }

    #[inline]
    fn matches_within(
        &self,
        target: &[u8],
        limit: usize,
        unambig_dna: bool,
        scratch: &mut Vec<MyersBlock>,
    ) -> bool {
        if unambig_dna {
            if let Some(finder) = &self.fwd_exact {
                if finder.find(target).is_some() {
                    return true;
                }
                if let Some(rfinder) = &self.rev_exact {
                    return rfinder.find(target).is_some();
                }
                return false;
            }
        }
        let fwd_ok = !unambig_dna
            || self
                .fwd_tiles
                .as_ref()
                .map_or(true, |t| t.possible(target));
        if fwd_ok && self.forward.matches_within(target, limit, scratch) {
            return true;
        }
        if let Some(reverse) = &self.reverse {
            let rev_ok = !unambig_dna
                || self
                    .rev_tiles
                    .as_ref()
                    .map_or(true, |t| t.possible(target));
            if rev_ok && reverse.matches_within(target, limit, scratch) {
                return true;
            }
        }
        false
    }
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

    #[test]
    fn fast_query_matches_prepared_query_exactly() {
        let mut seed = 0x1234_5678_9abc_def0u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            seed
        };
        for &(dna, thresh, alphabet) in &[
            (true, 0.98, &b"ACGT"[..]),
            (false, 0.70, &b"ACDEFGHIKLMNPQRSTVWY"[..]),
        ] {
            let builder = equality_builder(dna);
            for len in [50usize, 100, 300, 900] {
                let mut q = vec![0u8; len];
                for b in &mut q { *b = alphabet[(next() >> 32) as usize % alphabet.len()]; }
                let qs = std::str::from_utf8(&q).unwrap();
                let pq = PreparedQuery::new(qs, dna, &builder);
                let limit = pq.threshold_distance(thresh);
                let fq = FastQuery::new(qs, dna, limit, dna);
                let mut scratch = Vec::new();
                for edits in [0usize, 1, limit.saturating_sub(1), limit, limit + 1, limit + 5] {
                    let mut target = q.clone();
                    for _ in 0..edits {
                        let pos = (next() >> 32) as usize % target.len();
                        target[pos] = alphabet[(next() >> 32) as usize % alphabet.len()];
                    }
                    let ts = std::str::from_utf8(&target).unwrap();
                    let exp = pq.matches_with_limit(ts, limit);
                    let got = fq.matches_within(ts.as_bytes(), limit, dna, &mut scratch);
                    assert_eq!(got, exp, "dna={dna} len={len} limit={limit} edits={edits} tile_ok={:?}", fq.fwd_tiles.as_ref().map(|t| t.possible(ts.as_bytes())));
                }
            }
        }
    }

}
