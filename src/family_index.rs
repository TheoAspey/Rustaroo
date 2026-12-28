//! Global candidate preclustering and sparse centroid similarity.

use crate::cdhit::{parse_cdhit_clusters, run_cluster, CdhitConfig};
use crate::network::{GeneEdge, GeneNode, Graph};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use tempfile::TempDir;
use anyhow::{bail, Context, Result};
use bio::pattern_matching::myers::{long::Myers, MyersBuilder};
use petgraph::graph::NodeIndex;
use petgraph::visit::NodeIndexable;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::time::Instant;

pub struct FamilyIndex {
    pub centroid_to_index: HashMap<String, usize>,
    pub close: Vec<HashSet<usize>>,
    pub(crate) close_csr: Option<CloseCsr>,
}

impl FamilyIndex {
    pub fn from_close_sets(
        centroid_to_index: HashMap<String, usize>,
        close: Vec<HashSet<usize>>,
    ) -> Self {
        Self {
            centroid_to_index,
            close,
            close_csr: None,
        }
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.close_csr.as_ref().map_or(self.close.len(), CloseCsr::len)
    }

    #[inline]
    pub(crate) fn is_close(&self, first: usize, second: usize) -> bool {
        if let Some(csr) = &self.close_csr {
            u32::try_from(second).map_or(false, |s| csr.contains(first, s))
        } else {
            self.close[first].contains(&second)
        }
    }
}

/// Compact read-only CSR representation of `FamilyIndex::close` with sorted
/// `u32` neighbor lists, avoiding SipHash probes and scattered heap tables on
/// the `split_gene_merge_allowed` hot path.
#[derive(Clone)]
pub(crate) struct CloseCsr {
    offsets: Vec<usize>,
    data: Vec<u32>,
}

impl CloseCsr {
    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    pub(crate) fn from_pairs(n: usize, accepted: &[Vec<(usize, usize)>]) -> Result<(Self, usize)> {
        if n > u32::MAX as usize {
            bail!("Too many centroids for compact similarity CSR");
        }
        let mut counts = vec![0usize; n];
        let mut accepted_count = 0usize;
        for chunk in accepted {
            accepted_count += chunk.len();
            for &(a, b) in chunk {
                counts[a] += 1;
                counts[b] += 1;
            }
        }
        let mut offsets = Vec::with_capacity(n + 1);
        offsets.push(0);
        let mut sum = 0usize;
        for &c in &counts {
            sum += c;
            offsets.push(sum);
        }
        let mut data = vec![0u32; sum];
        let mut cursor = offsets[..n].to_vec();
        for chunk in accepted {
            for &(a, b) in chunk {
                let pa = &mut cursor[a];
                data[*pa] = b as u32;
                *pa += 1;
                let pb = &mut cursor[b];
                data[*pb] = a as u32;
                *pb += 1;
            }
        }
        drop(cursor);
        drop(counts);
        // Sort each row in parallel (pairs are already unique per cluster, dedup just in case)
        let mut needs_dedup = false;
        for i in 0..n {
            let row = &mut data[offsets[i]..offsets[i + 1]];
            if row.len() > 1 {
                row.sort_unstable();
                if row.windows(2).any(|w| w[0] == w[1]) {
                    needs_dedup = true;
                }
            }
        }
        if needs_dedup {
            let mut new_offsets = Vec::with_capacity(n + 1);
            let mut new_data = Vec::with_capacity(data.len());
            new_offsets.push(0);
            for i in 0..n {
                let row = &data[offsets[i]..offsets[i + 1]];
                let mut prev = u32::MAX;
                for &v in row {
                    if v != prev {
                        new_data.push(v);
                        prev = v;
                    }
                }
                new_offsets.push(new_data.len());
            }
            return Ok((Self { offsets: new_offsets, data: new_data }, accepted_count));
        }
        Ok((Self { offsets, data }, accepted_count))
    }

    pub(crate) fn from_index(index: &FamilyIndex) -> Result<Self> {
        if let Some(csr) = &index.close_csr {
            return Ok(csr.clone());
        }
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
        let index_len = index.len();
        if index_len >= u32::MAX as usize {
            bail!("Too many centroids for compact family links");
        }
        let mut keys = vec![Vec::new(); graph.node_bound()];
        for node in graph.node_indices() {
            for name in &graph[node].centroid {
                let id = *index.centroid_to_index.get(name).with_context(|| {
                    format!("Missing centroid in family similarity index: {}", name)
                })?;
                if id >= index_len {
                    bail!("Invalid family similarity index {id} for centroid {name}");
                }
                keys[node.index()].push(id as u32);
            }
        }
        let links = if let Some(csr) = &index.close_csr {
            Self::project_csr(&mut keys, csr)
        } else {
            Self::project_usize(&mut keys, &index.close)
        };
        Ok(Self { keys, links })
    }

    fn project_csr(nodes: &mut [Vec<u32>], csr: &CloseCsr) -> Vec<Vec<u32>> {
        let (remap, mut links) = Self::remap_keys(nodes, csr.len());
        for (old, &new) in remap.iter().enumerate() {
            if new == u32::MAX {
                continue;
            }
            let target = &mut links[new as usize];
            for &neighbor in csr.row(old) {
                let mapped = remap[neighbor as usize];
                if mapped != u32::MAX && mapped != new {
                    target.push(mapped);
                }
            }
        }
        for row in &mut links {
            row.sort_unstable();
            row.dedup();
        }
        links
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

#[inline(always)]
fn mix32(mut x: u32) -> u32 {
    x ^= x >> 16;
    x = x.wrapping_mul(0x85eb_ca6b);
    x ^= x >> 13;
    x = x.wrapping_mul(0xc2b2_ae35);
    x ^= x >> 16;
    x
}

#[inline(always)]
fn dna_base(b: u8) -> u32 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Extract unique canonical k-mer minimizers (window size w) from seq into out.
fn extract_dna_minimizers(seq: &[u8], k: usize, w: usize, out: &mut Vec<u32>) {
    out.clear();
    if seq.len() < k {
        return;
    }
    let mask = (1u32 << (2 * k)) - 1;
    let rev_shift = 2 * (k - 1);
    let mut fwd = 0u32;
    let mut rev = 0u32;
    let mut valid_run = 0usize;
    let mut win_h = [u32::MAX; 32];
    let mut win_c = [0u32; 32];
    let mut win_len = 0usize;
    let mut win_pos = 0usize;
    let mut last_emitted = u32::MAX;

    for &b in seq {
        let code = dna_base(b);
        if code >= 4 {
            valid_run = 0;
            win_len = 0;
            win_pos = 0;
            last_emitted = u32::MAX;
            continue;
        }
        fwd = ((fwd << 2) | code) & mask;
        rev = (rev >> 2) | ((code ^ 3) << rev_shift);
        valid_run += 1;
        if valid_run < k {
            continue;
        }
        let canon = fwd.min(rev);
        let h = mix32(canon);
        if w <= 1 {
            if canon != last_emitted {
                out.push(canon);
                last_emitted = canon;
            }
            continue;
        }
        win_h[win_pos] = h;
        win_c[win_pos] = canon;
        win_pos += 1;
        if win_pos == w {
            win_pos = 0;
        }
        if win_len < w {
            win_len += 1;
            if win_len < w {
                continue;
            }
        }
        let mut best_h = win_h[0];
        let mut best_c = win_c[0];
        for i in 1..w {
            if win_h[i] < best_h {
                best_h = win_h[i];
                best_c = win_c[i];
            }
        }
        if best_c != last_emitted {
            out.push(best_c);
            last_emitted = best_c;
        }
    }
    out.sort_unstable();
    out.dedup();
}

#[inline(always)]
fn aa_code(b: u8) -> u32 {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'D' => 2,
        b'E' => 3,
        b'F' => 4,
        b'G' => 5,
        b'H' => 6,
        b'I' => 7,
        b'K' => 8,
        b'L' => 9,
        b'M' => 10,
        b'N' => 11,
        b'P' => 12,
        b'Q' => 13,
        b'R' => 14,
        b'S' => 15,
        b'T' => 16,
        b'V' => 17,
        b'W' => 18,
        b'Y' => 19,
        _ => 20,
    }
}

fn extract_protein_kmers(seq: &[u8], k: usize, out: &mut Vec<u32>) {
    out.clear();
    if seq.len() < k {
        return;
    }
    let mod_base: u32 = match k {
        5 => 160_000,
        4 => 8_000,
        3 => 400,
        _ => 20, // k == 2
    };
    let mut code = 0u32;
    let mut run = 0usize;
    for &b in seq {
        let c = aa_code(b);
        if c >= 20 {
            code = 0;
            run = 0;
            continue;
        }
        code = (code % mod_base) * 20 + c;
        run += 1;
        if run >= k {
            out.push(code);
        }
    }
    out.sort_unstable();
    out.dedup();
}

enum RepIndex {
    DnaMap {
        k: usize,
        w: usize,
        postings: crate::reference::fxhash::HashMap<u32, Vec<u32>>,
    },
    DnaDirect {
        k: usize,
        w: usize,
        postings: Vec<Vec<u32>>,
    },
    Protein {
        k: usize,
        postings: Vec<Vec<u32>>,
    },
}

impl RepIndex {
    fn new(dna: bool, pre_threshold: f64) -> Self {
        if dna {
            if pre_threshold >= 0.975 {
                RepIndex::DnaMap {
                    k: 15,
                    w: 9,
                    postings: crate::reference::fxhash::HashMap::default(),
                }
            } else if pre_threshold >= 0.94 {
                RepIndex::DnaMap {
                    k: 13,
                    w: 5,
                    postings: crate::reference::fxhash::HashMap::default(),
                }
            } else {
                RepIndex::DnaMap {
                    k: 12,
                    w: 4,
                    postings: crate::reference::fxhash::HashMap::default(),
                }
            }
        } else {
            let k = if pre_threshold >= 0.75 { 5usize } else { 3usize };
            let num_buckets = match k { 5 => 3_200_000, 4 => 160_000, _ => 8_000 };
            RepIndex::Protein {
                k,
                postings: vec![Vec::new(); num_buckets],
            }
        }
    }

    fn extract(&self, seq: &[u8], out: &mut Vec<u32>) {
        match *self {
            RepIndex::DnaMap { k, w, .. } | RepIndex::DnaDirect { k, w, .. } => {
                extract_dna_minimizers(seq, k, w, out)
            }
            RepIndex::Protein { k, .. } => extract_protein_kmers(seq, k, out),
        }
    }

    fn insert_rep_keys(&mut self, rep_id: u32, keys: &[u32]) {
        match self {
            RepIndex::DnaMap { postings, .. } => {
                for &km in keys {
                    postings.entry(km).or_default().push(rep_id);
                }
            }
            RepIndex::DnaDirect { postings, .. } | RepIndex::Protein { postings, .. } => {
                for &km in keys {
                    postings[km as usize].push(rep_id);
                }
            }
        }
    }

    #[allow(dead_code)]
    fn insert_rep(&mut self, rep_id: u32, seq: &[u8], scratch: &mut Vec<u32>) {
        match self {
            RepIndex::DnaMap { k, w, postings } => {
                extract_dna_minimizers(seq, *k, *w, scratch);
                for &km in scratch.iter() {
                    postings.entry(km).or_default().push(rep_id);
                }
            }
            RepIndex::DnaDirect { k, w, postings } => {
                extract_dna_minimizers(seq, *k, *w, scratch);
                for &km in scratch.iter() {
                    postings[km as usize].push(rep_id);
                }
            }
            RepIndex::Protein { k, postings } => {
                extract_protein_kmers(seq, *k, scratch);
                for &km in scratch.iter() {
                    postings[km as usize].push(rep_id);
                }
            }
        }
    }

    #[inline]
    fn get(&self, key: u32) -> &[u32] {
        match self {
            RepIndex::DnaMap { postings, .. } => postings.get(&key).map_or(&[], Vec::as_slice),
            RepIndex::DnaDirect { postings, .. } | RepIndex::Protein { postings, .. } => {
                postings[key as usize].as_slice()
            }
        }
    }
}

/// CD-HIT-faithful banded semi-global edit-distance aligner (band width = 20, matching `-b 20`).
/// Aligns `query` globally against a substring of `target` restricted to diagonals
/// `d in [center_d - 20, center_d + 20]`. Returns `Some(best_dist)` if `best_dist <= limit`.
/// On DNA (`dna == true`), `N` does not match `A/C/G/T` (matching `cd-hit-est -mask NX`).
#[inline]
fn banded_semiglobal_dist(
    query: &[u8],
    target: &[u8],
    center_d: isize,
    limit: usize,
    dna: bool,
) -> Option<usize> {
    let band: isize = if dna { 20 } else { 40 };
    let w: usize = (2 * band + 1) as usize; // 41 for DNA, 81 for PROT
    const MAX_W: usize = 81;
    let qlen = query.len();
    let tlen = target.len();
    if qlen == 0 {
        return Some(0);
    }
    if limit >= qlen {
        return Some(0);
    }
    let lim = limit as u16;
    let inf = lim.saturating_add(2);
    let mut prev = [inf; MAX_W + 2];
    let mut curr = [inf; MAX_W + 2];

    // Free start position in target: dp[0][k] = 0 if 0 <= j <= tlen where j = center_d + k - BAND
    let mut any_valid = false;
    for k in 0..w {
        let j = center_d + (k as isize) - band;
        if j >= 0 && (j as usize) <= tlen {
            prev[k + 1] = 0;
            any_valid = true;
        }
    }
    if !any_valid {
        return None;
    }

    for i in 1..=qlen {
        let qb = query[i - 1];
        let q_masked = dna && (qb == b'N' || qb == b'n');
        let base_j = (i as isize) + center_d - band;
        curr[0] = inf;
        curr[w + 1] = inf;
        let mut row_min = inf;
        for k in 0..w {
            let j = base_j + (k as isize);
            let mut val = prev[k + 2].saturating_add(1); // insertion in query (gap in target)
            if j >= 1 && (j as usize) <= tlen {
                let tb = target[(j - 1) as usize];
                let sub = if !q_masked && qb == tb { 0u16 } else { 1u16 };
                let diag = prev[k + 1].saturating_add(sub);
                if diag < val {
                    val = diag;
                }
                let del = curr[k].saturating_add(1); // deletion in query (gap in target)
                if del < val {
                    val = del;
                }
            }
            curr[k + 1] = val;
            if val < row_min {
                row_min = val;
            }
        }
        if row_min > lim {
            return None;
        }
        std::mem::swap(&mut prev, &mut curr);
    }

    let mut best = inf;
    for k in 0..w {
        let j = (qlen as isize) + center_d + (k as isize) - band;
        if j >= 0 && (j as usize) <= tlen && prev[k + 1] < best {
            best = prev[k + 1];
        }
    }
    if best <= lim {
        Some(best as usize)
    } else {
        None
    }
}

/// Verify a BitMyers-accepted alignment under CD-HIT's `-b 20` band.
/// First tries the BitMyers end diagonal `end_pos - qlen` (hits >99% of true pairs
/// immediately). If that fails (e.g. an unbanded indel shifted `end_pos` away from
/// the true banded diagonal), finds the top mode diagonals using evenly-spaced probes
/// and evaluates `banded_semiglobal_dist` on them.
fn banded_verify(
    query: &[u8],
    target: &[u8],
    end_pos: usize,
    limit: usize,
    dna: bool,
) -> Option<usize> {
    let qlen = query.len();
    let tlen = target.len();
    let end_d = (end_pos as isize) - (qlen as isize);
    if let Some(bd) = banded_semiglobal_dist(query, target, end_d, limit, dna) {
        return Some(bd);
    }
    let probe_len: usize = if dna {
        if qlen >= 40 { 10 } else { 7 }
    } else if qlen >= 24 {
        4
    } else {
        3
    };
    if qlen < probe_len || tlen < probe_len {
        return None;
    }
    let num_probes: usize = if dna { 24 } else { 28 };
    let span = qlen - probe_len;
    let mut diags: [(isize, u16); 24] = [(0, 0); 24];
    let mut n_diags = 0usize;
    let mut collect_probes = |plen: usize, nprobes: usize, diags: &mut [(isize, u16); 24], n_diags: &mut usize| {
        let sp = qlen - plen;
        for p in 0..nprobes {
            let qpos = if nprobes > 1 { (p * sp) / (nprobes - 1) } else { 0 };
            let probe = &query[qpos..qpos + plen];
            if dna && probe.iter().any(|&b| b == b'N' || b == b'n') {
                continue;
            }
            let mut search_from = 0usize;
            let mut hits = 0usize;
            while search_from + plen <= tlen && hits < 8 {
                if let Some(rel) = memchr::memmem::find(&target[search_from..], probe) {
                    let tpos = search_from + rel;
                    let d = (tpos as isize) - (qpos as isize);
                    let mut merged = false;
                    for slot in &mut diags[..*n_diags] {
                        if (slot.0 - d).abs() <= 8 {
                            slot.1 = slot.1.saturating_add(1);
                            merged = true;
                            break;
                        }
                    }
                    if !merged && *n_diags < diags.len() {
                        diags[*n_diags] = (d, 1);
                        *n_diags += 1;
                    }
                    search_from = tpos + 1;
                    hits += 1;
                } else {
                    break;
                }
            }
        }
    };
    collect_probes(probe_len, num_probes, &mut diags, &mut n_diags);
    if !dna && n_diags == 0 && probe_len == 4 && qlen >= 12 {
        collect_probes(3, 32, &mut diags, &mut n_diags);
    }
    if n_diags == 0 {
        return None;
    }
    diags[..n_diags].sort_unstable_by(|a, b| b.1.cmp(&a.1));
    let mut best: Option<usize> = None;
    let mut cur_lim = limit;
    for &(d, _) in &diags[..n_diags.min(4)] {
        if d == end_d {
            continue;
        }
        if let Some(bd) = banded_semiglobal_dist(query, target, d, cur_lim, dna) {
            if dna {
                return Some(bd);
            }
            if best.map_or(true, |b| bd < b) {
                best = Some(bd);
                if bd == 0 {
                    return Some(0);
                }
                cur_lim = bd - 1;
            }
        }
    }
    best
}

/// Pure-Rust parallel greedy longest-first preclustering matching CD-HIT semantics:
/// - When `accurate == false` (DNA, CD-HIT-EST `-g 0`): picks the first matching
///   representative in longest-first (`rep_id` ascending) order.
/// - When `accurate == true` (Protein, CD-HIT `-g 1`): picks the highest-identity
///   (minimum edit distance) matching representative, breaking ties by smallest `rep_id`.
/// Uses bit-parallel Myers (`FastQuery`) as an exact lower-bound filter and verifies
/// accepted pairs with CD-HIT-faithful `-b 20` banded semi-global edit distance.
#[allow(clippy::too_many_arguments)]
fn greedy_precluster(
    sequences: &[&str],
    dna: bool,
    accurate: bool,
    dna_ambig: &[bool],
    prot_ambig: &[bool],
    prot_hists: &[[u16; 26]],
    pre_threshold: f64,
    length_ratio: f64,
    pool: &rayon::ThreadPool,
) -> Vec<Vec<usize>> {
    let n = sequences.len();
    if n <= 1 || pre_threshold == 0.0 {
        return vec![(0..n).collect()];
    }

    // Sort longest-to-shortest (deterministic tie-break by original index).
    let mut desc_order: Vec<usize> = (0..n).collect();
    desc_order.sort_unstable_by(|&a, &b| {
        sequences[b]
            .len()
            .cmp(&sequences[a].len())
            .then_with(|| a.cmp(&b))
    });

    const DNA_SHORT_LEN: usize = 300;
    const PROT_SHORT_LEN: usize = 100;
    let use_dna_short = dna && pre_threshold < 0.94 && sequences.iter().any(|s| s.len() < DNA_SHORT_LEN);
    let use_prot_short =
        !dna && pre_threshold < 0.65 && sequences.iter().any(|s| s.len() < PROT_SHORT_LEN);
    let short_cutoff: usize = if use_dna_short {
        DNA_SHORT_LEN
    } else if use_prot_short {
        PROT_SHORT_LEN
    } else {
        0
    };
    let max_short_rep_len: usize = if short_cutoff > 0 && length_ratio > 0.0 {
        ((short_cutoff - 1) as f64 / length_ratio).floor() as usize
    } else {
        usize::MAX
    };

    let mut index = RepIndex::new(dna, pre_threshold);
    let mut short_index: Vec<Vec<u32>> = Vec::new();
    let mut short_index_built = false;

    let all_keys: Vec<Vec<u32>> = pool.install(|| {
        (0..n)
            .into_par_iter()
            .map(|i| {
                let mut v = Vec::new();
                let bytes = sequences[i].as_bytes();
                if use_dna_short && bytes.len() < DNA_SHORT_LEN {
                    extract_dna_minimizers(bytes, 8, 1, &mut v);
                } else {
                    index.extract(bytes, &mut v);
                }
                v
            })
            .collect()
    });

    let mut reps: Vec<usize> = Vec::with_capacity(n / 2);
    let mut rep_clusters: Vec<Vec<usize>> = Vec::with_capacity(n / 2);
    let mut ambig_reps: Vec<u32> = Vec::new();

    #[inline]
    fn compute_min_hits(dna: bool, pre_threshold: f64, qlen: usize, num_keys: usize) -> u32 {
        if dna {
            if pre_threshold < 0.94 && qlen < DNA_SHORT_LEN {
                // Unwindowed canonical 8-mers (w=1) direct array for short genes (< 300 bp).
                let m: u32 = if qlen < 60 {
                    2
                } else if qlen < 120 {
                    if pre_threshold >= 0.94 { 8 } else { 5 }
                } else {
                    let denom = if pre_threshold >= 0.94 { 6 } else { 9 };
                    ((num_keys / denom) as u32).max(8)
                };
                return m.min(num_keys.max(1) as u32);
            }
            // Primary DNA minimizer index: k=13,w=5 for 0.99-0.95; k=12,w=4 for 0.90.
            let m: u32 = if pre_threshold >= 0.975 {
                ((num_keys / 16) as u32).clamp(2, 16)
            } else if pre_threshold >= 0.94 {
                ((num_keys / 24) as u32).clamp(2, 12)
            } else {
                ((num_keys / 32) as u32).clamp(2, 10)
            };
            m.min(num_keys.max(1) as u32)
        } else if pre_threshold >= 0.85 {
            if qlen < 30 { 1 } else { ((num_keys / 10) as u32).max(2) }
        } else if pre_threshold >= 0.75 {
            if qlen < 30 { 1 } else { ((num_keys / 18) as u32).max(2) }
        } else if pre_threshold >= 0.55 {
            if qlen < 45 { 1 } else if qlen < 150 { 2 } else { ((qlen / 55) as u32).clamp(2, 6) }
        } else {
            if qlen < 60 { 1 } else if qlen < 180 { 2 } else { ((qlen / 65) as u32).clamp(2, 5) }
        }
    }

    #[inline]
    fn check_cands(
        seq_idx: usize,
        initial_limit: usize,
        sequences: &[&str],
        dna: bool,
        accurate: bool,
        dna_ambig: &[bool],
        prot_ambig: &[bool],
        prot_hists: &[[u16; 26]],
        pre_threshold: f64,
        length_ratio: f64,
        reps: &[usize],
        cands: &mut Vec<(u32, u32)>,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<(usize, u32)> {
        if cands.is_empty() {
            return None;
        }
        let qseq = sequences[seq_idx];
        let qlen = qseq.len();
        let mut limit = initial_limit.min(threshold_distance(qlen, pre_threshold));
        let q_unambig_dna = dna && !dna_ambig[seq_idx];
        let q_unambig_prot = !dna && !prot_ambig[seq_idx];
        let max_tlen = if length_ratio > 0.0 {
            (qlen as f64 / length_ratio).floor() as usize
        } else {
            usize::MAX
        };

        if max_tlen < usize::MAX || q_unambig_prot {
            let min_shared = qlen.saturating_sub(limit);
            let qh = if q_unambig_prot {
                Some(&prot_hists[seq_idx])
            } else {
                None
            };
            cands.retain(|&(_, rid)| {
                let r_idx = reps[rid as usize];
                if sequences[r_idx].len() > max_tlen {
                    return false;
                }
                if let Some(qh) = qh {
                    if !prot_ambig[r_idx] {
                        let th = &prot_hists[r_idx];
                        let mut shared = 0usize;
                        for i in 0..26 {
                            shared += usize::from(qh[i].min(th[i]));
                        }
                        if shared < min_shared {
                            return false;
                        }
                    }
                }
                true
            });
            if cands.is_empty() {
                return None;
            }
        }

        let fq = FastQuery::new(qseq, dna, limit, q_unambig_dna);

        if accurate {
            let max_check = 64usize;
            if cands.len() > max_check {
                cands.select_nth_unstable_by(max_check, |a, b| {
                    b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                });
                cands.truncate(max_check);
            }
            cands.sort_unstable_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
            let top_hits = cands[0].0;
            let mut best: Option<(usize, u32)> = None;
            let mut non_match_checked = 0usize;
            for &(hits, rid) in cands.iter() {
                if best.is_none() && non_match_checked >= 24 && hits * 5 < top_hits {
                    break;
                }
                let r_idx = reps[rid as usize];
                let tseq = sequences[r_idx];
                if tseq.len() > max_tlen {
                    continue;
                }
                let eff_limit = match best {
                    None => limit,
                    Some((bd, br)) => {
                        if rid < br {
                            bd
                        } else if bd == 0 {
                            continue;
                        } else {
                            bd - 1
                        }
                    }
                };
                if q_unambig_prot && !prot_ambig[r_idx] {
                    let min_shared = qlen.saturating_sub(eff_limit);
                    let qh = &prot_hists[seq_idx];
                    let th = &prot_hists[r_idx];
                    let mut shared = 0usize;
                    for i in 0..26 {
                        shared += usize::from(qh[i].min(th[i]));
                    }
                    if shared < min_shared {
                        continue;
                    }
                }
                let t_unambig = q_unambig_dna && !dna_ambig[r_idx];
                if let Some(d) = fq.banded_best_distance_within(
                    qseq.as_bytes(),
                    tseq.as_bytes(),
                    eff_limit,
                    t_unambig,
                    dna,
                    true,
                    scratch,
                ) {
                    if best.map_or(true, |(bd, br)| d < bd || (d == bd && rid < br)) {
                        best = Some((d, rid));
                        limit = d;
                    }
                } else {
                    non_match_checked += 1;
                }
            }
            best
        } else {
            // CD-HIT-EST -g 0: keep top max_check=64 by k-mer hits, then check in ascending rep_id order.
            let max_check = 64usize;
            if cands.len() > max_check {
                cands.select_nth_unstable_by(max_check, |a, b| {
                    b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1))
                });
                cands.truncate(max_check);
            }
            cands.sort_unstable_by_key(|&(_, rid)| rid);
            for &(_, rid) in cands.iter() {
                let r_idx = reps[rid as usize];
                let tseq = sequences[r_idx];
                if tseq.len() > max_tlen {
                    continue;
                }
                let t_unambig = q_unambig_dna && !dna_ambig[r_idx];
                if fq
                    .banded_best_distance_within(
                        qseq.as_bytes(),
                        tseq.as_bytes(),
                        limit,
                        t_unambig,
                        dna,
                        false,
                        scratch,
                    )
                    .is_some()
                {
                    return Some((0, rid));
                }
            }
            None
        }
    }

    // Parallel search against committed global index.
    let find_global = |seq_idx: usize,
                       reps: &[usize],
                       ambig_reps: &[u32],
                       index: &RepIndex,
                       short_index: &[Vec<u32>],
                       marks: &mut Vec<u32>,
                       stamp: &mut u32,
                       cands: &mut Vec<(u32, u32)>,
                       scratch: &mut Vec<MyersBlock>|
     -> Option<(usize, u32)> {
        let num_reps = reps.len();
        if num_reps == 0 {
            return None;
        }
        let qseq = sequences[seq_idx];
        let qlen = qseq.len();
        let keys = &all_keys[seq_idx];
        let min_hits = compute_min_hits(dna, pre_threshold, qlen, keys.len());

        if keys.len() < min_hits as usize {
            // Fallback scan for very short/ambiguous sequences.
            let mut limit = threshold_distance(qlen, pre_threshold);
            let q_unambig_dna = dna && !dna_ambig[seq_idx];
            let q_unambig_prot = !dna && !prot_ambig[seq_idx];
            let max_tlen = if length_ratio > 0.0 {
                (qlen as f64 / length_ratio).floor() as usize
            } else {
                usize::MAX
            };
            let fq = FastQuery::new(qseq, dna, limit, q_unambig_dna);
            let mut best: Option<(usize, u32)> = None;
            for (rep_id, &r_idx) in reps.iter().enumerate() {
                let tseq = sequences[r_idx];
                if tseq.len() > max_tlen {
                    continue;
                }
                if q_unambig_prot && !prot_ambig[r_idx] {
                    let min_shared = qlen.saturating_sub(limit);
                    let qh = &prot_hists[seq_idx];
                    let th = &prot_hists[r_idx];
                    let mut shared = 0usize;
                    for i in 0..26 {
                        shared += usize::from(qh[i].min(th[i]));
                    }
                    if shared < min_shared {
                        continue;
                    }
                }
                let t_unambig = q_unambig_dna && !dna_ambig[r_idx];
                if let Some(d) = fq.banded_best_distance_within(
                    qseq.as_bytes(),
                    tseq.as_bytes(),
                    limit,
                    t_unambig,
                    dna,
                    accurate,
                    scratch,
                ) {
                    if !accurate {
                        return Some((0, rep_id as u32));
                    }
                    if best.map_or(true, |(bd, _)| d < bd) {
                        best = Some((d, rep_id as u32));
                        if d == 0 {
                            return best;
                        }
                        limit = d - 1;
                    }
                }
            }
            return best;
        }

        if marks.len() < num_reps {
            marks.resize(num_reps.next_power_of_two().max(1024), 0);
        }
        *stamp += 1;
        if *stamp >= (1u32 << 20) - 1 {
            marks.fill(0);
            *stamp = 1;
        }
        let cur_stamp = *stamp;
        let stamp_hi = cur_stamp << 12;
        cands.clear();

        let is_dna_short = use_dna_short && qlen < DNA_SHORT_LEN;
        for &km in keys {
            let bucket = if is_dna_short {
                short_index[km as usize].as_slice()
            } else {
                index.get(km)
            };
            for &rid in bucket {
                let slot = &mut marks[rid as usize];
                let next_cnt = if (*slot >> 12) == cur_stamp {
                    ((*slot & 0xfff) + 1).min(0xfff)
                } else {
                    1
                };
                *slot = stamp_hi | next_cnt;
                if next_cnt == min_hits {
                    cands.push((0, rid));
                }
            }
        }
        for &rid in ambig_reps {
            let slot = marks[rid as usize];
            if (slot >> 12) != cur_stamp || (slot & 0xfff) < min_hits {
                marks[rid as usize] = stamp_hi | min_hits;
                cands.push((0, rid));
            }
        }
        let primary_res = if cands.is_empty() {
            None
        } else {
            for pair in cands.iter_mut() {
                pair.0 = marks[pair.1 as usize] & 0xfff;
            }
            check_cands(
                seq_idx,
                usize::MAX,
                sequences,
                dna,
                accurate,
                dna_ambig,
                prot_ambig,
                prot_hists,
                pre_threshold,
                length_ratio,
                reps,
                cands,
                scratch,
            )
        };
        if primary_res.is_some() || !(use_prot_short && qlen < PROT_SHORT_LEN && !short_index.is_empty()) {
            return primary_res;
        }
        // Fallback for short proteins (< 100 aa) at 0.50 when k=3 missed:
        let mut keys2 = Vec::with_capacity(qlen);
        extract_protein_kmers(qseq.as_bytes(), 2, &mut keys2);
        let min2: u32 = if qlen < 25 {
            2
        } else if qlen < 50 {
            3
        } else {
            ((keys2.len() / 6) as u32).clamp(4, 12)
        }
        .min(keys2.len().max(1) as u32);
        *stamp += 1;
        if *stamp >= (1u32 << 20) - 1 {
            marks.fill(0);
            *stamp = 1;
        }
        let cur_stamp2 = *stamp;
        let stamp_hi2 = cur_stamp2 << 12;
        cands.clear();
        for &km in &keys2 {
            for &rid in &short_index[km as usize] {
                let slot = &mut marks[rid as usize];
                let next_cnt = if (*slot >> 12) == cur_stamp2 {
                    ((*slot & 0xfff) + 1).min(0xfff)
                } else {
                    1
                };
                *slot = stamp_hi2 | next_cnt;
                if next_cnt == min2 {
                    cands.push((0, rid));
                }
            }
        }
        if cands.is_empty() {
            return None;
        }
        for pair in cands.iter_mut() {
            let hits = (marks[pair.1 as usize] & 0xfff) as u64;
            let tlen = sequences[reps[pair.1 as usize]].len() as u64;
            pair.0 = ((hits * 4096) / (tlen + 32)).min(u32::MAX as u64) as u32;
        }
        check_cands(
            seq_idx,
            usize::MAX,
            sequences,
            dna,
            accurate,
            dna_ambig,
            prot_ambig,
            prot_hists,
            pre_threshold,
            length_ratio,
            reps,
            cands,
            scratch,
        )
    };

    let batch_size: usize = if accurate { 1024 } else { 2048 };
    let mut batch_postings: crate::reference::fxhash::HashMap<u32, Vec<u32>> =
        crate::reference::fxhash::HashMap::default();
    let mut short_batch_postings: crate::reference::fxhash::HashMap<u32, Vec<u32>> =
        crate::reference::fxhash::HashMap::default();
    let mut batch_ambig: Vec<u32> = Vec::new();
    let mut serial_marks = vec![0u32; batch_size + 16];
    let mut serial_stamp = 0u32;
    let mut serial_cands = Vec::<(u32, u32)>::with_capacity(256);
    let mut serial_scratch = Vec::<MyersBlock>::new();
    let mut short_key_scratch = Vec::<u32>::new();

    let mut offset = 0usize;
    while offset < n {
        let end = (offset + batch_size).min(n);
        let batch = &desc_order[offset..end];
        let batch_has_short =
            short_cutoff > 0 && sequences[*batch.last().unwrap()].len() < short_cutoff;

        if batch_has_short && !short_index_built {
            let num_buckets = if use_dna_short { 65_536 } else { 400 };
            short_index = vec![Vec::new(); num_buckets];
            let rep_short_keys: Vec<(u32, Vec<u32>)> = pool.install(|| {
                reps.par_iter()
                    .enumerate()
                    .filter_map(|(rid, &r_idx)| {
                        let bytes = sequences[r_idx].as_bytes();
                        if bytes.len() > max_short_rep_len {
                            return None;
                        }
                        let mut v = Vec::new();
                        if use_dna_short {
                            extract_dna_minimizers(bytes, 8, 1, &mut v);
                        } else {
                            extract_protein_kmers(bytes, 2, &mut v);
                        }
                        Some((rid as u32, v))
                    })
                    .collect()
            });
            for (rid, keys) in rep_short_keys {
                for km in keys {
                    short_index[km as usize].push(rid);
                }
            }
            short_index_built = true;
        }

        let committed_reps = reps.len() as u32;

        // Parallel phase: match batch against all previously committed reps.
        let matches: Vec<Option<(usize, u32)>> = if committed_reps == 0 {
            vec![None; batch.len()]
        } else {
            pool.install(|| {
                batch
                    .par_iter()
                    .map_init(
                        || {
                            (
                                vec![0u32; committed_reps as usize],
                                0u32,
                                Vec::<(u32, u32)>::with_capacity(256),
                                Vec::<MyersBlock>::new(),
                            )
                        },
                        |(marks, stamp, cands, scratch), &seq_idx| {
                            find_global(
                                seq_idx,
                                &reps,
                                &ambig_reps,
                                &index,
                                &short_index,
                                marks,
                                stamp,
                                cands,
                                scratch,
                            )
                        },
                    )
                    .collect()
            })
        };

        // Serial mini-phase: check only against new reps created inside THIS batch
        // using the tiny L1-resident `batch_postings` map!
        batch_postings.clear();
        short_batch_postings.clear();
        batch_ambig.clear();
        let mut batch_new_reps: Vec<u32> = Vec::new();

        for (&seq_idx, matched) in batch.iter().zip(matches) {
            let need_batch_limit: Option<usize> = match matched {
                Some((dist, rid)) => {
                    if !accurate || dist == 0 || batch_new_reps.is_empty() {
                        rep_clusters[rid as usize].push(seq_idx);
                        continue;
                    }
                    Some(dist - 1)
                }
                None => Some(usize::MAX),
            };
            let initial_limit = need_batch_limit.unwrap();

            let batch_hit: Option<(usize, u32)> = if batch_new_reps.is_empty() {
                None
            } else {
                let qseq = sequences[seq_idx];
                let qlen = qseq.len();
                let keys = &all_keys[seq_idx];
                let min_hits = compute_min_hits(dna, pre_threshold, qlen, keys.len());
                serial_cands.clear();
                if keys.len() < min_hits as usize {
                    for &rid in &batch_new_reps {
                        serial_cands.push((1, rid));
                    }
                } else {
                    serial_stamp += 1;
                    if serial_stamp >= (1u32 << 20) - 1 {
                        serial_marks.fill(0);
                        serial_stamp = 1;
                    }
                    let cur_stamp = serial_stamp;
                    let stamp_hi = cur_stamp << 12;
                    let is_dna_short = use_dna_short && qlen < DNA_SHORT_LEN;
                    let bp = if is_dna_short {
                        &short_batch_postings
                    } else {
                        &batch_postings
                    };
                    for &km in keys {
                        if let Some(bucket) = bp.get(&km) {
                            for &rid in bucket {
                                let local = (rid - committed_reps) as usize;
                                let slot = &mut serial_marks[local];
                                let next_cnt = if (*slot >> 12) == cur_stamp {
                                    ((*slot & 0xfff) + 1).min(0xfff)
                                } else {
                                    1
                                };
                                *slot = stamp_hi | next_cnt;
                                if next_cnt == min_hits {
                                    serial_cands.push((0, rid));
                                }
                            }
                        }
                    }
                    for &rid in &batch_ambig {
                        let local = (rid - committed_reps) as usize;
                        let slot = serial_marks[local];
                        if (slot >> 12) != cur_stamp || (slot & 0xfff) < min_hits {
                            serial_marks[local] = stamp_hi | min_hits;
                            serial_cands.push((0, rid));
                        }
                    }
                    for pair in serial_cands.iter_mut() {
                        let local = (pair.1 - committed_reps) as usize;
                        pair.0 = serial_marks[local] & 0xfff;
                    }
                }
                check_cands(
                    seq_idx,
                    initial_limit,
                    sequences,
                    dna,
                    accurate,
                    dna_ambig,
                    prot_ambig,
                    prot_hists,
                    pre_threshold,
                    length_ratio,
                    &reps,
                    &mut serial_cands,
                    &mut serial_scratch,
                )
            };

            if let Some((_, better_rid)) = batch_hit {
                rep_clusters[better_rid as usize].push(seq_idx);
            } else if let Some((_, rid)) = matched {
                rep_clusters[rid as usize].push(seq_idx);
            } else {
                let new_rid = reps.len() as u32;
                reps.push(seq_idx);
                rep_clusters.push(vec![seq_idx]);
                batch_new_reps.push(new_rid);
                let keys = &all_keys[seq_idx];
                let rep_is_dna_short = use_dna_short && sequences[seq_idx].len() < DNA_SHORT_LEN;
                if rep_is_dna_short {
                    for &km in keys {
                        short_batch_postings.entry(km).or_default().push(new_rid);
                    }
                } else {
                    for &km in keys {
                        batch_postings.entry(km).or_default().push(new_rid);
                    }
                    if use_dna_short && batch_has_short && sequences[seq_idx].len() <= max_short_rep_len {
                        extract_dna_minimizers(sequences[seq_idx].as_bytes(), 8, 1, &mut short_key_scratch);
                        for &km in &short_key_scratch {
                            short_batch_postings.entry(km).or_default().push(new_rid);
                        }
                    }
                }
                if keys.len() < 3 {
                    batch_ambig.push(new_rid);
                    ambig_reps.push(new_rid);
                }
            }
        }

        // Merge new batch reps into global index (and short_index if active).
        for &rid in &batch_new_reps {
            let seq_idx = reps[rid as usize];
            let rep_is_dna_short = use_dna_short && sequences[seq_idx].len() < DNA_SHORT_LEN;
            if rep_is_dna_short {
                for &km in &all_keys[seq_idx] {
                    short_index[km as usize].push(rid);
                }
            } else {
                index.insert_rep_keys(rid, &all_keys[seq_idx]);
                if short_index_built && sequences[seq_idx].len() <= max_short_rep_len {
                    let bytes = sequences[seq_idx].as_bytes();
                    if use_dna_short {
                        extract_dna_minimizers(bytes, 8, 1, &mut short_key_scratch);
                    } else {
                        extract_protein_kmers(bytes, 2, &mut short_key_scratch);
                    }
                    for &km in &short_key_scratch {
                        short_index[km as usize].push(rid);
                    }
                }
            }
        }

        offset = end;
    }

    drop(index);
    rep_clusters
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
                close_csr: Some(CloseCsr {
                    offsets: vec![0],
                    data: Vec::new(),
                }),
            });
        }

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

        let pre_started = Instant::now();
        // Iterative hybrid / pure-Rust greedy preclustering following Panaroo's exact CD-HIT
        // threshold schedule:
        // - DNA:     [0.99, 0.98, 0.95, 0.90] (-g 0, longest-first, pure-Rust)
        // - Protein: [0.99..=0.70] via fast cd-hit (-n 5), [0.60, 0.50] pure-Rust (-g 1)
        let schedule: &[f64] = if dna {
            &[0.99, 0.98, 0.95, 0.90]
        } else {
            &[0.99, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50]
        };
        let accurate = !dna;
        let mut clusters: Vec<Vec<usize>> = if threshold == 0.0 {
            vec![(0..names.len()).collect()]
        } else {
            let mut cur_clusters: Vec<Vec<usize>> = (0..names.len()).map(|i| vec![i]).collect();
            let cdhit_passes: &[f64] = if dna {
                &[]
            } else {
                &[0.99, 0.95, 0.90, 0.80, 0.70, 0.60]
            };
            let rust_passes: &[f64] = if dna {
                &[0.99, 0.98, 0.95]
            } else {
                &[0.50]
            };
            if !cdhit_passes.is_empty() {
                let temp = TempDir::new_in(outdir)?;
                let input = temp.path().join("centroids.fasta");
                let mut writer = BufWriter::new(File::create(&input)?);
                for (name, sequence) in names.iter().zip(&sequences) {
                    writeln!(writer, ">{}\n{}", name, sequence)?;
                }
                writer.flush()?;
                drop(writer);
                let mut current_input = input;
                for (iteration, &identity) in cdhit_passes.iter().enumerate() {
                    let output = temp.path().join(format!("pass_{}.fasta", iteration));
                    run_cluster(
                        current_input.to_str().unwrap(),
                        output.to_str().unwrap(),
                        &CdhitConfig {
                            identity,
                            length_ratio,
                            threads,
                            dna,
                            accurate,
                            quiet: true,
                        },
                    )?;
                    let parsed =
                        parse_cdhit_clusters(&format!("{}.clstr", output.to_str().unwrap()))?;
                    let mut rep_to_c = HashMap::new();
                    for (cluster, members) in parsed {
                        for member in members {
                            rep_to_c.insert(member, cluster.clone());
                        }
                    }
                    let mut combined: BTreeMap<String, Vec<usize>> = BTreeMap::new();
                    for cluster in cur_clusters {
                        let rc = cluster
                            .iter()
                            .rev()
                            .find_map(|&index| rep_to_c.get(names[index]))
                            .context("CD-HIT lost a cluster representative")?;
                        combined.entry(rc.clone()).or_default().extend(cluster);
                    }
                    // Ensure each cluster's longest sequence is at index 0 for subsequent Rust passes.
                    cur_clusters = combined
                        .into_values()
                        .map(|mut cl| {
                            if let Some((best_pos, _)) = cl
                                .iter()
                                .enumerate()
                                .max_by_key(|&(_, &idx)| (sequences[idx].len(), std::cmp::Reverse(idx)))
                            {
                                cl.swap(0, best_pos);
                            }
                            cl
                        })
                        .collect();
                    current_input = output;
                }
            }
            for &pass_id in rust_passes {
                if cur_clusters.len() <= 1 {
                    break;
                }
                let rep_orig: Vec<usize> = cur_clusters.iter().map(|c| c[0]).collect();
                let rep_seqs: Vec<&str> = rep_orig.iter().map(|&i| sequences[i]).collect();
                let rep_dna_ambig: Vec<bool> = if dna {
                    rep_orig.iter().map(|&i| dna_ambig[i]).collect()
                } else {
                    Vec::new()
                };
                let rep_prot_ambig: Vec<bool> = if !dna {
                    rep_orig.iter().map(|&i| prot_ambig[i]).collect()
                } else {
                    Vec::new()
                };
                let rep_prot_hists: Vec<[u16; 26]> = if !dna {
                    rep_orig.iter().map(|&i| prot_hists[i]).collect()
                } else {
                    Vec::new()
                };
                let pt = Instant::now();
                let meta = greedy_precluster(
                    &rep_seqs,
                    dna,
                    accurate,
                    &rep_dna_ambig,
                    &rep_prot_ambig,
                    &rep_prot_hists,
                    pass_id,
                    length_ratio,
                    &pool,
                );
                let mut merged = Vec::with_capacity(meta.len());
                for mc in meta {
                    // mc[0] is the longest representative of the merged meta-cluster.
                    let mut combined = Vec::new();
                    for cid in mc {
                        combined.append(&mut cur_clusters[cid]);
                    }
                    merged.push(combined);
                }
                log::info!("  pass {} {:.2}: {} -> {} reps in {:.3}s", if dna { "DNA" } else { "PROT" }, pass_id, rep_seqs.len(), merged.len(), pt.elapsed().as_secs_f64());
                cur_clusters = merged;
            }
            if dna && cur_clusters.len() > 1 {
                let temp = TempDir::new_in(outdir)?;
                let input = temp.path().join("dna_95_reps.fasta");
                let mut writer = BufWriter::new(File::create(&input)?);
                for cl in &cur_clusters {
                    let idx = cl[0];
                    writeln!(writer, ">{}\n{}", names[idx], sequences[idx])?;
                }
                writer.flush()?;
                drop(writer);
                let output = temp.path().join("dna_90.fasta");
                run_cluster(
                    input.to_str().unwrap(),
                    output.to_str().unwrap(),
                    &CdhitConfig {
                        identity: 0.90,
                        length_ratio,
                        threads,
                        dna: true,
                        accurate: false,
                        quiet: true,
                    },
                )?;
                let parsed =
                    parse_cdhit_clusters(&format!("{}.clstr", output.to_str().unwrap()))?;
                let mut rep_to_c = HashMap::new();
                for (cluster, members) in parsed {
                    for member in members {
                        rep_to_c.insert(member, cluster.clone());
                    }
                }
                let mut combined: BTreeMap<String, Vec<usize>> = BTreeMap::new();
                for cluster in cur_clusters {
                    let rc = rep_to_c
                        .get(names[cluster[0]])
                        .context("CD-HIT-EST lost a cluster representative")?;
                    combined.entry(rc.clone()).or_default().extend(cluster);
                }
                cur_clusters = combined.into_values().collect();
            }
            cur_clusters
        };
        let pre_elapsed = pre_started.elapsed();

        let pairs_started = Instant::now();
        for cluster in &mut clusters {
            cluster.sort_by_key(|&index| sequences[index].len());
        }
        let pair_count: usize = clusters
            .iter()
            .map(|cluster| cluster.len() * cluster.len().saturating_sub(1) / 2)
            .sum();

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
        let (close_csr, accepted_count) = CloseCsr::from_pairs(names.len(), &accepted)?;
        drop(accepted);
        log::info!(
            "Global {} similarity: {} centroids, {} clusters, {} candidate pairs, {} accepted pairs, {} threads, {:.3}s",
            if dna { "DNA" } else { "protein" },
            names.len(),
            clusters.len(),
            pair_count,
            accepted_count,
            threads,
            started.elapsed().as_secs_f64()
        );
        log::info!(
            "Index breakdown: greedy precluster {:.3}s; pair checks and adjacency {:.3}s",
            pre_elapsed.as_secs_f64(),
            pairs_started.elapsed().as_secs_f64()
        );
        Ok(Self {
            centroid_to_index,
            close: Vec::new(),
            close_csr: Some(close_csr),
        })
    }

    pub fn clusters(
        &self,
        graph: &Graph<GeneNode, GeneEdge>,
        nodes: &[NodeIndex],
    ) -> Result<Vec<Vec<NodeIndex>>> {
        let mut scratch = ClusterScratch::default();
        scratch.begin(self.len(), nodes.len());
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
            if let Some(csr) = &self.close_csr {
                let row = csr.row(c_idx);
                if row.len() <= touched.len() {
                    for &neighbor in row {
                        if let Some(&other) = first.get(neighbor as usize) {
                            if other != u32::MAX {
                                join(parent, first[c_idx], other);
                            }
                        }
                    }
                } else {
                    for &neighbor in touched.iter() {
                        if csr.contains(c_idx, neighbor) {
                            join(parent, first[c_idx], first[neighbor as usize]);
                        }
                    }
                }
            } else if self.close[c_idx].len() <= touched.len() {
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
    #[inline(always)]
    #[allow(dead_code)]
    fn best_distance_within(
        &self,
        target: &[u8],
        limit: usize,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<usize> {
        self.best_distance_and_end_within(target, limit, scratch)
            .map(|(d, _)| d)
    }

    #[inline(always)]
    fn best_distance_and_end_within(
        &self,
        target: &[u8],
        limit: usize,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<(usize, usize)> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("popcnt") {
            return unsafe { self.best_distance_within_popcnt(target, limit, scratch) };
        }
        self.best_distance_within_inner(target, limit, scratch)
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "popcnt")]
    unsafe fn best_distance_within_popcnt(
        &self,
        target: &[u8],
        limit: usize,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<(usize, usize)> {
        self.best_distance_within_inner(target, limit, scratch)
    }

    #[inline(always)]
    fn best_distance_within_inner(
        &self,
        target: &[u8],
        mut limit: usize,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<(usize, usize)> {
        if self.length == 0 {
            return Some((0, 0));
        }
        let blocks = self.blocks;
        let mut best: Option<(usize, usize)> = None;
        if blocks == 1 {
            let mut pos = u64::MAX;
            let mut neg = 0u64;
            let mut dist = self.length;
            let shift = self.last_shift;
            for (j, &base) in target.iter().enumerate() {
                let eq = self.masks[usize::from(self.slots[usize::from(base)])];
                let xv = eq | neg;
                let xh = ((eq & pos).wrapping_add(pos) ^ pos) | eq;
                let ph = neg | !(xh | pos);
                let mh = pos & xh;
                dist = dist
                    .wrapping_add(((ph >> shift) & 1) as usize)
                    .wrapping_sub(((mh >> shift) & 1) as usize);
                if dist <= limit {
                    best = Some((dist, j + 1));
                    if dist == 0 {
                        return best;
                    }
                    limit = dist - 1;
                }
                let ph = ph << 1;
                let mh = mh << 1;
                pos = mh | !(xv | ph);
                neg = ph & xv;
            }
            return best;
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
        for (j, &base) in target.iter().enumerate() {
            let offset = usize::from(self.slots[usize::from(base)]) * blocks;
            let eqs = &self.masks[offset..offset + blocks];
            let (mut pc, mut nc) = (0u64, 0u64);
            let full = active.min(blocks - 1);
            for (state, &eq) in scratch[..full].iter_mut().zip(eqs) {
                let xv = eq | state.negative;
                let eq_c = eq | nc;
                let xh =
                    ((eq_c & state.positive).wrapping_add(state.positive) ^ state.positive) | eq_c;
                let ph = state.negative | !(xh | state.positive);
                let mh = state.positive & xh;
                let po = (ph >> 63) & 1;
                let no = (mh >> 63) & 1;
                state.distance = state
                    .distance
                    .wrapping_add(po as usize)
                    .wrapping_sub(no as usize);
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
                let xh =
                    ((eq_c & state.positive).wrapping_add(state.positive) ^ state.positive) | eq_c;
                let ph = state.negative | !(xh | state.positive);
                let mh = state.positive & xh;
                let po = (ph >> self.last_shift) & 1;
                let no = (mh >> self.last_shift) & 1;
                state.distance = state
                    .distance
                    .wrapping_add(po as usize)
                    .wrapping_sub(no as usize);
                if state.distance <= limit {
                    best = Some((state.distance, j + 1));
                    if state.distance == 0 {
                        return best;
                    }
                    limit = state.distance - 1;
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
                    best = Some((scratch[blocks - 1].distance, j + 1));
                    if scratch[blocks - 1].distance == 0 {
                        return best;
                    }
                    limit = scratch[blocks - 1].distance - 1;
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
        best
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
    rev_bytes: Option<Vec<u8>>,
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
        let reverse = rc.as_deref().map(|r| BitMyers::new(r.as_bytes(), dna));
        Self {
            forward: BitMyers::new(qbytes, dna),
            reverse,
            rev_bytes: rc.map(String::into_bytes),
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
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn banded_best_distance_within(
        &self,
        q_fwd: &[u8],
        target: &[u8],
        mut limit: usize,
        unambig_dna: bool,
        dna: bool,
        accurate: bool,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<usize> {
        if unambig_dna {
            if let Some(finder) = &self.fwd_exact {
                if finder.find(target).is_some() {
                    return Some(0);
                }
                if let Some(rfinder) = &self.rev_exact {
                    if rfinder.find(target).is_some() {
                        return Some(0);
                    }
                }
                return None;
            }
        }
        let mut best: Option<usize> = None;
        let qlen = q_fwd.len();
        let fwd_ok = !unambig_dna
            || self
                .fwd_tiles
                .as_ref()
                .map_or(true, |t| t.possible(target));
        if fwd_ok {
            if let Some((d, end_pos)) = self
                .forward
                .best_distance_and_end_within(target, limit, scratch)
            {
                let _ = qlen;
                let verified = if d == 0 && (!dna || unambig_dna) {
                    Some(0)
                } else {
                    banded_verify(q_fwd, target, end_pos, limit, dna)
                };
                if let Some(bd) = verified {
                    if !accurate || bd == 0 {
                        return Some(bd);
                    }
                    best = Some(bd);
                    limit = bd - 1;
                }
            }
        }
        if let (Some(reverse), Some(q_rev)) = (&self.reverse, &self.rev_bytes) {
            let rev_ok = !unambig_dna
                || self
                    .rev_tiles
                    .as_ref()
                    .map_or(true, |t| t.possible(target));
            if rev_ok {
                if let Some((d, end_pos)) =
                    reverse.best_distance_and_end_within(target, limit, scratch)
                {
                    let verified = if d == 0 && unambig_dna {
                        Some(0)
                    } else {
                        banded_verify(q_rev, target, end_pos, limit, true)
                    };
                    if let Some(bd) = verified {
                        best = Some(bd);
                    }
                }
            }
        }
        best
    }

    #[inline]
    #[allow(dead_code)]
    fn best_distance_within(
        &self,
        target: &[u8],
        mut limit: usize,
        unambig_dna: bool,
        scratch: &mut Vec<MyersBlock>,
    ) -> Option<usize> {
        let mut best: Option<usize> = None;
        let fwd_ok = !unambig_dna
            || self
                .fwd_tiles
                .as_ref()
                .map_or(true, |t| t.possible(target));
        if fwd_ok {
            if let Some(d) = self.forward.best_distance_within(target, limit, scratch) {
                best = Some(d);
                if d == 0 {
                    return Some(0);
                }
                limit = d - 1;
            }
        }
        if let Some(reverse) = &self.reverse {
            let rev_ok = !unambig_dna
                || self
                    .rev_tiles
                    .as_ref()
                    .map_or(true, |t| t.possible(target));
            if rev_ok {
                if let Some(d) = reverse.best_distance_within(target, limit, scratch) {
                    best = Some(d);
                }
            }
        }
        best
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
            close_csr: None,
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
            close_csr: None,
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
            close_csr: None,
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
