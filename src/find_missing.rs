//! Missing-gene sequence search in neighboring annotation windows.

use crate::alignment::{ExactCheck, RefindAlignment, RefindMatcher, RefindScratch, WindowFilter};
use crate::line_reader::LineReader;
use crate::network::Graph;
use crate::network::{GeneEdge, GeneNode};
use crate::prokka::{gff_cds, reverse_complement, translate};
use anyhow::{Context, Result};
use dashmap::DashMap;
use indicatif::{ProgressBar, ProgressStyle};
use parking_lot::Mutex;
use petgraph::graph::{EdgeIndex, NodeIndex};
use petgraph::visit::{EdgeRef, IntoEdgeReferences};
use rayon::prelude::*;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, OnceLock};
use std::time::Instant;

/// Search for missing genes using neighboring genome membership.
pub struct RefindOptions {
    pub search_radius: usize,
    pub prop_match: f64,
    pub pairwise_id_thresh: f64,
    pub merge_id_thresh: f64,
    pub remove_by_consensus: bool,
    pub only_valid_genes: bool,
    pub creation_order_ties: bool,
    pub verbose: bool,
}

pub fn find_missing(
    graph: &mut Graph<GeneNode, GeneEdge>,
    gff_files: &[String],
    gene_data_file: &str,
    dna_seq_file: &str,
    prot_seq_file: &str,
    options: &RefindOptions,
) -> Result<()> {
    find_missing_with_ids(
        graph,
        gff_files,
        gene_data_file,
        dna_seq_file,
        prot_seq_file,
        options,
        None,
    )
    .map(|_| ())
}

/// `find_missing`, optionally given the result of
/// `load_annotation_ids(gene_data_file)` computed earlier on the same file
/// contents (it is consumed exactly where it would have been loaded).
/// Returns the annotation map so later stages can extend it.
pub fn find_missing_with_ids(
    graph: &mut Graph<GeneNode, GeneEdge>,
    gff_files: &[String],
    gene_data_file: &str,
    dna_seq_file: &str,
    prot_seq_file: &str,
    options: &RefindOptions,
    annotation_ids: Option<Result<AnnotationIds>>,
) -> Result<AnnotationIds> {
    let stage_started = Instant::now();
    if options.verbose {
        println!("Finding missing genes...");
    }

    let id_to_gff = match annotation_ids {
        Some(ids) => ids?,
        None => load_annotation_ids(gene_data_file)?,
    };
    // Run sequentially so transient preparation buffers never overlap in RAM,
    // preserving the original error reporting order (search_list before merged_sequences).
    let bsl_started = Instant::now();
    let (search_list, node_sequences) = build_search_list(&*graph, &id_to_gff)?;
    let bsl_elapsed = bsl_started.elapsed();
    crate::release_freed_memory();
    let lms_started = Instant::now();
    let merged_sequences = load_merged_sequences(&*graph, gene_data_file)?;
    let lms_elapsed = lms_started.elapsed();
    crate::release_freed_memory();
    let preparation_elapsed = stage_started.elapsed();
    log::info!(
        "Refind prep breakdown: build_search_list {:.3}s, load_merged_sequences {:.3}s",
        bsl_elapsed.as_secs_f64(),
        lms_elapsed.as_secs_f64()
    );

    let n_searches: usize = search_list.values().map(|v| v.searches.len()).sum();
    let n_conflicts: usize = search_list.values().map(|v| v.conflicts.len()).sum();
    if options.verbose {
        println!("Number of searches to perform: {}", n_searches);
        println!("Conflict locations to resolve: {}", n_conflicts);
    }

    let progress = if options.verbose {
        let progress = ProgressBar::new((n_searches + n_conflicts) as u64);
        progress.set_style(ProgressStyle::with_template(
            "Refinding [{bar:40.cyan/blue}] {pos}/{len} tasks ({percent}%) ETA {eta_precise} {msg}",
        )?);
        progress.set_message("searching");
        progress.enable_steady_tick(std::time::Duration::from_millis(100));
        progress
    } else {
        ProgressBar::hidden()
    };

    let search_started = Instant::now();
    let filter_ctx = ConflictFilterContext::new(graph, options.creation_order_ties);
    let parallel_inner = gff_files.len() < rayon::current_num_threads().saturating_mul(2);
    let cache_budget = alignment_cache_budget_bytes();
    let cache = RefindCache::new_with_admission(cache_budget);
    let MergedSequences {
        dna_pool,
        mut by_member,
    } = merged_sequences;
    let uses = MatcherUses::new(&search_list, &node_sequences, &dna_pool, &by_member);
    let mut search_by_member: Vec<Option<GenomeSearch<'_>>> =
        (0..gff_files.len()).map(|_| None).collect();
    for (member, genome) in search_list {
        if member < search_by_member.len() {
            search_by_member[member] = Some(genome);
        }
    }
    if by_member.len() < gff_files.len() {
        by_member.resize_with(gff_files.len(), Vec::new);
    } else {
        by_member.truncate(gff_files.len());
    }
    let prof = RefindProfile::default();
    let hits: Result<Vec<_>> = gff_files
        .par_iter()
        .enumerate()
        .zip(search_by_member.into_par_iter())
        .zip(by_member.into_par_iter())
        .map_init(
            SearchScratch::default,
            |scratch, (((member, file), searches), member_merged)| match searches {
                Some(searches) => {
                    let res = search_gff_file_impl(
                        file,
                        &searches,
                        &node_sequences,
                        &dna_pool,
                        &member_merged,
                        member,
                        options,
                        Some(&progress),
                        &cache,
                        parallel_inner,
                        Some((graph, &filter_ctx)),
                        Some(&uses),
                        Some(&prof),
                        scratch,
                    )
                    .with_context(|| format!("Missing-gene search failed for {file}"));
                    drop(searches);
                    drop(member_merged);
                    prof.flush(&mut scratch.prof);
                    res
                }
                None => Ok(GenomeHits::default()),
            },
        )
        .collect();
    let mut genome_hits = match hits {
        Ok(hits) => hits,
        Err(error) => {
            progress.abandon_with_message("search failed");
            return Err(error);
        }
    };
    let stats = cache.alignments.stats();
    drop(uses);
    drop(cache);
    drop(dna_pool);
    drop(node_sequences);
    let search_elapsed = search_started.elapsed();
    log::info!(
        "Refind search single-pass:{}: wall {:.3}s; {} hits, {} misses, {} evictions (strand pairs)",
        cache_budget / MIB,
        search_elapsed.as_secs_f64(),
        stats.hits,
        stats.misses,
        stats.evictions
    );
    log::info!(
        "Refind thread-time breakdown: gff_io {:.2}s, conflicts {:.2}s, searches {:.2}s, filter {:.2}s",
        prof.gff_ns.load(Ordering::Relaxed) as f64 * 1e-9,
        prof.conflicts_ns.load(Ordering::Relaxed) as f64 * 1e-9,
        prof.searches_ns.load(Ordering::Relaxed) as f64 * 1e-9,
        prof.filter_ns.load(Ordering::Relaxed) as f64 * 1e-9,
    );
    if profile_fine_enabled() {
        log::info!(
            "Refind fine breakdown (thread-time): hi_locate {:.2}s ({} calls, {} rej), exact_dom {:.2}s ({} hits), align_hi_span {:.2}s ({} calls), align_win {:.2}s ({} calls: hi={}, id80={}, hc={}, full={})",
            prof.hi_locate_ns.load(Ordering::Relaxed) as f64 * 1e-9,
            prof.hi_locate_calls.load(Ordering::Relaxed),
            prof.hi_locate_reject.load(Ordering::Relaxed),
            prof.exact_dom_ns.load(Ordering::Relaxed) as f64 * 1e-9,
            prof.exact_dom_hits.load(Ordering::Relaxed),
            prof.align_hi_span_ns.load(Ordering::Relaxed) as f64 * 1e-9,
            prof.align_hi_span_calls.load(Ordering::Relaxed),
            prof.align_win_ns.load(Ordering::Relaxed) as f64 * 1e-9,
            prof.align_win_calls.load(Ordering::Relaxed),
            prof.align_win_hi.load(Ordering::Relaxed),
            prof.align_win_id80.load(Ordering::Relaxed),
            prof.align_win_hc.load(Ordering::Relaxed),
            prof.align_win_full.load(Ordering::Relaxed),
        );
    }
    log::debug!(
        "Refind cache: {} contended shard locks, {} insert races, {} charged bytes",
        stats.contended,
        stats.races,
        stats.charged_bytes
    );
    progress.finish_with_message("searches complete");
    drop(filter_ctx);
    crate::release_freed_memory();

    let stage_started = Instant::now();
    apply_precomputed_conflicts(graph, &mut genome_hits, options.remove_by_consensus)?;
    let filtering_elapsed = stage_started.elapsed();

    let stage_started = Instant::now();
    let mut n_found = 0;
    let mut dna_out = BufWriter::new(
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(dna_seq_file)?,
    );
    let mut prot_out = BufWriter::new(
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(prot_seq_file)?,
    );
    let mut data_out = BufWriter::new(
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(gene_data_file)?,
    );
    let translated_hits: Vec<Result<Vec<(NodeIndex, SearchHit, String)>>> = genome_hits
        .into_par_iter()
        .map(|result| {
            let mut out = Vec::with_capacity(result.hits.len());
            for (node_idx, hit) in result.hits {
                if hit.sequence.is_empty() || graph.node_weight(node_idx).is_none() {
                    continue;
                }
                let target_protein = graph[node_idx]
                    .protein
                    .first()
                    .context("Missing refound-family protein")?;
                let hit_protein = translate_to_match(&hit.sequence, target_protein);
                out.push((node_idx, hit, hit_protein));
            }
            Ok(out)
        })
        .collect();
    for (member_idx, result) in translated_hits.into_iter().enumerate() {
        let gff_file = &gff_files[member_idx];
        for (node_idx, hit, hit_protein) in result? {
            let node = &mut graph[node_idx];

            if !node.members.insert(member_idx) {
                continue;
            }
            node.size = node.members.len();
            node.seq_ids
                .insert(format!("{}_refound_{}", member_idx, n_found));
            if !node.dna.contains(&hit.sequence) {
                node.dna.push(hit.sequence.clone());
            }
            if !node.protein.contains(&hit_protein) {
                node.protein.push(hit_protein.clone());
            }

            // Write to output files
            writeln!(dna_out, ">{}_refound_{}", member_idx, n_found)?;
            writeln!(dna_out, "{}", hit.sequence)?;
            writeln!(prot_out, ">{}_refound_{}", member_idx, n_found)?;
            writeln!(prot_out, "{}", hit_protein)?;

            let gff_name = std::path::Path::new(gff_file)
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("");
            writeln!(
                data_out,
                "{},{},{}_refound_{},{}_refound_{},{},{},,location:{}:{};strand:{}",
                gff_name,
                hit.contig,
                member_idx,
                n_found,
                member_idx,
                n_found,
                hit_protein,
                hit.sequence,
                hit.start,
                hit.end,
                if hit.strand { '+' } else { '-' }
            )?;

            n_found += 1;
        }
    }

    dna_out.flush()?;
    prot_out.flush()?;
    data_out.flush()?;
    let update_elapsed = stage_started.elapsed();
    if options.verbose {
        println!("Number of refound genes: {}", n_found);
    }
    log::info!(
        "Refinding breakdown (wall time): preparation {:.3}s; parallel searches {:.3}s; \
         conflict/consensus filtering {:.3}s; translation, graph updates and output {:.3}s",
        preparation_elapsed.as_secs_f64(),
        search_elapsed.as_secs_f64(),
        filtering_elapsed.as_secs_f64(),
        update_elapsed.as_secs_f64()
    );

    Ok(id_to_gff)
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct SearchHit {
    sequence: String,
    contig: String,
    start: usize,
    end: usize,
    strand: bool,
}

#[derive(Debug, PartialEq, Eq)]
struct ConflictLocation {
    contig: String,
    start: usize,
    end: usize,
}

#[derive(Default)]
struct GenomeSearch<'a> {
    searches: Vec<GeneSearch>,
    anchor_pool: Vec<&'a str>,
    conflicts: Vec<(NodeIndex, &'a str)>,
    #[cfg(test)]
    test_sequences: Vec<&'a str>,
}

impl<'a> GenomeSearch<'a> {
    #[inline]
    fn push_search_node(&mut self, node: NodeIndex, anchors: &[&'a str]) {
        let anchor_start = self.anchor_pool.len() as u32;
        let anchor_len = anchors.len() as u32;
        self.anchor_pool.extend_from_slice(anchors);
        self.searches.push(GeneSearch {
            node,
            anchor_start,
            anchor_len,
        });
    }

    #[cfg(test)]
    fn push_search(&mut self, node: NodeIndex, sequence: &'a str, anchors: &[&'a str]) {
        if node.index() >= self.test_sequences.len() {
            self.test_sequences.resize(node.index() + 1, "");
        }
        self.test_sequences[node.index()] = sequence;
        self.push_search_node(node, anchors);
    }
}

#[derive(Default, Debug, PartialEq, Eq)]
struct GenomeHits {
    hits: Vec<(NodeIndex, SearchHit)>,
    locations: BTreeMap<NodeIndex, ConflictLocation>,
    rejected_members: Vec<NodeIndex>,
}

/// Deduplicated DNA sequence table for merged families keyed by `(member, node)`.
///
/// Almost all isolates share identical alleles within a merged family; interning
/// each unique DNA sequence once avoids storing millions of duplicate `String`s.
#[derive(Default)]
struct MergedSequences {
    dna_pool: Vec<String>,
    by_member: Vec<Vec<(NodeIndex, u32)>>,
}

#[inline]
fn lookup_merged<'a>(
    dna_pool: &'a [String],
    entries: &[(NodeIndex, u32)],
    node: NodeIndex,
) -> Option<&'a str> {
    let idx = entries
        .binary_search_by_key(&node.index(), |(n, _)| n.index())
        .ok()?;
    Some(dna_pool[entries[idx].1 as usize].as_str())
}

impl MergedSequences {
    #[inline]
    fn get(&self, member: usize, node: NodeIndex) -> Option<&str> {
        let entries = self.by_member.get(member)?;
        lookup_merged(&self.dna_pool, entries, node)
    }

    #[cfg(test)]
    fn from_map(map: HashMap<(usize, NodeIndex), String>) -> Self {
        let mut dna_pool = Vec::new();
        let mut by_member: Vec<Vec<(NodeIndex, u32)>> = Vec::new();
        for ((member, node), seq) in map {
            if member >= by_member.len() {
                by_member.resize_with(member + 1, Vec::new);
            }
            let id = dna_pool.len() as u32;
            dna_pool.push(seq);
            by_member[member].push((node, id));
        }
        for entries in &mut by_member {
            entries.sort_unstable_by_key(|(n, _)| n.index());
        }
        Self {
            dna_pool,
            by_member,
        }
    }
}

/// Pre-refinding priority order and maximum family length for per-genome
/// conflict filtering. Both are invariant while removing rejected members.
struct ConflictFilterContext {
    rank: Vec<usize>,
    max_length: Vec<Option<usize>>,
}

impl ConflictFilterContext {
    fn new(graph: &Graph<GeneNode, GeneEdge>, creation_order_ties: bool) -> Self {
        let bound = petgraph::visit::NodeIndexable::node_bound(graph);
        let mut priority: Vec<_> = graph.node_indices().collect();
        priority.sort_by_key(|&node| {
            let tie = if creation_order_ties {
                graph[node].creation_order
            } else {
                node.index()
            };
            std::cmp::Reverse((graph[node].size, tie, node.index()))
        });
        let mut rank = vec![usize::MAX; bound];
        let mut max_length = vec![None; bound];
        for (r, node) in priority.into_iter().enumerate() {
            rank[node.index()] = r;
            max_length[node.index()] = graph[node].lengths.iter().copied().max();
        }
        Self { rank, max_length }
    }
}

#[derive(Clone, Copy)]
struct GeneSearch {
    node: NodeIndex,
    anchor_start: u32,
    anchor_len: u32,
}

impl GeneSearch {
    #[inline]
    fn anchors<'a, 'b>(&self, pool: &'b [&'a str]) -> &'b [&'a str] {
        let start = self.anchor_start as usize;
        let end = start + self.anchor_len as usize;
        &pool[start..end]
    }
}

const MIB: usize = 1024 * 1024;
const ALIGNMENT_CACHE_MIB: usize = 96;
const ALIGNMENT_CACHE_BUDGET: usize = ALIGNMENT_CACHE_MIB * MIB;
const ALIGNMENT_CACHE_MAX_BUDGET: usize = 4 * 1024 * MIB;
const ALIGNMENT_CACHE_SHARDS: usize = 64;
// Account conservatively for table/queue slots and the window allocation.
const ALIGNMENT_ENTRY_OVERHEAD: usize = 256;


#[derive(Default)]
struct LocalProfile {
    hi_locate_ns: u64,
    hi_locate_calls: u64,
    hi_locate_reject: u64,
    exact_dom_ns: u64,
    exact_dom_hits: u64,
    align_hi_span_ns: u64,
    align_hi_span_calls: u64,
    align_win_ns: u64,
    align_win_calls: u64,
    align_win_hi: u64,
    align_win_id80: u64,
    align_win_hc: u64,
    align_win_full: u64,
}

#[derive(Default)]
struct RefindProfile {
    gff_ns: AtomicU64,
    conflicts_ns: AtomicU64,
    searches_ns: AtomicU64,
    filter_ns: AtomicU64,
    hi_locate_ns: AtomicU64,
    hi_locate_calls: AtomicU64,
    hi_locate_reject: AtomicU64,
    exact_dom_ns: AtomicU64,
    exact_dom_hits: AtomicU64,
    align_hi_span_ns: AtomicU64,
    align_hi_span_calls: AtomicU64,
    align_win_ns: AtomicU64,
    align_win_calls: AtomicU64,
    align_win_hi: AtomicU64,
    align_win_id80: AtomicU64,
    align_win_hc: AtomicU64,
    align_win_full: AtomicU64,
}

impl RefindProfile {
    fn flush(&self, local: &mut LocalProfile) {
        self.hi_locate_ns.fetch_add(local.hi_locate_ns, Ordering::Relaxed);
        self.hi_locate_calls.fetch_add(local.hi_locate_calls, Ordering::Relaxed);
        self.hi_locate_reject.fetch_add(local.hi_locate_reject, Ordering::Relaxed);
        self.exact_dom_ns.fetch_add(local.exact_dom_ns, Ordering::Relaxed);
        self.exact_dom_hits.fetch_add(local.exact_dom_hits, Ordering::Relaxed);
        self.align_hi_span_ns.fetch_add(local.align_hi_span_ns, Ordering::Relaxed);
        self.align_hi_span_calls.fetch_add(local.align_hi_span_calls, Ordering::Relaxed);
        self.align_win_ns.fetch_add(local.align_win_ns, Ordering::Relaxed);
        self.align_win_calls.fetch_add(local.align_win_calls, Ordering::Relaxed);
        self.align_win_hi.fetch_add(local.align_win_hi, Ordering::Relaxed);
        self.align_win_id80.fetch_add(local.align_win_id80, Ordering::Relaxed);
        self.align_win_hc.fetch_add(local.align_win_hc, Ordering::Relaxed);
        self.align_win_full.fetch_add(local.align_win_full, Ordering::Relaxed);
        *local = LocalProfile::default();
    }
}

#[inline]
fn profile_fine_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| std::env::var_os("RUSTAROO_PROFILE").is_some())
}

fn alignment_cache_budget_bytes() -> usize {
    match crate::clean_network::job_memory_limit() {
        Some(total) => ((total / 32) as usize).clamp(ALIGNMENT_CACHE_BUDGET, ALIGNMENT_CACHE_MAX_BUDGET),
        None => ALIGNMENT_CACHE_BUDGET,
    }
}

struct RefindCache {
    matchers: DashMap<String, Arc<CachedMatcher>, crate::reference::fxhash::FxBuildHasher>,
    next_query_id: AtomicUsize,
    alignments: AlignmentCache,
}

#[cfg(test)]
impl Default for RefindCache {
    fn default() -> Self {
        Self::new(ALIGNMENT_CACHE_BUDGET)
    }
}

struct CachedMatcher {
    id: usize,
    matcher: RefindMatcher,
    cacheable: bool,
}

/// Lookups still to come for each distinct query sequence. Most queries are
/// a genome's own merged allele and are looked up once, so the matcher cache
/// would otherwise keep a prepared matcher for every allele of every genome
/// until the search ends. A matcher is dropped after its last lookup; it is
/// a pure function of its sequence, so this never changes a result (an
/// undercount would only rebuild it under a fresh cache key).
struct MatcherUses<'a>(crate::reference::fxhash::HashMap<&'a str, AtomicUsize>);

impl<'a> MatcherUses<'a> {
    fn new(
        search_list: &HashMap<usize, GenomeSearch<'a>>,
        node_sequences: &[&'a str],
        dna_pool: &'a [String],
        by_member: &[Vec<(NodeIndex, u32)>],
    ) -> Self {
        // Count by address first: searches share their family's sequence and
        // merged alleles are interned, so few distinct strings get hashed.
        let mut by_address: crate::reference::fxhash::HashMap<(usize, usize), (&'a str, usize)> =
            Default::default();
        let mut add = |sequence: &'a str| {
            by_address
                .entry((sequence.as_ptr() as usize, sequence.len()))
                .or_insert((sequence, 0))
                .1 += 1;
        };
        for (&member, genome) in search_list {
            let member_entries = by_member.get(member).map(Vec::as_slice).unwrap_or(&[]);
            for &(node, _) in &genome.conflicts {
                if let Some(sequence) = lookup_merged(dna_pool, member_entries, node) {
                    add(sequence);
                }
            }
            for search in &genome.searches {
                add(node_sequences[search.node.index()]);
            }
        }
        let mut uses: crate::reference::fxhash::HashMap<&'a str, usize> = Default::default();
        for (sequence, count) in by_address.into_values() {
            *uses.entry(sequence).or_default() += count;
        }
        // Only track sequences looked up more than once; single-use sequences
        // bypass both the matcher cache and alignment cache entirely.
        Self(
            uses.into_iter()
                .filter(|&(_, count)| count >= 2)
                .map(|(sequence, count)| (sequence, AtomicUsize::new(count)))
                .collect(),
        )
    }

    #[inline]
    fn is_reused(&self, sequence: &str) -> bool {
        self.0.contains_key(sequence)
    }

    fn release(&self, cache: &RefindCache, sequence: &str) {
        if let Some(left) = self.0.get(sequence) {
            if left.fetch_sub(1, Ordering::AcqRel) == 1 {
                cache.matchers.remove(sequence);
            }
        }
    }
}

impl RefindCache {
    #[cfg(test)]
    fn new(budget: usize) -> Self {
        Self {
            matchers: DashMap::with_hasher(Default::default()),
            next_query_id: AtomicUsize::new(0),
            alignments: AlignmentCache::new(budget),
        }
    }

    fn new_with_admission(budget: usize) -> Self {
        Self {
            matchers: DashMap::with_hasher(Default::default()),
            next_query_id: AtomicUsize::new(0),
            alignments: AlignmentCache::new_with_admission(budget),
        }
    }

    fn get_with_uses(&self, sequence: &str, uses: Option<&MatcherUses<'_>>) -> Option<Arc<CachedMatcher>> {
        if sequence.is_empty() {
            return None;
        }
        if let Some(uses) = uses {
            if !uses.is_reused(sequence) {
                return Some(Arc::new(CachedMatcher {
                    id: self.next_query_id.fetch_add(1, Ordering::Relaxed),
                    matcher: RefindMatcher::new(sequence.as_bytes())
                        .expect("query is nonempty"),
                    cacheable: false,
                }));
            }
        }
        self.get(sequence)
    }

    fn get(&self, sequence: &str) -> Option<Arc<CachedMatcher>> {
        if sequence.is_empty() {
            return None;
        }
        if let Some(matcher) = self.matchers.get(sequence) {
            return Some(Arc::clone(&matcher));
        }
        Some(Arc::clone(
            self.matchers
                .entry(sequence.to_string())
                .or_insert_with(|| {
                    Arc::new(CachedMatcher {
                        id: self.next_query_id.fetch_add(1, Ordering::Relaxed),
                        matcher: RefindMatcher::new(sequence.as_bytes())
                            .expect("query is nonempty"),
                        cacheable: true,
                    })
                })
                .value(),
        ))
    }
}

struct CachedWindow {
    query_id: QueryKey,
    target: PackedWindow,
    result: Arc<OnceLock<StrandAlignments>>,
    reused: bool,
}

type StrandAlignments = [Option<RefindAlignment>; 2];
// A rejected strict search must not hide a hit from a more permissive search.
type QueryKey = (usize, WindowFilter);

/// A cached search window, stored two bits per base when it is pure
/// upper-case ACGT (as nearly all contig windows are) and verbatim otherwise.
/// Equality with a probe window is exact either way; packing only lets the
/// fixed cache budget hold about four times as many windows, so fewer
/// alignments are evicted and recomputed. The cache memoizes a pure function
/// of (query, window), so its capacity never changes a result.
struct PackedWindow {
    len: usize,
    packed: bool,
    data: Box<[u8]>,
}

const fn base_code(base: u8) -> u8 {
    match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

static BASE_CODES: [u8; 256] = {
    let mut table = [4u8; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = base_code(i as u8);
        i += 1;
    }
    table
};

/// The four ASCII bases encoded by one packed byte, as a little-endian word.
static PACKED_QUADS: [u32; 256] = {
    let mut table = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut word = 0u32;
        let mut k = 0;
        while k < 4 {
            word |= (b"ACGT"[(i >> (2 * k)) & 3] as u32) << (8 * k);
            k += 1;
        }
        table[i] = word;
        i += 1;
    }
    table
};

impl PackedWindow {
    fn new(target: &str) -> Self {
        let bytes = target.as_bytes();
        let mut data = Vec::with_capacity(bytes.len().div_ceil(4));
        let mut chunks = bytes.chunks_exact(4);
        let mut invalid = 0;
        for chunk in &mut chunks {
            let a = BASE_CODES[chunk[0] as usize];
            let b = BASE_CODES[chunk[1] as usize];
            let c = BASE_CODES[chunk[2] as usize];
            let d = BASE_CODES[chunk[3] as usize];
            invalid |= a | b | c | d;
            data.push(a | b << 2 | c << 4 | d << 6);
        }
        if !chunks.remainder().is_empty() {
            let mut tail = 0;
            for (i, &base) in chunks.remainder().iter().enumerate() {
                let code = BASE_CODES[base as usize];
                invalid |= code;
                tail |= code << (2 * i);
            }
            data.push(tail);
        }
        let packed = invalid < 4;
        Self {
            len: bytes.len(),
            packed,
            data: if packed {
                data.into_boxed_slice()
            } else {
                bytes.into()
            },
        }
    }

    fn stored_bytes(&self) -> usize {
        self.data.len()
    }

    fn matches(&self, target: &str) -> bool {
        let bytes = target.as_bytes();
        if bytes.len() != self.len {
            return false;
        }
        if !self.packed {
            return *self.data == *bytes;
        }
        let whole = bytes.len() / 4;
        for (chunk, &packed) in bytes.chunks_exact(4).zip(&self.data[..whole]) {
            let word = u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]);
            if word != PACKED_QUADS[usize::from(packed)] {
                return false;
            }
        }
        let tail = &bytes[whole * 4..];
        tail.is_empty() || {
            let packed = self.data[whole];
            tail.iter()
                .enumerate()
                .all(|(k, &base)| b"ACGT"[usize::from((packed >> (2 * k)) & 3)] == base)
        }
    }
}

#[derive(Default)]
struct AlignmentShard {
    windows: HashMap<u64, CachedWindow>,
    fifo: VecDeque<u64>,
    charged_bytes: usize,
    hits: usize,
    misses: usize,
    evictions: usize,
    contended: usize,
    races: usize,
}

#[derive(Default)]
struct AlignmentStats {
    hits: usize,
    misses: usize,
    evictions: usize,
    contended: usize,
    races: usize,
    charged_bytes: usize,
}

const ADMISSION_LOG2_BITS: u32 = 26; // 67,108,864 bits = 8 MiB
const ADMISSION_WORDS: usize = 1usize << (ADMISSION_LOG2_BITS - 6);
const ADMISSION_MASK: u64 = (1u64 << ADMISSION_LOG2_BITS) - 1;

#[inline]
fn hash_alignment_key(query_id: QueryKey, target: &str) -> u64 {
    const K: u64 = 0x517cc1b727220a95;
    let mut h = (query_id.0 as u64)
        .wrapping_mul(K)
        ^ (query_id.1 as u64).wrapping_mul(0x9e3779b97f4a7c15);
    let bytes = target.as_bytes();
    h = (h.rotate_left(5) ^ (bytes.len() as u64)).wrapping_mul(K);
    let mut chunks = bytes.chunks_exact(8);
    for chunk in chunks.by_ref() {
        let w = u64::from_le_bytes(chunk.try_into().unwrap());
        h = (h.rotate_left(5) ^ w).wrapping_mul(K);
    }
    let rem = chunks.remainder();
    if !rem.is_empty() {
        let mut tail = 0u64;
        for (i, &b) in rem.iter().enumerate() {
            tail |= (b as u64) << (8 * i);
        }
        h = (h.rotate_left(5) ^ tail).wrapping_mul(K);
    }
    // Murmur3 fmix64 finalizer for strong avalanche across shard + filter bits.
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ceb9fe1a85ec53);
    h ^= h >> 33;
    h
}

struct AlignmentCache {
    shards: [Mutex<AlignmentShard>; ALIGNMENT_CACHE_SHARDS],
    shard_budget: usize,
    admission: Option<Box<[AtomicU64]>>,
}

impl AlignmentCache {
    #[cfg(test)]
    fn new(budget: usize) -> Self {
        Self {
            shards: std::array::from_fn(|_| Mutex::default()),
            shard_budget: budget / ALIGNMENT_CACHE_SHARDS,
            admission: None,
        }
    }

    fn new_with_admission(budget: usize) -> Self {
        let admission = if budget >= ALIGNMENT_CACHE_SHARDS * ALIGNMENT_ENTRY_OVERHEAD {
            let mut words = Vec::with_capacity(ADMISSION_WORDS);
            words.resize_with(ADMISSION_WORDS, || AtomicU64::new(0));
            Some(words.into_boxed_slice())
        } else {
            None
        };
        Self {
            shards: std::array::from_fn(|_| Mutex::default()),
            shard_budget: budget / ALIGNMENT_CACHE_SHARDS,
            admission,
        }
    }

    fn get_or_align(
        &self,
        query_id: QueryKey,
        target: &str,
        align: impl FnOnce() -> StrandAlignments,
    ) -> StrandAlignments {
        let charge = target.len().saturating_add(ALIGNMENT_ENTRY_OVERHEAD);
        if charge > self.shard_budget {
            return align();
        }
        let key = hash_alignment_key(query_id, target);
        if let Some(bits) = &self.admission {
            let idx1 = (key & ADMISSION_MASK) as usize;
            let idx2 = ((key >> ADMISSION_LOG2_BITS) & ADMISSION_MASK) as usize;
            let m1 = 1u64 << (idx1 & 63);
            let m2 = 1u64 << (idx2 & 63);
            let prev1 = bits[idx1 >> 6].fetch_or(m1, Ordering::Relaxed);
            let prev2 = bits[idx2 >> 6].fetch_or(m2, Ordering::Relaxed);
            if (prev1 & m1) == 0 || (prev2 & m2) == 0 {
                return align();
            }
        }
        self.get_or_align_hashed(key, query_id, target, align)
    }

    fn get_or_align_hashed(
        &self,
        key: u64,
        query_id: QueryKey,
        target: &str,
        align: impl FnOnce() -> StrandAlignments,
    ) -> StrandAlignments {
        let shard = &self.shards[key as usize % self.shards.len()];
        let lock = || {
            shard.try_lock().unwrap_or_else(|| {
                let mut state = shard.lock();
                state.contended += 1;
                state
            })
        };
        let mut state = lock();
        if let Some(window) = state.windows.get_mut(&key) {
            if window.query_id == query_id && window.target.matches(target) {
                window.reused = true;
                let result = Arc::clone(&window.result);
                state.hits += 1;
                drop(state);
                return *result.get_or_init(align);
            }
            state.misses += 1;
            drop(state);
            return align();
        }
        state.misses += 1;
        drop(state);
        let stored = PackedWindow::new(target);
        let charge = stored
            .stored_bytes()
            .saturating_add(ALIGNMENT_ENTRY_OVERHEAD);
        debug_assert!(charge <= self.shard_budget);
        if charge > self.shard_budget {
            return align();
        }
        let mut state = lock();
        if let Some(window) = state.windows.get_mut(&key) {
            if window.query_id == query_id && window.target.matches(target) {
                window.reused = true;
                let result = Arc::clone(&window.result);
                state.races += 1;
                drop(state);
                return *result.get_or_init(align);
            }
            drop(state);
            return align();
        }
        while state.charged_bytes > self.shard_budget - charge {
            let oldest = state.fifo.pop_front().expect("charged cache is not empty");
            // A verified repeat earns one extra trip around the queue.
            let entry = state.windows.get_mut(&oldest).expect("FIFO key is cached");
            if std::mem::take(&mut entry.reused) {
                state.fifo.push_back(oldest);
                continue;
            }
            let evicted = state.windows.remove(&oldest).expect("FIFO key is cached");
            state.charged_bytes -= evicted.target.stored_bytes() + ALIGNMENT_ENTRY_OVERHEAD;
            state.evictions += 1;
        }
        // Publish the pending result before computing it. Neither the worker
        // nor another thread waiting for it holds the shard lock.
        let result = Arc::new(OnceLock::new());
        state.windows.insert(
            key,
            CachedWindow {
                query_id,
                target: stored,
                result: Arc::clone(&result),
                reused: false,
            },
        );
        state.fifo.push_back(key);
        state.charged_bytes += charge;
        drop(state);
        *result.get_or_init(align)
    }

    fn stats(&self) -> AlignmentStats {
        let mut stats = AlignmentStats::default();
        for shard in &self.shards {
            let state = shard.lock();
            stats.hits += state.hits;
            stats.misses += state.misses;
            stats.evictions += state.evictions;
            stats.contended += state.contended;
            stats.races += state.races;
            stats.charged_bytes += state.charged_bytes;
        }
        stats
    }
}

#[derive(Default)]
struct SearchScratch {
    alignment: RefindScratch,
    padded: String,
    prof: LocalProfile,
}

#[cfg(test)]
fn search_gff_file(
    gff_file: &str,
    search: &GenomeSearch<'_>,
    merged_sequences: &MergedSequences,
    member: usize,
    options: &RefindOptions,
    progress: Option<&ProgressBar>,
    cache: &RefindCache,
) -> Result<GenomeHits> {
    let empty: &[(NodeIndex, u32)] = &[];
    let member_merged = merged_sequences
        .by_member
        .get(member)
        .map(Vec::as_slice)
        .unwrap_or(empty);
    search_gff_file_impl(
        gff_file,
        search,
        &search.test_sequences,
        &merged_sequences.dna_pool,
        member_merged,
        member,
        options,
        progress,
        cache,
        true,
        None,
        None,
        None,
        &mut SearchScratch::default(),
    )
}

#[allow(clippy::too_many_arguments)]
fn search_gff_file_impl(
    gff_file: &str,
    search: &GenomeSearch<'_>,
    node_sequences: &[&str],
    dna_pool: &[String],
    member_merged: &[(NodeIndex, u32)],
    member: usize,
    options: &RefindOptions,
    progress: Option<&ProgressBar>,
    cache: &RefindCache,
    parallel_inner: bool,
    filter: Option<(&Graph<GeneNode, GeneEdge>, &ConflictFilterContext)>,
    uses: Option<&MatcherUses<'_>>,
    prof: Option<&RefindProfile>,
    scratch: &mut SearchScratch,
) -> Result<GenomeHits> {
    let t_gff = Instant::now();
    let raw_file = std::fs::read(gff_file)?;
    let mut markers = memchr::memmem::find_iter(&raw_file, b"##FASTA");
    let (Some(marker), None) = (markers.next(), markers.next()) else {
        anyhow::bail!("Expected one ##FASTA section when searching {}", gff_file);
    };
    let gff_str = std::str::from_utf8(&raw_file[..marker])
        .with_context(|| format!("Invalid UTF-8 in GFF section of {}", gff_file))?;
    let fb = &raw_file[marker + "##FASTA".len()..];

    // Index FASTA contig spans & lengths without copying unsearched contigs.
    let mut contig_names: Vec<String> = Vec::new();
    let mut contig_spans: Vec<(usize, usize, usize)> = Vec::new();
    let mut contig_name_to_idx: crate::reference::fxhash::HashMap<String, u32> = Default::default();
    {
        let mut fpos = 0usize;
        while let Some(rel) = memchr::memchr(b'>', &fb[fpos..]) {
            let hdr_start = fpos + rel;
            if hdr_start > fpos {
                let line_start = memchr::memrchr(b'\n', &fb[..hdr_start]).map_or(0, |p| p + 1);
                if fb[line_start..hdr_start].iter().any(|b| !b.is_ascii_whitespace()) {
                    fpos = hdr_start + 1;
                    continue;
                }
            }
            let hdr_end = memchr::memchr(b'\n', &fb[hdr_start..]).map_or(fb.len(), |r| hdr_start + r);
            let hdr = std::str::from_utf8(&fb[hdr_start + 1..hdr_end])
                .with_context(|| format!("Invalid UTF-8 in FASTA header of {}", gff_file))?;
            let id = hdr.split_whitespace().next().unwrap_or("").to_string();
            let seq_start = if hdr_end < fb.len() { hdr_end + 1 } else { fb.len() };
            let mut seq_end = fb.len();
            let mut scan = seq_start;
            while let Some(r2) = memchr::memchr(b'>', &fb[scan..]) {
                let cand = scan + r2;
                let ls = memchr::memrchr(b'\n', &fb[seq_start..cand]).map_or(seq_start, |p| seq_start + p + 1);
                if fb[ls..cand].iter().all(|b| b.is_ascii_whitespace()) {
                    seq_end = ls;
                    break;
                }
                scan = cand + 1;
            }
            if !id.is_empty() {
                let raw = &fb[seq_start..seq_end];
                let mut seq_len = 0usize;
                let mut p = 0usize;
                while p < raw.len() {
                    let nl = memchr::memchr(b'\n', &raw[p..]).map_or(raw.len(), |r| p + r);
                    seq_len += raw[p..nl].trim_ascii().len();
                    p = if nl < raw.len() { nl + 1 } else { raw.len() };
                }
                if let Some(&idx) = contig_name_to_idx.get(&id) {
                    contig_spans[idx as usize] = (seq_start, seq_end, seq_len);
                } else {
                    let idx = u32::try_from(contig_names.len()).context("Too many contigs in GFF")?;
                    contig_name_to_idx.insert(id.clone(), idx);
                    contig_names.push(id);
                    contig_spans.push((seq_start, seq_end, seq_len));
                }
            }
            fpos = seq_end;
        }
    }

    let mut needed_anchors: crate::reference::fxhash::HashSet<&str> =
        crate::reference::fxhash::HashSet::with_capacity_and_hasher(
            search.conflicts.len() + search.searches.len() * 2,
            Default::default(),
        );
    for &(_, anchor) in &search.conflicts {
        needed_anchors.insert(anchor);
    }
    for gene_search in &search.searches {
        for &anchor in gene_search.anchors(&search.anchor_pool) {
            needed_anchors.insert(anchor);
        }
    }
    let mut annotations: crate::reference::fxhash::HashMap<String, (u32, usize, usize)> =
        crate::reference::fxhash::HashMap::with_capacity_and_hasher(
            needed_anchors.len(),
            Default::default(),
        );
    for cds in gff_cds(gff_str, true)? {
        let id = cds
            .id
            .context("Missing CDS annotation ID in missing-gene search")?;
        let (start, end) = (cds.start, cds.end);
        let &contig_idx = contig_name_to_idx
            .get(cds.seqid)
            .with_context(|| format!("Missing contig {} in {}", cds.seqid, gff_file))?;
        let sequence_len = contig_spans[contig_idx as usize].2;
        // The initial reader already left an origin-spanning CDS out of the
        // pangenome. This second pass must do the same, or the search aborts
        // on a gene it will never use as an anchor.
        if end > sequence_len {
            log::warn!(
                "Skipping CDS {} on {} at {}..{}: end is past the contig ({} bp)",
                id,
                cds.seqid,
                start,
                end,
                sequence_len
            );
            continue;
        }
        if needed_anchors.contains(id) {
            annotations.insert(id.to_string(), (contig_idx, start, end));
        }
    }
    drop(needed_anchors);

    drop(contig_name_to_idx);

    let mut needs_rc = vec![false; contig_spans.len()];
    for &(node, anchor) in &search.conflicts {
        let &(contig_idx, _, _) = annotations
            .get(anchor)
            .with_context(|| format!("Missing conflict annotation {} in {}", anchor, gff_file))?;
        if lookup_merged(dna_pool, member_merged, node).is_some() {
            needs_rc[contig_idx as usize] = true;
        }
    }
    for gene_search in &search.searches {
        for &anchor in gene_search.anchors(&search.anchor_pool) {
            let &(contig_idx, _, _) = annotations.get(anchor).with_context(|| {
                format!("Missing neighbor annotation {} in {}", anchor, gff_file)
            })?;
            needs_rc[contig_idx as usize] = true;
        }
    }

    // Materialize only contigs that are actually searched, then release raw_file.
    let mut contig_seqs: Vec<String> = Vec::with_capacity(contig_spans.len());
    for (ci, &(seq_start, seq_end, seq_len)) in contig_spans.iter().enumerate() {
        if !needs_rc[ci] {
            contig_seqs.push(String::new());
            continue;
        }
        let raw = &fb[seq_start..seq_end];
        let mut seq_bytes = Vec::with_capacity(seq_len);
        let mut p = 0usize;
        while p < raw.len() {
            let nl = memchr::memchr(b'\n', &raw[p..]).map_or(raw.len(), |r| p + r);
            seq_bytes.extend_from_slice(raw[p..nl].trim_ascii());
            p = if nl < raw.len() { nl + 1 } else { raw.len() };
        }
        let seq = String::from_utf8(seq_bytes)
            .with_context(|| format!("Invalid UTF-8 in FASTA sequence of {}", gff_file))?;
        contig_seqs.push(seq);
    }
    drop(raw_file);

    let contig_ambig: Vec<Vec<usize>> = contig_seqs
        .iter()
        .enumerate()
        .map(|(ci, seq)| {
            if !needs_rc[ci] {
                return Vec::new();
            }
            find_ambig_positions(seq.as_bytes())
        })
        .collect();

    let rc_contigs: Vec<String> = contig_seqs
        .iter()
        .enumerate()
        .map(|(i, seq)| {
            if needs_rc[i] {
                reverse_complement(seq)
            } else {
                String::new()
            }
        })
        .collect();

    let resolve_conflict = |scratch: &mut SearchScratch,
                            node: NodeIndex,
                            anchor: &str|
     -> (NodeIndex, u32, usize, usize) {
        let &(contig_idx, start, end) = &annotations[anchor];
        let (loc_start, loc_end) = if let Some(sequence) = lookup_merged(dna_pool, member_merged, node) {
            let contig = &contig_seqs[contig_idx as usize];
            let reverse = &rc_contigs[contig_idx as usize];
            let contig_id = &contig_names[contig_idx as usize];
            let offset = start.saturating_sub(options.search_radius);
            let window_end = end.saturating_add(options.search_radius).min(contig.len());
            let min_match = (end - start) as f64 / sequence.len() as f64;
            let found = cache.get_with_uses(sequence, uses).and_then(|matcher| {
                search_prepared(
                    sequence,
                    &matcher,
                    contig,
                    reverse,
                    Some(&contig_ambig[contig_idx as usize]),
                    offset,
                    window_end,
                    min_match,
                    options.merge_id_thresh,
                    contig_id,
                    &cache.alignments,
                    scratch,
                    Some((start - 1, end)),
                )
            });
            if let Some(uses) = uses {
                uses.release(cache, sequence);
            }
            if let Some(found) = found {
                (found.start, found.end)
            } else {
                (offset, offset)
            }
        } else {
            (start - 1, end)
        };
        if let Some(progress) = progress {
            progress.inc(1);
        }
        (node, contig_idx, loc_start, loc_end)
    };

    if let Some(p) = prof {
        p.gff_ns.fetch_add(t_gff.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    let t_conf = Instant::now();
    // Keep only the last (node, anchor) per NodeIndex since locations.insert overwrites earlier ones.
    let mut seen_conflicts: crate::reference::fxhash::HashSet<NodeIndex> =
        crate::reference::fxhash::HashSet::with_capacity_and_hasher(
            search.conflicts.len(),
            Default::default(),
        );
    let mut active_conflicts: Vec<(NodeIndex, &str)> = Vec::with_capacity(search.conflicts.len());
    let mut skipped_conflicts = 0u64;
    for &(node, anchor) in search.conflicts.iter().rev() {
        if seen_conflicts.insert(node) {
            active_conflicts.push((node, anchor));
        } else {
            skipped_conflicts += 1;
            if let Some(uses) = uses {
                if let Some(sequence) = lookup_merged(dna_pool, member_merged, node) {
                    uses.release(cache, sequence);
                }
            }
        }
    }
    if skipped_conflicts > 0 {
        if let Some(progress) = progress {
            progress.inc(skipped_conflicts);
        }
    }
    let mut locations: crate::reference::fxhash::HashMap<NodeIndex, (u32, usize, usize)> =
        crate::reference::fxhash::HashMap::with_capacity_and_hasher(
            active_conflicts.len(),
            Default::default(),
        );
    if parallel_inner {
        let resolved: Vec<_> = active_conflicts
            .par_iter()
            .map_init(SearchScratch::default, |scratch, &(node, anchor)| {
                resolve_conflict(scratch, node, anchor)
            })
            .collect();
        for (node, contig_idx, start, end) in resolved {
            locations.insert(node, (contig_idx, start, end));
        }
    } else {
        for &(node, anchor) in &active_conflicts {
            let (node, contig_idx, start, end) = resolve_conflict(scratch, node, anchor);
            locations.insert(node, (contig_idx, start, end));
        }
    }

    if let Some(p) = prof {
        p.conflicts_ns.fetch_add(t_conf.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    let t_search = Instant::now();
    let resolve_search = |scratch: &mut SearchScratch,
                          gene_search: &GeneSearch|
     -> Option<(NodeIndex, u32, SearchHit)> {
        let query_seq = node_sequences[gene_search.node.index()];
        let mut best_hit: Option<(u32, SearchHit)> = None;
        let mut best_score = 0.0;
        let matcher = cache.get_with_uses(query_seq, uses);
        let mut windows = crate::reference::fxhash::HashSet::default();

        let anchors = gene_search.anchors(&search.anchor_pool);
        for &anchor in anchors {
            let &(contig_idx, start, end) = &annotations[anchor];
            let contig_seq = &contig_seqs[contig_idx as usize];
            let rc_contig = &rc_contigs[contig_idx as usize];
            let contig_id = &contig_names[contig_idx as usize];
            let offset = start.saturating_sub(options.search_radius);
            let window_end = end
                .saturating_add(options.search_radius)
                .min(contig_seq.len());
            // A repeated window has the same score and cannot win a strict tie.
            if anchors.len() > 1 && !windows.insert((contig_idx, offset, window_end)) {
                continue;
            }
            let found = matcher.as_ref().and_then(|matcher| {
                search_prepared(
                    query_seq,
                    matcher,
                    contig_seq,
                    rc_contig,
                    Some(&contig_ambig[contig_idx as usize]),
                    offset,
                    window_end,
                    options.prop_match,
                    options.pairwise_id_thresh,
                    contig_id,
                    &cache.alignments,
                    scratch,
                    None,
                )
            });
            if let Some(hit) = found {
                if hit.sequence.is_empty() {
                    continue;
                }
                let score = hit.sequence.len() as f64;
                if score > best_score {
                    best_score = score;
                    best_hit = Some((contig_idx, hit));
                }
            }
        }
        drop(matcher);
        if let Some(uses) = uses {
            uses.release(cache, query_seq);
        }

        let found = best_hit
            .filter(|(_, hit)| {
                !options.only_valid_genes
                    || crate::validation::is_valid_gene(
                        &hit.sequence,
                        &translate_refound(query_seq),
                    )
            })
            .map(|(contig_idx, hit)| (gene_search.node, contig_idx, hit));
        if let Some(progress) = progress {
            progress.inc(1);
        }
        found
    };

    let searched: Vec<_> = if parallel_inner {
        search
            .searches
            .par_iter()
            .map_init(SearchScratch::default, |scratch, gene_search| {
                resolve_search(scratch, gene_search)
            })
            .flatten()
            .collect()
    } else {
        search
            .searches
            .iter()
            .filter_map(|gene_search| resolve_search(scratch, gene_search))
            .collect()
    };

    let mut hits = Vec::with_capacity(searched.len());
    for (node, contig_idx, hit) in searched {
        locations.insert(node, (contig_idx, hit.start, hit.end));
        hits.push((node, hit));
    }

    if let Some(p) = prof {
        p.searches_ns.fetch_add(t_search.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
    let t_filt = Instant::now();
    if let Some((graph, filter_ctx)) = filter {
        let mut nodes: Vec<NodeIndex> = locations.keys().copied().collect();
        nodes.sort_by_key(|node| filter_ctx.rank[node.index()]);
        let mut coverage: crate::reference::fxhash::HashMap<u32, Coverage> = Default::default();
        let mut rejected = HashSet::new();
        let mut rejected_members = Vec::new();
        for node in nodes {
            let (contig_idx, start, end) = locations[&node];
            let max_length = filter_ctx.max_length[node.index()]
                .with_context(|| format!("Missing lengths for family {}", node.index()))?;
            let occupied = coverage.entry(contig_idx).or_default();
            if occupied.overlap(start, end) * 2 >= max_length {
                if graph[node].members.contains(&member) {
                    rejected_members.push(node);
                }
                rejected.insert(node);
            } else {
                occupied.insert(start, end);
            }
        }
        hits.retain(|(node, _)| !rejected.contains(node));
        if let Some(p) = prof {
            p.filter_ns.fetch_add(t_filt.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
        Ok(GenomeHits {
            hits,
            locations: BTreeMap::new(),
            rejected_members,
        })
    } else {
        let locations = locations
            .into_iter()
            .map(|(node, (contig_idx, start, end))| {
                (
                    node,
                    ConflictLocation {
                        contig: contig_names[contig_idx as usize].clone(),
                        start,
                        end,
                    },
                )
            })
            .collect();
        Ok(GenomeHits {
            hits,
            locations,
            rejected_members: Vec::new(),
        })
    }
}

#[cfg(test)]
fn search_both_strands(
    query: &str,
    contig: &str,
    reverse: &str,
    offset: usize,
    window_end: usize,
    prop_match: f64,
    threshold: f64,
    contig_id: &str,
) -> Option<SearchHit> {
    let cache = RefindCache::new(0);
    let matcher = cache.get(query)?;
    search_prepared(
        query,
        &matcher,
        contig,
        reverse,
        None,
        offset,
        window_end,
        prop_match,
        threshold,
        contig_id,
        &cache.alignments,
        &mut SearchScratch::default(),
        None,
    )
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn anchor_hamming_bound(query: &[u8], anchor: &[u8]) -> usize {
    if query.is_empty() || anchor.is_empty() {
        return usize::MAX;
    }
    let min_len = query.len().min(anchor.len());
    let diff = query.len().abs_diff(anchor.len());
    let mut prefix_mm = 0usize;
    for (&a, &b) in query[..min_len].iter().zip(&anchor[..min_len]) {
        prefix_mm += usize::from(a != b);
    }
    let best = prefix_mm + diff;
    if diff == 0 || best <= 8 {
        return best;
    }
    let mut suffix_mm = 0usize;
    for (&a, &b) in query[query.len() - min_len..].iter().zip(&anchor[anchor.len() - min_len..]) {
        suffix_mm += usize::from(a != b);
    }
    best.min(suffix_mm + diff)
}

fn search_prepared(
    query: &str,
    matcher: &CachedMatcher,
    contig: &str,
    reverse: &str,
    contig_ambig: Option<&[usize]>,
    offset: usize,
    window_end: usize,
    prop_match: f64,
    threshold: f64,
    contig_id: &str,
    cache: &AlignmentCache,
    scratch: &mut SearchScratch,
    anchor_span: Option<(usize, usize)>,
) -> Option<SearchHit> {
    if query.is_empty() || offset >= window_end {
        return None;
    }
    static PREFIX: once_cell::sync::Lazy<regex::Regex> =
        once_cell::sync::Lazy::new(|| regex::Regex::new(r"^[ACGTEX]*N{20}").unwrap());
    static SUFFIX: once_cell::sync::Lazy<regex::Regex> =
        once_cell::sync::Lazy::new(|| regex::Regex::new(r"N{20}[ACGTEX]*$").unwrap());
    let padding = query.len() / 2;
    let targets = [
        &contig[offset..window_end],
        &reverse[contig.len() - window_end..contig.len() - offset],
    ];
    let has_ambig = match contig_ambig {
        Some(ambig) => {
            if ambig.is_empty() {
                false
            } else {
                let idx = ambig.partition_point(|&p| p < offset);
                idx < ambig.len() && ambig[idx] < window_end
            }
        }
        None => targets[0].bytes().any(|b| BASE_CODES[usize::from(b)] >= 4),
    };
    let filter = matcher.matcher.window_filter(threshold, prop_match);
    let filter = if filter != WindowFilter::Full && has_ambig {
        WindowFilter::Full
    } else {
        filter
    };
    let fine = profile_fine_enabled();
    let t_hi = fine.then(Instant::now);
    let hi_spans: [crate::alignment::HighIdentitySpans; 2] = if filter == WindowFilter::HighIdentity {
        [
            matcher
                .matcher
                .locate_high_identity(targets[0].as_bytes(), &mut scratch.alignment),
            matcher
                .matcher
                .locate_high_identity(targets[1].as_bytes(), &mut scratch.alignment),
        ]
    } else {
        [
            crate::alignment::HighIdentitySpans::single(0, targets[0].len()),
            crate::alignment::HighIdentitySpans::single(0, targets[1].len()),
        ]
    };
    if let Some(t) = t_hi {
        if filter == WindowFilter::HighIdentity {
            scratch.prof.hi_locate_ns += t.elapsed().as_nanos() as u64;
            scratch.prof.hi_locate_calls += 1;
        }
    }
    if hi_spans[0].is_empty() && hi_spans[1].is_empty() {
        if fine {
            scratch.prof.hi_locate_reject += 1;
        }
        return None;
    }
    let canonical = usize::from(targets[1] < targets[0]);
    let t_ex = fine.then(Instant::now);
    let (exact_dom, exact_partial, exact_checked) = if matches!(
        filter,
        WindowFilter::HighCoverage | WindowFilter::Identity80 | WindowFilter::HighIdentity
    ) && threshold < 1.0
        && prop_match < 1.0
    {
        let anchor_rel = anchor_span.and_then(|(a_start, a_end)| {
            (a_start >= offset && a_end <= window_end && a_end - a_start == query.len())
                .then(|| [a_start - offset, window_end - a_end])
        });
        match matcher.matcher.dominant_exact_ordered(
            [targets[0].as_bytes(), targets[1].as_bytes()],
            [!hi_spans[0].is_empty(), !hi_spans[1].is_empty()],
            filter,
            anchor_rel,
        ) {
            ExactCheck::Dominant(res) => (Some([res[canonical], res[canonical ^ 1]]), [None, None], true),
            ExactCheck::Partial(partial) => (None, [partial[canonical], partial[canonical ^ 1]], true),
        }
    } else {
        (None, [None, None], false)
    };
    if let Some(t) = t_ex {
        scratch.prof.exact_dom_ns += t.elapsed().as_nanos() as u64;
        if exact_dom.is_some() {
            scratch.prof.exact_dom_hits += 1;
        }
    }
    let alignments = exact_dom.unwrap_or_else(|| {
        let mut compute = || {
            let mut align = |strand: usize| {
                let span = hi_spans[strand];
                if span.is_empty() { return None; }
                if let Some(hit) = exact_partial[canonical ^ strand] {
                    return Some(hit);
                }
                if filter == WindowFilter::HighIdentity {
                    let core = targets[strand].as_bytes();
                    let t_s = fine.then(Instant::now);
                    let res = matcher.matcher.align_high_identity_span(
                        core,
                        span,
                        exact_checked,
                        &mut scratch.alignment,
                        &mut scratch.padded,
                    );
                    if let Some(t) = t_s {
                        scratch.prof.align_hi_span_ns += t.elapsed().as_nanos() as u64;
                        scratch.prof.align_hi_span_calls += 1;
                    }
                    if let Some(definitive) = res {
                        return definitive;
                    }
                }
                let t_w = fine.then(Instant::now);
                let mut limit_hint = if let Some((a_start, a_end)) = anchor_span {
                    if a_start >= offset && a_end <= window_end && !has_ambig {
                        let slice = if strand == 0 {
                            &contig.as_bytes()[a_start..a_end]
                        } else {
                            &reverse.as_bytes()[contig.len() - a_end..contig.len() - a_start]
                        };
                        anchor_hamming_bound(query.as_bytes(), slice)
                    } else {
                        usize::MAX
                    }
                } else {
                    usize::MAX
                };
                if limit_hint > 16
                    && matches!(filter, WindowFilter::Identity80 | WindowFilter::HighCoverage)
                    && !has_ambig
                {
                    if let Some((a_start, a_end)) = anchor_span {
                        if a_start >= offset && a_end <= window_end && targets[strand].len() > query.len() * 3 {
                            let extra = query.len() + 64;
                            let (rel_lo, rel_hi) = if strand == 0 {
                                (
                                    (a_start - offset).saturating_sub(extra),
                                    (a_end - offset).saturating_add(extra).min(targets[0].len()),
                                )
                            } else {
                                let tlen = targets[1].len();
                                let r_start = window_end - a_end;
                                let r_end = window_end - a_start;
                                (
                                    r_start.saturating_sub(extra),
                                    r_end.saturating_add(extra).min(tlen),
                                )
                            };
                            let local = &targets[strand].as_bytes()[rel_lo..rel_hi];
                            limit_hint = matcher.matcher.local_distance_hint(
                                local,
                                &mut scratch.alignment,
                                filter,
                                limit_hint,
                            );
                        }
                    }
                }
                pad_target(&mut scratch.padded, targets[strand], padding);
                let res = matcher.matcher.align_window_hint(
                    scratch.padded.as_bytes(),
                    &mut scratch.alignment,
                    filter,
                    exact_checked,
                    limit_hint,
                );
                if let Some(t) = t_w {
                    scratch.prof.align_win_ns += t.elapsed().as_nanos() as u64;
                    scratch.prof.align_win_calls += 1;
                    match filter {
                        WindowFilter::HighIdentity => scratch.prof.align_win_hi += 1,
                        WindowFilter::Identity80 => scratch.prof.align_win_id80 += 1,
                        WindowFilter::HighCoverage => scratch.prof.align_win_hc += 1,
                        WindowFilter::Full => scratch.prof.align_win_full += 1,
                    }
                }
                res
            };
            let first = align(canonical);
            let second = if targets[0] == targets[1] {
                first
            } else {
                align(canonical ^ 1)
            };
            [first, second]
        };
        if matcher.cacheable {
            cache.get_or_align((matcher.id, filter), targets[canonical], compute)
        } else {
            compute()
        }
    });
    let mut best = None;
    let mut best_score = 0.0;
    for (strand, target) in targets.iter().enumerate() {
        let Some(alignment) = alignments[canonical ^ strand] else {
            continue;
        };
        let masked = has_ambig && target.contains("NNNNNNNNNNNNNNNNNNNN");
        let (base, start, end) =
            if !masked && alignment.start >= padding && alignment.end <= padding + target.len() {
                (*target, alignment.start - padding, alignment.end - padding)
            } else {
                pad_target(&mut scratch.padded, target, padding);
                (scratch.padded.as_str(), alignment.start, alignment.end)
            };
        let mut variants = [
            Cow::Borrowed(base),
            Cow::Borrowed(base),
            Cow::Borrowed(base),
        ];
        let count = if masked {
            for (variant, pattern) in variants[1..].iter_mut().zip([&*PREFIX, &*SUFFIX]) {
                *variant =
                    pattern.replace(base, |caps: &regex::Captures<'_>| "X".repeat(caps[0].len()));
            }
            3
        } else {
            1
        };
        for variant in &variants[..count] {
            let segment = &variant[start..end];
            let n_x = segment.bytes().filter(|&b| b == b'X').count();
            let n_e = segment.bytes().filter(|&b| b == b'E').count();
            let length = segment.len() - n_x - n_e;
            let bases = segment.bytes().filter(|b| b"ACGT".contains(b)).count();
            if length as f64 / query.len() as f64 <= prop_match
                || bases as f64 / query.len() as f64 <= prop_match
            {
                continue;
            }
            let adjusted =
                alignment.distance as f64 - alignment.terminal_insertions as f64 - n_x as f64;
            let identity = 1.0 - adjusted / length as f64;
            let score = identity * length as f64;
            if identity <= threshold || score <= best_score {
                continue;
            }
            let (start, end) = if strand == 0 {
                (alignment.start, alignment.end)
            } else {
                let padded_len = target.len() + 2 * padding;
                (padded_len - alignment.end, padded_len - alignment.start)
            };
            let sequence = segment
                .replace(['X', 'E'], "N")
                .trim_matches('N')
                .to_string();
            best_score = score;
            best = Some(SearchHit {
                sequence,
                contig: contig_id.to_string(),
                start: offset + start.saturating_sub(padding).min(target.len()),
                end: offset + end.saturating_sub(padding).min(target.len()),
                strand: strand == 0,
            });
        }
    }
    best
}

fn pad_target(padded: &mut String, target: &str, padding: usize) {
    padded.clear();
    padded.extend(std::iter::repeat('E').take(padding));
    padded.push_str(target);
    padded.extend(std::iter::repeat('E').take(padding));
}

/// Compact clustering identifier -> original annotation identifier map.
///
/// Stores annotation strings in a single contiguous byte arena and packs
/// canonical `genome_scaffold_gene` keys into `(u32, u32, u32)` to avoid
/// per-entry heap `String` allocations. Only ever queried with `get`, never
/// iterated, so the fixed hasher cannot affect any output.
#[derive(Default, Debug)]
pub struct AnnotationIds {
    arena: Vec<u8>,
    packed: crate::reference::fxhash::HashMap<(u32, u32, u32), u64>,
    other: crate::reference::fxhash::HashMap<String, u64>,
    overflow: HashMap<String, String>,
}

impl AnnotationIds {
    const LEN_MASK: u64 = 0xFFFF;
    const MAX_ARENA_LEN: usize = u16::MAX as usize;
    const MAX_ARENA_OFFSET: u64 = (1u64 << 48) - 1;

    pub fn insert(&mut self, key: &str, value: &str) {
        let len = value.len();
        let offset = self.arena.len() as u64;
        if len <= Self::MAX_ARENA_LEN && offset <= Self::MAX_ARENA_OFFSET {
            self.arena.extend_from_slice(value.as_bytes());
            let span = (offset << 16) | (len as u64);
            if !self.overflow.is_empty() {
                self.overflow.remove(key);
            }
            if let Some(packed_key) = crate::network::parse_packed_seq_id(key) {
                self.packed.insert(packed_key, span);
            } else {
                self.other.insert(key.to_string(), span);
            }
        } else {
            if let Some(packed_key) = crate::network::parse_packed_seq_id(key) {
                self.packed.remove(&packed_key);
            } else {
                self.other.remove(key);
            }
            self.overflow.insert(key.to_string(), value.to_string());
        }
    }

    /// Index a data row using the same one-based line numbers as a full load.
    pub fn insert_csv_line(&mut self, file: &str, line_number: usize, line: &str) -> Result<()> {
        let mut fields = line.split(',');
        let id = fields
            .nth(2)
            .filter(|id| !id.is_empty())
            .with_context(|| format!("Missing clustering ID in {file} at line {line_number}"))?;
        let annotation = fields
            .next()
            .filter(|id| !id.is_empty())
            .with_context(|| format!("Missing annotation ID in {file} at line {line_number}"))?;
        self.insert(id, annotation);
        Ok(())
    }

    #[inline]
    fn decode(&self, span: u64) -> &str {
        let offset = (span >> 16) as usize;
        let len = (span & Self::LEN_MASK) as usize;
        std::str::from_utf8(&self.arena[offset..offset + len])
            .expect("arena stores valid UTF-8 strings")
    }

    #[inline]
    pub fn get(&self, key: &str) -> Option<&str> {
        if let Some(packed_key) = crate::network::parse_packed_seq_id(key) {
            if let Some(&span) = self.packed.get(&packed_key) {
                return Some(self.decode(span));
            }
        } else if let Some(&span) = self.other.get(key) {
            return Some(self.decode(span));
        }
        if !self.overflow.is_empty() {
            return self.overflow.get(key).map(String::as_str);
        }
        None
    }

    pub fn extend_from(&mut self, other: AnnotationIds) {
        if other.is_empty() {
            return;
        }
        let base_offset = self.arena.len() as u64;
        let can_bulk = base_offset + (other.arena.len() as u64) <= Self::MAX_ARENA_OFFSET
            && self.overflow.is_empty()
            && other.overflow.is_empty();
        if can_bulk {
            self.arena.extend_from_slice(&other.arena);
            self.packed.reserve(other.packed.len());
            let shift = base_offset << 16;
            for (k, span) in other.packed {
                self.packed.insert(k, span + shift);
            }
            if !other.other.is_empty() {
                self.other.reserve(other.other.len());
                for (k, span) in other.other {
                    self.other.insert(k, span + shift);
                }
            }
            return;
        }
        for (k, span) in &other.packed {
            let v = other.decode(*span);
            let ks = format!("{}_{}_{}", k.0, k.1, k.2);
            self.insert(&ks, v);
        }
        for (k, span) in &other.other {
            self.insert(k, other.decode(*span));
        }
        for (k, v) in other.overflow {
            self.insert(&k, &v);
        }
    }

    pub fn len(&self) -> usize {
        self.packed.len() + self.other.len() + self.overflow.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl std::ops::Index<&str> for AnnotationIds {
    type Output = str;

    fn index(&self, key: &str) -> &Self::Output {
        self.get(key).expect("no entry found for key")
    }
}

impl PartialEq for AnnotationIds {
    fn eq(&self, other: &Self) -> bool {
        if self.len() != other.len()
            || self.packed.len() != other.packed.len()
            || self.other.len() != other.other.len()
            || self.overflow != other.overflow
        {
            return false;
        }
        self.packed.iter().all(|(k, &span)| {
            other
                .packed
                .get(k)
                .is_some_and(|&ospan| self.decode(span) == other.decode(ospan))
        }) && self.other.iter().all(|(k, &span)| {
            other
                .other
                .get(k)
                .is_some_and(|&ospan| self.decode(span) == other.decode(ospan))
        })
    }
}

impl Eq for AnnotationIds {}

/// Map clustering identifiers to original annotation identifiers.
pub fn load_annotation_ids(gene_data_file: &str) -> Result<AnnotationIds> {
    load_annotation_ids_from(gene_data_file, AnnotationIds::default(), 0, 0).map(|(ids, _)| ids)
}

/// Continue `load_annotation_ids` on the part of `gene_data_file` starting
/// at byte `offset`, which must be the start of line number `first_line`
/// (zero-based), with `id_to_gff` holding the result for the lines before.
/// The result is exactly that of `load_annotation_ids` on the whole file.
/// Also returns the total number of lines read.
pub fn load_annotation_ids_from(
    gene_data_file: &str,
    mut id_to_gff: AnnotationIds,
    offset: u64,
    first_line: usize,
) -> Result<(AnnotationIds, usize)> {
    let mut lines = LineReader::open_at(gene_data_file, offset)?;

    let mut i = first_line;
    while let Some(line) = lines.next_line() {
        if i == 0 {
            // Like the original `enumerate` loop, the header is skipped
            // before its read result is inspected.
            i += 1;
            continue;
        }
        id_to_gff.insert_csv_line(gene_data_file, i + 1, line?)?;
        i += 1;
    }

    Ok((id_to_gff, i))
}

fn build_search_list<'a, M: crate::output::StringLookup + Sync>(
    graph: &'a Graph<GeneNode, GeneEdge>,
    id_to_gff: &'a M,
) -> Result<(HashMap<usize, GenomeSearch<'a>>, Vec<&'a str>)> {
    const SEARCH_SHARDS: usize = 64;
    const DENSE_MEMBER_LIMIT: usize = 262_144;

    let bound = petgraph::visit::NodeIndexable::node_bound(graph);
    let mut is_query = vec![false; bound];
    let mut node_sequences: Vec<&'a str> = vec![""; bound];
    let mut query_nodes: Vec<NodeIndex> = Vec::new();
    for node_idx in graph.node_indices() {
        let node = &graph[node_idx];
        if node.dna.is_empty() {
            continue;
        }
        let query_seq = node.dna.get(node.max_len_id).with_context(|| {
            format!(
                "Invalid representative DNA index for node {}",
                node_idx.index()
            )
        })?;
        if query_seq.is_empty() {
            continue;
        }
        is_query[node_idx.index()] = true;
        node_sequences[node_idx.index()] = query_seq.as_str();
        query_nodes.push(node_idx);
    }
    if query_nodes.is_empty() {
        return Ok((HashMap::new(), node_sequences));
    }

    // Resolve exactly those nodes adjacent to at least one valid query node
    // (preserving isolated-node exclusion parity with the serial loop).
    let resolve_nodes: Vec<NodeIndex> = (0..bound)
        .into_par_iter()
        .filter_map(|i| {
            let node = NodeIndex::new(i);
            graph.node_weight(node)?;
            graph
                .neighbors(node)
                .any(|u| is_query[u.index()])
                .then_some(node)
        })
        .collect();

    let resolved_pairs: Result<Vec<(NodeIndex, Box<[(usize, &'a str)]>)>> = resolve_nodes
        .par_iter()
        .map(|&neighbor_idx| {
            let neighbor = &graph[neighbor_idx];
            let mut ids = Vec::with_capacity(neighbor.seq_ids.len());
            for seq_id in &neighbor.seq_ids {
                let member = seq_id
                    .split('_')
                    .next()
                    .and_then(|s| s.parse::<usize>().ok())
                    .with_context(|| format!("Invalid genome ID in sequence {}", seq_id))?;
                let gff_id = id_to_gff.get_str(seq_id).with_context(|| {
                    format!("Missing original annotation ID for {}", seq_id)
                })?;
                ids.push((member, gff_id));
            }
            Ok((neighbor_idx, ids.into_boxed_slice()))
        })
        .collect();
    let resolved_pairs = resolved_pairs?;

    let mut resolved: Vec<Box<[(usize, &'a str)]>> = vec![Box::default(); bound];
    for (node, ids) in resolved_pairs {
        resolved[node.index()] = ids;
    }

    let mut shard_maps: Vec<HashMap<usize, GenomeSearch<'a>>> =
        (0..SEARCH_SHARDS).map(|_| HashMap::new()).collect();

    // Phase A: partition conflict locations by genome shard in 4 waves so
    // transient conflict buffers stay small, then sort/dedup and drop immediately.
    let threads = rayon::current_num_threads().max(1);
    let conflict_wave_size = resolve_nodes.len().div_ceil(4).max(1);
    for wave in resolve_nodes.chunks(conflict_wave_size) {
        let sub_size = wave.len().div_ceil(threads).max(1);
        let conflict_chunks: Vec<Vec<Vec<(usize, NodeIndex, &'a str)>>> = wave
            .par_chunks(sub_size)
            .map(|chunk| {
                let mut by_shard: Vec<Vec<(usize, NodeIndex, &'a str)>> =
                    (0..SEARCH_SHARDS).map(|_| Vec::new()).collect();
                for &neighbor_idx in chunk {
                    for &(member, gff_id) in &resolved[neighbor_idx.index()] {
                        by_shard[member % SEARCH_SHARDS].push((member, neighbor_idx, gff_id));
                    }
                }
                by_shard
            })
            .collect();
        shard_maps
            .par_iter_mut()
            .enumerate()
            .for_each(|(s, map)| {
                for c_chunk in &conflict_chunks {
                    for &(member, neighbor_idx, gff_id) in &c_chunk[s] {
                        map.entry(member)
                            .or_default()
                            .conflicts
                            .push((neighbor_idx, gff_id));
                    }
                }
            });
    }
    shard_maps.par_iter_mut().for_each(|map| {
        for genome in map.values_mut() {
            genome.conflicts.sort_unstable();
            genome.conflicts.dedup();
            genome.conflicts.shrink_to_fit();
        }
    });

    // Phase B: emit searches in 8 contiguous waves (preserving exact NodeIndex
    // order within and across waves) and merge each wave into shard_maps before
    // dropping it, capping transient RAM at ~1/8th.
    struct SearchChunk<'a> {
        by_shard: Vec<Vec<(usize, GeneSearch)>>,
        anchors: Vec<&'a str>,
    }
    let query_wave_size = query_nodes.len().div_ceil(8).max(1);
    for wave in query_nodes.chunks(query_wave_size) {
        let sub_size = wave.len().div_ceil(threads).max(1);
        let search_chunks: Vec<SearchChunk<'a>> = wave
            .par_chunks(sub_size)
            .map(|chunk| {
                let mut by_shard: Vec<Vec<(usize, GeneSearch)>> =
                    (0..SEARCH_SHARDS).map(|_| Vec::new()).collect();
                let mut anchors: Vec<&'a str> = Vec::new();
                let mut member_gen: Vec<u32> = Vec::new();
                let mut epoch = 0u32;
                let mut pairs: Vec<(usize, &'a str)> = Vec::new();

                for &node_idx in chunk {
                    let node = &graph[node_idx];
                    epoch = epoch.wrapping_add(1);
                    if epoch == 0 {
                        member_gen.fill(0);
                        epoch = 1;
                    }
                    let mut has_sparse = false;
                    for &m in &node.members {
                        if m < DENSE_MEMBER_LIMIT {
                            if m >= member_gen.len() {
                                member_gen.resize(m + 1, 0);
                            }
                            member_gen[m] = epoch;
                        } else {
                            has_sparse = true;
                        }
                    }

                    pairs.clear();
                    for neighbor_idx in graph.neighbors(node_idx) {
                        for &(member, gff_id) in &resolved[neighbor_idx.index()] {
                            let present = if member < DENSE_MEMBER_LIMIT {
                                member < member_gen.len() && member_gen[member] == epoch
                            } else if has_sparse {
                                node.members.contains(&member)
                            } else {
                                false
                            };
                            if !present {
                                pairs.push((member, gff_id));
                            }
                        }
                    }
                    if pairs.is_empty() {
                        continue;
                    }
                    pairs.sort_unstable();
                    pairs.dedup();
                    let mut i = 0;
                    while i < pairs.len() {
                        let member = pairs[i].0;
                        let start = anchors.len() as u32;
                        while i < pairs.len() && pairs[i].0 == member {
                            anchors.push(pairs[i].1);
                            i += 1;
                        }
                        let len = (anchors.len() as u32) - start;
                        by_shard[member % SEARCH_SHARDS].push((
                            member,
                            GeneSearch {
                                node: node_idx,
                                anchor_start: start,
                                anchor_len: len,
                            },
                        ));
                    }
                }

                SearchChunk { by_shard, anchors }
            })
            .collect();

        shard_maps
            .par_iter_mut()
            .enumerate()
            .for_each(|(s, map)| {
                for chunk in &search_chunks {
                    for &(member, gs) in &chunk.by_shard[s] {
                        map.entry(member).or_default().push_search_node(
                            gs.node,
                            gs.anchors(&chunk.anchors),
                        );
                    }
                }
            });
    }

    shard_maps.par_iter_mut().for_each(|map| {
        for genome in map.values_mut() {
            genome.searches.shrink_to_fit();
            genome.anchor_pool.shrink_to_fit();
        }
    });

    let total_genomes: usize = shard_maps.iter().map(HashMap::len).sum();
    let mut search_list = HashMap::with_capacity(total_genomes);
    for shard_map in shard_maps {
        search_list.extend(shard_map);
    }

    Ok((search_list, node_sequences))
}

fn load_merged_sequences(
    graph: &Graph<GeneNode, GeneEdge>,
    gene_data_file: &str,
) -> Result<MergedSequences> {
    const MERGED_SHARDS: usize = 64;

    let merged_nodes: Vec<NodeIndex> = graph
        .node_indices()
        .filter(|&node| graph[node].centroid.len() > 1 || graph[node].merged_dna)
        .collect();
    if merged_nodes.is_empty() {
        return Ok(MergedSequences::default());
    }

    let node_chunk_size = merged_nodes
        .len()
        .div_ceil(rayon::current_num_threads().max(1))
        .max(1);
    let extracted: Vec<(Vec<Vec<((u32, u32, u32), NodeIndex)>>, Vec<(&str, NodeIndex)>)> =
        merged_nodes
            .par_chunks(node_chunk_size)
            .map(|chunk| {
                let mut packed_by_shard: Vec<Vec<((u32, u32, u32), NodeIndex)>> =
                    (0..MERGED_SHARDS).map(|_| Vec::new()).collect();
                let mut other = Vec::new();
                for &node in chunk {
                    for id in &graph[node].seq_ids {
                        if let Some(key) = crate::network::parse_packed_seq_id(id) {
                            packed_by_shard[(key.0 as usize) % MERGED_SHARDS].push((key, node));
                        } else {
                            other.push((id.as_str(), node));
                        }
                    }
                }
                (packed_by_shard, other)
            })
            .collect();

    let packed_shards: Result<Vec<crate::reference::fxhash::HashMap<(u32, u32, u32), NodeIndex>>> =
        (0..MERGED_SHARDS)
            .into_par_iter()
            .map(|s| {
                let cap: usize = extracted.iter().map(|(p, _)| p[s].len()).sum();
                let mut map: crate::reference::fxhash::HashMap<(u32, u32, u32), NodeIndex> =
                    crate::reference::fxhash::HashMap::with_capacity_and_hasher(
                        cap,
                        Default::default(),
                    );
                for (p, _) in &extracted {
                    for &(key, node) in &p[s] {
                        if map.insert(key, node).is_some() {
                            anyhow::bail!(
                                "Sequence {}_{}_{} belongs to multiple merged nodes",
                                key.0,
                                key.1,
                                key.2
                            );
                        }
                    }
                }
                Ok(map)
            })
            .collect();
    let packed_shards = packed_shards?;

    let mut other_ids: crate::reference::fxhash::HashMap<&str, NodeIndex> = Default::default();
    for (_, other) in &extracted {
        for &(id, node) in other {
            if other_ids.insert(id, node).is_some() {
                anyhow::bail!("Sequence {} belongs to multiple merged nodes", id);
            }
        }
    }
    drop(extracted);

    let total_merged: usize =
        packed_shards.iter().map(|s| s.len()).sum::<usize>() + other_ids.len();
    if total_merged == 0 {
        return Ok(MergedSequences::default());
    }

    let mut lines = LineReader::open(gene_data_file)?;
    let has_header = match lines.next_line() {
        None => false,
        Some(line) => {
            line?;
            true
        }
    };
    const DNA_SHARDS: usize = 64;
    const DNA_SHIFT: u32 = 26;
    const DNA_MASK: u32 = (1 << DNA_SHIFT) - 1;
    let dna_shard_of = |s: &str| -> usize {
        use std::hash::{Hash, Hasher};
        let mut h = crate::reference::fxhash::FxHasher::default();
        s.hash(&mut h);
        (h.finish() as usize) & (DNA_SHARDS - 1)
    };
    let mut dna_shards: Vec<crate::reference::fxhash::HashMap<String, u32>> =
        (0..DNA_SHARDS).map(|_| Default::default()).collect();

    if !has_header {
        anyhow::bail!("Missing gene metadata for merged nodes");
    }

    let body_start = lines.position();
    drop(lines);
    let threads = rayon::current_num_threads().max(1);
    let ranges = crate::line_reader::line_chunks(
        gene_data_file,
        body_start,
        threads.saturating_mul(4).min(64),
    )?;
    let packed_ref = &packed_shards;
    let other_ref = &other_ids;
    struct MergedChunk {
        pool: Vec<String>,
        packed_by_shard: Vec<Vec<((u32, u32, u32), NodeIndex, u32)>>,
        other_by_shard: Vec<Vec<(String, usize, NodeIndex, u32)>>,
    }
    struct ShardAcc {
        seen_packed: crate::reference::fxhash::HashSet<(u32, u32, u32)>,
        seen_other: crate::reference::fxhash::HashSet<String>,
        entries: crate::reference::fxhash::HashMap<(usize, NodeIndex), u32>,
        found: usize,
        max_member: usize,
    }
    let mut shard_accs: Vec<ShardAcc> = (0..MERGED_SHARDS)
        .map(|s| {
            let expected = packed_shards[s].len();
            ShardAcc {
                seen_packed: crate::reference::fxhash::HashSet::with_capacity_and_hasher(
                    expected,
                    Default::default(),
                ),
                seen_other: Default::default(),
                entries: crate::reference::fxhash::HashMap::with_capacity_and_hasher(
                    expected,
                    Default::default(),
                ),
                found: 0,
                max_member: 0,
            }
        })
        .collect();

    for wave in ranges.chunks(threads) {
        let chunks: Result<Vec<MergedChunk>> = wave
            .par_iter()
            .map(|&(start, end)| {
                let mut local_index: crate::reference::fxhash::HashMap<String, u32> =
                    Default::default();
                let mut packed_by_shard: Vec<Vec<((u32, u32, u32), NodeIndex, u32)>> =
                    (0..MERGED_SHARDS).map(|_| Vec::new()).collect();
                let mut other_by_shard: Vec<Vec<(String, usize, NodeIndex, u32)>> =
                    (0..MERGED_SHARDS).map(|_| Vec::new()).collect();
                let mut reader = LineReader::open_range(gene_data_file, start, end)?;
                while let Some(line) = reader.next_line() {
                    let line = line?;
                    let mut fields = [""; 7];
                    let mut field_count = 0;
                    for f in line.splitn(7, ',') {
                        fields[field_count] = f;
                        field_count += 1;
                    }
                    if field_count < 6 {
                        anyhow::bail!("Invalid gene metadata in {}", gene_data_file);
                    }
                    let packed = crate::network::parse_packed_seq_id(fields[2]);
                    let node = if let Some(key) = packed {
                        packed_ref[(key.0 as usize) % MERGED_SHARDS]
                            .get(&key)
                            .copied()
                    } else {
                        other_ref.get(fields[2]).copied()
                    };
                    let Some(node) = node else {
                        continue;
                    };
                    let seq = fields[5];
                    let local_id = if let Some(&id) = local_index.get(seq) {
                        id
                    } else {
                        let id = u32::try_from(local_index.len())
                            .context("Too many unique merged DNA sequences")?;
                        local_index.insert(seq.to_string(), id);
                        id
                    };
                    if let Some(key) = packed {
                        packed_by_shard[(key.0 as usize) % MERGED_SHARDS].push((key, node, local_id));
                    } else {
                        let member: usize = fields[2]
                            .split('_')
                            .next()
                            .context("Missing member in sequence ID")?
                            .parse()?;
                        other_by_shard[member % MERGED_SHARDS].push((
                            fields[2].to_string(),
                            member,
                            node,
                            local_id,
                        ));
                    }
                }
                let mut pool = vec![String::new(); local_index.len()];
                for (seq, id) in local_index {
                    pool[id as usize] = seq;
                }
                Ok(MergedChunk {
                    pool,
                    packed_by_shard,
                    other_by_shard,
                })
            })
            .collect();
        let mut chunks = chunks?;

        // Partition each chunk's local DNA pool into 64 hash shards and intern in parallel.
        let mut chunk_lens = Vec::with_capacity(chunks.len());
        let partitioned: Vec<Vec<Vec<(u32, String)>>> = chunks
            .par_iter_mut()
            .map(|chunk| {
                let pool = std::mem::take(&mut chunk.pool);
                let mut by_dna_shard: Vec<Vec<(u32, String)>> =
                    (0..DNA_SHARDS).map(|_| Vec::new()).collect();
                for (local_id, seq) in pool.into_iter().enumerate() {
                    let h = dna_shard_of(&seq);
                    by_dna_shard[h].push((local_id as u32, seq));
                }
                by_dna_shard
            })
            .collect();
        for p in &partitioned {
            chunk_lens.push(p.iter().map(Vec::len).sum::<usize>());
        }
        let shard_remaps: Result<Vec<Vec<(usize, u32, u32)>>> = dna_shards
            .par_iter_mut()
            .enumerate()
            .map(|(h, shard)| {
                let mut out = Vec::new();
                for (chunk_idx, part) in partitioned.iter().enumerate() {
                    for (local_id, seq) in &part[h] {
                        let sid = if let Some(&id) = shard.get(seq.as_str()) {
                            id
                        } else {
                            let id = u32::try_from(shard.len())
                                .context("Too many unique merged DNA sequences")?;
                            if id > DNA_MASK {
                                anyhow::bail!("Too many unique merged DNA sequences");
                            }
                            shard.insert(seq.clone(), id);
                            id
                        };
                        out.push((chunk_idx, *local_id, ((h as u32) << DNA_SHIFT) | sid));
                    }
                }
                Ok(out)
            })
            .collect();
        drop(partitioned);
        let shard_remaps = shard_remaps?;
        let mut remaps: Vec<Vec<u32>> = chunk_lens.into_iter().map(|n| vec![0u32; n]).collect();
        for list in shard_remaps {
            for (chunk_idx, local_id, encoded) in list {
                remaps[chunk_idx][local_id as usize] = encoded;
            }
        }

        let merge_res: Result<()> = shard_accs
            .par_iter_mut()
            .enumerate()
            .try_for_each(|(s, acc)| {
                for (chunk_idx, chunk) in chunks.iter().enumerate() {
                    let remap = &remaps[chunk_idx];
                    for &(key, node, local_id) in &chunk.packed_by_shard[s] {
                        if !acc.seen_packed.insert(key) {
                            anyhow::bail!("Duplicate gene metadata for sequence in merged node");
                        }
                        acc.found += 1;
                        let member = key.0 as usize;
                        if member > acc.max_member {
                            acc.max_member = member;
                        }
                        match acc.entries.entry((member, node)) {
                            std::collections::hash_map::Entry::Vacant(slot) => {
                                slot.insert(remap[local_id as usize]);
                            }
                            std::collections::hash_map::Entry::Occupied(mut slot) => {
                                *slot.get_mut() = u32::MAX;
                            }
                        }
                    }
                    for (other_id, member, node, local_id) in &chunk.other_by_shard[s] {
                        if !acc.seen_other.insert(other_id.clone()) {
                            anyhow::bail!("Duplicate gene metadata for sequence in merged node");
                        }
                        acc.found += 1;
                        if *member > acc.max_member {
                            acc.max_member = *member;
                        }
                        match acc.entries.entry((*member, *node)) {
                            std::collections::hash_map::Entry::Vacant(slot) => {
                                slot.insert(remap[*local_id as usize]);
                            }
                            std::collections::hash_map::Entry::Occupied(mut slot) => {
                                *slot.get_mut() = u32::MAX;
                            }
                        }
                    }
                }
                Ok(())
            });
        merge_res?;
    }

    drop(packed_shards);
    drop(other_ids);

    let shard_results: Vec<(usize, usize, Vec<(usize, Vec<(NodeIndex, u32)>)>)> = shard_accs
        .into_par_iter()
        .map(|acc| {
            drop(acc.seen_packed);
            drop(acc.seen_other);
            let mut grouped: crate::reference::fxhash::HashMap<usize, Vec<(NodeIndex, u32)>> =
                Default::default();
            for ((member, node), dna_id) in acc.entries {
                grouped.entry(member).or_default().push((node, dna_id));
            }
            let mut out = Vec::with_capacity(grouped.len());
            for (member, mut list) in grouped {
                list.sort_unstable_by_key(|(n, _)| n.index());
                list.shrink_to_fit();
                out.push((member, list));
            }
            (acc.found, acc.max_member, out)
        })
        .collect();

    let mut found_count = 0usize;
    let mut max_member = 0usize;
    for &(f, m, _) in &shard_results {
        found_count += f;
        if m > max_member {
            max_member = m;
        }
    }
    if found_count != total_merged {
        anyhow::bail!("Missing gene metadata for merged nodes");
    }

    let mut by_member: Vec<Vec<(NodeIndex, u32)>> = vec![Vec::new(); max_member + 1];
    for (_, _, grouped) in shard_results {
        for (member, mut list) in grouped {
            for (node, dna_id) in &mut list {
                if *dna_id == u32::MAX {
                    let representative = graph[*node]
                        .dna
                        .get(graph[*node].max_len_id)
                        .context("Missing merged-node representative")?;
                    let h = dna_shard_of(representative);
                    let shard = &mut dna_shards[h];
                    let sid = if let Some(&id) = shard.get(representative.as_str()) {
                        id
                    } else {
                        let id = u32::try_from(shard.len())
                            .context("Too many unique merged DNA sequences")?;
                        if id > DNA_MASK {
                            anyhow::bail!("Too many unique merged DNA sequences");
                        }
                        shard.insert(representative.clone(), id);
                        id
                    };
                    *dna_id = ((h as u32) << DNA_SHIFT) | sid;
                }
            }
            by_member[member] = list;
        }
    }

    let mut shard_offsets = [0u32; DNA_SHARDS];
    let mut total_dna = 0usize;
    for (h, shard) in dna_shards.iter().enumerate() {
        shard_offsets[h] = u32::try_from(total_dna)
            .context("Too many unique merged DNA sequences")?;
        total_dna += shard.len();
    }
    if total_dna >= u32::MAX as usize {
        anyhow::bail!("Too many unique merged DNA sequences");
    }

    by_member.par_iter_mut().for_each(|list| {
        for (_, dna_id) in list {
            let h = (*dna_id >> DNA_SHIFT) as usize;
            let sid = *dna_id & DNA_MASK;
            *dna_id = shard_offsets[h] + sid;
        }
    });

    let shard_vecs: Vec<Vec<String>> = dna_shards
        .into_par_iter()
        .map(|shard| {
            let mut v = vec![String::new(); shard.len()];
            for (seq, id) in shard {
                v[id as usize] = seq;
            }
            v
        })
        .collect();
    let mut dna_pool = Vec::with_capacity(total_dna);
    for mut v in shard_vecs {
        dna_pool.append(&mut v);
    }

    Ok(MergedSequences {
        dna_pool,
        by_member,
    })
}

#[derive(Default)]
struct Coverage {
    intervals: BTreeMap<usize, usize>,
}

impl Coverage {
    fn overlap(&self, start: usize, end: usize) -> usize {
        let mut covered = 0;
        if let Some((&left, &right)) = self.intervals.range(..start).next_back() {
            covered += right.min(end).saturating_sub(left.max(start));
        }
        for (&left, &right) in self.intervals.range(start..end) {
            covered += right.min(end) - left;
        }
        covered
    }

    fn insert(&mut self, mut start: usize, mut end: usize) {
        if start >= end {
            return;
        }
        if let Some((&left, &right)) = self.intervals.range(..=start).next_back() {
            if right >= start {
                start = left;
                end = end.max(right);
                self.intervals.remove(&left);
            }
        }
        let overlapping: Vec<_> = self
            .intervals
            .range(start..=end)
            .map(|(&left, &right)| (left, right))
            .collect();
        for (left, right) in overlapping {
            end = end.max(right);
            self.intervals.remove(&left);
        }
        self.intervals.insert(start, end);
    }
}

fn apply_precomputed_conflicts(
    graph: &mut Graph<GeneNode, GeneEdge>,
    genomes: &mut [GenomeHits],
    remove_by_consensus: bool,
) -> Result<()> {
    let bound = petgraph::visit::NodeIndexable::node_bound(graph);
    let mut rejected_by_member: Vec<(usize, Vec<NodeIndex>)> = Vec::new();
    let mut affected_node_members: crate::reference::fxhash::HashMap<
        NodeIndex,
        crate::reference::fxhash::HashSet<usize>,
    > = Default::default();
    let mut affected_flags = vec![false; bound];

    for (member, genome) in genomes.iter().enumerate() {
        if genome.rejected_members.is_empty() {
            continue;
        }
        let mut seen: crate::reference::fxhash::HashSet<NodeIndex> = Default::default();
        let mut nodes = Vec::new();
        for &node in &genome.rejected_members {
            if graph.node_weight(node).is_some()
                && graph[node].members.contains(&member)
                && seen.insert(node)
            {
                nodes.push(node);
                affected_flags[node.index()] = true;
                affected_node_members
                    .entry(node)
                    .or_default()
                    .insert(member);
            }
        }
        if !nodes.is_empty() {
            rejected_by_member.push((member, nodes));
        }
    }
    if rejected_by_member.is_empty() {
        return finalize_conflict_deletions(graph, genomes, remove_by_consensus);
    }

    // Map affected member -> slot in `rejected_by_member`.
    let mut member_slot = vec![u32::MAX; genomes.len()];
    for (slot, &(member, _)) in rejected_by_member.iter().enumerate() {
        member_slot[member] = slot as u32;
    }

    // Collect every graph edge touching at least one affected node.
    let touched_edges: Vec<(EdgeIndex, NodeIndex, NodeIndex)> = graph
        .edge_references()
        .filter_map(|e| {
            let (u, v) = (e.source(), e.target());
            (affected_flags[u.index()] || affected_flags[v.index()]).then_some((e.id(), u, v))
        })
        .collect();

    // Extract each affected genome's initial incident edges in parallel.
    let edge_chunk_size = touched_edges
        .len()
        .div_ceil(rayon::current_num_threads().max(1))
        .max(1);
    let extracted_edges: Vec<Vec<(u32, NodeIndex, NodeIndex)>> = {
        let graph_ref = &*graph;
        let affected_ref = &affected_node_members;
        let slot_ref = &member_slot;
        touched_edges
            .par_chunks(edge_chunk_size)
            .map(|chunk| {
                let mut local = Vec::new();
                let mut emitted: crate::reference::fxhash::HashSet<usize> = Default::default();
                for &(eid, u, v) in chunk {
                    let members = &graph_ref[eid].members;
                    emitted.clear();
                    for endpoint in [u, v] {
                        let Some(rej) = affected_ref.get(&endpoint) else {
                            continue;
                        };
                        if rej.len() <= members.len() {
                            for &m in rej {
                                if members.contains(&m) && emitted.insert(m) {
                                    local.push((slot_ref[m], u, v));
                                }
                            }
                        } else {
                            for &m in members {
                                if rej.contains(&m) && emitted.insert(m) {
                                    local.push((slot_ref[m], u, v));
                                }
                            }
                        }
                    }
                }
                local
            })
            .collect()
    };

    let mut per_genome_edges: Vec<Vec<(NodeIndex, NodeIndex)>> =
        vec![Vec::new(); rejected_by_member.len()];
    for chunk in extracted_edges {
        for (slot, u, v) in chunk {
            per_genome_edges[slot as usize].push((u, v));
        }
    }

    // Simulate each genome's member removals in parallel on its local subgraph,
    // producing exact edge add/remove ops in `rejected_members` order.
    enum EdgeOp {
        Add(NodeIndex, NodeIndex),
        Remove(NodeIndex, NodeIndex),
    }
    let per_genome_ops: Vec<Vec<EdgeOp>> = rejected_by_member
        .par_iter()
        .zip(per_genome_edges.into_par_iter())
        .map(|((_, nodes), init_edges)| {
            let mut adj: crate::reference::fxhash::HashMap<NodeIndex, Vec<NodeIndex>> =
                Default::default();
            for (u, v) in init_edges {
                adj.entry(u).or_default().push(v);
                if u != v {
                    adj.entry(v).or_default().push(u);
                }
            }
            let mut ops = Vec::new();
            let mut nbs = Vec::new();
            for &u in nodes {
                let Some(mut incident) = adj.remove(&u) else {
                    continue;
                };
                incident.sort_unstable();
                incident.dedup();
                nbs.clear();
                for &nb in &incident {
                    if nb != u {
                        nbs.push(nb);
                    }
                }
                for (i, &first) in nbs.iter().enumerate() {
                    for &second in &nbs[i + 1..] {
                        ops.push(EdgeOp::Add(first, second));
                        adj.entry(first).or_default().push(second);
                        adj.entry(second).or_default().push(first);
                    }
                }
                for &nb in &incident {
                    ops.push(EdgeOp::Remove(u, nb));
                    if nb != u {
                        if let Some(list) = adj.get_mut(&nb) {
                            list.retain(|&x| x != u);
                        }
                    }
                }
            }
            ops
        })
        .collect();

    // Build an O(1) lookup for every endpoint pair touched by any EdgeOp
    // (including pre-existing edges between two non-rejected neighbors).
    let mut op_pairs: crate::reference::fxhash::HashSet<(NodeIndex, NodeIndex)> =
        Default::default();
    for ops in &per_genome_ops {
        for op in ops {
            let (a, b) = match *op {
                EdgeOp::Add(a, b) | EdgeOp::Remove(a, b) => (a, b),
            };
            op_pairs.insert((a.min(b), a.max(b)));
        }
    }
    let mut edge_map: crate::reference::fxhash::HashMap<(NodeIndex, NodeIndex), Vec<EdgeIndex>> =
        crate::reference::fxhash::HashMap::with_capacity_and_hasher(
            op_pairs.len(),
            Default::default(),
        );
    for e in graph.edge_references() {
        let (u, v) = (e.source(), e.target());
        let key = (u.min(v), u.max(v));
        if op_pairs.contains(&key) {
            edge_map.entry(key).or_default().push(e.id());
        }
    }

    // Replay edge ops sequentially in exact ascending `member` order to preserve
    // exact `insertion_order` and parallel-edge semantics.
    for (&(member, _), ops) in rejected_by_member.iter().zip(&per_genome_ops) {
        for op in ops {
            match *op {
                EdgeOp::Add(first, second) => {
                    let key = (first.min(second), first.max(second));
                    let entry = edge_map.entry(key).or_default();
                    let existing = if entry.len() == 1 {
                        Some(entry[0])
                    } else if entry.len() > 1 {
                        graph.find_edge(first, second)
                    } else {
                        None
                    };
                    if let Some(eid) = existing {
                        let data = &mut graph[eid];
                        data.members.insert(member);
                        data.size = data.members.len();
                    } else {
                        let eid = crate::network::add_ordered_edge(
                            graph,
                            first,
                            second,
                            GeneEdge {
                                size: 1,
                                members: BTreeSet::from([member]),
                                ..Default::default()
                            },
                        );
                        entry.push(eid);
                    }
                }
                EdgeOp::Remove(u, nb) => {
                    let key = (u.min(nb), u.max(nb));
                    if let Some(list) = edge_map.get_mut(&key) {
                        list.retain(|&eid| {
                            let empty = match graph.edge_weight_mut(eid) {
                                Some(data) => {
                                    data.members.remove(&member);
                                    data.size = data.members.len();
                                    data.members.is_empty()
                                }
                                None => return false,
                            };
                            if empty {
                                graph.remove_edge(eid);
                                false
                            } else {
                                true
                            }
                        });
                    }
                }
            }
        }
    }

    // Batch `members` updates and run a single parallel `seq_ids.retain` per affected node.
    let mut seq_tasks: Vec<(
        NodeIndex,
        HashSet<String>,
        crate::reference::fxhash::HashSet<usize>,
    )> = affected_node_members
        .into_iter()
        .map(|(node, removed)| {
            for &m in &removed {
                graph[node].members.remove(&m);
            }
            graph[node].size = graph[node].members.len();
            let seq_ids = std::mem::take(&mut graph[node].seq_ids);
            (node, seq_ids, removed)
        })
        .collect();
    seq_tasks.par_iter_mut().for_each(|(_, seq_ids, removed)| {
        seq_ids.retain(|seq_id| {
            seq_id
                .split('_')
                .next()
                .and_then(|s| s.parse::<usize>().ok())
                .map(|m| !removed.contains(&m))
                .unwrap_or(true)
        });
    });
    for (node, seq_ids, _) in seq_tasks {
        graph[node].seq_ids = seq_ids;
    }

    finalize_conflict_deletions(graph, genomes, remove_by_consensus)
}

#[cfg(test)]
fn filter_conflicts(
    graph: &mut Graph<GeneNode, GeneEdge>,
    genomes: &mut [GenomeHits],
    remove_by_consensus: bool,
    creation_order_ties: bool,
) -> Result<()> {
    let filter_ctx = ConflictFilterContext::new(graph, creation_order_ties);

    for (member, genome) in genomes.iter_mut().enumerate() {
        let mut nodes: Vec<_> = genome.locations.keys().copied().collect();
        nodes.sort_by_key(|node| filter_ctx.rank[node.index()]);
        let mut coverage: HashMap<&str, Coverage> = HashMap::new();
        let mut rejected = HashSet::new();
        for node in nodes {
            let location = &genome.locations[&node];
            let max_length = filter_ctx.max_length[node.index()]
                .with_context(|| format!("Missing lengths for family {}", node.index()))?;
            let occupied = coverage.entry(&location.contig).or_default();
            if occupied.overlap(location.start, location.end) * 2 >= max_length {
                if graph[node].members.contains(&member) {
                    crate::merge_nodes::remove_member_from_node(graph, node, member)?;
                }
                rejected.insert(node);
            } else {
                occupied.insert(location.start, location.end);
            }
        }
        genome.hits.retain(|(node, _)| !rejected.contains(node));
    }

    finalize_conflict_deletions(graph, genomes, remove_by_consensus)
}

fn finalize_conflict_deletions(
    graph: &mut Graph<GeneNode, GeneEdge>,
    genomes: &[GenomeHits],
    remove_by_consensus: bool,
) -> Result<()> {
    let empty: Vec<_> = graph
        .node_indices()
        .filter(|&node| graph[node].members.is_empty())
        .collect();
    for node in empty {
        crate::merge_nodes::delete_node(graph, node)?;
    }
    if remove_by_consensus {
        let mut hits = HashMap::<NodeIndex, usize>::new();
        for genome in genomes.iter() {
            for (node, _) in &genome.hits {
                if graph.node_weight(*node).is_some() {
                    *hits.entry(*node).or_default() += 1;
                }
            }
        }
        let rejected: Vec<_> = graph
            .node_indices()
            .filter(|node| hits.get(node).copied().unwrap_or(0) > graph[*node].size)
            .collect();
        for node in rejected {
            crate::merge_nodes::delete_node(graph, node)?;
        }
    }
    Ok(())
}

fn translate_to_match(dna: &str, target: &str) -> String {
    let target: HashSet<_> = target.as_bytes().windows(3).collect();
    let reverse = reverse_complement(dna);
    let mut best = String::new();
    let mut best_score = None;
    for frame in 0..3 {
        for sequence in [dna, reverse.as_str()] {
            let part = sequence.get(frame..).unwrap_or("");
            let mut padded = part.to_string();
            padded.extend(std::iter::repeat('N').take(3 - part.len() % 3));
            let protein = translate_refound(&padded);
            let triplets: HashSet<_> = protein.as_bytes().windows(3).collect();
            let score = triplets.intersection(&target).count();
            if best_score.map_or(true, |current| score > current) {
                best_score = Some(score);
                best = protein;
            }
        }
    }
    best
}

fn translate_refound(dna: &str) -> String {
    fn choices(base: &u8) -> &[u8] {
        if *base == b'N' {
            b"ACGT"
        } else {
            std::slice::from_ref(base)
        }
    }

    let dna = dna.to_ascii_uppercase();
    let mut protein = translate(&dna, 1).into_bytes();
    for (index, codon) in dna.as_bytes().chunks_exact(3).enumerate() {
        if !codon.contains(&b'N') || codon.iter().any(|base| !b"ACGTN".contains(base)) {
            continue;
        }
        let mut amino = None;
        let mut consistent = true;
        for &a in choices(&codon[0]) {
            for &b in choices(&codon[1]) {
                for &c in choices(&codon[2]) {
                    let sequence = [a, b, c];
                    let amino_acid =
                        translate(std::str::from_utf8(&sequence).expect("DNA is ASCII"), 1)
                            .as_bytes()[0];
                    if amino.is_some_and(|previous| previous != amino_acid) {
                        consistent = false;
                    }
                    amino = Some(amino_acid);
                }
            }
        }
        if consistent {
            protein[index] = amino.expect("Ambiguous codon has expansions");
        }
    }
    String::from_utf8(protein).expect("Translation is ASCII")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn multipart_cds_is_one_gene_and_one_refind_anchor() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let gff = dir.path().join("split.gff");
        let first = format!("ATG{}", "C".repeat(13));
        let second = format!("C{}TAA", "A".repeat(16));
        // Reverse-strand CDS with a one-base overlap, as in RefSeq
        // GCF_000258025.1. Write the rows in the opposite order to translation.
        let contig = reverse_complement(&second) + &reverse_complement(&first)[1..];
        std::fs::write(&gff, format!(
            "##gff-version 3\nctg\ttest\tCDS\t1\t20\t.\t-\t2\tID=split;Parent=g\nctg\ttest\tCDS\t20\t35\t.\t-\t0\tID=split;Parent=g\n##FASTA\n>ctg\n{contig}\n"
        ))?;
        let path = gff.to_str().unwrap();
        let genes = crate::prokka::get_gene_list(path, 0, true, 11)?;
        assert_eq!(genes.len(), 1);
        assert_eq!(genes[0].annotation_id, "split");
        assert_eq!(genes[0].dna_sequence, first + &second);

        let node = NodeIndex::new(0);
        let hits = search_gff_file(
            path,
            &GenomeSearch {
                conflicts: vec![(node, "split")],
                ..Default::default()
            },
            &MergedSequences::default(),
            0,
            &RefindOptions {
                search_radius: 0,
                prop_match: 0.0,
                pairwise_id_thresh: 0.0,
                merge_id_thresh: 0.0,
                remove_by_consensus: false,
                only_valid_genes: false,
                creation_order_ties: false,
                verbose: false,
            },
            None,
            &RefindCache::default(),
        )?;
        let loc = &hits.locations[&node];
        assert_eq!((loc.start, loc.end), (0, 35));
        Ok(())
    }

    #[test]
    fn origin_spanning_cds_does_not_abort_the_missing_gene_search() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let gff = dir.path().join("isolate.gff");
        std::fs::write(
            &gff,
            "##gff-version 3\ncontig\ttest\tCDS\t1\t3\t.\t+\t0\tID=keep\ncontig\ttest\tCDS\t8\t12\t.\t+\t0\tID=wrap\n##FASTA\n>contig\nATGAAATAG\n",
        )?;
        let hits = search_gff_file(
            gff.to_str().unwrap(),
            &GenomeSearch::default(),
            &MergedSequences::default(),
            0,
            &RefindOptions {
                search_radius: 0,
                prop_match: 0.0,
                pairwise_id_thresh: 0.0,
                merge_id_thresh: 0.0,
                remove_by_consensus: false,
                only_valid_genes: false,
                creation_order_ties: false,
                verbose: false,
            },
            None,
            &RefindCache::default(),
        )?;
        assert!(hits.hits.is_empty());
        Ok(())
    }

    #[test]
    fn query_cache_shares_prepared_matchers_across_workers() {
        let cache = RefindCache::default();
        let matchers: Vec<_> = (0..64)
            .into_par_iter()
            .map(|_| cache.get("ATGAAATAG").unwrap())
            .collect();
        assert!(matchers
            .iter()
            .all(|matcher| Arc::ptr_eq(&matchers[0], matcher)));
        assert_eq!(cache.matchers.len(), 1);
        assert!(cache.get("").is_none());
    }

    #[test]
    fn annotation_ids_extend_like_a_full_load() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("gene_data.csv");
        let initial = "header\na,s,0_0_0,ann0,P,D,g,d\na,s,0_0_1,ann1,P,D,g,d\n";
        let appended = "a,s,0_refound_0,ref0,P,D,g,d\na,s,0_0_1,ann1b,P,D,g,d\n";
        std::fs::write(&path, initial)?;
        let path_str = path.to_str().unwrap();
        let (early, lines) = load_annotation_ids_from(path_str, AnnotationIds::default(), 0, 0)?;
        assert_eq!(lines, 3);
        assert_eq!(early, load_annotation_ids(path_str)?);
        std::fs::write(&path, format!("{initial}{appended}"))?;
        let (extended, lines) = load_annotation_ids_from(path_str, early, initial.len() as u64, 3)?;
        assert_eq!(lines, 5);
        assert_eq!(extended, load_annotation_ids(path_str)?);
        assert_eq!(&extended["0_0_1"], "ann1b");
        // Errors carry the same line numbers as a full load.
        std::fs::write(&path, format!("{initial}a,s,,x\n"))?;
        let full = load_annotation_ids(path_str).unwrap_err().to_string();
        let partial =
            load_annotation_ids_from(path_str, AnnotationIds::default(), initial.len() as u64, 3)
                .unwrap_err()
                .to_string();
        assert_eq!(partial, full);
        Ok(())
    }

    #[test]
    fn packed_windows_match_exactly() {
        let mut seed = 0x1234_5678_9abc_def1u64;
        for length in [0usize, 1, 2, 3, 4, 5, 7, 8, 9, 63, 64, 65, 1001] {
            for alphabet in [&b"ACGT"[..], &b"ACGTN"[..], &b"acgtACGT"[..]] {
                let target: String = (0..length)
                    .map(|_| {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        alphabet[(seed % alphabet.len() as u64) as usize] as char
                    })
                    .collect();
                let stored = PackedWindow::new(&target);
                assert!(stored.matches(&target));
                if alphabet == b"ACGT" {
                    assert!(stored.packed);
                    assert_eq!(stored.stored_bytes(), length.div_ceil(4));
                }
                // Every single-position change, and every length change, misses.
                for position in 0..length.min(70) {
                    for replacement in [b'A', b'C', b'G', b'T', b'N', b'a'] {
                        let mut changed = target.clone().into_bytes();
                        if changed[position] == replacement {
                            continue;
                        }
                        changed[position] = replacement;
                        assert!(!stored.matches(std::str::from_utf8(&changed).unwrap()));
                    }
                }
                assert!(!stored.matches(&format!("{target}A")));
                if length > 0 {
                    assert!(!stored.matches(&target[..length - 1]));
                }
            }
        }
    }

    #[test]
    fn concurrent_identical_windows_share_pending_alignment() {
        let cache = AlignmentCache::new(1024 * 1024);
        let started = std::sync::Barrier::new(2);
        let calls = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            scope.spawn(|| {
                cache.get_or_align_hashed(0, (1, WindowFilter::Full), "ACTG", || {
                    calls.fetch_add(1, Ordering::Relaxed);
                    started.wait();
                    [None; 2]
                })
            });
            started.wait();
            cache.get_or_align_hashed(0, (1, WindowFilter::Full), "ACTG", || {
                calls.fetch_add(1, Ordering::Relaxed);
                [None; 2]
            });
        });
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn alignment_cache_requires_exact_keys_and_evicts_within_budget() {
        let target = "ACTG";
        // Pure ACGT windows are charged at two bits per base.
        let budget = ALIGNMENT_ENTRY_OVERHEAD + target.len().div_ceil(4);
        let cache = AlignmentCache::new(ALIGNMENT_CACHE_SHARDS * budget);
        let strict = (0, WindowFilter::HighIdentity);
        let other = (1, WindowFilter::HighIdentity);
        let first = [
            Some(RefindAlignment {
                distance: 0,
                start: 2,
                end: 6,
                terminal_insertions: 0,
            }),
            None,
        ];
        assert_eq!(
            cache.get_or_align_hashed(0, strict, target, || first),
            first
        );
        assert_eq!(
            cache.get_or_align_hashed(0, strict, "ACAG", || [None; 2]),
            [None; 2]
        );
        assert_eq!(
            cache.get_or_align_hashed(0, other, target, || [None; 2]),
            [None; 2]
        );
        assert_eq!(
            cache.get_or_align_hashed(0, (0, WindowFilter::Full), target, || [None; 2]),
            [None; 2]
        );
        assert_eq!(
            cache.get_or_align_hashed(0, strict, target, || panic!("exact repeat should hit")),
            first
        );
        // A second key on the same shard displaces the first, even for a
        // cached no-alignment result.
        let second_key = ALIGNMENT_CACHE_SHARDS as u64;
        assert_eq!(
            cache.get_or_align_hashed(second_key, other, target, || [None; 2]),
            [None; 2]
        );
        assert_eq!(
            cache.get_or_align_hashed(second_key, other, target, || panic!("None should hit")),
            [None; 2]
        );
        let state = cache.shards[0].lock();
        assert!(!state.windows.contains_key(&0));
        assert_eq!(state.charged_bytes, budget);
        assert_eq!((state.hits, state.misses, state.evictions), (2, 5, 1));
    }

    #[test]
    fn repeated_alignment_survives_one_off_windows_within_the_same_budget() {
        let charge = ALIGNMENT_ENTRY_OVERHEAD + 1;
        let cache = AlignmentCache::new(2 * charge * ALIGNMENT_CACHE_SHARDS);
        let query = (1, WindowFilter::HighIdentity);
        let key = ALIGNMENT_CACHE_SHARDS as u64;
        for id in [0, key, 0, 2 * key] {
            cache.get_or_align_hashed(id, query, "ACGT", || [None; 2]);
        }
        cache.get_or_align_hashed(0, query, "ACGT", || panic!("repeat was evicted"));
        let shard = cache.shards[0].lock();
        assert!(!shard.windows.contains_key(&key));
        assert_eq!(shard.charged_bytes, 2 * charge);
    }

    #[test]
    fn alignment_cache_preserves_strand_masks_and_relative_coordinates() {
        let uncached = RefindCache::new(0);
        let cached = RefindCache::default();
        for (query, window) in [
            ("ATGAAATAG", "TTTATGAAATAGCCCCATGAAATAGGG"),
            ("ATGAAATAG", "CCCCTATTTCATGGG"),
            ("ATGAAATAG", "ATGAAA"),
            ("ATGAAATAG", "ATGAAATAGNNNNNNNNNNNNNNNNNNNNATGAAATAG"),
        ] {
            let search = |cache: &RefindCache,
                          prefix: &str,
                          window: &str,
                          prop_match: f64,
                          threshold: f64| {
                let contig = format!("{prefix}{window}CCCC");
                let reverse = reverse_complement(&contig);
                search_prepared(
                    query,
                    &cache.get(query).unwrap(),
                    &contig,
                    &reverse,
                    None,
                    prefix.len(),
                    prefix.len() + window.len(),
                    prop_match,
                    threshold,
                    prefix,
                    &cache.alignments,
                    &mut SearchScratch::default(),
                    None,
                )
            };
            assert_eq!(
                search(&cached, "A", window, 0.2, 0.8),
                search(&uncached, "A", window, 0.2, 0.8)
            );
            let expected = search(&uncached, "GGGG", window, 0.5, 0.98);
            assert!(expected.is_some());
            assert_eq!(search(&cached, "GGGG", window, 0.5, 0.98), expected);
            let flipped = reverse_complement(window);
            assert_eq!(
                search(&cached, "GG", &flipped, 0.5, 0.98),
                search(&uncached, "GG", &flipped, 0.5, 0.98)
            );
        }
        let hits: usize = cached.alignments.shards.iter().map(|s| s.lock().hits).sum();
        assert!(hits >= 8);
    }

    #[test]
    fn parallel_conflicts_and_searches_preserve_results_and_progress() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let gff = dir.path().join("isolate.gff");
        std::fs::write(&gff,
            "##gff-version 3\ncontig\ttest\tCDS\t1\t9\t.\t+\t0\tID=first\ncontig\ttest\tCDS\t20\t28\t.\t+\t0\tID=last\n##FASTA\n>contig\nATGAAATAGCCCCCCCCCCATGAAATAG\n")?;
        let unchanged = NodeIndex::new(8);
        let merged = NodeIndex::new(9);
        let mut search = GenomeSearch {
            conflicts: vec![
                (unchanged, "first"),
                (unchanged, "last"),
                (merged, "first"),
                (merged, "last"),
            ],
            ..Default::default()
        };
        for node in 0..16 {
            search.push_search(
                NodeIndex::new(20 + node),
                if node % 2 == 0 {
                    "ATGAAATAG"
                } else {
                    "CCCCCCCCC"
                },
                &["first", "last"],
            );
        }
        let merged_sequences =
            MergedSequences::from_map(HashMap::from([((0, merged), "ATGAAATAG".into())]));
        let options = RefindOptions {
            search_radius: 20,
            prop_match: 0.2,
            pairwise_id_thresh: 0.98,
            merge_id_thresh: 0.8,
            remove_by_consensus: false,
            only_valid_genes: false,
            creation_order_ties: false,
            verbose: false,
        };
        let cache = RefindCache::default();
        for strict in [false, true] {
            let strict_options = RefindOptions {
                only_valid_genes: strict,
                ..options
            };
            let mut expected = None;
            for (threads, cache) in [(1, &RefindCache::new(0)), (4, &cache)] {
                let progress = ProgressBar::hidden();
                let result = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()?
                    .install(|| {
                        search_gff_file(
                            gff.to_str().unwrap(),
                            &search,
                            &merged_sequences,
                            0,
                            &strict_options,
                            Some(&progress),
                            cache,
                        )
                    })?;
                assert_eq!(progress.position(), 20);
                assert_eq!(
                    (
                        result.locations[&unchanged].start,
                        result.locations[&unchanged].end
                    ),
                    (19, 28)
                );
                if let Some(expected) = &expected {
                    assert_eq!(&result, expected);
                } else {
                    expected = Some(result);
                }
            }
        }
        Ok(())
    }

    fn location(contig: &str, start: usize, end: usize) -> ConflictLocation {
        ConflictLocation {
            contig: contig.into(),
            start,
            end,
        }
    }

    fn hit(contig: &str, start: usize, end: usize) -> SearchHit {
        SearchHit {
            sequence: "A".repeat(end - start),
            contig: contig.into(),
            start,
            end,
            strand: true,
        }
    }

    #[test]
    fn coverage_counts_the_union_and_respects_boundaries() {
        let mut coverage = Coverage::default();
        coverage.insert(10, 20);
        coverage.insert(15, 25);
        coverage.insert(30, 35);
        assert_eq!(coverage.overlap(20, 32), 7);
        assert_eq!(coverage.overlap(25, 30), 0);
        coverage.insert(25, 30);
        assert_eq!(coverage.overlap(10, 35), 25);
    }

    #[test]
    fn conflict_filter_removes_lower_priority_member_and_reconnects_edges() -> Result<()> {
        let mut graph = Graph::default();
        let low = graph.add_node(GeneNode {
            size: 1,
            members: BTreeSet::from([0]),
            seq_ids: HashSet::from(["0_0_1".into()]),
            lengths: vec![10],
            ..Default::default()
        });
        let high = graph.add_node(GeneNode {
            size: 2,
            members: BTreeSet::from([1, 2]),
            lengths: vec![10],
            ..Default::default()
        });
        let left = graph.add_node(GeneNode {
            size: 1,
            members: BTreeSet::from([0]),
            ..Default::default()
        });
        let right = graph.add_node(GeneNode {
            size: 1,
            members: BTreeSet::from([0]),
            ..Default::default()
        });
        for neighbour in [left, right] {
            graph.add_edge(
                low,
                neighbour,
                GeneEdge {
                    size: 1,
                    members: BTreeSet::from([0]),
                    ..GeneEdge::default()
                },
            );
        }
        let mut genomes = vec![GenomeHits {
            hits: vec![(high, hit("contig", 0, 10))],
            locations: BTreeMap::from([
                (low, location("contig", 0, 10)),
                (high, location("contig", 0, 10)),
            ]),
            ..Default::default()
        }];
        filter_conflicts(&mut graph, &mut genomes, false, false)?;
        assert!(graph.node_weight(low).is_none());
        assert_eq!(genomes[0].hits.len(), 1);
        let edge = graph
            .find_edge(left, right)
            .context("Missing replacement edge")?;
        assert_eq!(graph[edge].members, BTreeSet::from([0]));
        Ok(())
    }

    #[test]
    fn creation_order_breaks_overlap_ties_when_a_graph_slot_is_reused() -> Result<()> {
        let mut graph = Graph::default();
        let vacancy = graph.add_node(GeneNode::default());
        let mut add_family = |member, creation_order| {
            graph.add_node(GeneNode {
                size: 1,
                creation_order,
                members: BTreeSet::from([member]),
                lengths: vec![10],
                ..Default::default()
            })
        };
        let left = add_family(0, 1);
        let right = add_family(1, 2);
        let older = add_family(0, 3);
        graph[older].members.insert(2);
        graph[older].size = 2;
        graph.remove_node(vacancy);
        let mut next_order = crate::merge_nodes::next_creation_order(&graph);
        let newer = crate::merge_nodes::merge_node_in_creation_order(
            &mut graph,
            &[left, right],
            &mut next_order,
            true,
        )?;
        assert_eq!(newer, vacancy);
        assert!(newer.index() < older.index());

        for (use_creation_order, winner, loser) in [(false, older, newer), (true, newer, older)] {
            let mut graph = graph.clone();
            let mut genomes = [GenomeHits {
                hits: vec![],
                locations: BTreeMap::from([
                    (older, location("contig", 0, 10)),
                    (newer, location("contig", 0, 10)),
                ]),
                ..Default::default()
            }];
            filter_conflicts(&mut graph, &mut genomes, false, use_creation_order)?;
            assert!(graph[winner].members.contains(&0));
            assert!(!graph[loser].members.contains(&0));
        }
        Ok(())
    }

    #[test]
    fn consensus_removes_only_families_with_more_hits_than_members() -> Result<()> {
        let mut graph = Graph::default();
        let rejected = graph.add_node(GeneNode {
            size: 1,
            members: BTreeSet::from([2]),
            lengths: vec![10],
            ..Default::default()
        });
        let retained = graph.add_node(GeneNode {
            size: 2,
            members: BTreeSet::from([2, 3]),
            lengths: vec![10],
            ..Default::default()
        });
        let mut genomes: Vec<_> = (0..2)
            .map(|_| GenomeHits {
                hits: vec![
                    (rejected, hit("first", 0, 10)),
                    (retained, hit("second", 0, 10)),
                ],
                locations: BTreeMap::from([
                    (rejected, location("first", 0, 10)),
                    (retained, location("second", 0, 10)),
                ]),
                ..Default::default()
            })
            .collect();
        filter_conflicts(&mut graph, &mut genomes, true, false)?;
        assert!(graph.node_weight(rejected).is_none());
        assert!(graph.node_weight(retained).is_some());
        Ok(())
    }

    #[test]
    fn refound_translation_uses_best_of_six_frames() {
        assert_eq!(translate_to_match("ATGAAATAG", "MK*"), "MK*X");
        assert_eq!(translate_to_match("CTATTTCAT", "MK*"), "MK*X");
        assert_eq!(translate_refound("GCNAAN"), "AX");
    }

    #[test]
    fn search_uses_panaroo_location_ties_and_wildcards() {
        for (target, query, expected, start, end, forward) in [
            ("AAAACCGGTTCCGGTT", "CCGG", "CCGG", 10, 14, true),
            ("AAAANNNNCCGGTTTT", "CCGG", "CCGG", 8, 12, true),
            ("AAAACCGGTTTT", "CCGT", "CCGGT", 4, 9, true),
        ] {
            let reverse = reverse_complement(target);
            let hit =
                search_both_strands(query, target, &reverse, 0, target.len(), 0.0, -1.0, "test")
                    .unwrap();
            assert_eq!(
                (hit.sequence.as_str(), hit.start, hit.end, hit.strand),
                (expected, start, end, forward)
            );
        }
    }

    #[test]
    fn search_scores_using_first_optimal_alignment_path() {
        let target = "ACTTGTTTACATCGGANG";
        let hit = search_both_strands(
            "CGCCGGCCN",
            target,
            &reverse_complement(target),
            0,
            target.len(),
            0.2,
            0.7,
            "test",
        )
        .unwrap();
        assert_eq!(
            (hit.sequence.as_str(), hit.start, hit.end, hit.strand),
            ("CNTCCG", 12, 18, false)
        );
    }

    #[test]
    fn high_coverage_exact_hits_preserve_strand_ties_and_relative_coordinates() {
        let query = format!("TTTGGG{}", "AACGATCGCTTGACGT".repeat(17));
        let rc = reverse_complement(&query);
        for (window, strand, start) in [
            (format!("GG{query}TT{query}AA"), true, 4 + query.len()),
            (format!("GG{rc}TT{rc}AA"), false, 2),
            (format!("GG{rc}TT{query}AA"), true, 4 + query.len()),
        ] {
            let contig = format!("TTTT{window}AAA");
            let reverse = reverse_complement(&contig);
            let search = |prop| {
                search_both_strands(
                    &query,
                    &contig,
                    &reverse,
                    4,
                    4 + window.len(),
                    prop,
                    0.8,
                    "test",
                )
            };
            let hit = search(0.99).unwrap();
            assert_eq!(hit.sequence, query);
            assert_eq!(
                (hit.start, hit.end, hit.strand),
                (4 + start, 4 + start + query.len(), strand)
            );
            assert!(search(1.0).is_none());
        }
    }

    #[test]
    fn search_thresholds_are_strict() {
        let target = "ACGT";
        let reverse = reverse_complement(target);
        assert!(
            search_both_strands(target, target, &reverse, 0, target.len(), 1.0, 0.9, "test")
                .is_none()
        );
        assert!(
            search_both_strands(target, target, &reverse, 0, target.len(), 0.5, 1.0, "test")
                .is_none()
        );
        assert!(
            search_both_strands(target, target, &reverse, 0, target.len(), 0.5, 0.99, "test")
                .is_some()
        );
    }

    #[test]
    fn search_list_deduplicates_same_family_and_genome() -> Result<()> {
        let mut graph = Graph::default();
        // Leave holes so node indices exceed node_count(), as after cleaning.
        let holes = [
            graph.add_node(GeneNode::default()),
            graph.add_node(GeneNode::default()),
        ];
        let missing = graph.add_node(GeneNode {
            dna: vec!["ATGAAATAG".into()],
            ..Default::default()
        });
        let neighbor = graph.add_node(GeneNode {
            seq_ids: HashSet::from(["0_0_1".into(), "0_0_2".into(), "1_0_1".into()]),
            ..Default::default()
        });
        graph.add_edge(
            missing,
            neighbor,
            GeneEdge {
                size: 0,
                members: Default::default(),
                ..GeneEdge::default()
            },
        );
        for hole in holes {
            graph.remove_node(hole);
        }
        assert!(neighbor.index() >= graph.node_count());
        let ids: HashMap<String, String> = HashMap::from([
            ("0_0_1".into(), "first".into()),
            ("0_0_2".into(), "second".into()),
            ("1_0_1".into(), "third".into()),
        ]);
        let (searches, _) = build_search_list(&graph, &ids)?;
        assert_eq!(searches[&0].searches.len(), 1);
        assert_eq!(
            searches[&0].searches[0].anchors(&searches[&0].anchor_pool),
            &["first", "second"]
        );
        assert_eq!(searches[&1].searches.len(), 1);
        Ok(())
    }

    #[test]
    fn refound_gene_is_recorded_once_with_output_sequence_id() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let gff = dir.path().join("isolate.gff");
        let data = dir.path().join("gene_data.csv");
        let dna = dir.path().join("dna.fasta");
        let protein = dir.path().join("protein.fasta");
        std::fs::write(&gff, "##gff-version 3\ncontig\ttest\tCDS\t1\t3\t.\t+\t0\tID=neighbor_1\ncontig\ttest\tCDS\t13\t15\t.\t+\t0\tID=neighbor_2\n##FASTA\n>contig\nNNNATGAAATAGNNN\n")?;
        std::fs::write(&data, "gff_file,scaffold_name,clustering_id,annotation_id,prot_sequence,dna_sequence,gene_name,description\nisolate,contig,0_0_1,neighbor_1,MK,ATGAAATAG,,\nisolate,contig,0_0_2,neighbor_2,MK,ATGAAATAG,,\n")?;
        let mut graph = Graph::default();
        let missing = graph.add_node(GeneNode {
            dna: vec!["ATGAAATAG".into()],
            centroid: vec!["1_0_1".into()],
            protein: vec!["MK*".into()],
            members: std::collections::BTreeSet::from([1]),
            size: 1,
            lengths: vec![9],
            seq_ids: HashSet::from(["1_0_1".into()]),
            long_centroid_id: (9, "1_0_1".into()),
            ..Default::default()
        });
        let neighbor = graph.add_node(GeneNode {
            seq_ids: HashSet::from(["0_0_1".into(), "0_0_2".into()]),
            members: std::collections::BTreeSet::from([0]),
            size: 1,
            lengths: vec![3],
            ..Default::default()
        });
        graph.add_edge(
            missing,
            neighbor,
            GeneEdge {
                size: 0,
                members: Default::default(),
                ..GeneEdge::default()
            },
        );
        find_missing(
            &mut graph,
            &[gff.to_str().unwrap().into()],
            data.to_str().unwrap(),
            dna.to_str().unwrap(),
            protein.to_str().unwrap(),
            &RefindOptions {
                search_radius: 5000,
                prop_match: 0.2,
                pairwise_id_thresh: 0.99,
                merge_id_thresh: 0.8,
                remove_by_consensus: false,
                only_valid_genes: false,
                creation_order_ties: false,
                verbose: false,
            },
        )?;
        assert_eq!(graph[missing].size, 2);
        assert!(graph[missing].seq_ids.contains("0_refound_0"));
        assert_eq!(std::fs::read_to_string(dna)?.matches('>').count(), 1);
        assert_eq!(
            &load_annotation_ids(data.to_str().unwrap())?["0_refound_0"],
            "0_refound_0"
        );
        let index = crate::family_index::FamilyIndex {
            centroid_to_index: HashMap::from([("1_0_1".into(), 0), ("0_0_1".into(), 1)]),
            close: vec![Default::default(); 2],
            close_csr: None,
        };
        let mapping = HashMap::from([
            ("1_0_1".into(), "1_0_1".into()),
            ("0_0_1".into(), "0_0_1".into()),
            ("0_0_2".into(), "0_0_1".into()),
        ]);
        crate::clean_network::collapse_families_indexed(
            &mut graph,
            &mapping,
            &index,
            &[1, 2, 3],
            true,
            false,
            0.1,
        )?;
        assert!(graph[missing].seq_ids.contains("0_refound_0"));
        Ok(())
    }

    #[test]
    fn local_search_respects_radius_preserves_all_anchors_and_reverse_coordinates() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let gff = dir.path().join("isolate.gff");
        let sequence = format!("{}CTATTTCAT{}", "C".repeat(60), "C".repeat(30));
        std::fs::write(&gff, format!("##gff-version 3\ncontig\ttest\tCDS\t1\t3\t.\t+\t0\tID=far\ncontig\ttest\tCDS\t75\t77\t.\t+\t0\tID=near\n##FASTA\n>contig\n{sequence}\n"))?;
        let mut far_search = GenomeSearch::default();
        far_search.push_search(petgraph::graph::NodeIndex::new(0), "ATGAAATAG", &["far"]);
        let options = RefindOptions {
            search_radius: 20,
            prop_match: 0.8,
            pairwise_id_thresh: 0.99,
            merge_id_thresh: 0.8,
            remove_by_consensus: false,
            only_valid_genes: false,
            creation_order_ties: false,
            verbose: false,
        };
        assert!(search_gff_file(
            gff.to_str().unwrap(),
            &far_search,
            &MergedSequences::default(),
            0,
            &options,
            None,
            &RefindCache::default(),
        )?
        .hits
        .is_empty());
        let mut both_search = GenomeSearch::default();
        both_search.push_search(
            petgraph::graph::NodeIndex::new(0),
            "ATGAAATAG",
            &["far", "near"],
        );
        let hits = search_gff_file(
            gff.to_str().unwrap(),
            &both_search,
            &MergedSequences::default(),
            0,
            &options,
            None,
            &RefindCache::default(),
        )?
        .hits;
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].1.sequence, "ATGAAATAG");
        assert_eq!((hits[0].1.start, hits[0].1.end), (60, 69));
        assert!(!hits[0].1.strand);
        Ok(())
    }

    #[test]
    fn parallel_gene_search_keeps_search_order() -> Result<()> {
        let dir = tempfile::TempDir::new()?;
        let gff = dir.path().join("isolate.gff");
        std::fs::write(
            &gff,
            "##gff-version 3\ncontig\ttest\tCDS\t1\t3\t.\t+\t0\tID=anchor\n##FASTA\n>contig\nATGAAATAG\n",
        )?;
        let mut genome_search = GenomeSearch::default();
        genome_search.push_search(NodeIndex::new(4), "ATGAAATAG", &["anchor"]);
        genome_search.push_search(NodeIndex::new(2), "ATGAAATAG", &["anchor"]);
        let progress = ProgressBar::new(2);
        progress.set_draw_target(indicatif::ProgressDrawTarget::hidden());
        let hits = search_gff_file(
            gff.to_str().unwrap(),
            &genome_search,
            &MergedSequences::default(),
            0,
            &RefindOptions {
                search_radius: 5000,
                prop_match: 0.2,
                pairwise_id_thresh: 0.98,
                merge_id_thresh: 0.8,
                remove_by_consensus: false,
                only_valid_genes: false,
                creation_order_ties: false,
                verbose: false,
            },
            Some(&progress),
            &RefindCache::default(),
        )?;
        assert_eq!(
            hits.hits.iter().map(|(node, _)| *node).collect::<Vec<_>>(),
            vec![NodeIndex::new(4), NodeIndex::new(2)]
        );
        assert_eq!(progress.position(), 2);
        Ok(())
    }
}

fn find_ambig_positions(bytes: &[u8]) -> Vec<usize> {
    let mut pos = Vec::new();
    let mut i = 0usize;
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: AVX2 checked above.
        unsafe {
            use std::arch::x86_64::*;
            let v_mask = _mm256_set1_epi8(!0x20u8 as i8);
            let va = _mm256_set1_epi8(b'A' as i8);
            let vc = _mm256_set1_epi8(b'C' as i8);
            let vg = _mm256_set1_epi8(b'G' as i8);
            let vt = _mm256_set1_epi8(b'T' as i8);
            while i + 32 <= bytes.len() {
                let v = _mm256_loadu_si256(bytes.as_ptr().add(i) as *const __m256i);
                let up = _mm256_and_si256(v, v_mask);
                let ok = _mm256_or_si256(
                    _mm256_or_si256(_mm256_cmpeq_epi8(up, va), _mm256_cmpeq_epi8(up, vc)),
                    _mm256_or_si256(_mm256_cmpeq_epi8(up, vg), _mm256_cmpeq_epi8(up, vt)),
                );
                let mask = _mm256_movemask_epi8(ok) as u32;
                if mask != u32::MAX {
                    let mut bad = !mask;
                    while bad != 0 {
                        let bit = bad.trailing_zeros() as usize;
                        if BASE_CODES[usize::from(bytes[i + bit])] >= 4 {
                            pos.push(i + bit);
                        }
                        bad &= bad - 1;
                    }
                }
                i += 32;
            }
        }
    }
    while i < bytes.len() {
        if BASE_CODES[usize::from(bytes[i])] >= 4 {
            pos.push(i);
        }
        i += 1;
    }
    pos
}
